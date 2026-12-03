# BP5-QD-3D_driver.jl
#
# SEAS benchmark BP5-QD (Jiang et al., 2022): a vertical, strike-slip fault in a homogeneous,
# linear elastic half-space with a free surface, quasi-dynamic, rate-and-state friction with
# the aging law. Benchmark description:
#   https://strike.scec.org/cvws/seas/download/SEAS_BP5.pdf
#
# Coordinates. As in the BP9 3D driver, the code uses (x, y, z) = (x1, x2, −x3): x across the
# fault, y along strike, z up (z = 0 is the free surface). The fault is the plane x = 0; the
# "−" side (x < 0) is the minus side of every fault face and the "+" side (x > 0) the plus side.
# This is a mirror image of the benchmark frame, which does not change the elastic solution.
#
# On a fault face whose minus side is the x < 0 block, the code's tangents are ŝ = (0, 0, 1) (up)
# and ê = (0, −1, 0), so the benchmark quantities (right-lateral and "+ side down" positive) are
#   slip 2 = −δ_h,  slip 3 = −δ_d,  V2 = −V_h,  V3 = −V_d,  shear stress 2 = −τ_h,  shear stress 3 = −τ_d,
# where δ_d, δ_h, V_d, V_h, τ_d, τ_h are the columns written by savedatafields (utils_3D.jl).
# (The signs flip on faces whose minus side is the x > 0 block; the driver prints a warning if
# the mesh has such faces.)
#
# The block mesh is read from meshes/<meshfile> (set in the input file; BP5_3D_mesh.inp by default).
# The mesh must have the fault on the plane x = 0, with
#   tag 7 on fault faces inside the rate-and-state region Ω_f (|x2| < l_f/2, x3 < W_f),
#   tag 8 on the rest of the fault (creep at the plate rate along strike),
#   tag 3 on the free surface z = 0, tag 1 (Dirichlet) on remote boundaries, which are
#   displaced at ±Vp t/2 along strike (rigid-body motion of each side), and tag 2 on
#   traction-free remote boundaries.
# meshes/BP5_3D_mesh.inp (24 blocks: x-slabs at ±16 km and ±128 km, y-slabs at ±50 and ±128 km,
# z-slabs at depths 40 and 128 km) has tag 1 on x = ±128 km and tag 2 on the ends y = ±128 km and
# the bottom. The grid spacing is dx on blocks next to the fault and on the rate-and-state region,
# and dx_far elsewhere (see block_intervals). The side of
# each block (x < 0 or x > 0) is found from its centroid, so the block numbering is arbitrary.
#
# Before running this script, type
#   localARGS = ["./examples/bp5-qd-3D.dat"]
#   include("src/3D/3D_BP5/BP5-QD-3D_driver.jl")
# from the Thrase.jl root directory.

using Thrase
using LinearAlgebra
using SparseArrays
using OrdinaryDiffEq
using DiffEqCallbacks
using DelimitedFiles
using Dates
using IterativeSolvers
using Printf

const year_seconds = 31556926
global const ctr = Ref{Int64}(1)

const RS_FAULT = 7
const VP_FAULT = 8

include("../ops_BP9-QD-3D_unstructured.jl")
include("../utils_3D.jl")
include("../transfinite.jl")
include("odefun_BP5-QD-3D.jl")
include("../preconditioners_3D.jl")

# ------------------------------------------------------------------------------
# Parameter file: "name = value" lines, '#' comments; read into a Dict by name
# ------------------------------------------------------------------------------
function read_params_dict(f_name)
    str_params = ("pth", "meshfile", "solver")
    int_params = ("SBPp",)
    d = Dict{String, Any}()
    for s in eachline(f_name)
        (isempty(strip(s)) || startswith(strip(s), '#')) && continue
        name, val = strip.(split(s, '='; limit = 2))
        val = strip(split(val, '#')[1])
        d[name] = name in str_params ? String(val) :
                  name in int_params ? parse(Int, val) : parse(Float64, val)
    end
    return d
end

# ------------------------------------------------------------------------------
# Grid intervals per block. Along each local direction (q, r, s) of a block, the spacing is
# dx if the block lies in the refined region along the coordinate axis that direction follows,
# and dx_far otherwise. The refined region is
#   x: blocks that touch the fault (x = 0),
#   y: blocks within |x2| ≤ l_f/2,
#   z: blocks within depth x3 ≤ W_f,
# so the count along each direction depends only on the block's slab, and neighboring
# blocks of a tensor-product mesh share the same face grids.
# ------------------------------------------------------------------------------
function block_intervals(verts, EToV, dx, dx_far, lfault, Wf; tol = 1e-8)
    nelems = size(EToV, 2)
    N = zeros(Int, 3, nelems)
    for e = 1:nelems
        C = verts[:, EToV[:, e]]                         # corners in z-order
        lo = minimum(C, dims = 2); hi = maximum(C, dims = 2)
        for (d, v) in enumerate((2, 3, 5))              # q: 1→2, r: 1→3, s: 1→5
            E = C[:, v] .- C[:, 1]
            axis = argmax(abs.(E))
            fine = axis == 1 ? (lo[1] <= tol && hi[1] >= -tol) :
                   axis == 2 ? (max(abs(lo[2]), abs(hi[2])) <= lfault/2 + tol) :
                               (-lo[3] <= Wf + tol)
            N[d, e] = max(2, round(Int, norm(E) / (fine ? dx : dx_far)))
        end
    end
    return (N[1, :], N[2, :], N[3, :])
end

# Check that the two blocks sharing each interior face have the same face grid.
function check_conforming(Nq, Nr, Ns, FToE, FToLF, EToO)
    facedims(e, lf) = lf <= 2 ? (Nr[e], Ns[e]) : lf <= 4 ? (Nq[e], Ns[e]) : (Nq[e], Nr[e])
    for f = 1:size(FToE, 2)
        (e1, e2) = FToE[:, f]
        e2 == 0 && continue
        (lf1, lf2) = FToLF[:, f]
        d1 = facedims(e1, lf1); d2 = facedims(e2, lf2)
        EToO[lf2, e2][1] || (d2 = (d2[2], d2[1]))
        d1 == d2 || error("blocks $e1 and $e2 have different grids on their shared face $f: $d1 vs $d2")
    end
    return nothing
end

function main()
    prm = read_params_dict(localARGS[1])
    pth = prm["pth"]
    (sim_years, Vp, ρ, cs, ν) = (prm["sim_years"], prm["Vp"], prm["ρ"], prm["cs"], prm["ν"])
    (σn, a0, amax, b0, f0, V0) = (prm["σn"], prm["a0"], prm["amax"], prm["b0"], prm["f0"], prm["V0"])
    (L, Lnuc, Vinit, Vi) = (prm["L"], prm["Lnuc"], prm["Vinit"], prm["Vi"])
    (lfault, Wf, l, H, hs, ht, wnuc) = (prm["lf"], prm["Wf"], prm["l"], prm["H"], prm["hs"], prm["ht"], prm["w"])
    meshfile = prm["meshfile"]
    (dx, dx_far) = (prm["dx"], prm["dx_far"])
    SBPp = prm["SBPp"]
    solver = uppercase(prm["solver"])
    cg_reltol = prm["cg_reltol"]

    try
        mkdir(pth)
    catch
        pth = pth * string(now()) * "/"
        mkdir(pth)
    end
    cp(localARGS[1], joinpath(pth, basename(localARGS[1])), force = true)

    μ = cs^2 * ρ
    λ = 2μ * ν / (1 - 2ν)
    η = μ / (2cs)
    exact_mu(x, y, z) = μ .+ 0 .* x
    exact_lambda(x, y, z) = λ .+ 0 .* x

    # ---------------- mesh ----------------
    (verts, EToV, EToF, FToB, _) = read_inp_3d("meshes/" * meshfile)
    (nelems, nfaces) = (size(EToV, 2), length(FToB))
    (FToE, FToLF, EToO, EToS) = connectivityarrays(EToV, EToF)
    any(==(RS_FAULT), FToB) || error("mesh $meshfile has no fault faces tagged $RS_FAULT")
    any(==(EARTH_SURFACE), FToB) || error("mesh $meshfile has no free-surface faces tagged $EARTH_SURFACE")

    # side of the fault of each block, from its centroid: 1 for x < 0 ("−" side), 2 for x > 0 ("+" side)
    EToDomain = [sum(verts[1, EToV[:, e]]) < 0 ? 1 : 2 for e = 1:nelems]

    # grid intervals per block in the local (q, r, s) directions, from the target spacings
    (Nq, Nr, Ns) = block_intervals(verts, EToV, dx, dx_far, lfault, Wf)
    check_conforming(Nq, Nr, Ns, FToE, FToLF, EToO)
    @printf("%d blocks, %d faces, %d grid points (dx = %.3g km near the fault, %.3g km far away)\n",
            nelems, nfaces, sum((Nq .+ 1) .* (Nr .+ 1) .* (Ns .+ 1)), dx, dx_far)

    # ---------------- operators ----------------
    OPTYPE = typeof(locoperator(2, 4, 4, 4, exact_mu, exact_lambda))
    lop = Dict{Int64, OPTYPE}()
    vstarts = Array{Int64, 1}(undef, nelems + 1)
    vstarts[1] = 1
    for e = 1:nelems
        vstarts[e+1] = vstarts[e] + (Nq[e]+1) * (Nr[e]+1) * (Ns[e]+1)
        (xt, yt, zt) = transfinite_blend_3D(verts[1, EToV[:, e]], verts[2, EToV[:, e]], verts[3, EToV[:, e]])
        metrics = create_metrics(SBPp, Nq[e], Nr[e], Ns[e], exact_lambda, exact_mu, xt, yt, zt)
        lop[e] = locoperator(SBPp, Nq[e], Nr[e], Ns[e], exact_mu, exact_lambda, metrics, FToB[EToF[:, e]])
    end
    for e = 1:nelems
        lop[e].neighborZ .= neighbor_face_penalties(lop, e, FToB, EToF, FToE, FToLF, EToO)
    end

    Mo = global_operator(lop, vstarts, FToB, FToE, FToLF, EToO, EToS, Nq, Nr, Ns)
    Hblock = blockdiag([lop[e].H̃ for e in 1:nelems]...)
    H̃ = blockdiag(Hblock, Hblock, Hblock)
    Kmat = -H̃ * Mo
    (A, Pl) = build_linear_solver(Kmat, solver, lop, vstarts)   # LU, CG, CG_IC, or CG_AMG

    FToδstarts = bcstarts(FToB, FToE, FToLF, (RS_FAULT, VP_FAULT), Nq, Nr, Ns)
    FToFREEstarts = bcstarts(FToB, FToE, FToLF, EARTH_SURFACE, Nq, Nr, Ns)
    VNp = vstarts[nelems+1] - 1
    δNp = FToδstarts[nfaces+1] - 1
    FREENp = FToFREEstarts[nfaces+1] - 1

    # ---------------- boundary and interface data ----------------
    # remote boundaries: rigid-body motion of each side along strike (+y on the "+" side)
    function creep(x, y, z, t, e, EToDomain)
        Z = 0 .* x .+ 0 .* y .+ 0 .* z
        s = EToDomain[e] == 2 ? 1.0 : -1.0
        uy = (s * Vp / 2 * t) .+ Z
        return [Z uy Z]
    end
    bc_Dirichlet = (lf, x, y, z, e, δ, t, EToDomain) -> creep(x, y, z, t, e, EToDomain)
    bc_Neumann   = (lf, x, y, z, nx, ny, nz, e, δ, t, EToDomain) -> [zeros(size(x)) zeros(size(x)) zeros(size(x))]

    in_jump = (lf, x, y, z, e, δ, t, EToDomain) -> begin
        f = EToF[lf, e]
        if EToS[lf, e] == 1
            return -δ[FToδstarts[f]:(FToδstarts[f+1]-1), :]
        else
            ori = EToO[lf, e]
            ori == (true, true, true) && return δ[FToδstarts[f]:(FToδstarts[f+1]-1), :]
            em = FToE[1, f]; fm = FToLF[1, f]
            (n1, n2) = fm <= 2 ? (Nr[em]+1, Ns[em]+1) : fm <= 4 ? (Nq[em]+1, Ns[em]+1) : (Nq[em]+1, Nr[em]+1)
            perm = zeros(Int, n1*n2)
            for jj in 1:n2, ii in 1:n1
                k = ii + n1*(jj - 1)
                if ori[1]
                    ni = ori[2] ? ii : n1 - ii + 1; nj = ori[3] ? jj : n2 - jj + 1
                    perm[k] = ni + n1*(nj - 1)
                else
                    ni = ori[2] ? jj : n2 - jj + 1; nj = ori[3] ? ii : n1 - ii + 1
                    perm[k] = ni + n2*(nj - 1)
                end
            end
            return δ[FToδstarts[f] .+ invperm(perm) .- 1, :]
        end
    end

    # initial elastic solve (zero slip at t = 0)
    t = 0.0
    b = zeros(VNp, 3)
    δ = zeros(δNp, 2)
    for e = 1:nelems
        loc_bdry_vec2!((@view b[vstarts[e]:vstarts[e+1]-1, :]), lop[e], FToB[EToF[:, e]], EToF, FToE, FToLF,
                       bc_Dirichlet, bc_Neumann, in_jump, (e, δ, t, EToDomain))
    end
    U = zeros(length(b))
    linear_solve!(U, A, vec(b), solver, Pl, cg_reltol)
    u = U[1:VNp]; v = U[VNp+1:2VNp]; w = U[2VNp+1:end]

    # ---------------- fault parameters and initial conditions ----------------
    RSa = zeros(δNp)
    DRs = fill(L, δNp)
    τd0 = zeros(δNp); τh0 = zeros(δNp); σ0 = fill(σn, δNp)
    Vamp = fill(Vinit, δNp)
    ψ = fill(f0 + b0 * log(V0 / Vinit), δNp)        # θ = L/Vinit everywhere
    # The code's slip is δ = u(plus side of the face) − u(minus side), with tangents ŝ, ê built from
    # the minus-side normal. Right-lateral slip (the x > 0 side moving in +x2) therefore has
    # δ_h = sR ê_y |s2|, where sR = +1 if the minus side of the face is the x < 0 block and −1 otherwise.
    sR = zeros(δNp); ey = zeros(δNp)
    Vcreep_d = zeros(δNp); Vcreep_h = zeros(δNp)
    for f = 1:nfaces
        FToB[f] ∈ (RS_FAULT, VP_FAULT) || continue
        (e1, _) = FToE[:, f]; (lf1, _) = FToLF[:, f]
        yf = lop[e1].facecoord[2][lf1]; zf = lop[e1].facecoord[3][lf1]
        rng = FToδstarts[f]:(FToδstarts[f+1]-1)
        (_, _, _, _, ey_f, _) = fault_tangents(lop[e1].nx[lf1], lop[e1].ny[lf1], lop[e1].nz[lf1])
        sR[rng] .= EToDomain[e1] == 1 ? 1.0 : -1.0
        ey[rng] .= ey_f
        Vcreep_h[rng] .= sR[rng] .* ey_f .* Vp
        for n = 1:length(rng)
            k = rng[n]
            x2 = yf[n]; x3 = -zf[n]
            r = max(abs(x3 - hs - ht - H/2) - H/2, abs(x2) - l/2) / ht
            RSa[k] = r <= 0 ? a0 : (r < 1 ? a0 + r * (amax - a0) : amax)
            nuc = (-l/2 <= x2 <= -l/2 + wnuc) && (hs + ht <= x3 <= hs + ht + wnuc)
            Vk = Vinit
            if nuc
                DRs[k] = Lnuc
                Vk = Vi
            end
            # pre-stress in the right-lateral direction
            τ0 = σn * RSa[k] * asinh(Vk / (2V0) * exp((f0 + b0 * log(V0 / Vinit)) / RSa[k])) + η * Vk
            τh0[k] = sR[k] * ey[k] * τ0
            Vamp[k] = Vk
        end
    end
    any(sR .< 0) && @warn "some fault faces have the x > 0 block on the minus side; the sign conversion to benchmark quantities differs on those faces"
    Δτd = zeros(δNp); Δτh = zeros(δNp); Δσ = zeros(δNp)
    τd = τd0 .+ Δτd; τh = τh0 .+ Δτh; σ = σ0 .+ Δσ
    V_0 = copy(Vamp)

    ψδ = zeros(3δNp)
    ψδ[1:δNp] .= ψ

    # surface displacements
    u1 = zeros(FREENp, 1); u2 = zeros(FREENp, 1); u3 = zeros(FREENp, 1)
    compute_surface_displacements!(u1, u2, u3, u, v, w, nfaces, FToB, FToE, FToLF, vstarts, lop, FToFREEstarts)
    surface_coords = zeros(FREENp, 3)
    for f = 1:nfaces
        FToB[f] == EARTH_SURFACE || continue
        (e1, _) = FToE[:, f]; (lf1, _) = FToLF[:, f]
        rng = FToFREEstarts[f]:(FToFREEstarts[f+1]-1)
        surface_coords[rng, 1] .= lop[e1].facecoord[1][lf1]
        surface_coords[rng, 2] .= lop[e1].facecoord[2][lf1]
        surface_coords[rng, 3] .= lop[e1].facecoord[3][lf1]
    end

    # ---------------- stations (benchmark coordinates (x1, x2, x3) → code (x1, x2, −x3)) ----------------
    stations_locations = [0.0 -36.0   0.0
                          0.0 -16.0   0.0
                          0.0   0.0   0.0
                          0.0  16.0   0.0
                          0.0  36.0   0.0
                          0.0 -24.0 -10.0
                          0.0 -16.0 -10.0
                          0.0   0.0 -10.0
                          0.0  16.0 -10.0
                          0.0   0.0 -22.0]
    stations = setupfaultstations(stations_locations, lop, FToB, FToE, FToLF, (RS_FAULT, VP_FAULT))
    fault = setupfaultcoord(lop, FToB, FToE, FToLF, (RS_FAULT, VP_FAULT), 90.0)

    # off-fault stations on the free surface. The benchmark also has stations at x3 = 10 km
    # ((x1, x2) = (8, 0), (16, 0), (32, 0)); setup_off_faultstations only searches the free
    # surface, so those are not included here.
    offfault_stations_locations = [ 8.0 -16.0 0.0
                                    8.0   0.0 0.0
                                    8.0  16.0 0.0
                                   16.0   0.0 0.0
                                   32.0   0.0 0.0
                                   48.0   0.0 0.0]
    offfault_stations = setup_off_faultstations(offfault_stations_locations, lop, FToB, FToE, FToLF, EARTH_SURFACE)

    # resolution of the frictional length scales (VW region)
    Λ0 = μ * L / (b0 * σn)
    hstar = (π/2) * μ * b0 * L / (σn * (b0 - a0)^2)
    @printf("Λ0 = %.3f km, h* = %.3f km\n", Λ0, hstar)

    (bD, Bδ) = build_rhs_operators(lop, vstarts, FToB, EToF, FToE, FToLF, bc_Dirichlet, bc_Neumann,
                                   in_jump, EToDomain, δNp)
    TO = precompute_traction_ops(lop, FToB, FToE, FToLF, EToF, EToO, FToδstarts, Nq, Nr, Ns; correction = true)

    odeparam = (reject_step = [false], bD = bD, Bδ = Bδ, TO = TO,
                Vp = Vp, Vcreep_d = Vcreep_d, Vcreep_h = Vcreep_h,   # creep at Vp in the right-lateral direction
                A = A, solver = solver, Pl = Pl, cg_reltol = cg_reltol,
                lop = lop, EToF = EToF, EToS = EToS, FToE = FToE, FToLF = FToLF, EToO = EToO, FToB = FToB,
                FToδstarts = FToδstarts, FToFREEstarts = FToFREEstarts, EToDomain = EToDomain,
                b = b, U = U, u = u, v = v, w = w, Vamp = Vamp,
                τd = τd, τh = τh, σ = σ, Δτd = Δτd, Δτh = Δτh, Δσ = Δσ,
                vstarts = vstarts, μshear = μ, RSa = RSa, RSb = b0, σmin = prm["σmin"], η = η,
                RSV0 = V0, τd0 = τd0, τh0 = τh0, σ0 = σ0, RSDc = DRs, RSf0 = f0,
                psi = 90.0, u1 = u1, u2 = u2, u3 = u3, Nq = Nq, Nr = Nr, Ns = Ns)

    tspan = (0, sim_years * year_seconds)
    prob = ODEProblem(odefun_BP5, ψδ, tspan, odeparam)

    function stepcheck(_, p, _)
        if p.reject_step[1]
            p.reject_step[1] = false
            println("reject")
            return true
        end
        return false
    end

    cb = SavingCallback((ψδ, t, i) -> savedatafields(ψδ, t, i, stations, offfault_stations, fault, surface_coords, V_0,
                                                     FToδstarts, odeparam,
                                                     pth*"BP5_N_", pth*"off_fault_BP5_N_", pth*"Slipd_BP5_", pth*"Sliph_BP5_",
                                                     10year_seconds),
                        SavedValues(Float64, Float64))

    ψ_abstol = 1e-6; ψ_reltol = 1e-6
    δ_abstol = 1e-8; δ_reltol = 1e-8
    abstol_vec = [fill(ψ_abstol, δNp); fill(δ_abstol, 2δNp)]
    reltol_vec = [fill(ψ_reltol, δNp); fill(δ_reltol, 2δNp)]

    sol = solve(prob, Tsit5(); isoutofdomain = stepcheck, dt = 1,
                abstol = abstol_vec, reltol = reltol_vec, save_everystep = false,
                internalnorm = (x, _) -> norm(x, Inf), callback = cb)
    return sol
end

S = main();
