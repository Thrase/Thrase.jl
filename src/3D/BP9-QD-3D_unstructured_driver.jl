# On an unstructured mesh of hexes:
# Geometry set up for BP9-QD-3D: dipping fault,  friction fault down dip to xd = 40km, then steady sliding
# 30 degree thrust fault.

using Thrase
using LinearAlgebra
using OrdinaryDiffEq
using DiffEqCallbacks
using DelimitedFiles
using Dates
using Plots
using IterativeSolvers

do_plotting = false # Turn on if you want to plot the grid

const year_seconds = 31556926
global const ctr = Ref{Int64}(1) 

# parameters distinguishing RS fault from slowly creeping section from Earth's surface.
const RS_FAULT = 7
const VP_FAULT = 8
const EARTH_SURFACE = 3

include("ops_BP9-QD-3D_unstructured.jl")
include("utils_3D.jl")
include("transfinite.jl")
include("skeleton_meshplot.jl")
include("odefun_BP9-QD-3D_unstructured.jl")

# Before running this script, type
# localARGS = ["./examples/bp9-qd-3D_unstructured.dat"]
# on command line 

function main()
    ### input parameters
    (pth, meshfile, Nx, Ny, Nz, sim_years, Vp, psi, ρ, ν, cs, ρw, g, c, σmin, zh, 
    RSamin, RSamax, RSb, RSDc,
    RSf0, RSV0, RSVinit, RSH ,RSHt, RSw, RSWf, SBPp, solver, cg_reltol) = read_params_3D(localARGS[1])

    try
        mkdir(pth)
    catch
        # folder already exists so make a new one.
        pth = pth*string(now())*"/"
        mkdir(pth)
    end

    # write input file to output folder
    source_pth = localARGS[1]
    idx = findlast('/', source_pth)
    filename = source_pth[idx+1:end]  
    destination_pth = joinpath(pth, filename)
    cp(source_pth, destination_pth, force=true)


    # Define shear modulus μ and radiation damping η
    μ = cs^2 * ρ 
    μshear = cs^2 * ρ
    η = μ / (2 * cs)

    # constant material properties
    function exact_mu(x, y, z)
        return μ .+ 0 .* x
    end

    function exact_lambda(x, y, z)
        return 2 .* μ .* ν ./ (1 .- 2 .* ν) .+ 0 .* x
    end

   # Read in the unstructured mesh input file:
   (verts, EToV, EToF, FToB, EToDomain) = read_inp_3d("meshes/"*meshfile)


    # number of elements and faces
    (nelems, nfaces) = (size(EToV, 2), size(FToB, 1))
    @show (nelems, nfaces)

    # TODO: add assertions that lengthscales are sufficiently resolved.

    # Set grid points in each direction on each element in logical space - Nx and Ny read from input file.
    # currently we use the same number of nodes on each element.
    @show Nx, Ny, Nz
    EToN0 = zeros(Int64, 3, nelems)
    EToN0[1, :] .= Nx
    EToN0[2, :] .= Ny 
    EToN0[3, :] .= Nz 
    
    Nq = EToN0[1, :] 
    Nr = EToN0[2, :] 
    Ns = EToN0[3, :]

    # Possible overwrite: Grid intervals per element and local direction (q, r, s), for meshes/BP9-3D_12blocks_30degreeDip.inp.
    # 1 km on the rate-and-state patch (down-dip N = 40 over 40 km, along strike N = 100 over 100 km);
    # coarser elsewhere: across strike N = 32 (4 km), end columns N = 20 (3.9 km), deep layer N = 54 (4 km).
    # EToN0 = Integer.([ 54 100  32  20 100  40  54 100  54  20  40  20;
    #           32  32  20  32  40  20  32  32  32  32  32  32;
    #           20  54  54  40  32  32  20  54  20  40 100  40] ./ 2)
    # Nq = EToN0[1, :]
    # Nr = EToN0[2, :]
    # Ns = EToN0[3, :]
    
    # Plot the grid
  
    if do_plotting
       skeleton_mesh(verts, EToV)
    end
   

    # Secondary Grid Arrays:
    (FToE, FToLF, EToO, EToS) = connectivityarrays(EToV, EToF)

    ######### create local operators on each block/element by applying coordinate transform
    # Create an empty dictionary to store the operators;
    # index via element number, return structure containing local ops.
    OPTYPE = typeof(locoperator(2, 16, 16, 16, exact_mu, exact_lambda))
    lop = Dict{Int64, OPTYPE}()


    # Global indices corresponding to vertices as you move through blocks/elements
    vstarts = Array{Int64, 1}(undef, nelems + 1)
    vstarts[1] = 1   # start at 1. 


    # Loop over the blocks/elements and create local operators:
    for e = 1:nelems
        Np = (Nq[e]+1)*(Nr[e]+1)*(Ns[e]+1)  # total number of volume points on each element
        vstarts[e+1] = vstarts[e] + Np # fill in vstarts

        # DOMAIN: ordered pairs that define the physical domain
        xcorners = verts[1, EToV[:, e]] 
        ycorners = verts[2, EToV[:, e]]
        zcorners = verts[3, EToV[:, e]]

        (xt, yt, zt) = transfinite_blend_3D(xcorners, ycorners, zcorners)
        metrics = create_metrics(SBPp, Nq[e], Nr[e], Ns[e], exact_lambda, exact_mu, xt, yt, zt) # create coordinate transform

        ###################################################################### 
        # create local finite difference operators on computational domain:
        lop[e] = locoperator(SBPp, Nq[e], Nr[e], Ns[e], exact_mu, exact_lambda, metrics, FToB[EToF[:, e]]) 

    end

    #Calculate neighboring penalty parameters and add to lop 
    for e = 1:nelems
        lop[e].neighborZ  .= neighbor_face_penalties(lop, e, FToB, EToF, FToE, FToLF, EToO)
    end

    # Assemble the global volume operator and make SPD:
    Mo = global_operator(lop, vstarts, FToB, FToE, FToLF, EToO, EToS, Nq, Nr, Ns)
    Hblock = blockdiag([lop[e].H̃ for e in 1:length(lop)]...)
    H̃ = blockdiag(Hblock, Hblock, Hblock)

    # Global stiffness matrix (SPD) and the linear solver chosen in the input file:
    #   solver = LU : sparse LU factorization computed once here; each solve is then two triangular solves.
    #   solver = CG : conjugate gradient with a diagonal (Jacobi) preconditioner, warm-started from the
    #                 previous displacement; stops when ‖r‖ ≤ cg_reltol*‖b‖.
    Kmat = -H̃*Mo
    solver = uppercase(solver)
    if solver == "LU"
        A = lu(Kmat)
        Pl = nothing
    elseif solver == "CG"
        A = Kmat
        Pl = Diagonal(diag(Kmat))
    else
        error("solver = $solver in the input file; must be LU or CG")
    end
    println("linear solver: ", solver, solver == "CG" ? " (reltol = $cg_reltol)" : "")
   
    # Get a unique array indices for the faces corresponding to the fault/jump interface
    FToδstarts = bcstarts(FToB, FToE, FToLF, (RS_FAULT, VP_FAULT), Nq, Nr, Ns)

    
    # Get unique array indices for the faces corresponding to Earth's free surface
    FToFREEstarts = bcstarts(FToB, FToE, FToLF, EARTH_SURFACE, Nq, Nr, Ns)

    # Compute the total number of volume and fault/jump (δ) points and points along free surface.
    VNp = vstarts[nelems+1]-1
    δNp = FToδstarts[nfaces+1]-1
    FREENp = FToFREEstarts[nfaces+1]-1

    # Set boundary data functions:
    #{{{ Compute the boundary/interface functions:
    #TODO: check for 3D
    function creep(x,y,z,t, e, EToDomain)
        Z = 0 .* x .+ 0 .* y .+ 0 .* z # to make output the right size
        if EToDomain[e] == 1 # left hand side of fault; could improve
            return [(Vp/2).*t*cosd(psi).+Z  Z  -(Vp/2).*t*sind(psi).+Z]
        elseif EToDomain[e] == 2
            return [-(Vp/2).*t*cosd(psi).+Z  Z  (Vp/2).* t*sind(psi).+Z]
        else
            error("shouldn't get here")
        end
            
    end
 
    #TODO remove θ dependency from mms tests
    bc_Dirichlet = (lf, x, y, z, e, δ, t, EToDomain) -> creep(x,y,z,t,e,EToDomain)
    bc_Neumann   = (lf, x, y, z, nx, ny, nz, e, δ, t, EToDomain) -> [zeros(size(x)) zeros(size(x)) zeros(size(x))]

   in_jump      = (lf, x, y, z, e, δ, t, EToDomain) -> begin
      # δ is plus side minus minus side (opposite of A&D)
      f = EToF[lf, e]  # Get global face number
      if EToS[lf, e] == 1  # minus side — always canonical orientation
        return -δ[FToδstarts[f]:(FToδstarts[f+1]-1), :]
      else                  # plus side
        ori = EToO[lf, e]   # Tuple{Bool,Bool,Bool}
  
        if ori == (true, true, true)
          return  δ[FToδstarts[f]:(FToδstarts[f+1]-1), :]
        else                # reversed orientation — full 2D face permutation
          em = FToE[1, f]
          fm = FToLF[1, f]  # local face of minus element — determines face grid size
          
          # face dimensions in minus-side ordering
          if fm <= 2
            n1, n2 = Nr[em]+1, Ns[em]+1
          elseif fm <= 4
            n1, n2 = Nq[em]+1, Ns[em]+1
          else
            n1, n2 = Nq[em]+1, Nr[em]+1
          end
          
          perm = zeros(Int, n1*n2)
          for jj in 1:n2, ii in 1:n1
            k = ii + n1*(jj - 1)
            if ori[1]
              ni = ori[2] ? ii : n1 - ii + 1
              nj = ori[3] ? jj : n2 - jj + 1
              perm[k] = ni + n1*(nj - 1)
            else
              ni = ori[2] ? jj : n2 - jj + 1
              nj = ori[3] ? ii : n1 - ii + 1
              perm[k] = ni + n2*(nj - 1)
            end
          end
          
          return δ[FToδstarts[f] .+ invperm(perm) .- 1, :]
        end
      end
    end


    # initial time and rhs b of linear system (i.e. u = A\b)
    t = 0
    b = zeros(VNp, 3) # horizontal, vertical component contributions

    # initial slip vector
    δ = zeros(δNp, 2) # up-dip followed by horizontal
 
    # fill in initial boundary data into b
    
      for e = 1:nelems
        # b also multiplied by -H̃
        loc_bdry_vec2!((@view b[vstarts[e]:vstarts[e+1]-1, :]), lop[e], FToB[EToF[:,e]], EToF, FToE, FToLF, bc_Dirichlet, bc_Neumann, in_jump, (e, δ, t, EToDomain))
    end
   
    # Iterative Solve:
   
    # To check for SPD:
    # @show extrema(A-A')
    # F = eigen(Matrix(A))
    # @show F.values
    
    U = zeros(length(b))
    linear_solve!(U, A, vec(b), solver, Pl, cg_reltol)
    u = U[1:VNp]
    v = U[VNp+1:2VNp]
    w = U[2VNp+1:end]


    # urng1 = vstarts[1]:(vstarts[1+1]-1)
    # urng2 = vstarts[2]:(vstarts[2+1]-1)
    # urng = [urng1, urng2]
    # plot_surface_vectorfield(lop, FToB, FToE, FToLF, u, v, w, urng)


    # initialize backgrounds stresses and changes in stress due to quasi-static deformation:
    Δτd = zeros(δNp)
    Δτh = zeros(δNp)
    Δσ = zeros(δNp)
    τd0 = zeros(δNp)
    τh0 = zeros(δNp)
    σ0 = zeros(δNp)
    p0 = zeros(δNp)

    # Assemble fault variables/data
    fault_nodes = zeros(δNp)
    RSa = zeros(δNp)
    DRs = fill(RSDc, δNp)  # critical slip distance, per node
       
    θ = zeros(δNp)
           

    # initial surface displacements
    u1 = zeros(FREENp, 1) # horizontal
    u2 = zeros(FREENp, 1) # horizontal
    u3 = zeros(FREENp, 1) # vertical
  

    # fill in surface displacements:
    #TODO: edit for 3D - so far havne't changed this at all
    compute_surface_displacements!(u1, u2, u3, u, v, w, nfaces, FToB, FToE, FToLF, vstarts, lop, FToFREEstarts)

    surface_coords = zeros(FREENp, 3)
    for f = 1:nfaces 
        if FToB[f] ∈ EARTH_SURFACE
            (e1, _) = FToE[:, f]
            (lf1, _) = FToLF[:, f]

            xs = lop[e1].facecoord[1][lf1]
            ys = lop[e1].facecoord[2][lf1]
            zs = lop[e1].facecoord[3][lf1]
            
           
                Frng = FToFREEstarts[f]:(FToFREEstarts[f+1]-1)
                for n = 1:length(Frng)
                    surface_coords[Frng[n], 1] = xs[n] #TODO: Not sure what to do here in edit for 3D?
                    surface_coords[Frng[n], 2] = ys[n] #TODO: Not sure what to do here in edit for 3D?
                    surface_coords[Frng[n], 3] = zs[n] #TODO: Not sure what to do here in edit for 3D?

                end
        
        end
    end
                
   
   
    for f = 1:nfaces
        if FToB[f] ∈ (RS_FAULT, VP_FAULT)
        (e1, _) = FToE[:, f]
        (lf1, _) = FToLF[:, f]
        xf = lop[e1].facecoord[1][lf1]
        yf = lop[e1].facecoord[2][lf1]
        zf = lop[e1].facecoord[3][lf1]
        xdf = zf ./ sind(psi) 
        δrng = FToδstarts[f]:(FToδstarts[f+1]-1)
        l  = 60.0  # along-strike length of VW patch [km], per benchmark
        hs =  2.0  # nucleation zone offset [km], applied in both depth and along-strike
        for n = 1:length(δrng)

            xd = -xdf[n]          # down-dip distance X₁ [km], positive going deeper
            x2 = abs(yf[n])       # |x₂|, along-strike distance from fault center [km]

            # Ω_VW = (0 ≤ xd ≤ H) ∩ (|x2| ≤ l/2) and Ω_1 = (0 ≤ xd ≤ H + ht) ∩ (|x2| ≤ (l + ht)/2):
            # no transition at the surface; the transition is ht wide down dip (H to H + ht)
            # and ht/2 wide along strike (l/2 to (l + ht)/2)
            depth_r  = (xd - RSH) / RSHt
            strike_r = (x2 - l/2) / (RSHt/2)
            r = max(depth_r, strike_r)

            if r <= 0.0
                RSa[δrng[n]] = RSamin                           # Ω_VW
            elseif r < 1.0
                RSa[δrng[n]] = RSamin + r * (RSamax - RSamin)  # Ω_transition
            else
                RSa[δrng[n]] = RSamax                          # Ω_VS
            end
            # Nucleation zone: w×w square at negative-x₂ end of VW patch, offset hs in both directions
            in_nucleation = (xd       >= hs)          && (xd       <= hs + RSw) &&
                            (yf[n]    >= -l/2 + hs)   && (yf[n]    <= -l/2 + hs + RSw)
            if in_nucleation
                DRs[δrng[n]] = 0.045
            end
            fault_nodes[δrng[n]] = xdf[n]

            x3 = -zf[n]
            if x3 <= zh
                p0[δrng[n]] = ρw*g*x3
                σ0[δrng[n]]  =  (ρ - ρw)*g*x3
            else
                p0[δrng[n]] = ρw*g*zh + ρ*g*(x3-zh)
                σ0[δrng[n]]  =  (ρ - ρw)*g*zh
            end
        
            τd0[δrng[n]] = c .* σ0[δrng[n]]
            τh0[δrng[n]] = 0

            θ[δrng[n]] = (DRs[δrng[n]] ./ RSV0)
           

        end
    end
    end
    

    #  p = plot_RSa(RSa, lop, FToB, FToE, FToLF, FToδstarts, nfaces, psi)
    #  display(p)
 
    # Calculate total shear/normal stress at t = 0:
    τd = τd0 .+ Δτd
    τh = τh0 .+ Δτh
    σ  = σ0  .+ Δσ
    
    # Initialize psi version of state variable
    ψ = RSf0 .+ RSb .* log.(RSV0 .* θ ./ DRs)
    
    # Set initial down-dip slip rate (this cannot be set independently, it must be consistent with θ and ψ)
    # (horizontal slip rate 0)
    V_0 = Vp .* ones(δNp)
    Vamp = V_0

   
    # Set initial condition for index 1 DAE - this is a stacked vector containing ψ, followed by slip (two components with order: updip then horizontal)
    ψδ = zeros(3δNp)
    ψδ[1:δNp] .= ψ              # state variable
    ψδ[δNp+1:2δNp] .=  δ[:, 1]   # updip, fault parallel jump
    ψδ[2δNp+1:3δNp] .= δ[:, 2]   # horizontal, fault parallel jump

    # Set fault station locations every 2.5km down-dip) specified in benchmark (x_1, x_3); x_2 = 0 in 2D problem
    xd = [0 0 0 0 0 10 10 10 10 22]
    stations_locations = [xd[1]*cosd(psi) -36.0 -xd[1]*sind(psi)
                            xd[2]*cosd(psi) -16.0 -xd[2]*sind(psi)
                            xd[3]*cosd(psi)   0.0 -xd[3]*sind(psi)
                            xd[4]*cosd(psi)  16.0 -xd[4]*sind(psi)
                            xd[5]*cosd(psi)  36.0 -xd[5]*sind(psi)
                            xd[6]*cosd(psi) -24.0 -xd[6]*sind(psi)
                            xd[7]*cosd(psi) -16.0 -xd[7]*sind(psi)
                            xd[8]*cosd(psi)   0.0 -xd[8]*sind(psi)
                            xd[9]*cosd(psi)  16.0 -xd[9]*sind(psi)
                            xd[10]*cosd(psi)  0.0 -xd[10]*sind(psi)
                        ]

     
    stations = setupfaultstations(stations_locations, lop, FToB, FToE, FToLF,
                                (RS_FAULT, VP_FAULT))

    fault = setupfaultcoord(lop, FToB, FToE, FToLF,
                                (RS_FAULT, VP_FAULT), psi) 


    # Setup off-fault station locations as specified in benchmark for 3D problem
        offfault_stations_locations = [8.0 -16.0 0 
                         8.0 0.0  0.0
                         8.0 16.0 0.0
                         16.0 0.0 0.0
                         32.0 0.0 0.0
                        -8.0 -16.0 0.0
                        -8.0 0.0 0.0
                        -8.0 16.0 0.0
                        -16.0 0.0 0.0
                        -32.0 0.0 0.0
                          8.0 0.0 -10.0     # x3 = 10 km depth in the spec (x3 positive down) is z = -10 here
                          16.0 0.0 -10.0
                          32.0 0.0 -10.0
                        -8.0 0.0 -10.0
                        -16.0 0.0 -10.0
                        -32.0 0.0 -10.0
                        ]

  
    #TODO: update for 3D
    offfault_stations = setup_off_faultstations(offfault_stations_locations, lop, FToB, FToE, FToLF,
                                EARTH_SURFACE)




    # Length scales that need to be resolved by grid:
    Λ0 = μ .* RSDc ./ (RSb .* σ)
    hstar = (π/2) .* μ .* RSb .* RSDc ./ (σ .* (RSb .- RSa) .^ 2)
   
    # Precompute the right-hand side map b(t, δ) = t*bD + Bδ*[δ_d; δ_h]
    (bD, Bδ) = build_rhs_operators(lop, vstarts, FToB, EToF, FToE, FToLF, bc_Dirichlet, bc_Neumann,
                                   in_jump, EToDomain, δNp)
   
    # Precompute the fault traction operators:
    TO = precompute_traction_ops(lop, FToB, FToE, FToLF, EToF, EToO, FToδstarts, Nq, Nr, Ns; correction = true)

    # set up parameters sent to the right hand side of the DAE:
    odeparam = (reject_step = [false],
    bD = bD,
    Bδ = Bδ,
    TO = TO,
    Vp=Vp,
    A = A,
    solver = solver,
    Pl = Pl,
    cg_reltol = cg_reltol,
    lop=lop,
    EToF=EToF,
    EToS=EToS,
    FToE=FToE,
    FToLF=FToLF,
    EToO=EToO,
    FToB=FToB,
    FToδstarts=FToδstarts,
    FToFREEstarts = FToFREEstarts,
    EToDomain = EToDomain,
    b = b,
    U = U,
    u = u,
    v = v,
    w = w,
    Vamp = Vamp,
    τd=τd,
    τh = τh,
    σ=σ,
    Δτd = Δτd,
    Δτh = Δτh,
    Δσ = Δσ,
    vstarts=vstarts,
    μshear=μshear,
    RSa=RSa,
    RSb=RSb,
    σmin=σmin,
    η=η,
    RSV0=RSV0,
    τd0=τd0,
    τh0=τh0,
    σ0 = σ0, 
    RSDc=DRs,
    RSf0=RSf0,
    psi = psi,
    u1 = u1,
    u2 = u2,
    u3 = u3,
    Nq = Nq,
    Nr = Nr,
    Ns = Ns
    )

    # Set time span over which to solve the DAE:
    tspan = (0, sim_years * year_seconds)

    # Set up right-hand-side corresponding to DAE
    prob = ODEProblem(odefun, ψδ, tspan, odeparam)
 
    function stepcheck(_, p, _)
        if p.reject_step[1]
        p.reject_step[1] = false
        println("reject")
        return true
        end
        return false
    end
         

    # Set call-back function so that fields are written to text file after successful time step only.
    cb = SavingCallback((ψδ, t, i)->savedatafields(ψδ, t, i, stations, offfault_stations, fault, surface_coords, V_0, 
                                                    FToδstarts, odeparam,
                                                    pth*"BP9_N_$(Nr[1])_", pth*"off_fault_BP9_N_$(Nr[1])_", pth*"Slipd_BP9_N_$(Nr[1])_", pth*"Sliph_BP9_N_$(Nr[1])_", 10year_seconds),
                        SavedValues(Float64, Float64))

    # Error tolerances per component of ψδ = [ψ; δd; δh].
    # Slip errors turn into stress errors k*ε, with k largest at the fault corners (~μ/h times
    # several penalties), so slip gets much tighter tolerances than the state variable ψ.
    ψ_abstol = 1e-6;  ψ_reltol = 1e-6
    δ_abstol = 1e-8; δ_reltol = 1e-8
    abstol_vec = [fill(ψ_abstol, δNp); fill(δ_abstol, 2δNp)]
    reltol_vec = [fill(ψ_reltol, δNp); fill(δ_reltol, 2δNp)]

    integrator = Tsit5()

    sol = solve(prob, integrator; isoutofdomain=stepcheck, dt=1,
                abstol = abstol_vec, reltol = reltol_vec, save_everystep=false, #gamma = 0.05,
                internalnorm=(x, _)->norm(x, Inf), callback=cb)
                
    return sol
end 
        

S = main();

# TODO: update slip profile plots for 3D
# example of how to plot slip contours (uncomment if desired):
# pth = "output/bp9-unstructured/2026-07-29T10:51:01.351/Slip_BP9_N_20_.dat"
# plot_slip(pth)

# examples of how to plot times series of shear stress:
# pth = "output/bp9-unstructured/2026-07-29T10:51:01.351/BP9_N_20_0.0_0.0.dat"
# plot_fault_time_series("slip_rate", pth)
