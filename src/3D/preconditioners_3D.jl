# preconditioners_3D.jl
#
# Linear solvers for the SPD elasticity system K U = b, with K = −H̃ M (assembled in the drivers).
# Select with "solver = ..." in the input file:
#   LU      sparse LU factorization, computed once (direct solve)
#   CG      conjugate gradient, Jacobi (diagonal) preconditioner
#   CG_IC   conjugate gradient, limited-memory incomplete Cholesky (LDLᵀ) preconditioner
#           (LimitedLDLFactorizations.jl; IC_MEMORY extra entries per column are kept)
#   CG_AMG  conjugate gradient, smoothed-aggregation algebraic multigrid preconditioner
#           (AlgebraicMultigrid.jl), given the six rigid-body modes as near-nullspace vectors
#
# CG_IC and CG_AMG need the packages:
#   julia> ] add LimitedLDLFactorizations AlgebraicMultigrid
# They are loaded only when selected, so LU and CG work without them.

const IC_MEMORY = 10   # extra nonzeros per column kept in the incomplete factor (more = stronger, more memory)

# Six rigid-body modes of the 3D elasticity operator (3 translations, 3 rotations), in the
# global ordering [u on all blocks; v on all blocks; w on all blocks].
function rigid_body_modes(lop, vstarts)
    nelems = length(lop)
    VNp = vstarts[nelems+1] - 1
    x = zeros(VNp); y = zeros(VNp); z = zeros(VNp)
    for e = 1:nelems
        rng = vstarts[e]:(vstarts[e+1]-1)
        x[rng] .= lop[e].coord[1][:]
        y[rng] .= lop[e].coord[2][:]
        z[rng] .= lop[e].coord[3][:]
    end
    x .-= sum(x) / VNp; y .-= sum(y) / VNp; z .-= sum(z) / VNp   # center for conditioning
    B = zeros(3VNp, 6)
    iu = 1:VNp; iv = VNp+1:2VNp; iw = 2VNp+1:3VNp
    B[iu, 1] .= 1                                   # translations
    B[iv, 2] .= 1
    B[iw, 3] .= 1
    B[iu, 4] .= -y; B[iv, 4] .= x                   # rotation about z
    B[iv, 5] .= -z; B[iw, 5] .= y                   # rotation about x
    B[iu, 6] .= z;  B[iw, 6] .= -x                  # rotation about y
    return B
end

# Returns (A, Pl): A is passed to linear_solve! (an LU factorization, or the matrix for CG) and
# Pl is the preconditioner (nothing for LU).
function build_linear_solver(Kmat, solver, lop, vstarts)
    solver = uppercase(solver)
    if solver == "LU"
        t = @elapsed A = lu(Kmat)
        println("linear solver: LU (factorization time $(round(t, digits = 2)) s)")
        return (A, nothing)
    elseif solver == "CG"
        println("linear solver: CG, Jacobi preconditioner")
        return (Kmat, Diagonal(diag(Kmat)))
    elseif solver == "CG_IC"
        @eval Main using LimitedLDLFactorizations
        t = @elapsed Pl = Base.invokelatest() do
            Main.LimitedLDLFactorizations.lldl(Kmat; memory = IC_MEMORY)
        end
        println("linear solver: CG, incomplete Cholesky preconditioner (memory = $IC_MEMORY, setup $(round(t, digits = 2)) s)")
        return (Kmat, Pl)
    elseif solver == "CG_AMG"
        @eval Main using AlgebraicMultigrid
        B = rigid_body_modes(lop, vstarts)
        t = @elapsed Pl = Base.invokelatest() do
            AMG = Main.AlgebraicMultigrid
            AMG.aspreconditioner(AMG.smoothed_aggregation(Kmat; B = B))
        end
        println("linear solver: CG, smoothed-aggregation AMG preconditioner (setup $(round(t, digits = 2)) s)")
        return (Kmat, Pl)
    else
        error("solver = $solver in the input file; must be LU, CG, CG_IC, or CG_AMG")
    end
end
