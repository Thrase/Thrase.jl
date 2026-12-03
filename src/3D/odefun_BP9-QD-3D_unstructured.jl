using Printf
using DelimitedFiles

# Solve A*U = b with the solver chosen in the input file. A is an LU factorization (solver = "LU")
# or the sparse SPD stiffness matrix (solver = "CG", preconditioned with Pl). For CG, U holds the
# initial guess on entry; on exit U holds the solution in both cases.
function linear_solve!(U, A, b, solver, Pl, reltol)
  if solver == "LU"
    ldiv!(U, A, b)
  else
    # invokelatest: the CG_IC / CG_AMG preconditioner packages are loaded at run time (preconditioners_3D.jl)
    _, ch = Base.invokelatest(IterativeSolvers.cg!, U, A, b; Pl = Pl, reltol = reltol, maxiter = length(b), log = true)
    println("  $(solver): $(ch.iters) iterations")
    ch.isconverged || @warn "CG did not converge in $(ch.iters) iterations"
  end
  return U
end


function odefun(dψV, ψδ, p, t)
  
  #@show t[end]
  RS_FAULT = 7
  VP_FAULT = 8


  reject_step = p.reject_step
  Vp = p.Vp
  A = p.A
  lop = p.lop
  EToF = p.EToF
  EToS = p.EToS
  FToE = p.FToE
  FToLF = p.FToLF
  EToO = p.EToO
  FToB = p.FToB
  FToδstarts = p.FToδstarts
  FToFREEstarts = p.FToFREEstarts
  EToDomain = p.EToDomain
  b = p.b
  u = p.u
  v = p.v
  w = p.w
  Vamp = p.Vamp
  τd = p.τd
  τh = p.τh
  σ = p.σ
  Δτd = p.Δτd
  Δτh = p.Δτh
  Δσ = p.Δσ
  vstarts = p.vstarts
  μshear = p.μshear
  RSa = p.RSa
  RSb = p.RSb
  σmin = p.σmin
  η = p.η
  RSV0 = p.RSV0
  τd0 = p.τd0
  τh0 = p.τh0
  σ0 = p.σ0
  RSDc = p.RSDc
  RSf0 = p.RSf0
  psi = p.psi
  U = p.U
  u1 = p.u1
  u2 = p.u2
  u3 = p.u3
  Nq = p.Nq 
  Nr = p.Nr 
  Ns = p.Ns

  nelems = length(lop)
  nfaces = size(FToE, 2)


    # Set boundary data functions:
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


  current_time = t ./ 31556926
  print("TIME [YRS] = $(current_time).\n")

  δNp = div(length(ψδ), 3)  

  ψ  = @view ψδ[        (1:δNp) ]
  δ1  = ψδ[  δNp .+ (1:δNp)]    # fault parallel jump
  δ2  = ψδ[  2*δNp .+ (1:δNp)]  # horizontal jump
  δ = [δ1 δ2]

  
  # right-hand side b(t, δ) = t*bD + Bδ*[δ_d; δ_h], precomputed in the driver
  # (replaces the element-by-element loc_bdry_vec2! assembly)
  vec(b) .= t .* p.bD .+ p.Bδ * [δ1; δ2]


  # solve for displacements everywhere in domain (LU or CG, set in the input file);
  # for CG the previous solution U is the initial guess
  Unew = copy(U)
  linear_solve!(Unew, A, vec(b), p.solver, p.Pl, p.cg_reltol)

  VNp = Integer(length(U)/3)

  U[:] = Unew[:]
  
  u[:] = Unew[1:VNp]
  v[:] = Unew[VNp+1:2VNp]
  w[:] = Unew[2VNp+1:3*VNp] 

  
  # fill in surface displacements:
  compute_surface_displacements!(u1, u2, u3, u, v, w, nfaces, FToB, FToE, FToLF, vstarts, lop, FToFREEstarts)

  # set up rates of change for state and slip
  dψ =  @view dψV[       (1:δNp) ]
  Vd  = @view dψV[ δNp .+ (1:δNp) ]   # up-dip slip rate
  Vh  = @view dψV[ 2*δNp .+ (1:δNp) ] # horiztonal slip rate

  dψ  .= 0 # initialize values to 0
  Vd  .= 0 # initialize values to 0
  Vh  .= 0 # initialize values to 0 

  # Update Δτ and Δσ (the shear/normal stress change due to quasi-static deformation):
  Δτd .= 0
  Δτh .= 0
  τd .= 0
  τh .= 0
  Δσ .= 0
  σ .= 0

  
  show_val = false
  for f = 1:nfaces
   
    if FToB[f] == RS_FAULT
      (e1, e2) = FToE[:, f]
      (lf1, lf2) = FToLF[:, f]
      δrng = FToδstarts[f]:(FToδstarts[f+1]-1)
      urng1 = vstarts[e1]:(vstarts[e1+1]-1)
      urng2 = vstarts[e2]:(vstarts[e2+1]-1)

      nxf1 = lop[e1].nx[lf1]
      nyf1 = lop[e1].ny[lf1]
      nzf1 = lop[e1].nz[lf1]
      sJ1 = lop[e1].sJ[lf1]

      nxf2 = lop[e2].nx[lf2]
      nyf2 = lop[e2].ny[lf2]
      nzf2 = lop[e2].nz[lf2]
      sJ2 = lop[e2].sJ[lf2]

      # compute tractions wrt to volume orientation; by default these include corrections
      (t1, t2, t3, t4, t5, t6)  = computetraction_pre(p.TO, f, u, v, w, urng1, urng2, δ, FToδstarts)
      
      # resolve tractions into shear and normal, these are still wrt volume orientation, not face:
  
      Δτd1 = -1 .* nzf1 .* t1 .+ 1 .* nyf1 .* t2  .+ nxf1 .* t3
      Δτh1 =  -1 .* t2
      Δσ1 = 1 .* (-nxf1 .* t1 .- nyf1 .* t2 .- nzf1 .* t3)

      Δτd2 = -1 .* nzf2 .* t4 .+ 1 .* nyf2 .* t5 .+ nxf2 .* t6
      Δτh2 = 1 .* t5
      Δσ2 = 1 .* (-nxf2 .* t4 .- nyf2 .* t5 .- nzf2 .* t6)
      
      # compute traction faces wrt to minus side face orientation:
      ori = EToO[lf2, e2]
      if ori == (true, true, true)
        @views Δτd[δrng] .= (Δτd1 .+ Δτd2) ./ 2
        @views Δτh[δrng] .= (Δτh1 .+ Δτh2) ./ 2
        @views Δσ[δrng]  .= (Δσ1  .+ Δσ2)  ./ 2
      else
        # compute face permutation from plus→minus ordering (same logic as in_jump)
        em = FToE[1, f]
        fm = FToLF[1, f]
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
        ip = invperm(perm)
        @views Δτd[δrng] .= (Δτd1 .+ Δτd2[perm]) ./ 2
        @views Δτh[δrng] .= (Δτh1 .+ Δτh2[perm]) ./ 2
        @views Δσ[δrng]  .= (Δσ1  .+ Δσ2[perm])  ./ 2
      end
 
  

      for n = 1:length(δrng)
        δn = δrng[n]
    
        τd[δn] = Δτd[δn] + τd0[δn]
        τh[δn] = Δτh[δn] + τh0[δn]
        σ[δn] = Δσ[δn] + σ0[δn]

        τamp = hypot.(τd[δn], τh[δn])

        if isnan(τamp)
          @show "reject"
          reject_step[1] = true
          return
        end
        VR = abs(τamp / η)
        VL = 0
        Vn = Vamp[δn]
        σnbar = max(σmin, σ[δn])
        (Vnew, ~, iter) = newtbndv((V) -> rateandstate(V, ψ[δn], σnbar,
                                                       τamp, η, RSa[δn],
                                                       RSV0),
                                   VL, VR, Vn; atolx=1e-12, rtolx=1e-12,
                                   ftol=1e-12)
       
        if show_val
          show_val = false
          #@show (ψ[δn], σ[δn], τ[δn], σ[δn], η, RSa[δn], RSV0)
        end
        if isnan(Vnew) || iter < 0
         #@show (VL, VR, V[δn], Vnew, τ[δn], σ[δn], η, RSa[δn], RSV0)
          println("V reject")
          Vnew = 1e10
          reject_step[1] = true
          return
          #error()
        end
    
       # @show (τamp, Vnew, τd[δn])
        if τamp > 0
          Vd[δn] = Vnew * τd[δn] / τamp
          Vh[δn] = Vnew * τh[δn] / τamp
        else
          # zero shear stress (e.g. at the surface trace at t = 0, where τd0 = c*σ̄n0 = 0):
          # then Vnew = 0 and the slip direction is undefined, so avoid 0/0 = NaN
          Vd[δn] = Vnew
          Vh[δn] = 0
        end
        Vamp[δn] = hypot.(Vd[δn], Vh[δn])   # should be Vnew.


         dψ[δn] = (RSb * RSV0 / RSDc[δn]) * (exp((RSf0-ψ[δn]) / RSb) - abs(Vnew)
                                         / RSV0)
  
         if !isfinite(dψ[δn])
           println("ψ reject")
           dψ[δn] = 0
           reject_step[1] = true
           return
         end

      end

        
    elseif FToB[f] == VP_FAULT

      
      (e1, e2) = FToE[:, f]
      (lf1, lf2) = FToLF[:, f]

    
      nxf1 = lop[e1].nx[lf1]
      nyf1 = lop[e1].ny[lf1]
      nzf1 = lop[e1].nz[lf1]
      sJ1 = lop[e1].sJ[lf1]

      nxf2 = lop[e2].nx[lf2]
      nyf2 = lop[e2].ny[lf2]
      nzf2 = lop[e2].nz[lf2]
      sJ2 = lop[e2].sJ[lf2]


      δrng = FToδstarts[f]:(FToδstarts[f+1]-1)
      urng1 = vstarts[e1]:(vstarts[e1+1]-1)
      urng2 = vstarts[e2]:(vstarts[e2+1]-1)

      (t1, t2, t3, t4, t5, t6)  = computetraction_pre(p.TO, f, u, v, w, urng1, urng2, δ, FToδstarts)

      # resolve tractions into shear and normal, these are still wrt volume orientation, not face:
      Δτd1 = -nzf1 .* t1 .+ nyf1 .* t2  .+ nxf1 .* t3 
      Δτh1 = -t2 
      Δσ1 = -nxf1 .* t1 .- nyf1 .* t2 .- nzf1 .* t3 

      Δτd2 = -nzf2 .* t4 .+ nyf2 .* t5 .+ nxf2 .* t6 
      Δτh2 = t5 
      Δσ2 = -nxf2 .* t4 .- nyf2 .* t5 .- nzf2 .* t6
      


       # compute traction faces wrt to minus side face orientation:
      ori = EToO[lf2, e2]
      if ori == (true, true, true)
        @views Δτd[δrng] .= (Δτd1 .+ Δτd2) ./ 2
        @views Δτh[δrng] .= (Δτh1 .+ Δτh2) ./ 2
        @views Δσ[δrng]  .= (Δσ1  .+ Δσ2)  ./ 2
      else
        # compute face permutation from plus→minus ordering (same logic as in_jump)
        em = FToE[1, f]
        fm = FToLF[1, f]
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
        ip = invperm(perm)
        @views Δτd[δrng] .= (Δτd1 .+ Δτd2[perm]) ./ 2
        @views Δτh[δrng] .= (Δτh1 .+ Δτh2[perm]) ./ 2
        @views Δσ[δrng]  .= (Δσ1  .+ Δσ2[perm])  ./ 2
      end
 
      for δn = FToδstarts[f]:(FToδstarts[f+1]-1)
        
        τd[δn] = Δτd[δn] + τd0[δn]
        τh[δn] = Δτh[δn] + τh0[δn]
        σ[δn] = Δσ[δn] + σ0[δn]

        
        Vd[δn] = p.Vp 
        Vh[δn] = 0   
        Vamp[δn] = p.Vp


      end
   
    end
    
    
  end

  nothing
end



export odefun