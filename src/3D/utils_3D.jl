using PyPlot 

# live plot of the fault slip rate after every saved step (slow; for debugging only)
const LIVE_FAULT_PLOT = false
using SparseArrays
using LinearAlgebra
using DelimitedFiles
using Interpolations


function interp1(xpt, ypt, x)

  knots = (xpt,) 
  itp = interpolate(knots, ypt, Gridded(Linear()))
  itp(x)  # endpoints of x must be between xpt[1] and xpt[end]
end
  

# find_ind_withslowslip() differentiates b/t phases by defining:
# interseismic: when max slip rate < 10^-9 m/s,
# slow slip: when 10^-8 m/s < max slip rate < 10^-3 m/s
# coseismic: when 10^-3 m/s < max slip rate 
# mv is maximum slip rate (log10 m/s) 
function find_ind_withslowslip(mv)

  ind = [1]
  int1 = 1
  int2 = 0
  slow = 0
  cos = 0
  postseismic = 0

  for i = 1:length(mv)

    if mv[i] > -8.6 && int1 == 1 && int2 == 0 && slow == 0 && cos == 0 && postseismic == 0 # if going from first inter to slow
      @show "slow"
      append!(ind, i);
      int1 = 0;
      slow = 1;
    end

    if mv[i] < -8.5 && int1 == 0 && int2 == 0 && slow == 1 && cos == 0 && postseismic == 0# go from slow to second int
      @show "inter2"
      append!(ind, i);
      int1 = 0
      int2 = 1;
      slow = 0;
    end

    if mv[i] > -3 && int1 == 0 && int2 == 1 && slow == 0 && cos == 0 && postseismic == 0# go from int to coseismic
      @show "coseismic"
      append!(ind, i)
      int1 = 0
      int2 = 0
      cos = 1
    end

     if mv[i] < -3 && int1 == 0 && int2 == 0 && slow == 0 && cos == 1 && postseismic == 0# go from cos to postseismic
      @show "post"
      append!(ind, i-3)
      int1 = 0
      int2 = 0
      cos = 0
      postseismic = 1
    end

     if mv[i] < -8.8 && int1 == 0 && int2 == 0 && slow == 0 && cos == 0 && postseismic == 1# go from postseismic to interseismic 1
      @show "inters 1"
      append!(ind, i)
      int1 = 1
      int2 = 0
      cos = 0
      postseismic = 0
    end
  end


  ind = append!(ind, length(mv));  #tack on for plotting any part of an incomplete coseismic/interseismic phase
  

  return ind
end



# find_ind() differentiates b/t phases by defining
# interseismic when max slip rate < 10^-3 m/s
# mv is maximum slip rate (log10 m/s) 
function find_ind(mv)
  ind = [1]
  int = 1
  cos = 0
  for i = 2:length(mv)
    if mv[i] > -3 && int == 1 && cos == 0
      append!(ind, i);
      int = 0;
      cos = 1;
    end
  
    if mv[i] < -3 && int == 0 && cos == 1
      append!(ind, i-1)
      int = 1
      cos = 0
    end
  end


  ind = append!(ind, length(mv));  #tack on for plotting any part of an incomplete coseismic/interseismic phase
  

  return ind
end

# plot_slip will plot slip contours from devol.txt - every 5 years in blue during interseismic, 
# every 1 second in red during coseismic
function plot_slip(filename; idx_start = 1, headerlines=1, vert_limits = (-40, 0))

  grid = readdlm(filename, Float64, skipstart=headerlines)
  sz = size(grid)
  flt_loc = grid[1,3:end]
  if flt_loc[end] > 0
    flt_loc = -flt_loc
  end

  T = grid[2:sz[1],1]
  maxV = grid[2:end, 2]
  slip = grid[2:sz[1], 3:sz[2]]
  N = size(slip)[2]

  maxV = maxV[idx_start:end]
  T = T[idx_start:end]
  slip = slip[idx_start:end,:]
  slip0 = slip[1,:]

  ind = find_ind(maxV);        #finds indices for inter/co-seismic phases
  interval = [5*31556926 1]   #plot every 5 years and every 1 second
  ss_interval = 31556926/365 # plot slow slip every day
  ct = 0   #this counts the number of events


  #Assumes an initial interseismic period
  #This for-loop only plots completed phases
  for i = 1:2:length(ind)-2
    
    T1 = T[ind[i]]:interval[1]:T[ind[i+1]];

    W1 = interp1(T,slip[:,1],T1)';
    
    for j = 2:N 
      w1 = interp1(T,slip[:,j] .- slip0[j],T1)';

      W1 = [W1; w1]
    end

    if i == 1
      plt.plot(W1, flt_loc, color = "blue", ls = "none", marker = ".", markersize = "0.5") #interseismic phase
    else
      plt.plot(W1, flt_loc, color = "blue", ls = "none", marker = ".", markersize = "0.5") #interseismic phase
    end

   
    T1 = T[ind[i+1]]:interval[2]:T[ind[i+2]];


    W1 = interp1(T,slip[:,1],T1)';
    for j = 2:N 
      w1 = interp1(T,slip[:,j] .- slip0[j],T1)';
      W1 = [W1; w1]
    end

    plt.plot(W1, flt_loc, color = "red", ls = "none", marker = ".", markersize = "0.5") #coseismic phase
    ct = ct+1;
  end

  
  # plot remainder of an incomplete interseismic period:
  i = length(ind)-1;
  T1 = T[ind[i]]:interval[1]:T[ind[i+1]];
  W1 = interp1(T,slip[:,1],T1)';
      
      for j = 2:N 
      w1 = interp1(T,slip[:,j] .- slip0[j],T1)';
        W1 = [W1; w1]
      end
      if i == 1
        plt.plot(W1, flt_loc, color = "blue", ls = "none", marker = ".", markersize = "0.5") #interseismic phase
      else
        plt.plot(W1, flt_loc, color = "blue", ls = "none", marker = ".", markersize = "0.5") #interseismic phase
      end

      plt.xlabel("Cumulative Slip (m)");
      plt.ylabel("Distance Down Dip (km)");
      plt.ylim(vert_limits)
end


function plot_with_slow_slip(filename; headerlines=1, vert_limits = (-40, 0))

  grid = readdlm(filename, Float64, skipstart=headerlines)
  sz = size(grid)
  flt_loc = grid[1,3:end]
  if flt_loc[end] > 0
    flt_loc = -flt_loc
  end

  T = grid[2:sz[1],1]
  maxV = grid[2:end, 2]
  slip = grid[2:sz[1], 3:sz[2]]
  N = size(slip)[2]

  maxV = maxV[1205:end]
  T = T[1205:end]
  slip = slip[1205:end,:]
  slip0 = slip[1,:]
  ind = find_ind_withslowslip(maxV);        #finds indices for inter/slow/co-seismic phases

  #ind = [1 39 43 51 233 241 295 298 307 485 498 548]
  
  interval = [5*31556926 (1/(2)).*31556926 5*31556926 1 (1/(2)).*31556926]   #plot every 5 years, 6 mos. and every 1 second
  
  ct = 0   #this counts the number of events


  #Assumes an initial interseismic period
  #This for-loop only plots completed phases
  for i = 1:5:20#length(ind)
    
    T1 = T[ind[i]]:interval[1]:T[ind[i+1]];
    @show "interseismic 1"
 @show size(T1)
 
    W1 = interp1(T,slip[:,1],T1)';
    
    for j = 2:N 
      w1 = interp1(T,slip[:,j] .- slip0[j],T1)';

      W1 = [W1; w1]
    end

    if i == 1
      plt.plot(W1, flt_loc, color = "blue")#, ls = "none"), marker = ".", markersize = "0.5"); #interseismic phase
    else
      plt.plot(W1, flt_loc, color = "blue")#, ls = "none", marker = ".", markersize = "0.5"); #interseismic phase
    end
    plt.xlabel("Cumulative Slip (m)");
    plt.ylabel("Distance Down Dip (km)");
    plt.ylim(vert_limits)
   
    T1 = T[ind[i+1]]:interval[2]:T[ind[i+2]];
    @show "slow"
 @show size(T1)

    W1 = interp1(T,slip[:,1],T1)';
    for j = 2:N 
      w1 = interp1(T,slip[:,j] .- slip0[j],T1)';
      W1 = [W1; w1]
    end

    plt.plot(W1, flt_loc, color = "cyan")#, ls = "none", marker = ".", markersize = "0.5"); #coseismic phase


    T1 = T[ind[i+2]]:interval[3]:T[ind[i+3]];
    @show "interseismic 2"
 @show size(T1)

    W1 = interp1(T,slip[:,1],T1)';
    for j = 2:N 
      w1 = interp1(T,slip[:,j] .- slip0[j],T1)';
      W1 = [W1; w1]
    end

    plt.plot(W1, flt_loc, color = "blue")#, ls = "none", marker = ".", markersize = "0.5"); #coseismic phase



    T1 = T[ind[i+3]]:interval[4]:T[ind[i+4]];
    @show "coseismic"
    @show size(T1)

    W1 = interp1(T,slip[:,1],T1)';
    for j = 2:N 
      w1 = interp1(T,slip[:,j] .- slip0[j],T1)';
      W1 = [W1; w1]
    end

    plt.plot(W1, flt_loc, color = "red")#, ls = "none", marker = ".", markersize = "0.5"); #coseismic phase


     T1 = T[ind[i+4]]:interval[5]:T[ind[i+5]];
     @show "post"
    @show size(T1)

    W1 = interp1(T,slip[:,1],T1)';
    for j = 2:N 
      w1 = interp1(T,slip[:,j] .- slip0[j],T1)';
      W1 = [W1; w1]
    end

    plt.plot(W1, flt_loc, color = "cyan")#, ls = "none", marker = ".", markersize = "0.5"); #coseismic phase

    ct = ct+1;
  end

  
  # plot remainder of an incomplete interseismic period:
  # i = length(ind)-1;
  # T1 = T[ind[i]]:interval[1]:T[ind[i+1]];
  # W1 = interp1(T,slip[:,1],T1)';
      
  #     for j = 2:N 
  #       w1 = interp1(T,slip[:,j] .- slip0[j],T1)';
  #       W1 = [W1; w1]
  #     end
  #     if i == 1
  #       plt.plot(W1, flt_loc, color = "blue", ls = "none", marker = ".", markersize = "0.5") #interseismic phase
  #     else
  #       plt.plot(W1, flt_loc, color = "blue", ls = "none", marker = ".", markersize = "0.5") #interseismic phase
  #     end

  
end




function plot_max_slip_rate(filename; start_idx = 1, headerlines=1, vert_limits = (-40, 0))

  grid = readdlm(filename, Float64, skipstart=headerlines)
  sz = size(grid)
  T = grid[2:sz[1],1]
  T = T./31556926
  maxV = grid[2:end, 2]
 
  #plt.plot(T[start_idx:end],maxV[start_idx:end], color = "blue", marker = ".", )
  plt.plot(maxV[start_idx:end], color = "blue", marker = ".", )
  plt.xlabel("Time (yrs)");
  plt.ylabel("Max(V) (m/s)");
end



function plot_global(field, filename)

  @show filename
  grid = readdlm(filename)#, Float64)  # some elements cannot be parsed as numbers, 
                                       # a heterogeneous array of numbers and strings is returned.
  sz = size(grid)
  
  # indexing `grid` starting at row 9 to skip the header info
  T = grid[11:end, 1]  # Get time.
  T = T ./ 31556926 # convert to years.
 @show field
  if field == "maxV"
    y = grid[11:sz[1],2]
    plt.plot(T, y)
  elseif field == "moment_rate"
    y = grid[11:sz[1],3]
    plt.plot(T, y)
  else
    print("field not recognized")
  end
  gui()
    #return nothing
end



# plot_fault_time_series will plot field "field" from "filename".
# "field" has to be one of "slip_d", "slip_h", "slip_rate_d", "slip_rate_h",
# "shear_stress_d", "shear_stress_h", "normal_stress", "state"
function plot_fault_time_series(field, filename; mylabel = "", indices_only = false, headerlines = 2)

  @show filename
  grid = readdlm(filename)#, Float64)  # some elements cannot be parsed as numbers, 
                                       # a heterogeneous array of numbers and strings is returned.
  sz = size(grid)
  
  # indexing `grid` starting at row headerlines to skip the header info
  T = grid[headerlines:end, 1]  # Get time.
  T = T ./ 31556926 # convert to years.
 @show field
  if field == "slip_d"
    y = grid[headerlines:sz[1],2]
    plt.plot(T, y, label = mylabel, ls = "none", marker = ".", markersize = 2)
    ylabel("slip_d [m]")
  elseif field == "slip_h"
    y = grid[headerlines:sz[1],3]
    plt.plot(T, y, label = mylabel, ls = "none", marker = ".", markersize = 2)
    ylabel("slip_h [m]")
  elseif field == "slip_rate_d"
    y = grid[headerlines:sz[1],4]
    if indices_only
      plt.scatter([1:length(y)], y, label = mylabel)
    else
      plt.plot(T, y, label = mylabel, ls = "none", marker = ".", markersize = 2)
    end
    ylabel("log(slip rate d [m/s])")
    
  elseif field == "slip_rate_h"
    y = grid[headerlines:sz[1],5]
    if indices_only
      plt.scatter([1:length(y)], y, label = mylabel)
    else
      plt.plot(T, y, label = mylabel, ls = "none", marker = ".", markersize = 2)
    end
    ylabel("log(slip rate h [m/s])")
  elseif field == "shear_stress_d"
    y = grid[headerlines:sz[1],6]
    plt.plot(T, y, label = mylabel, ls = "none", marker = ".", markersize = 2)
    ylabel("shear stress d[MPa]")
    elseif field == "shear_stress_h"
    y = grid[headerlines:sz[1],7]
    plt.plot(T, y, label = mylabel, ls = "none", marker = ".", markersize = 2)
    ylabel("shear stress h[MPa]")
  elseif field == "normal_stress"
    y = grid[headerlines:sz[1],8]
    plt.plot(T, y, label = mylabel, ls = "none", marker = ".", markersize = 2)
    ylabel("normal stress [MPa]")
  elseif field == "stress_ratio"
    yt = grid[headerlines:sz[1],4]
    yn = grid[headerlines:sz[1],5]
    plt.plot(T, yt ./ yn, label = mylabel, ls = "none", marker = ".", markersize = 2)
    ylabel("shear/normal []")
  elseif field == "state"
    y = grid[headerlines:sz[1],9]
    plt.plot(T, y, label = mylabel, ls = "none", marker = ".", markersize = 2)
    ylabel("state")
  else
    print("field not recognized")
  end
  legend()
  if indices_only
    xlabel("index")
  else
    xlabel("time [yr]")
  end
  #gui()
    #return nothing
end


# Function for reading in numerical parameters 
# TODO: modify this for a 3D input file!
function read_params_3D(f_name)
  # Each non-comment line is "name = value". Values are returned in file order (the driver unpacks
  # them by position); the type is set by name: integers, strings, everything else Float64.
  int_params = ("Nx", "Ny", "Nz", "SBPp")
  str_params = ("pth", "meshfile", "solver")
  params = Any[]
  for s in eachline(f_name)
    (isempty(strip(s)) || startswith(strip(s), '#')) && continue
    name, val = strip.(split(s, '='; limit = 2))
    if name in int_params
      push!(params, parse(Int64, val))
    elseif name in str_params
      push!(params, String(val))
    else
      push!(params, parse(Float64, val))
    end
  end
  return params
end


# animate_slip will plot slip profiles against depth for every time step computed:
function animate_slip(S, δNp, zf, stride_time)

  m = length(zf)
  no_time_steps = size(S.t)
  slip_final = S.u[end][end]

  for i = 1:stride_time:no_time_steps[1]

    slip_t = S.u[i][δNp+1:end] # slip at time t
    #pyplot()
    display(plot(slip_t, -zf, xtickfont=font(18),
    ytickfont=font(18),
    guidefont=font(18),
    legendfont=font(18), ylabel = "Depth (km)", xlabel = "Slip (m)", xlims = (0, slip_final)))
    sleep(0.1)
  end

  #nothing
end



# {{{ Constructor for inp files
function read_inp_3d(T, S, filename::String; bc_map=1:10000)
  # {{{ Read in the file
  f = try
    open(filename)
  catch
    error("InpRead cannot open \"$filename\" ")
  end
  lines = readlines(f)
  close(f)
  # }}}

  # {{{ Read in nodes
  str = "NSET=ALLNODES"
  linenum = SeekToSubstring(lines, str);
  linenum > 0 || error("did not find: $str")
  num_nodes = 0
  for l = linenum+1:length(lines)
    occursin(r"^\s*[0-9]*\s*,.*", lines[l]) ? num_nodes+=1 : break
  end
  Vx = fill(S(NaN), num_nodes)
  Vy = fill(S(NaN), num_nodes)
  Vz = fill(S(NaN), num_nodes)
  for l = linenum .+ (1:num_nodes)
    node_data = split(lines[l], r"\s|,", keepempty=false)
    (node_num, node_x, node_y, node_z) = try
      (parse(T, node_data[1]),
       parse(S, node_data[2]),
       parse(S, node_data[3]),
       parse(S, node_data[4]))
    catch
      error("cannot parse line $l: \"$(lines[l])\" ")
    end

    Vx[node_num] = node_x
    Vy[node_num] = node_y
    Vz[node_num] = node_z
  end
  # }}}



  # {{{ Read in Elements
  str = "ELEMENT"
  linenum = SeekToSubstring(lines, str);
  num_elm = 0
  while linenum > 0
    for l = linenum .+ (1:length(lines))
      occursin(r"^\s*[0-9]*\s*,.*", lines[l]) ? num_elm+=1 : break
    end
    linenum = SeekToSubstring(lines, str; first=linenum+1)
  end
  num_elm > 0 || error("did not find any element")

  EToV = fill(T(0), 8, num_elm)
  EToBlock = fill(T(0), num_elm)
  linenum = SeekToSubstring(lines, str);
  while linenum > 0
    foo = split(lines[linenum], r"[^0-9]", keepempty=false)
    B = parse(T, foo[end])
    for l = linenum .+ (1:num_elm)
      elm_data = split(lines[l], r"\s|,", keepempty=false)
      # read into z-order
      # TODO: alter below line to address ordering
      (elm_num, elm_v1, elm_v2, elm_v4, elm_v3, elm_v5, elm_v6, elm_v8, elm_v7) = try
        (parse(T, elm_data[1]),
         parse(T, elm_data[2]),
        parse(T, elm_data[3]),
        parse(T, elm_data[4]),
        parse(T, elm_data[5]),
        parse(T, elm_data[6]),
        parse(T, elm_data[7]),
        parse(T, elm_data[8]),
        parse(T, elm_data[9]))
      catch
        break
      end
      EToV[:, elm_num] = [elm_v1, elm_v2, elm_v3, elm_v4, elm_v5, elm_v6, elm_v7, elm_v8]
      EToBlock[elm_num] = B
    end
    linenum = SeekToSubstring(lines, str; first=linenum+1)
  end
  # }}}

  # {{{ Determine connectivity
  EToF = fill(T(0), 6, num_elm)

  VsToF = Dict{Tuple{Int64, Int64, Int64, Int64}, Int64}()
  numfaces = 0

  for e = 1:num_elm
    for lf = 1:6
      if lf == 1
        Vs = (EToV[1, e], EToV[3, e], EToV[5, e], EToV[7, e])
      elseif lf == 2
        Vs = (EToV[2, e], EToV[4, e], EToV[6, e], EToV[8, e])
      elseif lf == 3
        Vs = (EToV[1, e], EToV[2, e], EToV[5, e], EToV[6, e])
      elseif lf == 4
        Vs = (EToV[3, e], EToV[4, e], EToV[7, e], EToV[8, e])
      elseif lf == 5
        Vs = (EToV[1, e], EToV[2, e], EToV[3, e], EToV[4, e]) #TODO: this section should be checked
      elseif lf == 6
        Vs = (EToV[5, e], EToV[6, e], EToV[7, e], EToV[8, e])
      end

      Vs = sort(Vs)

      if haskey(VsToF, Vs)
        EToF[lf, e] = VsToF[Vs]
      else
        numfaces = numfaces + 1
        EToF[lf, e] = VsToF[Vs] = numfaces
      end
    end
  end
  #}}}

  # {{{ Read in side set info
  FToB = Array{T, 1}(undef, numfaces)
  fill!(FToB, BC_LOCKED_INTERFACE)
  linenum = SeekToSubstring(lines, "\\*ELSET")
  #TODO: check this section:
  inp_to_zorder = [5, 6, 3, 2, 4, 1]
  while linenum > 0
    foo = split(lines[linenum], r"[^0-9]", keepempty=false)
    (bc, face) = try
      (parse(T, foo[1]),
       parse(T, foo[2]))
    catch
      error("cannot parse line $linenum: \"$(lines[linenum])\" ")
    end
    bc = bc_map[bc]
    face = inp_to_zorder[face]
    for l = linenum+1:length(lines)
      if !occursin(r"^\s*[0-9]+", lines[l])
        break
      end
      elms = split(lines[l], r"\s|,", keepempty=false)
      for elm in elms
        elm = try
          parse(T, elm)
        catch
          error("cannot parse line $linenum: \"$(lines[l])\" ")
        end

        FToB[EToF[face, elm]] = bc
        @assert (bc == BC_DIRICHLET || bc == BC_NEUMANN || bc == EARTH_SURFACE ||
                bc == BC_LOCKED_INTERFACE || bc >= BC_JUMP_INTERFACE)
      end
    end
    linenum = SeekToSubstring(lines, "\\*ELSET"; first=linenum+1)
  end
  # }}}

  ([Vx Vy Vz]', EToV, EToF, FToB, EToBlock)
end
read_inp_3d(filename;kw...) = read_inp_3d(Int64, Float64, filename;kw...)

function SeekToSubstring(lines, substring; first=1)
  for l = first:length(lines)
    if occursin(Regex(".*$(substring).*"), lines[l])
      return l
    end
  end
  return -1
end



function setupfaultcoord(lop, FToB, FToE, FToLF, faults, psi)
  T = Float64
  fault_coords = Matrix{Float64}(undef, 0, 3) # intialize with length 0; will be appended

  nfaces = size(FToE, 2) # total number of faces
  
  for f = 1:nfaces # loop over all faces
      if FToB[f] ∈ faults # determine if face is a fault
        (e1, _) = FToE[:, f] # get element on minus side of fault
        (lf1, _) = FToLF[:, f] # get element's local face
        xf = lop[e1].facecoord[1][lf1] # get physical coordinates of element's local face
        yf = lop[e1].facecoord[2][lf1] 
        zf = lop[e1].facecoord[3][lf1] 
        xdf = zf ./ sind(psi)  # calculate distance down dip
        fault_coords = [fault_coords; [xf yf xdf]] # TODO: check this for 3D sim?? probably wrong
      end
  end

  # Along-dip profile at x2 = 0 for the Slipd/Sliph output: the fault nodes closest to y = 0,
  # one per down-dip position (nodes on shared face edges appear twice), sorted by down-dip distance.
  yabs = abs.(fault_coords[:, 2])
  cand = findall(yabs .<= minimum(yabs) + 1e-8)
  xdc  = -fault_coords[cand, 3]          # down-dip distance (positive going deeper)
  prof = Int[]
  xd_prof = T[]
  for k in sortperm(xdc)
    if isempty(xd_prof) || xdc[k] - xd_prof[end] > 1e-8
      push!(prof, cand[k])
      push!(xd_prof, xdc[k])
    end
  end

  return (coords = fault_coords, prof = prof, xd_prof = xd_prof, Vmax = Array{T, 1}(undef, 0), slip_d = Vector{Vector{T}}(undef, 0), slip_h = Vector{Vector{T}}(undef, 0), 
            tau_d = Vector{Vector{T}}(undef, 0), tau_h = Vector{Vector{T}}(undef, 0), 
            t=Array{T, 1}(undef, 0))
end


function setup_off_faultstations(locations, lop, FToB, FToE, FToLF, earth_free)
  T = eltype(locations) # should be Float64 
  @assert size(locations, 2) == 3
  numstations = size(locations, 1) # total number of stations
  station_ind = zeros(Int64, numstations)
  station_face = zeros(Int64, numstations)
  nfaces = size(FToE, 2) # total number of faces


  for s = 1:numstations
    xs = locations[s, 1]
    ys = locations[s, 2] 
    zs = locations[s, 3]
    station_ind[s] = 0
    station_face[s] = 0
    d = typemax(T)

 
    for f = 1:nfaces # loop over all faces
      if FToB[f] == earth_free # determine if face is a free surface
        (e1, _) = FToE[:, f] # get element on minus side of face
        (lf1, _) = FToLF[:, f] # get element's local face
        xf = lop[e1].facecoord[1][lf1] # get physical coordinates of element's local face
        yf = lop[e1].facecoord[2][lf1]
        zf = lop[e1].facecoord[3][lf1]
        dA = hypot.(xf .- xs, yf .- ys, zf .- zs)
        n = argmin(dA) # find the index corresponding to the physical point on fault closest to station (this will only be a local index for the station). 
        if dA[n] < d 
          station_ind[s] = n # store the local index of station
          d = dA[n]
          station_face[s] = f # store the face
        end
      end
    end

    (e1, _) = FToE[:, station_face[s]] # find element on minus side of station face
    (lf1, _) = FToLF[:, station_face[s]] # find local face
    xf = lop[e1].facecoord[1][lf1][station_ind[s]] # single coordinate corresponding to station
    yf = lop[e1].facecoord[2][lf1][station_ind[s]] # single coordinate corresponding to station
    zf = lop[e1].facecoord[3][lf1][station_ind[s]] # single coordinate corresponding to station
  end
  return (ind=station_ind, face=station_face,
          xs = locations[:, 1],
          ys = locations[:, 2], 
          zs = locations[:, 3], 
          tnext=zeros(T, 1),
          tdump=zeros(T, 1),
          t=Array{T, 1}(undef, 0),
          data=ntuple(n->(u1=Array{T, 1}(undef, 0), #initialize as length 0, since will be appended
                          u2=Array{T, 1}(undef, 0), #initialize as length 0, since will be appended
                          u3=Array{T, 1}(undef, 0)),
                      numstations))
end


function setupfaultstations(locations, lop, FToB, FToE, FToLF, faults)
  T = eltype(locations) # should be Float64 
  @assert size(locations, 2) == 3 # 
  numstations = size(locations, 1) # total number of stations
  station_ind = zeros(Int64, numstations)
  station_face = zeros(Int64, numstations)
  nfaces = size(FToE, 2) # total number of faces
  for s = 1:numstations
    xs = locations[s, 1]
    ys = locations[s, 2] #location specified
    zs = locations[s, 3] 

    station_ind[s] = 0
    station_face[s] = 0
    d = typemax(T)
    for f = 1:nfaces # loop over all faces
      if FToB[f] ∈ faults # determine if face is a fault
        (e1, _) = FToE[:, f] # get element on minus side of fault
        (lf1, _) = FToLF[:, f] # get element's local face
        xf = lop[e1].facecoord[1][lf1] # get physical coordinates of element's local face
        yf = lop[e1].facecoord[2][lf1]
        zf = lop[e1].facecoord[3][lf1]

        dA = hypot.(xf .- xs, yf .- ys, zf .- zs)
        n = argmin(dA) # find the index corresponding to the physical point on fault closest to station (this will only be a local index for the station). 
        if dA[n] < d
          station_ind[s] = n # store the local index of station
          d = dA[n]
          station_face[s] = f # store the face
        end
      end
    end

    (e1, _) = FToE[:, station_face[s]] # find element on minus side of station face
    (lf1, _) = FToLF[:, station_face[s]] # find local face
    xf = lop[e1].facecoord[1][lf1][station_ind[s]] # single coordinate corresponding to station
    yf = lop[e1].facecoord[2][lf1][station_ind[s]] # single coordinate corresponding to station
    zf = lop[e1].facecoord[3][lf1][station_ind[s]] # single coordinate corresponding to station
  end
  return (ind=station_ind, face=station_face,
          xs = locations[:, 1],
          ys = locations[:, 2],
          zs = locations[:, 3],
          tnext=zeros(T, 1),
          tdump=zeros(T, 1),
          t=Array{T, 1}(undef, 0),
          data=ntuple(n->(Vd=Array{T, 1}(undef, 0), #initialize as length 0, since will be appended
                          Vh=Array{T, 1}(undef, 0), 
                          τd=Array{T, 1}(undef, 0),
                          τh=Array{T, 1}(undef, 0),
                          σ=Array{T, 1}(undef, 0),
                          θ=Array{T, 1}(undef, 0),
                          δd=Array{T, 1}(undef, 0),
                          δh=Array{T, 1}(undef, 0)),
                      numstations))
end

# TODO: HEREmodify for 3D
function savedatafields(ψδ, t, i, stations, off_stations, fault, surface_coords, V_0, FToδstarts, p, base_name="", 
  offfault_base_name = "", slipdbase_name = "", sliphbase_name = "",  tdump=100)
  
  
  if isdefined(i, :fsallast)
    δNp = div(length(ψδ), 3)
    dψV = i.fsallast
    Vd = @view dψV[1*δNp .+ (1:δNp) ]
    Vh = @view dψV[2*δNp .+ (1:δNp) ]

    Vamp = hypot.(Vd, Vh)   
    Vmax = maximum(Vamp)
    LIVE_FAULT_PLOT && @show extrema(Vd)
     if t == 0
      V = V_0
    else
      V = Vmax
    end
    

    ### delete when done debugging:
      ψ  = @view ψδ[        (1:δNp) ]
      δd  = @view ψδ[ δNp .+ (1:δNp) ] 
      δh  = @view ψδ[ 2*δNp .+ (1:δNp) ] 
      dψ = @view dψV[       (1:δNp) ]

      τd = p.τd
      τh = p.τh
      
      # @show (ψ[1], p.σ[1], p.τ[1], V[1])
    ###
   
    # if length(fault.slip_d[:]) != 0
    #   #TODO: if you want to plot, fix for 3D
    #  clf()
    
    #   plt.scatter(fault.coords[:, 2], fault.coords[:, 3], c=τd, cmap="viridis")
    #   plt.colorbar(sc, ax=ax, label="down-dip slip (m)")
    #   ax.set_xlabel("along-strike (m)")
    #   ax.set_ylabel("down-dip distance (m)")
    #   ax.set_title("δd at t = $(round(t/year_seconds, digits=2)) yr")
    #   plt.pause(0.01)
    #   #plt.close(fig)

    # end

  if LIVE_FAULT_PLOT && length(fault.slip_d) != 0
    fig_fault = plt.figure(99)
    plt.clf()
    #@show extrema(Vamp)
    plt.scatter(fault.coords[:, 2], fault.coords[:, 3], c=Vd, cmap="viridis") #, vmin=-30, vmax=20)    
    plt.colorbar(label="shear stress (Pa)")
    plt.xlabel("along-strike (m)")
    plt.ylabel("down-dip distance (m)")
    plt.title("Vd at t = $(round(t/year_seconds, digits=2)) yr")
    plt.pause(0.01)
  end
  

    tlast = length(stations.t) > 0 ? stations.t[end] : -2year_seconds # if stations.t not empty, set tlast = stations.t[end]; otherwise set tlast = -2year_seconds
    tnext = tlast + (Vmax > 1e-3 ? 0.1 : year_seconds) # if Vmax > 1e-3 then add 0.1 to tlast; otherwise add year_seconds

    # Append time series data:
    # the following is going to append lists, but not write them to file yet. 
    if (t >= tnext) #check if the time step taken is bigger that 0.1 s (coseismic) or 1 year (aseismic). If it is, then save data by appending lists.
      ψ  =  @view ψδ[        (1:δNp) ]
      δd  = @view ψδ[ δNp .+ (1:δNp) ] 
      δh  = @view ψδ[ 2*δNp .+ (1:δNp) ] 
      dψ =  @view dψV[       (1:δNp) ]

      tlast = tnext
      #@show (t/year_seconds, Vmax)
      
      push!(fault.t, t)
      push!(fault.slip_d, δd[fault.prof])   # slip along the down-dip profile at y = 0 (a copy, not a view)
      push!(fault.slip_h, δh[fault.prof])
      push!(fault.tau_d, copy(τd))
      push!(fault.tau_h, copy(τh))
      push!(fault.Vmax, Vmax)

      push!(stations.t, t)
      push!(off_stations.t, t)
      numstations = length(stations.data)
      num_offfault_stations = length(off_stations.data)

      for s = 1:numstations
        f = stations.face[s] # get face station s is on. 
        n = stations.ind[s] + FToδstarts[f] - 1 # calculate global station index.
        push!(stations.data[s].Vd, Vd[n]) # append slip rate at station s
        push!(stations.data[s].Vh, Vh[n]) # append slip rate at station s

        push!(stations.data[s].θ, (p.RSDc[n] * exp((ψ[n] - p.RSf0) / p.RSb) /
                                   p.RSV0))
        push!(stations.data[s].δd, δd[n])
        push!(stations.data[s].δh, δh[n])
        push!(stations.data[s].τd, p.τd[n] - p.η * Vd[n])
        push!(stations.data[s].τh, p.τh[n] - p.η * Vh[n])
        push!(stations.data[s].σ, p.σ[n])
      end

      for s = 1:num_offfault_stations
        f = off_stations.face[s] # get face station s is on. 
        n = off_stations.ind[s] + p.FToFREEstarts[f] - 1 # global index into the free-surface arrays u1, u2, u3
        push!(off_stations.data[s].u1, p.u1[n]) # append slip rate at station s
        push!(off_stations.data[s].u2, p.u2[n])
        push!(off_stations.data[s].u3, p.u3[n])
   
      end
      println("took a step")
  

      # Need to save slip data at t = 0
      if t == 0
        
        println("saving data with basename = $base_name")

        # save up-dip components
        open("$(slipdbase_name).dat", "w") do f # This will overwrite the file everytime (it's not appending it!)
          write(f, "x_d t max_slip_rate slip_d\n")

          z = fault.xd_prof # down-dip distance (km) of the profile nodes at y = 0
    
     
          
          t = fault.t 
          Vmaxvec = fault.Vmax
          slip_d = fault.slip_d[:]
         
          for i = 1:2
            write(f, "$(0) ")
          end
          for k = 1:length(z)
            write(f, "$(z[k]) ")
          end
          write(f, "\n")
          for n = 1:length(t)
            write(f, "$(t[n]) $(log10(abs(Vmaxvec[n]))) ")
            for k = 1:length(slip_d[1])
              write(f, "$(slip_d[n][k]) ")
            end
            write(f, "\n")
          end
        end


        # do same for horiztonal component
        open("$(sliphbase_name).dat", "w") do f # This will overwrite the file everytime (it's not appending it!)
          write(f, "x_d t max_slip_rate slip_h\n")

          z = fault.xd_prof # down-dip distance (km) of the profile nodes at y = 0
  
          t = fault.t 
          Vmaxvec = fault.Vmax
          slip_h = fault.slip_h[:]
         
          for i = 1:2
            write(f, "$(0) ")
          end
          for k = 1:length(z)
            write(f, "$(z[k]) ")
          end
          write(f, "\n")
          for n = 1:length(t)
            write(f, "$(t[n]) $(log10(abs(Vmaxvec[n]))) ")
            for k = 1:length(slip_h[1])
              write(f, "$(slip_h[n][k]) ")
            end
            write(f, "\n")
          end
        end


        # SAVE OFF-FAULT STATION DATA at t = 0
        #offfault_base_name 
         for s = 1:num_offfault_stations
          open("$(offfault_base_name)$(round(off_stations.xs[s],digits=2))_$(round(off_stations.ys[s],digits=2)).dat", "w") do f # This will overwrite the file everytime (it's not appending it!)
            write(f, "t u1 u2 u3\n")
            t = off_stations.t
            u1 = off_stations.data[s].u1
            u2 = off_stations.data[s].u2
            u3 = off_stations.data[s].u3
          
            for n = 1:length(t)
              
              write(f, "$(t[n]) $(u1[n]) $(u2[n]) $(u3[n])\n")
            end
          end
        end


        # SAVE ON FAULT STATION DATA at t=0
        for s = 1:numstations
          open("$(base_name)$(round(stations.xs[s],digits=2))_$(round(stations.ys[s],digits=2))_$(round(stations.zs[s],digits=2)).dat", "w") do f # This will overwrite the file everytime (it's not appending it!)
            write(f, "t slip_d slip_h slip_rate_d slip_rate_h shear_stress_d shear_stress_h normal_stress state\n")
            t = stations.t
            δd = stations.data[s].δd
            δh = stations.data[s].δh
            Vd = stations.data[s].Vd
            Vh = stations.data[s].Vh
            τd = stations.data[s].τd
            τh = stations.data[s].τh
            σ = stations.data[s].σ
            θ = stations.data[s].θ
            for n = 1:length(t)
              
              write(f, "$(t[n]) $(δd[n]) $(δh[n]) $(log10(abs(Vd[n]))) $(log10(abs(Vh[n]))) $(τd[n]) $(τh[n]) $(σ[n]) $(log10(θ[n]))\n")
            end
          end
        end
        #NOW reset stations and fault to length 0 arrays:
        empty!(stations.t)
        empty!(off_stations.t)
        for s = 1:numstations
          empty!(stations.data[s].δd)
          empty!(stations.data[s].δh)
          empty!(stations.data[s].Vd)
          empty!(stations.data[s].Vh)
          empty!(stations.data[s].τd)
          empty!(stations.data[s].τh)
          empty!(stations.data[s].σ)
          empty!(stations.data[s].θ)
        end
        
        for s = 1:num_offfault_stations
          empty!(off_stations.data[s].u1)
          empty!(off_stations.data[s].u2)
          empty!(off_stations.data[s].u3)
        end
        empty!(fault.Vmax)
        empty!(fault.slip_d)
        empty!(fault.slip_h)
        empty!(fault.t)
        
        


      # if t ~= 0:
      elseif length(stations.t) > 1 &&
        ceil((stations.t[end] / tdump)) > ceil((stations.t[end-1] / tdump)) # if length(t) == 1 or if tdump = 10years have passed, dump/append data disk and reset lists to length 0
        println("saving data with basename = $base_name")

        open("$(slipdbase_name).dat", "a") do f 
          
          t = fault.t 
          Vmaxvec = fault.Vmax
          slip_d = fault.slip_d[:]
         
          for n = 1:length(t)
            write(f, "$(t[n]) $(log10(abs(Vmaxvec[n]))) ")
            for k = 1:length(slip_d[1])
              write(f, "$(slip_d[n][k]) ")
            end
            write(f, "\n")
          end
        end

        open("$(sliphbase_name).dat", "a") do f 
          
          t = fault.t 
          Vmaxvec = fault.Vmax
          slip_h = fault.slip_h[:]
         
          for n = 1:length(t)
            write(f, "$(t[n]) $(log10(abs(Vmaxvec[n]))) ")
            for k = 1:length(slip_h[1])
              write(f, "$(slip_h[n][k]) ")
            end
            write(f, "\n")
          end
        end

        for s = 1:numstations
          open("$(base_name)$(round(stations.xs[s],digits=2))_$(round(stations.ys[s],digits=2))_$(round(stations.zs[s],digits=2)).dat", "a") do f 
            t = stations.t
            δd = stations.data[s].δd
            δh = stations.data[s].δh
            Vd = stations.data[s].Vd
            Vh = stations.data[s].Vh
            τd = stations.data[s].τd
            τh = stations.data[s].τh
            σ = stations.data[s].σ
            θ = stations.data[s].θ

            for n = 1:length(t)
        
              write(f, "$(t[n]) $(δd[n]) $(δh[n]) $(log10(abs(Vd[n]))) $(log10(abs(Vh[n]))) $(τd[n]) $(τh[n]) $(σ[n]) $(log10(θ[n]))\n")
            end
          end
        end

        for s = 1:num_offfault_stations
          open("$(offfault_base_name)$(round(off_stations.xs[s],digits=2))_$(round(off_stations.ys[s], digits=2)).dat", "a") do f 
            t = off_stations.t
            u1 = off_stations.data[s].u1
            u2 = off_stations.data[s].u2
            u3 = off_stations.data[s].u3
            
            for n = 1:length(t)
              
              write(f, "$(t[n]) $(u1[n]) $(u2[n]) $(u3[n])\n")
            end
          end
        end

        # reset stations and fault to length 0 arrays:
        empty!(stations.t)
        empty!(off_stations.t)
        for s = 1:numstations
          empty!(stations.data[s].δd)
          empty!(stations.data[s].δh)
          empty!(stations.data[s].Vd)
          empty!(stations.data[s].Vh)
          empty!(stations.data[s].τd)
          empty!(stations.data[s].τh)
          empty!(stations.data[s].σ)
          empty!(stations.data[s].θ)
        end

        for s = 1:num_offfault_stations
          empty!(off_stations.data[s].u1)
          empty!(off_stations.data[s].u2)
          empty!(off_stations.data[s].u3)
        end
        empty!(fault.Vmax)
        empty!(fault.slip_d)
        empty!(fault.slip_h) #TODO are more empties required here?
        empty!(fault.t)
        
        
    
      else
      end
    end
  end

  Vmax
end


# function savefaultstation(ψδ, t, i, stations, FToδstarts, p, base_name="",
#                          tdump=100)
#   Vmax = 0.0

#   if isdefined(i, :fsallast)
#     δNp = div(length(ψδ), 3)
#     dψV = i.fsallast
#     Vd = @view dψV[1*δNp .+ (1:δNp) ]
#     Vh = @view dψV[2*δNp .+ (1:δNp) ]

#     Vamp = hypot.(Vd, Vh)   # amplitude of slip rate
#     Vmax = maximum(Vamp)
   

#     tlast = length(stations.t) > 0 ? stations.t[end] : -2year_seconds # if stations.t not empty, set tlast = stations.t[end]; otherwise set tlast = -2year_seconds
#     tnext = tlast + (Vmax > 1e-3 ? 0.1 : year_seconds) # if Vmax > 1e-3 then add 0.1 to tlast; otherwise add year_seconds
#     # the following is going to append lists, but not write them to file yet. 
#     if (t >= tnext)
#       ψ  = @view ψδ[        (1:δNp) ]
#       δd  = @view ψδ[ δNp .+ (1:δNp) ]
#       δh  = @view ψδ[ 2δNp .+ (1:δNp) ]
#       dψ = @view dψV[       (1:δNp) ]
#       tlast = tnext
#       #@show (t/year_seconds, Vmax)
#       push!(stations.t, t)
      
#       numstations = length(stations.data)
#       for s = 1:numstations
#         f = stations.face[s] # get face station s is on. 
#         n = stations.ind[s] + FToδstarts[f] - 1 # calculate global station index.
#         push!(stations.data[s].Vd, Vd[n]) # append slip rate at station s
#         push!(stations.data[s].Vh, Vh[n]) # append slip rate at station s

#         push!(stations.data[s].θ, (p.RSDc * exp((ψ[n] - p.RSf0) / p.RSb) /
#                                    p.RSV0))
#         push!(stations.data[s].δd, δd[n])
#         push!(stations.data[s].δh, δh[n])
#         push!(stations.data[s].τd, p.τd[n] - p.η * Vd[n])
#         push!(stations.data[s].τh, p.τh[n] - p.η * Vh[n])
#          push!(stations.data[s].σ, p.σ)
#       end
#       println("took a step")
#       println(stations.t)
#       # if length(t) == 1 or if tdump = 10years have passed, dump data to file
#       if length(stations.t) == 1 ||
#         ceil((stations.t[end] / tdump)) > ceil((stations.t[end-1] / tdump))
#         println("saving data with basename = $base_name")
#         for s = 1:numstations
#           open("$(base_name)$(stations.xs[s])_$(stations.ys[s]).dat", "w") do f # This will overwrite the file everytime (it's not appending it!)
#             write(f, "t slip_d slip_h slip_rate_d slip_rate_h shear_stress_d shear_stress_h normal_stress state\n")
#             t = stations.t
#             δd = stations.data[s].δd
#             δh = stations.data[s].δh
#             Vd = stations.data[s].Vd
#             Vh = stations.data[s].Vh
#             θ = stations.data[s].θ
#             τd = stations.data[s].τd
#             τh = stations.data[s].τh
#             σ = stations.data[s].σ
#             for n = 1:length(t)
#               write(f, "$(t[n]) $(δd[n]) $(δh[n]) $(log10(abs(Vd[n]))) $(log10(abs(Vh[n]))) $(τd[n]) $(τh[n]) $(σ[n]) $(log10(θ[n]))\n")
#             end
#           end
#         end
#       end
#     end
#   end
#   Vmax
# end


function plot_RSa(RSa, lop, FToB, FToE, FToLF, FToδstarts, nfaces, psi)
    xd_all  = Float64[]
    y_all   = Float64[]
    RSa_all = Float64[]

    for f = 1:nfaces
        if FToB[f] ∈ (RS_FAULT, VP_FAULT)
            (e1, _) = FToE[:, f]
            (lf1, _) = FToLF[:, f]
            yf  = lop[e1].facecoord[2][lf1]
            zf  = lop[e1].facecoord[3][lf1]
            xdf = zf ./ sind(psi)
            δrng = FToδstarts[f]:(FToδstarts[f+1]-1)
            for n = 1:length(δrng)
                push!(xd_all,  -xdf[n])        # down-dip distance, positive = deeper
                push!(y_all,    yf[n])          # along-strike position
                push!(RSa_all,  RSa[δrng[n]])
            end
        end
    end

    Plots.scatter(y_all, xd_all;
        marker_z          = RSa_all,
        color             = :viridis,
        markerstrokewidth = 0,
        markersize        = 4,
        xlabel            = "Along-strike y [km]",
        ylabel            = "Down-dip distance [km]",
        yflip             = true,       # deeper at bottom
        colorbar_title    = "a",
        title             = "Rate-and-state parameter a",
        legend            = false)
end

  export setupfaultstations #savefaultstation, 
  export setup_off_faultstations
  export read_params_3D,  plot_slip, plot_fault_time_series, find_ind 
  export find_station_index, read_inp_3d
  export stepcheck
  export animate_slip, interp1
  export plot_RSa