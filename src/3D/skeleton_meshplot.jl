using Plots
pyplot()  # or gr()

const HEX_EDGES = [
        (7,8),(5,6),(3,4),(1,2),   # y-direction edges
        (7,5),(8,6),(3,1),(4,2),   # z-direction edges
        (7,3),(8,4),(5,1),(6,2),   # x-direction edges
]

function skeleton_mesh(verts, EToV)

    # 12 edges per hex element (local row indices into each column of EToV)
    # EToV rows are ordered as two x-layers, each with two z-layers, each a y-edge:
    #   rows 7-8: near-x, bottom-z  |  rows 5-6: near-x, top-z
    #   rows 3-4: far-x,  bottom-z  |  rows 1-2: far-x,  top-z
   

    # --- build unique edge list ---
    edges = Set{Tuple{Int,Int}}()
    for e in 1:size(EToV, 2)
        for (a, b) in HEX_EDGES
            push!(edges, minmax(EToV[a, e], EToV[b, e]))
        end
    end

    # --- plot ---
    p = plot3d(legend = false, title = "Mesh Skeleton",
           xlabel = "x [km]", ylabel = "y [km]", zlabel = "z [km]")
           
    for (i, j) in edges
        plot3d!(p,
            [verts[1,i], verts[1,j]],
            [verts[2,i], verts[2,j]],
            [verts[3,i], verts[3,j]],
            color = :black, linewidth = 1)
    end

    scatter3d!(p, verts[1,:], verts[2,:], verts[3,:],
            color = :red, markersize = 3)

    display(p)

end

function plot_vectorfield_3D(coords, vectors; scale=1.0, title="Vector Field", xlabel="x", ylabel="y", zlabel="z")
    # coords:  N×3 matrix of (x, y, z) positions
    # vectors: N×3 matrix of (vx, vy, vz) components

    fig = plt.figure()
    ax = fig.add_subplot(111, projection="3d")

    ax.quiver(
        coords[:, 1], coords[:, 2], coords[:, 3],   # positions
        vectors[:, 1], vectors[:, 2], vectors[:, 3], # directions
        length = scale,
        normalize = true,   # normalize arrow lengths; set false to show magnitude
        color = "blue",
        alpha = 0.6
    )

    ax.set_xlabel(xlabel)
    ax.set_ylabel(ylabel)
    ax.set_zlabel(zlabel)
    ax.set_title(title)
    display(fig)
end

function plot_surface_vectorfield(lop, FToB, FToE, FToLF, u, v, w, urng)
    coords  = Matrix{Float64}(undef, 0, 3)
    vectors = Matrix{Float64}(undef, 0, 3)

    nfaces = size(FToE, 2)
    for f in 1:nfaces
        FToB[f] == 0 && continue   # skip interior faces

        (e1, _)  = FToE[:, f]
        (lf1, _) = FToLF[:, f]

        xf = lop[e1].facecoord[1][lf1]
        yf = lop[e1].facecoord[2][lf1]
        zf = lop[e1].facecoord[3][lf1]

        rng = urng[e1]
        uf = lop[e1].eQRST[lf1] * u[rng]
        vf = lop[e1].eQRST[lf1] * v[rng]
        wf = lop[e1].eQRST[lf1] * w[rng]

        coords  = [coords;  [xf[:] yf[:] zf[:]]]
        vectors = [vectors; [uf[:] vf[:] wf[:]]]
    end

    plot_vectorfield_3D(coords, vectors)
end

export skeleton_mesh, plot_surface_vectorfield