# Del3D Julia kernel draft

This is a first-pass Julia port of the core `d3.c` incremental 3D Delaunay / regular triangulation kernel.

Design choices in this draft:

- Coordinates, lifted coordinates, spheres, and all intermediate predicate values are `Float64`.
- Weighted sites use `sq = x^2 + y^2 + z^2 - weight`; `weights` may be integers or floats.
- The corner table keeps the C zero-based logical numbering internally.
- `Corner` is a packed `UInt64`: 16 bits for vertex id, 32 bits for opposite corner id, and 16 flag bits.
- Vertex id `0` is the internally-created point at infinity.
- The initializer finds three non-collinear finite points, creates the infinity vertex, and seeds the mesh with the two opposite infinite tetrahedra of that finite triangle.
- The first off-plane point is moved immediately after the seed triangle so the two-tetra seed is resolved before ordinary insertions continue.
- The result contains a compact corner table including infinite tetrahedra, the internal vertex list, a final used-vertex mask, and dropped/hidden/vanished point records.

Basic use:

```julia
using Pkg
Pkg.develop(path="/path/to/Del3D")

using Del3D

points = [
    (0.0, 0.0, 0.0),
    (1.0, 0.0, 0.0),
    (0.0, 1.0, 0.0),
    (0.0, 0.0, 1.0),
]

res = triangulate(points; audit=true)

length(res.corners)       # compact corner count, multiple of 4
res.vertices[1]           # point at infinity, internal vertex id 0
vertices_of_tetra(res.corners, 0)
audit_result(res)
```

Weighted use:

```julia
weights = [0, 0, 0, 4]
res = triangulate(points; weights=weights, audit=true)
```

Notes:

- The code follows the C implementation's `d == 0` behavior. It does not introduce a new finite `d == 0` tetrahedron rule.
- Duplicate detection follows the C code and compares only `x,y,z`, not lifted weight.
- Dropped-point nearest pointers are recomputed against the final retained finite vertices in power distance.
- This draft is intended as a kernel for review and extension; add benchmark-driven block storage later.

Benchmarks:

- Allocation microbenchmarks for locate/insert hot-path calls are in `bench/locate_insert_alloc.jl`.
- Run with:

```julia
julia --project=. bench/locate_insert_alloc.jl
```

- To enforce threshold checks (non-zero exit on regression), run:

```julia
julia --project=. bench/locate_insert_alloc.jl --check
```
