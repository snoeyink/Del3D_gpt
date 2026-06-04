using Test
using Del3D

pts = [
    (0.0, 0.0, 0.0),
    (1.0, 0.0, 0.0),
    (0.0, 1.0, 0.0),
    (0.0, 0.0, 1.0),
]

res = triangulate(pts; audit=true)
@test length(res.vertices) == 5 # infinity plus four finite vertices
@test length(res.corners) % 4 == 0
@test audit_result(res)
@test isempty(res.dropped)

# Duplicate xyz is dropped and points at a retained finite vertex.
res2 = triangulate(vcat(pts, [(0.0, 0.0, 0.0)]); audit=true)
@test !isempty(res2.dropped)
@test audit_result(res2)
