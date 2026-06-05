using Test
using Random
using Del3D

@testset "Table parity" begin
    @test Del3D.OFFSET == (
        (0, 0, 0, 0),
        (1, 1, 1, -3),
        (2, 2, -2, -2),
        (3, -1, -1, -1),
    )
    @test Del3D.DROP == (
        (2, 1, 3),
        (0, 2, 3),
        (1, 0, 3),
        (0, 1, 2),
    )
    @test Del3D.INVDROP == (
        (4, 1, 0, 2),
        (0, 4, 1, 2),
        (1, 0, 4, 2),
        (0, 1, 2, 4),
    )
    @test Del3D.INDOFF == (
        ((5, 5, 5, 5), (0, -1, 1, 2), (0, -1, -2, 1), (0, -3, -2, -1)),
        ((1, 0, 2, 3), (5, 5, 5, 5), (-2, 0, -1, 1), (-2, 0, -3, -1)),
        ((2, 1, 0, 3), (-1, 1, 0, 2), (-1, -2, 0, 1), (-3, -2, 0, -1)),
        ((1, 2, 3, 0), (1, -1, 2, 0), (-2, -1, 1, 0), (-2, -3, -1, 0)),
    )
end

@testset "Stack32" begin
    s = Del3D.Stack32(3)

    @test isempty(s)
    @test s.top == 0
    @test length(s.data) == 3

    @test push!(s, UInt32(11)) === s
    @test push!(s, UInt32(22)) === s
    @test push!(s, UInt32(33)) === s
    @test !isempty(s)
    @test s.top == 3

    @test pop!(s) == UInt32(33)
    @test pop!(s) == UInt32(22)
    @test s.top == 1

    @test empty!(s) === s
    @test isempty(s)
    @test s.top == 0

    @test push!(s, UInt32(44)) === s
    @test pop!(s) == UInt32(44)
    @test isempty(s)

    if Del3D.D
        @test_throws ArgumentError pop!(s)

        s2 = Del3D.Stack32(1)
        @test push!(s2, UInt32(55)) === s2
        @test_throws ArgumentError push!(s2, UInt32(66))
    end
end

@inline function orient3(a::Del3D.Vertex, b::Del3D.Vertex, c::Del3D.Vertex, d::Del3D.Vertex)
    ux = b.x - a.x; uy = b.y - a.y; uz = b.z - a.z
    vx = c.x - a.x; vy = c.y - a.y; vz = c.z - a.z
    wx = d.x - a.x; wy = d.y - a.y; wz = d.z - a.z
    cx = muladd(uy, vz, -(uz * vy))
    cy = muladd(uz, vx, -(ux * vz))
    cz = muladd(ux, vy, -(uy * vx))
    return muladd(cz, wz, muladd(cy, wy, cx * wx))
end

function check_corner_invariants(res::Del3D.DelaunayResult)
    corners = res.corners
    n = length(corners)
    @test n % 4 == 0

    for c in 0:(n - 1)
        oc = opp(corners[c + 1])
        oi = Int(oc)
        @test 0 <= oi < n
        @test opp(corners[oi + 1]) == UInt32(c)

        b = Int(Del3D.basecorner(c))
        ci = Del3D.index(c)
        for j in 0:3
            j == ci && continue
            k = Del3D._in_opp(corners, j, c)
            ki = Int(k)
            @test 0 <= ki < n
            @test vertex(corners[b + j + 1]) == vertex(corners[ki + 1])
        end
    end
end

function check_finite_tetra_ordering_and_orientation(res::Del3D.DelaunayResult)
    corners = res.corners
    verts = res.vertices
    nt = length(corners) ÷ 4
    found_finite = false

    for t in 0:(nt - 1)
        v = Del3D.vertices_of_tetra(corners, t)
        if any(==(UInt16(0)), v)
            continue
        end

        found_finite = true
        sortedv = sort(collect(v))

        # first two may be swapped, but they must be the two smallest ids
        @test Set((v[1], v[2])) == Set((sortedv[1], sortedv[2]))
        @test v[3] == sortedv[3]
        @test v[4] == sortedv[4]

        a = verts[Int(v[1]) + 1]
        b = verts[Int(v[2]) + 1]
        c = verts[Int(v[3]) + 1]
        d = verts[Int(v[4]) + 1]
        @test orient3(a, b, c, d) != 0.0
    end

    @test found_finite
end

@testset "Orientation checker" begin
    vertices = Del3D.Vertex[
        Del3D.Vertex(0.0, 0.0, 0.0, 1.0, Int32(0)),
        Del3D.Vertex(0.0, 0.0, 0.0; original=1),
        Del3D.Vertex(1.0, 0.0, 0.0; original=2),
        Del3D.Vertex(0.0, 1.0, 0.0; original=3),
        Del3D.Vertex(0.0, 0.0, 1.0; original=4),
    ]

    good = Corner[
        Corner(1, 0; flags=Del3D.STATUS_ACTIVE),
        Corner(2, 1; flags=Del3D.STATUS_ACTIVE),
        Corner(3, 2; flags=Del3D.STATUS_ACTIVE),
        Corner(4, 3; flags=Del3D.STATUS_ACTIVE),
    ]
    @test Del3D.audit_orientations(good, vertices)

    bad = Corner[
        Corner(2, 0; flags=Del3D.STATUS_ACTIVE),
        Corner(1, 1; flags=Del3D.STATUS_ACTIVE),
        Corner(3, 2; flags=Del3D.STATUS_ACTIVE),
        Corner(4, 3; flags=Del3D.STATUS_ACTIVE),
    ]
    @test_throws AssertionError Del3D.audit_orientations(bad, vertices)
end

@testset "4-point simplex" begin
    pts = [
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0),
        (0.0, 1.0, 0.0),
        (0.0, 0.0, 1.0),
    ]
    res = triangulate(pts; audit=true)
    @test length(res.vertices) == 5
    @test isempty(res.dropped)
    @test audit_result(res)
    check_corner_invariants(res)
    check_finite_tetra_ordering_and_orientation(res)
end

@testset "5-point nondegenerate" begin
    pts = [
        (0.0, 0.0, 0.0),
        (2.0, 0.0, 0.0),
        (0.0, 2.0, 0.0),
        (0.0, 0.0, 2.0),
        (1.0, 1.0, 1.0),
    ]
    res = triangulate(pts; audit=true)
    @test length(res.vertices) == 6
    @test isempty(res.dropped)
    @test audit_result(res)
    check_corner_invariants(res)
    check_finite_tetra_ordering_and_orientation(res)
end

@testset "Cube and small grid" begin
    cube = [(Float64(x), Float64(y), Float64(z)) for x in 0:1 for y in 0:1 for z in 0:1]
    res_cube = triangulate(cube; audit=true)
    @test isempty(res_cube.dropped)
    @test audit_result(res_cube)
    check_corner_invariants(res_cube)
    check_finite_tetra_ordering_and_orientation(res_cube)

    grid = [(Float64(x), Float64(y), Float64(z)) for x in 0:2 for y in 0:1 for z in 0:1]
    res_grid = triangulate(grid; audit=true)
    @test audit_result(res_grid)
    check_corner_invariants(res_grid)
    check_finite_tetra_ordering_and_orientation(res_grid)
end

@testset "Compaction preserves opposite pointers" begin
    pts = [(Float64(x), Float64(y), Float64(z)) for x in 0:2 for y in 0:2 for z in 0:2]
    res = triangulate(pts; audit=true)
    n = length(res.corners)
    @test n % 4 == 0

    for c in 0:(n - 1)
        oc = opp(res.corners[c + 1])
        oi = Int(oc)
        @test 0 <= oi < n
        @test opp(res.corners[oi + 1]) == UInt32(c)
    end
end

@testset "Random deterministic integer lattice inputs" begin
    rng = MersenneTwister(20260604)

    for n in (10, 20, 30)
        pts = Vector{NTuple{3, Float32}}(undef, n)
        for i in 1:n
            x = Float32(rand(rng, -1023:1023))
            y = Float32(rand(rng, -1023:1023))
            z = Float32(rand(rng, -1023:1023))
            pts[i] = (x, y, z)
        end

        res = triangulate(pts; audit=true, rng=MersenneTwister(111 + n))
        @test audit_result(res)
        check_corner_invariants(res)
    end
end

struct TooManyPoints <: AbstractVector{NTuple{3, Float32}} end
Base.IndexStyle(::Type{TooManyPoints}) = IndexLinear()
Base.size(::TooManyPoints) = (Int(typemax(UInt16)) + 1,)
Base.getindex(::TooManyPoints, ::Int) = (Float32(0), Float32(0), Float32(0))

@testset "Invalid input and limits" begin
    @test_throws ArgumentError triangulate(TooManyPoints())

    @test_throws ArgumentError triangulate([
        (0.0, 0.0, 0.0),
        (0.0, 0.0, 0.0),
        (0.0, 0.0, 0.0),
    ])

    @test_throws ArgumentError triangulate([
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0),
        (2.0, 0.0, 0.0),
        (3.0, 0.0, 0.0),
    ])

    @test_throws ArgumentError triangulate([
        (0.0, 0.0, 0.0),
        (1.0, 0.0, 0.0),
        (0.0, 1.0, 0.0),
        (1.0, 1.0, 0.0),
    ])
end
