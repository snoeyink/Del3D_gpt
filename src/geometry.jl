"""
    Vertex(x, y, z; weight=0, original=0)

Finite weighted site. The lifted coordinate is stored as
`x^2 + y^2 + z^2 - weight`, so integer weights are supported without changing
the corner algorithm. Coordinates and lifted coordinates are stored as Float64.
"""
struct Vertex
    x::Float64
    y::Float64
    z::Float64
    sq::Float64
    original::Int32
end

function Vertex(x::Real, y::Real, z::Real; weight::Real=0, original::Integer=0)
    xx = Float64(x)
    yy = Float64(y)
    zz = Float64(z)
    ww = Float64(weight)
    sq = muladd(zz, zz, muladd(yy, yy, xx * xx)) - ww
    return Vertex(xx, yy, zz, sq, Int32(original))
end

@inline _infinity_vertex() = Vertex(0.0, 0.0, 0.0, 1.0, Int32(0))
@inline _is_infinite_vertex_id(v::Integer)::Bool = Int(v) == 0
@inline lifted_weight(v::Vertex)::Float64 = muladd(v.z, v.z, muladd(v.y, v.y, v.x * v.x)) - v.sq

struct Sphere
    x::Float64
    y::Float64
    z::Float64
    sq::Float64
end

Sphere() = Sphere(0.0, 0.0, 0.0, 0.0)


@inline function _sphere_dot(sp::Sphere, pv::Vertex, sv::Vertex)::Float64
    dx = pv.x - sv.x
    dy = pv.y - sv.y
    dz = pv.z - sv.z
    dsq = pv.sq - sv.sq
    return muladd(sp.sq, dsq, muladd(sp.z, dz, muladd(sp.y, dy, sp.x * dx)))
end

@inline _det2(a0::Float64, a1::Float64, b0::Float64, b1::Float64)::Float64 = muladd(a0, b1, -(b0 * a1))

function _make_sphere(vertices::Vector{Vertex}, v0id::Integer, v1id::Integer, v2id::Integer, pvid::Integer)::Sphere
    pv = vertices[Int(pvid) + 1]
    v0 = vertices[Int(v0id) + 1]
    v1 = vertices[Int(v1id) + 1]
    v2 = vertices[Int(v2id) + 1]

    if _is_infinite_vertex_id(v0id)
        x0 = v0.x; y0 = v0.y; z0 = v0.z; sq0 = v0.sq
    else
        x0 = v0.x - pv.x; y0 = v0.y - pv.y; z0 = v0.z - pv.z; sq0 = v0.sq - pv.sq
    end

    if _is_infinite_vertex_id(v1id)
        x1 = v1.x; y1 = v1.y; z1 = v1.z; sq1 = v1.sq
    else
        x1 = v1.x - pv.x; y1 = v1.y - pv.y; z1 = v1.z - pv.z; sq1 = v1.sq - pv.sq
    end

    if _is_infinite_vertex_id(v2id)
        D && _dcheck(false, "unexpected infinity vertex in v2 position during sphere construction")
        x2 = v2.x; y2 = v2.y; z2 = v2.z; sq2 = v2.sq
    else
        x2 = v2.x - pv.x; y2 = v2.y - pv.y; z2 = v2.z - pv.z; sq2 = v2.sq - pv.sq
    end

    xy = _det2(x0, x1, y0, y1)
    xz = _det2(x0, x1, z0, z1)
    yz = _det2(y0, y1, z0, z1)
    xs = _det2(x0, x1, sq0, sq1)
    ys = _det2(y0, y1, sq0, sq1)
    zs = _det2(z0, z1, sq0, sq1)

    return Sphere(
        muladd(-y2, zs, muladd(z2, ys, -(sq2 * yz))),
        muladd(x2, zs, muladd(-z2, xs, sq2 * xz)),
        muladd(-x2, ys, muladd(y2, xs, -(sq2 * xy))),
        muladd(x2, yz, muladd(-y2, xz, z2 * xy)),
    )
end

@inline function _equal_xyz(a::Vertex, b::Vertex)::Bool
    return a.x == b.x && a.y == b.y && a.z == b.z && a.sq == b.sq
end
