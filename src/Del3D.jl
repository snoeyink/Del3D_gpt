module Del3D

using Random

export Vertex,
       Corner,
       Sphere,
       DroppedPoint,
       DelaunayResult,
       triangulate,
       audit_result,
    audit_orientations,
       corner,
       tetra,
       index,
       basecorner,
       lastcorner,
       vertex,
       opp,
       flags,
       vertices_of_tetra,
       opposite_corner,
       lifted_weight

const D::Bool = true # debug/audit flag
const Measure_Alloc::Bool = false   # set true to print per-chunk allocations inside _insert!
@inline function _dcheck(cond::Bool, msg::AbstractString)
    D && !cond && throw(AssertionError(msg))
    return nothing
end

const NULL_CORNER = typemax(UInt32)
const NULL_TETRA = typemax(UInt32)

const STATUS_MASK = UInt16(0x0003)
const STATUS_FREE = UInt16(0x0000)
const STATUS_ACTIVE = UInt16(0x0001)
const STATUS_KILLED = UInt16(0x0002)

const VERT_MASK64 = UInt64(0xffff)
const OPP_MASK64 = UInt64(0xffff_ffff)

const STACK_SMALL = 64
const STACK_LARGE = 128

include("stack32.jl") # Stack32, a simple stack type for UInt32 elements, used for internal stacks in _insert!
include("corner.jl") # Corner type and related functions
include("geometry.jl") # Vertex and Sphere types and related functions


mutable struct D3State{R<:AbstractRNG}
    vertices::Vector{Vertex}
    corners::Vector{Corner}
    spheres::Vector{Sphere}
    used::BitVector
    free_tetra::UInt32
    live_tetra::Int
    max_tetra::Int
    dfs::Stack32
    idfs::Stack32
    nhbr::Stack32
    kill::Stack32
    rng::R
    forgetlimit::Int
end

@inline _at(st::D3State, c::Integer)::Corner = st.corners[Int(c) + 1]
@inline _vertex_id(st::D3State, c::Integer)::UInt16 = vertex(_at(st, c))
@inline _opp(st::D3State, c::Integer)::UInt32 = opp(_at(st, c))
@inline _vertex(st::D3State, v::Integer)::Vertex = st.vertices[Int(v) + 1]
@inline _tetra_status(st::D3State, t::Integer)::UInt16 = flags(_at(st, corner(t, 0))) & STATUS_MASK
@inline _dead(st::D3State, t::Integer)::Bool = _tetra_status(st, t) != STATUS_ACTIVE

function _set_corner!(st::D3State, c::Integer, v::Integer, op::Integer)
    k = Int(c) + 1
    st.corners[k] = Corner(v, op; flags=flags(st.corners[k]))
    return nothing
end

function _set_opp!(st::D3State, c::Integer, op::Integer)
    k = Int(c) + 1
    old = st.corners[k]
    st.corners[k] = Corner(vertex(old), op; flags=flags(old))
    return nothing
end

function _set_vcn!(st::D3State, c::Integer, v::Integer, op::Integer)
    _set_corner!(st, c, v, op)
    _set_opp!(st, op, c)
    return nothing
end

function _set_tetra_status!(st::D3State, t::Integer, status::UInt16)
    b = Int(corner(t, 0))
    @inbounds for k in 0:3
        idx = b + k + 1
        st.corners[idx] = _with_status(st.corners[idx], status)
    end
    return nothing
end

function _kill_tetra!(st::D3State, t::Integer)
    _set_tetra_status!(st, t, STATUS_KILLED)
    return nothing
end

@inline function _in_opp(st::D3State, i::Integer, c::Integer)::UInt32
    op = _opp(st, c)
    D && _dcheck(op != NULL_CORNER, "corner has NULL opposite")
    return UInt32(Int(op) + _indoff(index(c), index(op), i))
end

@inline function _in_opp(corners::AbstractVector{Corner}, i::Integer, c::Integer)::UInt32
    op = opp(corners[Int(c) + 1])
    D && _dcheck(op != NULL_CORNER, "corner has NULL opposite")
    return UInt32(Int(op) + _indoff(index(c), index(op), i))
end

struct DroppedPoint
    vertex::UInt16
    nearest::UInt16
    reason::Symbol
end

struct DelaunayResult
    corners::Vector{Corner}
    vertices::Vector{Vertex}
    dropped::Vector{DroppedPoint}
    used_vertices::BitVector
end

struct LocateResult
    code::Symbol
    tetra::Int
    corner::UInt32
    steps::Int
end

function _add_free_range!(st::D3State, lo::Integer, hi::Integer)
    hi < lo && return nothing
    @inbounds for t in Int(hi):-1:Int(lo)
        _set_tetra_status!(st, t, STATUS_FREE)
        _set_opp!(st, corner(t, 0), st.free_tetra == NULL_TETRA ? NULL_CORNER : st.free_tetra)
        st.free_tetra = UInt32(t)
    end
    return nothing
end

function _grow_tetra_storage!(st::D3State, min_capacity::Integer)
    oldcap = length(st.spheres)
    newcap = max(Int(min_capacity), max(16, 2 * oldcap))
    if newcap > oldcap
        append!(st.spheres, fill(Sphere(), newcap - oldcap))
        append!(st.corners, fill(Corner(0, NULL_CORNER; flags=STATUS_FREE), 4 * (newcap - oldcap)))
        _add_free_range!(st, oldcap, newcap - 1)
    end
    return nothing
end

function _start_tetra!(st::D3State)::Int
    if st.free_tetra == NULL_TETRA
        _grow_tetra_storage!(st, length(st.spheres) + 1)
    end

    t = Int(st.free_tetra)
    next = opp(_at(st, corner(t, 0)))
    st.free_tetra = next == NULL_CORNER ? NULL_TETRA : next

    D && _dcheck(_dead(st, t), "attempted to reuse an active tetrahedron $t")
    _set_tetra_status!(st, t, STATUS_ACTIVE)
    st.live_tetra = t
    if st.max_tetra <= t
        st.max_tetra = t + 1
    end
    return t
end

function _free_tetra!(st::D3State, t::Integer)
    D && _dcheck(_tetra_status(st, t) == STATUS_KILLED, "attempted to free a tetrahedron that was not killed: $t")
    _set_tetra_status!(st, t, STATUS_FREE)
    if st.max_tetra - Int(t) < st.forgetlimit
        _set_opp!(st, corner(t, 0), st.free_tetra == NULL_TETRA ? NULL_CORNER : st.free_tetra)
        st.free_tetra = UInt32(t)
    end
    return nothing
end

function _initialize_state(vertices::Vector{Vertex}; tetra_capacity::Integer, rng::R, forgetlimit::Integer) where {R<:AbstractRNG}
    length(vertices) >= 4 || throw(ArgumentError("need at least three finite seed vertices"))
    capacity = max(Int(tetra_capacity), 2)
    corners = fill(Corner(0, NULL_CORNER; flags=STATUS_FREE), 4 * capacity)
    spheres = fill(Sphere(), capacity)
    used = falses(length(vertices))

    st = D3State(vertices, corners, spheres, used, NULL_TETRA, 0, 2,
                 Stack32(STACK_LARGE), Stack32(STACK_SMALL), Stack32(STACK_LARGE), Stack32(STACK_SMALL), rng, Int(forgetlimit))


    # Two infinite tetrahedra: [inf, a, b, c] and [a, inf, b, c].
    # They are the two orientations of the same finite triangle coned to infinity.
    _set_corner!(st, corner(0, 0), 0, corner(1, 1))
    _set_corner!(st, corner(0, 1), 1, corner(1, 0))
    _set_corner!(st, corner(0, 2), 2, corner(1, 2))
    _set_corner!(st, corner(0, 3), 3, corner(1, 3))

    _set_corner!(st, corner(1, 0), 1, corner(0, 1))
    _set_corner!(st, corner(1, 1), 0, corner(0, 0))
    _set_corner!(st, corner(1, 2), 2, corner(0, 2))
    _set_corner!(st, corner(1, 3), 3, corner(0, 3))

    _set_tetra_status!(st, 0, STATUS_ACTIVE)
    _set_tetra_status!(st, 1, STATUS_ACTIVE)

    st.spheres[1] = _make_sphere(vertices, 0, 1, 2, 3)
    st.spheres[2] = _make_sphere(vertices, 1, 0, 2, 3)

    used[1] = true
    used[2] = true
    used[3] = true
    used[4] = true

    _add_free_range!(st, 2, capacity - 1)
    return st
end

function _loc_sphere!(st::D3State, pvid::UInt16, start::Integer)::LocateResult
    pv = _vertex(st, pvid)
    guard = 2 * st.max_tetra + 4
    c1 = corner(start, 0)
    s1 = st.spheres[Int(start) + 1]
    I1 = _sphere_dot(s1, pv, _vertex(st, _vertex_id(st, Int(c1) + 3)))

    if I1 < 0.0
        return LocateResult(:found, Int(start), NULL_CORNER, 1)
    end

    while (guard -= 1) > 0
        c2 = _opp(st, c1)
        s2 = st.spheres[tetra(c2) + 1]
        I2 = _sphere_dot(s2, pv, _vertex(st, _vertex_id(st, lastcorner(c2))))

        if I2 < 0.0
            return LocateResult(:found, tetra(c2), NULL_CORNER, 2 * st.max_tetra + 5 - guard)
        end

        d = muladd(s2.sq, I1, -(s1.sq * I2))
        if d == 0.0
            if _equal_xyz(pv, _vertex(st, _vertex_id(st, c2)))
                return LocateResult(:duplicate, -1, c2, 2 * st.max_tetra + 5 - guard)
            end
            j = index(c2)
            ctest = UInt32(Int(c2) + _offset(1, j))
            if _equal_xyz(pv, _vertex(st, _vertex_id(st, ctest)))
                return LocateResult(:duplicate, -1, ctest, 2 * st.max_tetra + 5 - guard)
            end
            ctest = UInt32(Int(c2) + _offset(2, j))
            if _equal_xyz(pv, _vertex(st, _vertex_id(st, ctest)))
                return LocateResult(:duplicate, -1, ctest, 2 * st.max_tetra + 5 - guard)
            end
            ctest = UInt32(Int(c2) + _offset(3, j))
            if _equal_xyz(pv, _vertex(st, _vertex_id(st, ctest)))
                return LocateResult(:duplicate, -1, ctest, 2 * st.max_tetra + 5 - guard)
            end

            # Same-sphere or exact-on-boundary fallback from the C code.
            d = rand(st.rng, Bool) ? 0.5 : -0.5
        end

        if d < 0.0
            c1 = _increment(c1)
        else
            c1 = _increment(c2)
            s1 = s2
            I1 = I2
        end
    end

    return LocateResult(:failed, -1, NULL_CORNER, 0)
end

function _fill_new_corner!(st::D3State, newbase::Integer, k::Integer, deadbase::Integer,
                           jdead::Integer, pvid::UInt16)::UInt16
    j = Int(jdead)
    i = _drop(jdead, k)
    c = Int(deadbase) + i
    v = _vertex_id(st, c)
    nc = _opp(st, c)

    while _dead(st, tetra(nc))
        ni = index(nc)
        off = _indoff(i, ni, j)
        j = ni
        i = ni + off
        c = Int(nc) + off
        nc = _opp(st, c)
    end

    nc = _opp(st, nc)
    D && _dcheck(_vertex_id(st, nc) == pvid, "expected to find a new tetrahedron using vertex $(Int(pvid))")
    newopp = Int(nc) - 3 + _invdrop(i, j)
    _set_corner!(st, Int(newbase) + Int(k), v, newopp)
    return v
end

function _insert!(st::D3State, pvid::UInt16, p::Integer)
    if Measure_Alloc
        _insert_measured!(st, pvid, p)
    else
        _insert_core!(st, pvid, p)
    end
end

function _insert_core!(st::D3State, pvid::UInt16, p::Integer)
    empty!(st.dfs)
    empty!(st.idfs)
    empty!(st.nhbr)
    empty!(st.kill)
    pv = _vertex(st, pvid)

    b = corner(p, 0)
    push!(st.kill, UInt32(p))
    _kill_tetra!(st, p)
    @inbounds for k in 0:3
        push!(st.dfs, _opp(st, Int(b) + k))
    end

    while !isempty(st.dfs)
        c = pop!(st.dfs)
        pcur = tetra(c)
        D && _dcheck(_dead(st, tetra(_opp(st, c))), "dfs stack element has a non-dead neighbor")
        _dead(st, pcur) && continue

        d = _sphere_dot(st.spheres[pcur + 1], pv, _vertex(st, _vertex_id(st, lastcorner(c))))

        if d < 0.0
            _kill_tetra!(st, pcur)
            push!(st.kill, UInt32(pcur))
            j = index(c)
            push!(st.dfs, _opp(st, Int(c) + _offset(1, j)))
            push!(st.dfs, _opp(st, Int(c) + _offset(2, j)))
            push!(st.dfs, _opp(st, Int(c) + _offset(3, j)))
        elseif d > 0.0 || st.spheres[pcur + 1].sq > 0.0
            push!(st.nhbr, _opp(st, c))
            tnew = _start_tetra!(st)
            newlast = corner(tnew, 3)
            _set_vcn!(st, newlast, pvid, c)
        else
            dead_neighbor_t = tetra(_opp(st, c))
            if st.spheres[dead_neighbor_t + 1].sq == 0.0
                push!(st.idfs, c)
            else
                _kill_tetra!(st, pcur)
                push!(st.kill, UInt32(pcur))
                j = index(c)
                push!(st.idfs, _opp(st, Int(c) + _offset(1, j)))
                push!(st.idfs, _opp(st, Int(c) + _offset(2, j)))
                push!(st.idfs, _opp(st, Int(c) + _offset(3, j)))
            end
        end
    end

    while !isempty(st.idfs)
        c = pop!(st.idfs)
        pcur = tetra(c)
        D && _dcheck(_dead(st, tetra(_opp(st, c))), "idfs stack element has a non-dead neighbor")
        _dead(st, pcur) && continue

        push!(st.nhbr, _opp(st, c))
        tnew = _start_tetra!(st)
        newlast = corner(tnew, 3)
        _set_vcn!(st, newlast, pvid, c)
    end

    while !isempty(st.nhbr)
        deadcorner = pop!(st.nhbr)
        jdead = index(deadcorner)
        D && _dcheck(_dead(st, tetra(deadcorner)), "corner on nhbr stack is not dead")

        newbase = Int(_opp(st, _opp(st, deadcorner))) - 3
        deadbase = Int(deadcorner) - jdead

        v0 = _fill_new_corner!(st, newbase, 0, deadbase, jdead, pvid)
        v1 = _fill_new_corner!(st, newbase, 1, deadbase, jdead, pvid)
        v2 = _fill_new_corner!(st, newbase, 2, deadbase, jdead, pvid)

        lastc = newbase + 3
        if D
            c = _opp(st, _opp(st, deadbase + jdead))
            _dcheck(_vertex_id(st, _in_opp(st, 0, c)) == v0, "v0 does not line up")
            _dcheck(_vertex_id(st, _in_opp(st, 1, c)) == v1, "v1 does not line up")
            _dcheck(_vertex_id(st, _in_opp(st, 2, c)) == v2, "v2 does not line up")
        end
        st.spheres[tetra(lastc) + 1] = _make_sphere(st.vertices, v0, v1, v2, pvid)
    end

    return nothing
end

function _insert_measured!(st::D3State, pvid::UInt16, p::Integer)
    alloc_A = @allocated begin
        empty!(st.dfs)
        empty!(st.idfs)
        empty!(st.nhbr)
        empty!(st.kill)
        pv = _vertex(st, pvid)

        b = corner(p, 0)
        push!(st.kill, UInt32(p))
        _kill_tetra!(st, p)
        @inbounds for k in 0:3
            push!(st.dfs, _opp(st, Int(b) + k))
        end
    end

    alloc_Bdfs = @allocated begin
        while !isempty(st.dfs)
            c = pop!(st.dfs)
            pcur = tetra(c)
            D && _dcheck(_dead(st, tetra(_opp(st, c))), "dfs stack element has a non-dead neighbor")
            _dead(st, pcur) && continue

            d = _sphere_dot(st.spheres[pcur + 1], pv, _vertex(st, _vertex_id(st, lastcorner(c))))

            if d < 0.0
                _kill_tetra!(st, pcur)
                push!(st.kill, UInt32(pcur))
                j = index(c)
                push!(st.dfs, _opp(st, Int(c) + _offset(1, j)))
                push!(st.dfs, _opp(st, Int(c) + _offset(2, j)))
                push!(st.dfs, _opp(st, Int(c) + _offset(3, j)))
            elseif d > 0.0 || st.spheres[pcur + 1].sq > 0.0
                push!(st.nhbr, _opp(st, c))
                tnew = _start_tetra!(st)
                newlast = corner(tnew, 3)
                _set_vcn!(st, newlast, pvid, c)
            else
                dead_neighbor_t = tetra(_opp(st, c))
                if st.spheres[dead_neighbor_t + 1].sq == 0.0
                    push!(st.idfs, c)
                else
                    _kill_tetra!(st, pcur)
                    push!(st.kill, UInt32(pcur))
                    j = index(c)
                    push!(st.idfs, _opp(st, Int(c) + _offset(1, j)))
                    push!(st.idfs, _opp(st, Int(c) + _offset(2, j)))
                    push!(st.idfs, _opp(st, Int(c) + _offset(3, j)))
                end
            end
        end
    end
    alloc_Bidfs = @allocated begin
        while !isempty(st.idfs)
            c = pop!(st.idfs)
            pcur = tetra(c)
            D && _dcheck(_dead(st, tetra(_opp(st, c))), "idfs stack element has a non-dead neighbor")
            _dead(st, pcur) && continue

            push!(st.nhbr, _opp(st, c))
            tnew = _start_tetra!(st)
            newlast = corner(tnew, 3)
            _set_vcn!(st, newlast, pvid, c)
        end
    end

    alloc_C = @allocated begin
        while !isempty(st.nhbr)
            deadcorner = pop!(st.nhbr)
            jdead = index(deadcorner)
            D && _dcheck(_dead(st, tetra(deadcorner)), "corner on nhbr stack is not dead")

            newbase = Int(_opp(st, _opp(st, deadcorner))) - 3
            deadbase = Int(deadcorner) - jdead

            v0 = _fill_new_corner!(st, newbase, 0, deadbase, jdead, pvid)
            v1 = _fill_new_corner!(st, newbase, 1, deadbase, jdead, pvid)
            v2 = _fill_new_corner!(st, newbase, 2, deadbase, jdead, pvid)

            lastc = newbase + 3
            if D 
                c = _opp(st, _opp(st, deadbase + jdead))
                D && _dcheck(_vertex_id(st, _in_opp(st, 0, c)) == v0, "v0 does not line up")
                D && _dcheck(_vertex_id(st, _in_opp(st, 1, c)) == v1, "v1 does not line up")
                D && _dcheck(_vertex_id(st, _in_opp(st, 2, c)) == v2, "v2 does not line up")
            end
            st.spheres[tetra(lastc) + 1] = _make_sphere(st.vertices, v0, v1, v2, pvid)
        end
    end

    println("_insert! alloc  A(setup+seed)=", alloc_A,
            "  Bdfs=", alloc_Bdfs,
            "  Bidfs=", alloc_Bidfs,
            "  C(nhbr-wire)=", alloc_C,
            "  total=", alloc_A + alloc_Bdfs + alloc_Bidfs + alloc_C)
    return nothing
end

function _compact_corners(st::D3State)::Vector{Corner}
    old_to_new = fill(-1, st.max_tetra)
    nt = 0
    @inbounds for t in 0:(st.max_tetra - 1)
        if !_dead(st, t)
            old_to_new[t + 1] = nt
            nt += 1
        end
    end

    out = Vector{Corner}(undef, 4 * nt)
    outc = 0
    @inbounds for t in 0:(st.max_tetra - 1)
        newt = old_to_new[t + 1]
        if newt >= 0
            for i in 0:3
                oldc = corner(t, i)
                c = _at(st, oldc)
                op = opp(c)
                opt = old_to_new[tetra(op) + 1]
                D && _dcheck(opt >= 0, "active corner points to a non-active tetrahedron")
                newop = corner(opt, index(op))
                out[outc + 1] = Corner(vertex(c), newop; flags=STATUS_ACTIVE)
                outc += 1
            end
        end
    end
    return out
end

function _used_vertex_mask(corners::AbstractVector{Corner}, nvertices::Integer)::BitVector
    used = falses(Int(nvertices))
    @inbounds for c in corners
        used[Int(vertex(c)) + 1] = true
    end
    return used
end

function _nearest_used_vertex(vertices::Vector{Vertex}, used::AbstractVector{Bool}, vi::Integer)::UInt16
    pv = vertices[Int(vi) + 1]
    best = UInt16(0)
    bestval = Inf
    found = false

    @inbounds for j in 1:(length(vertices) - 1)
        j == Int(vi) && continue
        used[j + 1] || continue
        q = vertices[j + 1]
        qweight = lifted_weight(q)
        dx = pv.x - q.x
        dy = pv.y - q.y
        dz = pv.z - q.z
        val = muladd(dz, dz, muladd(dy, dy, dx * dx)) - qweight
        if !found || val < bestval
            bestval = val
            best = UInt16(j)
            found = true
        end
    end

    return best
end

@inline function _xyz_tuple(p)
    return (Float64(p[1]), Float64(p[2]), Float64(p[3]))
end

function _finite_vertices(points::AbstractVector; weights=nothing)::Vector{Vertex}
    n = length(points)
    n <= Int(typemax(UInt16)) || throw(ArgumentError("at most $(Int(typemax(UInt16))) finite points are supported by UInt16 vertex ids"))
    verts = Vector{Vertex}(undef, n)

    if weights === nothing
        @inbounds for i in 1:n
            p = points[i]
            if p isa Vertex
                verts[i] = Vertex(p.x, p.y, p.z, p.sq, p.original == 0 ? Int32(i) : p.original)
            else
                x, y, z = _xyz_tuple(p)
                verts[i] = Vertex(x, y, z; weight=0.0, original=i)
            end
        end
    else
        length(weights) == n || throw(ArgumentError("weights length must match points length"))
        @inbounds for i in 1:n
            p = points[i]
            if p isa Vertex
                x = p.x; y = p.y; z = p.z
            else
                x, y, z = _xyz_tuple(p)
            end
            verts[i] = Vertex(x, y, z; weight=weights[i], original=i)
        end
    end

    return verts
end

@inline function _same_xyz(a::Vertex, b::Vertex)::Bool
    return a.x == b.x && a.y == b.y && a.z == b.z
end

@inline function _cross_norm2(a::Vertex, b::Vertex, c::Vertex)::Float64
    ux = b.x - a.x; uy = b.y - a.y; uz = b.z - a.z
    vx = c.x - a.x; vy = c.y - a.y; vz = c.z - a.z
    cx = muladd(uy, vz, -(uz * vy))
    cy = muladd(uz, vx, -(ux * vz))
    cz = muladd(ux, vy, -(uy * vx))
    return muladd(cz, cz, muladd(cy, cy, cx * cx))
end

@inline function _orient_to_triangle(a::Vertex, b::Vertex, c::Vertex, d::Vertex)::Float64
    ux = b.x - a.x; uy = b.y - a.y; uz = b.z - a.z
    vx = c.x - a.x; vy = c.y - a.y; vz = c.z - a.z
    wx = d.x - a.x; wy = d.y - a.y; wz = d.z - a.z
    cx = muladd(uy, vz, -(uz * vy))
    cy = muladd(uz, vx, -(ux * vz))
    cz = muladd(ux, vy, -(uy * vx))
    return muladd(cz, wz, muladd(cy, wy, cx * wx))
end

function _find_seed_triangle(finite::Vector{Vertex})::NTuple{3,Int}
    n = length(finite)
    n >= 3 || throw(ArgumentError("need at least three finite points"))

    a = 1
    b = 0
    @inbounds for j in 2:n
        if !_same_xyz(finite[a], finite[j])
            b = j
            break
        end
    end
    b == 0 && throw(ArgumentError("all finite points have the same coordinates"))

    @inbounds for c in 1:n
        (c == a || c == b) && continue
        if _cross_norm2(finite[a], finite[b], finite[c]) != 0.0
            return (a, b, c)
        end
    end

    throw(ArgumentError("could not find three non-collinear finite points"))
end

function _find_offplane(finite::Vector{Vertex}, a::Integer, b::Integer, c::Integer)::Int
    @inbounds for d in 1:length(finite)
        (d == a || d == b || d == c) && continue
        if _orient_to_triangle(finite[a], finite[b], finite[c], finite[d]) != 0.0
            return d
        end
    end
    return 0
end

function _ordered_vertices_for_seed(finite::Vector{Vertex})::Vector{Vertex}
    a, b, c = _find_seed_triangle(finite)
    d = _find_offplane(finite, a, b, c)

    if d == 0 && length(finite) > 3
        throw(ArgumentError("all finite points are coplanar; the 3D kernel expects a non-coplanar fourth point"))
    end

    selected = falses(length(finite))
    selected[a] = true
    selected[b] = true
    selected[c] = true
    order = Int[a, b, c]
    if d != 0
        selected[d] = true
        push!(order, d)
    end
    @inbounds for i in eachindex(finite)
        selected[i] || push!(order, i)
    end

    vertices = Vector{Vertex}(undef, length(finite) + 1)
    vertices[1] = _infinity_vertex()
    @inbounds for (newid, oldid) in enumerate(order)
        vertices[newid + 1] = finite[oldid]
    end
    return vertices
end

"""
    triangulate(points; weights=nothing, tetra_capacity=nothing, audit=false, rng=Random.default_rng())

Build the weighted 3D Delaunay / regular triangulation corner table.

`points` is a vector of 3-tuples or 3-element vectors. `weights`, when supplied,
are subtractive lifted weights: `sq = x^2 + y^2 + z^2 - weight`.

The returned `DelaunayResult` contains:

  * `corners`: compact corner table, including infinite tetrahedra.
  * `vertices`: internal vertex list. Vertex 0 is infinity; finite vertices are
    in the incremental order used by the simulation-of-simplicity rule.
  * `dropped`: points with no retained cell, with a pointer to the nearest
    retained finite vertex in power distance.
  * `used_vertices`: mask over `vertices` saying which vertices appear in the
    final compact corner table.
"""
function triangulate(points::AbstractVector; weights=nothing, tetra_capacity=nothing,
                     audit::Bool=false, rng::AbstractRNG=Random.default_rng(),
                     forgetlimit::Integer=typemax(Int))
    finite = _finite_vertices(points; weights=weights)
    vertices = _ordered_vertices_for_seed(finite)
    capacity = tetra_capacity === nothing ? max(16, 10 * length(vertices)) : Int(tetra_capacity)
    st = _initialize_state(vertices; tetra_capacity=capacity, rng=rng, forgetlimit=forgetlimit)

    dropped = DroppedPoint[]
    dropped_mask = falses(length(vertices))

    @inbounds for vi in 4:(length(vertices) - 1)
        loc = _loc_sphere!(st, UInt16(vi), st.live_tetra)
        if loc.code === :found
            _insert!(st, UInt16(vi), loc.tetra)
            st.used[vi + 1] = true
            while !isempty(st.kill)
                _free_tetra!(st, Int(pop!(st.kill)))
            end
        elseif loc.code === :duplicate
            nearest = _vertex_id(st, loc.corner)
            push!(dropped, DroppedPoint(UInt16(vi), nearest, :duplicate))
            dropped_mask[vi + 1] = true
        else
            nearest = _nearest_used_vertex(st.vertices, st.used, vi)
            push!(dropped, DroppedPoint(UInt16(vi), nearest, :hidden))
            dropped_mask[vi + 1] = true
        end
    end

    if audit
        _audit_state(st; sphere_check=true)
    end

    corners = _compact_corners(st)
    used_vertices = _used_vertex_mask(corners, length(vertices))

    final_dropped = DroppedPoint[]
    sizehint!(final_dropped, length(dropped))
    @inbounds for dp in dropped
        nearest = _nearest_used_vertex(vertices, used_vertices, Int(dp.vertex))
        push!(final_dropped, DroppedPoint(dp.vertex, nearest, dp.reason))
    end

    # A heavily weighted point may have been inserted and later lost every
    # neighbor. Record it too, with nearest retained site in final power distance.
    @inbounds for vi in 1:(length(vertices) - 1)
        if !used_vertices[vi + 1] && !dropped_mask[vi + 1]
            nearest = _nearest_used_vertex(vertices, used_vertices, vi)
            push!(final_dropped, DroppedPoint(UInt16(vi), nearest, :vanished))
        end
    end

    result = DelaunayResult(corners, vertices, final_dropped, used_vertices)
    audit && audit_result(result)
    return result
end

function _audit_state(st::D3State; sphere_check::Bool=true)
    D || return true
    for t in 0:(st.max_tetra - 1)
        _dead(st, t) && continue
        b = Int(corner(t, 0))
        for c in b:(b + 3)
            op = _opp(st, c)
            D && _dcheck(op != NULL_CORNER, "null opposite at corner $c")
            D && _dcheck(_opp(st, op) == UInt32(c), "wrong opp.opp at corner $c")

            for j in 0:3
                j == index(c) && continue
                k = _in_opp(st, j, c)
                D && _dcheck(_vertex_id(st, b + j) == _vertex_id(st, k), "shared face mismatch at corner $c, local vertex $j")
            end

            if sphere_check
                k = _opp(st, c)
                sp = st.spheres[tetra(k) + 1]
                d = if _is_infinite_vertex_id(_vertex_id(st, c))
                    sp.sq
                else
                    vp = _vertex(st, _vertex_id(st, corner(tetra(k), 3)))
                    _sphere_dot(sp, _vertex(st, _vertex_id(st, c)), vp)
                end
                D && _dcheck(d >= 0.0, "corner vertex lies inside opposite sphere at corner $c")
            end
        end

        if sphere_check
            sp = st.spheres[t + 1]
            c0inf = _is_infinite_vertex_id(_vertex_id(st, b))
            c1inf = _is_infinite_vertex_id(_vertex_id(st, b + 1))
            if sp.sq < 0.0 || (sp.sq == 0.0 && !(c0inf || c1inf))
                D && _dcheck(false, "bad sphere sq for tetrahedron $t: $(sp.sq)")
            end
        end
    end
    return true
end

"""Check reciprocal opposites and shared-face consistency in a compact corner table."""
function audit_result(corners::AbstractVector{Corner})::Bool
    D || return true
    D && _dcheck(length(corners) % 4 == 0, "corner table length is not a multiple of 4")
    n = length(corners)
    @inbounds for c in 0:(n - 1)
        op = opp(corners[c + 1])
        D && _dcheck(op != NULL_CORNER, "opposite corner is NULL at corner $c")
        opi = Int(op)
        D && _dcheck(opi >= 0 && opi < n, "opposite corner out of range at corner $c")
        D && _dcheck(opp(corners[opi + 1]) == UInt32(c), "wrong opp.opp at corner $c")
        b = Int(basecorner(c))
        for j in 0:3
            j == index(c) && continue
            k = _in_opp(corners, j, c)
            ki = Int(k)
            D && _dcheck(ki >= 0 && ki < n, "in_opp out of range at corner $c")
            D && _dcheck(vertex(corners[b + j + 1]) == vertex(corners[ki + 1]),
                    "shared face mismatch at corner $c, local vertex $j")
        end
    end
    return true
end

audit_result(result::DelaunayResult)::Bool = audit_result(result.corners)

@inline function opposite_corner(corners::AbstractVector{Corner}, c::Integer)::UInt32
    return opp(corners[Int(c) + 1])
end

function vertices_of_tetra(corners::AbstractVector{Corner}, t::Integer)::NTuple{4,UInt16}
    b = Int(corner(t, 0))
    return (vertex(corners[b + 1]),
            vertex(corners[b + 2]),
            vertex(corners[b + 3]),
            vertex(corners[b + 4]))
end

@inline function _orient4(a::Vertex, b::Vertex, c::Vertex, d::Vertex)::Float64
    ux = b.x - a.x; uy = b.y - a.y; uz = b.z - a.z
    vx = c.x - a.x; vy = c.y - a.y; vz = c.z - a.z
    wx = d.x - a.x; wy = d.y - a.y; wz = d.z - a.z
    cx = muladd(uy, vz, -(uz * vy))
    cy = muladd(uz, vx, -(ux * vz))
    cz = muladd(ux, vy, -(uy * vx))
    return muladd(cz, wz, muladd(cy, wy, cx * wx))
end

@inline function _check_tetra_orientation(vertices::AbstractVector{Vertex},
                                          tetra_vertices::NTuple{4,UInt16})::Nothing
    any(iszero, tetra_vertices) && return nothing

    sortedv = sort(collect(tetra_vertices))
    D && _dcheck(Set((tetra_vertices[1], tetra_vertices[2])) == Set((sortedv[1], sortedv[2])),
            "finite tetra has wrong leading vertex order")
    D && _dcheck(tetra_vertices[3] == sortedv[3], "finite tetra has wrong third vertex order")
    D && _dcheck(tetra_vertices[4] == sortedv[4], "finite tetra has wrong fourth vertex order")

    a = vertices[Int(tetra_vertices[1]) + 1]
    b = vertices[Int(tetra_vertices[2]) + 1]
    c = vertices[Int(tetra_vertices[3]) + 1]
    d = vertices[Int(tetra_vertices[4]) + 1]
    D && _dcheck(_orient4(a, b, c, d) > 0.0, "finite tetra has non-positive orientation")
    return nothing
end

function audit_orientations(corners::AbstractVector{Corner}, vertices::AbstractVector{Vertex})::Bool
    D || return true
    length(corners) % 4 == 0 || throw(AssertionError("corner table length is not a multiple of 4"))

    nt = length(corners) ÷ 4
    @inbounds for t in 0:(nt - 1)
        _check_tetra_orientation(vertices, vertices_of_tetra(corners, t))
    end
    return true
end

audit_orientations(result::DelaunayResult)::Bool = !D || audit_orientations(result.corners, result.vertices)

end # module Del3D
