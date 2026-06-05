"""
    Corner(vertex, opposite_corner, flags=0)

Corner of a tetrahedron. 
- `opp` is the index of the opposite corner across the shared triangle obtained by removing the current corner.
- `vertex` is the UInt16 vertex id of the corner's vertex.

Vertex ids are zero-based internally; vertex id 0 is the point at infinity.
Corner ids are also zero-based internally.
"""
const CORNER_ACTIVE = UInt16(0x0001)
const CORNER_FREE   = UInt16(0x0002)
const CORNER_KILLED = UInt16(0x0004)

struct Corner
    opp::UInt32
    vertex::UInt16
    flags::UInt16
end

Corner(vertex::Integer, opp::Integer; flags::UInt16=CORNER_ACTIVE) =
    Corner(UInt32(opp), UInt16(vertex), flags)

vertex(c::Corner)::UInt16 = c.vertex
opp(c::Corner)::UInt32 = c.opp
flags(c::Corner)::UInt16 = c.flags

isactive(c::Corner)::Bool = (c.flags & CORNER_ACTIVE) != 0
isfree(c::Corner)::Bool = (c.flags & CORNER_FREE) != 0
iskilled(c::Corner)::Bool = (c.flags & CORNER_KILLED) != 0

with_vertex(c::Corner, v::Integer) = Corner(c.opp, UInt16(v), c.flags)

with_opp(c::Corner, o::Integer) = Corner(UInt32(o), c.vertex, c.flags)

with_flags(c::Corner, f::UInt16) = Corner(c.opp, c.vertex, f)

@inline _with_status(c::Corner, s::UInt16)::Corner = with_flags(c, (c.flags & ~STATUS_MASK) | s)

function Base.show(io::IO, c::Corner)
    op = opp(c)
    opstr = op == NULL_CORNER ? "null" : string(Int(op))
    print(io, "Corner(v=$(c.vertex), opp=$(opstr), flags=0x$(hex(c.flags,4)))")
end

"""Zero-based tetrahedron number containing zero-based corner `c`."""
@inline tetra(c::Integer)::Int = Int(c) >>> 2

"""Zero-based local corner index, in 0:3."""
@inline index(c::Integer)::Int = Int(c) & 0x03

"""Zero-based corner id for tetrahedron `t` and local corner `i`."""
@inline corner(t::Integer, i::Integer)::UInt32 = UInt32((t << 2) + i)

"""Base corner id of the tetrahedron containing zero-based corner `c`."""
@inline basecorner(c::Integer)::UInt32 = UInt32(UInt32(c) & 0xfffffffc)

"""Last corner id of the tetrahedron containing zero-based corner `c`."""
@inline lastcorner(c::Integer)::UInt32 = UInt32(UInt32(c) | 0x03)

# C tables, kept in the same zero-based convention as d3.c.
const OFFSET = (
    (0, 0, 0, 0),
    (1, 1, 1, -3),
    (2, 2, -2, -2),
    (3, -1, -1, -1),
)

const DROP = (
    (2, 1, 3),
    (0, 2, 3),
    (1, 0, 3),
    (0, 1, 2),
)

const INVDROP = (
    (4, 1, 0, 2),
    (0, 4, 1, 2),
    (1, 0, 4, 2),
    (0, 1, 2, 4),
)

# indoff[i][j][k] in the C code is INDOFF[i+1][j+1][k+1] here.
const INDOFF = (
    ((5, 5, 5, 5), (0, -1, 1, 2), (0, -1, -2, 1), (0, -3, -2, -1)),
    ((1, 0, 2, 3), (5, 5, 5, 5), (-2, 0, -1, 1), (-2, 0, -3, -1)),
    ((2, 1, 0, 3), (-1, 1, 0, 2), (-1, -2, 0, 1), (-3, -2, 0, -1)),
    ((1, 2, 3, 0), (1, -1, 2, 0), (-2, -1, 1, 0), (-2, -3, -1, 0)),
)

@inline _offset(k::Integer, j::Integer)::Int = OFFSET[Int(k) + 1][Int(j) + 1]
@inline _drop(j::Integer, k::Integer)::Int = DROP[Int(j) + 1][Int(k) + 1]
@inline _invdrop(i::Integer, j::Integer)::Int = INVDROP[Int(i) + 1][Int(j) + 1]
@inline _indoff(i::Integer, j::Integer, k::Integer)::Int = INDOFF[Int(i) + 1][Int(j) + 1][Int(k) + 1]
@inline function _increment(c::Integer)::UInt32
    next = Int(c) + _offset(1, index(c))
    D && _dcheck(next >= 0, "corner increment underflow")
    return UInt32(next)
end
