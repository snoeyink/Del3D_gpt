mutable struct Stack32
    data::Vector{UInt32}
    top::Int
end

Stack32(cap::Int) = Stack32(Vector{UInt32}(undef, cap), 0)

@inline function Base.push!(s::Stack32, v::UInt32)
    D && s.top >= length(s.data) && throw(ArgumentError(
            "Stack32 overflow at capacity $(length(s.data))"))

    @inbounds s.data[s.top += 1] = v
    return s
end

@inline function Base.pop!(s::Stack32)::UInt32
    D && s.top == 0 && throw(ArgumentError("Stack32 underflow"))
    @inbounds v = s.data[s.top]
    s.top -= 1
    return v
end

@inline Base.isempty(s::Stack32) = s.top == 0
@inline Base.empty!(s::Stack32)  = (s.top = 0; s)