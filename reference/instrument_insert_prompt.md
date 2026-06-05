# Prompt: instrument `_insert!` with per-chunk allocation counters

Paste this prompt into a new chat session.

---

I have a Julia package (`Del3D`) with a file `src/Del3D.jl`.  
I want you to make two coordinated edits:

## 1. Add `Measure_Alloc` flag and instrument `_insert!` in `src/Del3D.jl`

### What to add near the top of the module (alongside the existing `const D::Bool = true`):

```julia
const Measure_Alloc::Bool = false   # set true to print per-chunk allocations inside _insert!
```

### How to instrument `_insert!`

`_insert!` has three logically distinct chunks. Replace the function body with an
instrumented version that, when `Measure_Alloc == true`, wraps each chunk in
`@allocated` and accumulates totals, then prints a summary at the end.

The three chunks and what to measure per invocation of `_insert!`:

**Chunk A – setup + initial dfs seed**
Everything from `empty!(st.dfs)` through the initial `@inbounds for k in 0:3 / push!(st.dfs, ...)` loop.
Calls to instrument: `empty!` (×4), `push!(st.kill,…)`, `_kill_tetra!`, `push!(st.dfs,…)` (×4).

**Chunk B – main dfs + idfs expansion loops**
The two `while !isempty(st.dfs)` and `while !isempty(st.idfs)` loops in their entirety.
Calls to instrument inside: `pop!`, `_sphere_dot`, `_kill_tetra!`, `push!(st.kill,…)`,
`push!(st.dfs,…)`, `push!(st.nhbr,…)`, `_start_tetra!`, `_set_vcn!`,
`push!(st.idfs,…)`.

**Chunk C – nhbr wiring loop**
The `while !isempty(st.nhbr)` loop.
Calls to instrument inside: `pop!`, `_fill_new_corner!` (×3), `_make_sphere`.

### Implementation pattern

Use this pattern so the instrumentation is fully compiled away when `Measure_Alloc == false`:

```julia
function _insert!(st::D3State, pvid::UInt16, p::Integer)
    if Measure_Alloc
        _insert_measured!(st, pvid, p)
    else
        _insert_core!(st, pvid, p)
    end
end
```

- Rename the existing body to `_insert_core!` (unchanged).
- Write `_insert_measured!` as a copy of the body where each chunk is wrapped:

```julia
function _insert_measured!(st::D3State, pvid::UInt16, p::Integer)
    alloc_A = @allocated begin
        # ... chunk A code ...
    end

    alloc_B = @allocated begin
        # ... chunk B code (both while loops) ...
    end

    alloc_C = @allocated begin
        # ... chunk C code ...
    end

    println("_insert! alloc  A(setup+seed)=", alloc_A,
            "  B(dfs+idfs)=", alloc_B,
            "  C(nhbr-wire)=", alloc_C,
            "  total=", alloc_A + alloc_B + alloc_C)
    return nothing
end
```

Important constraints:
- Do **not** change `_insert_core!` at all – it must remain identical to the current `_insert!` body.
- `_insert_measured!` must produce identical state changes; only add the `@allocated` wrappers and the `println`.
- The `Measure_Alloc` branch in `_insert!` must be a compile-time constant branch so it has zero cost when `false`.

---

## 2. Update `bench/locate_insert_alloc.jl`

At the bottom of the existing `main()` function, after the existing allocation printout lines, add:

```julia
    println()
    println("To see per-chunk allocations inside _insert!, set")
    println("  const Measure_Alloc = true  in src/Del3D.jl")
    println("then re-run: julia --project=. bench/locate_insert_alloc.jl")
    println("(Measure_Alloc is currently: $(Del3D.Measure_Alloc))")
```

---

## Context: current `_insert!` body

```julia
function _insert!(st::D3State, pvid::UInt16, p::Integer)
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
        _dcheck(_dead(st, tetra(_opp(st, c))), "dfs stack element has a non-dead neighbor")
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
        _dcheck(_dead(st, tetra(_opp(st, c))), "idfs stack element has a non-dead neighbor")
        _dead(st, pcur) && continue

        push!(st.nhbr, _opp(st, c))
        tnew = _start_tetra!(st)
        newlast = corner(tnew, 3)
        _set_vcn!(st, newlast, pvid, c)
    end

    while !isempty(st.nhbr)
        deadcorner = pop!(st.nhbr)
        jdead = index(deadcorner)
        _dcheck(_dead(st, tetra(deadcorner)), "corner on nhbr stack is not dead")

        newbase = Int(_opp(st, _opp(st, deadcorner))) - 3
        deadbase = Int(deadcorner) - jdead

        v0 = _fill_new_corner!(st, newbase, 0, deadbase, jdead, pvid)
        v1 = _fill_new_corner!(st, newbase, 1, deadbase, jdead, pvid)
        v2 = _fill_new_corner!(st, newbase, 2, deadbase, jdead, pvid)

        lastc = newbase + 3
        c = _opp(st, _opp(st, deadbase + jdead))
        _dcheck(_vertex_id(st, _in_opp(st, 0, c)) == v0, "v0 does not line up")
        _dcheck(_vertex_id(st, _in_opp(st, 1, c)) == v1, "v1 does not line up")
        _dcheck(_vertex_id(st, _in_opp(st, 2, c)) == v2, "v2 does not line up")

        st.spheres[tetra(lastc) + 1] = _make_sphere(st.vertices, v0, v1, v2, pvid)
    end

    return nothing
end
```

After making both edits, run `julia --project=. -e "using Pkg; Pkg.test()"` to verify all tests still pass (with `Measure_Alloc = false`), then confirm.
