using Random
using Del3D

# Thresholds are intentionally loose enough for machine/runtime variance,
# but still useful for catching major allocation regressions.
const ALLOC_LIMIT_LOC = 64
const ALLOC_LIMIT_INSERT_FIRST = 20_000_000
const ALLOC_LIMIT_INSERT_FOLLOWUP = 100_000

function run_alloc_benchmarks(; seed::Int=42)
    rng = MersenneTwister(seed)
    pts = [(Float32(rand(rng, -1023:1023)),
            Float32(rand(rng, -1023:1023)),
            Float32(rand(rng, -1023:1023))) for _ in 1:80]

    finite = Del3D._finite_vertices(pts)
    vertices = Del3D._ordered_vertices_for_seed(finite)
    st = Del3D._initialize_state(vertices;
                                 tetra_capacity=max(256, 10 * length(vertices)),
                                 rng=MersenneTwister(9),
                                 forgetlimit=typemax(Int))

    sp = Del3D.Sphere(1.0, 2.0, 3.0, 4.0)
    v2 = vertices[2]
    v3 = vertices[3]
    c0 = Del3D.corner(0, 0)

    # Warm-up pass to avoid first-call compilation noise.
    Del3D._sphere_dot(sp, v2, v3)
    Del3D._make_sphere(vertices, 1, 2, 3, 4)
    Del3D._in_opp(st, 1, c0)
    Del3D._loc_sphere!(st, UInt16(4), st.live_tetra)

    alloc_sphere_dot = @allocated Del3D._sphere_dot(sp, v2, v3)
    alloc_make_sphere = @allocated Del3D._make_sphere(vertices, 1, 2, 3, 4)
    alloc_in_opp = @allocated Del3D._in_opp(st, 1, c0)
    alloc_loc = @allocated Del3D._loc_sphere!(st, UInt16(5), st.live_tetra)

    loc1 = Del3D._loc_sphere!(st, UInt16(5), st.live_tetra)
    alloc_insert_first = loc1.code === :found ? (@allocated Del3D._insert!(st, UInt16(5), loc1.tetra)) : -1

    loc2 = Del3D._loc_sphere!(st, UInt16(6), st.live_tetra)
    alloc_insert_followup = loc2.code === :found ? (@allocated Del3D._insert!(st, UInt16(6), loc2.tetra)) : -1

    return (
        alloc_sphere_dot=alloc_sphere_dot,
        alloc_make_sphere=alloc_make_sphere,
        alloc_in_opp=alloc_in_opp,
        alloc_loc=alloc_loc,
        alloc_insert_first=alloc_insert_first,
        alloc_insert_followup=alloc_insert_followup,
    )
end

function check_alloc_thresholds(result)
    failures = String[]

    result.alloc_sphere_dot == 0 || push!(failures, "_sphere_dot alloc=$(result.alloc_sphere_dot) expected 0")
    result.alloc_make_sphere == 0 || push!(failures, "_make_sphere alloc=$(result.alloc_make_sphere) expected 0")
    result.alloc_in_opp == 0 || push!(failures, "_in_opp alloc=$(result.alloc_in_opp) expected 0")
    result.alloc_loc <= ALLOC_LIMIT_LOC || push!(failures, "_loc_sphere! alloc=$(result.alloc_loc) exceeds $(ALLOC_LIMIT_LOC)")

    if result.alloc_insert_first < 0
        push!(failures, "first _insert! was not measured (locator did not return :found)")
    elseif result.alloc_insert_first > ALLOC_LIMIT_INSERT_FIRST
        push!(failures, "first _insert! alloc=$(result.alloc_insert_first) exceeds $(ALLOC_LIMIT_INSERT_FIRST)")
    end

    if result.alloc_insert_followup < 0
        push!(failures, "follow-up _insert! was not measured (locator did not return :found)")
    elseif result.alloc_insert_followup > ALLOC_LIMIT_INSERT_FOLLOWUP
        push!(failures, "follow-up _insert! alloc=$(result.alloc_insert_followup) exceeds $(ALLOC_LIMIT_INSERT_FOLLOWUP)")
    end

    return failures
end

function main()
    result = run_alloc_benchmarks()

    println("Locate/insert allocation microbenchmarks")
    println("  _sphere_dot:        ", result.alloc_sphere_dot)
    println("  _make_sphere:       ", result.alloc_make_sphere)
    println("  _in_opp:            ", result.alloc_in_opp)
    println("  _loc_sphere!:       ", result.alloc_loc)
    println("  _insert! first:     ", result.alloc_insert_first)
    println("  _insert! follow-up: ", result.alloc_insert_followup)

    if "--check" in ARGS
        failures = check_alloc_thresholds(result)
        if !isempty(failures)
            println("\nAllocation threshold check FAILED:")
            for msg in failures
                println("  - ", msg)
            end
            error("allocation threshold check failed")
        end
        println("\nAllocation threshold check PASSED")
    end
end

main()
