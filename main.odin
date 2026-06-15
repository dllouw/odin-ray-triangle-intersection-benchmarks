package benchmarks_ray_triangle_intersections

import "core:slice"
import "base:intrinsics"
import "base:runtime"

import "core:math"
import "core:math/linalg"

import "core:math/rand"

import "core:sys/info"
import "core:mem"
import "core:fmt"
import "core:time"

dot   :: linalg.dot
cross :: linalg.cross

// ---------------------------------------------------------------------------- //

Triangle :: struct (T: typeid) {
    a, b, c: [3]T
}

TriangleDecomposed :: struct (T: typeid) {
    a_x, a_y, a_z,
    b_x, b_y, b_z,
    c_x, c_y, c_z: T
}

Ray :: struct (T: typeid) {
    origin: [3]f32,
    vector: [3]f32,
}

// ---------------------------------------------------------------------------- //

// Direct translation of CPP from https://en.wikipedia.org/wiki/M%C3%B6ller%E2%80%93Trumbore_intersection_algorithm
moeller_trumbore_canonical :: proc "contextless" (ray: Ray($T), triangle: Triangle(T)) -> ([3]T, bool) where intrinsics.type_is_float(T) {
    when T == f16 do EPSILON :: math.F16_EPSILON
    when T == f32 do EPSILON :: math.F32_EPSILON
    when T == f64 do EPSILON :: math.F64_EPSILON

    edge1 := triangle.b - triangle.a
    edge2 := triangle.c - triangle.a

    normal := cross(edge1, edge2)

    if linalg.dot(normal, ray.vector) > 0 do return 0, false // backface culling

    ray_cross_e2 := cross(ray.vector, edge2)
    det := dot(edge1, ray_cross_e2)

    if abs(det) < EPSILON do return 0, false // lines are parallel

    inv_det := 1 / det

    s := ray.origin - triangle.a
    u := inv_det * dot(s, ray_cross_e2)

    if (u < -EPSILON) || (u - 1 > EPSILON) do return 0, false // ray passes outside edge2 bounds

    s_cross_e1 := cross(s, edge1)
    v := inv_det * dot(ray.vector, s_cross_e1)

    if (v < EPSILON) || (u + v - 1 > EPSILON) do return  0, false // ray passes outside edge1 bounds

    t := inv_det * dot(edge2, s_cross_e1)
    if t > EPSILON {
        return ray.origin + ray.vector * t, true
    } else {
        return 0, false // line intersection BUT not ray intersection
    }
}

moeller_trumbore_decomposed :: proc "contextless" (
    o_x, o_y, o_z,
    v_x, v_y, v_z,
    a_x, a_y, a_z,
    b_x, b_y, b_z,
    c_x, c_y, c_z: $T
) -> (T, T, T, bool) where intrinsics.type_is_float(T) {
    when T == f16 do EPSILON :: math.F16_EPSILON
    when T == f32 do EPSILON :: math.F32_EPSILON
    when T == f64 do EPSILON :: math.F64_EPSILON

    // edge1 := triangle.b - triangle.a
    // edge2 := triangle.c - triangle.a
    e1_x, e1_y, e1_z := b_x - a_x, b_y - a_y, b_z - a_z
    e2_x, e2_y, e2_z := c_x - a_x, c_y - a_y, c_z - a_z

    // normal := cross(edge1, edge2)
    n_x := e1_y * e2_z - e1_z * e2_y
    n_y := e1_z * e2_x - e1_x * e2_z
    n_z := e1_x * e2_y - e1_y * e2_x

    // if linalg.dot(normal, ray.vector) > 0 do return 0, false // backface culling
    dotted := ((n_x * v_x) + (n_y * v_y) + (n_z * v_z))
    if dotted > 0 do return 0, 0, 0, false // backface culling


    // ray_cross_e2 := cross(ray.vector, edge2)
    ray_cross_e2_x := v_y * e2_z - v_z * e2_y
    ray_cross_e2_y := v_z * e2_x - v_x * e2_z
    ray_cross_e2_z := v_x * e2_y - v_y * e2_x

    // det := dot(edge1, ray_cross_e2)
    det := ((e1_x * ray_cross_e2_x) + (e1_y * ray_cross_e2_y) + (e1_z * ray_cross_e2_z))
    if abs(det) < EPSILON do return 0, 0, 0, false // lines are parallel

    inv_det := 1 / det

    s_x, s_y, s_z := o_x - a_x, o_y - a_y, o_z - a_z
    u := inv_det * (s_x * ray_cross_e2_x + s_y * ray_cross_e2_y + s_z * ray_cross_e2_z)

    if (u < -EPSILON) || (u - 1 > EPSILON) do return 0, 0, 0, false // ray passes outside edge2 bounds

    s_cross_e1_x := s_y * e1_z - s_z * e1_y
    s_cross_e1_y := s_z * e1_x - s_x * e1_z
    s_cross_e1_z := s_x * e1_y - s_y * e1_x
    v := inv_det * (v_x * s_cross_e1_x + v_y * s_cross_e1_y + v_z * s_cross_e1_z)

    if (v < EPSILON) || (u + v - 1 > EPSILON) do return  0, 0, 0, false // ray passes outside edge1 bounds

    t := inv_det * (e2_x * s_cross_e1_x + e2_y * s_cross_e1_y + e2_z * s_cross_e1_z)
    if t > EPSILON {
        p_x := o_x + v_x * t
        p_y := o_y + v_y * t
        p_z := o_z + v_z * t
        return p_x, p_y, p_z, true
    } else {
        return 0, 0, 0, false // line intersection BUT not ray intersection
    }
}

// time.Benchmark_Options :: struct
// setup               : #type proc(options: ^Benchmark_Options, allocator: runtime.Allocator) -> (err: Benchmark_Error), // The initialization procedure. `benchmark()` will call this before taking measurements.
// bench               : #type proc(options: ^Benchmark_Options, allocator: runtime.Allocator) -> (err: Benchmark_Error), // The procedure to benchmark.
// teardown            : #type proc(options   : ^Benchmark_Options, allocator: runtime.Allocator) -> (err: Benchmark_Error), // The deinitialization procedure.
// rounds              : int,      // Field to be used by `bench()` procedure for any purpose.
// bytes               : int,      // Field to be used by `bench()` procedure for any purpose.
// input               : []u8,     // Field to be used by `bench()` procedure for any purpose.
// count               : int,      // `bench()` writes to specify the count of elements processed.
// processed           : int,      // `bench()` writes to specify the number of bytes processed.
// output              : []u8,     // Unused for hash benchmarks `bench()` can write the output slice here.
// hash                : u128,     // `bench()` can write the output hash here.
// duration            : Duration, // `benchmark()` procedure will output the duration of benchmark
// rounds_per_second   : f64,      // `benchmark()` procedure will output the average count of elements processed per second, using the `count` field of this struct.
// megabytes_per_second: f64,      // `benchmark()` procedure will output the average number of megabytes processed per second, using the `processed` field of this struct.
// user_data           : rawptr,   // For user specified data in the callbacks

Benchmark_User_Data :: struct (T: typeid) {
    triangles : []Triangle(T),
    ray       : Ray(T),
}

Benchmark_User_Data_Decomposed :: struct (T: typeid) {
    triangles : #soa[]TriangleDecomposed(T),
    ray       : Ray(T),
}

setup_canonical_f32 :: proc(options: ^time.Benchmark_Options, allocator: runtime.Allocator) -> (err: time.Benchmark_Error) {
    user_data := cast(^Benchmark_User_Data(f32)) options.user_data;
    triangles := user_data.triangles
    options.output = make([]u8, len(triangles) * size_of([3]f32))
    return .Okay
}

setup_decomposed_f32_soa :: proc(options: ^time.Benchmark_Options, allocator: runtime.Allocator) -> (err: time.Benchmark_Error) {
    user_data := cast(^Benchmark_User_Data_Decomposed(f32)) options.user_data;
    triangles := user_data.triangles
    options.output = make([]u8, len(triangles) * size_of([3]f32))
    return .Okay
}

bench_canonical_f32 :: proc(options: ^time.Benchmark_Options, allocator: runtime.Allocator) -> (err: time.Benchmark_Error) {
    user_data := cast(^Benchmark_User_Data(f32)) options.user_data;
    triangles := user_data.triangles
    ray       := user_data.ray
    output    := slice.reinterpret([][3]f32, options.output)
    options.count     += len(triangles)
    options.processed += len(triangles) * size_of(Triangle(f32))
    for triangle, i in triangles {
        point, found := moeller_trumbore_canonical(ray, triangle)
        if found {
            output[i] = point
            options.rounds += 1
        }
    }
    return .Okay
}

bench_canonical_f32_force_inline :: proc(options: ^time.Benchmark_Options, allocator: runtime.Allocator) -> (err: time.Benchmark_Error) {
    user_data := cast(^Benchmark_User_Data(f32)) options.user_data;
    triangles := user_data.triangles
    ray       := user_data.ray
    output    := slice.reinterpret([][3]f32, options.output)
    options.count     += len(triangles)
    options.processed += len(triangles) * size_of(Triangle(f32))
    for triangle, i in triangles {
        point, found := #force_inline moeller_trumbore_canonical(ray, triangle)
        if found {
            output[i] = point
            options.rounds += 1
        }
    }
    return .Okay
}

bench_decomposed_f32 :: proc(options: ^time.Benchmark_Options, allocator: runtime.Allocator) -> (err: time.Benchmark_Error) {
    user_data := cast(^Benchmark_User_Data(f32)) options.user_data;
    triangles := user_data.triangles
    ray       := user_data.ray
    output    := slice.reinterpret([][3]f32, options.output)
    options.count     += len(triangles)
    options.processed += len(triangles) * size_of(Triangle(f32))
    for triangle, i in triangles {
        o_x, o_y, o_z := ray.origin.x, ray.origin.y, ray.origin.z
        v_x, v_y, v_z := ray.vector.x, ray.vector.y, ray.vector.z
        a_x, a_y, a_z := triangle.a.x, triangle.a.y, triangle.a.z
        b_x, b_y, b_z := triangle.b.x, triangle.b.y, triangle.b.z
        c_x, c_y, c_z := triangle.c.x, triangle.c.y, triangle.c.z
        p_x, p_y, p_z, found := moeller_trumbore_decomposed(
            o_x, o_y, o_z,
            v_x, v_y, v_z,
            a_x, a_y, a_z,
            b_x, b_y, b_z,
            c_x, c_y, c_z,
        )
        if found {
            output[i].xyz = { p_x, p_y, p_z }
            options.rounds += 1
        }
    }
    return .Okay
}

bench_decomposed_f32_force_inline :: proc(options: ^time.Benchmark_Options, allocator: runtime.Allocator) -> (err: time.Benchmark_Error) {
    user_data := cast(^Benchmark_User_Data(f32)) options.user_data;
    triangles := user_data.triangles
    ray       := user_data.ray
    output := slice.reinterpret([][3]f32, options.output)
    options.count     += len(triangles)
    options.processed += len(triangles) * size_of(Triangle(f32))
    for triangle, i in triangles {
        o_x, o_y, o_z := ray.origin.x, ray.origin.y, ray.origin.z
        v_x, v_y, v_z := ray.vector.x, ray.vector.y, ray.vector.z
        a_x, a_y, a_z := triangle.a.x, triangle.a.y, triangle.a.z
        b_x, b_y, b_z := triangle.b.x, triangle.b.y, triangle.b.z
        c_x, c_y, c_z := triangle.c.x, triangle.c.y, triangle.c.z
        p_x, p_y, p_z, found := #force_inline moeller_trumbore_decomposed(
            o_x, o_y, o_z,
            v_x, v_y, v_z,
            a_x, a_y, a_z,
            b_x, b_y, b_z,
            c_x, c_y, c_z,
        )
        if found {
            output[i].xyz = { p_x, p_y, p_z }
            options.rounds += 1
        }
    }
    return .Okay
}

bench_decomposed_f32_soa :: proc(options: ^time.Benchmark_Options, allocator: runtime.Allocator) -> (err: time.Benchmark_Error) {
    user_data := cast(^Benchmark_User_Data_Decomposed(f32)) options.user_data;
    triangles := user_data.triangles
    ray       := user_data.ray
    when SOA_OUTPUT {
        output_f32 := slice.reinterpret([]f32, options.output)
        n_triangles := len(output_f32) / 3
        output := soa_zip(
            x = output_f32[n_triangles*0:n_triangles*1],
            y = output_f32[n_triangles*1:n_triangles*2],
            z = output_f32[n_triangles*2:n_triangles*3],
        )
    } else {
        output := slice.reinterpret([][3]f32, options.output)
    }
    options.count     += len(triangles)
    options.processed += len(triangles) * size_of(Triangle(f32))
    for triangle, i in triangles {
        o_x, o_y, o_z := ray.origin.x, ray.origin.y, ray.origin.z
        v_x, v_y, v_z := ray.vector.x, ray.vector.y, ray.vector.z
        a_x, a_y, a_z := triangle.a_x, triangle.a_y, triangle.a_z
        b_x, b_y, b_z := triangle.b_x, triangle.b_y, triangle.b_z
        c_x, c_y, c_z := triangle.c_x, triangle.c_y, triangle.c_z
        p_x, p_y, p_z, found := moeller_trumbore_decomposed(
            o_x, o_y, o_z,
            v_x, v_y, v_z,
            a_x, a_y, a_z,
            b_x, b_y, b_z,
            c_x, c_y, c_z,
        )
        if found {
            when SOA_OUTPUT {
                output.x[i] = p_x
                output.y[i] = p_y
                output.z[i] = p_z
            } else {
                output[i].xyz = { p_x, p_y, p_z }
            }
            options.rounds += 1
        }
    }
    return .Okay
}

bench_decomposed_f32_soa_force_inline :: proc(options: ^time.Benchmark_Options, allocator: runtime.Allocator) -> (err: time.Benchmark_Error) {
    user_data := cast(^Benchmark_User_Data_Decomposed(f32)) options.user_data;
    triangles := user_data.triangles
    ray       := user_data.ray
    SOA_OUTPUT :: true
    when SOA_OUTPUT {
        output_f32 := slice.reinterpret([]f32, options.output)
        n_triangles := len(output_f32) / 3
        output := soa_zip(
            x = output_f32[n_triangles*0:n_triangles*1],
            y = output_f32[n_triangles*1:n_triangles*2],
            z = output_f32[n_triangles*2:n_triangles*3],
        )
    } else {
        output := slice.reinterpret([][3]f32, options.output)
    }
    options.count     += len(triangles)
    options.processed += len(triangles) * size_of(Triangle(f32))
    for triangle, i in triangles {
        o_x, o_y, o_z := ray.origin.x, ray.origin.y, ray.origin.z
        v_x, v_y, v_z := ray.vector.x, ray.vector.y, ray.vector.z
        a_x, a_y, a_z := triangle.a_x, triangle.a_y, triangle.a_z
        b_x, b_y, b_z := triangle.b_x, triangle.b_y, triangle.b_z
        c_x, c_y, c_z := triangle.c_x, triangle.c_y, triangle.c_z
        p_x, p_y, p_z, found := #force_inline moeller_trumbore_decomposed(
            o_x, o_y, o_z,
            v_x, v_y, v_z,
            a_x, a_y, a_z,
            b_x, b_y, b_z,
            c_x, c_y, c_z,
        )
        if found {
            when SOA_OUTPUT {
                output.x[i] = p_x
                output.y[i] = p_y
                output.z[i] = p_z
            } else {
                output[i].xyz = { p_x, p_y, p_z }
            }
            options.rounds += 1
        }
    }
    return .Okay
}



teaddown_canonical_f32 :: proc(options: ^time.Benchmark_Options, allocator: runtime.Allocator) -> (err: time.Benchmark_Error) {
    user_data := cast(^Benchmark_User_Data(f32)) options.user_data;
    delete(options.output)
    return .Okay
}

// ---------------------------------------------------------------------------- //

TRIANGLE_COUNT :: 1_000_000
VERBOSE_OUTPUT :: false
SOA_OUTPUT     :: true // output for soa benchmarks is also soa

main :: proc () {

    rng_state := rand.PCG_Random_State {}
    context.random_generator = rand.pcg_random_generator(&rng_state)

    triangles_f32                := make(    []Triangle(f32),           TRIANGLE_COUNT)
    triangles_f32_decomposed_soa := make(#soa[]TriangleDecomposed(f32), TRIANGLE_COUNT)

    for &t in triangles_f32 {
        t.a.x = rand.float32()
        t.a.y = rand.float32()
        t.a.z = rand.float32()
        t.b.x = rand.float32()
        t.b.y = rand.float32()
        t.b.z = rand.float32()
        t.c.x = rand.float32()
        t.c.y = rand.float32()
        t.c.z = rand.float32()
    }

    for t, i in triangles_f32 {
        triangles_f32_decomposed_soa.a_x[i] = t.a.x
        triangles_f32_decomposed_soa.a_y[i] = t.a.y
        triangles_f32_decomposed_soa.a_z[i] = t.a.z
        triangles_f32_decomposed_soa.b_x[i] = t.b.x
        triangles_f32_decomposed_soa.b_y[i] = t.b.y
        triangles_f32_decomposed_soa.b_z[i] = t.b.z
        triangles_f32_decomposed_soa.c_x[i] = t.c.x
        triangles_f32_decomposed_soa.c_y[i] = t.c.y
        triangles_f32_decomposed_soa.c_z[i] = t.c.z
    }

    ray_f32 : Ray(f32)
    ray_f32.origin = {0, 0, 0}
    ray_f32.vector = {1, 1, 1}

    user_data_f32 := Benchmark_User_Data(f32) {
        triangles = triangles_f32,
        ray       = ray_f32,
    }

    user_data_f32_decomposed_soa := Benchmark_User_Data_Decomposed(f32) {
        triangles = triangles_f32_decomposed_soa,
        ray       = ray_f32,
    }

    benchmark_opts := map[string]time.Benchmark_Options {}

    benchmark_opts["canonical_f32"] = time.Benchmark_Options {
        setup     = setup_canonical_f32,
        bench     = bench_canonical_f32,
        user_data = &user_data_f32,
    }

    benchmark_opts["canonical_f32_force_inline"] = time.Benchmark_Options {
        setup     = setup_canonical_f32,
        bench     = bench_canonical_f32_force_inline,
        user_data = &user_data_f32,
    }

    benchmark_opts["decomposed_f32"] = time.Benchmark_Options {
        setup     = setup_canonical_f32,
        bench     = bench_decomposed_f32,
        user_data = &user_data_f32,
    }

    benchmark_opts["decomposed_f32_force_inline"] = time.Benchmark_Options {
        setup     = setup_canonical_f32,
        bench     = bench_decomposed_f32_force_inline,
        user_data = &user_data_f32,
    }

    benchmark_opts["decomposed_f32_soa"] = time.Benchmark_Options {
        setup     = setup_decomposed_f32_soa,
        bench     = bench_decomposed_f32_soa,
        user_data = &user_data_f32_decomposed_soa,
    }

    benchmark_opts["decomposed_f32_soa_force_inline"] = time.Benchmark_Options {
        setup     = setup_decomposed_f32_soa,
        bench     = bench_decomposed_f32_soa_force_inline,
        user_data = &user_data_f32_decomposed_soa,
    }

    benchmark_errs := map[string]time.Benchmark_Error {}

    fmt.printfln("--------------------------------------------------------------------------------")
    fmt.printfln("Benchmarking: Ray Triangle Intersection")
    cpu_name  := info.cpu_name()
    total_ram, free_ram, _, _, _ := info.ram_stats()
    fmt.printfln("  CPU              : {}", cpu_name)
    fmt.printfln("  RAM              : Total Ram {}Gb / Free Ram {}Gb", total_ram / mem.Gigabyte, free_ram / mem.Gigabyte)
    fmt.printfln("  Optimization Mode: {}", ODIN_OPTIMIZATION_MODE)
    fmt.printfln("  SoA Output       : {} (when applicable)", SOA_OUTPUT)
    fmt.printfln("RunTimeConfig:")
    fmt.printfln("  Triangle Count: {}", TRIANGLE_COUNT)
    fmt.printfln("--------------------------------------------------------------------------------")
    fmt.printfln("Running:")
    for name, opts in benchmark_opts {
        fmt.printfln("  benchmark: {}", name)
        benchmark_errs[name] = time.benchmark(&benchmark_opts[name])
    }
    fmt.printfln("--------------------------------------------------------------------------------")
    fmt.printfln("Comparison:")

    Sort_Result :: struct { name: string, value: f64 }
    sort_results := make([dynamic]Sort_Result)
    for name, opts in benchmark_opts {
        append(&sort_results, Sort_Result { name, time.duration_milliseconds(opts.duration) })
    }

    slice.sort_by(sort_results[:], proc (a, b: Sort_Result) -> bool {
        return a.value > b.value
    })

    reference := benchmark_opts["canonical_f32"]
    reference_duration := time.duration_milliseconds(reference.duration)

    fmt.printfln("  Reference Duration: {} (ms)", reference_duration)
    fmt.printfln("--------------------------------------------------------------------------------")

    for res in sort_results {
        name := res.name
        opts := benchmark_opts[name]
        duration             := time.duration_milliseconds(opts.duration)
        rounds_per_second    := opts.rounds_per_second
        megabytes_per_second := opts.megabytes_per_second
        rounds               := opts.rounds

        when VERBOSE_OUTPUT {
            fmt.printfln("benchmark: {:s}\t\t\t\t\t\t\t{}", name, "--- REFERENCE ---" if name == "canonical_f32" else "")
            fmt.printfln("  [bench] duration (ms)        : {:.8v}\t(d={:+.3v}%%)" , duration            , (duration             - reference_duration            ) / reference_duration             * 100)
            fmt.printfln("  [bench] rounds_per_second    : {:7.1f}\t(d={:+.3v}%%)", rounds_per_second   , (rounds_per_second    - reference.rounds_per_second   ) / reference.rounds_per_second    * 100)
            fmt.printfln("  [bench] megabytes_per_second : {:.8v}\t(d={:+.3v}%%)" , megabytes_per_second, (megabytes_per_second - reference.megabytes_per_second) / reference.megabytes_per_second * 100)
            fmt.printfln("  [check] triangles found      : {: 9v}\t{}"            , rounds              , "" if (rounds == reference.rounds) else "[ERROR --- Mismatch In Count]")
        } else {
            duration_diff := (duration - reference_duration ) / reference_duration * 100
            fmt.printfln("benchmark: {:40s}\t({:+.3f}%%)\t{}", name, duration_diff, "--- REFERENCE ---" if name == "canonical_f32" else "")
        }
    }
    fmt.printfln("--------------------------------------------------------------------------------")
}
