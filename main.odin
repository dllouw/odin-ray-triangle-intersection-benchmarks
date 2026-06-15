package benchmarks_ray_triangle_intersections

import "core:slice"
import "base:intrinsics"
import "base:runtime"

import "core:math"
import "core:math/linalg"

import "core:math/rand"

import "core:fmt"
import "core:time"

dot   :: linalg.dot
cross :: linalg.cross

Triangle :: struct (T: typeid) {
    a, b, c: [3]T
}

TriangleCoord :: struct (T: typeid) {
    x, y, z: [3]T
}

Ray :: struct (T: typeid) {
    origin: [3]f32,
    vector: [3]f32,
}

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

setup_canonical_f32 :: proc(options: ^time.Benchmark_Options, allocator: runtime.Allocator) -> (err: time.Benchmark_Error) {
    user_data := cast(^Benchmark_User_Data(f32)) options.user_data;
    triangles := user_data.triangles
    options.output = make([]u8, len(triangles) * size_of([3]f32))
    return .Okay
}

bench_canonical_f32 :: proc(options: ^time.Benchmark_Options, allocator: runtime.Allocator) -> (err: time.Benchmark_Error) {
    user_data := cast(^Benchmark_User_Data(f32)) options.user_data;
    triangles := user_data.triangles
    ray       := user_data.ray
    output := slice.reinterpret([][3]f32, options.output)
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
    output := slice.reinterpret([][3]f32, options.output)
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
    output := slice.reinterpret([][3]f32, options.output)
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

teaddown_canonical_f32 :: proc(options: ^time.Benchmark_Options, allocator: runtime.Allocator) -> (err: time.Benchmark_Error) {
    user_data := cast(^Benchmark_User_Data(f32)) options.user_data;
    delete(options.output)
    return .Okay
}

TRIANGLE_COUNT :: 1_000_000

main :: proc () {


    rng_state := rand.PCG_Random_State {}
    context.random_generator = rand.pcg_random_generator(&rng_state)


    triangles_f32 := make([]Triangle(f32), TRIANGLE_COUNT)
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

    // force at least one intersection for sanity checking

    triangles_f32[0] = Triangle(f32) {
        a = { 1, 0, 0 },
        b = { 0, 1, 0 },
        c = { 0, 0, 1 },
    }

    ray_f32 : Ray(f32)
    ray_f32.origin = {0, 0, 0}
    ray_f32.vector = {1, 1, 1}

    user_data_f32 := Benchmark_User_Data(f32) {
        triangles = triangles_f32,
        ray       = ray_f32,
    }

    benchmark_opts_canonical_f32 := time.Benchmark_Options {
        setup     = setup_canonical_f32,
        bench     = bench_canonical_f32,
        user_data = &user_data_f32,
    }

    benchmark_opts_canonical_f32_force_inline := time.Benchmark_Options {
        setup     = setup_canonical_f32,
        bench     = bench_canonical_f32_force_inline,
        user_data = &user_data_f32,
    }

    benchmark_opts_decomposed_f32 := time.Benchmark_Options {
        setup     = setup_canonical_f32,
        bench     = bench_decomposed_f32,
        user_data = &user_data_f32,
    }

    benchmark_err_canonical_f32              := time.benchmark(&benchmark_opts_canonical_f32)
    benchmark_err_canonical_f32_force_inline := time.benchmark(&benchmark_opts_canonical_f32_force_inline)
    benchmark_err_decomposed_f32             := time.benchmark(&benchmark_opts_decomposed_f32)

    fmt.printfln("--------------------------------------------------------------------------------")
    fmt.printfln("Benchmarking Ray Triangle Intersection")
    fmt.printfln("Triangle Count: {}", TRIANGLE_COUNT)
    fmt.printfln("--------------------------------------------------------------------------------")
    fmt.printfln("Results:")
    fmt.printfln("--------------------------------------------------------------------------------")
    fmt.printfln("benchmark_opts_canonical_f32:")
    fmt.printfln("[bench] duration             : {}", benchmark_opts_canonical_f32.duration            )
    fmt.printfln("[bench] rounds_per_second    : {}", benchmark_opts_canonical_f32.rounds_per_second   )
    fmt.printfln("[bench] megabytes_per_second : {}", benchmark_opts_canonical_f32.megabytes_per_second)
    fmt.printfln("[check] error                : {}", benchmark_err_canonical_f32                      )
    fmt.printfln("[check] triangles found      : {}", benchmark_opts_canonical_f32.rounds              )
    fmt.printfln("--------------------------------------------------------------------------------")
    fmt.printfln("benchmark_opts_canonical_f32_force_inline:")
    fmt.printfln("[bench] duration             : {}", benchmark_opts_canonical_f32_force_inline.duration            )
    fmt.printfln("[bench] rounds_per_second    : {}", benchmark_opts_canonical_f32_force_inline.rounds_per_second   )
    fmt.printfln("[bench] megabytes_per_second : {}", benchmark_opts_canonical_f32_force_inline.megabytes_per_second)
    fmt.printfln("[check] error                : {}", benchmark_err_canonical_f32_force_inline                      )
    fmt.printfln("[check] triangles found      : {}", benchmark_opts_canonical_f32_force_inline.rounds              )
    fmt.printfln("--------------------------------------------------------------------------------")
    fmt.printfln("benchmark_opts_decomposed_f32:")
    fmt.printfln("[bench] duration             : {}", benchmark_opts_decomposed_f32.duration            )
    fmt.printfln("[bench] rounds_per_second    : {}", benchmark_opts_decomposed_f32.rounds_per_second   )
    fmt.printfln("[bench] megabytes_per_second : {}", benchmark_opts_decomposed_f32.megabytes_per_second)
    fmt.printfln("[check] error                : {}", benchmark_err_decomposed_f32                      )
    fmt.printfln("[check] triangles found      : {}", benchmark_opts_decomposed_f32.rounds              )
    fmt.printfln("--------------------------------------------------------------------------------")
}
