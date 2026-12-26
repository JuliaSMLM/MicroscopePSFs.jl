# A PSF on a grid of points gives the values it has at each point, and an image from the grid
# is the image integrated point by point.
using ForwardDiff

# A PSF type that only defines its values.
struct RampPSF <: MicroscopePSFs.Abstract2DPSF{Float64} end
(::RampPSF)(x::Real, y::Real) = 1 + x + 2y

@testset "PSF on a grid" verbose = true begin
    M = MicroscopePSFs

    airy = AiryPSF(1.4, 0.6)
    lateral, axial = -1.0:0.05:1.0, -0.5:0.1:0.5
    # Uneven in x, y and z, so that a swapped or mirrored axis shows.
    source(x, y, z) = airy(x, 1.2y) * (1 + 0.3x + 0.2y + z / 2)
    table(order) = SplinePSF([source(x, y, z) for y in lateral, x in lateral, z in axial],
        lateral, lateral, axial; order)
    plane(order) = SplinePSF([source(x, y, 0.0) for y in lateral, x in lateral],
        lateral, lateral; order)
    zc = ZernikeCoefficients(8)
    zc.phase[5], zc.phase[7], zc.mag[6] = 0.5, 0.3, 0.1
    fixed = DipoleVector(0.3, 0.4, sqrt(0.75))
    scalar = ScalarPSF(1.2, 0.68, 1.33; zernike_coeffs = zc, grid_size = 20)
    arm = VectorPSF(1.2, 0.68; n_medium = 1.35, base_zernike = zc, grid_size = 20)
    dipole = VectorPSF(1.4, 0.68, fixed; z_stage = 0.2, grid_size = 21)
    scalar32 = ScalarPSF(1.2f0, 0.68f0, 1.33f0; grid_size = 20)
    vector32 = VectorPSF(1.2f0, 0.68f0; n_medium = 1.35f0, n_coverslip = 1.52f0,
        n_immersion = 1.52f0, grid_size = 20)
    tables = [table(3), table(1), table(0), plane(3), plane(1), plane(0),
        PlanePSF(table(3); dz = 0.1)]
    pupils = [scalar, arm, dipole, scalar32, vector32, PlanePSF(scalar; dz = 0.2),
        AnalyzerPSF(dipole; component = 2), AnalyzerPSF(arm; component = 1),
        FourPiPSF(scalar, PlanePSF(scalar; dz = 0.05); phase = 0.7),
        AnalyzerPSF(FourPiPSF(arm, arm; phase = 0.7); component = 1)]
    depth(psf, z) = M.supports_3d(psf) ? (z,) : ()
    has_field(psf) = !(M._n_components(psf) == 2 && M._n_dipoles(psf) > 1)

    at_points(f, psf, xs, ys, z...) = [f(psf, x, y, z...) for y in ys, x in xs]
    components(A) = eltype(A) <: AbstractVector ? permutedims(stack(A), (2, 3, 1)) : A
    whole(grid, xs) = stack(i -> copy(M._column(grid, i)), eachindex(xs); dims = 2)
    # Largest difference as a share of the largest value.
    off(a, b) = maximum(abs, a .- b) / max(maximum(abs, a), floatmin(Float64))
    tolerance(T) = T === Float32 ? 1.0e-5 : 1.0e-13

    @testset "Values at grid points" begin
        for psf in [tables; pupils], T in (Float64, Float32)
            limits, _ = M._lateral_limits(psf)
            hi = T(limits[2])
            # Out of order, on both edges and past them, on table nodes and halfway.
            xs = T[0.31, -hi, 0, hi, nextfloat(hi), 0.075, 0.05, -0.33, 2hi, -0.42]
            ys = T[0.1, 0.025, hi, -0.27, -2hi, 0.4, -hi]
            for z in (0.21, 0.5), f in (M._intensity, amplitude)
                f === amplitude && !has_field(psf) && continue
                r = depth(psf, T(z))
                expected = components(at_points(f, psf, xs, ys, r...))
                @test M._on_fast_grid(psf, xs, ys, r...)
                actual = whole(M._psf_grid(f, psf, xs, ys, r...), xs)
                @test size(actual) == size(expected)
                @test eltype(actual) == eltype(expected)
                @test iszero.(actual) == iszero.(expected)
                @test off(expected, actual) < tolerance(real(eltype(expected)))
            end
        end
        # A 3D table asked without z, and beyond its depths.
        for z in ((), (0.55,), (-0.5,)), f in (M._intensity, amplitude)
            expected = at_points(f, table(3), lateral, lateral, z...)
            @test off(expected, whole(M._psf_grid(f, table(3), lateral, lateral, z...), lateral)) < 1.0e-13
        end
    end

    @testset "The image of a table holds the light of its spline" begin
        # Cubic interpolation dips below zero in a dark ring. A point is cut off there, and a
        # pixel counts the dip: cutting it would add light.
        psf, edges = table(3), 0.0:0.1:1.6
        emitter = Emitter3D(0.83, 0.71, 0.21, 1.0)
        points, weights = M._gauss_rule(3)
        at = [(a + b) / 2 + p * (b - a) / 2 for (a, b) in zip(edges[1:16], edges[2:17]) for p in points]
        area = repeat(weights, 16) .* 0.05
        inside(u) = abs(u) <= 1
        raw = [inside(x - emitter.x) && inside(y - emitter.y) ?
            psf.spline(y - emitter.y, x - emitter.x, emitter.z) : 0.0 for y in at, x in at]
        @test any(<(0), raw)
        light(values) = sum(area .* values .* area')
        image = integrate_pixels(psf, edges, edges, emitter)
        @test sum(image) ≈ light(raw) rtol = 1.0e-7
        @test !isapprox(sum(image), light(max.(raw, 0)); rtol = 1.0e-7)
        @test all(>=(0), image)
        centers = integrate_pixels(psf, edges, edges, emitter; sampling = 1)
        middle = (edges[1:16] .+ edges[2:17]) ./ 2
        @test centers ≈ [0.01 * psf(x - emitter.x, y - emitter.y, emitter.z) for y in middle, x in middle]
    end

    @testset "One number type for all points" begin
        # Points inside and outside the field window; Float32 optics give Float64 waves.
        waves = @inferred M._lateral_waves(Float32[-9, 0.1, 9], 8, 0.1f0, 5.0f0)
        @test all(w -> eltype(w) === Float64, waves)
        @test iszero(waves[1][:, [1, 3]]) && iszero(waves[2][:, [1, 3]])
    end

    # The image without the grid. A table takes points only for `sampling = 1`; its exact images
    # are compared with brute force in image_formation_tests.jl.
    rule(psf) = M._is_table(psf) ? 1 : nothing
    function point_image(psf, ex, ey, emitter; sampling = nothing)
        n = M._points_per_axis(sampling, psf, max(M._widest_pixel(ex), M._widest_pixel(ey)))
        r = depth(psf, emitter.z)
        out = zeros(typeof(emitter.photons), length(ey) - 1, length(ex) - 1)
        M._integrate_pixels_core!(out, ex, ey, (x, y) -> psf(x, y, r...), emitter.x, emitter.y;
            sampling = n, threaded = false)
        return out .* emitter.photons
    end

    square = 0.0:0.1:1.2
    uneven_x = [0.0, 0.08, 0.2, 0.35, 0.5, 0.52, 0.8, 1.1, 1.5]
    uneven_y = [-0.4, 0.1, 0.25, 0.3, 0.6]

    @testset "Images" begin
        for psf in [tables; pupils], T in (Float64, Float32)
            # In the middle, at a corner, cut by both edges of a table, and off the camera.
            for (x, y) in ((0.63, 0.57), (-0.02, 1.21), (1.31, 1.52), (30.0, 0.5))
                emitter = Emitter3D(T(x), T(y), T(0.21), T(1000))
                for (ex, ey) in ((T.(square), T.(square)), (T.(uneven_x), T.(uneven_y)))
                    expected = point_image(psf, ex, ey, emitter; sampling = rule(psf))
                    actual = integrate_pixels(psf, ex, ey, emitter; sampling = rule(psf))
                    @test eltype(actual) == eltype(integrate_pixels(psf, ex, ey, emitter)) == T
                    @test iszero.(actual) == iszero.(expected)
                    @test off(expected, actual) < tolerance(T)
                end
            end
        end
        for sampling in (1, 2, 5, 40), psf in (scalar, dipole)
            emitter = Emitter3D(0.63, 0.57, 0.21, 1000.0)
            @test off(point_image(psf, square, square, emitter; sampling),
                integrate_pixels(psf, square, square, emitter; sampling)) < 1.0e-13
        end
    end

    @testset "Support, integer cameras, and fields" begin
        emitter = Emitter3D(0.63, 0.57, 0.21, 1000.0)
        for psf in (table(3), dipole)
            i, j = M.get_pixel_indices(square, square, emitter, 0.25)
            part = integrate_pixels(psf, square, square, emitter; support = 0.25)
            all_of_it = integrate_pixels(psf, square, square, emitter)
            @test part[j, i] ≈ all_of_it[j, i] rtol = 1.0e-12
            @test sum(part) ≈ sum(all_of_it[j, i]) rtol = 1.0e-12
        end
        wide = AiryPSF(1.4, 10.0)
        nodes = -20.0:1.0:20.0
        coarse = SplinePSF([wide(x, y) for y in nodes, x in nodes], nodes, nodes)
        small = Emitter2D(Int8(1), Int8(-2), Int8(100))
        large = Emitter2D(1.0, -2.0, 100.0)
        @test integrate_pixels(coarse, Int8[-100, 0, 100], Int8[-3, 1], small) ≈
            integrate_pixels(coarse, [-100.0, 0, 100], [-3.0, 1], large) rtol = 1.0e-14
        for psf in filter(has_field, [tables; pupils])
            r = depth(psf, emitter.z)
            field = integrate_pixels_amplitude(psf, square, square, emitter)
            expected = similar(field)
            M._integrate_pixels_core!(expected, square, square,
                (x, y) -> amplitude(psf, x, y, r...), emitter.x, emitter.y;
                sampling = M._points_per_axis(nothing, psf, 0.1), threaded = false)
            @test off(expected, field) < tolerance(real(eltype(M._psf_grid(amplitude, psf, [0.0f0], [0.0f0], Float32.(r)...))))
        end
    end

    @testset "Tables" begin
        x, y, z = -0.4:0.1:0.5, -0.3:0.1:0.4, 0.0:0.1:0.3
        for psf in [table(3); pupils]
            expected = [psf(a, b, c) for b in y, a in x, c in z]
            made = @test_logs min_level = Base.CoreLogging.Error SplinePSF(psf, x, y, z)
            # A table that starts at the coverslip holds planes below it too.
            @test off(expected, made.original_grid[:, :, (end - 3):end]) < 1.0e-13
            @test off(expected[:, :, 1], SplinePSF(psf, x, y).original_grid) < 1.0e-13
        end
    end

    @testset "Derivatives" begin
        θ = [0.63, 0.57, 0.12]
        emitter(t) = Emitter3D(t[1], t[2], t[3], one(eltype(t)))
        for psf in (table(3), scalar, dipole)
            sampling = rule(psf)
            expected = ForwardDiff.jacobian(t -> point_image(psf, square, square, emitter(t); sampling), θ)
            actual = ForwardDiff.jacobian(θ) do t
                integrate_pixels(psf, square, square, emitter(t); sampling, threaded = false)
            end
            @test off(expected, actual) < 1.0e-12
        end
        # The exact image of a table, against differences.
        image(t) = vec(integrate_pixels(table(3), square, square, emitter(t)))
        differences = stack(1:3) do k
            (image(θ .+ 1.0e-5 .* (1:3 .== k)) .- image(θ .- 1.0e-5 .* (1:3 .== k))) ./ 2.0e-5
        end
        @test off(differences, ForwardDiff.jacobian(image, θ)) < 1.0e-7
    end

    @testset "What points decide" begin
        # Coordinates that are not finite, and a PSF type that only defines its values.
        for psf in (table(3), scalar, dipole), bad in (NaN, Inf), k in 1:3
            position = [0.63, 0.57, 0.21]
            position[k] = bad
            k == 3 && isinf(bad) && continue    # a pupil has no phase there
            emitter = Emitter3D(position..., 1.0)
            image = integrate_pixels(psf, square, square, emitter)
            @test isequal(image, point_image(psf, square, square, emitter))
        end
        @test integrate_pixels(RampPSF(), square, square, Emitter2D(0.6, 0.6, 1.0)) ≈
            [0.01 * (1 + (i - 6.5) / 10 + 2 * (j - 6.5) / 10) for j in 1:12, i in 1:12]
        @test_throws DimensionMismatch M.integrate_pixels!(
            zeros(3, 12), table(3), square, square, Emitter3D(0.6, 0.6, 0.0, 1.0))
    end
end
