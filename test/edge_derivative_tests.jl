# Derivatives where a coordinate sits exactly on an edge, and at the center of an AiryPSF.
# ForwardDiff orders two equal numbers by their derivatives, so a comparison with an edge can go
# either way there: every check runs with a derivative of either sign.
using Test, MicroscopePSFs, ForwardDiff

@testset "Derivatives at edges and centers" verbose = true begin
    dual(u, seed) = ForwardDiff.Dual{:edge}(u, seed)
    slope(v) = ForwardDiff.partials(v, 1)

    # Finite differences from one side: first and second derivative, exact for a cubic. The
    # steps stay within one cell of the table, where the spline is a cubic along each axis.
    first_rule, second_rule = (-11, 18, -9, 2) ./ 6, (2, -5, 4, -1)
    one_sided(f, u, h) = sum(first_rule[k + 1] * f(u + k * h) for k in 0:3) / h
    one_sided_second(f, u, h) = sum(second_rule[k + 1] * f(u + k * h) for k in 0:3) / h^2
    one_sided_mixed(f, u, v, h, k) = one_sided(s -> one_sided(t -> f(s, t), v, k), u, h)

    # Uneven in every axis and far from zero at the edges, on ranges of different steps.
    source(x, y, z) = 1 + 0.3sin(2x + 0.4) + 0.2cos(3y - 0.3) * (1 + x) + 0.4z + 0.3x * y * z
    xs, ys, zs = -0.6:0.05:0.6, range(-0.35, 0.4; length = 16), -0.5:0.1:0.7
    table(order) = SplinePSF([source(x, y, z) for y in ys, x in xs, z in zs], xs, ys, zs; order)
    plane(order) = SplinePSF([source(x, y, 0.1) for y in ys, x in xs], xs, ys; order)

    @testset "$name: every face, edge and corner" for (name, psf, ranges, cubic) in (
            ("Cubic 3D table", table(3), (xs, ys, zs), true),
            ("Linear 3D table", table(1), (xs, ys, zs), false),
            ("Cubic 2D table", plane(3), (xs, ys), true),
            ("Linear 2D table", plane(1), (xs, ys), false))
        n = length(ranges)
        # On each axis: the lower end, a point inside, the upper end.
        for place in Iterators.product(ntuple(_ -> 1:3, n)...)
            at = map((p, r) -> (first(r), r[3] + 0.37step(r), last(r))[p], place, ranges)
            h = map((p, r) -> (p == 3 ? -1 : 1) * step(r) / 8, place, ranges)
            along(d) = u -> psf(Base.setindex(at, u, d)...)
            expected = [one_sided(along(d), at[d], h[d]) for d in 1:n]
            @test ForwardDiff.gradient(v -> psf(v...), collect(at)) ≈ expected rtol = 1.0e-10
            for d in 1:n, seed in (1.0, -1.0)
                @test seed * slope(along(d)(dual(at[d], seed))) ≈ expected[d] rtol = 1.0e-10
            end
            cubic || continue
            hessian = ForwardDiff.hessian(v -> psf(v...), collect(at))
            for d in 1:n, e in 1:d
                second = d == e ? one_sided_second(along(d), at[d], h[d]) :
                    one_sided_mixed(at[d], at[e], h[d], h[e]) do u, v
                        psf(Base.setindex(Base.setindex(at, u, d), v, e)...)
                    end
                @test hessian[d, e] ≈ second atol = 1.0e-7
            end
        end
    end

    @testset "Ends that rounding moves off the table's last sample" begin
        across = -0.2:0.1:0.2
        for step in (0.02, 0.03, 0.07, 0.1, 1 / 7), start in (-1.0, -0.35, 0.1, -1 / 3), n in (6, 15, 38)
            along = range(start; step, length = n)
            light = 2 * 0.5 * n * step    # of a table of 5 by n samples, brought near 1
            psf = SplinePSF([(2 + sin(3x) + y) / light for y in across, x in along], along, across)
            for (u, h) in ((psf.x_min, step / 8), (psf.x_max, -step / 8)), seed in (1.0, -1.0)
                expected = one_sided(x -> psf(x, 0.0), u, h)
                @test seed * slope(psf(dual(u, seed), 0.0)) ≈ expected rtol = 1.0e-9
            end
        end
    end

    @testset "A table that falls to zero at its edge" begin
        along = -0.5:0.05:0.5
        psf = SplinePSF([4 * (0.5 - abs(x)) for y in ys, x in along], along, ys; order = 1)
        for (u, expected) in ((-0.5, 4), (0.5, -4)), seed in (1.0, -1.0)
            @test iszero(psf(u, 0.0))
            @test seed * slope(psf(dual(u, seed), 0.0)) ≈ expected
        end
    end

    square = 0.0:0.1:0.8
    emitter(x, y, z) = Emitter3D(promote(x, y, z, 1.0)...)

    @testset "A table built by hand around an extrapolation" begin
        made = plane(3)
        fields = map(f -> getfield(made, f), fieldnames(SplinePSF)[2:end])
        spline = MicroscopePSFs.Interpolations.extrapolate(made.spline, 0.0)
        psf = SplinePSF{Float64, typeof(spline)}(spline, fields...)
        for at in ((0.11, -0.22), (0.6, 0.4), (-0.6, -0.35))
            @test psf(at...) ≈ made(at...) rtol = 1.0e-13
            @test ForwardDiff.gradient(v -> psf(v...), collect(at)) ≈
                ForwardDiff.gradient(v -> made(v...), collect(at)) rtol = 1.0e-9
        end
    end

    @testset "Images at the ends of the depth range" begin
        wide = -0.6:0.05:0.6
        values = [source(x, y, z) for y in wide, x in wide, z in zs]
        for psf in (SplinePSF(values, wide, wide, zs), SplinePSF(values, wide, wide, zs; order = 1),
                PlanePSF(SplinePSF(values, wide, wide, zs); dz = 0.25))
            image(z) = integrate_pixels(psf, square, square, emitter(0.41, 0.39, z))
            shift = psf isa PlanePSF ? 0.25 : 0.0
            for (z, h) in ((-0.5 - shift, 0.1 / 8), (0.7 - shift, -0.1 / 8)), seed in (1.0, -1.0)
                @test !iszero(image(z))
                @test seed .* slope.(image(dual(z, seed))) ≈ one_sided(image, z, h) rtol = 1.0e-10
            end
        end
    end

    @testset "Pixel points on the edge of a table" begin
        # Pixel centers a table's half width away from the emitter, on either side of it.
        psf = SplinePSF([source(x, y, 0.1) for y in -0.25:0.05:0.25, x in -0.25:0.05:0.25],
            -0.25:0.05:0.25, -0.25:0.05:0.25)
        edges = 0.0:0.125:0.625
        centers = [(edges[i] + edges[i + 1]) / 2 for i in 1:5]
        x₀ = y₀ = centers[3]
        @test centers[5] - x₀ == psf.x_max && centers[1] - x₀ == psf.x_min
        image(x, y) = integrate_pixels(psf, edges, edges, Emitter2D(promote(x, y, 1.0)...); sampling = 1)
        for seed in (1.0, -1.0), i in 1:5, j in 1:5
            u, v = centers[i] - x₀, centers[j] - y₀
            by_x = one_sided(t -> psf(t, v), u, i == 5 ? -0.05 / 8 : 0.05 / 8)
            by_y = one_sided(t -> psf(u, t), v, j == 5 ? -0.05 / 8 : 0.05 / 8)
            @test seed * slope(image(dual(x₀, seed), y₀)[j, i]) ≈ -0.125^2 * by_x rtol = 1.0e-9
            @test seed * slope(image(x₀, dual(y₀, seed))[j, i]) ≈ -0.125^2 * by_y rtol = 1.0e-9
        end
    end

    @testset "A support that ends on a pixel edge" begin
        psf, edges = AiryPSF(1.4, 0.6), 0.0:0.125:2.0
        image(x) = integrate_pixels(psf, edges, edges, Emitter2D(promote(x, 1.0, 1.0)...); support = 0.5)
        for x in (0.75, 1.0), seed in (1.0, -1.0)
            @test ForwardDiff.value.(image(dual(x, seed))) ≈ image(x) rtol = 1.0e-14
            none = MicroscopePSFs.get_pixel_indices(edges, edges, Emitter2D(x, 1.0, 1.0),
                (0.55, dual(0.55, seed), 0.0, 1.0))
            @test none == (1:0, 1:0)
        end
    end

    @testset "The rim of a Zernike polynomial, and the lowest depth of a VectorPSF" begin
        for seed in (1.0, -1.0)
            # R₂⁰ = 2ρ² - 1 and R₃¹ = 3ρ³ - 2ρ, with slopes 4 and 7 at the rim.
            for (n, m, expected) in ((2, 0, 4), (3, 1, 7))
                rim = radialpolynomial(n, m, dual(1.0, seed))
                @test ForwardDiff.value(rim) ≈ 1
                @test seed * slope(rim) ≈ expected
            end
            psf, z = VectorPSF(1.4, 0.6; n_medium = 1.33, grid_size = 16), -1.0e-6
            @test ForwardDiff.value(psf(0.1, 0.0, dual(z, seed))) ≈ psf(0.1, 0.0, z)
        end
    end

    @testset "AiryPSF: orders 0 to 6 at and near its center" begin
        psf = AiryPSF(1.4, 0.532)
        ν = big(psf.ν)
        # Along x the PSF is ν²/4π (Σ aₖ x²ᵏ)² = Σ bₖ x²ᵏ.
        a = [(-1)^k * (ν / 2)^(2k) / (factorial(big(k)) * factorial(big(k + 1))) for k in 0:30]
        b = [ν^2 / (4 * big(π)) * sum(a[i + 1] * a[k - i + 1] for i in 0:k) for k in 0:30]
        exact(x, n) = sum(b[k + 1] * prod(big(2k - i) for i in 0:(n - 1); init = big(1)) *
            big(x)^(2k - n) for k in cld(n, 2):30)
        nested(f, n) = n == 0 ? f : nested(x -> ForwardDiff.derivative(f, x), n - 1)
        # r in units of 1/ν, on both sides of w = 1, where the formula changes.
        places = (0.0, 1.0e-9, 0.99e-5, 1.01e-5, 1.0e-3, 0.1, 0.999, 1.001, 2.0)
        for n in 0:6
            derivative = nested(x -> psf(x, 0.0), n)
            scale = maximum(abs(exact(w / ν, n)) for w in 0:0.1:1)
            for w in places, side in (1, -1)
                x = Float64(side * w / ν)
                @test abs(derivative(x) - exact(x, n)) < 1.0e-10 * scale
            end
        end
        hessian = ForwardDiff.hessian(v -> amplitude(psf, v[1], v[2]), [1.0e-7, -2.0e-7])
        @test hessian ≈ [-1 0; 0 -1] * psf.ν^3 / sqrt(4π) / 4 rtol = 1.0e-9
    end
end
