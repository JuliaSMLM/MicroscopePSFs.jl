# How images are formed from the optics, and inputs that used to be taken without a word.

# A PSF type of the user's own, which the package knows nothing about.
struct OwnDipolePSF <: MicroscopePSFs.Abstract3DPSF{Float64}
    psf::VectorPSF{Float64}
end
(p::OwnDipolePSF)(x::Real, y::Real, z::Real) = p.psf(x, y, z)

# And one that forms its own images, with the keywords the package's methods had in 0.5.7.
struct OwnImagePSF <: MicroscopePSFs.Abstract2DPSF{Float64} end
function MicroscopePSFs.integrate_pixels!(
        result::AbstractMatrix{T}, ::OwnImagePSF, ::AbstractVector, ::AbstractVector,
        ::AbstractEmitter; sampling::Integer = 2, threaded::Bool = true,
    ) where {T <: Real}
    return fill!(result, sampling)
end

@testset "Image formation" begin
    M = MicroscopePSFs
    # Average over n × n equally spaced points; its error falls as 1/n², so n = 120 leaves
    # less than 1e-4 of the error of the two-point default this replaced.
    function fine_image(f, edges, x₀, y₀; n = 120)
        t = ((1:n) .- 0.5) ./ n
        return [
            sum(f(a + (b - a) * u - x₀, c + (d - c) * v - y₀) for u in t, v in t) *
                (b - a) * (d - c) / n^2
                for (c, d) in zip(edges, edges[2:end]), (a, b) in zip(edges, edges[2:end])
        ]
    end
    worst(image, reference) = maximum(abs, image .- reference) / maximum(reference)

    @testset "A pixel value is the PSF integrated over the pixel" begin
        airy = AiryPSF(1.4, 0.6)
        for width in (0.1, 0.16, 0.2, 0.3, 0.4, 0.6, 1.0), offset in (0.0, 0.25, 0.5)
            edges = collect(0:7) .* width
            x₀, y₀ = (3.5 + offset) * width, 3.3 * width
            reference = fine_image(airy, edges, x₀, y₀; n = width > 0.4 ? 400 : 120)
            image = integrate_pixels(airy, edges, edges, Emitter2D(x₀, y₀, 1.0))
            @test worst(image, reference) < 2.0e-3
            width <= 0.2 && @test worst(image, reference) < 1.0e-3
        end
        optics = (n_medium = 1.33, n_coverslip = 1.52, n_immersion = 1.52, grid_size = 24)
        vector = VectorPSF(1.4, 0.6, DipoleVector(0.0, 0.0, 1.0); optics...)
        scalar = ScalarPSF(1.4, 0.6, 1.518; grid_size = 24)
        for psf in (
                vector, scalar, PlanePSF(scalar; dz = 0.1), AnalyzerPSF(vector; component = 1),
                FourPiPSF(scalar, scalar),
            ), width in (0.1, 0.3)
            edges = collect(0:3) .* width
            f = (x, y) -> psf(x, y, 0.2)
            image = integrate_pixels(
                psf, edges, edges, Emitter3D(1.4width, 1.7width, 0.2, 1.0)
            )
            @test worst(image, fine_image(f, edges, 1.4width, 1.7width; n = 40)) < 2.0e-3
        end
        for lateral_step in (0.02, 0.05, 0.1), width in (0.1, 0.3)
            spline = SplinePSF(airy; lateral_step)
            edges = collect(0:5) .* width
            image = integrate_pixels(spline, edges, edges, Emitter2D(2.4width, 2.7width, 1.0))
            @test worst(image, fine_image(spline, edges, 2.4width, 2.7width)) < 3.0e-3
        end
        @test_logs (:warn, r"too coarse for 32 points") match_mode = :any integrate_pixels(
            airy, [0.0, 5.0], [0.0, 5.0], Emitter2D(1.0, 1.0, 1.0)
        )
    end

    @testset "A PSF type may form its own images" begin
        camera, emitter = IdealCamera(3, 3, 0.1), Emitter2D(0.1, 0.1, 1.0)
        for target in ((camera,), (camera.pixel_edges_x, camera.pixel_edges_y))
            @test integrate_pixels(OwnImagePSF(), target..., emitter) == fill(2, 3, 3)
            @test integrate_pixels(OwnImagePSF(), target..., [emitter]) == fill(2, 3, 3)
            @test integrate_pixels(OwnImagePSF(), target..., emitter; sampling = 5) == fill(5, 3, 3)
        end
    end

    @testset "Rational edges and positions" begin
        edges = 0:1//10:16//10
        for psf in (GaussianPSF(0.13), AiryPSF(1.4, 0.6), ScalarPSF(1.4, 0.6, 1.518; grid_size = 16))
            image = integrate_pixels(psf, edges, edges, Emitter3D(41//50, 79//100, 3//10, 1000//1))
            @test image ≈ integrate_pixels(
                psf, Float64.(edges), Float64.(edges), Emitter3D(0.82, 0.79, 0.3, 1000.0))
        end
    end

    @testset "An image of a table is its exact integral" begin
        # Brute force: every pixel cut where the pieces of the spline meet and at the ends of
        # the table, and four Gauss points on every part, which are exact for its polynomials.
        points, weights = M._gauss_rule(4)
        function parts(a, b, range, lo, hi, order)
            joints = order == 0 ? range .+ step(range) / 2 : range
            a, b = clamp(a, lo, hi), clamp(b, lo, hi)
            return sort(unique([a; b; filter(u -> a < u < b, joints)]))
        end
        function brute(p, edges_x, edges_y, x₀, y₀, z...)
            value(x, y) = p.spline(clamp(y, p.y_min, p.y_max), clamp(x, p.x_min, p.x_max), z...)
            return [
                begin
                    xs = parts(a - x₀, b - x₀, p.x_range, p.x_min, p.x_max, p.interp_order)
                    ys = parts(c - y₀, d - y₀, p.y_range, p.y_min, p.y_max, p.interp_order)
                    sum(((xs[i], xs[i + 1], ys[j], ys[j + 1])
                        for i in 1:(length(xs) - 1), j in 1:(length(ys) - 1)); init = 0.0) do (l, r, t, u)
                        sum(weights[m] * weights[n] * (r - l) * (u - t) / 4 *
                            value(l + (r - l) * (1 + points[m]) / 2, t + (u - t) * (1 + points[n]) / 2)
                            for m in 1:4, n in 1:4)
                    end
                end
                for (c, d) in zip(edges_y, edges_y[2:end]), (a, b) in zip(edges_x, edges_x[2:end])
            ]
        end
        # Samples of both signs, so that nothing is cut off at zero. Steps and pixels differ in x
        # and y, no two pixels have one width, and the frame reaches past the table.
        sample(i, j, k = 1) = sin(3i + j^2) + cos(i * k + 2j)
        for order in (0, 1, 3), unit in (1.0, 1.0e3, 1.0e-3), width in (0.02, 0.17, 0.9)
            x, y, z = unit .* (-0.5:0.1:0.5), unit .* (-0.6:0.15:0.6), unit .* (0.0:0.1:0.4)
            edges_x = unit .* width .* [0.0, 1.0, 1.8, 3.1, 4.0]
            edges_y = unit .* width .* [0.0, 0.7, 2.0, 2.9]
            x₀, y₀ = 1.7width * unit, 1.1width * unit
            flat = SplinePSF([sample(i, j) for j in 1:9, i in 1:11] ./ unit^2, x, y; order)
            expected = brute(flat, edges_x, edges_y, x₀, y₀)
            @test integrate_pixels(flat, edges_x, edges_y, Emitter2D(x₀, y₀, 1.0)) ≈ expected rtol = 1.0e-11
            deep = SplinePSF([sample(i, j, k) for j in 1:9, i in 1:11, k in 1:5] ./ unit^2, x, y, z; order)
            expected = brute(deep, edges_x, edges_y, x₀, y₀, 0.13unit)
            at = Emitter3D(x₀, y₀, 0.13unit, 1.0)
            @test integrate_pixels(deep, edges_x, edges_y, at) ≈ expected rtol = 1.0e-11
            @test integrate_pixels(deep, edges_x, edges_y, at; sampling = 2) ≈ expected rtol = 1.0e-11
            below = Emitter3D(x₀, y₀, 0.03unit, 1.0)
            plane = PlanePSF(deep; dz = 0.1unit)
            @test integrate_pixels(plane, edges_x, edges_y, below) ≈ expected rtol = 1.0e-10
        end

        # What a rule with a fixed number of points gets wrong: a table that ends or jumps inside
        # a pixel, a narrow spot, and a sharp plane among blurred ones.
        for unit in (1.0, 1.0e3)
            box = SplinePSF(fill(6.25 / unit^2, 5, 5), unit .* (-0.2:0.1:0.2), unit .* (-0.2:0.1:0.2))
            edges = unit .* [0.2, 0.4]
            @test only(integrate_pixels(box, edges, edges, Emitter2D(0.1unit, 0.1unit, 1.0))) ≈ 0.0625
        end
        single = zeros(5, 5)
        single[3, 3] = 16
        nearest = SplinePSF(single, -0.5:0.25:0.5, -0.5:0.25:0.5; order = 0)
        @test integrate_pixels(nearest, [0.0, 0.25], [0.0, 0.25], Emitter2D(0.0, 0.0, 1.0)) ≈ [0.25;;]
        across = -0.6:0.015:0.6
        planes = [k == 0 ? 0.05GaussianPSF(0.08)(x, y) : GaussianPSF(0.25)(x, y)
            for y in across, x in across, k in -1.0:0.1:1.0]
        sharp = SplinePSF(planes, across, across, -1.0:0.1:1.0)
        @test only(integrate_pixels(sharp, [0.0, 1.0], [0.0, 1.0], Emitter3D(0.5, 0.5, 0.0, 1.0))) ≈
            0.05 rtol = 1.0e-3

        # A sample that is not a number spoils the pixels that touch it, and no other.
        across = -1.0:0.05:1.0
        spot = [GaussianPSF(0.15)(x, y) for y in across, x in across]
        masked = copy(spot)
        masked[1, 1] = NaN
        edges, emitter = 0.0:0.1:2.0, Emitter2D(1.0, 1.0, 100.0)
        whole = integrate_pixels(SplinePSF(spot, across, across; order = 1), edges, edges, emitter)
        found = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
            integrate_pixels(SplinePSF(masked, across, across; order = 1), edges, edges, emitter)
        end
        @test findall(isnan, found) == [CartesianIndex(1, 1)]
        @test found[2:end, 2:end] == whole[2:end, 2:end]

        # One point is the pixel center, for a stack of pixel values. No pixel is negative where
        # the samples are not, and a coordinate that is not a number spreads.
        table = SplinePSF(spot, across, across)
        centers = integrate_pixels(table, edges, edges, emitter; sampling = 1)
        @test centers[8, 11] ≈ 100 * 0.1^2 * table(0.05, -0.25)
        for one in (Int32(1), 0x01, big(1))
            @test integrate_pixels(table, edges, edges, emitter; sampling = one) == centers
        end
        @test_throws ArgumentError integrate_pixels(table, edges, edges, emitter; sampling = 0)
        # Edges that run downward on both axes give the same pixels in the other order.
        down = reverse(edges)
        @test integrate_pixels(table, down, down, emitter) ≈
            reverse(integrate_pixels(table, edges, edges, emitter)) rtol = 1.0e-12
        # A table built by hand with another boundary takes points.
        I = M.Interpolations
        for kind in (I.Linear(I.Periodic()), I.Cubic(I.Periodic(I.OnGrid())), I.Quadratic(I.Flat(I.OnCell())))
            spline = I.scale(I.interpolate(spot, I.BSpline(kind)), across, across)
            hand = SplinePSF{Float64, typeof(spline)}(
                spline, across, across, nothing, -1.0, 1.0, -1.0, 1.0, 0.0, 0.0, spot, 3)
            @test worst(integrate_pixels(hand, edges, edges, emitter),
                integrate_pixels(table, edges, edges, emitter)) < 0.02
        end
        coarse = SplinePSF(AiryPSF(1.4, 0.6), -1.0:0.25:1.0, -1.0:0.25:1.0)
        @test all(>=(0), integrate_pixels(coarse, edges, edges, emitter))
        @test all(isnan, integrate_pixels(table, edges, edges, Emitter2D(NaN, 1.0, 1.0)))
    end

    @testset "Square pixels are square however their edges are rounded" begin
        refused(x, y) = (@test_throws AssertionError get_pixel_size(IdealCamera(x, y)))
        # A crop far from the origin, in single and in half precision and in another unit.
        for whole in (IdealCamera(1024, 1024, 0.1f0), IdealCamera(1024, 1024, 1.0f2),
                IdealCamera(1024, 1024, 1.0f-4), IdealCamera(300, 300, Float16(0.1)))
            width = whole.pixel_edges_x[2]
            for (i, j) in ((1, 1), (30, 270), (1, 200), (293, 3)), n in (1, 7)
                crop = IdealCamera(whole.pixel_edges_x[i:(i + n)], whole.pixel_edges_y[j:(j + n)])
                @test get_pixel_size(crop) ≈ width atol = 2 * eps(whole.pixel_edges_x[300])
                @test get_pixel_size(crop) isa typeof(width)
            end
        end
        # The same edges stored in double precision after they were computed in single.
        wide = Float64.(IdealCamera(1024, 1024, 0.1f0).pixel_edges_x)
        @test get_pixel_size(IdealCamera(wide[301:365], wide[701:765])) ≈ 0.1 rtol = 1.0e-4
        # And crops moved to the origin, which keep the rounding of where they were.
        moved(i) = (part = wide[i:(i + 64)]; part .- part[1])
        for i in 1:50:900
            @test get_pixel_size(IdealCamera(moved(i), moved(961 - i))) ≈ 0.1 rtol = 1.0e-3
            @test get_pixel_size(IdealCamera(Float32.(moved(i)), Float32.(moved(961 - i)))) ≈ 0.1 rtol = 1.0e-3
        end
        # Edges added up one by one, and written with three decimals, with unequal counts.
        added(n) = accumulate(+, fill(0.1f0, n); init = 0.0f0)
        @test get_pixel_size(IdealCamera(added(1024), added(512))) ≈ 0.1f0
        rounded(n) = round.((0:n) .* 0.0973; digits = 3)
        @test get_pixel_size(IdealCamera(rounded(64), rounded(48))) == 0.097
        @test get_pixel_size(IdealCamera(64, 48, Float16(0.1))) == Float16(0.1)
        # Whole numbers and ratios are not rounded, and a narrow integer does not wrap.
        narrow = Int8[-100, 0, 100]
        @test get_pixel_size(IdealCamera(narrow, Int8[0, 100])) == 100
        @test get_pixel_size(IdealCamera(Int8[-100, 100], Int8[-100, 100])) == 200
        @test get_pixel_size(IdealCamera(collect(0:4) .// 10, collect(0:8) .// 10)) == 1 // 10
        refused([5000000, 5000001] .// 1000, [5000000, 5000002] .// 1000)
        refused([2^24, 2^24 + 1], [2^24, 2^24 + 2])
        # Pixels that are not square are refused in every unit and everywhere on the chip.
        for unit in (1.0, 1.0e3, 1.0e-3, 1.0e-6), start in (0.0, 200.0, 10000.0)
            refused(unit .* (start .+ [0.0, 0.1]), unit .* (start .+ [0.0, 0.10005]))
        end
        refused(1.0e7 .+ [0.0, 100.0], 1.0e7 .+ [0.0, 101.0])
        refused([0.0, 0.1, 0.3], [0.0, 0.15, 0.3])
        refused([0.0, 1.0, 3.0], [0.0, 2.0, 3.0])
    end

    @testset "Too few points for the pixel warns" begin
        image(width; sampling) = integrate_pixels(
            AiryPSF(1.4, 0.6), [0.0, width], [0.0, width], Emitter2D(0.0, 0.0, 1.0); sampling
        )
        for (width, sampling) in ((0.3, 2), (0.2, 2), (0.4, 3))
            @test_logs (:warn, r"sampling=\d is too few points for pixels 0\.\d μm") image(
                width; sampling
            )
        end
        # Enough points, the default, and the pixel center on request are quiet.
        for (width, sampling) in ((0.16, 2), (0.3, 3), (0.3, 5), (0.3, nothing), (0.3, 1))
            @test_logs image(width; sampling)
        end
        @test_logs integrate_pixels(
            GaussianPSF(0.13), [0.0, 0.3], [0.0, 0.3], Emitter2D(0.0, 0.0, 1.0); sampling = 2
        )
    end

    @testset "No light is made below the coverslip" begin
        camera = IdealCamera(4, 4, 0.1)
        x_dipole = DipoleVector(1.0, 0.0, 0.0)
        for psf in (
                VectorPSF(1.4, 0.6; grid_size = 24), VectorPSF(1.4, 0.6, x_dipole; grid_size = 24),
            )
            light(z) = sum(M._vector_pupil_energy, pupil_at(psf, z) isa Vector ?
                pupil_at(psf, z) : [pupil_at(psf, z)])
            @test light(0.0) ≈ 1
            @test light(0.5) < light(0.2) < 1
            @test_throws r"below the coverslip, z = 0.*z_stage" psf(0.0, 0.0, -0.1)
            @test_throws ArgumentError pupil_at(psf, -0.1)
            @test_throws ArgumentError dipole_fields(psf, 0.0, 0.0, -0.1)
            for threaded in (false, true)
                @test_throws ArgumentError integrate_pixels(
                    psf, camera, Emitter3D(0.2, 0.2, -0.1, 1.0); threaded
                )
            end
            # The focus of a detection plane is not a depth.
            plane = PlanePSF(psf; dz = -0.4)
            @test isfinite(plane(0.0, 0.0, 0.1))
            @test_throws ArgumentError plane(0.0, 0.0, -0.1)
            @test_throws r"below the coverslip" integrate_pixels(
                plane, camera, Emitter3D(0.2, 0.2, -0.1, 1.0)
            )
            @test isfinite(psf(0.0, 0.0, 0.1 + 0.2 - 0.3 - 1.0e-16))
        end
        # With the sample index at or above the NA no wave is past the critical angle.
        matched = VectorPSF(1.4, 0.6; n_medium = 1.518, n_coverslip = 1.518,
            n_immersion = 1.518, grid_size = 24)
        @test isfinite(matched(0.0, 0.0, -0.5))
    end

    @testset "A table images from the coverslip up" begin
        psf = VectorPSF(1.4, 0.6; grid_size = 16)
        plane(dz) = PlanePSF(psf; dz)
        across = -1.0:0.05:1.0
        # Its samples may lie below the coverslip, where the PSF itself refuses a depth. They make
        # it as accurate just above the coverslip as elsewhere, and are not imaged.
        for (source, coverslip, table) in (
                (psf, 0.0, SplinePSF(psf; lateral_range = 1.0)),
                (psf, 0.0, SplinePSF(psf; lateral_range = 1.0, axial_range = 0.4)),
                (psf, 0.0, SplinePSF(psf, across, across, -0.35:0.1:0.45)),
                (plane(-0.2), 0.0, SplinePSF(plane(-0.2), across, across, -0.2:0.1:0.6)),
            )
            shown = -0.5:0.1:0.5
            for z in coverslip .+ (0.0, 0.05, 0.15)
                truth = [source(x, y, z) for y in shown, x in shown]
                @test worst([table(x, y, z) for y in shown, x in shown], truth) < 0.005
            end
            @test table(0.1, 0.2, coverslip - 1.0e-9) > 0    # rounding, not a depth
            @test table(0.1, 0.2, coverslip - 0.05) == 0
            below = Emitter3D(0.0, 0.0, coverslip - 0.05, 100.0)
            @test (@test_logs (:warn, r"outside SplinePSF z range") iszero(
                integrate_pixels(table, shown, shown, below)))
            mktempdir() do dir
                loaded = load_psf(save_psf(joinpath(dir, "table.h5"), table))
                @test loaded(0.1, 0.2, coverslip + 0.05) == table(0.1, 0.2, coverslip + 0.05)
                @test loaded(0.1, 0.2, coverslip - 0.05) == 0
            end
        end
        @test SplinePSF(psf; lateral_range = 1.0).z_range ≈ -0.2:0.1:1.0    # two planes are enough
        # The light below the coverslip is no reason to warn.
        far = -4.5:0.15:4.5
        @test_logs SplinePSF(VectorPSF(1.49, 0.6; grid_size = 32), far, far, -0.4:0.1:0.4)
        @test_throws r"below 0.0 μm, the coverslip" SplinePSF(psf, across, across, -0.4:0.1:-0.1)
        @test SplinePSF(plane(-0.2), across, across)(0.1, 0.2) ≈ plane(-0.2)(0.1, 0.2, 0.0)
        # A table made from a table is as accurate, and dark in the same places.
        lens = VectorPSF(1.4, 0.6, DipoleVector(0.0, 0.0, 1.0); grid_size = 32)
        first_table = SplinePSF(lens; lateral_range = 1.0)
        shown = -0.5:0.1:0.5
        for (source, dz, z_range) in (
                (first_table, 0.0, first_table.z_range), (first_table, 0.0, -0.4:0.1:0.8),
                (first_table, 0.0, 0.0:0.1:0.8), (PlanePSF(first_table; dz = -0.2), -0.2, 0.0:0.1:0.8),
            )
            table = SplinePSF(source, across, across, z_range)
            for z in (0.0, 0.05, 0.15)
                @test worst([table(x, y, z - dz) for y in shown, x in shown],
                    [lens(x, y, z) for y in shown, x in shown]) < (z_range[1] < -dz ? 0.007 : 0.02)
            end
            @test table(0.1, 0.2, -dz - 0.05) == 0
        end
        # The faster the light falls with depth, the more a plane below the coverslip holds. It must
        # not pull off the table above, and the warning names a step that is fine enough.
        for (lens, decay, limit) in (
                (VectorPSF(1.49, 0.45; grid_size = 32), 1.9, 0.02),
                (VectorPSF(1.49, 0.42; grid_size = 32), 2.0, 0.025),
                (VectorPSF(1.4, 0.6; n_medium = 1.0, grid_size = 32), 2.1, 0.05),
                (VectorPSF(1.7, 0.6; n_coverslip = 1.78, n_immersion = 1.78, grid_size = 32), 2.2, 0.03),
            )
            @test M._coverslip_decay(PlanePSF(lens; dz = 0.1)) / 10 ≈ decay atol = 0.05
            shown = -0.5:0.1:0.5
            off(table) = maximum((0.0, 0.03, 0.05, 0.1, 0.15, 0.25, 0.45)) do z
                worst([table(x, y, z) for y in shown, x in shown],
                    [lens(x, y, z) for y in shown, x in shown])
            end
            logs, table = Test.collect_test_logs(() -> SplinePSF(lens; lateral_range = 1.0))
            @test off(table) < limit
            advice = match(r"axial step of at most ([\d.]+) μm",
                only(filter(log -> occursin("critical angle", log.message), logs)).message)
            logs, table = Test.collect_test_logs(() -> SplinePSF(
                lens; lateral_range = 1.0, axial_step = parse(Float64, advice[1])))
            @test off(table) < 0.012
            @test !any(log -> occursin("critical angle", log.message), logs)
        end
        # NA and sample index that differ by rounding leave no wave past the critical angle.
        @test isfinite(VectorPSF(1.33f0, 0.6; n_medium = 1.33, grid_size = 16)(0.0, 0.0, -0.1))
    end

    @testset "A table of any real numbers, and one built by hand" begin
        across = -1.0:0.1:1.0
        for T in (Float32, Float64, Rational{Int})
            samples = [rationalize(GaussianPSF(0.15)(x, y); tol = 1.0e-6) for y in across, x in across]
            made = SplinePSF(T.(samples), across, across)
            @test made(0.05, 0.1) ≈ GaussianPSF(0.15)(0.05, 0.1) rtol = 0.01
            T <: AbstractFloat || continue
            r = StepRangeLen{T}(made.x_range)
            hand = SplinePSF(made.spline, r, r, nothing, T(-1), T(1), T(-1), T(1), T(0), T(0),
                T.(samples), 3)
            @test hand isa SplinePSF{T}
            @test hand(0.05, 0.1) ≈ made(0.05, 0.1)
        end
        # A grid of whole numbers, with both signs.
        whole = [(-1)^(i + j) for i in 1:5, j in 1:5]
        made = SplinePSF(whole, 0.0:0.1:0.4, 0.0:0.1:0.4)
        hand = typeof(made)(made.spline, made.x_range, made.y_range, nothing, 0.0, 0.4, 0.0, 0.4, 0.0, 0.0, whole, 3)
        @test hand(0.1, 0.0) == made(0.1, 0.0) ≈ -1
    end

    @testset "A table keeps negative samples" begin
        # A stack with its background subtracted: noise around zero must average out.
        across = -1.0:0.1:1.0
        clean = [GaussianPSF(0.15)(x, y) for y in across, x in across]
        noise = [0.5 * (-1)^(i + j) for i in eachindex(across), j in eachindex(across)]
        for order in (1, 3)
            noisy = SplinePSF(clean .+ noise, across, across; order)
            @test noisy(0.8, 0.9) ≈ -0.5
            shown = -0.75:0.1:0.75
            emitter = Emitter2D(0.0, 0.0, 1.0)
            @test sum(integrate_pixels(noisy, shown, shown, emitter; sampling = 1)) ≈
                sum(integrate_pixels(SplinePSF(clean, across, across; order), shown, shown,
                    emitter; sampling = 1)) atol = 0.01
        end
        coarse = -1.0:0.25:1.0    # dips between non-negative samples are still cut off
        dipping = SplinePSF([GaussianPSF(0.13)(x, y) for y in coarse, x in coarse], coarse, coarse)
        @test minimum(dipping(x, 0.0) for x in -1:0.01:1) == 0
    end

    @testset "Defocus beyond the pupil grid warns" begin
        # The limit of the manual: (N - 1) λ / (8 NA tanθ), sinθ = 0.95 NA / n.
        limit(NA, λ, n, N) = (N - 1) * λ / (8NA * tan(asin(0.95 * min(NA, n) / n)))
        for (psf, z) in (
                (ScalarPSF(1.4, 0.6, 1.518; grid_size = 32), limit(1.4, 0.6, 1.518, 32)),
                (VectorPSF(1.4, 0.6; grid_size = 32), limit(1.4, 0.6, 1.33, 32)),
                (VectorPSF(1.2, 0.6; grid_size = 32), limit(1.2, 0.6, 1.33, 32)),
            )
            @test_logs psf(0.0, 0.0, 0.99z)
            @test_logs (:warn, r"grid of 32.*grid_size ≥ 33") psf(0.0, 0.0, 1.01z)
            @test_logs (:warn, r"Defocus too large") integrate_pixels(
                psf, [0.0, 0.1], [0.0, 0.1], Emitter3D(0.0, 0.0, 1.01z, 1.0); threaded = false
            )
        end
        # Moving the focal plane to the emitter takes the defocus away.
        @test_logs VectorPSF(1.2, 0.6; z_stage = 4.0, grid_size = 32)(0.0, 0.0, 3.5)
        @test_logs (:warn, r"Defocus too large") VectorPSF(
            1.2, 0.6; z_stage = 4.0, grid_size = 32
        )(0.0, 0.0, 0.0)
    end

    @testset "A pupil belongs to its optics" begin
        make(NA, λ, n) = PupilFunction(NA, λ, n, ZernikeCoefficients(1); grid_size = 16)
        for other in (make(1.0, 0.6, 1.518), make(1.4, 0.5, 1.518))
            @test_throws r"pupil was made for" ScalarPSF(1.4, 0.6, 1.518; pupil = other)
            @test_throws r"pupil was made for" ScalarPSF(
                1.4, 0.6, 1.518, M.normalize!(copy(other))
            )
        end
        # The index sets the defocus alone, and is the PSF's.
        same, other = M.normalize!(make(1.4, 0.6, 1.518)), M.normalize!(make(1.4, 0.6, 1.45))
        for psf in (ScalarPSF(1.4, 0.6, 1.518; pupil = other), ScalarPSF(1.4, 0.6, 1.518, other))
            @test psf(0.1, 0.2, 0.7) ≈ ScalarPSF(1.4, 0.6, 1.518, same)(0.1, 0.2, 0.7)
        end
        @test other.n == 1.45
        for dipole in ((), (DipoleVector(1.0, 0.0, 0.0),))
            for other in (make(1.0, 0.6, 1.33), make(1.4, 0.5, 1.33))
                @test_throws r"base_pupil was made for" VectorPSF(
                    1.4, 0.6, dipole...; base_pupil = other
                )
            end
            # A vector PSF takes its three indices from its arguments, not from the pupil.
            value(n) = VectorPSF(1.4, 0.6, dipole...; base_pupil = make(1.4, 0.6, n))(0.1, 0.2, 0.3)
            @test value(1.33) == value(1.45) == value(1.7)
        end
        # The same numbers in another precision are the same optics.
        @test ScalarPSF(1.4, 0.6, 1.518; pupil = make(1.4f0, 0.6f0, 1.518f0)) isa ScalarPSF
    end

    @testset "The emitter's dipole is the PSF's" begin
        camera = IdealCamera(6, 6, 0.1)
        z_dipole, x_dipole = DipoleVector(0.0, 0.0, 1.0), DipoleVector(1.0, 0.0, 0.0)
        emitter(d) = DipoleEmitter3D(0.3, 0.3, 0.1, 100.0, d)
        fixed = VectorPSF(1.4, 0.6, z_dipole; grid_size = 16)
        plain = integrate_pixels(fixed, camera, Emitter3D(0.3, 0.3, 0.1, 100.0))
        for psf in (fixed, PlanePSF(fixed; dz = 0.0))
            @test integrate_pixels(psf, camera, emitter(z_dipole)) == plain
            @test integrate_pixels(psf, camera, emitter(DipoleVector(0, 0, -1.0f0))) ≈ plain
            @test_throws r"not the PSF's" integrate_pixels(psf, camera, emitter(x_dipole))
            @test_throws r"not the PSF's" integrate_pixels(psf, camera, [emitter(x_dipole)])
            @test_throws r"not the PSF's" integrate_pixels_amplitude(
                psf, camera, emitter(x_dipole)
            )
        end
        @test_throws r"not the PSF's" integrate_pixels(
            fixed, camera, DipoleEmitter3D(0.3, 0.3, 0.1, 100.0, z_dipole; constraint = 0.9)
        )
        # A PSF made without a dipole draws any: see dipole_direction_tests.jl.
        @test integrate_pixels(VectorPSF(1.4, 0.6; grid_size = 16), camera, emitter(z_dipole)) != plain
        # An orientation from a text file or a Float32 array is still the same one.
        tilted = VectorPSF(1.4, 0.6, DipoleVector(sqrt(3) / 2, 0.0, 0.5); grid_size = 16)
        @test integrate_pixels(tilted, camera, emitter(DipoleVector(0.866, 0.0, 0.5))) ==
            integrate_pixels(tilted, camera, Emitter3D(0.3, 0.3, 0.1, 100.0))
        @test_throws r"not the PSF's" integrate_pixels(
            tilted, camera, emitter(DipoleVector(0.86, 0.0, 0.5))
        )
        # A PSF that does not say which dipole it models may be right: a table of this one is.
        for psf in (
                SplinePSF(fixed, -2.0:0.5:2.0, -2.0:0.5:2.0, 0.0:0.2:0.4), OwnDipolePSF(fixed),
                ScalarPSF(1.4, 0.6, 1.518; grid_size = 16), GaussianPSF(0.13), AiryPSF(1.4, 0.6),
            )
            image = @test_logs (:warn, r"does not say which dipole") integrate_pixels(
                psf, camera, emitter(z_dipole)
            )
            @test image == integrate_pixels(psf, camera, Emitter3D(0.3, 0.3, 0.1, 100.0))
        end
    end

    @testset "A positional pupil keeps its energy" begin
        pupil = PupilFunction(1.4, 0.6, 1.518, ones(ComplexF64, 16, 16))
        keyword = ScalarPSF(1.4, 0.6, 1.518; pupil)
        positional = @test_logs ScalarPSF(1.4, 0.6, 1.518, M.normalize!(pupil))
        @test positional(0.1, 0.2, 0.3) == keyword(0.1, 0.2, 0.3)
        # A pupil that absorbs light images what it lets through.
        pupil.field .*= 0.8
        absorbing = @test_logs (:warn, r"energy is 0.64, .*normalizes a copy") ScalarPSF(
            1.4, 0.6, 1.518, pupil
        )
        @test absorbing(0.1, 0.2, 0.3) ≈ 0.64 * keyword(0.1, 0.2, 0.3)
        mktempdir() do dir
            file = save_psf(joinpath(dir, "psf.h5"), absorbing)
            loaded = @test_logs (:warn, r"energy is 0.64") match_mode = :any load_psf(file)
            @test loaded(0.1, 0.2, 0.3) ≈ absorbing(0.1, 0.2, 0.3)
            # Files written before 0.5.7 may hold a pupil normalized over its square: they load
            # normalized over the aperture.
            pupil.field ./= sqrt(sum(abs2, pupil.field) * M.kpixelsize(pupil)^2)
            save_psf(file, ScalarPSF(1.4, 0.6, 1.518, pupil))
            loaded = @test_logs (:warn, r"has energy 0.67") match_mode = :any load_psf(file)
            @test loaded(0.1, 0.2, 0.3) ≈ keyword(0.1, 0.2, 0.3)
        end
    end

    @testset "One source of aberration, or sources that agree" begin
        zc = ZernikeCoefficients(6)
        zc.phase[5] = 1.0
        other = PupilFunction(1.4, 0.6, 1.518, ZernikeCoefficients(1); grid_size = 16)
        own = PupilFunction(1.4, 0.6, 1.518, zc; grid_size = 16)
        make(; kw...) = ScalarPSF(1.4, 0.6, 1.518; kw...)
        @test_throws r"supply one" make(; pupil = other, zernike_coeffs = zc)
        @test_throws r"supply one" make(; pupil_data = other.field, zernike_coeffs = zc)
        @test_throws r"supply one" make(; pupil = own, pupil_data = other.field)
        @test_throws r"supply one" make(; pupil = own, pupil_data = ones(ComplexF64, 8, 8))
        zc32 = ZernikeCoefficients(Float32.(zc.mag), Float32.(zc.phase))
        piston = ZernikeCoefficients(copy(zc.mag), zc.phase .+ [0.7; zeros(5)])
        @test make(; pupil = own, zernike_coeffs = piston)(0.1, 0.2, 0.3) ≈
            make(; pupil = own)(0.1, 0.2, 0.3)
        for psf in (
                make(; pupil = own, zernike_coeffs = zc), make(; pupil = own, zernike_coeffs = zc32),
                make(; pupil_data = 3 .* own.field, zernike_coeffs = zc),
                make(; pupil = own, pupil_data = own.field, zernike_coeffs = zc),
            )
            @test psf(0.1, 0.2, 0.3) ≈ make(; pupil = own)(0.1, 0.2, 0.3)
            @test psf.zernike_coeffs.phase == zc.phase
        end
        for dipole in ((), (DipoleVector(1.0, 0.0, 0.0),))
            vector(; kw...) = VectorPSF(1.4, 0.6, dipole...; n_immersion = 1.518, kw...)
            @test_throws r"supply one" vector(; base_pupil = other, base_zernike = zc)
            @test vector(; base_pupil = own, base_zernike = zc)(0.1, 0.2, 0.3) ≈
                vector(; base_pupil = own)(0.1, 0.2, 0.3)
        end
    end

    @testset "A spline table reports the light it drops" begin
        scalar = ScalarPSF(1.4, 0.6, 1.518; grid_size = 48)
        z = -1.0:1.0:1.0
        narrow, wide = -1.0:0.1:1.0, -2.0:0.1:2.0
        @test_logs (:warn, r"holds [67]\d\.\d percent of the light at z=-?1.0") SplinePSF(
            scalar, narrow, narrow, z
        )
        @test_logs (:warn, r"at z=-?1.0") SplinePSF(PlanePSF(scalar; dz = 0.0), narrow, narrow, z)
        @test_logs SplinePSF(scalar, wide, wide, z)
        # Light a vector PSF loses with depth is not light the table drops.
        vector = VectorPSF(1.49, 0.6; grid_size = 24)
        far = -4.5:0.15:4.5
        @test_logs SplinePSF(vector, far, far, 0.0:0.1:0.2)
        @test_logs (:warn, r"8\d\.\d percent") SplinePSF(vector, narrow, narrow, 0.0:0.1:0.2)
        # A 3D PSF tabulated in two dimensions is its plane at z = 0.
        @test SplinePSF(scalar, wide, wide)(0.1, 0.2) ≈ scalar(0.1, 0.2, 0.0) rtol = 1.0e-6
    end

    @testset "A measured stack is read as density" begin
        # The recipe of the SplinePSF guide, on noiseless counts per pixel.
        airy, pixel = AiryPSF(1.2, 0.68), 0.1
        n = 41
        edges = ((0:n) .- n / 2) .* pixel
        counts = 5.0e4 .* integrate_pixels(airy, edges, edges, Emitter2D(0.0, 0.0, 1.0))
        centers = ((1:n) .- (n + 1) / 2) .* pixel
        @test_logs (:warn, r"integrate to 4\d\d.*, not 1.*density per μm²") SplinePSF(
            counts, centers, centers
        )
        # Every such stack says so, not only the first.
        @test_logs (:warn, r"density") (:warn, r"density") begin
            SplinePSF(counts, centers, centers)
            SplinePSF(counts, centers, centers)
        end
        density = counts ./ sum(counts) ./ pixel^2
        spline = @test_logs SplinePSF(density, centers, centers)
        shown = collect(-5:5) .* pixel
        emitter = Emitter2D(0.03, -0.02, 1000.0)
        truth = integrate_pixels(airy, shown, shown, emitter) ./ (sum(counts) / 5.0e4)
        @test worst(integrate_pixels(spline, shown, shown, emitter; sampling = 1), truth) < 0.02
    end

    @testset "Lengths are in microns" begin
        for T in (Float32, Float64)
            makers = (
                λ -> AiryPSF(T(1.4), T(λ)), λ -> ScalarPSF(T(1.4), T(λ), T(1.518); grid_size = 16),
                λ -> VectorPSF(T(1.4), T(λ); grid_size = 16),
                λ -> PupilFunction(T(1), T(λ), T(1.5), ones(Complex{T}, 4, 4)),
            )
            for make in makers
                for λ in (600, 0.01, 6.0e-7)
                    @test_logs (:warn, r"Wavelength .*in microns") make(λ)
                end
                for λ in (0, -0.6, Inf, NaN)
                    @test_throws r"finite and positive" make(λ)
                end
                # Both ends of the range are inside it, however they round.
                @test_logs make(0.1)
                @test_logs make(10)
            end
            for σ in (130, 0.001, 1.3e-7)
                @test_logs (:warn, r"σ .*in microns") GaussianPSF(T(σ))
            end
            @test_logs GaussianPSF(T(0.01))
            @test_logs GaussianPSF(T(10))
        end
        # A PSF scales with its lengths: with all of them in nanometers an image is right.
        image(psf, unit, z) = integrate_pixels(psf, unit .* (0.0:0.1:1.6), unit .* (0.0:0.1:1.6),
            Emitter3D(0.82unit, 0.79unit, z * unit, 100.0))
        for make in (
                unit -> GaussianPSF(0.13unit), unit -> AiryPSF(1.4, 0.6unit),
                unit -> ScalarPSF(1.4, 0.6unit, 1.518; grid_size = 32),
                unit -> VectorPSF(1.4, 0.6unit; grid_size = 32),
            )
            nanometers = @test_logs (:warn, r"in microns") image(make(1000.0), 1000.0, 0.3)
            @test nanometers ≈ image(make(1.0), 1.0, 0.3) rtol = 1.0e-10
        end
        across = -1.6:0.05:1.6
        density = [GaussianPSF(0.13)(x, y) for y in across, x in across]
        table(unit) = SplinePSF(density ./ unit^2, unit .* across, unit .* across)
        nanometers = @test_logs image(table(1000.0), 1000.0, 0.0)
        @test nanometers ≈ image(table(1.0), 1.0, 0.0) rtol = 1.0e-10
        millimeters = @test_logs image(table(0.001), 0.001, 0.0)
        @test millimeters ≈ image(table(1.0), 1.0, 0.0) rtol = 1.0e-10
        # Said once for every length, so that one right use does not hide a wrong one.
        shown = IOBuffer()
        Base.CoreLogging.with_logger(Base.CoreLogging.SimpleLogger(shown)) do
            foreach(λ -> AiryPSF(1.4, λ), (600.0, 600.0, 700.0))
            GaussianPSF(600.0)
        end
        @test count("in microns", String(take!(shown))) == 3
    end

    @testset "A rotating vector PSF keeps its precision" begin
        psf = VectorPSF(1.4f0, 0.6f0; n_medium = 1.33f0, n_coverslip = 1.52f0,
            n_immersion = 1.52f0, grid_size = 16)
        @test (@inferred psf(0.1f0, 0.0f0, 0.2f0)) isa Float32
    end
end
