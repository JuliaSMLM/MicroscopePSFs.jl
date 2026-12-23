# How images are formed from the optics, and inputs that used to be taken without a word.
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
        spline = SplinePSF(airy)
        for width in (0.1, 0.4)
            edges = collect(0:5) .* width
            image = integrate_pixels(spline, edges, edges, Emitter2D(2.4width, 2.7width, 1.0))
            @test worst(image, fine_image(spline, edges, 2.4width, 2.7width)) < 2.0e-3
        end
        @test_logs (:warn, r"too coarse for 32 points") match_mode = :any integrate_pixels(
            airy, [0.0, 5.0], [0.0, 5.0], Emitter2D(1.0, 1.0, 1.0)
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
            @test_throws r"below 0.0 μm.*z_stage" psf(0.0, 0.0, -0.1)
            @test_throws ArgumentError pupil_at(psf, -0.1)
            @test_throws ArgumentError dipole_fields(psf, 0.0, 0.0, -0.1)
            for threaded in (false, true)
                @test_throws ArgumentError integrate_pixels(
                    psf, camera, Emitter3D(0.2, 0.2, -0.1, 1.0); threaded
                )
            end
            plane = PlanePSF(psf; dz = -0.4)
            @test_throws ArgumentError plane(0.0, 0.0, 0.1)
            @test_throws r"below 0.4 μm" integrate_pixels(
                plane, camera, Emitter3D(0.2, 0.2, 0.1, 1.0)
            )
            @test plane(0.0, 0.0, 0.4) == psf(0.0, 0.0, 0.0)
            @test isfinite(psf(0.0, 0.0, 0.1 + 0.2 - 0.3 - 1.0e-16))
        end
        # With the sample index at or above the NA no wave is past the critical angle.
        matched = VectorPSF(1.4, 0.6; n_medium = 1.518, n_coverslip = 1.518,
            n_immersion = 1.518, grid_size = 24)
        @test isfinite(matched(0.0, 0.0, -0.5))
        coarse = (lateral_range = 1.0, axial_range = 0.4, lateral_step = 0.5, axial_step = 0.2)
        psf = VectorPSF(1.4, 0.6; grid_size = 24)
        quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
        quiet() do
            @test SplinePSF(psf; coarse...).z_range == 0.0:0.2:0.4
            @test SplinePSF(PlanePSF(psf; dz = 0.2); coarse...).z_range ≈ -0.2:0.2:0.4
            @test SplinePSF(matched; coarse...).z_range == -0.4:0.2:0.4
            @test_throws r"axial_range" SplinePSF(PlanePSF(psf; dz = -1.0); coarse...)
        end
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
        for other in (make(1.0, 0.6, 1.518), make(1.4, 0.5, 1.518), make(1.4, 0.6, 1.45))
            @test_throws r"pupil was made for" ScalarPSF(1.4, 0.6, 1.518; pupil = other)
            @test_throws r"pupil was made for" ScalarPSF(
                1.4, 0.6, 1.518, M.normalize!(copy(other))
            )
            for dipole in ((), (DipoleVector(1.0, 0.0, 0.0),))
                @test_throws r"base_pupil was made for" VectorPSF(
                    1.4, 0.6, dipole...; n_coverslip = 1.518, n_immersion = 1.518,
                    base_pupil = other
                )
            end
        end
        # The same numbers in another precision are the same optics, and the index of any of
        # the three media will do for the aberration of a vector PSF.
        @test ScalarPSF(1.4, 0.6, 1.518; pupil = make(1.4f0, 0.6f0, 1.518f0)) isa ScalarPSF
        for n in (1.33, 1.52)
            @test VectorPSF(1.4, 0.6; base_pupil = make(1.4, 0.6, n)) isa VectorPSF
        end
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
        for psf in (
                VectorPSF(1.4, 0.6; grid_size = 16), ScalarPSF(1.4, 0.6, 1.518; grid_size = 16),
                GaussianPSF(0.13), AiryPSF(1.4, 0.6),
            )
            @test_throws r"does not model a fixed dipole" integrate_pixels(
                psf, camera, emitter(z_dipole)
            )
        end
    end

    @testset "A positional pupil has unit energy" begin
        pupil = PupilFunction(1.4, 0.6, 1.518, ones(ComplexF64, 16, 16))
        @test_throws r"energy is .*, not 1.*normalize!" ScalarPSF(1.4, 0.6, 1.518, pupil)
        keyword = ScalarPSF(1.4, 0.6, 1.518; pupil)
        positional = ScalarPSF(1.4, 0.6, 1.518, M.normalize!(pupil))
        @test positional(0.1, 0.2, 0.3) == keyword(0.1, 0.2, 0.3)
    end

    @testset "One source of aberration" begin
        zc = ZernikeCoefficients(6)
        zc.phase[5] = 1.0
        pupil = PupilFunction(1.4, 0.6, 1.518, ZernikeCoefficients(1); grid_size = 16)
        pupil_data = pupil.field
        @test_throws r"supply one" ScalarPSF(1.4, 0.6, 1.518; pupil, zernike_coeffs = zc)
        @test_throws r"supply one" ScalarPSF(1.4, 0.6, 1.518; pupil_data, zernike_coeffs = zc)
        @test_throws r"supply one" ScalarPSF(1.4, 0.6, 1.518; pupil, pupil_data)
        for dipole in ((), (DipoleVector(1.0, 0.0, 0.0),))
            @test_throws r"supply one" VectorPSF(
                1.4, 0.6, dipole...; n_immersion = 1.518, base_pupil = pupil, base_zernike = zc
            )
        end
    end

    @testset "A spline table reports the light it drops" begin
        scalar = ScalarPSF(1.4, 0.6, 1.518; grid_size = 48)
        z = -1.0:1.0:1.0
        narrow, wide = -1.0:0.1:1.0, -2.0:0.1:2.0
        @test_logs (:warn, r"holds [67]\d\.\d percent of the light at z=-?1.0") SplinePSF(
            scalar, narrow, narrow, z
        )
        @test_logs SplinePSF(scalar, wide, wide, z)
        # Light a vector PSF loses with depth is not light the table drops.
        vector = VectorPSF(1.49, 0.6; grid_size = 24)
        far = -4.5:0.15:4.5
        @test_logs SplinePSF(vector, far, far, 0.0:0.2:0.2)
        @test_logs (:warn, r"8\d\.\d percent") SplinePSF(vector, narrow, narrow, 0.0:0.2:0.2)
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
        density = counts ./ sum(counts) ./ pixel^2
        spline = @test_logs SplinePSF(density, centers, centers)
        shown = collect(-5:5) .* pixel
        emitter = Emitter2D(0.03, -0.02, 1000.0)
        truth = integrate_pixels(airy, shown, shown, emitter) ./ (sum(counts) / 5.0e4)
        @test worst(integrate_pixels(spline, shown, shown, emitter; sampling = 1), truth) < 0.02
    end

    @testset "Lengths are in microns" begin
        for T in (Float32, Float64)
            for λ in (600, 0.01, 6.0e-7)
                @test_throws r"in microns" AiryPSF(T(1.4), T(λ))
                @test_throws r"in microns" ScalarPSF(T(1.4), T(λ), T(1.518))
                @test_throws r"in microns" VectorPSF(T(1.4), T(λ))
                @test_throws r"in microns" PupilFunction(T(1), T(λ), T(1.5), ones(Complex{T}, 4, 4))
            end
            for σ in (130, 0.001, 1.3e-7)
                @test_throws r"in microns" GaussianPSF(T(σ))
            end
            # Both ends of each range are inside it, however they round.
            @test AiryPSF(T(1.4), T(0.1)) isa AiryPSF{T}
            @test AiryPSF(T(1.4), T(10)) isa AiryPSF{T}
            @test GaussianPSF(T(0.01)) isa GaussianPSF{T}
            @test GaussianPSF(T(10)) isa GaussianPSF{T}
        end
    end

    @testset "A rotating vector PSF keeps its precision" begin
        psf = VectorPSF(1.4f0, 0.6f0; n_medium = 1.33f0, n_coverslip = 1.52f0,
            n_immersion = 1.52f0, grid_size = 16)
        @test (@inferred psf(0.1f0, 0.0f0, 0.2f0)) isa Float32
    end
end
