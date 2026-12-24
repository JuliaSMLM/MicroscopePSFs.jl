# How images are formed from the optics, and inputs that used to be taken without a word.

# A PSF type of the user's own, which the package knows nothing about.
struct OwnDipolePSF <: MicroscopePSFs.Abstract3DPSF{Float64}
    psf::VectorPSF{Float64}
end
(p::OwnDipolePSF)(x::Real, y::Real, z::Real) = p.psf(x, y, z)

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
        # The step of a table says nothing about the optics: the points do not follow it.
        for lateral_step in (0.02, 0.05, 0.1), width in (0.1, 0.3)
            spline = SplinePSF(airy; lateral_step)
            edges = collect(0:5) .* width
            image = integrate_pixels(spline, edges, edges, Emitter2D(2.4width, 2.7width, 1.0))
            @test worst(image, fine_image(spline, edges, 2.4width, 2.7width)) < 3.0e-3
            @test M._points_per_axis(nothing, spline, width) == (width == 0.1 ? 3 : 5)
        end
        @test_logs (:warn, r"too coarse for 32 points") match_mode = :any integrate_pixels(
            airy, [0.0, 5.0], [0.0, 5.0], Emitter2D(1.0, 1.0, 1.0)
        )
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
    end

    @testset "A table reaches every depth its PSF has" begin
        psf = VectorPSF(1.4, 0.6; grid_size = 16)
        matched = VectorPSF(1.4, 0.6; n_medium = 1.518, n_coverslip = 1.518,
            n_immersion = 1.518, grid_size = 16)
        coarse = (lateral_range = 1.0, lateral_step = 0.5, axial_step = 0.2)
        cut = r"runs from z = -?0.\d to 0.\d μm, not from"
        # A range that reaches below the coverslip starts at it, and still reaches its upper end.
        for (table_of, half, samples) in (
                (psf, 0.8, 0.0:0.2:0.8), (psf, 0.5, 0.0:0.2:0.6), (psf, 0.1, 0.0:0.2:0.2),
                (PlanePSF(psf; dz = 0.2), 0.4, -0.2:0.2:0.4),
            )
            table = @test_logs (:warn, cut) match_mode = :any SplinePSF(
                table_of; coarse..., axial_range = half
            )
            @test table.z_range ≈ samples
            @test table(0.1, 0.2, half) ≈ SplinePSF(
                table_of, -1.0:0.5:1.0, -1.0:0.5:1.0, samples
            )(0.1, 0.2, half)
        end
        Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
            @test_throws r"no image below 0.4 μm" SplinePSF(
                PlanePSF(psf; dz = -0.4); coarse..., axial_range = 0.4
            )
        end
        # Nothing is cut here, so nothing is said about it.
        for (table_of, asked, samples) in (
                (PlanePSF(psf; dz = 0.4), (axial_range = 0.4,), -0.4:0.2:0.4),
                (matched, (axial_range = 0.8,), -0.8:0.2:0.8),
                (psf, (), 0.0:0.2:1.0), (PlanePSF(psf; dz = 0.2), (), -0.2:0.2:1.0),
                (PlanePSF(psf; dz = -1.5), (), 1.5:0.2:2.5), (matched, (), -1.0:0.2:1.0),
            )
            logs, table = Test.collect_test_logs(() -> SplinePSF(table_of; coarse..., asked...))
            @test !any(log -> occursin("runs from", log.message), logs)
            @test table.z_range ≈ samples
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
        @test_throws r"models a rotating dipole" integrate_pixels(
            VectorPSF(1.4, 0.6; grid_size = 16), camera, emitter(z_dipole)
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
            # Files of the first format hold less for another reason: they load normalized.
            M.HDF5.h5open(file, "r+") do f
                M.HDF5.delete_attribute(f, "io_version")
                M.HDF5.attributes(f)["io_version"] = "1.0.0"
            end
            loaded = @test_logs (:warn, r"has energy 0.64") match_mode = :any load_psf(file)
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
    end

    @testset "A rotating vector PSF keeps its precision" begin
        psf = VectorPSF(1.4f0, 0.6f0; n_medium = 1.33f0, n_coverslip = 1.52f0,
            n_immersion = 1.52f0, grid_size = 16)
        @test (@inferred psf(0.1f0, 0.0f0, 0.2f0)) isa Float32
    end
end
