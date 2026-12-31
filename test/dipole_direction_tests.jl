# Dyes with a direction: their moments, their images from the fields of a VectorPSF made without a
# dipole, and the six tables of a DipoleSplinePSF.
using Test, MicroscopePSFs, LinearAlgebra, Random, HDF5, Logging
import ForwardDiff
import SMLMData

# An emitter type of another package, with a direction or without.
struct TurnedEmitter{T} <: SMLMData.AbstractEmitter
    x::T
    y::T
    z::T
    photons::T
    direction::DipoleVector{T}
    constraint::T
end
MicroscopePSFs.dipole_moments(e::TurnedEmitter) =
    iszero(e.constraint) ? nothing : DipoleMoments(e.direction; constraint = e.constraint)

# As the manual writes it, with a constraint of another number type.
struct ManualEmitter{T} <: SMLMData.AbstractEmitter
    x::Float64
    y::Float64
    z::Float64
    photons::Float64
    direction::DipoleVector{Float64}
    constraint::T
end
MicroscopePSFs.dipole_moments(e::ManualEmitter) = DipoleMoments(e.direction; constraint = e.constraint)

# PSF types of another package that integrate their own pixels: one image for all, or one for each.
struct OwnPixelsPSF <: AbstractPSF end
struct OwnDirectionsPSF <: AbstractPSF end
MicroscopePSFs.supports_dipoles(::OwnDirectionsPSF) = true
# One that says it draws directions and has nothing that does.
struct ClaimedPSF <: AbstractPSF end
MicroscopePSFs.supports_dipoles(::ClaimedPSF) = true
(::ClaimedPSF)(x::Real, y::Real) = GaussianPSF(0.13)(x, y)
struct FlatEmitter <: SMLMData.AbstractEmitter
    x::Float64
    y::Float64
    photons::Float64
end
MicroscopePSFs.dipole_moments(::FlatEmitter) = DipoleMoments(DipoleVector(1.0, 0.0, 1.0))
function MicroscopePSFs.integrate_pixels!(result::AbstractMatrix{T}, ::Union{OwnPixelsPSF,OwnDirectionsPSF},
        x::AbstractVector, y::AbstractVector, e::SMLMData.AbstractEmitter; threaded = true, sampling = 2) where {T<:Real}
    return result .= integrate_pixels(GaussianPSF(0.13), x, y, Emitter2D(e.x, e.y, e.photons); sampling)
end

@testset "Dyes with a direction" verbose = true begin
    M = MicroscopePSFs
    six(m) = (m.xx, m.yy, m.zz, m.xy, m.xz, m.yz)
    directions(n, seed = 1) = (r = MersenneTwister(seed); [DipoleVector(randn(r, 3)...) for _ in 1:n])
    camera = IdealCamera(20, 20, 0.1)
    apart(a, b) = maximum(abs, a - b) / maximum(abs, b)    # of the brightest pixel
    quiet(f) = with_logger(f, NullLogger())
    at_point(psf, e, x, y, z) = M._intensity(psf, x, y, z, M._dye_weights(psf, dipole_moments(e))...)
    # The light a fixed dye sends into the pupil over that of a dye that turns freely, from the energy
    # of pupils that are not normalized.
    function light(psf, dipole)
        N, zernike = size(first(psf.vector_pupils).Ex.field, 1), psf.zernike_coeffs
        base = isnothing(zernike) ? nothing : PupilFunction(psf.nₐ, psf.λ, psf.n_medium, zernike; grid_size = N)
        energy(d) = M._vector_pupil_energy(M.fill_vector_pupils!(M.VectorPupilFunction(psf.nₐ, psf.λ,
            psf.n_medium, psf.n_coverslip, psf.n_immersion, N), d, base; normalize = false))
        return 3 * energy(dipole) / sum(energy, (DipoleVector(1, 0, 0), DipoleVector(0, 1, 0), DipoleVector(0, 0, 1)))
    end

    @testset "Moments" begin
        for p in directions(20), g in (0, 0.3, 1)
            m = DipoleMoments(p; constraint = g)
            v = [p.px, p.py, p.pz]
            @test Symmetric([m.xx m.xy m.xz; m.xy m.yy m.yz; m.xz m.yz m.zz]) ≈ g * v * v' + (1 - g) / 3 * I
            @test m.xx + m.yy + m.zz ≈ 1
            @test DipoleMoments(six(m)...) == m
            @test all(isapprox.(six(DipoleMoments(DipoleVector(-p.px, -p.py, -p.pz); constraint = g)), six(m)))
        end
        # A direction rounded to single or half precision has moments in double, of trace 1.
        for T in (Float16, Float32), p in directions(5)
            m = DipoleMoments(DipoleVector{T}(p.px, p.py, p.pz); constraint = T(0.5))
            @test m isa DipoleMoments{Float64} && m.xx + m.yy + m.zz ≈ 1
            @test DipoleMoments(T.(six(m))...) isa DipoleMoments{T}
        end
        @test DipoleMoments(DipoleVector{Int}(0, 0, 1)) isa DipoleMoments{Float64}
        @test DipoleMoments(1, 0, 0, 0, 0, 0) == DipoleMoments(DipoleVector(1.0, 0.0, 0.0))
        @test DipoleMoments(0.5, 0.5, 0.0, 0.0, 0.0, 0.0).zz == 0
        for g in (-0.01, 1.01, NaN)
            @test_throws r"constraint=" DipoleMoments(DipoleVector(1.0, 0.0, 0.0); constraint = g)
        end
        @test_throws r"must be nonzero" DipoleMoments(DipoleVector(0.0, 0.0, 0.0))
        # A trace that is not 1, a negative square, too large a product of two axes, or of all three.
        for wrong in ((0.5, 0.5, 0.5, 0, 0, 0), (1.2, -0.2, 0, 0, 0, 0), (0.5, 0.5, 0, 0.6, 0, 0),
                (0.5, 0, 0.5, 0, -0.6, 0), (0, 0.5, 0.5, 0, 0, 0.6), (1 / 3, 1 / 3, 1 / 3, -0.3, -0.3, -0.3),
                (NaN, 0.5, 0.5, 0, 0, 0))
            @test_throws r"not the second moments" DipoleMoments(wrong...)
        end
        # A long average in single precision has a trace that is off by more than one rounding.
        total = zeros(Float32, 6)
        for p in directions(20000, 23)
            total .+= Float32.(six(DipoleMoments(p)))
        end
        average = DipoleMoments((total ./ 20000)...)
        @test average isa DipoleMoments{Float32}
        @test average.xx ≈ 1 / 3 atol = 0.01
    end

    @testset "Emitters" begin
        p = DipoleVector(1.0, 0.0, 1.0)
        # The call with five positions is that of 0.5.8, a fixed dipole; the constraint is a keyword only.
        fixed = DipoleEmitter3D(1.0, 2.0, 0.1, 500.0, p)
        @test fixed.constraint == 1 && fixed.dipole == p && fixed.photons == 500
        @test DipoleEmitter3D(1.0, 2.0, 0.1, 500.0, 1.0, 0.0, 1.0).constraint == 1
        @test_throws MethodError DipoleEmitter3D(1.0, 2.0, 0.1, 500.0, p, 0.5)
        @test DipoleEmitter3D(1.0, 2.0, 0.1, 500.0, 1.0, 0.0, 1.0; constraint = 0.4).constraint == 0.4
        @test DipoleEmitter3D(1.0f0, 2.0f0, 0.1f0, 5.0f0, DipoleVector(1.0f0, 0.0f0, 0.0f0)) isa DipoleEmitter3D{Float32}
        @test DipoleEmitter3D{Float32}(1, 2, 0, 5, p; constraint = 0.5).constraint === 0.5f0
        @test_throws r"cannot be represented" DipoleEmitter3D{Int}(1, 2, 0, 5, DipoleVector(1, 0, 0); constraint = 0.5)
        @test_throws r"constraint=2" DipoleEmitter3D(1.0, 2.0, 0.1, 500.0, p; constraint = 2)
        @test dipole_moments(fixed) == DipoleMoments(p)
        @test dipole_moments(DipoleEmitter3D(1.0, 2.0, 0.1, 5.0, p; constraint = 0.4)) == DipoleMoments(p; constraint = 0.4)
        @test isnothing(dipole_moments(Emitter3D(1.0, 2.0, 0.1, 500.0)))
        @test isnothing(dipole_moments(Emitter2D(1.0, 2.0, 500.0)))
    end

    free = VectorPSF(1.4, 0.6)
    X = range(-2.0, 2.0; step = 0.05)
    depths = range(0.0, 0.5; step = 0.05)
    tables = quiet(() -> DipoleSplinePSF(free, X, X, depths))

    @testset "Which PSFs draw a direction" begin
        fixed = VectorPSF(1.2, 0.6, DipoleVector(1.0, 0.0, 0.0); grid_size = 16)
        turning = VectorPSF(1.2, 0.6; grid_size = 16)
        for psf in (turning, PlanePSF(turning; dz = 0.1), AnalyzerPSF(turning; component = 1),
                FourPiPSF(turning, turning), AnalyzerPSF(FourPiPSF(turning, turning); component = 2),
                tables, quiet(() -> PlanePSF(tables; dz = 0.1)))
            @test supports_dipoles(psf)
        end
        table = SplinePSF(turning, -1.0:0.1:1.0, -1.0:0.1:1.0, 0.0:0.1:0.3)
        for psf in (fixed, PlanePSF(fixed; dz = 0.1), table, PlanePSF(table; dz = 0.1), GaussianPSF(0.13),
                AiryPSF(1.4, 0.6), ScalarPSF(1.2, 0.6, 1.33; grid_size = 16))
            @test !supports_dipoles(psf)
            @test_throws r"does not hold the fields|holds images" DipoleSplinePSF(psf, -1.0:0.1:1.0, -1.0:0.1:1.0, 0.0:0.1:0.3)
            @test_throws r"does not hold the fields|holds images" DipoleSplinePSF(psf)
        end
        @test_throws r"holds images" DipoleSplinePSF(tables, X, X, depths)
        # An emitter with a direction is never drawn as a dye that turns freely without a word.
        e = TurnedEmitter(0.5, 0.5, 0.1, 100.0, DipoleVector(1.0, 0.0, 0.0), 1.0)
        small = IdealCamera(10, 10, 0.1)
        for psf in (table, PlanePSF(table; dz = 0.1), GaussianPSF(0.13), ScalarPSF(1.2, 0.6, 1.33; grid_size = 16))
            @test_throws r"one image for every dye" integrate_pixels(psf, small, e)
            @test_throws r"one image for every dye" integrate_pixels(psf, small, [e])
            @test_logs (:warn, r"does not say which dipole") integrate_pixels(
                psf, small, DipoleEmitter3D(0.5, 0.5, 0.1, 100.0, e.direction))
            unturned = TurnedEmitter(0.5, 0.5, 0.1, 100.0, e.direction, 0.0)
            @test integrate_pixels(psf, small, unturned) == integrate_pixels(psf, small, Emitter3D(0.5, 0.5, 0.1, 100.0))
        end
        @test integrate_pixels(fixed, small, e) == integrate_pixels(fixed, small, Emitter3D(0.5, 0.5, 0.1, 100.0))
        @test_throws r"not the PSF's" integrate_pixels(fixed, small, TurnedEmitter(0.5, 0.5, 0.1, 100.0, e.direction, 0.5))
        @test_throws r"not the PSF's" integrate_pixels(
            fixed, small, TurnedEmitter(0.5, 0.5, 0.1, 100.0, DipoleVector(0.0, 1.0, 0.0), 1.0))
        # In every precision the dipole of the PSF is its own, and one 1.04e-3 rad from it is not.
        for T in (Float16, Float32, Float64)
            own = DipoleEmitter3D{T}(0.5, 0.5, 0.12, 100, DipoleVector(1.0, 2.0, 3.0))
            alone = VectorPSF(1.2, 0.6, own.dipole; grid_size = 16)
            @test integrate_pixels(alone, small, own) ≈ integrate_pixels(alone, small, Emitter3D{T}(0.5, 0.5, 0.12, 100))
        end
        for T in (Float32, Float64), (sine, right) in ((0.00096, true), (0.00104, false))
            near = DipoleEmitter3D(T(0.5), T(0.5), T(0.1), T(100), T(1), T(sine), T(0))
            right ? (@test sum(integrate_pixels(fixed, small, near)) > 0) :
                @test_throws r"not the PSF's" integrate_pixels(fixed, small, near)
        end
    end

    @testset "A direction is never dropped" begin
        d = DipoleVector(1.0, 0.0, 1.0)
        dye(x, g) = ManualEmitter(x, 0.5, 0.1, 100.0, d, g)
        small = IdealCamera(10, 10, 0.1)
        # Also by a PSF type with its own pixels, and where the emitter is out of reach of the camera.
        for x in (0.5, 5.0), list in (identity, e -> [e])
            @test_throws r"one image for every dye" integrate_pixels(OwnPixelsPSF(), small, list(dye(x, 1.0)))
            @test_throws r"one image for every dye" integrate_pixels(GaussianPSF(0.13), small, list(dye(x, 1.0)); support = 0.3)
            @test integrate_pixels(OwnDirectionsPSF(), small, list(dye(x, 1.0))) ==
                integrate_pixels(OwnPixelsPSF(), small, list(Emitter3D(x, 0.5, 0.1, 100.0)))
            # Moments of a dye that turns freely are no direction.
            @test @test_logs(integrate_pixels(GaussianPSF(0.13), small, list(dye(x, 0.0)))) ==
                integrate_pixels(GaussianPSF(0.13), small, list(Emitter3D(x, 0.5, 0.1, 100.0)))
        end
        @test_logs (:warn, r"does not say which dipole") integrate_pixels(OwnPixelsPSF(), small, DipoleEmitter3D(0.5, 0.5, 0.1, 100.0, d))
        # A type that claims to draw directions and has no pixels of its own would draw them all alike.
        @test_throws r"ClaimedPSF, and it has no integrate_pixels!" integrate_pixels(ClaimedPSF(), small, dye(0.5, 1.0))
        @test integrate_pixels(ClaimedPSF(), small, dye(0.5, 0.0)) == integrate_pixels(ClaimedPSF(), small, Emitter2D(0.5, 0.5, 100.0))
        for psf in (free, tables)
            @test_throws r"requires.* z-coordinate" integrate_pixels(psf, small, FlatEmitter(0.5, 0.5, 100.0))
        end
        @test_logs integrate_pixels(GaussianPSF(0.13), small, DipoleEmitter3D(0.5, 0.5, 0.1, 100.0, d; constraint = 0))
        # An emitter type of another package has the image of the DipoleEmitter3D of the same direction.
        for psf in (free, tables, quiet(() -> PlanePSF(tables; dz = 0.05))), g in (0.3, 1.0)
            right = integrate_pixels(psf, small, DipoleEmitter3D(0.5, 0.5, 0.1, 100.0, d; constraint = g))
            @test integrate_pixels(psf, small, dye(0.5, g)) ≈ right
            @test integrate_pixels(psf, small, TurnedEmitter(0.5, 0.5, 0.1, 100.0, d, g)) ≈ right
            plain = Emitter3D(0.4, 0.6, 0.1, 100.0)
            @test integrate_pixels(psf, small, [plain, dye(0.5, g)]) ≈ right + integrate_pixels(psf, small, plain)
            @test apart(integrate_pixels(psf, small, Emitter3D(0.5, 0.5, 0.1, 100.0)), right) > 0.05
        end
    end

    @testset "Images from the fields" begin
        aberration = ZernikeCoefficients(15)
        aberration.phase[6] = 0.5; aberration.phase[8] = -0.4; aberration.mag[4] = 0.1
        for keywords in ((; grid_size = 64), (; n_medium = 1.518, n_coverslip = 1.518, n_immersion = 1.518, grid_size = 64),
                (; base_zernike = aberration, z_stage = 0.2, grid_size = 64))
            psf = VectorPSF(1.4, 0.6; keywords...)
            for (p, z) in zip(directions(4), (0.0, 0.1, 0.3, -0.01))
                e = DipoleEmitter3D(1.03, 0.98, z, 1000.0, p)
                own = VectorPSF(1.4, 0.6, p; keywords...)
                image = integrate_pixels(psf, camera, e)
                # The dye of the PSF's own calculation, and its share of the light.
                @test apart(image, light(psf, p) * integrate_pixels(own, camera, e)) < 1.0e-12
                @test integrate_pixels(psf, camera, e; support = 0.4)[8:12, 8:12] ≈ image[8:12, 8:12]
                # Between fixed and free the image goes along a straight line.
                wobble(g) = integrate_pixels(psf, camera, DipoleEmitter3D(1.03, 0.98, z, 1000.0, p; constraint = g))
                turning = integrate_pixels(psf, camera, Emitter3D(1.03, 0.98, z, 1000.0))
                @test apart(wobble(0), turning) < 1.0e-14
                @test apart(wobble(0.6), 0.6 * image + 0.4 * turning) < 1.0e-13
                # At single points too.
                @test at_point(psf, e, 0.1, -0.05, z) ≈ light(psf, p) * own(0.1, -0.05, z)
            end
        end
        @test 1.1 < light(free, DipoleVector(0, 0, 1)) < 1.25
        @test 0.85 < light(free, DipoleVector(1, 0, 0)) < 0.95
    end

    @testset "Through a plane, an analyzer and a 4Pi pair" begin
        optics = (; n_medium = 1.33, n_coverslip = 1.33, n_immersion = 1.33, grid_size = 32)
        turning = VectorPSF(1.2, 0.68; optics...)
        near = VectorPSF(1.4, 0.6; grid_size = 64)    # with light past the critical angle
        for p in directions(3, 5)
            own, mirrored = (VectorPSF(1.2, 0.68, q; optics...) for q in (p, DipoleVector(p.px, p.py, -p.pz)))
            own_near = VectorPSF(1.4, 0.6, p; grid_size = 64)
            e = DipoleEmitter3D(1.0, 1.02, 0.1, 1000.0, p)
            for (psf, alone, share) in (
                    (AnalyzerPSF(turning; component = 1), AnalyzerPSF(own; component = 1), light(turning, p)),
                    (PlanePSF(near; dz = 0.3), PlanePSF(own_near; dz = 0.3), light(near, p)),
                    (FourPiPSF(turning, turning; phase = 0.7), FourPiPSF(own, mirrored; phase = 0.7), light(turning, p)),
                    (AnalyzerPSF(PlanePSF(turning; dz = -0.2); component = 2),
                        AnalyzerPSF(PlanePSF(own; dz = -0.2); component = 2), light(turning, p)),
                )
                right = share * integrate_pixels(alone, camera, e)
                @test apart(integrate_pixels(psf, camera, e), right) < 1.0e-12
                made = quiet(() -> DipoleSplinePSF(psf, X, X, range(-0.1, 0.3; step = 0.025)))
                @test apart(integrate_pixels(made, camera, e), right) < 2.0e-3
            end
        end
    end

    @testset "Images from the tables" begin
        one = quiet(() -> SplinePSF(free, X, X, depths))
        worst = worst_end = worst_free = 0.0
        rng = MersenneTwister(3)
        for (p, z) in zip(directions(15, 7), range(-0.015, 0.49; length = 15))
            x, y = 1.0 + 0.1rand(rng), 0.95 + 0.1rand(rng)
            e, plain = DipoleEmitter3D(x, y, z, 1000.0, p), Emitter3D(x, y, z, 1000.0)
            image = integrate_pixels(tables, camera, e)
            error = apart(image, integrate_pixels(free, camera, e))
            z < 0.42 ? (worst = max(worst, error)) : (worst_end = max(worst_end, error))
            today = integrate_pixels(one, camera, plain)
            worst_free = max(worst_free, apart(integrate_pixels(tables, camera, plain), today))
            @test apart(integrate_pixels(tables, camera, DipoleEmitter3D(x, y, z, 1000.0, p; constraint = 0)), today) < 1.0e-13
            @test all(>=(0), image)
            # The same light as one table for this direction, in every way to ask for it.
            single = SplinePSF(tables, p)
            @test apart(integrate_pixels(single, camera, plain), image) < 1.0e-13
            @test at_point(tables, e, 0.13, -0.21, z) ≈ single(0.13, -0.21, z)
            @test apart(integrate_pixels(tables, camera, e; sampling = 1), integrate_pixels(single, camera, plain; sampling = 1)) < 1.0e-13
            @test apart(integrate_pixels(tables, camera, e; support = 0.5), integrate_pixels(single, camera, plain; support = 0.5)) < 1.0e-13
        end
        # Within 1.5 steps of its last plane a spline is less exact, for one table as for six.
        @test worst < 3.0e-3
        @test worst_end < 1.0e-2
        @test worst_free < 1.0e-13
        @test tables(0.1, 0.2, 0.3) ≈ one(0.1, 0.2, 0.3) rtol = 1.0e-13
        @test SplinePSF(tables, DipoleVector(1.0, 2.0, 3.0); constraint = 0).original_grid ≈ one.original_grid
        @test SplinePSF(tables, -1.0:0.1:1.0, -1.0:0.1:1.0, 0.0:0.1:0.3)(0.1, 0.2, 0.2) ≈ one(0.1, 0.2, 0.2) rtol = 1.0e-3
        # Moments of any motion: the mean image of the directions a dye passes through.
        passed = directions(5, 11)
        mean_moments = DipoleMoments(ntuple(k -> sum(six(DipoleMoments(p))[k] for p in passed) / 5, 6)...)
        mean_image = sum(integrate_pixels(tables, camera, DipoleEmitter3D(1.0, 1.0, 0.2, 200.0, p)) for p in passed)
        @test integrate_pixels(SplinePSF(tables, mean_moments), camera, Emitter3D(1.0, 1.0, 0.2, 1000.0)) ≈ mean_image
        # Many emitters, each with its own image, of a type of another package.
        many = [TurnedEmitter(0.5 + 0.1i, 1.0, 0.03i, 100.0i, p, 0.1 * (i - 1)) for (i, p) in enumerate(directions(8, 13))]
        @test integrate_pixels(tables, camera, many) ≈ sum(integrate_pixels(tables, camera, e) for e in many)
        @test integrate_pixels(tables, camera, many[1:1]) == integrate_pixels(tables, camera, [Emitter3D(0.6, 1.0, 0.03, 100.0)])
        @inferred integrate_pixels(tables, camera, many)
        @inferred integrate_pixels(free, camera, many[1])
        single_precision = DipoleEmitter3D(1.0f0, 1.0f0, 0.2f0, 1000.0f0, DipoleVector(1.0f0, 0.0f0, 1.0f0))
        @test eltype(integrate_pixels(tables, camera, single_precision)) == Float32
        @test integrate_pixels(tables, camera, single_precision) ≈
            integrate_pixels(tables, camera, DipoleEmitter3D(1.0, 1.0, 0.2, 1000.0, DipoleVector(1.0, 0.0, 1.0))) rtol = 1.0e-5
    end

    @testset "The ends of the tables, and the coverslip" begin
        p = DipoleVector(1.0, 0.0, 1.0)
        # As a SplinePSF of the same ranges: planes below the coverslip, and dark deeper than λ/30.
        one = quiet(() -> SplinePSF(free, X, X, depths))
        @test (tables.z_min, tables.z_max, tables.coverslip) == (one.z_min, one.z_max, one.coverslip)
        @test tables.z_range == one.z_range && first(tables.z_range) < 0
        below = @test_logs (:warn, r"outside DipoleSplinePSF z range") integrate_pixels(
            tables, camera, DipoleEmitter3D(1.0, 1.0, -0.05, 1000.0, p))
        @test all(iszero, below)
        @test all(iszero, quiet(() -> integrate_pixels(tables, camera, DipoleEmitter3D(1.0, 1.0, 0.6, 1000.0, p))))
        @test tables(2.1, 0.0, 0.1) == tables(0.0, -2.1, 0.1) == tables(0.0, 0.0, 0.6) == 0
        @test isnan(tables(NaN, 0.0, 0.1)) && isnan(tables(0.0, 0.0, Inf))
        @test !iszero(tables(2.0, 2.0, 0.5))
        @test all(isnan, integrate_pixels(tables, camera, DipoleEmitter3D(NaN, 1.0, 0.1, 1000.0, p)))
        @test_throws r"requires an emitter with a z-coordinate" integrate_pixels(tables, camera, Emitter2D(1.0, 1.0, 100.0))
        # A plane shifts the tables, and warns once, when it is made.
        plane = @test_logs (:warn, r"another emitter depth") PlanePSF(tables; dz = 0.1)
        for constraint in (0, 0.5, 1)
            a, b = (DipoleEmitter3D(1.0, 1.0, z, 1000.0, p; constraint) for z in (0.1, 0.2))
            @test @test_logs(integrate_pixels(plane, camera, a)) ≈ integrate_pixels(tables, camera, b)
        end
        @test @test_logs(integrate_pixels(plane, camera, Emitter3D(1.0, 1.0, 0.1, 1.0))) ≈
            integrate_pixels(tables, camera, Emitter3D(1.0, 1.0, 0.2, 1.0))
        # A plane of an ordinary table is not made anew for every emitter.
        shifted = quiet(() -> PlanePSF(one; dz = 0.1))
        @test @test_logs(integrate_pixels(shifted, camera, [Emitter3D(1.0, 1.0, 0.1, 1.0) for _ in 1:2])) ≈
            2 * integrate_pixels(one, camera, Emitter3D(1.0, 1.0, 0.2, 1.0))
        for order in (0, 1)
            coarse = quiet(() -> DipoleSplinePSF(free, X, X, depths; order))
            e = DipoleEmitter3D(1.0, 1.0, 0.1, 1000.0, p)
            @test integrate_pixels(coarse, camera, e) ≈
                integrate_pixels(SplinePSF(coarse, p), camera, Emitter3D(1.0, 1.0, 0.1, 1000.0))
            @test apart(integrate_pixels(coarse, camera, e), integrate_pixels(free, camera, e)) < 0.1
        end
        @test_throws r"order 2 not supported" DipoleSplinePSF(free, X, X, depths; order = 2)
        # Samples far apart make a spline that dips below zero. The dips are cut from the mixture, in pixels, at
        # points and from pixel centers, and not from the products alone.
        sparse = quiet(() -> DipoleSplinePSF(free, -2.0:0.2:2.0, -2.0:0.2:2.0, 0.0:0.1:0.5))
        e = DipoleEmitter3D(1.0, 1.0, 0.0, 1000.0, DipoleVector(1.0, 0.0, 0.0))
        weights = M._mixing(dipole_moments(e))
        uncut(x, y) = sum(weights[n] * sparse.spline(y, x, 0.0, n) for n in 1:6)
        points = -1.0:0.04:1.0
        lowest = argmin(((x, y),) -> uncut(x, y), Iterators.product(points, points))
        @test uncut(lowest...) < -1.0e-3
        @test at_point(sparse, e, lowest..., 0.0) == 0
        tiny = IdealCamera(100, 100, 0.02)
        for sampling in (nothing, 1)
            image = integrate_pixels(sparse, tiny, e; sampling)
            @test minimum(image) == 0 && count(iszero, image) > 10
        end
        # A narrow table says what it loses, for the planes it images, as a SplinePSF does.
        @test_logs (:warn, r"holds .* percent of the light") DipoleSplinePSF(free, -0.3:0.05:0.3, -0.3:0.05:0.3, 0.0:0.1:0.3)
        # Its default planes are as close as those of the tables it is made from.
        fine = quiet(() -> DipoleSplinePSF(free, -1.0:0.1:1.0, -1.0:0.1:1.0, 0.0:0.02:0.4))
        @test step(quiet(() -> SplinePSF(fine; axial_range = 0.4)).z_range) ≈ 0.02
        # At an end of the tables the derivative is that from inside.
        for (u, inside) in ((tables.x_max, -1), (tables.x_min, 1))
            slope = ForwardDiff.derivative(x -> tables(x, 0.1, 0.2), u)
            @test !iszero(slope)
            @test slope ≈ ForwardDiff.derivative(x -> tables(x, 0.1, 0.2), u + inside * 1.0e-9) rtol = 1.0e-4
        end
        @test !iszero(ForwardDiff.derivative(z -> tables(0.1, 0.1, z), tables.z_max))
        @test_throws r"no field" amplitude(tables, 0.0, 0.0, 0.1)
        @test_throws r"no field" integrate_pixels_amplitude(tables, camera, Emitter3D(1.0, 1.0, 0.1, 1.0))
        # The ranges of the keywords are those of a SplinePSF.
        small = VectorPSF(1.2, 0.6; n_medium = 1.33, grid_size = 32)
        made, single = quiet(() -> (DipoleSplinePSF(small; lateral_step = 0.1), SplinePSF(small; lateral_step = 0.1)))
        @test (made.x_range, made.y_range, made.z_range) == (single.x_range, single.y_range, single.z_range)
        @test occursin("6 tables of 41×41×21", sprint(show, made))
        # One table from a plane of the six is dark where the one from the six is.
        ranges = (-1.0:0.1:1.0, -1.0:0.1:1.0)
        for z in (0.0:0.05:0.8, 0.05:0.05:0.8, -0.1:0.05:0.4)
            a = quiet(() -> SplinePSF(tables, ranges..., z))
            for (dz, b) in ((0.0, quiet(() -> SplinePSF(PlanePSF(tables; dz = 0.0), ranges..., z))),
                    (0.0, quiet(() -> SplinePSF(one, ranges..., z))))
                @test (a.z_min, a.z_max, a.coverslip) == (b.z_min, b.z_max, b.coverslip)
                @test all(a(0.1, 0.05, u) ≈ b(0.1, 0.05, u) for u in -0.03:0.01:0.8)
            end
            @test a(0.0, 0.0, 0.52) == 0 && a.z_max <= 0.5 + 1.0e-9
        end
        moved = quiet(() -> SplinePSF(PlanePSF(tables; dz = 0.1), ranges..., 0.0:0.05:0.8))
        @test moved(0.1, 0.0, 0.2) ≈ tables(0.1, 0.0, 0.3) rtol = 5.0e-3
        @test moved(0.0, 0.0, 0.42) == 0
        @test SplinePSF(tables, ranges...)(0.1, 0.2) ≈ SplinePSF(one, ranges...)(0.1, 0.2)
        # Pixel centers take the coefficients in reach, not a plane of the whole table.
        wide = DipoleSplinePSF(small, -4.0:0.1:4.0, -4.0:0.1:4.0, 0.0:0.1:0.3)
        dye, few = DipoleEmitter3D(0.4, 0.4, 0.1, 1.0, p), IdealCamera(8, 8, 0.1)
        bytes() = @allocated integrate_pixels(wide, few, dye; sampling = 1)
        bytes()
        @test bytes() < sizeof(Float64) * 81^2
        @test_throws ArgumentError dipole_fields(tables, 0.0, 0.0, 0.1)
        @test_throws ArgumentError FourPiPSF(tables, tables)
    end

    @testset "From six stacks" begin
        source = VectorPSF(1.2, 0.6; n_medium = 1.33, grid_size = 32)
        x, y, z = -1.0:0.1:1.0, -1.2:0.1:1.2, 0.0:0.1:0.4
        made = quiet(() -> DipoleSplinePSF(source, x, y, z))
        stacks = M._samples(made)
        @test size(stacks) == (25, 21, 5, 6)
        again = @test_logs DipoleSplinePSF(stacks, x, y, z)
        e = DipoleEmitter3D(1.0, 1.1, 0.23, 1000.0, DipoleVector(1.0, -1.0, 0.7); constraint = 0.9)
        @test integrate_pixels(again, camera, e) ≈ integrate_pixels(made, camera, e)
        # A blur of the image, here with the next samples along x, blurs the image of every direction.
        blurred = copy(stacks)
        blurred[:, 2:(end - 1), :, :] .= (stacks[:, 1:(end - 2), :, :] .+ 2 .* stacks[:, 2:(end - 1), :, :] .+ stacks[:, 3:end, :, :]) ./ 4
        smooth, sharp = (SplinePSF(DipoleSplinePSF(s, x, y, z; order = 1), dipole_moments(e)) for s in (blurred, stacks))
        @test smooth(0.2, 0.1, 0.2) ≈ (sharp(0.1, 0.1, 0.2) + 2 * sharp(0.2, 0.1, 0.2) + sharp(0.3, 0.1, 0.2)) / 4
        @test_throws r"\[y, x, z, product\]" DipoleSplinePSF(stacks, y, x, z)
        @test_throws DimensionMismatch DipoleSplinePSF(stacks[:, :, :, 1:3], x, y, z)
        # The products of a symmetric matrix by rows, or the pairs first, are not in this order.
        for order in ((1, 4, 5, 2, 6, 3), (4, 5, 6, 1, 2, 3))
            @test_throws r"not products of the fields" DipoleSplinePSF(stacks[:, :, :, collect(order)], x, y, z)
        end
        # Three products that fit in pairs and not together: along (1, 1, 1) the intensity would be negative.
        three = zeros(size(stacks)); three[:, :, :, 1:3] .= 1 / 3; three[:, :, :, 4:6] .= -0.3
        @test_throws r"not products of the fields" DipoleSplinePSF(three, x, y, z)
        # Two negative squares give a determinant of the right sign.
        negative = zeros(size(stacks)); negative[:, :, :, 1:3] .= 1 / 3; negative[2, 3, 4, 2:3] .= -0.3
        @test_throws r"not products of the fields" DipoleSplinePSF(negative, x, y, z)
        # Each product of two axes alone can be too large for them.
        for n in 4:6
            large = zeros(size(stacks)); large[:, :, :, 1:3] .= 1 / 3; large[4, 5, 3, n] = 0.4
            @test_throws r"not products of the fields" DipoleSplinePSF(large, x, y, z)
            large[4, 5, 3, n] = 0.3
            @test @test_logs(DipoleSplinePSF(large ./ 4, x, y, z)) isa DipoleSplinePSF
        end
        broken = copy(stacks); broken[3, 3, 3, 2] = NaN
        @test_throws r"not finite" DipoleSplinePSF(broken, x, y, z)
        @test_logs (:warn, r"density per μm²") DipoleSplinePSF(100 .* stacks, x, y, z)
    end

    @testset "Files" begin
        mktempdir() do dir
            e = DipoleEmitter3D(1.0, 1.02, 0.21, 1000.0, DipoleVector(1.0, 0.3, -1.0); constraint = 0.8)
            coarse = quiet(() -> DipoleSplinePSF(free, -1.0:0.1:1.0, -1.0:0.1:1.0, depths; order = 1))
            for psf in (tables, coarse)
                loaded = load_psf(save_psf(joinpath(dir, "six.h5"), psf))
                @test loaded isa DipoleSplinePSF
                for name in (:x_range, :y_range, :z_range, :x_min, :x_max, :y_min, :y_max, :z_min, :z_max, :interp_order, :coverslip)
                    @test getfield(loaded, name) == getfield(psf, name)
                end
                @test integrate_pixels(loaded, camera, e) ≈ integrate_pixels(psf, camera, e) rtol = 1.0e-13
            end
            h5open(joinpath(dir, "six.h5")) do file
                @test sort(keys(file["data"])) == ["xx", "xy", "xz", "yy", "yz", "zz"]
            end
            damaged = save_psf(joinpath(dir, "damaged.h5"), coarse)
            h5open(file -> (file["data/xy"][4, 4, 4] = NaN), damaged, "r+")
            @test_throws r"not finite" load_psf(damaged)
            channels = MultiChannelPSF(; channels = [coarse, coarse])
            loaded = load_psf(save_psf(joinpath(dir, "two.h5"), channels))
            @test loaded.channels[2](0.1, 0.2, 0.3) ≈ coarse(0.1, 0.2, 0.3)
        end
        # A file of 0.5.6 holds the field of the dye along z reversed, which mirrors every tilted dye.
        file = joinpath(@__DIR__, "fixtures", "vector-v056-rotating.h5")
        old = load_psf(file)
        now = VectorPSF(1.2, 0.68; n_medium = 1.33, n_coverslip = 1.33, n_immersion = 1.33, grid_size = 16,
            base_zernike = ZernikeCoefficients(6))
        stored = h5open(f -> M._io_load_complex_array(f["data/pupil_3/pupil_ex"], "field"), file)
        @test stored ≈ -now.vector_pupils[3].Ex.field
        for p in directions(3, 17)
            e = DipoleEmitter3D(1.0, 1.0, 0.1, 1000.0, p)
            @test integrate_pixels(old, camera, e) ≈ integrate_pixels(now, camera, e)
        end
        # An arm from such a file interferes with one made here as two made here do.
        @test FourPiPSF(old, now; phase = 0.3)(0.1, 0.05, 0.1) ≈ FourPiPSF(now, now; phase = 0.3)(0.1, 0.05, 0.1)
        # A file of this version keeps its fields, for any aberration and aperture.
        aberration = ZernikeCoefficients(10); aberration.phase[5:8] .= 2.0; aberration.mag[2:3] .= 0.3
        same(a, b) = all(a.vector_pupils[k].Ex.field == b.vector_pupils[k].Ex.field &&
            a.vector_pupils[k].Ey.field == b.vector_pupils[k].Ey.field for k in 1:3)
        mktempdir() do dir
            # Only a file of an earlier version is repaired, which may be one of 0.5.6 loaded and saved again.
            function saved(psf, version = nothing)
                file = save_psf(joinpath(dir, "free.h5"), psf)
                isnothing(version) || h5open(file, "r+") do f
                    HDF5.delete_attribute(f, "io_version")
                    isempty(version) || (attributes(f)["io_version"] = version)
                end
                return load_psf(file)
            end
            for (na, n) in ((1.4, 1.33), (1.49, 1.33), (0.8, 1.33), (1.33, 1.33), (1.45, 1.518))
                psf = VectorPSF(na, 0.6; n_medium = n, base_zernike = aberration, grid_size = 32)
                @test same(saved(psf), psf) && same(saved(psf, "1.1.0"), psf)
                reversed = deepcopy(psf)
                reversed.vector_pupils[3].Ex.field .*= -1
                reversed.vector_pupils[3].Ey.field .*= -1
                @test same(saved(reversed), reversed)
                @test same(saved(reversed, "1.1.0"), psf) && same(saved(reversed, "1.0.0"), psf) && same(saved(reversed, ""), psf)
                @test same(saved(PlanePSF(reversed; dz = 0.1), "1.1.0").psf, psf)
                # Fields mirrored along x are those of no version, and stay.
                mirrored = deepcopy(psf)
                for v in mirrored.vector_pupils, field in (v.Ex.field, v.Ey.field)
                    reverse!(field; dims = 2)
                end
                @test same(saved(mirrored, "1.1.0"), mirrored)
            end
            # Pupils that pass only light past the critical angle, or along one axis, tell the sign too.
            for N in (16, 17, 24, 48, 64), na in (1.2, 1.49), open in (
                    (i, j) -> na < 1.33 || 1.33 < na * hypot(i, j) <= na, (i, j) -> abs(i) < 1.0e-9 || N == 16, (i, j) -> abs(j) < 1.0e-9 || N == 16)
                u = range(-1, 1; length = N)
                base = PupilFunction(na, 0.6, 1.33, ComplexF64[open(i, j) * cis(3i * j) for j in u, i in u])
                iszero(base.field) && continue
                psf = VectorPSF(na, 0.6; base_pupil = base)
                reversed = deepcopy(psf)
                reversed.vector_pupils[3].Ex.field .*= -1
                reversed.vector_pupils[3].Ey.field .*= -1
                M._face_along_z!(reversed.vector_pupils)
                @test same(reversed, psf)
                M._face_along_z!(reversed.vector_pupils)
                @test same(reversed, psf)
            end
        end
    end

    @testset "Derivatives" begin
        weights = [sin(i + 2j) for i in 1:20, j in 1:20]
        near = VectorPSF(1.4, 0.6; grid_size = 32)
        at = [1.02, 0.97, 0.2, 0.5, -0.3, 0.8, 0.7]    # position, direction, constraint
        for psf in (tables, near)
            loss(v) = sum(weights .* integrate_pixels(psf, camera,
                DipoleEmitter3D(v[1], v[2], v[3], 100.0, v[4], v[5], v[6]; constraint = v[7]); threaded = false))
            found = ForwardDiff.gradient(loss, at)
            step(k) = [k == j ? 1.0e-5 : 0.0 for j in eachindex(at)]
            @test found ≈ [(loss(at + step(k)) - loss(at - step(k))) / 2.0e-5 for k in eachindex(at)] rtol = 1.0e-5
            @test all(!iszero, found)
            # At both ends of the constraint, and along an axis, where some weights are zero.
            for edge in ([1.02, 0.97, 0.2, 0.0, 0.0, 1.0, 1.0], [1.02, 0.97, 0.2, 1.0, 0.0, 0.0, 0.0])
                slope = ForwardDiff.gradient(loss, edge)
                @test all(isfinite, slope) && !iszero(slope[7])
                edge[7] == 1 && @test !iszero(slope[4])
            end
        end
    end

    @testset "Derivatives of the direction alone" begin
        # The emitter keeps its position and photons in Float64, alone and in a list with others.
        near = VectorPSF(1.4, 0.6; grid_size = 32)
        direction = DipoleVector(1.0, 0.0, 1.0)
        plain = Emitter3D(1.0, 0.9, 0.2, 100.0)
        weights = [sin(i + 2j) for i in 1:20, j in 1:20]
        for psf in (tables, near)
            for image in (g -> integrate_pixels(psf, camera, ManualEmitter(1.02, 0.97, 0.2, 100.0, direction, g)),
                    g -> integrate_pixels(psf, camera, [plain, ManualEmitter(1.02, 0.97, 0.2, 100.0, direction, g)]),
                    g -> integrate_pixels(psf, camera, [ManualEmitter(1.02, 0.97, 0.2, 100.0, direction, g), plain]),
                    g -> integrate_pixels(psf, camera, [plain, DipoleEmitter3D(1.02, 0.97, 0.2, 100.0, direction; constraint = g)]))
                # The image is linear in the constraint, so its slope is a difference, at the ends too.
                slope = sum(weights .* (image(1.0) - image(0.0)))
                for g in (0.0, 0.5, 1.0)
                    @test ForwardDiff.derivative(g -> sum(weights .* image(g)), g) ≈ slope rtol = 1.0e-9
                end
                @test eltype(image(0.5)) == Float64
            end
        end
    end

    @testset "No two methods fit one call" begin
        @test isempty(detect_ambiguities(M))
    end
end
