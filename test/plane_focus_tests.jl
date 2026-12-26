# Two detection planes behind one objective see an emitter at one depth. The second one is focused
# elsewhere, but it collects the same light: how much of the light past the critical angle reaches
# the objective depends on the depth of the emitter, not on the focus of a camera.

using MicroscopePSFs, Test, ForwardDiff
using Logging: Warn

@testset "Planes behind one objective" begin
    M = MicroscopePSFs
    oil(args...; NA = 1.4, grid_size = 32, z_stage = 0.3) = VectorPSF(NA, 0.6, args...;
        n_medium = 1.33, n_coverslip = 1.518, n_immersion = 1.518, z_stage, grid_size)
    tilted = DipoleVector(0.6, 0.0, 0.8)
    # The field of a pupil repeats with the period L; over one period it holds all the light.
    period(p) = 1 / M.kpixelsize(first(p.vector_pupils))
    whole(p) = range(-period(p) / 2, period(p) / 2; length = 101)
    light(psf, edges, z) = sum(integrate_pixels(psf, edges, edges, Emitter3D(0.0, 0.0, z, 1.0)))
    # The same PSF with only the waves that travel in the sample, or only those that do not.
    function part(p, travels)
        q = deepcopy(p)
        for v in q.vector_pupils, I in CartesianIndices(v.Ex.field)
            kx, ky = ((i - (size(v.Ex.field, 1) + 1) / 2) * M.kpixelsize(v) for i in (I[2], I[1]))
            (kx^2 + ky^2 < (p.n_medium / p.λ)^2) == travels && continue
            v.Ex.field[I] = v.Ey.field[I] = 0
        end
        return q
    end
    worst(a, b) = maximum(abs, a .- b) / maximum(abs, b)

    @testset "Both planes hold the same light" begin
        for p in (oil(), oil(tilted), oil(; NA = 1.49)), z in (0.0, 0.1, 0.5), dz in (0.4, -0.3)
            @test light(PlanePSF(p; dz), whole(p), z) ≈ light(p, whole(p), z) rtol = 1e-3
        end
        # So does a plane focused by the stage, which turns the phase in the immersion medium.
        @test light(oil(; z_stage = -0.1), whole(oil()), 0.1) ≈ light(oil(), whole(oil()), 0.1) rtol = 1e-3
        # The light still falls with the depth of the emitter.
        p = oil()
        plane = PlanePSF(p; dz = 0.4)
        @test light(plane, whole(p), 0.5) < 0.9 * light(plane, whole(p), 0.0)
    end

    @testset "Waves that travel take the focus, the others the depth" begin
        z, dz = 0.12, 0.35
        xs = ys = -0.35:0.1:0.45
        edges = -0.4:0.1:0.5
        for p in (oil(), oil(tilted))
            travel, rest = part(p, true), part(p, false)
            fields(x, y) = dipole_fields(travel, x, y, z + dz) .+ dipole_fields(rest, x, y, z)
            energy(E) = sum(e -> sum(abs2, e), E)
            for plane in (PlanePSF(p; dz), PlanePSF(PlanePSF(p; dz = dz - 0.1); dz = 0.1)), x in xs, y in ys
                @test dipole_fields(plane, x, y, z) ≈ fields(x, y)
                @test plane(x, y, z) ≈ energy(fields(x, y))
            end
            for c in 1:2, x in xs
                blocked = [e .* (1:2 .== c) for e in fields(x, 0.1)]
                for h in (AnalyzerPSF(PlanePSF(p; dz); component = c), PlanePSF(AnalyzerPSF(p; component = c); dz))
                    @test dipole_fields(h, x, 0.1, z) ≈ blocked
                    @test h(x, 0.1, z) ≈ energy(blocked)
                end
            end
            # An image, which takes the sums in x and y apart, is that of the points.
            truth = [energy(fields(x, y)) * 0.01 for y in ys, x in xs]
            emitter = Emitter3D(0.0, 0.0, z, 1.0)
            for plane in (PlanePSF(p; dz), PlanePSF(PlanePSF(p; dz = 0.0); dz))
                @test integrate_pixels(plane, edges, edges, emitter; sampling = 1) ≈ truth
            end
            @test sum(c -> integrate_pixels(PlanePSF(AnalyzerPSF(p; component = c); dz),
                edges, edges, emitter; sampling = 1), 1:2) ≈ truth
        end
        # One dipole has an amplitude, at a point and over pixels.
        p = oil(tilted)
        plane = PlanePSF(p; dz)
        travel, rest = part(p, true), part(p, false)
        @test amplitude(plane, 0.1, 0.2, z) ≈ amplitude(travel, 0.1, 0.2, z + dz) .+ amplitude(rest, 0.1, 0.2, z)
        at(z) = Emitter3D(0.0, 0.0, z, 1.0)
        @test integrate_pixels_amplitude(plane, edges, edges, at(z)) ≈
            integrate_pixels_amplitude(travel, edges, edges, at(z + dz)) .+
            integrate_pixels_amplitude(rest, edges, edges, at(z))
        @test_throws "multiple dipole orientations" amplitude(PlanePSF(oil(); dz), 0.1, 0.2, z)
    end

    @testset "Number types and derivatives" begin
        single = VectorPSF(1.4f0, 0.6f0; n_medium = 1.33f0, n_coverslip = 1.518f0, n_immersion = 1.518f0,
            grid_size = 16)
        double = VectorPSF(1.4, 0.6; n_medium = 1.33, n_coverslip = 1.518, n_immersion = 1.518, grid_size = 16)
        a, b = PlanePSF(single; dz = 0.4f0), PlanePSF(double; dz = 0.4)
        @test (@inferred a(0.1f0, 0.2f0, 0.3f0)) isa Float32
        @test a(0.1f0, 0.2f0, 0.3f0) ≈ b(0.1, 0.2, 0.3) rtol = 1e-4
        @test (@inferred b(0.1, 0.2, 0.3)) isa Float64
        @test b(0.1, 0.2, 1) == b(0.1, 0.2, 1.0)
        @test isnan(b(0.1, 0.2, NaN))
        @test (@inferred integrate_pixels(b, collect(-0.2:0.1:0.2), collect(-0.2:0.1:0.2),
            Emitter3D(0.0, 0.0, 0.3, 1.0))) isa Matrix{Float64}
        slope(f, z) = (f(z + 1e-5) - f(z - 1e-5)) / 2e-5
        at_point(z) = b(0.1, 0.2, z)
        edges = -0.2:0.1:0.2
        in_pixel(z) = integrate_pixels(b, edges, edges, Emitter3D(zero(z), zero(z), z, one(z)))[2, 3]
        for f in (at_point, in_pixel)
            @test ForwardDiff.derivative(f, 0.3) ≈ slope(f, 0.3) rtol = 1e-6
        end
    end

    @testset "The depth of the emitter is above the coverslip" begin
        p = oil()
        for dz in (-0.4, 0.4)
            plane = PlanePSF(p; dz)
            @test isfinite(plane(0.0, 0.0, 0.0))
            @test_throws r"z=-0.1 μm is more than 0.02 μm below the coverslip" plane(0.0, 0.0, -0.1)
            @test_throws r"below the coverslip" integrate_pixels(
                plane, [0.0, 0.1], [0.0, 0.1], Emitter3D(0.0, 0.0, -0.1, 1.0))
        end
        # A focus shift the pupil grid cannot resolve warns, as a depth does.
        @test_logs (:warn, r"Defocus too large") PlanePSF(p; dz = 3.0)(0.0, 0.0, 0.1)
        @test_logs PlanePSF(p; dz = 0.3)(0.0, 0.0, 0.1)
    end

    @testset "A table of a plane, and a plane of a table" begin
        p = oil(; grid_size = 48, z_stage = 0.6)
        across = -3.0:0.05:3.0
        shown = -0.5:0.1:0.5
        plane = PlanePSF(p; dz = 0.3)
        table = @test_logs min_level = Warn SplinePSF(plane, across, across, -0.2:0.1:0.4)
        for z in (0.0, 0.05, 0.25)
            @test worst([table(x, y, z) for y in shown, x in shown],
                [plane(x, y, z) for y in shown, x in shown]) < 0.005
        end
        @test table(0.1, 0.2, -0.05) == 0
        # A table has one axis for depth and focus: shifted, it has the light of another depth.
        source = SplinePSF(p, across, across, -0.2:0.1:0.4)
        @test_logs (:warn, r"table.*PlanePSF\(psf; dz\)") PlanePSF(source; dz = 0.1)
        @test_logs min_level = Warn PlanePSF(source; dz = 0.0)
        # It knows its coverslip wherever it starts, from a file and through another table too.
        for z in (0.0:0.1:0.4, 0.2:0.1:0.4)
            above = SplinePSF(p, across, across, z)
            again = SplinePSF(above, across, across, z)
            mktempdir() do dir
                loaded = load_psf(save_psf(joinpath(dir, "table.h5"), above))
                @test loaded(0.1, 0.2, 0.25) == above(0.1, 0.2, 0.25)
                for t in (above, again, loaded)
                    @test t.coverslip == 0
                    @test_logs (:warn, r"table") PlanePSF(t; dz = 0.1)
                end
            end
        end
        @test SplinePSF(@test_logs((:warn, r"table"), PlanePSF(source; dz = 0.1)),
            across, across, -0.1:0.1:0.3).coverslip ≈ -0.1
        water = SplinePSF(VectorPSF(1.2, 0.6; grid_size = 32), across, across, -0.2:0.1:0.4)
        @test water.coverslip == -Inf
        @test_logs min_level = Warn PlanePSF(water; dz = 0.1)
    end

    @testset "A container's z_offset" begin
        p = oil()
        across = -1.5:0.05:1.5
        table = SplinePSF(p, across, across, -0.2:0.1:0.4)
        for channel in (p, PlanePSF(p; dz = 0.1), table, SplinePSF(p, across, across, 0.0:0.1:0.4))
            @test_logs (:warn, r"channel 2.*z_offset.*PlanePSF") MultiChannelPSF(;
                channels = [channel, channel], z_offset = [0.0, 0.4])
            @test_logs min_level = Warn MultiChannelPSF(; channels = [channel, channel])
        end
        water = VectorPSF(1.2, 0.6; grid_size = 32)
        for channel in (water, ScalarPSF(1.2, 0.6, 1.33; grid_size = 32))
            @test_logs min_level = Warn MultiChannelPSF(; channels = [channel, channel], z_offset = [0.0, 0.4])
        end
        # What the warning asks for: each plane its share of one emitter's light.
        mc = @test_logs min_level = Warn MultiChannelPSF(; channels = [p, PlanePSF(p; dz = 0.4)])
        images = [mc.transmission[i] * integrate_pixels(mc.channels[i], whole(p), whole(p),
            Emitter3D(channel_position(mc, i, 0.0, 0.0, 0.1)..., 1000.0)) for i in 1:2]
        @test sum(images[1]) ≈ sum(images[2]) rtol = 1e-3
        mktempdir() do dir
            loaded = @test_logs min_level = Warn load_psf(save_psf(joinpath(dir, "planes.h5"), mc))
            @test loaded.channels[2](0.1, 0.2, 0.3) == mc.channels[2](0.1, 0.2, 0.3)
        end
    end
end

@testset "A changed aberration is not dropped" begin
    M = MicroscopePSFs
    coeffs = ZernikeCoefficients(11)
    pupil = PupilFunction(1.2, 0.6, 1.33, coeffs; grid_size = 32)
    for dipole in ((), (DipoleVector(1.0, 0.0, 0.0),))
        psf = VectorPSF(1.2, 0.6, dipole...; base_pupil = copy(pupil), base_zernike = deepcopy(coeffs))
        before = psf(0.2, 0.1, 0.3)
        @test (@test_logs M.update_pupils!(psf))(0.2, 0.1, 0.3) ≈ before
        changed = deepcopy(coeffs)
        changed.phase[5] = 0.8
        fresh = VectorPSF(1.2, 0.6, dipole...; base_zernike = changed, grid_size = 32)
        @test !isapprox(fresh(0.2, 0.1, 0.3), before; rtol = 0.1)
        # The pupil counts. Changed coefficients alone do nothing, and that is said.
        psf.zernike_coeffs.phase[5] = 0.8
        @test_logs (:warn, r"different aberrations.*base_pupil") M.update_pupils!(psf)
        @test psf(0.2, 0.1, 0.3) ≈ before
        # A changed pupil works, with the coefficients changed alike or not.
        for stored in (changed, coeffs)
            other = VectorPSF(1.2, 0.6, dipole...; base_pupil = copy(pupil), base_zernike = deepcopy(coeffs))
            other.zernike_coeffs.phase .= stored.phase
            other.base_pupil.field .= PupilFunction(1.2, 0.6, 1.33, changed; grid_size = 32).field
            told = stored === changed ? () : ((:warn, r"different aberrations"),)
            @test (@test_logs told... M.update_pupils!(other))(0.2, 0.1, 0.3) ≈ fresh(0.2, 0.1, 0.3)
        end
    end
end

@testset "An emitter without a position shows in every image" begin
    edges = 0.0:0.1:1.0
    good = Emitter3D(0.5, 0.5, 0.1, 100.0)
    for psf in (GaussianPSF(0.13), ScalarPSF(1.2, 0.6, 1.33; grid_size = 16),
            SplinePSF(GaussianPSF(0.13), -1.0:0.1:1.0, -1.0:0.1:1.0)),
        lost in (Emitter3D(NaN, 0.5, 0.1, 100.0), Emitter3D(0.5, NaN, 0.1, 100.0)), support in (Inf, 0.3)
        @test all(isnan, integrate_pixels(psf, edges, edges, lost; support))
        @test all(isnan, integrate_pixels(psf, edges, edges, [good, lost]; support))
        @test all(isnan, integrate_pixels_amplitude(psf, edges, edges, lost; support))
    end
    # Far away is not lost.
    for x in (50.0, Inf)
        @test iszero(integrate_pixels(GaussianPSF(0.13), edges, edges, Emitter2D(x, 0.5, 100.0); support = 0.3))
    end
end
