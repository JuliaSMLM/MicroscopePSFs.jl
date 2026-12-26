# What a table needs along z, what lies on its end, cameras whose edges run downward, and what a
# caller is told when two inputs disagree.

using MicroscopePSFs, Test, ForwardDiff
using Logging: Warn

# A PSF type of a user's own, evaluated point by point.
struct _PlainSpotPSF <: MicroscopePSFs.Abstract2DPSF{Float64} end
(::_PlainSpotPSF)(x::Real, y::Real) = exp(-(x^2 + 2y^2) / 0.04) / (0.02 * sqrt(2) * π)
MicroscopePSFs.amplitude(p::_PlainSpotPSF, x::Real, y::Real) = complex(sqrt(p(x, y)))

@testset "A table resolves the fringes of a 4Pi PSF" begin
    scalar(λ, n) = ScalarPSF(1.2, λ, n; grid_size = 48)
    matched(λ, n) = VectorPSF(1.2, λ; n_medium = n, n_coverslip = n, n_immersion = n, grid_size = 48)
    cavity(arm; phase = π / 2) = FourPiPSF(arm, arm; phase)
    for p in (cavity(scalar(0.532, 1.518)), cavity(scalar(0.68, 1.518)), cavity(matched(0.6, 1.33)),
            AnalyzerPSF(cavity(matched(0.6, 1.33)); component = 1), PlanePSF(cavity(scalar(0.6, 1.33)); dz = 0.05),
            FourPiPSF(PlanePSF(scalar(0.6, 1.33); dz = 0.05), scalar(0.6, 1.33)))
        table = @test_logs min_level = Warn SplinePSF(p; lateral_range = 1.6, axial_range = 0.4)
        @test extrema(table.z_range) == (-0.4, 0.4)
        zs = -0.4:0.0031:0.4
        truth = [p(0.05, 0.0, z) for z in zs]
        off = abs.([table(0.05, 0.0, z) for z in zs] .- truth) ./ maximum(truth)
        @test maximum(off[abs.(zs) .< 0.35]) < 0.001
        @test maximum(off) < 0.01    # a cubic table is less exact next to its first and last plane
    end
    # A step given by the caller is used, and a warning names one that is fine enough.
    p = cavity(scalar(0.532, 1.518))
    logs, table = Test.collect_test_logs(; min_level = Warn) do
        SplinePSF(p; lateral_range = 1.6, axial_range = 0.4, axial_step = 0.1)
    end
    @test step(table.z_range) ≈ 0.1
    advice = match(r"fringes.*too fast.*step of at most ([\d.]+) μm", only(logs).message)
    @test_logs min_level = Warn SplinePSF(p; lateral_range = 1.6, axial_range = 0.4, axial_step = parse(Float64, advice[1]))
    # A table does not know its fringes: one made from it is as fine.
    fine = SplinePSF(p; lateral_range = 1.6, axial_range = 0.4)
    for source in (fine, PlanePSF(fine; dz = 0.0))
        @test SplinePSF(source; lateral_range = 1.6, axial_range = 0.4).z_range ≈ fine.z_range
    end
    # One objective makes no fringes along z.
    @test SplinePSF(scalar(0.6, 1.33); lateral_range = 1.0).z_range == -1.0:0.1:1.0
end

@testset "A coordinate that rounds past the end of a table is on its end" begin
    @test 0.1 + 0.2 > 0.3
    spot = GaussianPSF(0.13)
    for order in (0, 1, 3), unit in (1.0, 1.0e3)
        across, along = unit .* (-0.8:0.1:0.8), unit .* (-0.3:0.1:0.3)
        table = SplinePSF([spot(x / unit, y / unit) * (1 + z / unit) / unit^2 for y in across, x in across, z in along],
            across, across, along; order)
        edges = unit .* (0.0:0.1:2.0)
        image(psf, z) = integrate_pixels(psf, edges, edges, Emitter3D(unit, unit, z, 1000.0))
        last = image(table, 0.3unit)
        @test sum(last) > 1000
        plane = PlanePSF(table; dz = 0.2unit)
        for sampling in (nothing, 1, 2)
            at_end = integrate_pixels(table, edges, edges, Emitter3D(unit, unit, 0.3unit, 1000.0); sampling)
            @test integrate_pixels(plane, edges, edges, Emitter3D(unit, unit, 0.1unit, 1000.0); sampling) ≈ at_end
        end
        @test plane(0.0, 0.0, 0.1unit) ≈ table(0.0, 0.0, 0.3unit)
        # A table from z = 0 whose first plane rounds to just above it, asked without z.
        above = SplinePSF([spot(x / unit, y / unit) / unit^2 for y in across, x in across, z in 1:5],
            across, across, range((0.1 + 0.2 - 0.3)unit, 0.4unit; length = 5); order)
        @test above.z_min > 0
        @test above(0.0, 0.0) == above(0.0, 0.0, 0.0) > 0
        @test sum(integrate_pixels(above, edges, edges, Emitter2D(unit, unit, 1000.0))) ≈ sum(image(above, 0.0))
        # Farther out it is dark.
        @test table(0.0, 0.0, 0.30001unit) == 0
        @test iszero(@test_logs (:warn, r"outside SplinePSF z range") image(table, 0.30001unit))
        # Laterally: pixel centers on the last samples.
        flat = SplinePSF([(1 + x / unit) * (2 - y / unit) for y in unit .* (-0.3:0.1:0.3), x in unit .* (-0.3:0.1:0.3)],
            unit .* (-0.3:0.1:0.3), unit .* (-0.3:0.1:0.3); order)
        @test 0.85 - 0.55 != 0.3
        for x in (0.1 + 0.2, 0.85 - 0.55), sign in (-1, 1)
            @test flat(sign * x * unit, 0.0) ≈ flat(sign * 0.3unit, 0.0)
            @test flat(0.0, sign * x * unit) ≈ flat(0.0, sign * 0.3unit)
        end
        centers = integrate_pixels(flat, unit .* (0.2:0.1:0.9), unit .* (0.2:0.1:0.9), Emitter2D(0.55unit, 0.55unit, 1.0); sampling = 1)
        @test centers ≈ [flat(x, y) * (0.1unit)^2 for y in unit .* (-0.3:0.1:0.3), x in unit .* (-0.3:0.1:0.3)]
        order == 0 && continue
        slope(z) = ForwardDiff.derivative(z -> table(0.05unit, 0.0, z), z)
        @test slope((0.1 + 0.2)unit) ≈ slope(0.3unit)
        @test !iszero(slope(0.3unit))
    end
end

@testset "Emitters on the pixel centers of a large camera in single precision" begin
    across = -0.8:0.1:0.8
    table = SplinePSF(GaussianPSF(0.13), across, across)
    edges = collect(Float32, 0:0.1:51.2)
    centers = [(edges[i] + edges[i + 1]) / 2 for i in 1:512]
    for i in 10:503
        image = integrate_pixels(table, edges[(i - 9):(i + 9)], edges[1:21], Emitter2D(centers[i], centers[10], 1.0f0); sampling = 1)
        @test count(!iszero, image) == 17^2
    end
end

@testset "Camera edges that run downward" begin
    across = -0.8:0.1:0.8
    scalar = ScalarPSF(1.2, 0.6, 1.33; grid_size = 24)
    x, y = [0.0, 0.1, 0.21, 0.3, 0.42, 0.5, 0.6], 0.0:0.1:0.5
    down_x, down_y = reverse(x), reverse(y)
    for psf in (GaussianPSF(0.13), AiryPSF(1.2, 0.6), scalar, SplinePSF(GaussianPSF(0.13), across, across),
            SplinePSF(scalar, across, across, -0.2:0.1:0.2), _PlainSpotPSF()),
        kwargs in ((;), (; support = 0.12), (; support = (0.1, 0.35, 0.05, 0.2)), (; sampling = 1))
        emitter = Emitter3D(0.23, 0.31, 0.05, 1000.0)
        for f in (integrate_pixels, integrate_pixels_amplitude)
            image = f(psf, x, y, emitter; kwargs...)
            @test f(psf, down_x, y, emitter; kwargs...) ≈ reverse(image; dims = 2)
            @test f(psf, x, down_y, emitter; kwargs...) ≈ reverse(image; dims = 1)
            @test f(psf, down_x, down_y, [emitter]; kwargs...) ≈ reverse(image)
        end
    end
    @test MicroscopePSFs.get_pixel_indices(down_x, down_y, Emitter2D(0.05, 0.05, 1.0), 0.02) == (6:6, 5:5)
    @test all(isempty, MicroscopePSFs.get_pixel_indices(down_x, down_y, Emitter2D(5.0, 0.05, 1.0), 0.02))
    mirrored = IdealCamera(collect(0.5:-0.1:0.0), collect(0.0:0.1:0.5))
    @test MicroscopePSFs.get_pixel_size(mirrored) ≈ 0.1
    slope(edges) = ForwardDiff.derivative(
        u -> integrate_pixels(GaussianPSF(0.13), edges, y, Emitter2D(promote(u, 0.31, 1.0)...))[3, 2], 0.23)
    centered(edges) = ForwardDiff.derivative(
        u -> integrate_pixels(SplinePSF(GaussianPSF(0.13), across, across), edges, y, Emitter2D(promote(u, 0.31, 1.0)...))[3, 2], 0.23)
    for f in (slope, centered)
        @test !iszero(f(down_x))
        @test f(down_x) ≈ ForwardDiff.derivative(u -> integrate_pixels(
            f === slope ? GaussianPSF(0.13) : SplinePSF(GaussianPSF(0.13), across, across), x, y,
            Emitter2D(promote(u, 0.31, 1.0)...))[3, 5], 0.23)
    end
    # Narrow integers widen before they are added.
    narrow = IdealCamera(Int8[100, 120, 127], Int8[100, 120, 127])
    @test MicroscopePSFs.get_pixel_centers(narrow) == ([110.0, 123.5], [110.0, 123.5])
end

@testset "What a table of a small square loses" begin
    wide = -1.0:0.05:1.0
    spot = GaussianPSF(0.13)
    for half in (0.2, 0.3, 0.5), order in (1, 3)
        across = -half:0.1:half
        table = half < 0.3 ? (@test_logs (:warn, r"holds 7\d\.\d percent of the light") SplinePSF(spot, across, across; order)) :
            SplinePSF(spot, across, across; order)
        samples = [spot(x, y) for y in across, x in across]
        order == 1 && @test MicroscopePSFs._square_light(samples) * 0.1^2 ≈
            sum(integrate_pixels(table, wide, wide, Emitter2D(0.0, 0.0, 1.0)))
    end
end

@testset "Two descriptions of a pupil that differ by a phase" begin
    flat, piston = ZernikeCoefficients(6), ZernikeCoefficients(6)
    piston.phase[1] = π / 2
    pupil = PupilFunction(1.2, 0.6, 1.33, flat; grid_size = 24)
    plain = @test_logs min_level = Warn ScalarPSF(1.2, 0.6, 1.33; pupil, zernike_coeffs = flat)
    told = @test_logs (:warn, r"constant phase of -1\.57 rad.*pupil is used") ScalarPSF(1.2, 0.6, 1.33; pupil, zernike_coeffs = piston)
    @test amplitude(told, 0.1, 0.0, 0.2) ≈ amplitude(plain, 0.1, 0.0, 0.2)
    @test_logs (:warn, r"constant phase") VectorPSF(1.2, 0.6; base_pupil = pupil, base_zernike = piston)
    @test_logs min_level = Warn VectorPSF(1.2, 0.6; base_pupil = pupil, base_zernike = flat)
end

@testset "An emitter without z on a table without z = 0" begin
    across = -0.8:0.1:0.8
    table = SplinePSF(ScalarPSF(1.2, 0.6, 1.33; grid_size = 24), across, across, 0.2:0.1:0.4)
    edges = -0.2:0.1:0.2
    # After a warning about another emitter too.
    @test_logs (:warn, r"z=0.9 is outside SplinePSF z range") (:warn, r"without z, is outside SplinePSF z range") for e in
            (Emitter3D(0.0, 0.0, 0.9, 1.0), Emitter2D(0.0, 0.0, 1.0), Emitter2D(0.1, 0.0, 1.0))
        @test iszero(integrate_pixels(table, edges, edges, e))
    end
end

@testset "Significant Zernike terms are sorted" begin
    coeffs = ZernikeCoefficients(8)
    coeffs.phase[[4, 6, 7]] = [0.1, 0.5, -0.3]
    @test first.(MicroscopePSFs.Zernike.significant_terms(coeffs))[2:end] == [6, 7, 4]
end

@testset "A plane of a table warns where it is dark" begin
    across, edges = -0.8:0.1:0.8, -0.2:0.1:0.2
    table = SplinePSF(ScalarPSF(1.2, 0.6, 1.33; grid_size = 24), across, across, -0.3:0.1:0.3)
    at(z) = Emitter3D(0.0, 0.0, z, 1.0)
    dark = r"z=0.2 in a plane shifted by 0\.(2|19999\d*) μm is outside SplinePSF z range \[-0.3, 0.3\]"
    for plane in (PlanePSF(table; dz = 0.2), PlanePSF(PlanePSF(table; dz = 0.3); dz = -0.1))
        @test iszero(@test_logs (:warn, dark) integrate_pixels(plane, edges, edges, at(0.2)))
        @test iszero(@test_logs (:warn, dark) integrate_pixels(plane, IdealCamera(collect(edges), collect(edges)), [at(0.2), at(0.21)]))
        @test iszero(@test_logs (:warn, dark) MicroscopePSFs.integrate_pixels_amplitude(plane, edges, edges, at(0.2)))
        # To the end of the table, which the shift reaches at 0.1, and at no position there is nothing to say.
        @test sum(@test_logs min_level = Warn integrate_pixels(plane, edges, edges, at(0.1))) > 0
        @test all(isnan, @test_logs min_level = Warn integrate_pixels(plane, edges, edges, at(NaN)))
    end
    @test_logs (:warn, r"z=0.4 is outside SplinePSF z range") (:warn, dark) for (psf, z) in
            ((table, 0.4), (PlanePSF(table; dz = 0.2), 0.2), (table, 0.5))
        @test iszero(integrate_pixels(psf, edges, edges, at(z)))
    end
end

@testset "A table made from a table is dark below the coverslip" begin
    across, lens = -0.8:0.1:0.8, VectorPSF(1.4, 0.6; grid_size = 32)
    quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
    for start in (0.0, 0.1), dz in (0.0, 0.2), below in (0, 1, 4)
        table = SplinePSF(lens, across, across, start:0.1:0.6)
        source = iszero(dz) ? table : quiet(() -> PlanePSF(table; dz))
        # The same planes and `below` more of them, under the first of the source.
        second = SplinePSF(source, across, across, range(start - 0.1below, 0.6; step = 0.1) .- dz)
        for z in start .+ (0.0, 0.05, 0.15, 0.4)
            @test second(0.1, 0.2, z - dz) ≈ table(0.1, 0.2, z) rtol = 1.0e-9
        end
        @test second(0.1, 0.2, start - dz - 0.05) == 0
        @test_throws r"Fewer than two planes|below .* μm, the coverslip" SplinePSF(
            source, across, across, (-0.5:0.1:-0.1) .- dz)
    end
    # Two samples below the coverslip are kept, or three where no plane lies on it.
    @test first(SplinePSF(lens, across, across, -0.6:0.1:0.4).z_range) ≈ -0.2
    @test first(SplinePSF(lens, across, across, -0.65:0.1:0.35).z_range) ≈ -0.25
end

# Labels on the coverslip scatter around z = 0 by their size, and fitted depths by their noise.
@testset "An emitter just below the coverslip has an image" begin
    edges, energy = -0.5:0.1:0.5, MicroscopePSFs._vector_pupil_energy
    quiet(f) = Base.CoreLogging.with_logger(f, Base.CoreLogging.NullLogger())
    # λ/30 below is imaged, 20 nm at 0.6 μm, in whatever unit the lengths are.
    for (NA, most) in ((1.4, 1.06), (1.49, 1.12)), unit in (1.0, 1.0e3), dipole in ((), (DipoleVector(0.0, 0.0, 1.0),))
        lens = quiet(() -> VectorPSF(NA, 0.6unit, dipole...; grid_size = 32))
        light(z) = (p = pupil_at(lens, z * unit); sum(energy, p isa Vector ? p : [p]))
        @test 1 < light(-0.0199) < most
        @test_throws r"below the coverslip" light(-0.021)
        for psf in (lens, PlanePSF(lens; dz = 0.3unit), AnalyzerPSF(lens; component = 1))
            image(z) = integrate_pixels(psf, unit .* edges, unit .* edges,
                Emitter3D(0.03unit, -0.02unit, z * unit, 1.0))
            # It goes on smoothly from the images above, and so do its derivatives.
            @test image(-0.005) ≈ 2image(0.0) .- image(0.005) rtol = 5.0e-3
            f(z) = psf(0.1unit, 0.0, z * unit)
            @test ForwardDiff.derivative(f, -0.005) ≈ (f(-0.004) - f(-0.006)) / 0.002 rtol = 1.0e-4
            @test_throws r"below the coverslip" image(-0.021)
            @test_throws r"below the coverslip" f(-0.021)
        end
    end
    # Tables of it have the same depths: with coarse or fine steps, of a table, and from a file.
    across, lens = -1.0:0.05:1.0, VectorPSF(1.4, 0.6; grid_size = 32)
    table = SplinePSF(lens, across, across, -0.3:0.1:0.5)
    fine = SplinePSF(lens, across, across, -0.05:0.005:0.05)
    @test fine.z_range[1] ≈ -0.02
    # A range that reaches down to the coverslip gets the planes below that it needs.
    from_glass = SplinePSF(lens, across, across, 0.0:0.1:0.5)
    for t in (from_glass, SplinePSF(lens, across, across, -0.1:0.1:0.5))
        @test t.z_range ≈ table.z_range && t.original_grid ≈ table.original_grid
    end
    @test SplinePSF(lens, across, across, 0.0:0.1:0.3).z_range[(end - 3):end] == 0.0:0.1:0.3
    @test first(SplinePSF(lens, across, across, 0.1:0.1:0.5).z_range) == 0.1
    @test SplinePSF(ScalarPSF(1.4, 0.6, 1.518; grid_size = 32), across, across, 0.0:0.1:0.5).z_range == 0.0:0.1:0.5
    membrane = [Emitter3D(x, y, z, 100.0) for (x, y, z) in
        ((0.1, 0.1, 0.004), (-0.2, 0.0, -0.003), (0.0, 0.2, -0.008), (0.2, -0.1, 0.0), (0.1, -0.2, -0.015))]
    mktempdir() do dir
        loaded = load_psf(save_psf(joinpath(dir, "table.h5"), table))
        for t in (lens, table, fine, from_glass, loaded, SplinePSF(table, across, across, -0.3:0.1:0.5),
                SplinePSF(table, across, across, 0.0:0.1:0.5))
            image = @test_logs min_level = Warn integrate_pixels(t, edges, edges, membrane)
            @test image ≈ integrate_pixels(lens, edges, edges, membrane) rtol = 5.0e-3
            t === lens && continue
            @test t(0.1, 0.2, -0.021) == 0
        end
    end
end

@testset "Emitters too deep below the coverslip are counted" begin
    edges, lens = -0.2:0.1:0.2, VectorPSF(1.4, 0.6, DipoleVector(1.0, 0.0, 0.0); grid_size = 24)
    at(zs...) = [Emitter3D(0.0, 0.0, z, 1.0) for z in zs]
    for psf in (lens, PlanePSF(lens; dz = 0.2)), image in (integrate_pixels, integrate_pixels_amplitude)
        @test_throws r"2 of 4 emitters are more than 0.02 μm below the coverslip, z = 0, the deepest at z=-0.3 μm.*z_stage" image(
            psf, edges, edges, at(0.1, -0.1, -0.01, -0.3))
        @test_throws r"Emitter z=-0.1 μm is more than 0.02 μm below" image(psf, edges, edges, at(-0.1))
    end
    @test_throws r"1 of 2 emitters" integrate_pixels(lens, IdealCamera(4, 4, 0.1), at(-0.1, 0.0))
end

@testset "A table made from a table ends where that one does" begin
    across = -0.8:0.1:0.8
    source = SplinePSF(ScalarPSF(1.2, 0.6, 1.33; grid_size = 32), across, across, -0.5:0.1:0.5)
    # Planes beyond the source were added as zeros, which pulled the images near its ends down.
    for (psf, dz, z_range, ends) in ((source, 0.0, -1.0:0.1:1.0, (-0.5, 0.5)), (source, 0.0, -0.3:0.1:1.0, (-0.3, 0.5)),
            (PlanePSF(source; dz = 0.2), 0.2, -1.0:0.1:1.0, (-0.7, 0.3)), (source, 0.0, -0.75:0.1:0.75, (-0.45, 0.45)))
        table = SplinePSF(psf, across, across, z_range)
        @test all(extrema(table.z_range) .≈ ends)
        for z in range(ends...; length = 23)
            @test table(0.1, 0.2, z) ≈ source(0.1, 0.2, z + dz) rtol = 5.0e-3
        end
        @test table(0.1, 0.2, ends[2] + 0.01) == 0
    end
    @test SplinePSF(source; lateral_range = 0.8).z_range ≈ source.z_range    # asked for ±1 μm
    for z_range in (0.6:0.1:0.9, -0.9:0.1:-0.6, -2.0:1.0:2.0)
        @test_throws r"Fewer than two planes.*from -0.5 to 0.5 μm" SplinePSF(source, across, across, z_range)
    end
end

@testset "A table of a dim PSF is not told to rescale" begin
    # The channel across an x dipole holds 1.5 percent of its light: that is the PSF, not a scale.
    across = -2.0:0.1:2.0
    dim = AnalyzerPSF(VectorPSF(1.4, 0.6, DipoleVector(1.0, 0.0, 0.0); grid_size = 32); component = 2)
    for ranges in ((across, across, -0.3:0.1:0.3), (across, across))
        logs, _ = Test.collect_test_logs(() -> SplinePSF(dim, ranges...); min_level = Warn)
        @test !any(log -> occursin("divide each plane", log.message), logs)
    end
end

@testset "A 4Pi PSF in single precision stays in it" begin
    dipole(z) = DipoleVector(0.6f0, 0.0f0, z)
    glass = (n_medium = 1.518f0, n_coverslip = 1.518f0, n_immersion = 1.518f0, grid_size = 24)
    single = FourPiPSF(ScalarPSF(1.2f0, 0.6f0, 1.33f0; grid_size = 24), ScalarPSF(1.2f0, 0.6f0, 1.33f0; grid_size = 24); phase = 0.7f0)
    fixed = FourPiPSF(VectorPSF(1.2f0, 0.6f0, dipole(0.8f0); glass...), VectorPSF(1.2f0, 0.6f0, dipole(-0.8f0); glass...); phase = 0.7f0)
    rotating = FourPiPSF(VectorPSF(1.2f0, 0.6f0; glass...), VectorPSF(1.2f0, 0.6f0; glass...); phase = 0.7f0)
    edges = -0.3f0:0.1f0:0.3f0
    for psf in (single, fixed, rotating, AnalyzerPSF(rotating; component = 1), PlanePSF(single; dz = 0.1f0))
        @test psf(0.1f0, 0.2f0, 0.3f0) isa Float32
        @test eltype(first(MicroscopePSFs.dipole_fields(psf, 0.1f0, 0.2f0, 0.3f0))) == ComplexF32
        @test eltype(integrate_pixels(psf, edges, edges, Emitter3D(0.0f0, 0.0f0, 0.1f0, 100.0f0))) == Float32
    end
    @test amplitude(single, 0.1f0, 0.2f0, 0.3f0) isa ComplexF32
    @test eltype(amplitude(fixed, 0.1f0, 0.2f0, 0.3f0)) == ComplexF32
    arm = ScalarPSF(Float64(1.2f0), Float64(0.6f0), Float64(1.33f0); grid_size = 24)
    @test single(0.1f0, 0.2f0, 0.3f0) ≈ FourPiPSF(arm, arm; phase = Float64(0.7f0))(Float64(0.1f0), Float64(0.2f0), Float64(0.3f0)) rtol = 1.0e-4
end
