# Derivatives by Enzyme and Zygote, against ForwardDiff. They have their own environment and take
# about four minutes, so a lab computer runs them, not GitHub. From the folder of the package,
# with the newest Julia and with 1.10, since Enzyme has failed on one and not on the other:
#     julia --project=test/long -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
#     julia --project=test/long test/long/enzyme_and_zygote.jl
using MicroscopePSFs, Test
using ForwardDiff, Enzyme, Zygote

# Globals that are not constant, as in a script: Julia then looks the call of `integrate_pixels` up when it
# runs. Forward mode ended Julia there when each of the six tables was an array of its own.
script_camera = IdealCamera(8, 8, 0.1)
script_dye(z) = DipoleEmitter3D(0.41, 0.39, z, 1.0, DipoleVector(0.7, 0.2, 0.6); constraint = 0.9)
script_pixel(psf) = z -> integrate_pixels(psf, script_camera, script_dye(z); threaded = false)[4, 5]

@testset "Enzyme and Zygote" verbose = true begin
    source(x, y, z) = 1 + 0.3sin(2x + 0.4) + 0.2cos(3y - 0.3) * (1 + x) + 0.4z + 0.3x * y * z
    lateral, axial = -0.6:0.05:0.6, -0.5:0.1:0.7
    table = SplinePSF([source(x, y, z) for y in lateral, x in lateral, z in axial],
        lateral, lateral, axial)

    @testset "Enzyme: images" begin
        # Coordinates of one type, and Float32 optics, are what broke here before.
        scalar = ScalarPSF(1.2f0, 0.6f0, 1.33f0; grid_size = 16)
        edges, weights = 0.0:0.1:0.8, [sin(i + 2j) for i in 1:8, j in 1:8]
        plane = PlanePSF(VectorPSF(1.4, 0.6; n_medium = 1.33, grid_size = 16); dz = 0.2)
        for (psf, depths) in ((table, (0.13, -0.5, 0.7, -0.5 - 1.0e-7, nextfloat(0.7))), (scalar, (0.13,)), (plane, (0.13,)),
                (PlanePSF(table; dz = 0.1), (0.7 - 0.1 + 1.0e-12,))), z in depths
            loss(u) = sum(weights .* integrate_pixels(
                psf, edges, edges, Emitter3D(promote(0.41, 0.39, u, 1.0)...); threaded = false))
            expected = ForwardDiff.derivative(loss, z)
            forward = autodiff(set_runtime_activity(Forward), Const(loss), Duplicated(z, 1.0))
            reverse = autodiff(set_runtime_activity(Reverse), Const(loss), Active, Active(z))
            @test only(forward) ≈ expected rtol = 1.0e-6
            @test reverse[1][1] ≈ expected rtol = 1.0e-6
        end
    end

    @testset "Enzyme: a dye with a direction" begin
        free = VectorPSF(1.2, 0.6; n_medium = 1.33, grid_size = 16)
        tables = DipoleSplinePSF(free, -1.5:0.1:1.5, -1.5:0.1:1.5, 0.0:0.1:0.5)
        edges, weights = 0.0:0.1:0.8, [sin(i + 2j) for i in 1:8, j in 1:8]
        # Depth, a component of the direction, and the constraint, also where their weights are zero.
        for psf in (tables, free), (make, points) in ((u -> (u, 0.7, 0.8)) => (0.13,),
                (u -> (0.21, u, 0.8)) => (0.0, 0.4), (u -> (0.21, 0.7, u)) => (0.0, 0.4, 1.0)), at in points
            function loss(u)
                z, px, g = promote(make(u)...)
                dye = DipoleEmitter3D(0.41, 0.39, z, 1.0, DipoleVector(px, 0.2, 0.6); constraint = g)
                return sum(weights .* integrate_pixels(psf, edges, edges, dye; threaded = false))
            end
            expected = ForwardDiff.derivative(loss, at)
            forward = autodiff(set_runtime_activity(Forward), Const(loss), Duplicated(at, 1.0))
            reverse = autodiff(set_runtime_activity(Reverse), Const(loss), Active, Active(at))
            @test only(forward) ≈ expected rtol = 1.0e-6
            @test reverse[1][1] ≈ expected rtol = 1.0e-6
        end
        for psf in (tables, free, PlanePSF(tables; dz = 0.1))
            expected = ForwardDiff.derivative(script_pixel(psf), 0.21)
            forward = autodiff(set_runtime_activity(Forward), Const(script_pixel(psf)), Duplicated(0.21, 1.0))
            reverse = autodiff(set_runtime_activity(Reverse), Const(script_pixel(psf)), Active, Active(0.21))
            @test only(forward) ≈ expected rtol = 1.0e-6
            @test reverse[1][1] ≈ expected rtol = 1.0e-6
        end
    end

    @testset "Enzyme: an end that rounding looks up past the last sample" begin
        along, across = range(-1.0; step = 0.03, length = 38), -0.2:0.1:0.2
        psf = SplinePSF([(2 + sin(3x) + y) / 1.2 for y in across, x in along], along, across)
        end_node = MicroscopePSFs.Interpolations.coordlookup(psf.x_range, psf.x_max)
        @test end_node > length(along)
        expected = ForwardDiff.derivative(x -> psf(x, 0.0), psf.x_max)
        found = autodiff(set_runtime_activity(Reverse), Const(x -> psf(x, 0.0)), Active,
            Active(psf.x_max))
        @test !iszero(expected)
        @test found[1][1] ≈ expected rtol = 1.0e-10
    end

    @testset "Zygote: single points" begin
        # Zygote needs the rule that Interpolations has for the call of a table.
        # The last two are on an end but for rounding.
        for at in ((0.11, -0.22, 0.13), (0.6, -0.6, 0.7), (0.11, -0.22, nextfloat(0.7)), (0.6 + 1.0e-7, -0.6 - 1.0e-7, -0.5 - 1.0e-7))
            expected = ForwardDiff.gradient(v -> table(v...), collect(at))
            @test collect(Zygote.gradient(table, at...)) ≈ expected rtol = 1.0e-10
        end
        airy = AiryPSF(1.4, 0.6)
        for at in ((0.0, 0.0), (0.01, 0.02), (0.1, 0.2))
            expected = ForwardDiff.gradient(v -> airy(v...), collect(at))
            @test collect(Zygote.gradient(airy, at...)) ≈ expected atol = 1.0e-10
        end
    end
end
