using Test, MicroscopePSFs

let
    # Gauss-Legendre points and weights on [-1, 1] (Abramowitz and Stegun, table 25.4).
    rules = Dict(
        1 => ([0.0], [2.0]),
        2 => ([-1, 1] ./ sqrt(3), [1.0, 1.0]),
        3 => ([-1, 0, 1] .* sqrt(3 / 5), [5, 8, 5] ./ 9),
        4 => ([-0.861136311594053, -0.339981043584856, 0.339981043584856, 0.861136311594053],
            [0.347854845137454, 0.652145154862546, 0.652145154862546, 0.347854845137454]),
    )
    function reference_integral(func, camera, emitter, sampling)
        ex, ey = camera.pixel_edges_x, camera.pixel_edges_y
        points, weights = rules[sampling]
        return [
            emitter.photons * sum(
                wi * wj * (ex[i + 1] - ex[i]) * (ey[j + 1] - ey[j]) / 4 * func(
                    (ex[i] + ex[i + 1] + a * (ex[i + 1] - ex[i])) / 2 - emitter.x,
                    (ey[j] + ey[j + 1] + b * (ey[j + 1] - ey[j])) / 2 - emitter.y
                ) for (a, wi) in zip(points, weights), (b, wj) in zip(points, weights)
            ) for j in 1:(length(ey) - 1), i in 1:(length(ex) - 1)
        ]
    end

    cameras = (
        IdealCamera(collect(0.0:0.11:0.44), collect(0.0:0.09:0.27)),
        IdealCamera([-0.03, 0.07, 0.19, 0.34, 0.5], [-0.02, 0.09, 0.21, 0.37]),
    )
    airy = AiryPSF(1.2, 0.68)
    scalar = ScalarPSF(1.2, 0.68, 1.33; pupil_data=ones(ComplexF64, 32, 32))
    vector = VectorPSF(1.2, 0.68, DipoleVector(0.6, 0.0, 0.8);
        n_medium=1.33, n_coverslip=1.33, n_immersion=1.33, grid_size=32)
    fixtures = (
        (airy, Emitter2D(0.18, 0.14, 1.0)),
        (scalar, Emitter3D(0.18, 0.14, 0.12, 1.0)),
        (vector, Emitter3D(0.18, 0.14, 0.12, 1.0)),
    )

    @testset "Gauss-Legendre reference" begin
        for (psf, emitter) in fixtures
            func = if emitter isa Emitter2D
                (x, y) -> psf(x, y)
            else
                (x, y) -> psf(x, y, emitter.z)
            end
            for camera in cameras, sampling in (1, 2, 3, 4)
                expected = reference_integral(func, camera, emitter, sampling)
                for threaded in (false, true)
                    actual = integrate_pixels(psf, camera, emitter;
                        sampling=sampling, threaded=threaded)
                    @test actual ≈ expected rtol = 1.0e-12
                end
            end
        end
    end

    @testset "Rules of any order" begin
        # An n-point rule integrates polynomials to degree 2n - 1 exactly.
        for n in (1, 2, 3, 7, 32, 40)
            points, weights = MicroscopePSFs._gauss_rule(n)
            @test points == -reverse(points)
            for degree in 0:2:(2n - 2)
                @test sum(weights .* points .^ degree) ≈ 2 / (degree + 1) rtol = 1.0e-12
            end
        end
        @test_throws ArgumentError integrate_pixels(
            airy, cameras[1], Emitter2D(0.18, 0.14, 1.0); sampling = 0
        )
    end
end
