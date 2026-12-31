# src/integration/integration_single.jl

"""
    integrate_pixels!(
        result::AbstractMatrix{T},
        psf::AbstractPSF,
        pixel_edges_x::AbstractVector,
        pixel_edges_y::AbstractVector,
        emitter::AbstractEmitter;
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    ) where T <: Real

Integrate PSF intensity over camera pixels, storing the result in a pre-allocated matrix.
Automatically uses z-coordinate if both PSF and emitter support it.
GaussianPSF uses the exact product of erf differences for any `sampling`, and a SplinePSF the exact
integral of its spline for any but 1.

# Arguments
- `result`: Pre-allocated array where results will be stored
- `psf`: Point spread function to integrate
- `pixel_edges_x`, `pixel_edges_y`: Arrays defining pixel edge coordinates
- `emitter`: Emitter with position information
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Whether to use multi-threading for integration (default: true)
  Set to false when using with automatic differentiation frameworks

# Returns
- The `result` array, filled with integrated intensities scaled by emitter.photons

# Notes
- Array is indexed as [y,x] with [1,1] at top-left pixel
"""
function integrate_pixels!(
    result::AbstractMatrix{T},
    psf::AbstractPSF,
    pixel_edges_x::AbstractVector,
    pixel_edges_y::AbstractVector,
    emitter::AbstractEmitter;
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
) where T <: Real

    # Perform integration
    _integrate_pixels_generic!(
        result,
        psf,
        pixel_edges_x,
        pixel_edges_y,
        emitter,
        _intensity,
        sampling=sampling,
        threaded=threaded
    )
    
    # Scale by photon count; an integer count becomes floating point first, so a narrow
    # result array gets the same rounding as for the count given as Float64.
    result .*= _float_coordinate(emitter.photons)
    
    return result
end

"""
    integrate_pixels!(
        result::AbstractMatrix{T},
        psf::AbstractPSF,
        camera::AbstractCamera,
        emitter::AbstractEmitter;
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    ) where T <: Real

Integrate PSF intensity over camera pixels using camera object, storing the result in a pre-allocated matrix.

# Arguments
- `result`: Pre-allocated array where results will be stored
- `psf`: Point spread function to integrate
- `camera`: Camera geometry defining pixel edges
- `emitter`: Emitter with position information
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Whether to use multi-threading for integration (default: true)

# Returns
- The `result` array, filled with integrated intensities
"""
function integrate_pixels!(
    result::AbstractMatrix{T},
    psf::AbstractPSF,
    camera::AbstractCamera,
    emitter::AbstractEmitter;
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
) where T <: Real
    
    # Delegate to the version that takes pixel edges
    integrate_pixels!(
        result,
        psf,
        camera.pixel_edges_x,
        camera.pixel_edges_y,
        emitter;
        _given(sampling)...,
        threaded=threaded
    )
end

"""
    integrate_pixels_amplitude!(
        result::AbstractArray{Complex{T}},
        psf::AbstractPSF,
        pixel_edges_x::AbstractVector,
        pixel_edges_y::AbstractVector,
        emitter::AbstractEmitter;
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    ) where T <: Real

Integrate PSF complex amplitude over camera pixels, storing the result in a pre-allocated matrix.
Automatically uses z-coordinate if both PSF and emitter support it.

# Arguments
- `result`: Pre-allocated complex array where results will be stored
- `psf`: Point spread function to integrate
- `pixel_edges_x`, `pixel_edges_y`: Arrays defining pixel edge coordinates
- `emitter`: Emitter with position information
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Whether to use multi-threading for integration (default: true)

# Returns
- The `result` array, filled with integrated complex amplitudes

# Notes
- Array is indexed as [y,x] with [1,1] at top-left pixel

This returns a unit-photon field: emitter photons are ignored. Squaring a
pixel-integrated field is not pixel-integrated intensity; use `integrate_pixels`
for intensity images.
"""
function integrate_pixels_amplitude!(
    result::AbstractArray{Complex{T}},
    psf::AbstractPSF,
    pixel_edges_x::AbstractVector,
    pixel_edges_y::AbstractVector,
    emitter::AbstractEmitter;
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
) where T <: Real
    
    _check_amplitude_integration(psf, Inf)
    expected = (length(pixel_edges_y) - 1, length(pixel_edges_x) - 1,
        _amplitude_output_dims(psf)...)
    size(result) == expected || throw(DimensionMismatch(
        "Amplitude result must have size $expected; allocate the matching output shape"))

    # Use the amplitude function which already has methods for both 2D and 3D
    _integrate_pixels_generic!(
        result,
        psf,
        pixel_edges_x,
        pixel_edges_y,
        emitter,
        amplitude,  # The amplitude function already has appropriate methods
        sampling=sampling,
        threaded=threaded
    )
    
    return result
end

"""
    integrate_pixels_amplitude!(
        result::AbstractArray{Complex{T}},
        psf::AbstractPSF,
        camera::AbstractCamera,
        emitter::AbstractEmitter;
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    ) where T <: Real

Integrate PSF complex amplitude over camera pixels using camera object, storing the result in a pre-allocated matrix.

# Arguments
- `result`: Pre-allocated complex array where results will be stored
- `psf`: Point spread function to integrate
- `camera`: Camera geometry defining pixel edges
- `emitter`: Emitter with position information
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Whether to use multi-threading for integration (default: true)

# Returns
- The `result` array, filled with integrated complex amplitudes

This returns a unit-photon field: emitter photons are ignored. Squaring a
pixel-integrated field is not pixel-integrated intensity; use `integrate_pixels`
for intensity images.
"""
function integrate_pixels_amplitude!(
    result::AbstractArray{Complex{T}},
    psf::AbstractPSF,
    camera::AbstractCamera,
    emitter::AbstractEmitter;
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
) where T <: Real
    
    # Delegate to the version that takes pixel edges
    integrate_pixels_amplitude!(
        result,
        psf,
        camera.pixel_edges_x,
        camera.pixel_edges_y,
        emitter;
        _given(sampling)...,
        threaded=threaded
    )
end

"""
    integrate_pixels(
        psf::AbstractPSF, 
        pixel_edges_x::AbstractVector,
        pixel_edges_y::AbstractVector,
        emitter::AbstractEmitter; 
        support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    )

Integrate PSF intensity over camera pixels with optional support region optimization.

For each pixel in the specified region, integrates the PSF intensity over the pixel by a
Gauss-Legendre rule with `sampling` points per axis. GaussianPSF uses the exact product of erf differences for any
`sampling`, and a SplinePSF the exact integral of its spline for any but 1. Physical coordinates are relative to camera with (0,0) at top-left corner.
Automatically handles z-coordinate if both PSF and emitter support it.

# Arguments
- `psf::AbstractPSF`: Point spread function to integrate
- `pixel_edges_x::AbstractVector`: X-coordinate edges of pixels in microns
- `pixel_edges_y::AbstractVector`: Y-coordinate edges of pixels in microns
- `emitter::AbstractEmitter`: Emitter with position in microns relative to camera
- `support`: Region to calculate (default: Inf = full image)
  - If Real: half the side of a square around the emitter, in microns
  - If Tuple: explicit (x_min, x_max, y_min, y_max) in microns
- `sampling::Union{Nothing,Integer}=nothing`: Gauss-Legendre points per pixel axis; `nothing`
  chooses enough of them for the PSF and pixel size, at least 3
- `threaded::Bool=true`: Whether to use multi-threading for integration
  Set to false when using with automatic differentiation frameworks. `SplinePSF`, `ScalarPSF`,
  `VectorPSF` and the wrappers over them compute an image on one thread either way

# Returns
- `Matrix{T}`: Integrated intensities; T is the type of `emitter.photons`, or floating point for an integer count
- Array is indexed as [y,x] with [1,1] at top-left pixel
- Values represent actual photon counts in each pixel based on emitter's photon value

# Examples
```julia
# Create pixel edges for a 20x20 camera with 100nm pixels
pixel_edges_x = pixel_edges_y = 0:0.1:2.0
emitter = Emitter2D(1.0, 1.0, 1000.0)  # Emitter at (1μm, 1μm) with 1000 photons
psf = GaussianPSF(0.15)  # σ = 150nm

# Calculate over full image
pixels = integrate_pixels(psf, pixel_edges_x, pixel_edges_y, emitter)

# Calculate only within 0.5μm of the emitter in x and in y
pixels_roi = integrate_pixels(psf, pixel_edges_x, pixel_edges_y, emitter, support=0.5)
```

See also: [`integrate_pixels_amplitude`](@ref), [`AbstractPSF`](@ref)
"""
function integrate_pixels(
    psf::AbstractPSF,
    pixel_edges_x::AbstractVector,
    pixel_edges_y::AbstractVector,
    emitter::AbstractEmitter;
    support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
)
    # Here too, for an emitter out of reach of every pixel and for a PSF type with its own
    # `integrate_pixels!`.
    _check_dipole(psf, emitter)
    T = _image_type(emitter)
    
    # Get pixel indices for the support region
    i_range, j_range = get_pixel_indices(pixel_edges_x, pixel_edges_y, emitter, support)
    
    # Allocate result for the full domain
    nx_full = length(pixel_edges_x) - 1
    ny_full = length(pixel_edges_y) - 1
    result_full = zeros(T, ny_full, nx_full)
    
    # Check if ranges are empty (emitter too far from camera or support too small)
    if isempty(i_range) || isempty(j_range)
        # Emitter is outside the camera's field of view with this support region
        # Return zeros (no contribution)
        return result_full
    end
    
    # Create views of the pixel edges for the region
    edges_x_view = view(pixel_edges_x, minimum(i_range):maximum(i_range)+1)
    edges_y_view = view(pixel_edges_y, minimum(j_range):maximum(j_range)+1)
    
    # Create view of the result for the region
    result_view = view(result_full, j_range, i_range)
    
    # Call in-place function on the views
    integrate_pixels!(
        result_view,
        psf,
        edges_x_view,
        edges_y_view,
        emitter;
        _given(sampling)...,
        threaded=threaded
    )
    
    return result_full
end

"""
    integrate_pixels(
        psf::AbstractPSF, 
        camera::AbstractCamera, 
        emitter::AbstractEmitter;
        support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    )

Integrate PSF intensity over camera pixels with optional support region optimization.

This version takes a camera object instead of explicit pixel edges.
GaussianPSF uses the exact product of erf differences for any `sampling`, and a SplinePSF the exact
integral of its spline for any but 1.

# Arguments
- `psf::AbstractPSF`: Point spread function to integrate
- `camera::AbstractCamera`: Camera geometry defining pixel edges in microns
- `emitter::AbstractEmitter`: Emitter with position in microns relative to camera
- `support`: Region to calculate (default: Inf = full image)
  - If Real: half the side of a square around the emitter, in microns
  - If Tuple: explicit (x_min, x_max, y_min, y_max) in microns
- `sampling::Union{Nothing,Integer}=nothing`: Gauss-Legendre points per pixel axis; `nothing`
  chooses enough of them for the PSF and pixel size, at least 3
- `threaded::Bool=true`: Whether to use multi-threading for integration

# Returns
- Array of pixel values with dimensions [y, x] (matrix indexed [row,col])
- Values are photon counts: the PSF integral times `emitter.photons`
- Array indices start at [1,1] for top-left pixel

See also: [`integrate_pixels_amplitude`](@ref), [`AbstractPSF`](@ref)
"""
function integrate_pixels(
    psf::AbstractPSF,
    camera::AbstractCamera,
    emitter::AbstractEmitter;
    support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
)
    # Delegate to the version that takes pixel edges
    return integrate_pixels(
        psf,
        camera.pixel_edges_x,
        camera.pixel_edges_y,
        emitter;
        support=support,
        _given(sampling)...,
        threaded=threaded
    )
end

"""
    integrate_pixels_amplitude(
        psf::AbstractPSF, 
        pixel_edges_x::AbstractVector,
        pixel_edges_y::AbstractVector,
        emitter::AbstractEmitter; 
        support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    )

Integrate PSF complex amplitude over camera pixels with optional support region optimization.

For each pixel in the specified region, integrates the PSF amplitude over the pixel by a
Gauss-Legendre rule with `sampling` points per axis. Returns a unit-photon field: emitter photons are ignored.
Squaring a pixel-integrated field is not pixel-integrated intensity.
Automatically handles z-coordinate if both PSF and emitter support it.

# Arguments
- `psf::AbstractPSF`: Point spread function to integrate
- `pixel_edges_x::AbstractVector`: X-coordinate edges of pixels in microns
- `pixel_edges_y::AbstractVector`: Y-coordinate edges of pixels in microns
- `emitter::AbstractEmitter`: Emitter with position in microns relative to camera
- `support`: Region to calculate (default: Inf = full image)
  - If Real: half the side of a square around the emitter, in microns
  - If Tuple: explicit (x_min, x_max, y_min, y_max) in microns
- `sampling::Union{Nothing,Integer}=nothing`: Gauss-Legendre points per pixel axis; `nothing`
  chooses enough of them for the PSF and pixel size, at least 3
- `threaded::Bool=true`: Whether to use multi-threading for integration

# Returns
- `Array{Complex{T}}`: Integrated complex amplitudes, `[y, x]`, or `[y, x, 2]` for a vector PSF's two field components; T is the type of `emitter.photons`, or floating point for an integer count
- Array is indexed as [y,x] with [1,1] at top-left pixel
- Values are not normalized to preserve complex amplitude relationships

# Notes
- For coherent calculations, use this function instead of `integrate_pixels`
- Return type is complex to support PSFs with phase information
- For pixel-integrated intensity, use `integrate_pixels`.

See also: [`integrate_pixels`](@ref), [`AbstractPSF`](@ref)
"""
function integrate_pixels_amplitude(
    psf::AbstractPSF,
    pixel_edges_x::AbstractVector,
    pixel_edges_y::AbstractVector,
    emitter::AbstractEmitter;
    support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
)
    _check_amplitude_integration(psf, support)
    output_dims = _amplitude_output_dims(psf)
    T = Complex{_photon_result_type(typeof(emitter.photons))}
    
    # Get pixel indices for the support region
    i_range, j_range = get_pixel_indices(pixel_edges_x, pixel_edges_y, emitter, support)
    
    # Allocate result for the full domain
    nx_full = length(pixel_edges_x) - 1
    ny_full = length(pixel_edges_y) - 1
    result_full = zeros(T, ny_full, nx_full, output_dims...)
    
    # Check if ranges are empty (emitter too far from camera or support too small)
    if isempty(i_range) || isempty(j_range)
        # Emitter is outside the camera's field of view with this support region
        # Return zeros (no contribution)
        return result_full
    end
    
    # Create views of the pixel edges for the region
    edges_x_view = view(pixel_edges_x, minimum(i_range):maximum(i_range)+1)
    edges_y_view = view(pixel_edges_y, minimum(j_range):maximum(j_range)+1)
    
    # Create view of the result for the region
    result_view = view(result_full, j_range, i_range,
        ntuple(_ -> Colon(), length(output_dims))...)
    
    # Call in-place function on the views
    integrate_pixels_amplitude!(
        result_view,
        psf,
        edges_x_view,
        edges_y_view,
        emitter;
        _given(sampling)...,
        threaded=threaded
    )
    
    return result_full
end

"""
    integrate_pixels_amplitude(
        psf::AbstractPSF, 
        camera::AbstractCamera, 
        emitter::AbstractEmitter;
        support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    )

Integrate PSF complex amplitude over camera pixels with optional support region optimization.

This version takes a camera object instead of explicit pixel edges.

# Arguments
- `psf::AbstractPSF`: Point spread function to integrate
- `camera::AbstractCamera`: Camera geometry defining pixel edges in microns
- `emitter::AbstractEmitter`: Emitter with position in microns relative to camera
- `support`: Region to calculate (default: Inf = full image)
  - If Real: half the side of a square around the emitter, in microns
  - If Tuple: explicit (x_min, x_max, y_min, y_max) in microns
- `sampling::Union{Nothing,Integer}=nothing`: Gauss-Legendre points per pixel axis; `nothing`
  chooses enough of them for the PSF and pixel size, at least 3
- `threaded::Bool=true`: Whether to use multi-threading for integration

# Returns
- Matrix of complex amplitudes
- Array indices start at [1,1] for top-left pixel

See also: [`integrate_pixels`](@ref), [`AbstractPSF`](@ref)

This returns a unit-photon field: emitter photons are ignored. Squaring a
pixel-integrated field is not pixel-integrated intensity; use `integrate_pixels`
for intensity images.
"""
function integrate_pixels_amplitude(
    psf::AbstractPSF,
    camera::AbstractCamera,
    emitter::AbstractEmitter;
    support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
)
    # Delegate to the version that takes pixel edges
    return integrate_pixels_amplitude(
        psf,
        camera.pixel_edges_x,
        camera.pixel_edges_y,
        emitter;
        support=support,
        _given(sampling)...,
        threaded=threaded
    )
end