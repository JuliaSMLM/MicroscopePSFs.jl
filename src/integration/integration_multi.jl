# src/integration/integration_multi.jl

"""
    integrate_pixels(
        psf::AbstractPSF,
        pixel_edges_x::AbstractVector,
        pixel_edges_y::AbstractVector,
        emitters::Vector{<:AbstractEmitter};
        support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    )

Integrate PSF intensity over camera pixels for multiple emitters with optional support region optimization.

# Arguments
- `psf`: Point spread function to integrate
- `pixel_edges_x`, `pixel_edges_y`: Arrays defining pixel edge coordinates
- `emitters`: Vector of emitters with position information
- `support`: Region to calculate for each emitter (default: Inf = full image)
  - If Real: half the side of a square around each emitter, in microns
  - If Tuple: explicit (x_min, x_max, y_min, y_max) in microns (fixed region for all emitters)
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Whether to use multi-threading for integration (default: true)
  Set to false when using with automatic differentiation frameworks

# Returns
- Array of integrated PSF intensities with dimensions matching the camera
- Values represent actual photon counts from all emitters

# Notes
- Results are the sum of individual emitter contributions (incoherent addition)
- For coherent addition, use `integrate_pixels_amplitude` and sum complex amplitudes
"""
function integrate_pixels(
    psf::AbstractPSF,
    pixel_edges_x::AbstractVector,
    pixel_edges_y::AbstractVector,
    emitters::Vector{<:AbstractEmitter};
    support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
)
    # Return zeros if no emitters
    isempty(emitters) && return zeros(Float64, length(pixel_edges_y)-1, length(pixel_edges_x)-1)
    _check_depths(psf, emitters)
    
    # Determine result type from first emitter (promotion will happen automatically)
    T = _photon_result_type(typeof(emitters[1].photons))
    
    # Allocate result array for the full domain
    nx = length(pixel_edges_x) - 1
    ny = length(pixel_edges_y) - 1
    result = zeros(T, ny, nx)
    
    # Process each emitter by calling the single emitter version and accumulating results
    for emitter in emitters
        # Get the contribution from this emitter
        emitter_result = integrate_pixels(
            psf,
            pixel_edges_x,
            pixel_edges_y,
            emitter;
            support=support,
            _given(sampling)...,
            threaded=threaded
        )
        
        # Add to the result
        result .+= emitter_result
    end
    
    return result
end

"""
    integrate_pixels(
        psf::AbstractPSF,
        camera::AbstractCamera,
        emitters::Vector{<:AbstractEmitter};
        support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    )

Integrate PSF intensity over camera pixels for multiple emitters with optional support region optimization.
This version takes a camera object instead of explicit pixel edges.

# Arguments
- `psf`: Point spread function to integrate
- `camera`: Camera geometry defining pixel edges
- `emitters`: Vector of emitters with position information
- `support`: Region to calculate for each emitter (default: Inf = full image)
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Whether to use multi-threading for integration (default: true)

# Returns
- Array of integrated PSF intensities with dimensions matching the camera
- Values represent actual photon counts from all emitters
"""
function integrate_pixels(
    psf::AbstractPSF,
    camera::AbstractCamera,
    emitters::Vector{<:AbstractEmitter};
    support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
)
    # Delegate to the version that takes pixel edges
    return integrate_pixels(
        psf,
        camera.pixel_edges_x,
        camera.pixel_edges_y,
        emitters;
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
        emitters::Vector{<:AbstractEmitter};
        support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    )

Integrate PSF complex amplitude over camera pixels for multiple emitters with optional support region optimization.

# Arguments
- `psf`: Point spread function to integrate
- `pixel_edges_x`, `pixel_edges_y`: Arrays defining pixel edge coordinates
- `emitters`: Vector of emitters with position information
- `support`: Region to calculate for each emitter (default: Inf = full image)
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Whether to use multi-threading for integration (default: true)

# Returns
- Array of integrated complex amplitudes
- Values represent coherently summed field contributions

# Notes
- Results are the coherent sum of individual emitter field contributions.
- `abs2` of this sum is not the image of mutually incoherent emitters;
  use `integrate_pixels` for their image.
- Returns a unit-photon field for each emitter; emitter photons are ignored.
- Squaring a pixel-integrated field is not pixel-integrated intensity.
- For incoherent photon counts, use `integrate_pixels`.
"""
function integrate_pixels_amplitude(
    psf::AbstractPSF,
    pixel_edges_x::AbstractVector,
    pixel_edges_y::AbstractVector,
    emitters::Vector{<:AbstractEmitter};
    support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
)
    _check_amplitude_integration(psf, support)
    _check_depths(psf, emitters)
    T = isempty(emitters) ? Complex{Float64} :
        Complex{_photon_result_type(typeof(first(emitters).photons))}
    result = zeros(T, length(pixel_edges_y) - 1, length(pixel_edges_x) - 1,
        _amplitude_output_dims(psf)...)

    # Process each emitter by calling the single emitter version and accumulating results
    for emitter in emitters
        # Get the contribution from this emitter
        emitter_result = integrate_pixels_amplitude(
            psf,
            pixel_edges_x,
            pixel_edges_y,
            emitter;
            support=support,
            _given(sampling)...,
            threaded=threaded
        )
        
        # Add to the result
        result .+= emitter_result
    end
    
    return result
end

"""
    integrate_pixels_amplitude(
        psf::AbstractPSF,
        camera::AbstractCamera,
        emitters::Vector{<:AbstractEmitter};
        support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    )

Integrate PSF complex amplitude over camera pixels for multiple emitters with optional support region optimization.
This version takes a camera object instead of explicit pixel edges.

# Arguments
- `psf`: Point spread function to integrate
- `camera`: Camera geometry defining pixel edges
- `emitters`: Vector of emitters with position information
- `support`: Region to calculate for each emitter (default: Inf = full image)
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Whether to use multi-threading for integration (default: true)

# Returns
- Array of integrated complex amplitudes
- Values represent coherently summed field contributions

The result is the coherent sum of the emitters' unit-photon fields; emitter
photons are ignored. Its `abs2` is not the image of mutually incoherent emitters;
use `integrate_pixels` for their image. Squaring a pixel-integrated field is not
pixel-integrated intensity.
"""
function integrate_pixels_amplitude(
    psf::AbstractPSF,
    camera::AbstractCamera,
    emitters::Vector{<:AbstractEmitter};
    support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
)
    # Delegate to the version that takes pixel edges
    return integrate_pixels_amplitude(
        psf,
        camera.pixel_edges_x,
        camera.pixel_edges_y,
        emitters;
        support=support,
        _given(sampling)...,
        threaded=threaded
    )
end