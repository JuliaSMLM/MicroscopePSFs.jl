# src/integration/integration_core.jl

#=
PSF and Emitter Trait System
This allows automatic detection of PSF capabilities and emitter properties
=#

"""
    supports_3d(psf_type::Type{<:AbstractPSF}) -> Bool

Check if a PSF type supports 3D evaluation via psf(x, y, z).
"""
supports_3d(::Type{<:AbstractPSF}) = false
supports_3d(::Type{<:Abstract3DPSF}) = true

# Shared amplitude shape and validation for every pixel integration entry point.
_amplitude_output_dims(::AbstractPSF) = ()
_check_amplitude_integration(::AbstractPSF, support) = nothing

# Special case for SplinePSF - depends on whether z_range is defined
supports_3d(::Type{SplinePSF{T,IT}}) where {T,IT} = true  # We'll check the actual instance

# For actual PSF instances
supports_3d(psf::P) where P <: AbstractPSF = supports_3d(typeof(psf))
supports_3d(psf::SplinePSF) = psf.z_range !== nothing

"""
    has_z_coordinate(emitter_type::Type{<:AbstractEmitter}) -> Bool

Check if an emitter type has a z-coordinate field.
"""
# Define a single method with a type parameter and conditional logic inside
function has_z_coordinate(::Type{E}) where E <: AbstractEmitter
    hasfield(E, :z)
end

# Method for actual emitter instances
has_z_coordinate(emitter::E) where E <: AbstractEmitter = has_z_coordinate(typeof(emitter))

"""
    get_pixel_indices(
        pixel_edges_x::AbstractVector,
        pixel_edges_y::AbstractVector,
        emitter::AbstractEmitter,
        support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}}
    ) -> Tuple{UnitRange{Int},UnitRange{Int}}

Get the pixel indices that overlap with the support region.

# Arguments
- `pixel_edges_x`, `pixel_edges_y`: Arrays defining pixel edge coordinates
- `emitter`: Emitter with position information
- `support`: Region of interest, either half the side of a square around the emitter or explicit
  bounds (x_min, x_max, y_min, y_max)

# Returns
- Tuple of (i_range, j_range) with pixel indices that cover the support region
  If the support region doesn't overlap with the camera, returns empty ranges
  A square around an emitter at `NaN` covers the full image, which is then `NaN`
"""
function get_pixel_indices(
    pixel_edges_x::AbstractVector,
    pixel_edges_y::AbstractVector,
    emitter::AbstractEmitter,
    support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}}
)
    if support isa Real
        # Convert to rectangular region
        if isinf(support) || isnan(emitter.x) || isnan(emitter.y)
            # Use full grid
            return 1:length(pixel_edges_x)-1, 1:length(pixel_edges_y)-1
        else
            # Define region around emitter; integer positions and sizes become floating
            # point first, so the bounds cannot wrap.
            x₀, y₀ = _float_coordinate(emitter.x), _float_coordinate(emitter.y)
            half = _float_coordinate(support)
            x_min = x₀ - half
            x_max = x₀ + half
            y_min = y₀ - half
            y_max = y₀ + half
        end
    else
        # Explicit region provided as tuple
        x_min, x_max, y_min, y_max = support
    end
    
    i_range = _overlapped_pixels(pixel_edges_x, x_min, x_max)
    j_range = _overlapped_pixels(pixel_edges_y, y_min, y_max)
    return isempty(i_range) || isempty(j_range) ? (1:0, 1:0) : (i_range, j_range)
end

# Pixels of one axis with a part between lo and hi.
function _overlapped_pixels(edges, lo, hi)
    n = length(edges) - 1
    if _primal(first(edges)) > _primal(last(edges))    # edges that run downward
        pixels = _overlapped_pixels(reverse(edges), lo, hi)
        return (n + 1 - last(pixels)):(n + 1 - first(pixels))
    end
    # Upper bounds are edge indices; touching an edge does not overlap a pixel.
    least = max(1, searchsortedlast(edges, lo; by=_primal))
    most = min(n, searchsortedfirst(edges, hi; by=_primal) - 1)
    return _primal(lo) >= _primal(hi) ? (1:0) : (least:most)
end

# Gauss-Legendre points and weights on [-1, 1], from the eigenvectors of the symmetric
# tridiagonal matrix of the Legendre recurrence (Golub and Welsch, Math. Comp. 23, 221, 1969).
function _gauss_legendre(n::Integer)
    β = [k / sqrt(4k^2 - 1) for k in 1:(n - 1)]
    points, vectors = eigen(SymTridiagonal(zeros(n), β))
    weights = 2 .* abs2.(vectors[1, :])
    return (points .- reverse(points)) ./ 2, (weights .+ reverse(weights)) ./ 2
end

const _GAUSS_LEGENDRE = [_gauss_legendre(n) for n in 1:32]

function _gauss_rule(n::Integer)
    n >= 1 || throw(ArgumentError("sampling=$n; use at least 1 point per pixel axis"))
    return n <= length(_GAUSS_LEGENDRE) ? _GAUSS_LEGENDRE[n] : _gauss_legendre(n)
end

# Lateral length that sets how fast an intensity can vary: λ/NA for a pupil model, whose
# intensity holds no spatial frequency above 2NA/λ, and two steps for a spline table, whose
# images are exact and take no points, but not the square root that stands for its field.
_lateral_scale(::AbstractPSF) = Inf
_lateral_scale(psf::Union{AiryPSF,ScalarPSF,VectorPSF}) = psf.λ / psf.nₐ
_lateral_scale(psf::SplinePSF) = 2 * min(abs(step(psf.x_range)), abs(step(psf.y_range)))

# Points per axis that integrate a PSF over a pixel to about 0.1 percent of the brightest
# pixel. The error of the rule depends only on the pixel width in units of λ/NA.
function _points_needed(psf::AbstractPSF, width)
    needed = 1.4 + 4 * width / _lateral_scale(psf)
    return isfinite(needed) ? max(ceil(needed - 1e-6), 3.0) : 3.0
end
function _points_per_axis(::Nothing, psf::AbstractPSF, width)
    needed, most = _points_needed(psf, width), length(_GAUSS_LEGENDRE)
    needed > most && !_is_table(psf) && @warn "Pixels $width μm wide are too coarse for $most points per axis " *
        "to integrate this PSF; use smaller pixels and sum them" maxlog = 1
    return Int(min(needed, most))
end
# With half the points it needs a rule is off by a percent or more, and by 20 percent for coarser
# pixels, in the total light too. One point is left alone: it asks for the pixel center, as a stack
# of pixel values needs.
function _points_per_axis(sampling::Integer, psf::AbstractPSF, width)
    needed = _points_needed(psf, width)
    1 < sampling <= needed / 2 && !_is_table(psf) && @warn "sampling=$sampling is too few points for pixels " *
        "$(round(width; sigdigits=3)) μm wide with this PSF: pixel values are off by a percent or " *
        "more, and for wider pixels so is the light in the image. Omit sampling to choose enough" maxlog = 1
    return sampling
end
_is_table(::AbstractPSF) = false
_is_table(::SplinePSF) = true
# The keyword as the caller gave it, or none: a PSF type of the user's own may have an
# `integrate_pixels!` whose `sampling` takes an integer only.
_given(::Nothing) = (;)
_given(sampling::Integer) = (; sampling)
_widest_pixel(edges) = maximum(
    i -> abs(Float64(_primal(_float_coordinate(edges[i + 1]) - _float_coordinate(edges[i])))),
    1:(length(edges) - 1); init = 0.0)

"""
    _check_emitter(psf::AbstractPSF, emitter::AbstractEmitter)

Refuse an emitter that `psf` cannot image, before any pixel is computed: one below the
depths of the PSF, or a dipole that is not the PSF's. Warn of one outside the depths of a table.
"""
function _check_emitter(psf::AbstractPSF, emitter::AbstractEmitter)
    supports_3d(psf) && has_z_coordinate(emitter) &&
        _check_depth(emitter.z, _lowest_depth(psf))
    _check_table_depth(psf, emitter)
    _check_dipole(psf, emitter)
    return nothing
end
# Only a table is dark at some depths. `dz` is the shift of the planes it is seen through.
_check_table_depth(::AbstractPSF, ::AbstractEmitter, dz=0) = nothing

# Smallest emitter z a PSF can evaluate. Only a VectorPSF whose NA exceeds the sample index
# has one: its waves past the critical angle decay away from the coverslip, so below it they grow
# and make light. Labels on the coverslip have depths that scatter around 0, by their size or by the
# noise of a fit, so depths to λ/30 below it are imaged, 20 nm at 0.6 μm. The right image has the focus
# of the depth z and the light of the coverslip, `PlanePSF(psf; dz=z)` at 0. Against it, in water and
# with pixels of 0.1 μm, 95 percent of images of ten labels that scatter by 5 nm are within 0.6 percent
# of the brightest pixel at NA 1.4 and 1.8 percent at NA 1.49. One emitter at the limit is off by up to 3
# and 9 percent.
_lowest_depth(::AbstractPSF) = -Inf
_lowest_depth(psf::VectorPSF) = _lowest_depth(psf.nₐ, psf.λ, psf.n_medium)
_lowest_depth(nₐ::Real, λ::Real, n_medium::Real) =
    nₐ > n_medium && !_same_optics(nₐ, n_medium) ? -Float64(_primal(λ)) / 30 : -Inf

# How fast the light at the edge of the aperture falls with the depth above that coverslip, per
# micron, and 0 for a PSF that has none.
_coverslip_decay(::AbstractPSF) = 0.0
_coverslip_decay(psf::VectorPSF) = isfinite(_lowest_depth(psf)) ?
    4π * sqrt(Float64(psf.nₐ)^2 - Float64(psf.n_medium)^2) / psf.λ : 0.0

function _check_depth(z, lowest)
    _primal(z) < lowest && _refuse_depth("Emitter z=$z μm is", "", lowest)
    return nothing
end
_refuse_depth(who, how_deep, lowest) = throw(ArgumentError(
    "$who more than $(round(-lowest; sigdigits=2)) μm below the coverslip, z = 0$how_deep. This " *
    "VectorPSF has an NA above n_medium, and its waves past the critical angle grow without bound " *
    "there: the image would hold more light than was emitted. z is the depth above the coverslip; " *
    "to move the focal plane, use z_stage"))
# The same for many emitters, before any is imaged: how many are too deep, and how deep.
function _check_depths(psf::AbstractPSF, emitters)
    lowest = _lowest_depth(psf)
    isfinite(lowest) && length(emitters) > 1 || return nothing
    depths = [_primal(e.z) for e in emitters if has_z_coordinate(e) && _primal(e.z) < lowest]
    isempty(depths) || _refuse_depth("$(length(depths)) of $(length(emitters)) emitters are",
        ", the deepest at z=$(minimum(depths)) μm", lowest)
    return nothing
end

# Orientation of the fixed dipole a PSF models, nothing for a rotating dipole, and missing for a
# PSF that does not say: a scalar model, a table, or a type defined outside the package.
_psf_dipole(::AbstractPSF) = missing
_check_dipole(psf::AbstractPSF, emitter::AbstractEmitter) =
    _check_dipole(psf, emitter, dipole_moments(emitter))
_check_dipole(::AbstractPSF, ::AbstractEmitter, ::Nothing) = nothing
function _check_dipole(psf::AbstractPSF, emitter::AbstractEmitter, own::DipoleMoments)
    if supports_dipoles(psf)
        has_z_coordinate(emitter) || !supports_3d(psf) || throw(ArgumentError(
            "An emitter with a direction requires a z-coordinate for this PSF"))
        return nothing
    end
    model = _psf_dipole(psf)
    if ismissing(model) || isnothing(model)
        _turns_freely(own) && return nothing
        emitter isa DipoleEmitter3D || throw(ArgumentError("This emitter has a direction, and this " *
            "PSF has one image for every dye. Use a VectorPSF made without a dipole, or a " *
            "DipoleSplinePSF made from it"))
        @warn "This PSF does not say which dipole it models, so the orientation of a " *
            "DipoleEmitter3D is not used. The image is right if the PSF was made for that " *
            "orientation, as a SplinePSF of a fixed dipole is; otherwise use a VectorPSF made " *
            "without a dipole, or a DipoleSplinePSF made from it" _id = (:dipole, objectid(psf)) maxlog = 1
        return nothing
    end
    # The average square of the component across the PSF's dipole p: the squared sine of the angle
    # between two fixed dipoles, whichever ends they show, and more for one that wobbles. An angle of
    # 1e-3, more than a rounded orientation has, moves an image by 0.1 percent of its peak.
    xx, yy, zz, xy, xz, yz = map(m -> Float64(_primal(m)), (own.xx, own.yy, own.zz, own.xy, own.xz, own.yz))
    p = map(c -> Float64(_primal(c)), (model.px, model.py, model.pz))
    x², y², z² = p .^ 2
    across = (xx * (y² + z²) + yy * (x² + z²) + zz * (x² + y²) -
        2 * (xy * p[1] * p[2] + xz * p[1] * p[3] + yz * p[2] * p[3])) / (x² + y² + z²)
    across <= 1.000001e-6 || throw(ArgumentError(
        "The emitter's dipole" * (emitter isa DipoleEmitter3D ? " $((emitter.dipole.px,
            emitter.dipole.py, emitter.dipole.pz)) with constraint $(emitter.constraint)" : "") *
        " is not the PSF's, which is fixed along $p, and the image is the PSF's. Use a VectorPSF made " *
        "without a dipole, or a DipoleSplinePSF made from it"))
    return nothing
end

# Element type of the image of an emitter: that of its photons, or one that also holds the derivatives
# of its direction. The first of several emitters sets the precision for all.
_image_type(emitter::AbstractEmitter) =
    _image_type(_photon_result_type(typeof(emitter.photons)), dipole_moments(emitter))
_image_type(::Type{T}, moments) where {T} = T
_image_type(::Type{T}, ::DipoleMoments{S}) where {T,S} = _with_derivatives(T, S)
_with_derivatives(::Type{T}, ::Type{S}) where {T,S} = S <: AbstractFloat ? T : promote_type(T, S)
function _image_type(emitters::AbstractVector)
    T = _image_type(first(emitters))
    isconcretetype(eltype(emitters)) && return T
    return foldl((T, e) -> _with_derivatives(T, _image_type(e)), emitters; init=T)
end

"""
    _integrate_pixels_core!(
        result::AbstractArray,
        pixel_edges_x::AbstractVector,
        pixel_edges_y::AbstractVector,
        func::Function,
        emitter_x::Real,
        emitter_y::Real;
        sampling::Integer=3,
        threaded::Bool=true
    )

Integrate `func` over every pixel with a Gauss-Legendre rule of `sampling` points per axis.
Supports both scalar and vector/tensor return types from the function.

# Arguments
- `result`: Pre-allocated array where integration results will be stored
- `pixel_edges_x`, `pixel_edges_y`: Arrays defining pixel edge coordinates
- `func`: Function to evaluate at PSF coordinates - can return scalar, vector, or tensor
- `emitter_x`, `emitter_y`: Emitter coordinates in same units as pixel edges
- `sampling`: Gauss-Legendre points per pixel axis; 1 is the pixel center times the area
- `threaded`: Whether to use multi-threading for integration (default: true)
  Set to false when using with automatic differentiation frameworks

Integer pixel edges and emitter coordinates are converted to floating point first, so a
pixel width, area or offset from the emitter cannot wrap.

# Returns
- `result` array filled with integration values
"""
function _integrate_pixels_core!(
    result::AbstractArray,
    pixel_edges_x::AbstractVector,
    pixel_edges_y::AbstractVector,
    func::Function,
    emitter_x::Real,
    emitter_y::Real;
    sampling::Integer=3,
    threaded::Bool=true
)
    return _integrate_float_pixels_core!(
        result,
        _float_coordinates(pixel_edges_x),
        _float_coordinates(pixel_edges_y),
        func,
        _float_coordinate(emitter_x),
        _float_coordinate(emitter_y),
        _gauss_rule(sampling),
        threaded
    )
end

function _check_result_size(result, nx, ny)
    if result isa AbstractMatrix
        # For 2D result (scalar return case)
        size(result) == (ny, nx) || 
            throw(DimensionMismatch("Result array dimensions $(size(result)) do not match expected ($ny, $nx)"))
    elseif result isa AbstractArray{<:Any,3}
        # For 3D result (vector return case)
        size(result)[1:2] == (ny, nx) || 
            throw(DimensionMismatch("First two dimensions of result $(size(result)[1:2]) do not match expected ($ny, $nx)"))
    else
        throw(ArgumentError("Unsupported result array type: $(typeof(result))"))
    end
    return nothing
end

# The integration itself; integer coordinates have already been converted.
function _integrate_float_pixels_core!(
    result::AbstractArray,
    pixel_edges_x::AbstractVector,
    pixel_edges_y::AbstractVector,
    func::Function,
    emitter_x::Real,
    emitter_y::Real,
    rule,
    threaded::Bool
)
    nx = length(pixel_edges_x) - 1
    ny = length(pixel_edges_y) - 1
    _check_result_size(result, nx, ny)

    function process_pixel(ix, iy)
        value = _pixel_integral(func, pixel_edges_x[ix], pixel_edges_x[ix + 1],
            pixel_edges_y[iy], pixel_edges_y[iy + 1], emitter_x, emitter_y, rule...)
        _store_pixel!(result, iy, ix, value)
        return nothing
    end
    
    # Apply with or without threading
    if threaded
        Threads.@threads for ix in 1:nx
            for iy in 1:ny
                process_pixel(ix, iy)
            end
        end
    else
        for ix in 1:nx
            for iy in 1:ny
                process_pixel(ix, iy)
            end
        end
    end
    
    return result
end

# Points and weights take the type of the coordinates, so a Float32 image stays Float32.
function _pixel_integral(func, x₁, x₂, y₁, y₂, emitter_x, emitter_y, points, weights)
    x_mid, y_mid = (x₁ + x₂) / 2, (y₁ + y₂) / 2
    x_half, y_half = (x₂ - x₁) / 2, (y₂ - y₁) / 2
    function term(i, j)
        x = x_mid + oftype(x_half, points[i]) * x_half
        y = y_mid + oftype(y_half, points[j]) * y_half
        # Edges that run downward, as of a mirrored camera, have pixels of positive area too.
        area = (oftype(x_half, weights[i]) * abs(x_half)) * (oftype(y_half, weights[j]) * abs(y_half))
        return func(x - emitter_x, y - emitter_y) .* area
    end
    total = term(1, 1)
    for i in eachindex(points), j in eachindex(points)
        i == j == 1 && continue
        total = total .+ term(i, j)
    end
    return total
end

_store_pixel!(result, iy, ix, value::Number) = (result[iy, ix] = value)
_store_pixel!(result, iy, ix, value) = (result[iy, ix, :] .= value)

"""
    _integrate_pixels_generic!(
        result::AbstractArray,
        psf::AbstractPSF,
        pixel_edges_x::AbstractVector,
        pixel_edges_y::AbstractVector,
        emitter::AbstractEmitter,
        f::Function;
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    )

Generic wrapper for PSF integration that handles coordinate systems and validation.
Automatically handles z-coordinates when both PSF and emitter support them.
Supports functions that return either scalars or vectors/tensors.

# Arguments
- `result`: Pre-allocated array where results will be stored
- `psf`: Point spread function to integrate
- `pixel_edges_x`, `pixel_edges_y`: Arrays defining pixel edge coordinates
- `emitter`: Emitter with position information
- `f`: What to integrate, `_intensity` or `amplitude`
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Whether to use multi-threading for integration (default: true)

# Returns
- `result` array filled with integration values
"""
function _integrate_pixels_generic!(
    result::AbstractArray,
    psf::AbstractPSF,
    pixel_edges_x::AbstractVector,
    pixel_edges_y::AbstractVector,
    emitter::AbstractEmitter,
    f::Function;
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
)
    _check_emitter(psf, emitter)
    moments = f === _intensity ? dipole_moments(emitter) : nothing
    weighted = !isnothing(moments) && _takes_weights(psf, moments)
    if supports_3d(psf) && has_z_coordinate(emitter)
        # Two calls, and not one with a number of weights that is known at run time only: Enzyme's
        # reverse mode fails on that.
        !isnothing(moments) && weighted && return _integrate_pixels_at!(result, f, psf,
            pixel_edges_x, pixel_edges_y, emitter.x, emitter.y, sampling, threaded,
            _float_coordinate(emitter.z), _mixing(moments)...)
        # An integer z becomes floating point, as the lateral coordinates do.
        return _integrate_pixels_at!(result, f, psf, pixel_edges_x, pixel_edges_y,
            emitter.x, emitter.y, sampling, threaded, _float_coordinate(emitter.z))
    end
    return _integrate_pixels_at!(result, f, psf, pixel_edges_x, pixel_edges_y,
        emitter.x, emitter.y, sampling, threaded)
end

# Whether `_exact_pixels!` has a method for this PSF: a table is a sum of polynomials, whose
# integral over a pixel needs no points.
_has_exact_pixels(::AbstractPSF, z::Vararg{Real}) = false
_all_finite(edges_x, edges_y, position::Vararg{Real}) =
    all(isfinite, edges_x) && all(isfinite, edges_y) && all(isfinite, position)

# Exactly where the PSF allows it, on the grid of all rule points where it has one, and point
# by point otherwise. `z` is the depth, if there is one, and may be followed by the weights of `_mixing`.
function _integrate_pixels_at!(result, f, psf, pixel_edges_x, pixel_edges_y,
        emitter_x, emitter_y, sampling, threaded, z::Vararg{Real,N}) where {N}
    if f === _intensity && sampling != 1 && _has_exact_pixels(psf, z...) &&
            _all_finite(pixel_edges_x, pixel_edges_y, emitter_x, emitter_y, z...)
        isnothing(sampling) || sampling >= 1 || _gauss_rule(sampling)    # says what is wrong
        _check_result_size(result, length(pixel_edges_x) - 1, length(pixel_edges_y) - 1)
        return _exact_pixels!(result, psf,
            _float_coordinates(pixel_edges_x), _float_coordinates(pixel_edges_y),
            _float_coordinate(emitter_x), _float_coordinate(emitter_y), z...)
    end
    points = _points_per_axis(sampling, psf,
        max(_widest_pixel(pixel_edges_x), _widest_pixel(pixel_edges_y)))
    if _on_fast_grid(psf, pixel_edges_x, pixel_edges_y, z...) &&
            isfinite(emitter_x) && isfinite(emitter_y)
        _check_result_size(result, length(pixel_edges_x) - 1, length(pixel_edges_y) - 1)
        return _integrate_grid!(result, f, psf,
            _float_coordinates(pixel_edges_x), _float_coordinates(pixel_edges_y),
            _float_coordinate(emitter_x), _float_coordinate(emitter_y), _gauss_rule(points), z...)
    end
    return _integrate_pixels_core!(result, pixel_edges_x, pixel_edges_y,
        (x, y) -> f(psf, x, y, z...), emitter_x, emitter_y; sampling=points, threaded=threaded)
end

"""
    _integrate_pixels_generic(
        psf::AbstractPSF,
        pixel_edges_x::AbstractVector,
        pixel_edges_y::AbstractVector,
        emitter::AbstractEmitter,
        f::Function,
        ::Type{T},
        output_dims=();
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    ) where T

Internal generic integration routine used by both intensity and amplitude integration.
Creates a new result array and delegates to the in-place version.
Supports both scalar and vector/tensor return types.

# Arguments
- `output_dims`: Additional dimensions for the result array beyond the basic [y,x] dimensions.
  For vector returns (e.g., [Ex, Ey]), set output_dims=(2,) for a [y,x,2] result array.
- `threaded`: Whether to use multi-threading for integration (default: true)

# Returns
- Array with dimensions [y,x] or [y,x,output_dims...] depending on the function's return type
"""
function _integrate_pixels_generic(
    psf::AbstractPSF,
    pixel_edges_x::AbstractVector,
    pixel_edges_y::AbstractVector,
    emitter::AbstractEmitter,
    f::Function,
    ::Type{T},
    output_dims=();
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
) where T
    # Get pixel dimensions
    nx = length(pixel_edges_x) - 1
    ny = length(pixel_edges_y) - 1
    
    # Allocate result array with appropriate dimensions
    if isempty(output_dims)
        # Scalar case - 2D result
        result = Array{T}(undef, ny, nx)
    else
        # Vector/tensor case - 3D or higher result
        result = Array{T}(undef, ny, nx, output_dims...)
    end
    
    # Use in-place function
    _integrate_pixels_generic!(
        result,
        psf,
        pixel_edges_x,
        pixel_edges_y,
        emitter,
        f,
        sampling=sampling,
        threaded=threaded
    )
    
    return result
end