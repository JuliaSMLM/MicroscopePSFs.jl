# src/utils.jl

"""
    is_axis_aligned(camera::AbstractCamera)

Check if camera pixel grid is aligned with coordinate axes.
Assumes IdealCamera is always axis-aligned.

Returns `true` if the camera grid is aligned with the coordinate axes.
"""
function is_axis_aligned(camera::AbstractCamera)
    return true  # IdealCamera is assumed to be axis-aligned.
end

"""
    get_pixel_size(camera::AbstractCamera)

Get the pixel size from camera geometry: the span of the edges over the number of pixels.
Assumes uniform pixel size and square pixels.

Returns the pixel size in physical units (typically microns).

# Throws
- AssertionError if pixels are not square: the sizes in x and y differ by more than 1 part in 10⁶
  and more than edges in single precision are rounded
"""
function get_pixel_size(camera::AbstractCamera)
    dx, x_rounding = _pixel_pitch(camera.pixel_edges_x)
    dy, y_rounding = _pixel_pitch(camera.pixel_edges_y)
    @assert abs(dx - dy) <= 1e-6 * abs(dx) + x_rounding + y_rounding "Non-square pixels not currently supported"
    return dx
end

# Pixel size along one axis, and how far the rounding of its two end edges can move it. Edges
# stored in double precision may have been computed in single.
function _pixel_pitch(edges)
    n = length(edges) - 1
    rounding = sum(edge -> eps(Float32(_primal(edge))), (first(edges), last(edges)))
    return (last(edges) - first(edges)) / n, rounding / n
end

"""
    get_pixel_centers(camera::AbstractCamera)

Get arrays of pixel center coordinates from camera geometry.

Returns a tuple of (xcenters, ycenters) where each array contains
the center coordinates of pixels in physical units.
"""
function get_pixel_centers(camera::AbstractCamera)
    xedges = camera.pixel_edges_x
    yedges = camera.pixel_edges_y
    
    xcenters = (xedges[1:end-1] .+ xedges[2:end]) ./ 2
    ycenters = (yedges[1:end-1] .+ yedges[2:end]) ./ 2
    
    return xcenters, ycenters
end

# This one might stay internal as it's mainly for debugging
"""
    _check_normalization(values; tol=1e-6)

Internal function to verify array sums to 1 within tolerance.
"""
function _check_normalization(values; tol=1e-6)
    s = sum(values)
    if abs(s - 1) > tol
        @warn "Values not normalized, sum = $s"
    end
    return s
end

# Widen a narrow number before it is squared, so the square cannot underflow, overflow or
# wrap: Float16 and Float32 go to Float64, integers to floating point. Everything else,
# Float64, BigFloat and ForwardDiff duals included, passes through unchanged.
_widen_for_square(x::Union{Float16, Float32}) = Float64(x)
_widen_for_square(x::Integer) = float(x)
_widen_for_square(x::Real) = x

# Pixel integration converts integer and rational pixel edges and emitter coordinates to
# floating point before any arithmetic, so a difference, width or area cannot wrap or overflow.
# Floating-point and dual values pass through unchanged, and a floating-point vector is
# returned as is.
_float_coordinate(x::Union{Integer,Rational}) = float(x)
_float_coordinate(x::Real) = x
_float_coordinates(v::AbstractVector{<:AbstractFloat}) = v
_float_coordinates(v::AbstractVector{<:Union{Integer,Rational}}) = float.(v)
_float_coordinates(v::AbstractVector) =
    any(x -> x isa Union{Integer,Rational}, v) ? map(_float_coordinate, v) : v

# Element type of an allocated photon image: an integer or rational count gives floating point,
# since pixel values are fractions of it; any other type is kept.
_photon_result_type(::Type{T}) where {T <: Union{Integer,Rational}} = float(T)
_photon_result_type(::Type{T}) where {T} = T

# Export the public functions
export get_pixel_size, get_pixel_centers, is_axis_aligned