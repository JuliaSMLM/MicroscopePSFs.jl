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

Get the pixel size from camera geometry.
Assumes uniform pixel size and square pixels.

Returns the pixel size in physical units (typically microns).

# Throws
- AssertionError if pixels are not square: the first pixel is wider in x than in y, or in y than
  in x, by more than 1 part in 10⁶ and more than the rounding of its edges
"""
function get_pixel_size(camera::AbstractCamera)
    x, y = camera.pixel_edges_x, camera.pixel_edges_y
    dx, dy = abs(_width(x[1], x[2])), abs(_width(y[1], y[2]))
    rounding = _edge_rounding(map(_primal, (x[1], x[2], y[1], y[2]))) + _uneven(x, dx) + _uneven(y, dy)
    @assert abs(dx - dy) <= 1e-6 * abs(dx) + rounding "Non-square pixels not currently supported"
    return dx
end
# How much the pixels of an axis differ, where that is rounding: a crop moved to the origin keeps
# the rounding of where it was, and edges near the origin do not show it.
function _uneven(edges, width)
    least, most = extrema(i -> _primal(_width(edges[i], edges[i + 1])), 1:(length(edges) - 1))
    return most - least <= 1e-3 * _primal(width) ? Float64(most - least) : 0.0
end
_width(a, b) = b - a
_width(a::Integer, b::Integer) = Int(b) - Int(a)    # a narrow integer would wrap

# How far rounding can move a difference of these edges, which grows with their distance from the
# origin. Double precision may hold edges computed in single, but whole numbers are taken as exact.
_edge_rounding(edges) = sum(edge -> edge isa AbstractFloat ? Float64(eps(edge)) : 0.0, edges)
_edge_rounding(edges::NTuple{4,Float64}) =
    all(edge -> edge == Float32(edge), edges) && !all(isinteger, edges) ?
    sum(edge -> Float64(eps(Float32(edge))), edges) : sum(eps, edges)

"""
    get_pixel_centers(camera::AbstractCamera)

Get arrays of pixel center coordinates from camera geometry.

Returns a tuple of (xcenters, ycenters) where each array contains
the center coordinates of pixels in physical units.
"""
function get_pixel_centers(camera::AbstractCamera)
    xedges = _without_wrap(camera.pixel_edges_x)
    yedges = _without_wrap(camera.pixel_edges_y)
    
    xcenters = (xedges[1:end-1] .+ xedges[2:end]) ./ 2
    ycenters = (yedges[1:end-1] .+ yedges[2:end]) ./ 2
    
    return xcenters, ycenters
end

_without_wrap(edges) = edges
_without_wrap(edges::AbstractVector{<:Integer}) = float.(edges)    # the sum of two could wrap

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