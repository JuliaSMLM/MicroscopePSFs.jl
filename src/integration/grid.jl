# src/integration/grid.jl

# A PSF at every point of a rectangular grid: a plane of a spline table, or the points of the
# pixel rule on a camera, where all pixels of a column share their x and all of a row their y.
# The sums behind a table and a pupil split into a factor in x and one in y, so a whole grid
# costs far less than its points one by one. The values are the same up to rounding.

_intensity(psf::AbstractPSF, r::Vararg{Real}) = psf(r...)

"""
    _psf_grid(f, psf, xs, ys, z...)

Values of `f`, which is `_intensity` or `amplitude`, at the points `(x, y, z...)` of a grid,
[y, x]. Read them with `_column(grid, i)`, one x at a time.
"""
function _psf_grid(f, psf::AbstractPSF, xs, ys, z::Vararg{Real})
    _on_fast_grid(psf, xs, ys, z...) && return _separable_grid(f, psf, xs, ys, z...)
    return [f(psf, x, y, z...) for y in ys, x in xs]
end

# Whether `_separable_grid` and `_lateral_limits` have methods for this PSF. A coordinate that
# is not finite is left to the evaluation of single points, which says what it gives.
_separates(::AbstractPSF, z::Vararg{Real}) = false
_on_fast_grid(psf, xs, ys, z::Vararg{Real}) =
    _separates(psf, z...) && all(isfinite, xs) && all(isfinite, ys) && all(isfinite, z)

# Values at xs[i], [y] or [y, component]. The next call may overwrite them.
_column(grid::AbstractMatrix, i) = view(grid, :, i)
_column(grid::AbstractArray{<:Any,3}, i) = view(grid, :, i, :)

# Points of the rule on every pixel, relative to the emitter, and their weights, both
# [point, pixel], by the arithmetic of `_pixel_integral`.
function _rule_points(edges, center, (points, weights))
    pixels = 1:(length(edges) - 1)
    half = [(edges[i + 1] - edges[i]) / 2 for i in pixels]
    at = [(edges[i] + edges[i + 1]) / 2 + oftype(half[i], p) * half[i] - center
        for p in points, i in pixels]
    return at, [oftype(half[i], w) * abs(half[i]) for w in weights, i in pixels]    # edges may run downward
end

# From the first to the last pixel with a point inside the limits.
function _lit_pixels(at, (lo, hi))
    lit(i) = any(u -> !_outside(u, lo, hi), view(at, :, i))
    i = findfirst(lit, axes(at, 2))
    return isnothing(i) ? (1:0) : (i:findlast(lit, axes(at, 2)))
end

# The pixel integrals of `_integrate_float_pixels_core!`, from the grid of all their points.
function _integrate_grid!(result, f, psf, edges_x, edges_y, center_x, center_y, rule, z...)
    fill!(result, 0)
    xs, wx = _rule_points(edges_x, center_x, rule)
    ys, wy = _rule_points(edges_y, center_y, rule)
    limits_x, limits_y = _lateral_limits(psf)
    columns, rows = _lit_pixels(xs, limits_x), _lit_pixels(ys, limits_y)
    (isempty(columns) || isempty(rows)) && return result
    grid = _separable_grid(
        f, psf, vec(view(xs, :, columns)), vec(view(ys, :, rows)), z...)
    return _sum_pixels!(result, grid, wx, wy, columns, rows)
end

function _sum_pixels!(result, grid, wx, wy, columns, rows)
    n = size(wx, 1)
    T = promote_type(eltype(grid), eltype(wx), eltype(wy))
    strip = zeros(T, n * length(rows), size(result, 3))    # a column of pixels summed over x
    for (c, i) in enumerate(columns)
        fill!(strip, 0)
        for a in 1:n
            strip .+= wx[a, i] .* _column(grid, (c - 1) * n + a)
        end
        for k in axes(strip, 2), (r, j) in enumerate(rows)
            total = zero(T)
            @inbounds for b in 1:n
                total += wy[b, j] * strip[(r - 1) * n + b, k]
            end
            result[j, i, k] = total
        end
    end
    return result
end
