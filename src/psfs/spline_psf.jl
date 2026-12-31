# src/psfs/spline_psf.jl


# --- Helper functions for PSF sampling ---

"""
    _sample_psf_3d(psf::AbstractPSF, x_range::AbstractRange, y_range::AbstractRange, z_range::AbstractRange)

Internal helper function to sample a 3D PSF on a regular grid.
Returns an array with dimensions [y, x, z] containing raw PSF values.
"""
function _sample_psf_3d(psf::AbstractPSF, x_range::AbstractRange, y_range::AbstractRange, z_range::AbstractRange)
    # Sample the PSF on the grid
    psf_stack = Array{Float64}(undef, length(y_range), length(x_range), length(z_range))
    for (iz, z) in enumerate(z_range)
        _fill_plane!(view(psf_stack, :, :, iz), _psf_grid(_intensity, psf, x_range, y_range, z))
    end
    
    # Return the raw samples without normalization
    return psf_stack
end

"""
    _sample_psf_2d(psf::AbstractPSF, x_range::AbstractRange, y_range::AbstractRange)

Internal helper function to sample a 2D PSF on a regular grid.
Returns an array with dimensions [y, x] containing raw PSF values.
"""
function _sample_psf_2d(psf::AbstractPSF, x_range::AbstractRange, y_range::AbstractRange)
    # Sample the PSF on the grid
    psf_stack = Array{Float64}(undef, length(y_range), length(x_range))
    z = supports_3d(psf) ? (0.0,) : ()
    _fill_plane!(psf_stack, _psf_grid(_intensity, psf, x_range, y_range, z...))
    
    # Return the raw samples without normalization
    return psf_stack
end

function _fill_plane!(plane, grid)
    for i in axes(plane, 2)
        plane[:, i] .= _column(grid, i)
    end
    return plane
end

# --- Light held by a table ---

# Light a unit-photon PSF puts in the whole plane at depth z, or nothing where the model has
# no simple value (4Pi fringes, analyzers, a PSF type of the user's own).
_plane_light(::AbstractPSF, z) = nothing
_plane_light(::Union{GaussianPSF,AiryPSF,ScalarPSF}, z) = 1.0
_plane_light(psf::VectorPSF, z) = sum(psf.vector_pupils) do pupil
    Float64(_vector_pupil_energy(apply_defocus!(copy(pupil), z, zero(z))))
end

_step_area(x_range, y_range) = abs(Float64(step(x_range)) * Float64(step(y_range)))

# The light on the square of a plane [y, x], as interpolation holds it: a sample on the rim stands
# for half a cell, one in a corner for a quarter.
_square_light(plane) = dot(_rim_halved(size(plane, 1)), plane, _rim_halved(size(plane, 2)))
_rim_halved(n) = [1 < i < n ? 1.0 : 0.5 for i in 1:n]

# A table drops the light outside its square. The tail of any aperture's PSF leaves about 2
# percent outside ±2 μm at NA 1.4; a tenth or more means the square cuts the spot itself.
function _warn_dropped_light(psf, stack, x_range, y_range, z_range)
    held = map(enumerate(z_range)) do (i, z)
        total = _plane_light(psf, z)
        isnothing(total) ? 1.0 : _square_light(view(stack, :, :, i)) * _step_area(x_range, y_range) / total
    end
    least, i = findmin(held)
    least < 0.9 && @warn "This spline table holds $(round(100least; digits=1)) percent of the " *
        "light at z=$(z_range[i]) μm; images lose the rest. Widen the x and y ranges to keep it"
    return nothing
end

# A measured stack in counts per pixel is off from density per μm² by its counts and by the
# pixel area. The average over planes allows 4Pi fringes and light lost with depth.
function _warn_stack_scale(stack, x_range, y_range)
    light = sum(Float64, stack) * _step_area(x_range, y_range) / size(stack, 3)
    0.25 <= light <= 4 || @warn "The planes of this stack integrate to $(round(light; sigdigits=3)), " *
        "not 1, and images scale with it. Samples are density per μm²: divide each plane by " *
        "its sum and by the area of one sample"
    return nothing
end

# --- Core constructors for 3D PSFs ---

"""
    SplinePSF(psf_stack::AbstractArray{<:Real,3}, 
              x_range::AbstractRange,
              y_range::AbstractRange,
              z_range::AbstractRange;
              order::Integer=3)

Construct a 3D SplinePSF from a PSF stack and coordinate ranges.

# Arguments
- `psf_stack`: 3D array containing the PSF data with dimensions [y, x, z], as density per
  μm²: each plane times the area of one sample sums to 1. Another scale warns.
- `x_range`: Range of uniformly spaced x coordinates in microns
- `y_range`: Range of uniformly spaced y coordinates in microns
- `z_range`: Range of uniformly spaced z coordinates in microns
- `order`: Interpolation order (default: 3 for cubic B-splines)

# Returns
- `SplinePSF`: A 3D spline interpolation of the PSF

# Examples
```julia
# Create a 3D spline from sampled intensity values
x_range = y_range = range(-2.0, 2.0, length=81)  # 81×81 lateral samples with 0.05μm spacing
z_range = range(-1.0, 1.0, length=21)            # 21 axial samples with 0.1μm spacing
psf_values = [GaussianPSF(0.15)(x, y) for y in y_range, x in x_range, z in z_range]
spline_psf = SplinePSF(psf_values, x_range, y_range, z_range)
```
"""
function SplinePSF(psf_stack::AbstractArray{<:Real,3}, 
                  x_range::AbstractRange,
                  y_range::AbstractRange,
                  z_range::AbstractRange;
                  order::Integer=3)
    _warn_stack_scale(psf_stack, x_range, y_range)
    return _table_3d(psf_stack, x_range, y_range, z_range, order)
end

# Emitters below `lowest` are outside the table; samples there only hold the spline steady.
function _table_3d(psf_stack, x_range, y_range, z_range, order, lowest=-Inf, coverslip=-Inf)
    # Convert ranges to StepRangeLen{Float64} for consistent type
    x_range_f64 = convert(StepRangeLen{Float64}, x_range)
    y_range_f64 = convert(StepRangeLen{Float64}, y_range)
    z_range_f64 = convert(StepRangeLen{Float64}, z_range)
    
    # Create a copy of the grid data to ensure we own the memory
    grid_copy = convert(Array{Float64}, copy(psf_stack))
    scaled_itp = _scaled_spline(grid_copy, order, y_range_f64, x_range_f64, z_range_f64)
    
    return SplinePSF{Float64, typeof(scaled_itp)}(
        scaled_itp, x_range_f64, y_range_f64, z_range_f64,
        Float64(first(x_range_f64)), Float64(last(x_range_f64)),
        Float64(first(y_range_f64)), Float64(last(y_range_f64)),
        max(Float64(first(z_range_f64)), lowest), Float64(last(z_range_f64)),
        grid_copy, order, _least(grid_copy), coverslip)
end

# The B-spline of the given order through the samples of `grid`, which it may keep. A fourth axis holds
# several images and is not interpolated.
function _scaled_spline(grid, order, ranges...)
    if order == 3  # Cubic interpolation (most common case)
        itp = _interpolant(grid, BSpline(Cubic(Line(OnGrid()))))
    elseif order == 1  # Linear interpolation
        itp = _interpolant(grid, BSpline(Linear()))
    elseif order == 0  # Constant interpolation
        itp = _interpolant(grid, BSpline(Constant()))
    else
        throw(ArgumentError("Interpolation order $order not supported. Use 0 (constant), 1 (linear), or 3 (cubic)"))
    end
    # The scale function expects individual ranges, not a tuple
    return scale(itp, ranges...)
end
_interpolant(grid, kind) = interpolate(grid, kind)
_interpolant(grid::AbstractArray{<:Any,4}, kind) = interpolate(grid, (kind, kind, kind, NoInterp()))

# The first plane to sample when plane i is the first at or above the coverslip, `glass`. A cubic
# spline is off by 1 to 2 percent of the peak within 1.5 steps of its first plane, so the table starts
# two planes below the coverslip, and no higher than `lowest`, the lowest depth it images. The light
# past the critical angle grows there, by exp(decay) per step, and more than exp(2) would pull the
# spline off above the coverslip too: such a table starts at the coverslip.
function _first_plane(psf, z_range, i, glass, lowest)
    rate = _coverslip_decay(psf)
    decay = rate * abs(Float64(step(z_range)))
    decay > 1.8 && z_range[i] - glass < step(z_range) && @warn "The light past the critical " *
        "angle falls by a factor of $(round(exp(decay); sigdigits=2)) per axial step of this " *
        "table, and images just above the coverslip may be off by several percent" *
        (decay < 2 ? "" : ", and emitters below it are dark") * ". Use an axial step of at most $(floor(1.4 / rate; sigdigits=2)) μm"
    below = z_range[i] > glass + _DEPTH_ROUNDING ? i - 1 : i    # the coverslip may lie between two
    return max(1, decay < 2 ? min(below - 2, searchsortedlast(z_range, lowest)) : below)
end

# A z range that reaches down to the coverslip, with the planes below it that `_first_plane` chooses
# from. Without them half of the labels on the coverslip, whose depths scatter around 0, would be dark.
function _from_below(z_range, glass, lowest)
    first(z_range) <= glass + _DEPTH_ROUNDING && last(z_range) >= glass && length(z_range) > 1 || return z_range
    more = 2 + ceil(Int, (glass - lowest) / step(z_range))
    # From its end, which leaves the planes asked for as they are, to the last digit.
    return range(; stop = last(z_range), step = step(z_range), length = length(z_range) + more)
end

# Period along z of the finest fringes of a PSF, in μm. A cubic table with 8 planes to a period is
# within 0.05 percent of the peak of a 4Pi PSF, one with 4 within 1 percent, and one with 2 is off
# by 20 percent.
_fringe_period(::AbstractPSF) = Inf

function _warn_coarse_fringes(psf, z_range)
    period = _fringe_period(psf)
    length(z_range) > 1 && step(z_range) > 1.001 * period / 4 && @warn "The fringes of this PSF " *
        "repeat every $(round(period; sigdigits=3)) μm along z, too fast for a table with an axial " *
        "step of $(step(z_range)) μm. Use a step of at most $(floor(period / 8; sigdigits=2)) μm"
    return nothing
end

# Planes from -half to half every 0.1 μm, or 8 to a fringe where that is finer. A table does not know
# its fringes, so a table made from it is as fine.
function _default_planes(psf, half)
    finest = min(_fringe_period(psf) / 8, _table_step(psf))
    return finest < 0.0999 ? range(-half, half; length=2ceil(Int, half / finest - 1e-6) + 1) :
        range(-half, half, step=0.1)
end
_planes_to(psf, half, step) =
    isnothing(step) ? _default_planes(psf, half) : range(-half, half; step)
_table_step(::AbstractPSF) = Inf
_table_step(psf::SplinePSF) = Float64(step(psf.z_range))

# A plane, or the coverslip, may be off by a picometer: a depth summed to zero rounds to beside it.
const _DEPTH_ROUNDING = 1e-6

# z of the coverslip a PSF images from, or -Inf where the depth of an emitter does not set how much
# of its light is collected.
_coverslip(psf::AbstractPSF) = isfinite(_lowest_depth(psf)) ? 0.0 : -Inf
_coverslip(psf::SplinePSF) = Float64(psf.coverslip)

# What to sample for a table, the lowest depth it images, and the lowest and highest it may sample. A
# table that has a coverslip is dark below it, where it may hold samples: it lends those to a table
# made from it. Such a table starts and ends where the samples do.
_table_source(psf::AbstractPSF) = psf, Float64(_lowest_depth(psf)), -Inf, Inf
function _table_source(psf::SplinePSF)
    supports_3d(psf) || return psf, -Inf, -Inf, Inf
    bottom = first(psf.z_range)
    whole = typeof(psf)(psf.spline, psf.x_range, psf.y_range, psf.z_range, psf.x_min, psf.x_max,
        psf.y_min, psf.y_max, bottom, psf.z_max, psf.original_grid, psf.interp_order)
    return whole, psf.z_min, bottom, psf.z_max
end

# --- Core constructors for 2D PSFs ---

"""
    SplinePSF(psf_stack::AbstractArray{<:Real,2}, 
              x_range::AbstractRange,
              y_range::AbstractRange;
              order::Integer=3)

Construct a 2D SplinePSF from a PSF stack and coordinate ranges.

# Arguments
- `psf_stack`: 2D array containing the PSF data with dimensions [y, x], as density per μm²:
  the sum times the area of one sample is 1. Another scale warns.
- `x_range`: Range of uniformly spaced x coordinates in microns
- `y_range`: Range of uniformly spaced y coordinates in microns
- `order`: Interpolation order (default: 3 for cubic B-splines)

# Returns
- `SplinePSF`: A 2D spline interpolation of the PSF

# Examples
```julia
# Create a 2D spline from an Airy PSF sampled on a grid
x_range = y_range = range(-2.0, 2.0, length=101)  # 101×101 grid with 40nm spacing
airy = AiryPSF(1.4, 0.532)  # NA=1.4, λ=532nm
psf_values = [airy(x, y) for y in y_range, x in x_range]
spline_psf = SplinePSF(psf_values, x_range, y_range)
```
"""
function SplinePSF(psf_stack::AbstractArray{<:Real,2}, 
                  x_range::AbstractRange,
                  y_range::AbstractRange;
                  order::Integer=3)
    _warn_stack_scale(psf_stack, x_range, y_range)
    return _table_2d(psf_stack, x_range, y_range, order)
end

function _table_2d(psf_stack, x_range, y_range, order)
    # Convert ranges to StepRangeLen{Float64}
    x_range_f64 = convert(StepRangeLen{Float64}, x_range)
    y_range_f64 = convert(StepRangeLen{Float64}, y_range)
    
    # Create a copy of the grid data to ensure we own the memory
    grid_copy = convert(Array{Float64}, copy(psf_stack))
    scaled_itp = _scaled_spline(grid_copy, order, y_range_f64, x_range_f64)
    
    return SplinePSF{Float64, typeof(scaled_itp)}(
        scaled_itp, x_range_f64, y_range_f64, nothing,
        Float64(first(x_range_f64)), Float64(last(x_range_f64)),
        Float64(first(y_range_f64)), Float64(last(y_range_f64)),
        zero(Float64), zero(Float64),
        grid_copy, order)
end

# --- Constructors for building from existing PSF types ---

"""
    SplinePSF(psf::AbstractPSF, 
              x_range::AbstractRange, 
              y_range::AbstractRange,
              z_range::AbstractRange;
              order::Integer=3)

Create a 3D SplinePSF by sampling an existing PSF on a regular grid.

# Arguments
- `psf`: Source PSF to sample
- `x_range`: Range of x-coordinates to sample in microns
- `y_range`: Range of y-coordinates to sample in microns
- `z_range`: Range of z-coordinates to sample in microns
- `order`: Interpolation order (default: 3 for cubic)

# Returns
- `SplinePSF`: A spline interpolation of the sampled PSF

The table is zero outside its ranges, and more than λ/30 (20 nm at 0.6 μm) below the coverslip for a
`VectorPSF` whose NA exceeds `n_medium`. Start the z range of such a table at 0 or below: it holds the
two or three samples just below the coverslip that make it accurate there, or more where λ/30 takes
more steps, and none deeper. A table made from another table keeps the planes within the depths of
that one. A plane that holds less than 90 percent of its light warns; widen `x_range` and `y_range`.

# Example
```julia
# Create a spline from a ScalarPSF over a 4 μm square and 2 μm of depth
scalar_psf = ScalarPSF(1.4, 0.532, 1.518)  # NA=1.4, λ=532nm, n=1.518
x_range = y_range = range(-2.0, 2.0, step=0.05)
z_range = range(-1.0, 1.0, step=0.1)
spline_psf = SplinePSF(scalar_psf, x_range, y_range, z_range)
```
"""
function SplinePSF(psf::AbstractPSF, 
                  x_range::AbstractRange, 
                  y_range::AbstractRange,
                  z_range::AbstractRange;
                  order::Integer=3)
    source, depths... = _table_source(psf)
    z_range, imaged = _table_planes(psf, z_range, depths...)
    psf_stack = _sample_psf_3d(source, x_range, y_range, z_range)
    _warn_dropped_light(psf, view(psf_stack, :, :, imaged), x_range, y_range, z_range[imaged])
    return _table_3d(psf_stack, x_range, y_range, z_range, order, first(depths), _coverslip(psf))
end

# The planes to sample for a table of `psf` over `z_range`, and which of them it images: see
# `_table_source` for the three depths.
function _table_planes(psf, z_range, lowest, bottom, top)
    glass = max(lowest, _coverslip(psf))
    z_range = _from_below(z_range, _coverslip(psf), lowest)
    held(z) = bottom - _DEPTH_ROUNDING <= z <= top + _DEPTH_ROUNDING
    count(held, z_range) < min(2, length(z_range)) && throw(ArgumentError("Fewer than two planes of " *
        "the z range $z_range μm are within the table to sample, which has planes from $bottom to $top μm"))
    imaged = findall(z -> held(z) && z >= glass - _DEPTH_ROUNDING, z_range)
    isempty(imaged) && throw(ArgumentError("The z range ends at $(last(z_range)) μm, below " *
        "$glass μm, the coverslip of a VectorPSF whose NA exceeds n_medium. z is the depth above " *
        "the coverslip"))
    start = max(_first_plane(psf, z_range, first(imaged), glass, lowest),
        findfirst(>=(bottom - _DEPTH_ROUNDING), z_range))
    z_range, imaged = z_range[start:last(imaged)], imaged .- (start - 1)
    _warn_coarse_fringes(psf, z_range)
    return z_range, imaged
end

"""
    SplinePSF(psf::AbstractPSF, 
              x_range::AbstractRange, 
              y_range::AbstractRange;
              order::Integer=3)

Create a 2D SplinePSF by sampling a PSF on a 2D grid (at z=0).

# Arguments
- `psf`: Source PSF to sample
- `x_range`: Range of x-coordinates to sample in microns
- `y_range`: Range of y-coordinates to sample in microns
- `order`: Interpolation order (default: 3 for cubic)

# Returns
- `SplinePSF`: A 2D spline interpolation of the sampled PSF

# Note
- For 3D PSFs, this samples at z=0 only
"""
function SplinePSF(psf::AbstractPSF, 
                  x_range::AbstractRange, 
                  y_range::AbstractRange;
                  order::Integer=3)
    # Sample the PSF on the grid (at z=0 for 3D PSFs)
    psf_stack = _sample_psf_2d(psf, x_range, y_range)
    _warn_dropped_light(psf, psf_stack, x_range, y_range, 0.0:0.0)
    
    return _table_2d(psf_stack, x_range, y_range, order)
end

# --- Convenience constructor with auto-ranges ---

"""
    SplinePSF(psf::AbstractPSF; 
              lateral_range::Float64=2.0,
              axial_range::Float64=1.0,
              lateral_step::Float64=0.05,
              axial_step::Union{Nothing,Float64}=nothing,
              order::Integer=3)

Create a SplinePSF with automatically calculated sampling ranges.

# Arguments
- `psf`: Source PSF to sample
- `lateral_range`: Half-width of lateral (xy) sampling range in microns
- `axial_range`: Half-width of axial (z) sampling range in microns. A `VectorPSF` whose NA exceeds
  `n_medium` has no image more than λ/30 below the coverslip: emitters there are outside its table,
  and dark
- `lateral_step`: Step size in microns for lateral (xy) sampling (default: 0.05µm = 50nm)
- `axial_step`: Step size in microns for axial (z) sampling (default: 0.1µm = 100nm; for a
  `FourPiPSF`, whose fringes are finer, λ/(16n) with n the index of the sample; for a table, its
  own step where that is finer)
- `order`: Interpolation order (default: 3 for cubic)

# Returns
- `SplinePSF`: Either a 2D or 3D spline PSF depending on input PSF type

# Example
```julia
# Create a spline PSF with default sampling parameters
scalar_psf = ScalarPSF(1.4, 0.532, 1.518)
spline_psf = SplinePSF(scalar_psf)  # Uses default ranges and step sizes
```
"""
function SplinePSF(psf::AbstractPSF; 
                  lateral_range::Float64=2.0,
                  axial_range::Float64=1.0,
                  lateral_step::Float64=0.05,
                  axial_step::Union{Nothing,Float64}=nothing,
                  order::Integer=3)
    # Calculate ranges with specified step size
    x_range = y_range = range(-lateral_range, lateral_range, step=lateral_step)
    
    # Use the dimension capability instead of probing evaluation exceptions.
    # Create either a 2D or 3D SplinePSF based on the input PSF
    if supports_3d(psf)
        return SplinePSF(psf, x_range, y_range, _planes_to(psf, axial_range, axial_step); order=order)
    else
        return SplinePSF(psf, x_range, y_range; order=order)
    end
end

# A coordinate on the end of a table may round to just outside, where the table is dark: 0.1 + 0.2 is
# more than 0.3. A share of 1e-5 of the table's width is allowed for that, which a camera of 512
# pixels with edges in single precision needs.
_table_limits(lo, hi) = (slack = 1e-5 * (hi - lo); (lo - slack, hi + slack))
_off_table(u, lo, hi) = _outside(u, _table_limits(lo, hi)...)

# Interpolations clamps a coordinate on an end of the table, by the sign of its derivative for a
# number of ForwardDiff, and any coordinate whose lookup rounds past the last sample. A clamped
# coordinate has no derivative, so these two move inside by a few units of rounding, derivatives
# and all: the shift is a whole number of δ, since one computed from u would cancel its derivative.
# Any other number stays, and an end sample is met exactly.
@inline function _off_the_end(u, spline, d, lo, hi)
    p, δ = _primal(u), _end_margin(lo, hi)
    lo + δ <= p <= hi - δ && return u + zero(δ)
    p === u && lo <= p <= hi && !_past_the_end(spline, d, p) && return u + zero(δ)
    return p < lo + δ ? u + (max(ceil((lo - p) / δ), 0) + 1) * δ : u - (max(ceil((p - hi) / δ), 0) + 1) * δ
end
_past_the_end(spline::ScaledInterpolation, d, p) =
    Interpolations.coordlookup(spline.ranges[d], p) > length(spline.ranges[d])
_past_the_end(spline, d, p) = false    # a table built by hand
_end_margin(lo, hi) = 4e-15 * max(abs(lo), abs(hi))

# --- Define evaluation for 3D PSF ---

"""
    (psf::SplinePSF)(x::Real, y::Real, z::Real)

Evaluate the 3D spline PSF at position (x, y, z).

# Arguments
- `x, y, z`: Coordinates in microns relative to PSF center

# Returns
- PSF intensity at the specified position

# Notes
- Returns NaN for nonfinite coordinates and 0 outside the finite PSF boundary
- Never negative for a table of non-negative samples: where cubic interpolation between them dips
  below zero, the result is 0. A table with negative samples, such as a measured stack with its
  background subtracted, is interpolated as given
- Interpolates the PSF data without rescaling it; its integral matches the original PSF as
  closely as the samples resolve it, and cutting dips off at zero adds their area

# Example
```julia
# Evaluate a 3D SplinePSF at a specific point
intensity = spline_psf(0.1, 0.2, 0.3)
```
"""
function (psf::SplinePSF)(x::Real, y::Real, z::Real)
    # Check that this is a 3D PSF
    if psf.z_range === nothing
        throw(ArgumentError("Cannot evaluate a 2D SplinePSF with 3D coordinates. Use psf(x, y) instead."))
    end

    isfinite(x) && isfinite(y) && isfinite(z) || return NaN

    # Check bounds using cached Float64 values (avoids type-instability from first/last on ranges)
    if _off_table(x, psf.x_min, psf.x_max) || _off_table(y, psf.y_min, psf.y_max) ||
       _off_table(z, psf.z_min, psf.z_max)
        return zero(Float64)
    end

    # Evaluate using the scaled interpolant.
    # Note the order: since our data is (y, x, z), we call it as (y, x, z).
    return _nonnegative(psf.spline(_off_the_end(y, psf.spline, 1, psf.y_min, psf.y_max),
        _off_the_end(x, psf.spline, 2, psf.x_min, psf.x_max),
        _off_the_end(z, psf.spline, 3, psf.z_min, psf.z_max)), psf.least)
end

# Cubic interpolation can dip below zero between samples; an intensity cannot. NaN stays NaN. A
# table with negative samples keeps them: noise around zero averages out only with both signs.
_nonnegative(v::Real, least) = ifelse(_primal(v) < least, zero(v), v)

# --- Define evaluation for 2D PSF ---

"""
    (psf::SplinePSF)(x::Real, y::Real)

Evaluate the spline PSF at position (x, y).

# Arguments
- `x, y`: Coordinates in microns relative to PSF center

# Returns
- PSF intensity at the specified position

# Notes
- For 3D PSFs, evaluates at z = 0 if in range, otherwise returns 0
- Returns NaN for nonfinite coordinates and 0 outside the finite PSF boundary
- Never negative for a table of non-negative samples: where cubic interpolation between them dips
  below zero, the result is 0. A table with negative samples, such as a measured stack with its
  background subtracted, is interpolated as given
- Interpolates the PSF data without rescaling it; its integral matches the original PSF as
  closely as the samples resolve it, and cutting dips off at zero adds their area

# Example
```julia
# Evaluate a SplinePSF at a specific point
intensity = spline_psf(0.1, 0.2)
```
"""
function (psf::SplinePSF)(x::Real, y::Real)
    psf.z_range === nothing || return psf(x, y, 0.0)
    isfinite(x) && isfinite(y) || return NaN
    # Check bounds using cached Float64 values
    if _off_table(x, psf.x_min, psf.x_max) || _off_table(y, psf.y_min, psf.y_max)
        return zero(Float64)
    end
    y = _off_the_end(y, psf.spline, 1, psf.y_min, psf.y_max)
    x = _off_the_end(x, psf.spline, 2, psf.x_min, psf.x_max)
    return _nonnegative(psf.spline(y, x), psf.least)
end

# --- Evaluation on a grid of points ---

# A table made by the constructors above: a sum of cardinal B-splines of one kind, centered on
# every coefficient. One built by hand with another boundary is evaluated point by point.
const _Nearest, _Tents, _Cubics =
    typeof(BSpline(Constant())), typeof(BSpline(Linear())), typeof(BSpline(Cubic(Line(OnGrid()))))
const _CardinalTable{N} = ScaledInterpolation{<:Any,N,<:Interpolations.BSplineInterpolation{
    <:Any,N,<:Any,<:Union{_Nearest,_Tents,_Cubics}}}

_separates(::SplinePSF{<:Any,<:_CardinalTable{2}}) = true
_separates(::SplinePSF{<:Any,<:_CardinalTable{3}}) = true
_separates(::SplinePSF{<:Any,<:_CardinalTable{3}}, ::Real) = true
_lateral_limits(psf::SplinePSF) =
    _table_limits(psf.x_min, psf.x_max), _table_limits(psf.y_min, psf.y_max)

# A table is a sum over B-spline coefficients c[l, k, m] with weights v(y)[l] v(x)[k] v(z)[m],
# L along each axis. Summed over m and l first, a coefficient column k gives one strip along y,
# which all points that touch column k share: a point then takes L products, not L^3. The L
# columns a point touches are consecutive, so the last L strips are all that is kept.
struct _SplineGrid{T,L,V,X,Y,Z,C}
    coefs::C
    x::Vector{X}                # the columns every x touches, with their weights
    y::Vector{Y}
    z::Z
    rows::UnitRange{Int}        # coefficient rows that any y touches
    dark_x::Vector{Bool}        # points outside the table, where the PSF is zero
    dark_y::Vector{Int}
    least::Float64              # a Bool here made Enzyme lose derivatives on Julia 1.10
    plane::Vector{V}            # coefficient column k summed over z, [row]
    strips::NTuple{L,Vector{V}} # and over y, [y]
    held::Vector{Int}           # the k of every strip
    values::Vector{T}
end
Base.eltype(::_SplineGrid{T}) where {T} = T

# A table is interpolated alike along y, x and z. One of several images has a fourth axis, without.
_axis_flag(flag) = flag
_axis_flag(flags::Tuple) = first(flags)

# Coefficients a coordinate touches along axis d and their weights, as Interpolations takes
# them when it evaluates one point.
function _axis_weights(spline, d, coordinates)
    nodes, flag, range = axes(spline, d), _axis_flag(Interpolations.itpflag(spline)), spline.ranges[d]
    return map(coordinates) do u
        t = clamp(Interpolations.coordlookup(range, u), first(nodes), last(nodes))
        only(Interpolations.weightedindexes(
            (Interpolations.value_weights,), (flag,), (nodes,), (t,)))
    end
end

# Whether any of them is on an end is asked once, which keeps the loop above fast.
function _axis_weights(spline, d, coordinates, lo, hi)
    δ = _end_margin(lo, hi)
    all(u -> lo + δ <= _primal(u) <= hi - δ, coordinates) &&
        return _axis_weights(spline, d, coordinates)
    return _axis_weights(
        spline, d, map(u -> _off_the_end(u, spline, d, lo, hi), coordinates))
end

function _separable_grid(::typeof(_intensity), psf::SplinePSF, xs, ys, z::Vararg{Real})
    spline = psf.spline
    # A 3D table asked for a point without z gives its plane at z = 0.
    depth = ndims(spline) == 3 && isempty(z) ? (0.0,) : z
    dark = any(z -> _off_table(z, psf.z_min, psf.z_max), depth)
    return _spline_grid(Interpolations.coefficients(spline),
        _axis_weights(spline, 2, xs, psf.x_min, psf.x_max),
        _axis_weights(spline, 1, ys, psf.y_min, psf.y_max),
        isempty(depth) ? nothing : only(_axis_weights(spline, 3, depth, psf.z_min, psf.z_max)),
        [dark || _off_table(x, psf.x_min, psf.x_max) for x in xs],
        [j for (j, y) in enumerate(ys) if _off_table(y, psf.y_min, psf.y_max)], psf.least)
end

function _spline_grid(coefs, x::Vector{<:Interpolations.WeightedAdjIndex{L}}, y, z,
        dark_x, dark_y, least) where {L}
    rows = minimum(w -> first(_touched(w)), y):maximum(w -> last(_touched(w)), y)
    V = promote_type(eltype(coefs), _weight_type(y), isnothing(z) ? Bool : _weight_type((z,)))
    T = promote_type(V, _weight_type(x))
    strips = ntuple(_ -> Vector{V}(undef, length(y)), Val(L))
    return _SplineGrid{T,L,V,eltype(x),eltype(y),typeof(z),typeof(coefs)}(
        coefs, x, y, z, rows, dark_x, dark_y, least, Vector{V}(undef, length(rows)), strips,
        fill(first(axes(coefs, 2)) - 1, L), Vector{T}(undef, length(y)))
end

const _touched, _weights = Interpolations.indextuple, Interpolations.weights
_weight_type(indexes) = eltype(_weights(first(indexes)))

function _column(grid::_SplineGrid{T,L}, i) where {T,L}
    grid.dark_x[i] && return fill!(grid.values, zero(T))
    columns, weights = _touched(grid.x[i]), _weights(grid.x[i])
    slots = mod1.(columns, L)    # all different, for consecutive columns
    for (k, slot) in zip(columns, slots)
        grid.held[slot] == k || _load_strip!(grid, k, slot)
    end
    strips = map(slot -> grid.strips[slot], slots)
    @inbounds @simd for r in eachindex(grid.values)
        grid.values[r] = _nonnegative(_weighted_sum(weights, strips, r), grid.least)
    end
    grid.values[grid.dark_y] .= zero(T)
    return grid.values
end

# In the order Interpolations sums them.
@inline _weighted_sum(weights, vectors, r) =
    sum(map((w, v) -> @inbounds(w * v[r]), weights, vectors))

function _load_strip!(grid::_SplineGrid, k, slot)
    coefs, rows, plane, strip = grid.coefs, grid.rows, grid.plane, grid.strips[slot]
    if isnothing(grid.z)
        plane .= view(coefs, rows, k)
    else
        weights = _weights(grid.z)
        slices = map(m -> view(coefs, rows, k, m), _touched(grid.z))
        @inbounds @simd for r in eachindex(plane)
            plane[r] = _weighted_sum(weights, slices, r)
        end
    end
    @inbounds for r in eachindex(strip)
        w = grid.y[r]
        strip[r] = sum(map(_touched(w), _weights(w)) do l, v
            @inbounds v * plane[l - first(rows) + 1]
        end)
    end
    grid.held[slot] = k
    return nothing
end

# --- Pixel integrals ---

# Of such a table the integral of a pixel is exact, for any step, any order and a pixel that the
# end of the table cuts.
_has_exact_pixels(::SplinePSF{<:Any,<:_CardinalTable}, z::Vararg{Real}) = true

# Half the width of one B-spline, and its integral from -∞ to u, in steps of the table.
_half_width(::_Nearest) = 0.5
_half_width(::_Tents) = 1.0
_half_width(::_Cubics) = 2.0
_area_below(flag, u) = u < 0 ? 1 - _area_right(flag, -u) : _area_right(flag, u)
_area_right(::_Nearest, u) = u < 0.5 ? 0.5 + u : one(u)
_area_right(::_Tents, u) = u < 1 ? 0.5 + u - u^2 / 2 : one(u)
_area_right(::_Cubics, u) = u < 1 ? 0.5 + u * (2 / 3 - u^2 / 3 + u^3 / 8) :
    u < 2 ? 1 - (2 - u)^4 / 24 : one(u)

# For every pixel along axis d, the coefficients whose B-splines reach into it, and in the same
# column of the matrix the integral of each over the part of the pixel inside the table.
function _pixel_weights(spline, d, edges, center, lo, hi)
    flag, range, nodes = _axis_flag(Interpolations.itpflag(spline)), spline.ranges[d],
        axes(Interpolations.coefficients(spline), d)
    width, scale = _half_width(flag), abs(Float64(step(range)))
    at = map(edges) do edge
        inside = clamp(edge - center, lo, hi)
        clamp(Interpolations.coordlookup(range, inside), 1, length(range))
    end
    touched = map(1:(length(edges) - 1)) do i
        a, b = minmax(_primal(at[i]), _primal(at[i + 1]))
        a < b || return 1:0
        max(first(nodes), floor(Int, a - width) + 1):min(last(nodes), ceil(Int, b + width) - 1)
    end
    weights = zeros(eltype(at), maximum(length, touched; init = 0), length(touched))
    for (i, columns) in enumerate(touched), (n, k) in enumerate(columns)
        weights[n, i] = scale * abs(_area_below(flag, at[i + 1] - k) - _area_below(flag, at[i] - k))
    end
    return touched, weights
end

# Summed over depth first, then over y, then over x, as in `_SplineGrid`.
_exact_pixels!(result, psf::SplinePSF, edges_x, edges_y, x₀, y₀, z::Vararg{Real,N}) where {N} =
    _table_pixels!(result, psf, psf.spline, Interpolations.coefficients(psf.spline), psf.least,
        edges_x, edges_y, x₀, y₀, z)

# `psf` has the ends of the table, `spline` its grid, and `coefs` the coefficients to sum, or on a fourth
# axis those of several images with a weight in `mix` for each.
function _table_pixels!(result, psf, spline, coefs, least, edges_x, edges_y, x₀, y₀, z::Tuple,
        mix::Vararg{Real,N}) where {N}
    fill!(result, 0)
    depth = ndims(spline) == 3 && isempty(z) ? (0.0,) : z
    any(z -> _off_table(z, psf.z_min, psf.z_max), depth) && return result
    columns, wx = _pixel_weights(spline, 2, edges_x, x₀, psf.x_min, psf.x_max)
    rows, wy = _pixel_weights(spline, 1, edges_y, y₀, psf.y_min, psf.y_max)
    (all(isempty, columns) || all(isempty, rows)) && return result
    plane = _coefficient_plane(coefs, _span(rows), _span(columns),
        isempty(depth) ? nothing : only(_axis_weights(spline, 3, depth, psf.z_min, psf.z_max)), mix...)
    return _sum_table!(result, plane, rows, wy, columns, wx, least)
end
# From the first to the last coefficient in reach of any pixel. (Enzyme cannot take a `filter` here.)
function _span(ranges)
    low, high = typemax(Int), typemin(Int)
    for touched in ranges
        isempty(touched) && continue
        low, high = min(low, first(touched)), max(high, last(touched))
    end
    return low:high
end

# The coefficients in reach, summed over depth, [row, column].
_coefficient_plane(coefs, rows, columns, ::Nothing) = coefs[rows, columns]
function _coefficient_plane(coefs, rows, columns, z)
    weights = _weights(z)
    plane = Matrix{promote_type(eltype(coefs), eltype(weights))}(undef, length(rows), length(columns))
    for (c, k) in enumerate(columns)
        slices = map(m -> view(coefs, rows, k, m), _touched(z))
        @inbounds @simd for r in axes(plane, 1)
            plane[r, c] = _weighted_sum(weights, slices, r)
        end
    end
    return plane
end

function _sum_table!(result, plane, rows, wy, columns, wx, least)
    above, left = first(_span(rows)) - 1, first(_span(columns)) - 1
    strips = Matrix{promote_type(eltype(plane), eltype(wy))}(undef, length(rows), size(plane, 2))
    for k in axes(strips, 2), (j, touched) in enumerate(rows)
        total, start = zero(eltype(strips)), first(touched) - above - 1
        @inbounds @simd for n in eachindex(touched)
            total += wy[n, j] * plane[start + n, k]
        end
        strips[j, k] = total
    end
    image = Vector{promote_type(eltype(strips), eltype(wx))}(undef, length(rows))
    for (i, touched) in enumerate(columns)
        isempty(touched) && continue    # dark already
        fill!(image, 0)
        for (n, k) in enumerate(touched)
            weight, column = wx[n, i], k - left
            @inbounds @simd for j in eachindex(image)
                image[j] += weight * strips[j, column]
            end
        end
        for j in eachindex(image)
            result[j, i] = _nonnegative(image[j], least)
        end
    end
    return result
end

function _separable_grid(::typeof(amplitude), psf::SplinePSF, xs, ys, z::Vararg{Real})
    grid = _separable_grid(_intensity, psf, xs, ys, z...)
    return stack(i -> sqrt.(complex.(_column(grid, i))), eachindex(xs))
end

# --- Amplitude functions ---

"""
    amplitude(psf::SplinePSF, x::Real, y::Real, z::Real)

Calculate the complex amplitude of the 3D PSF at position (x, y, z).

# Arguments
- `psf`: SplinePSF instance
- `x, y, z`: Coordinates in microns relative to PSF center

# Returns
- Complex amplitude = sqrt(intensity) with zero phase

# Notes
- Returns sqrt(intensity) as Complex to match the interface of other PSFs
- The SplinePSF does not model phase information
"""
function amplitude(psf::SplinePSF, x::Real, y::Real, z::Real)
    intensity = psf(x, y, z)
    return sqrt(complex(intensity))
end

"""
    amplitude(psf::SplinePSF, x::Real, y::Real)

Calculate the complex amplitude of the PSF at position (x, y) with z=0.

# Arguments
- `psf`: SplinePSF instance
- `x, y`: Coordinates in microns relative to PSF center

# Returns
- Complex amplitude = sqrt(intensity) with zero phase
"""
function amplitude(psf::SplinePSF, x::Real, y::Real)
    intensity = psf(x, y)
    return sqrt(complex(intensity))
end

# --- Integration methods for pixel calculation ---

function _check_table_depth(psf::Union{SplinePSF,DipoleSplinePSF}, emitter::AbstractEmitter, dz=0)
    supports_3d(psf) || return nothing
    psf isa DipoleSplinePSF && !has_z_coordinate(emitter) && throw(ArgumentError(
        "A DipoleSplinePSF requires an emitter with a z-coordinate"))
    z = has_z_coordinate(emitter) ? emitter.z : 0.0
    isfinite(z) && _off_table(_float_coordinate(z) + dz, psf.z_min, psf.z_max) || return nothing
    how = has_z_coordinate(emitter) ? "" : ", taken for an emitter without z,"
    iszero(dz) || (how *= " in a plane shifted by $dz μm")
    message = "Emitter z=$z$how is outside $(nameof(typeof(psf))) z range " *
        "[$(psf.z_min), $(psf.z_max)]; returning zero photon counts"
    @warn message _id = (:dark_table, has_z_coordinate(emitter), iszero(dz)) maxlog = 1
    return nothing
end

"""
    integrate_pixels(
        psf::SplinePSF,
        camera::AbstractCamera,
        emitter::AbstractEmitter;
        support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    )

Integrate the spline over every camera pixel, exactly: it is a sum of polynomials.

# Arguments
- `psf`: SplinePSF instance
- `camera`: Camera geometry
- `emitter`: Emitter with position information
- `support`: Region to calculate (default: Inf = full image)
  - If Real: half the side of a square around the emitter, in microns
  - If Tuple: explicit (x_min, x_max, y_min, y_max) in microns
- `sampling`: 1 takes the value at the pixel center times the pixel area, as a table of pixel values
  needs; any other number gives the exact integral, as the default does
- `threaded`: Not used: an image from this PSF is computed on one thread

# Returns
- Array of integrated PSF intensities with dimensions [ny, nx]
- Values represent actual photon counts based on emitter's photon value

# Notes
- For a table of non-negative samples a pixel is never negative. The dips of the interpolation below
  zero count in the integral, so that it holds the light of the spline
- For 3D SplinePSFs (when z_range is defined), requires an emitter with a z-coordinate
- A finite emitter z outside the sampled range returns a zero image and warns once,
  naming the range
"""
function integrate_pixels(
    psf::SplinePSF,
    camera::AbstractCamera,
    emitter::AbstractEmitter;
    support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
)
    # Check for 3D PSF with non-3D emitter
    if supports_3d(psf) && !has_z_coordinate(emitter)
        throw(ArgumentError("3D SplinePSF requires an emitter with a z-coordinate"))
    end
    
    # Use the standard integration function - it will automatically handle the z-coordinate
    return invoke(
        integrate_pixels, 
        Tuple{AbstractPSF, AbstractCamera, AbstractEmitter}, 
        psf, camera, emitter;
        support=support,
        _given(sampling)...,
        threaded=threaded
    )
end

"""
    integrate_pixels_amplitude(
        psf::SplinePSF,
        camera::AbstractCamera,
        emitter::AbstractEmitter;
        support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    )

Integrate PSF amplitude (complex) over camera pixels.

# Arguments
- `psf`: SplinePSF instance
- `camera`: Camera geometry
- `emitter`: Emitter with position information
- `support`: Region to calculate (default: Inf = full image)
  - If Real: half the side of a square around the emitter, in microns
  - If Tuple: explicit (x_min, x_max, y_min, y_max) in microns
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Not used: an image from this PSF is computed on one thread

# Returns
- Array of integrated PSF complex amplitudes with dimensions [ny, nx]

# Notes
- For 3D SplinePSFs (when z_range is defined), requires an emitter with a z-coordinate

This returns a unit-photon field: emitter photons are ignored. Squaring a
pixel-integrated field is not pixel-integrated intensity; use `integrate_pixels`
for intensity images.
"""
function integrate_pixels_amplitude(
    psf::SplinePSF,
    camera::AbstractCamera,
    emitter::AbstractEmitter;
    support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}} = Inf,
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
)
    # Check for 3D PSF with non-3D emitter
    if supports_3d(psf) && !has_z_coordinate(emitter)
        throw(ArgumentError("3D SplinePSF requires an emitter with a z-coordinate"))
    end
    
    # Use the standard integration function - it will automatically handle the z-coordinate
    return invoke(
        integrate_pixels_amplitude, 
        Tuple{AbstractPSF, AbstractCamera, AbstractEmitter}, 
        psf, camera, emitter;
        support=support,
        _given(sampling)...,
        threaded=threaded
    )
end

function Base.show(io::IO, psf::SplinePSF)
    nx = length(psf.x_range)
    ny = length(psf.y_range)

    x_size = psf.x_max - psf.x_min
    y_size = psf.y_max - psf.y_min

    order_name = psf.interp_order == 0 ? "constant" :
                 psf.interp_order == 1 ? "linear" :
                 psf.interp_order == 3 ? "cubic" :
                 "order $(psf.interp_order)"

    if psf.z_range !== nothing
        nz = length(psf.z_range)
        z_size = psf.z_max - psf.z_min
        print(io, "SplinePSF($(ny)×$(nx)×$(nz) grid, $(round(x_size, digits=2))×$(round(y_size, digits=2))×$(round(z_size, digits=2))μm, $(order_name))")
    else
        print(io, "SplinePSF($(ny)×$(nx) grid, $(round(x_size, digits=2))×$(round(y_size, digits=2))μm, $(order_name))")
    end
end