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

# A table drops the light outside its square. The tail of any aperture's PSF leaves about 2
# percent outside ±2 μm at NA 1.4; a tenth or more means the square cuts the spot itself.
function _warn_dropped_light(psf, stack, x_range, y_range, z_range)
    held = map(enumerate(z_range)) do (i, z)
        total = _plane_light(psf, z)
        isnothing(total) ? 1.0 : sum(view(stack, :, :, i)) * _step_area(x_range, y_range) / total
    end
    least, i = findmin(held)
    least < 0.9 && @warn "This spline table holds $(round(100least; digits=1)) percent of the " *
        "light at z=$(z_range[i]) μm; images lose the rest. Widen the x and y ranges to keep it"
    return nothing
end

# A measured stack in counts per pixel is off from density per μm² by its counts and by the
# pixel area. The average over planes allows 4Pi fringes and light lost with depth.
function _warn_stack_scale(stack, x_range, y_range)
    light = sum(stack) * _step_area(x_range, y_range) / size(stack, 3)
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
    # Convert ranges to StepRangeLen{Float64} for consistent type
    x_range_f64 = convert(StepRangeLen{Float64}, x_range)
    y_range_f64 = convert(StepRangeLen{Float64}, y_range)
    z_range_f64 = convert(StepRangeLen{Float64}, z_range)
    
    # Create a copy of the grid data to ensure we own the memory
    grid_copy = convert(Array{Float64}, copy(psf_stack))
    
    # Create the BSpline interpolant with the specified order
    if order == 3  # Cubic interpolation (most common case)
        itp = interpolate(grid_copy, BSpline(Cubic(Line(OnGrid()))))
    elseif order == 1  # Linear interpolation
        itp = interpolate(grid_copy, BSpline(Linear()))
    elseif order == 0  # Constant interpolation
        itp = interpolate(grid_copy, BSpline(Constant()))
    else
        throw(ArgumentError("Interpolation order $order not supported. Use 0 (constant), 1 (linear), or 3 (cubic)"))
    end
    
    # Scale the interpolant to the provided coordinate ranges
    # The scale function expects individual ranges, not a tuple
    scaled_itp = scale(itp, y_range_f64, x_range_f64, z_range_f64)
    
    return SplinePSF{Float64, typeof(scaled_itp)}(
        scaled_itp, x_range_f64, y_range_f64, z_range_f64,
        Float64(first(x_range_f64)), Float64(last(x_range_f64)),
        Float64(first(y_range_f64)), Float64(last(y_range_f64)),
        Float64(first(z_range_f64)), Float64(last(z_range_f64)),
        grid_copy, order)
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
    # Convert ranges to StepRangeLen{Float64}
    x_range_f64 = convert(StepRangeLen{Float64}, x_range)
    y_range_f64 = convert(StepRangeLen{Float64}, y_range)
    
    # Create a copy of the grid data to ensure we own the memory
    grid_copy = convert(Array{Float64}, copy(psf_stack))
    
    # Create the BSpline interpolant with the specified order
    if order == 3  # Cubic interpolation (most common case)
        itp = interpolate(grid_copy, BSpline(Cubic(Line(OnGrid()))))
    elseif order == 1  # Linear interpolation
        itp = interpolate(grid_copy, BSpline(Linear()))
    elseif order == 0  # Constant interpolation
        itp = interpolate(grid_copy, BSpline(Constant()))
    else
        throw(ArgumentError("Interpolation order $order not supported. Use 0 (constant), 1 (linear), or 3 (cubic)"))
    end
    
    # Scale the interpolant to the provided coordinate ranges
    # The scale function expects individual ranges, not a tuple
    scaled_itp = scale(itp, y_range_f64, x_range_f64)
    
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

The table is zero outside its ranges. A plane that holds less than 90 percent of its light
warns; widen `x_range` and `y_range`.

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
    # Sample the PSF on the grid
    psf_stack = _sample_psf_3d(psf, x_range, y_range, z_range)
    _warn_dropped_light(psf, psf_stack, x_range, y_range, z_range)
    
    # Create the SplinePSF using the array constructor
    return SplinePSF(psf_stack, x_range, y_range, z_range; order=order)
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
    
    # Create the SplinePSF using the array constructor
    return SplinePSF(psf_stack, x_range, y_range; order=order)
end

# --- Convenience constructor with auto-ranges ---

"""
    SplinePSF(psf::AbstractPSF; 
              lateral_range::Float64=2.0,
              axial_range::Union{Nothing,Float64}=nothing,
              lateral_step::Float64=0.05,
              axial_step::Float64=0.1,
              order::Integer=3)

Create a SplinePSF with automatically calculated sampling ranges.

# Arguments
- `psf`: Source PSF to sample
- `lateral_range`: Half-width of lateral (xy) sampling range in microns
- `axial_range`: Half-width of axial (z) sampling range in microns (default: 1.0). A `VectorPSF`
  whose NA exceeds `n_medium` has no image below the coverslip: by default its table runs from
  z = 0 to 1, and an `axial_range` given here is refused. Give a z range from 0 up instead,
  `SplinePSF(psf, x_range, y_range, z_range)`
- `lateral_step`: Step size in microns for lateral (xy) sampling (default: 0.05µm = 50nm)
- `axial_step`: Step size in microns for axial (z) sampling (default: 0.1µm = 100nm)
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
                  axial_range::Union{Nothing,Float64}=nothing,
                  lateral_step::Float64=0.05,
                  axial_step::Float64=0.1,
                  order::Integer=3)
    # Calculate ranges with specified step size
    x_range = y_range = range(-lateral_range, lateral_range, step=lateral_step)
    
    # Use the dimension capability instead of probing evaluation exceptions.
    # Create either a 2D or 3D SplinePSF based on the input PSF
    if supports_3d(psf)
        z_range = _axial_samples(axial_range, axial_step, Float64(_lowest_depth(psf)))
        return SplinePSF(psf, x_range, y_range, z_range; order=order)
    else
        return SplinePSF(psf, x_range, y_range; order=order)
    end
end

# A range the caller asks for is sampled whole or refused: a table cut at the coverslip would
# be zero below it, and emitters there would come out dark.
_axial_samples(::Nothing, step, lowest) = range(max(-1.0, lowest), max(1.0, lowest + 1); step)
function _axial_samples(half, step, lowest)
    -half >= lowest - 1e-6 || throw(ArgumentError(
        "axial_range=$half asks for z from $(-half) to $half μm, and this PSF has no image " *
        "below $lowest μm, the coverslip of a VectorPSF whose NA exceeds n_medium. Keep the " *
        "emitters above it and give the range: SplinePSF(psf, x_range, y_range, $lowest:$step:$half)"))
    return range(-half, half; step)
end

# --- Reading a table ---

# A table made by the constructors above: one kind of B-spline along every axis.
const _BSplineTable{N} = ScaledInterpolation{
    <:Any,N,<:Interpolations.BSplineInterpolation{<:Any,N,<:Any,<:BSpline}}

# The coefficients that coordinate u touches along axis d, with their weights. The cell of the
# table is chosen by the plain value of u, kept on the table when rounding puts it just past the
# end; the offset within the cell carries the derivatives of u.
@inline function _axis_weights(spline::_BSplineTable, d, u)
    nodes, degree = axes(spline, d), Interpolations.degree(Interpolations.itpflag(spline))
    t = Interpolations.coordlookup(spline.ranges[d], u)
    at = clamp(_primal(t), first(nodes), last(nodes))
    cell, offset = Interpolations.positions(degree, nodes, at)
    return Interpolations.WeightedIndex(
        cell, Interpolations.value_weights(degree, offset + (t - at)))
end

const _touched, _weights = Interpolations.indextuple, Interpolations.weights
_weight_type(index) = eltype(_weights(index))

# The table at one point, whose coordinates must be finite.
@inline _table_value(spline::_BSplineTable{3}, y::Real, x::Real, z::Real) = _sum_touched(
    Interpolations.coefficients(spline), _axis_weights(spline, 1, y),
    _axis_weights(spline, 2, x), _axis_weights(spline, 3, z))
@inline _table_value(spline::_BSplineTable{2}, y::Real, x::Real) = _sum_touched(
    Interpolations.coefficients(spline), _axis_weights(spline, 1, y),
    _axis_weights(spline, 2, x), Interpolations.WeightedIndex(1, (true,)))
_table_value(spline, u::Vararg{Real}) = spline(u...)

# In the order Interpolations sums them, the first axis outermost.
@inline function _sum_touched(coefs, at_y, at_x, at_z)
    T = promote_type(eltype(coefs), _weight_type(at_y), _weight_type(at_x), _weight_type(at_z))
    total = zero(T)
    @inbounds for (l, u) in zip(_touched(at_y), _weights(at_y))
        row = zero(T)
        for (k, v) in zip(_touched(at_x), _weights(at_x))
            depth = zero(T)
            for (m, w) in zip(_touched(at_z), _weights(at_z))
                depth += w * coefs[l, k, m]
            end
            row += v * depth
        end
        total += u * row
    end
    return total
end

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
- Never negative: where cubic interpolation between samples dips below zero, the result is 0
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
    if _outside(x, psf.x_min, psf.x_max) || _outside(y, psf.y_min, psf.y_max) ||
       _outside(z, psf.z_min, psf.z_max)
        return zero(Float64)
    end

    # Note the order: our data is (y, x, z).
    return _nonnegative(_table_value(psf.spline, y, x, z))
end

# Cubic interpolation can dip below zero between samples; an intensity cannot. NaN stays NaN.
_nonnegative(v::Real) = ifelse(_primal(v) < 0, zero(v), v)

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
- Never negative: where cubic interpolation between samples dips below zero, the result is 0
- Interpolates the PSF data without rescaling it; its integral matches the original PSF as
  closely as the samples resolve it, and cutting dips off at zero adds their area

# Example
```julia
# Evaluate a SplinePSF at a specific point
intensity = spline_psf(0.1, 0.2)
```
"""
function (psf::SplinePSF)(x::Real, y::Real)
    isfinite(x) && isfinite(y) || return NaN
    # Check bounds using cached Float64 values
    if _outside(x, psf.x_min, psf.x_max) || _outside(y, psf.y_min, psf.y_max)
        return zero(Float64)
    end

    # For 2D PSFs
    if psf.z_range === nothing
        return _nonnegative(_table_value(psf.spline, y, x))
    else
        # For 3D PSFs, check if z=0 is in range
        if psf.z_min <= 0.0 && psf.z_max >= 0.0
            return _nonnegative(_table_value(psf.spline, y, x, 0.0))
        else
            return zero(Float64)
        end
    end
end

# --- Evaluation on a grid of points ---

_separates(::SplinePSF{<:Any,<:_BSplineTable{2}}) = true
_separates(::SplinePSF{<:Any,<:_BSplineTable{3}}) = true
_separates(::SplinePSF{<:Any,<:_BSplineTable{3}}, ::Real) = true
_lateral_limits(psf::SplinePSF) = (psf.x_min, psf.x_max), (psf.y_min, psf.y_max)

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
    plane::Vector{V}            # coefficient column k summed over z, [row]
    strips::NTuple{L,Vector{V}} # and over y, [y]
    held::Vector{Int}           # the k of every strip
    values::Vector{T}
end
Base.eltype(::_SplineGrid{T}) where {T} = T

function _separable_grid(::typeof(_intensity), psf::SplinePSF, xs, ys, z::Vararg{Real})
    spline = psf.spline
    # A 3D table asked for a point without z gives its plane at z = 0.
    depth = ndims(spline) == 3 && isempty(z) ? (0.0,) : z
    dark = any(z -> _outside(z, psf.z_min, psf.z_max), depth)
    return _spline_grid(Interpolations.coefficients(spline),
        map(x -> _axis_weights(spline, 2, x), xs), map(y -> _axis_weights(spline, 1, y), ys),
        isempty(depth) ? nothing : _axis_weights(spline, 3, only(depth)),
        [dark || _outside(x, psf.x_min, psf.x_max) for x in xs],
        [j for (j, y) in enumerate(ys) if _outside(y, psf.y_min, psf.y_max)])
end

function _spline_grid(coefs, x::Vector{<:Interpolations.WeightedAdjIndex{L}}, y, z,
        dark_x, dark_y) where {L}
    rows = minimum(w -> first(_touched(w)), y):maximum(w -> last(_touched(w)), y)
    V = promote_type(eltype(coefs), _weight_type(first(y)), isnothing(z) ? Bool : _weight_type(z))
    T = promote_type(V, _weight_type(first(x)))
    strips = ntuple(_ -> Vector{V}(undef, length(y)), Val(L))
    return _SplineGrid{T,L,V,eltype(x),eltype(y),typeof(z),typeof(coefs)}(
        coefs, x, y, z, rows, dark_x, dark_y, Vector{V}(undef, length(rows)), strips,
        fill(first(axes(coefs, 2)) - 1, L), Vector{T}(undef, length(y)))
end


function _column(grid::_SplineGrid{T,L}, i) where {T,L}
    grid.dark_x[i] && return fill!(grid.values, zero(T))
    columns, weights = _touched(grid.x[i]), _weights(grid.x[i])
    slots = mod1.(columns, L)    # all different, for consecutive columns
    for (k, slot) in zip(columns, slots)
        grid.held[slot] == k || _load_strip!(grid, k, slot)
    end
    strips = map(slot -> grid.strips[slot], slots)
    @inbounds @simd for r in eachindex(grid.values)
        grid.values[r] = _nonnegative(_weighted_sum(weights, strips, r))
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

function integrate_pixels!(
        result::AbstractMatrix{T},
        psf::SplinePSF,
        pixel_edges_x::AbstractVector,
        pixel_edges_y::AbstractVector,
        emitter::AbstractEmitter;
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool = true
    ) where {T <: Real}
    if supports_3d(psf) && has_z_coordinate(emitter)
        if isfinite(emitter.z) && _outside(emitter.z, psf.z_min, psf.z_max)
            message = "Emitter z=$(emitter.z) is outside SplinePSF z range " *
                "[$(psf.z_min), $(psf.z_max)]; returning zero photon counts"
            @warn message maxlog = 1
        end
    end
    return invoke(
        integrate_pixels!,
        Tuple{
            AbstractMatrix{T}, AbstractPSF, AbstractVector, AbstractVector, AbstractEmitter,
        },
        result, psf, pixel_edges_x, pixel_edges_y, emitter; sampling, threaded
    )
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

Integrate PSF over camera pixels using interpolation.

# Arguments
- `psf`: SplinePSF instance
- `camera`: Camera geometry
- `emitter`: Emitter with position information
- `support`: Region to calculate (default: Inf = full image)
  - If Real: radius in microns around emitter
  - If Tuple: explicit (x_min, x_max, y_min, y_max) in microns
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Not used: an image from this PSF is computed on one thread

# Returns
- Array of integrated PSF intensities with dimensions [ny, nx]
- Values represent actual photon counts based on emitter's photon value

# Notes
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
        sampling=sampling,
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
  - If Real: radius in microns around emitter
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
        sampling=sampling,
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