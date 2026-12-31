# Images of dyes with a direction: a PSF as one dye sees it, and the six tables that draw any direction.

# The image of a dye is `3 Σ M_ab Re(E_a ⋅ E_b')` over the axes a and b, with E_a the field of a dye
# along a and M the second moments of its direction. The six different products are images of the
# microscope alone. Their weights, in the order xx, yy, zz, xy, xz, yz:
_mixing(m::DipoleMoments) = (3m.xx, 3m.yy, 3m.zz, 6m.xy, 6m.xz, 6m.yz)
const _FREE = (1.0, 1.0, 1.0)    # a dye that turns freely has M = I/3

_DyeView(psf::P, mix::NTuple{N,W}) where {P<:AbstractPSF,N,W<:Real} = _DyeView{_psf_float(psf),P,N,W}(psf, mix)

_for_dye(psf::Union{VectorPSF,AnalyzerPSF,FourPiPSF}, moments::DipoleMoments) =
    supports_dipoles(psf) ? _DyeView(psf, _mixing(moments)) : psf
_for_dye(psf::DipoleSplinePSF, moments::DipoleMoments) = _DyeView(psf, _mixing(moments))
_for_dye(psf::DipoleSplinePSF, ::Nothing) = _DyeView(psf, _FREE)
# A plane shifts the depth of tables, and turns the phase of fields.
_for_dye(p::PlanePSF, moments::Union{Nothing,DipoleMoments}) = !supports_dipoles(p) ? p :
    _is_table(p) ? PlanePSF(_for_dye(p.psf, moments); dz=p.dz) :
    isnothing(moments) ? p : _DyeView(p, _mixing(moments))

# --- From the fields of a PSF that has them ---

_lateral_scale(p::_DyeView) = _lateral_scale(p.psf)
_lateral_limits(p::_DyeView) = _lateral_limits(p.psf)
_separates(p::_DyeView, z::Real) = _separates(p.psf, z)

_product(a, b) = real(a) * real(b) + imag(a) * imag(b)
# Rounding may leave a dark place below zero, which an intensity is not.
_mixed_light(mix, (X, Y, Z)) = map(X, Y, Z) do a, b, c
    mix[1] * abs2(a) + mix[2] * abs2(b) + mix[3] * abs2(c) +
        mix[4] * _product(a, b) + mix[5] * _product(a, c) + mix[6] * _product(b, c)
end
(p::_DyeView)(x::Real, y::Real, z::Real) =
    _nonnegative(sum(_mixed_light(p.mix, dipole_fields(p.psf, x, y, z))), 0.0)
_separable_grid(::typeof(_intensity), p::_DyeView, xs, ys, z::Real) = _nonnegative.(
    dropdims(sum(_mixed_light(p.mix, _dipole_field_grids(p.psf, xs, ys, z)); dims=3); dims=3), 0.0)

# --- From six tables ---

# What pixel integration and a plane ask of a table.
supports_dipoles(::DipoleSplinePSF) = true
_is_table(::DipoleSplinePSF) = true
_is_table(::_TableView) = true
_lateral_scale(psf::DipoleSplinePSF) = 2 * min(abs(step(psf.x_range)), abs(step(psf.y_range)))
_lateral_limits(psf::DipoleSplinePSF) =
    _table_limits(psf.x_min, psf.x_max), _table_limits(psf.y_min, psf.y_max)
_coverslip(psf::DipoleSplinePSF) = Float64(psf.coverslip)
_table_step(psf::DipoleSplinePSF) = Float64(step(psf.z_range))
# One table made from the six is that of a dye that turns freely.
_table_source(psf::DipoleSplinePSF) = _table_source(_one_table(_for_dye(psf, nothing)))

(psf::DipoleSplinePSF)(x::Real, y::Real, z::Real) = _for_dye(psf, nothing)(x, y, z)

_mixed_splines(p::_TableView{T,P,N}) where {T,P,N} = ntuple(k -> p.psf.splines[k], Val(N))

function (p::_TableView)(x::Real, y::Real, z::Real)
    isfinite(x) && isfinite(y) && isfinite(z) || return NaN
    psf = p.psf
    if _off_table(x, psf.x_min, psf.x_max) || _off_table(y, psf.y_min, psf.y_max) ||
       _off_table(z, psf.z_min, psf.z_max)
        return zero(Float64)
    end
    grid = first(psf.splines)
    y = _off_the_end(y, grid, 1, psf.y_min, psf.y_max)
    x = _off_the_end(x, grid, 2, psf.x_min, psf.x_max)
    z = _off_the_end(z, grid, 3, psf.z_min, psf.z_max)
    # The products of two axes are negative in places, so only their sum is cut at zero.
    return _nonnegative(sum(map((w, spline) -> w * spline(y, x, z), p.mix, _mixed_splines(p))), 0.0)
end

# The coefficients of several tables of one grid. An image is a sum over coefficients, so the tables
# are mixed where these are summed over depth, once per emitter, and the sums over y and x are those
# of one table.
struct _MixedCoefficients{N,C,W}
    tables::NTuple{N,C}
    mix::NTuple{N,W}
end
_MixedCoefficients(p::_TableView) =
    _MixedCoefficients(map(Interpolations.coefficients, _mixed_splines(p)), p.mix)

function _coefficient_plane(coefs::_MixedCoefficients{N,C,W}, rows, columns,
        z::Interpolations.WeightedIndex) where {N,C,W}
    weights = _weights(z)
    T = promote_type(eltype(C), eltype(weights), W)
    plane = zeros(T, length(rows), length(columns))
    for (table, w) in zip(coefs.tables, coefs.mix)
        _add_plane!(plane, table, map(v -> w * v, weights), rows, columns, _touched(z))
    end
    return plane
end
function _add_plane!(plane, table, weights, rows, columns, depths)
    for (c, k) in enumerate(columns)
        slices = map(m -> view(table, rows, k, m), depths)
        @inbounds @simd for r in axes(plane, 1)
            plane[r, c] += _weighted_sum(weights, slices, r)
        end
    end
    return plane
end

_has_exact_pixels(::_TableView, z::Real) = true
_exact_pixels!(result, p::_TableView, edges_x, edges_y, x₀, y₀, z::Real) =
    _table_pixels!(result, p.psf, first(p.psf.splines), _MixedCoefficients(p), 0.0,
        edges_x, edges_y, x₀, y₀, z)

_separates(::_TableView, ::Real) = true
function _separable_grid(::typeof(_intensity), p::_TableView, xs, ys, z::Real)
    psf = p.psf
    grid, dark = first(psf.splines), _off_table(z, psf.z_min, psf.z_max)
    x = _axis_weights(grid, 2, xs, psf.x_min, psf.x_max)
    y = _axis_weights(grid, 1, ys, psf.y_min, psf.y_max)
    depth = only(_axis_weights(grid, 3, (z,), psf.z_min, psf.z_max))
    # One table of two dimensions, of the coefficients that the points touch, under their own indices.
    rows, columns = _reach(y), _reach(x)
    mixed = _coefficient_plane(_MixedCoefficients(p), rows, columns, depth)
    plane = similar(Interpolations.coefficients(grid), eltype(mixed), (rows, columns))
    plane[rows, columns] = mixed
    return _spline_grid(plane, x, y, nothing, [dark || _off_table(x, psf.x_min, psf.x_max) for x in xs],
        [j for (j, y) in enumerate(ys) if _off_table(y, psf.y_min, psf.y_max)], 0.0)
end
_reach(weights) = minimum(w -> first(_touched(w)), weights):maximum(w -> last(_touched(w)), weights)

# --- Constructors ---

"""
    DipoleSplinePSF(psf::AbstractPSF, x_range, y_range, z_range; order::Integer=3)
    DipoleSplinePSF(psf::AbstractPSF; lateral_range=2.0, axial_range=1.0, lateral_step=0.05,
                    axial_step=nothing, order::Integer=3)
    DipoleSplinePSF(stacks::AbstractArray{<:Real,4}, x_range, y_range, z_range; order::Integer=3)

Tabulate the image of a dye with any direction, as six spline tables on one grid.

`integrate_pixels` draws every emitter with the image of its own direction, for about twice the time a
[`SplinePSF`](@ref) takes, and an emitter without a direction with that of a dye that turns freely.
Called as `psf(x, y, z)` it is the PSF of a dye that turns freely.

# Arguments
- `psf`: A PSF for which [`supports_dipoles`](@ref) is true and that has fields: a `VectorPSF` made
  without a dipole, or a `PlanePSF`, `AnalyzerPSF` or `FourPiPSF` over such ones
- `stacks`: Six stacks `[y, x, z, product]` in density per μm², for a pupil that another program
  holds. With `E_x`, `E_y`, `E_z` the fields `[Ex, Ey]` on the camera of dyes along the axes, they are
  the real parts of `E_x⋅E_x'`, `E_y⋅E_y'`, `E_z⋅E_z'`, `E_x⋅E_y'`, `E_x⋅E_z'` and `E_y⋅E_z'`, in this
  order. The first three add up to the PSF of a dye that turns freely, whose planes sum to 1. A blur
  of the image acts on all six alike
- `x_range`, `y_range`, `z_range`: Coordinates to sample in microns, as for a `SplinePSF`, with the
  same planes added at a coverslip
- `order`: Interpolation order: 3 (cubic, the default), 1 or 0

# Keyword Arguments
- `lateral_range`, `axial_range`, `lateral_step`, `axial_step`: as for `SplinePSF(psf; ...)`

# Notes
- The photons of an emitter count as for a dye that turns freely. A dye that is fixed sends more or less of
  its light into the objective, and its image is that much brighter or darker: for NA 1.4 and a dye on a
  coverslip in water, 0.92 times in the plane of the camera and 1.17 times along the axis. `VectorPSF(nₐ, λ, dipole)` is normalized to its own dipole, so the same `DipoleEmitter3D` has
  another brightness there
- How strongly the laser excites a direction is not in that number, nor its polarization
- A spline is least exact near its ends: let the z range start at 0 for a coverslip, and reach 1.5 steps
  deeper than the emitters
- The tables take the memory of six `SplinePSF`s without their samples: 164 MB for 201×201×81 points
- `SplinePSF(psf, dipole; constraint=1)` gives one table for one direction, for a program that takes only a
  `SplinePSF`

# Examples
```julia
free = VectorPSF(1.4, 0.6)
x_range = y_range = range(-3.0, 3.0, step=0.05)
psf = DipoleSplinePSF(free, x_range, y_range, range(0.0, 0.5, step=0.05))

camera = IdealCamera(40, 40, 0.1)
fixed = DipoleEmitter3D(2.0, 2.0, 0.2, 1000.0, DipoleVector(1.0, 0.0, 1.0))
wobbling = DipoleEmitter3D(1.0, 1.0, 0.2, 1000.0, DipoleVector(0.0, 1.0, 0.0); constraint=0.6)
image = integrate_pixels(psf, camera, [fixed, wobbling])
```
"""
function DipoleSplinePSF(psf::AbstractPSF, x_range::AbstractRange, y_range::AbstractRange,
        z_range::AbstractRange; order::Integer=3)
    _check_has_fields(psf)
    _, depths... = _table_source(psf)
    z_range, imaged = _table_planes(psf, z_range, depths...)
    stacks = _sample_products(psf, x_range, y_range, z_range)
    _warn_dropped_light(psf, _free_light(map(s -> view(s, :, :, imaged), stacks)),
        x_range, y_range, z_range[imaged])
    return _dipole_tables(stacks, x_range, y_range, z_range, order, first(depths), _coverslip(psf))
end

function DipoleSplinePSF(psf::AbstractPSF; lateral_range::Real=2.0, axial_range::Real=1.0,
        lateral_step::Real=0.05, axial_step::Union{Nothing,Real}=nothing, order::Integer=3)
    _check_has_fields(psf)
    x_range = y_range = range(-lateral_range, lateral_range, step=lateral_step)
    return DipoleSplinePSF(psf, x_range, y_range, _planes_to(psf, axial_range, axial_step); order)
end

function DipoleSplinePSF(stacks::AbstractArray{<:Real,4}, x_range::AbstractRange, y_range::AbstractRange,
        z_range::AbstractRange; order::Integer=3)
    expected = (length(y_range), length(x_range), length(z_range), 6)
    size(stacks) == expected || throw(DimensionMismatch("stacks have size $(size(stacks)), and the ranges " *
        "ask for $expected: [y, x, z, product] with the products xx, yy, zz, xy, xz, yz"))
    six = ntuple(k -> view(stacks, :, :, :, k), 6)
    _check_products(six)
    _warn_stack_scale(_free_light(six), x_range, y_range)
    return _dipole_tables(six, x_range, y_range, z_range, order)
end

function _check_has_fields(psf)
    supports_dipoles(psf) && !_is_table(psf) && return nothing
    throw(ArgumentError((_is_table(psf) ? "A table holds images, and not the fields that the image of " *
        "another direction is made from" : "This PSF does not hold the fields of dyes along x, y and z") *
        ". Make a DipoleSplinePSF from a VectorPSF made without a dipole, or from six stacks"))
end

_free_light(six) = six[1] .+ six[2] .+ six[3]

# At every sample the products of three fields form a matrix without a negative eigenvalue: no direction
# has a negative intensity. A wrong order of the stacks breaks that. A thousandth of the brightest
# sample, added to the squares, allows for rounding; then no leading minor is negative.
function _check_products(six)
    all(s -> all(isfinite, s), six) || throw(ArgumentError("The stacks hold values that are not finite"))
    slack = maximum(s -> maximum(abs, s), six) / 1000
    xx, yy, zz, xy, xz, yz = six
    all(eachindex(six...)) do i
        a, b, c, d, e, f = xx[i] + slack, yy[i] + slack, zz[i] + slack, xy[i], xz[i], yz[i]
        a >= 0 && a * b >= d^2 && a * (b * c - f^2) - d * (d * c - f * e) + e * (d * f - b * e) >= 0
    end || throw(ArgumentError("These stacks are not products of the fields of three dyes: some direction " *
        "would have a negative intensity. Their order is xx, yy, zz, xy, xz, yz"))
    return nothing
end

# The six products on the points of a table, [y, x, z] each.
function _sample_products(psf, x_range, y_range, z_range)
    stacks = ntuple(_ -> Array{Float64}(undef, length(y_range), length(x_range), length(z_range)), 6)
    for (i, z) in enumerate(z_range)
        X, Y, Z = _dipole_field_grids(psf, x_range, y_range, z)
        for (stack, (a, b)) in zip(stacks, ((X, X), (Y, Y), (Z, Z), (X, Y), (X, Z), (Y, Z)))
            stack[:, :, i] .= dropdims(sum(_product.(a, b); dims=3); dims=3)
        end
    end
    return stacks
end

function _dipole_tables(stacks, x_range, y_range, z_range, order, lowest=-Inf, coverslip=-Inf)
    x, y, z = map(r -> convert(StepRangeLen{Float64}, r), (x_range, y_range, z_range))
    splines = map(s -> _scaled_spline(Array{Float64}(s), order, y, x, z), stacks)
    return DipoleSplinePSF{Float64,eltype(splines)}(splines, x, y, z,
        first(x), last(x), first(y), last(y), max(first(z), lowest), last(z), order, coverslip)
end

# --- One table of the six ---

# The samples a spline goes through.
_samples(spline) = [spline.itp(Tuple(i)...) for i in CartesianIndices(size(spline))]

"""
    SplinePSF(psf::DipoleSplinePSF, dipole::DipoleVector; constraint::Real=1)
    SplinePSF(psf::DipoleSplinePSF, moments::DipoleMoments)

One table on the same grid for dyes of one direction, for a program that takes only a `SplinePSF`.
`constraint=0` gives the table of a dye that turns freely, for any `dipole`. The table keeps the light of
the direction: it holds more or less than that of a dye that turns freely, see [`DipoleSplinePSF`](@ref).
"""
SplinePSF(psf::DipoleSplinePSF, dipole::DipoleVector; constraint::Real=1) =
    SplinePSF(psf, DipoleMoments(dipole; constraint))
SplinePSF(psf::DipoleSplinePSF, moments::DipoleMoments) = _one_table(_for_dye(psf, moments))
function _one_table(p::_TableView)
    psf = p.psf
    mixed = zeros(size(first(psf.splines)))
    foreach((w, spline) -> _add_samples!(mixed, w, spline), p.mix, _mixed_splines(p))
    mixed .= max.(mixed, 0)
    return _table_3d(mixed, psf.x_range, psf.y_range, psf.z_range, psf.interp_order, psf.z_min, psf.coverslip)
end
function _add_samples!(sum, w, spline)
    for i in CartesianIndices(sum)
        sum[i] += w * spline.itp(Tuple(i)...)
    end
    return sum
end

function Base.show(io::IO, psf::DipoleSplinePSF)
    size_um = map(ends -> round(ends[2] - ends[1], digits=2),
        ((psf.x_min, psf.x_max), (psf.y_min, psf.y_max), (psf.z_min, psf.z_max)))
    order = get(Dict(0 => "constant", 1 => "linear", 3 => "cubic"), psf.interp_order, "order $(psf.interp_order)")
    print(io, "DipoleSplinePSF(6 tables of $(length(psf.y_range))×$(length(psf.x_range))×",
        "$(length(psf.z_range)), $(join(size_um, "×"))μm, $order)")
end
