# src/emitters.jl

import SMLMData: AbstractEmitter 

"""
    DipoleVector{T<:Real}

A normalized 3D dipole orientation. Every constructor normalizes nonzero inputs.
All input components must be finite. Normalization uses a working type promoted
from the floating-point types of every input and the requested component type.
Conversion to the requested type must preserve a finite, nonzero direction.
The zero vector is allowed for rotating-PSF metadata; fixed dipoles must be nonzero.
The untyped factory promotes integers and rationals to floating point.
`DipoleVector{T}(px, py, pz)` retains `T`. Integer and rational types require
exactly representable normalized components; otherwise use a floating-point type
or the untyped `DipoleVector(px, py, pz)`. Integer types allow unit axes and zero.

# Fields
- `px::T`: x component of the dipole vector
- `py::T`: y component of the dipole vector
- `pz::T`: z component of the dipole vector
"""
struct DipoleVector{T<:Real}
    px::T
    py::T
    pz::T

    function DipoleVector{T}(px::Real, py::Real, pz::Real) where {T<:Real}
        all(isfinite, (px, py, pz)) || throw(ArgumentError(
            "Dipole components must be finite; supply finite orientation components"))
        if T <: Union{Integer,Rational}
            x, y, z = _exact_dipole_components(T, px, py, pz)
            return new{T}(x, y, z)
        end
        W = promote_type(float(typeof(px)), float(typeof(py)), float(typeof(pz)), float(T))
        x, y, z = W(px), W(py), W(pz)
        scale = max(abs(x), abs(y), abs(z))
        iszero(scale) && return new{T}(T(x), T(y), T(z))
        x, y, z = x / scale, y / scale, z / scale
        magnitude = sqrt(x^2 + y^2 + z^2)
        normalized = T.((x / magnitude, y / magnitude, z / magnitude))
        all(isfinite, normalized) && !all(iszero, normalized) || throw(ArgumentError(
            "Normalized dipole conversion must preserve a finite nonzero direction; " *
            "use a wider floating-point type or the untyped DipoleVector(px, py, pz)"))
        return new{T}(normalized...)
    end
end

function DipoleVector(px::Real, py::Real, pz::Real)
    T = float(promote_type(typeof(px), typeof(py), typeof(pz)))
    return DipoleVector{T}(px, py, pz)
end

function _dipole_type_error(T)
    return ArgumentError(
        "Normalized dipole components are not exactly representable in $T; " *
        "use a floating-point type or the untyped DipoleVector(px, py, pz)")
end

# Exact arithmetic distinguishes rational unit vectors from irrational directions.
function _exact_dipole_components(::Type{T}, px, py, pz) where {T}
    q = Rational{BigInt}.((px, py, pz))
    norm² = sum(abs2, q)
    iszero(norm²) && return (zero(T), zero(T), zero(T))
    a, b = numerator(norm²), denominator(norm²)
    na, nb = isqrt(a), isqrt(b)
    na^2 == a && nb^2 == b || throw(_dipole_type_error(T))
    normalized = q ./ (na // nb)
    try
        result = T.(normalized)
        result == normalized || throw(_dipole_type_error(T))
        return result
    catch e
        e isa InexactError || e isa OverflowError || rethrow()
        throw(_dipole_type_error(T))
    end
end

function _require_fixed_dipole(dipole::DipoleVector)
    all(iszero, (dipole.px, dipole.py, dipole.pz)) && throw(ArgumentError(
        "A fixed dipole must be nonzero; supply a nonzero dipole orientation"))
    return dipole
end

"""
    DipoleEmitter3D{T} <: AbstractEmitter

3D dipole emitter with position, orientation and optical properties.

`DipoleEmitter3D{T}(x, y, z, photons, dipole)` retains `T` when its normalized
orientation and scalar arguments are representable in `T`. Otherwise use a
floating-point type or the untyped `DipoleEmitter3D(x, y, z, photons, dipole)`,
which promotes integer and rational inputs to floating point.

# Fields
- `x::T`: x-coordinate in microns
- `y::T`: y-coordinate in microns 
- `z::T`: z-coordinate in microns
- `photons::T`: number of photons
- `dipole::DipoleVector{T}`: dipole orientation vector
- `constraint::T`: 1 for a dipole that is fixed (default), 0 for one that turns freely; set it with
  the keyword `constraint`. See [`DipoleMoments`](@ref)

A PSF made for one dipole is normalized to it. A PSF that draws any direction,
[`supports_dipoles`](@ref), takes `photons` as for a dye that turns freely, and the light in the image
depends on the direction.
"""
mutable struct DipoleEmitter3D{T} <: AbstractEmitter
    x::T
    y::T
    z::T 
    photons::T
    dipole::DipoleVector{T}
    constraint::T

    function DipoleEmitter3D{T}(x::Real, y::Real, z::Real, photons::Real,
        dipole::DipoleVector; constraint::Real=1) where {T<:Real}
        _require_fixed_dipole(dipole)
        _check_constraint(constraint)
        try
            orientation = DipoleVector{T}(dipole.px, dipole.py, dipole.pz)
            return new{T}(T(x), T(y), T(z), T(photons), orientation, T(constraint))
        catch e
            if e isa InexactError || e isa OverflowError || e isa ArgumentError
                throw(ArgumentError(
                    "Emitter values or normalized dipole cannot be represented in $T; " *
                    "use a floating-point type or the untyped " *
                    "DipoleEmitter3D(x, y, z, photons, dipole)"))
            end
            rethrow()
        end
    end
end

"""
    DipoleEmitter3D(x::Real, y::Real, z::Real, photons::Real, dipole::DipoleVector;
                    constraint::Real=1)

Create an emitter at `(x, y, z)` in microns with the given photon count and a
normalized, nonzero dipole orientation. Numeric arguments promote together;
integer and rational inputs promote to floating point.
Returns a `DipoleEmitter3D`; use a nonzero `dipole` for a fixed emitter.
`constraint` is 1 for a fixed dipole and falls to 0 for one that turns freely.

# Examples
```julia
emitter = DipoleEmitter3D(1.0, 1.0, 0.0, 1000.0, DipoleVector(2.0, 0.0, 0.0))
wobbling = DipoleEmitter3D(1.0, 1.0, 0.0, 1000.0, DipoleVector(2.0, 0.0, 0.0); constraint=0.7)
```
"""
function DipoleEmitter3D(x::Real, y::Real, z::Real, photons::Real,
    dipole::DipoleVector; constraint::Real=1)
    T = float(promote_type(typeof(x), typeof(y), typeof(z), typeof(photons),
        typeof(dipole.px), typeof(constraint)))
    return DipoleEmitter3D{T}(x, y, z, photons, dipole; constraint)
end

# Constructor with vector normalization
"""
    DipoleEmitter3D(x::Real, y::Real, z::Real, photons::Real,
                    dx::Real, dy::Real, dz::Real; constraint::Real=1)

Create a `DipoleEmitter3D` with specified position, number of photons, and dipole orientation.
The dipole orientation vector will be normalized and must be nonzero.

# Arguments
- `x::Real`: x-coordinate in microns
- `y::Real`: y-coordinate in microns
- `z::Real`: z-coordinate in microns
- `photons::Real`: number of photons
- `dx::Real`: x component of dipole orientation (normalized)
- `dy::Real`: y component of dipole orientation (normalized)
- `dz::Real`: z component of dipole orientation (normalized)
- `constraint::Real`: 1 for a fixed dipole, 0 for one that turns freely
"""
function DipoleEmitter3D(x::Real, y::Real, z::Real, photons::Real,
                        dx::Real, dy::Real, dz::Real; constraint::Real=1)
    return DipoleEmitter3D(x, y, z, photons, DipoleVector(dx, dy, dz); constraint)
end

_check_constraint(g) = 0 <= _primal(g) <= 1 || throw(ArgumentError(
    "constraint=$g must be from 0, a dipole that turns freely, to 1, a fixed one"))

"""
    DipoleMoments(direction::DipoleVector; constraint::Real=1)
    DipoleMoments(xx, yy, zz, xy, xz, yz)

Second moments of the direction of a dye while it is imaged. Its image depends on nothing else about
how it is turned.

For a direction p and a constraint g they are the elements of `g p pᵀ + (1 - g)/3 I`: a dye that is
fixed has `constraint=1` and one that turns freely 0, whatever its direction. In between it wobbles
evenly about `direction`. [Zhang and Lew](https://arxiv.org/abs/1811.09017) call g the
rotational constraint. The six numbers themselves, the averages of `px*px`, `py*py`, `pz*pz`,
`px*py`, `px*pz` and `py*pz` over the exposure, describe any other motion.

# Fields
- `xx`, `yy`, `zz`, `xy`, `xz`, `yz`: the moments; `xx + yy + zz` is 1. The axes are those of the
  emitter: x and y of the camera, and z from the coverslip into the sample

# Examples
```julia
fixed = DipoleMoments(DipoleVector(1.0, 0.0, 1.0))
wobbling = DipoleMoments(DipoleVector(1.0, 0.0, 1.0); constraint=0.7)
in_plane = DipoleMoments(0.5, 0.5, 0.0, 0.0, 0.0, 0.0)    # turns freely in the plane of the camera
```

See also [`dipole_moments`](@ref), [`DipoleSplinePSF`](@ref).
"""
struct DipoleMoments{T<:Real}
    xx::T
    yy::T
    zz::T
    xy::T
    xz::T
    yz::T

    function DipoleMoments{T}(xx::Real, yy::Real, zz::Real, xy::Real, xz::Real, yz::Real) where {T<:Real}
        six = map(m -> float(_primal(m)), (xx, yy, zz, xy, xz, yz))
        rounding = maximum(m -> Float64(eps(typeof(m))), six)
        _check_moments(map(Float64, six)..., max(1e-4, 8 * rounding))
        return new{T}(xx, yy, zz, xy, xz, yz)
    end
end

function DipoleMoments(xx::Real, yy::Real, zz::Real, xy::Real, xz::Real, yz::Real)
    six = promote(float(xx), float(yy), float(zz), float(xy), float(xz), float(yz))
    return DipoleMoments{typeof(first(six))}(six...)
end

function DipoleMoments(direction::DipoleVector; constraint::Real=1)
    _require_fixed_dipole(direction)
    _check_constraint(constraint)
    # Double precision at least, so that a direction rounded to single or half keeps a trace of 1.
    T = promote_type(Float64, typeof(direction.px), typeof(constraint))
    g, x, y, z = T(constraint), T(direction.px), T(direction.py), T(direction.pz)
    free, fixed = (1 - g) / 3, g / (x^2 + y^2 + z^2)
    return DipoleMoments{T}(fixed * x^2 + free, fixed * y^2 + free, fixed * z^2 + free,
        fixed * x * y, fixed * x * z, fixed * y * z)
end

# Whether the moments are those of a dye that turns freely, which has no direction.
_turns_freely(m::DipoleMoments) = all(d -> abs(_primal(d)) <= 1e-6,
    (m.xx - 1 / 3, m.yy - 1 / 3, m.zz - 1 / 3, m.xy, m.xz, m.yz))

# Averages of products of the components of unit vectors: their trace is 1, and no combination of
# directions has a negative average square, so no principal minor is negative. The tolerance is that
# of a long sum in single precision.
function _check_moments(xx, yy, zz, xy, xz, yz, tolerance)
    all(isfinite, (xx, yy, zz, xy, xz, yz)) && abs(xx + yy + zz - 1) <= tolerance &&
        min(xx, yy, zz) >= -tolerance &&
        min(xx * yy - xy^2, xx * zz - xz^2, yy * zz - yz^2) >= -tolerance &&
        xx * (yy * zz - yz^2) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz) >= -tolerance ||
        throw(ArgumentError("These are not the second moments of a direction: " *
            "xx=$xx, yy=$yy, zz=$zz, xy=$xy, xz=$xz, yz=$yz. xx + yy + zz must be 1, and the " *
            "matrix they form must have no negative eigenvalue"))
    return nothing
end

"""
    dipole_moments(emitter::AbstractEmitter)

How the dye of `emitter` is turned: its [`DipoleMoments`](@ref), or `nothing` for a dye that turns
freely, as every emitter does that has no method of its own.

`integrate_pixels` asks this of every emitter, and draws one that has moments with the image of its own
direction where the PSF can, see [`supports_dipoles`](@ref). Any other PSF accepts only the moments of a
dye that turns freely. An emitter type of your own that has a direction needs one method:

```julia
MicroscopePSFs.dipole_moments(e::MyEmitter) = DipoleMoments(e.direction; constraint=e.constraint)
```
"""
dipole_moments(::AbstractEmitter) = nothing
dipole_moments(e::DipoleEmitter3D) = DipoleMoments(e.dipole; constraint=e.constraint)

