# src/pupil.jl

# Lengths are in microns. The ranges are those of the manual's Conventions page, and a length
# given in nanometers falls outside them. An image whose every length is in another unit is
# right, since a PSF scales with its lengths, so this warns. The limits are compared in the
# value's own type: 0.1f0 is inside.
function _check_micron_length(name, value::Real, lo, hi)
    isfinite(value) && value > 0 || throw(ArgumentError(
        "$name = $value must be finite and positive"))
    T = typeof(float(value))
    T(lo) <= value <= T(hi) || _warn_micron_length(name, value, lo, hi)
    return nothing
end
@noinline function _warn_micron_length(name, value, lo, hi)
    @warn "$name = $value is outside $lo to $hi μm. Lengths are in microns (600 nm is 0.6); " *
        "in another unit an image is right only if every length is in it, pixel edges and " *
        "emitter positions included" _id = (name, value) maxlog = 1
    return nothing
end
_check_wavelength(λ::Real) = _check_micron_length("Wavelength λ", λ, 0.1, 10)

"""
    PupilFunction{T}

Represents a pupil function with physical parameters.

# Fields
- `nₐ`: Numerical aperture
- `λ`: Wavelength in μm
- `n`: Refractive index
- `field`: Square complex field array with at least two samples per axis
"""
struct PupilFunction{T<:AbstractFloat}
    nₐ::T
    λ::T
    n::T
    field::Array{Complex{T},2}

    function PupilFunction(nₐ::Real, λ::Real, n::Real, field::Array{<:Complex})
        nₐ > 0 || throw(ArgumentError("Numerical aperture must be positive"))
        _check_wavelength(λ)
        n > 0 || throw(ArgumentError("Refractive index must be positive"))
        ndims(field) == 2 && size(field, 1) == size(field, 2) &&
            size(field, 1) >= 2 || throw(ArgumentError(
                "Pupil field must be square with at least two samples per axis; " *
                "supply a square field"))
        T = float(promote_type(typeof(nₐ), typeof(λ), typeof(n), real(eltype(field))))
        new{T}(T(nₐ), T(λ), T(n), convert(Array{Complex{T}}, field))
    end
end

# Computed properties
"""
    kmax(p::PupilFunction)

Get maximum spatial frequency in μm⁻¹"""
kmax(p::PupilFunction) = p.nₐ / p.λ

"""
    k₀(p::PupilFunction)

Get central wavevector magnitude in μm⁻¹"""
k₀(p::PupilFunction) = p.n / p.λ

"""
    kpixelsize(p::PupilFunction)

Get pupil plane sampling in μm⁻¹"""
kpixelsize(p::PupilFunction) = 2kmax(p) / (size(p.field, 1) - 1)

# Whether two optical parameters are the same number. One of them may have passed through
# Float32, which rounds by up to 6e-8 and leaves no trace in the type.
_same_optics(a::Real, b::Real) = isapprox(a, b; rtol=1e-6)

# Whether two pupils give the same image: the same field inside the aperture, up to a factor. The
# caller uses the first, and a phase in the factor shifts the fringes of two objectives.
function _same_pupil(a::PupilFunction, b::PupilFunction)
    size(a.field) == size(b.field) || return false
    inside = [_pupil_sample(a, I[2], I[1])[4] for I in CartesianIndices(a.field)]
    u, v = a.field[inside], b.field[inside]
    iszero(v) && return false
    factor = dot(v, u) / dot(v, v)
    same = isapprox(u, v .* factor; rtol=1e-3)
    same && abs(angle(factor)) > 1e-3 && @warn "The pupil and the other description given for it " *
        "differ by a constant phase of $(round(angle(factor); sigdigits=3)) rad, and that of the " *
        "pupil is used. It changes no image of one objective, but shifts the fringes of a FourPiPSF" maxlog = 1
    return same
end

# The pupil sum resolves a defocus while its phase turns by less than a quarter cycle from
# one sample to the next. The turn is the pupil step times the lateral distance a ray travels,
# d*k/sqrt(k₀² - k²) for each medium it crosses a distance d in, taken here at k, 95 percent of
# the aperture (90 percent of its area).
function _check_defocus_sampling(kpixel, grid_size, k, paths::Vararg{Tuple{Real,Real}})
    shift = abs(sum(((d, k₀),) -> _primal(d) * k / sqrt(k₀^2 - k^2), paths))
    kpixel * shift > 0.25 && _warn_defocus_sampling(shift, grid_size, kpixel)
    return nothing
end
@noinline function _warn_defocus_sampling(shift, grid_size, kpixel)
    isfinite(shift) || return nothing
    needed = ceil(Int, 4 * kpixel * (grid_size - 1) * shift) + 1
    @warn "Defocus too large for a pupil grid of $grid_size: errors exceed about 5 percent of " *
        "the brightest value in this plane. Use grid_size ≥ $needed" maxlog = 1
    return nothing
end

_check_scalar_defocus(p::PupilFunction, z) = _check_defocus_sampling(
    kpixelsize(p), size(p.field, 1), 0.95 * min(kmax(p), k₀(p)), (z, k₀(p)))

# Half width of the sampled pupil's alias-free image field, in emitter coordinates.
_alias_free_halfwidth(p) = inv(2kpixelsize(p))
_window_limits(pupil) = (h = _alias_free_halfwidth(pupil); ((-h, h), (-h, h)))

@inline function _outside_field_window(x::Real, halfwidth::Real)
    p = _primal(x)
    return p <= -halfwidth || p >= halfwidth
end

"""
    copy(p::PupilFunction)

Return a deep copy of `p` with an independent `field` array.
"""
Base.copy(p::PupilFunction) = PupilFunction(p.nₐ, p.λ, p.n, copy(p.field))

# A pupil converts to another floating-point element type, so a PSF whose optics promote to a
# wider type than its supplied pupil can hold it. The same type returns the pupil itself.
Base.convert(::Type{PupilFunction{T}}, p::PupilFunction{T}) where {T} = p
Base.convert(::Type{PupilFunction{T}}, p::PupilFunction) where {T} =
    PupilFunction(T(p.nₐ), T(p.λ), T(p.n), convert(Array{Complex{T}}, p.field))

"""
    PupilFunction(nₐ::Real, λ::Real, n::Real, 
                  zc::ZernikeCoefficients;
                  grid_size::Int=64)

Create a PupilFunction from ZernikeCoefficients type.

# Arguments
- `nₐ`: Numerical aperture
- `λ`: Wavelength in microns
- `n`: Refractive index
- `zc`: ZernikeCoefficients containing amplitude and phase coefficients

# Keyword Arguments
- `grid_size`: Size of square sampling grid (default: 64). The field is zero at
  and beyond `L/2` in either lateral coordinate relative to the emitter, where
  `L = (grid_size - 1) * λ / (2nₐ)` in microns. A larger `grid_size` widens the field.
  For grid 128, NA 1.4 and λ 0.6 microns, `L/2 ≈ 13.61` microns.

# Returns
- `PupilFunction` with complex field computed from Zernike polynomials

Magnitude coefficients are absolute. The amplitude is `Σⱼ zc.mag[j] Zⱼ` with no offset
added, so unit amplitude needs `zc.mag[1] = 1`, which `ZernikeCoefficients(n)` sets.
A caller holding offsets from unit amplitude must add 1 to `zc.mag[1]`: `1 + 0.06 Z₅` is
`mag[1] = 1, mag[5] = 0.06`, while `mag[5] = 0.06` alone gives `0.06 Z₅` and no error.
With every magnitude zero the field is zero, so a phase-only pupil also needs
`mag[1] = 1`; `ScalarPSF(...; zernike_coeffs)` and `VectorPSF(...; base_zernike)` refuse
that field.
"""
function PupilFunction(nₐ::Real, λ::Real, n::Real,
    zc::ZernikeCoefficients;
    grid_size::Int=64)
    T = float(promote_type(typeof(nₐ), typeof(λ), typeof(n), eltype(zc.phase)))
    field = Zernike._evaluate_pupil(zc, grid_size, T)

    return PupilFunction(nₐ, λ, n, field)
end


# Aperture membership is exact grid geometry, the same for every precision of the pupil and
# of the evaluation: kr2 < kmax^2 is (2i - N - 1)^2 + (2j - N - 1)^2 < (N - 1)^2, whole
# numbers held exactly in Float64. A sample exactly on the rim is outside.
@inline function _pupil_sample(p::PupilFunction, i, j)
    center = (size(p.field, 1) + 1) / 2
    kpix = kpixelsize(p)
    kx = kpix * (i - center)
    ky = kpix * (j - center)
    kr2 = kx^2 + ky^2
    return kx, ky, kr2, _inside_aperture(i, j, center, <)
end

@inline _inside_aperture(i, j, center, cmp) =
    cmp((2i - 2center)^2 + (2j - 2center)^2, (2center - 2)^2)

function _pupil_energy(p::PupilFunction{T}) where {T}
    sz = size(p.field, 1)
    kpix = kpixelsize(p)
    W = promote_type(T, Float32)    # a Float16 sum stops growing at a few thousand samples
    energy = zero(W)
    for i in 1:sz, j in 1:sz
        _, _, _, inside = _pupil_sample(p, i, j)
        if inside
            energy += abs2(Complex{W}(p.field[j, i]))
        end
    end
    return energy * kpix^2
end

# Normalization
"""
    normalize!(p::PupilFunction)

Normalize to unit energy inside the strict circular aperture used by `amplitude`.
The field must have finite positive energy there; zero fields may be stored but
cannot be normalized. Samples outside the aperture do not contribute.
"""
function normalize!(p::PupilFunction)
    # Energy normalization using Parseval's theorem
    total_energy = _pupil_energy(p)
    isfinite(total_energy) && total_energy > 0 || throw(ArgumentError(
        "Pupil energy must be finite and positive inside the aperture; " *
        "supply a finite nonzero field"))
    p.field ./= sqrt(total_energy)
    return p
end

# Display and visualization
function Base.show(io::IO, p::PupilFunction)
    sz = size(p.field, 1)
    print(io, "PupilFunction(NA=$(p.nₐ), λ=$(p.λ)μm, n=$(p.n), $(sz)x$(sz))")
end

# Utility functions for pupil manipulation
"""
    apply_defocus!(p::PupilFunction, z::Real)

Apply defocus phase to pupil function for propagation distance z.
"""
function apply_defocus!(p::PupilFunction, z::Real)
    sz = size(p.field, 1)

    for i in 1:sz, j in 1:sz
        _, _, kr2, inside = _pupil_sample(p, i, j)
        if inside
            kz = sqrt(complex(k₀(p)^2 - kr2))
            p.field[j, i] *= exp(2π * im * z * kz)
        end
    end
    return p
end

"""
    apply_aperture!(p::PupilFunction, radius::Real=1.0)

Apply circular aperture to pupil function. Radius is relative to NA.
"""
function apply_aperture!(p::PupilFunction, radius::Real=1.0)
    sz = size(p.field, 1)
    xs = ys = range(-1, 1, length=sz)

    for i in 1:sz, j in 1:sz
        x, y = xs[i], ys[j]
        if sqrt(x^2 + y^2) > radius
            p.field[j, i] = 0
        end
    end
    return p
end

"""
    amplitude(p::PupilFunction, x::Real, y::Real, z::Real)

Calculate complex amplitude from pupil function integration.

# Arguments
- `p::PupilFunction`: Pupil function
- `x::Real`: X position in μm
- `y::Real`: Y position in μm
- `z::Real`: Z position in μm"""
function amplitude(p::PupilFunction{T}, x::Real, y::Real, z::Real) where {T}
    all_float32 = T === Float32 && x isa Float32 && y isa Float32 && z isa Float32
    C = all_float32 ? Float32 : Float64
    R = promote_type(C, T, typeof(x), typeof(y), typeof(z))
    if isnan(x) || isnan(y) || isnan(z)
        return Complex{R}(NaN, NaN)
    end
    _check_scalar_defocus(p, z)
    halfwidth = _alias_free_halfwidth(p)
    if _outside_field_window(x, halfwidth) || _outside_field_window(y, halfwidth)
        return zero(Complex{R})
    end
    sz = size(p.field, 1)
    kpix = kpixelsize(p)
    # Keep Float32 phase arithmetic, with enough range for the unweighted field sum.
    A = all_float32 ? Float64 : R
    result = zero(Complex{A})
    k₀² = k₀(p)^2

    @inbounds for i in 1:sz, j in 1:sz
        kx, ky, kr2, inside = _pupil_sample(p, i, j)
        if inside
            if all_float32
                kx, ky, kr2 = Float32(kx), Float32(ky), Float32(kr2)
            end
            delta = k₀² - kr2
            field = all_float32 ? ComplexF64(p.field[j, i]) : p.field[j, i]
            if all_float32 && delta >= 0
                kz = complex(sqrt(delta))
                phase = 2C(π) * (x * kx + y * ky + z * kz)
                result += field * exp(im * phase)
            else
                kz = sqrt(complex(delta))
                phase = 2C(π) * (x * kx + y * ky + z * kz)
                propagator = all_float32 ? exp(im * ComplexF64(phase)) : exp(im * phase)
                result += field * propagator
            end
        end
    end

    return all_float32 ? ComplexF32(result * Float64(kpix)^2) : result * kpix^2
end

# exp(2πi(kx x + ky y)) is a factor in x times one in y, so on a grid of points the sum over
# the pupil is one sum over ky and then one over kx. Complex matrices are pairs of real ones
# here, in plain loops: Enzyme cannot reverse the BLAS product of complex matrices, whose
# threads would also compete with those of a caller that makes many images at once.

# The factors of one axis, [pupil sample, coordinate]; zero outside the field window.
function _lateral_waves(coordinates, grid_size, kpixel, halfwidth)
    center = (grid_size + 1) / 2
    waves = map(Iterators.product(1:grid_size, coordinates)) do (i, u)
        wave = sincos(2π * ((i - center) * kpixel * u))
        _outside_field_window(u, halfwidth) ? zero.(wave) : wave
    end
    return last.(waves), first.(waves)
end

# Field [y, x] at every point of the grid. The pupil [ky, kx] holds its axial phase and the
# area of a sample, and is zero outside its aperture.
function _grid_field(pupil, waves_x, waves_y)
    strips = _transpose_product((real.(pupil), imag.(pupil)), waves_y)    # [kx, y]
    return complex.(_transpose_product(strips, waves_x)...)
end

# transpose(a) * b
function _transpose_product((ar, ai), (br, bi))
    T = promote_type(eltype(ar), eltype(br))
    re, im = (Matrix{T}(undef, size(ar, 2), size(br, 2)) for _ in 1:2)
    for j in axes(br, 2), i in axes(ar, 2)
        r = s = zero(T)
        @inbounds @simd for n in axes(ar, 1)
            r += ar[n, i] * br[n, j] - ai[n, i] * bi[n, j]
            s += ar[n, i] * bi[n, j] + ai[n, i] * br[n, j]
        end
        re[i, j], im[i, j] = r, s
    end
    return re, im
end
