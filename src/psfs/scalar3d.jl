# src/psfs/scalar3d.jl

"""
    ScalarPSF(nₐ::Real, λ::Real, n::Real;
                pupil=nothing,
                pupil_data::Union{Nothing,AbstractMatrix}=nothing,
                zernike_coeffs=nothing,
                grid_size::Integer=128)

Create a scalar 3D PSF with the specified optical parameters.

# Arguments
- `nₐ`: Numerical aperture
- `λ`: Wavelength in microns
- `n`: Refractive index of the medium

The numerical aperture must satisfy `nₐ <= n`, including positional construction
with a supplied pupil. The positional `ScalarPSF(nₐ, λ, n, pupil)` stores the pupil as given
and warns when its energy is not 1: images hold that many times the photons.

# Keyword Arguments
- `pupil`: Optional pre-created PupilFunction for the same `nₐ` and `λ`; a normalized copy with
  the index `n` is stored, and the given pupil is not changed
- `pupil_data`: Optional complex matrix to initialize the pupil function
- `zernike_coeffs`: Optional ZernikeCoefficients for aberrations
- `grid_size`: Generated pupil grid size (default: 128); a supplied `pupil` or
  `pupil_data` retains its own grid. The field is zero at and beyond `L/2` in
  either lateral coordinate relative to the emitter, where
  `L = (grid_size - 1) * λ / (2nₐ)` in microns uses the actual pupil grid size.
  A larger `grid_size` widens the field. For NA 1.4 and λ 0.6 microns, grid 128
  gives `L/2 ≈ 13.61` microns.
  See the ScalarPSF guide for the accuracy and time of both grids 64 and 128.

# Returns
- `ScalarPSF`: 3D PSF with scalar diffraction model

Evaluate intensity with `psf(x, y, z)`, the squared magnitude of the complex
field at coordinates in microns relative to the emitter.

# Notes
- `pupil`, `pupil_data`, and `zernike_coeffs` each give the whole pupil: supply one. More are
  accepted when they give the same pupil, such as a pupil and the coefficients it was made from
- If none are provided, creates an unaberrated pupil
- The constructed PSF stores Zernike coefficients converted to its element type
- Evaluation returns Float32 for a `ScalarPSF{Float32}` with Float32 x, y, and z.
  Optics promote with the supplied pupil, pupil data, or coefficient element type.
  With Float32 optics, Float64 coefficients or pupil components produce a Float64 PSF.
- If no pupil, pupil data, or coefficients are supplied, default coefficients are
  Float32 only when all three optical arguments are Float32; otherwise they are Float64
- A supplied pupil must have finite positive energy inside the circular aperture

# Examples
```julia
# Create an unaberrated PSF
psf = ScalarPSF(1.4, 0.532, 1.518)

# Create PSF with Zernike aberrations
zc = ZernikeCoefficients(15)
zc.phase[5] = 0.5  # Add 0.5 rad RMS of oblique astigmatism
psf = ScalarPSF(1.4, 0.532, 1.518; zernike_coeffs=zc)
```
"""
function ScalarPSF(
        nₐ::Real, λ::Real, n::Real;
        pupil::Union{Nothing, PupilFunction} = nothing,
        pupil_data::Union{Nothing, AbstractMatrix} = nothing,
        zernike_coeffs::Union{Nothing, ZernikeCoefficients} = nothing,
        grid_size::Integer = 128
    )
    
    # Add this check to enforce n ≥ NA
    n >= nₐ || throw(ArgumentError("Refractive index (n=$n) must be ≥ numerical aperture (NA=$nₐ). " * 
                                  "This is a physical constraint since NA = n·sin(θ). " *
                                  "Consider using VectorPSF for proper handling of index mismatch."))
    
    T = nₐ isa Float32 && λ isa Float32 && n isa Float32 ? Float32 : Float64
    pupil_func = if !isnothing(pupil)
        copy(pupil)    # normalized below; the caller's pupil is left as given
    elseif !isnothing(pupil_data)
        PupilFunction(nₐ, λ, n, pupil_data)
    else
        zernike_coeffs_out = isnothing(zernike_coeffs) ?
            ZernikeCoefficients(1; T = T) : zernike_coeffs
        PupilFunction(nₐ, λ, n, zernike_coeffs_out; grid_size = Int(grid_size))
    end

    if count(!isnothing, (pupil, pupil_data, zernike_coeffs)) > 1
        agrees(other) = _same_pupil(pupil_func, other)
        (isnothing(pupil_data) || agrees(PupilFunction(nₐ, λ, n, pupil_data))) &&
            (isnothing(zernike_coeffs) || agrees(PupilFunction(
                nₐ, λ, n, zernike_coeffs; grid_size = size(pupil_func.field, 1)))) ||
            throw(ArgumentError("pupil, pupil_data and zernike_coeffs each give the whole " *
                "pupil, and these differ; supply one of them"))
    end

    normalize!(pupil_func)

    return ScalarPSF(nₐ, λ, n, pupil_func, zernike_coeffs)
end

"""
    amplitude(psf::ScalarPSF{T}, x::Real, y::Real, z::Real) where {T}

Calculate complex amplitude at a 3D position using scalar diffraction theory.

# Arguments
- `psf`: ScalarPSF instance
- `x, y, z`: Position in microns relative to PSF center

# Returns
- Complex amplitude at the specified position

# Notes
- Uses Fourier optics to propagate from pupil to image space
- Accounts for defocus and aberrations encoded in the pupil function
"""
function amplitude(psf::ScalarPSF{T}, x::Real, y::Real, z::Real) where {T}
    # Use existing PupilFunction amplitude method
    return amplitude(psf.pupil, x, y, z)
end

function (psf::ScalarPSF)(x::Real, y::Real, z::Real)
    return abs2(amplitude(psf, x, y, z))
end

# Generic pixel integration handles z-coordinates for scalar PSFs.

dipole_fields(psf::ScalarPSF, x::Real, y::Real, z::Real) = [[amplitude(psf, x, y, z)]]

# --- Evaluation on a grid of points ---

_separates(::ScalarPSF, ::Real) = true
_lateral_limits(psf::ScalarPSF) = _window_limits(psf.pupil)

# `dipole_fields` at every point of a grid: one array [y, x, component] per dipole.
function _dipole_field_grids(psf::ScalarPSF{T}, xs, ys, z::Real) where {T}
    p = psf.pupil
    _check_scalar_defocus(p, z)
    kpixel, halfwidth, k₀² = kpixelsize(p), _alias_free_halfwidth(p), k₀(p)^2
    pupil = map(CartesianIndices(p.field)) do I
        _, _, kr2, inside = _pupil_sample(p, I[2], I[1])
        phase = cis(2π * z * sqrt(complex(k₀² - kr2)))
        inside ? p.field[I] * phase * kpixel^2 : zero(phase)
    end
    waves(coordinates) = _lateral_waves(coordinates, size(pupil, 1), kpixel, halfwidth)
    E = _grid_field(pupil, waves(xs), waves(ys))
    # The element type `amplitude` has at one point.
    X = promote_type(eltype(xs), eltype(ys), typeof(z))
    R = T === X === Float32 ? Float32 : promote_type(Float64, T, X)
    return [convert(Array{Complex{R},3}, reshape(E, size(E)..., 1))]
end

function Base.show(io::IO, psf::ScalarPSF)
    print(io, "ScalarPSF(NA=$(psf.nₐ), λ=$(psf.λ)μm, n=$(psf.n))")
    if !isnothing(psf.zernike_coeffs)
        print(io, " with $(length(psf.zernike_coeffs)) Zernike terms")
    end
end
