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
and refuses one whose energy is not 1.

# Keyword Arguments
- `pupil`: Optional pre-created PupilFunction for the same `nₐ`, `λ` and `n`; a normalized copy is stored, and the given
  pupil is not changed
- `pupil_data`: Optional complex matrix to initialize the pupil function
- `zernike_coeffs`: Optional ZernikeCoefficients for aberrations
- `grid_size`: Generated pupil grid size (default: 128); a supplied `pupil` or
  `pupil_data` retains its own grid. The field is zero at and beyond `L/2` in
  either lateral coordinate relative to the emitter, where
  `L = (grid_size - 1) * λ / (2nₐ)` in microns uses the actual pupil grid size.
  A larger `grid_size` widens the field. For NA 1.4 and λ 0.6 microns, grid 128
  gives `L/2 ≈ 13.61` microns.
  Grid 128 takes about four times the evaluation time of grid 64. See the
  ScalarPSF guide for the optics, accuracy, and tabulation measurements.

# Returns
- `ScalarPSF`: 3D PSF with scalar diffraction model

Evaluate intensity with `psf(x, y, z)`, the squared magnitude of the complex
field at coordinates in microns relative to the emitter.

# Notes
- At most one of `pupil`, `pupil_data`, and `zernike_coeffs` may be given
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
    
    count(!isnothing, (pupil, pupil_data, zernike_coeffs)) <= 1 || throw(ArgumentError(
        "pupil, pupil_data and zernike_coeffs each give the whole pupil; supply one of them"))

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

    normalize!(pupil_func)
    stored_coeffs = !isnothing(zernike_coeffs) ? zernike_coeffs : nothing
    
    return ScalarPSF(nₐ, λ, n, pupil_func, stored_coeffs)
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

function Base.show(io::IO, psf::ScalarPSF)
    print(io, "ScalarPSF(NA=$(psf.nₐ), λ=$(psf.λ)μm, n=$(psf.n))")
    if !isnothing(psf.zernike_coeffs)
        print(io, " with $(length(psf.zernike_coeffs)) Zernike terms")
    end
end
