# src/psfs/vector3d.jl

"""
    VectorPSF(nₐ::Real, λ::Real, dipole::DipoleVector;
                base_pupil::Union{Nothing, PupilFunction}=nothing,
                base_zernike::Union{Nothing, ZernikeCoefficients}=nothing,
                n_medium::Real=1.33,
                n_coverslip::Real=1.52,
                n_immersion::Real=1.52,
                z_stage::Real=zero(float(nₐ)),
                grid_size::Integer=128)

Create a vector PSF using either a pupil-based or Zernike-based approach.
The numerical aperture must satisfy `nₐ <= n_immersion`.
When `n_medium == n_coverslip`, use `nₐ <= 0.995 * n_medium`. Apodization
diverges at grazing angles, so grid sampling fails near 90 degrees; real objectives
stay below this bound.

The pupil grid sets accuracy at high NA. For `NA/n_medium = 0.982`, matched
indices 1.518 and wavelength 0.68 microns, rotating-dipole intensity errors over
four sample points were about 9.1%, 3.5%, 1.0%, and 0.31% at grid sizes 32, 64,
128, and 256. These are measured discretization errors, not universal bounds.
Use `grid_size >= 128` at high NA; 128 is the default. See the VectorPSF guide
for the measurement points and fixed-dipole results.

# Arguments
- `nₐ`: Numerical aperture
- `λ`: Wavelength in microns
- `dipole`: Dipole orientation vector

# Keyword Arguments
- `base_pupil`: Optional base aberration pupil function, made for the same NA and wavelength;
  its refractive index is not used
- `base_zernike`: Optional Zernike coefficients for base aberration; together with
  `base_pupil` only when that pupil was made from them
- `n_medium`: Sample medium refractive index (default: 1.33)
- `n_coverslip`: Cover slip refractive index (default: 1.52)
- `n_immersion`: Immersion medium refractive index (default: 1.52)
- `z_stage`: Distance the sample stage was moved toward the objective, which moves the focal
  plane into the sample (μm) (default: 0.0, focus at the coverslip)
- `grid_size`: Generated pupil grid size (default: 128); a supplied `base_pupil`
  retains its own grid. The field is zero at and beyond `L/2` in either lateral
  coordinate relative to the emitter, where `L = (grid_size - 1) * λ / (2nₐ)`
  in microns uses the actual pupil grid size. A larger `grid_size` widens the field.
  For NA 1.4 and λ 0.6 microns, grid 128 gives `L/2 ≈ 13.61` microns.

# Returns
- VectorPSF instance
"""
function VectorPSF(nₐ::Real, λ::Real, dipole::DipoleVector;
    base_pupil::Union{Nothing,PupilFunction}=nothing,
    base_zernike::Union{Nothing,ZernikeCoefficients}=nothing,
    n_medium::Real=1.33,
    n_coverslip::Real=1.52,
    n_immersion::Real=1.52,
    z_stage::Real=zero(float(nₐ)),
    grid_size::Integer=128)

    _require_fixed_dipole(dipole)
    _check_base_aberration(nₐ, λ, base_pupil, base_zernike)
    T = float(promote_type(typeof(nₐ), typeof(λ), typeof(n_medium),
        typeof(n_coverslip), typeof(n_immersion), typeof(z_stage),
        typeof(dipole.px),
        isnothing(base_pupil) ? typeof(nₐ) : real(eltype(base_pupil.field)),
        isnothing(base_zernike) ? typeof(nₐ) : eltype(base_zernike)))
    nₐ, λ, n_medium = T(nₐ), T(λ), T(n_medium)
    n_coverslip, n_immersion = T(n_coverslip), T(n_immersion)
    _check_vector_aperture(nₐ, n_medium, n_coverslip)

    if !isnothing(base_pupil) && !(base_pupil isa PupilFunction{T})
        base_pupil = PupilFunction(nₐ, λ, n_medium, Complex{T}.(base_pupil.field))
    end
    if !isnothing(base_zernike) && !(base_zernike isa ZernikeCoefficients{T})
        base_zernike = ZernikeCoefficients(T.(base_zernike.mag), T.(base_zernike.phase))
    end

    if !isnothing(base_pupil)
        grid_size = size(base_pupil.field, 1)
    end

    # Store the base pupil and/or convert Zernike coeffs to pupil if provided
    stored_base_pupil = base_pupil
    stored_zernike = base_zernike

    if isnothing(base_pupil) && !isnothing(base_zernike)
        # Create base pupil from Zernike coefficients
        base_pupil = PupilFunction(nₐ, λ, n_medium, base_zernike; grid_size=grid_size)
    end

    dipole = DipoleVector{T}(dipole.px, dipole.py, dipole.pz)

    # Create a single vector pupil function
    vector_pupil = VectorPupilFunction(nₐ, λ, n_medium, n_coverslip, n_immersion, grid_size)

    # Fill with vector components using base aberration
    if !isnothing(base_pupil)
        fill_vector_pupils!(vector_pupil, dipole, base_pupil; normalize=true)
    else
        fill_vector_pupils!(vector_pupil, dipole; normalize=true)
    end

    # Create vector with single pupil
    vector_pupils = [vector_pupil]

    return VectorPSF{T}(
        T(nₐ), T(λ), T(n_medium), T(n_coverslip),
        T(n_immersion), dipole, T(z_stage), vector_pupils,
        stored_base_pupil, stored_zernike
    )
end

"""
    VectorPSF(nₐ::Real, λ::Real;
                base_pupil::Union{Nothing, PupilFunction}=nothing,
                base_zernike::Union{Nothing, ZernikeCoefficients}=nothing,
                n_medium::Real=1.33,
                n_coverslip::Real=1.52,
                n_immersion::Real=1.52,
                z_stage::Real=zero(float(nₐ)),
                grid_size::Integer=128)

Create a vector PSF with a rotating dipole, modeled as an incoherent sum of 
x, y, and z dipole orientations.
The numerical aperture must satisfy `nₐ <= n_immersion`.
When `n_medium == n_coverslip`, use `nₐ <= 0.995 * n_medium` because
apodization diverges at grazing angles and grid sampling fails near 90 degrees.
Real objectives stay below this bound.

The pupil grid sets accuracy at high NA. For `NA/n_medium = 0.982`, matched
indices 1.518 and wavelength 0.68 microns, rotating-dipole intensity errors over
four sample points were about 9.1%, 3.5%, 1.0%, and 0.31% at grid sizes 32, 64,
128, and 256. These are measured discretization errors, not universal bounds.
Use `grid_size >= 128` at high NA; 128 is the default. See the VectorPSF guide
for the measurement points and fixed-dipole results.

# Arguments
- `nₐ`: Numerical aperture
- `λ`: Wavelength in microns

# Keyword Arguments
- `base_pupil`: Optional base aberration pupil function, made for the same NA and wavelength;
  its refractive index is not used
- `base_zernike`: Optional Zernike coefficients for base aberration; together with
  `base_pupil` only when that pupil was made from them
- `n_medium`: Sample medium refractive index (default: 1.33)
- `n_coverslip`: Cover slip refractive index (default: 1.52)
- `n_immersion`: Immersion medium refractive index (default: 1.52)
- `z_stage`: Distance the sample stage was moved toward the objective, which moves the focal
  plane into the sample (μm) (default: 0.0, focus at the coverslip)
- `grid_size`: Generated pupil grid size (default: 128); a supplied `base_pupil`
  retains its own grid. The field is zero at and beyond `L/2` in either lateral
  coordinate relative to the emitter, where `L = (grid_size - 1) * λ / (2nₐ)`
  in microns uses the actual pupil grid size. A larger `grid_size` widens the field.
  For NA 1.4 and λ 0.6 microns, grid 128 gives `L/2 ≈ 13.61` microns.

# Returns
- VectorPSF instance representing a rotating dipole

# Notes
- Intensity is calculated as incoherent average of three orthogonal dipole orientations
- The amplitude() function is not meaningful for rotating dipoles and will throw an error
"""
function VectorPSF(nₐ::Real, λ::Real;
    base_pupil::Union{Nothing,PupilFunction}=nothing,
    base_zernike::Union{Nothing,ZernikeCoefficients}=nothing,
    n_medium::Real=1.33,
    n_coverslip::Real=1.52,
    n_immersion::Real=1.52,
    z_stage::Real=zero(float(nₐ)),
    grid_size::Integer=128)

    _check_base_aberration(nₐ, λ, base_pupil, base_zernike)
    T = float(promote_type(typeof(nₐ), typeof(λ), typeof(n_medium),
        typeof(n_coverslip), typeof(n_immersion), typeof(z_stage),
        isnothing(base_pupil) ? typeof(nₐ) : real(eltype(base_pupil.field)),
        isnothing(base_zernike) ? typeof(nₐ) : eltype(base_zernike)))
    nₐ, λ, n_medium = T(nₐ), T(λ), T(n_medium)
    n_coverslip, n_immersion = T(n_coverslip), T(n_immersion)
    _check_vector_aperture(nₐ, n_medium, n_coverslip)

    if !isnothing(base_pupil) && !(base_pupil isa PupilFunction{T})
        base_pupil = PupilFunction(nₐ, λ, n_medium, Complex{T}.(base_pupil.field))
    end
    if !isnothing(base_zernike) && !(base_zernike isa ZernikeCoefficients{T})
        base_zernike = ZernikeCoefficients(T.(base_zernike.mag), T.(base_zernike.phase))
    end

    if !isnothing(base_pupil)
        grid_size = size(base_pupil.field, 1)
    end

    # Store the base pupil and/or convert Zernike coeffs to pupil if provided
    stored_base_pupil = base_pupil
    stored_zernike = base_zernike

    if isnothing(base_pupil) && !isnothing(base_zernike)
        # Create base pupil from Zernike coefficients
        base_pupil = PupilFunction(nₐ, λ, n_medium, base_zernike; grid_size=grid_size)
    end

    # Create dipole orientations for x, y, z
    dipoles = [
        DipoleVector(1.0, 0.0, 0.0),  # x-dipole
        DipoleVector(0.0, 1.0, 0.0),  # y-dipole
        DipoleVector(0.0, 0.0, 1.0)   # z-dipole
    ]
    
    # Use a placeholder dipole for the main struct field
    # This isn't used for calculations with multiple pupils, just for metadata
    placeholder_dipole = DipoleVector(zero(T), zero(T), zero(T))
    
    # Create vector pupils for each dipole orientation
    vector_pupils = Vector{VectorPupilFunction{T}}(undef, 3)
    
    for i in 1:3
        pupil = VectorPupilFunction(nₐ, λ, n_medium, n_coverslip, n_immersion, grid_size)
        if !isnothing(base_pupil)
            fill_vector_pupils!(pupil, dipoles[i], base_pupil, normalize=false)
        else
            fill_vector_pupils!(pupil, dipoles[i], normalize=false)
        end
        vector_pupils[i] = pupil
    end
    
    _normalize_vector_pupils!(vector_pupils)

    return VectorPSF{T}(
        T(nₐ), T(λ), T(n_medium), T(n_coverslip),
        T(n_immersion), placeholder_dipole, T(z_stage), vector_pupils,
        stored_base_pupil, stored_zernike
    )
end

# The aberration comes from one source, and a pupil belongs to the NA and wavelength it was
# made for. Its index is not used: the three media come from the PSF.
function _check_base_aberration(nₐ, λ, base_pupil, base_zernike)
    isnothing(base_pupil) && return nothing
    _same_optics(base_pupil.nₐ, nₐ) && _same_optics(base_pupil.λ, λ) || throw(ArgumentError(
        "base_pupil was made for NA=$(base_pupil.nₐ), λ=$(base_pupil.λ), not for the " *
        "NA=$nₐ, λ=$λ given; build it for these optics"))
    isnothing(base_zernike) || _same_pupil(base_pupil, PupilFunction(
        nₐ, λ, base_pupil.n, base_zernike; grid_size = size(base_pupil.field, 1))) ||
        throw(ArgumentError("base_pupil and base_zernike both give the aberration, and these " *
            "differ; supply one of them"))
    return nothing
end

_psf_dipole(psf::VectorPSF) = length(psf.vector_pupils) == 1 ? psf.dipole : nothing    # rotating
supports_dipoles(psf::VectorPSF) = length(psf.vector_pupils) == 3

# 0.5.6 and older computed the field of the dye along z with the opposite sign. The image of a dye
# that turns freely does not show it, but that of any one direction is made from these fields. In the
# pupil the product of the field of z with that of x is |Tp|² sinθ cosθ* cosϕ, and with sinϕ for y, times
# that of an aberration with itself. So every term of the sum has the sign of the field of z, also past
# the critical angle, where cosθ is imaginary. Terms of both signs are fields that no version computed,
# and stay as they are.
function _face_along_z!(pupils)
    x, y, z = pupils
    center, step = (size(z.Ex.field, 1) + 1) / 2, kpixelsize(z)
    terms = map(CartesianIndices(z.Ex.field)) do I
        kx, ky, kr2, _ = _vector_pupil_sample(I[2], I[1], center, step, kmax(z)^2)
        with(other) = z.Ex.field[I] * conj(other.Ex.field[I]) + z.Ey.field[I] * conj(other.Ey.field[I])
        real((kx * with(x) + ky * with(y)) * sqrt(complex(1 - kr2 * z.λ^2 / z.n_medium^2)))
    end
    if sum(terms) < -0.5 * sum(abs, terms)
        z.Ex.field .*= -1
        z.Ey.field .*= -1
    end
    return pupils
end

"""
    _calculate_field_amplitude(
        pupil::VectorPupilFunction,
        nₐ::Real, λ::Real, n_medium::Real, n_coverslip::Real, n_immersion::Real, z_stage::Real,
        x::Real, y::Real, z::Real, focus::Real=z)

Internal helper function to compute complex vector amplitude at given position.

# Arguments
- `pupil`: Vector pupil function containing Ex and Ey fields
- `nₐ`, `λ`, `n_medium`, `n_coverslip`, `n_immersion`: Optical parameters 
- `z_stage`: Distance the sample stage was moved toward the objective
- `x, y, z`: Position in microns
- `focus`: `z` plus the focus shift of a detection plane, see `_plane_depth`

# Returns
- Vector [Ex, Ey] of complex field amplitudes

# Notes
- This is a helper function used by both amplitude() and the PSF evaluation function
- Implements the core field calculation for a single pupil
"""
function _calculate_field_amplitude(
    pupil::VectorPupilFunction,
    nₐ::Real, λ::Real, n_medium::Real, n_coverslip::Real, n_immersion::Real, z_stage::Real,
    x::Real, y::Real, z::Real, focus::Real=z)
    
    # Initialize result vector [Ex, Ey]
    z, focus = promote(z, focus)
    T = promote_type(real(eltype(pupil.Ex.field)), typeof(x), typeof(y), typeof(z))
    result = zeros(Complex{T}, 2)
    if isnan(x) || isnan(y) || isnan(z)
        return fill!(result, Complex{T}(NaN, NaN))
    end
    _check_depth(z, _lowest_depth(nₐ, λ, n_medium))
    _check_vector_defocus(pupil, nₐ, λ, n_medium, n_immersion, z_stage, focus)
    halfwidth = _alias_free_halfwidth(pupil)
    if _outside_field_window(x, halfwidth) || _outside_field_window(y, halfwidth)
        return result
    end

    # Pupil parameters
    grid_size = size(pupil.Ex.field, 1)
    kmax_val = nₐ / λ
    kpixel = 2 * kmax_val / (grid_size - 1)
    center = (grid_size + 1) / 2

    # Integrate over pupil
    for i in 1:grid_size, j in 1:grid_size
        # Get k-space coordinates
        kx, ky, kr2, inside = _vector_pupil_sample(i, j, center, kpixel, kmax_val^2)
        inside || continue

        # Get wave vectors in each medium
        kz_medium, kz_coverslip, kz_immersion = calculate_wave_vectors(
            kr2, λ, n_medium, n_coverslip, n_immersion)

        # Calculate total phase with position dependence
        lateral_phase = kx * x + ky * y
        axial_phase = calculate_axial_phase(_plane_depth(kz_medium, z, focus), z_stage,
            kz_medium, kz_coverslip, kz_immersion)
        total_phase = 2π * (lateral_phase + axial_phase)

        # Apply phase to pre-calculated pupil field
        phase_factor = exp(im * total_phase)

        # Add contribution to result
        result[1] += pupil.Ex.field[j, i] * phase_factor * kpixel^2
        result[2] += pupil.Ey.field[j, i] * phase_factor * kpixel^2
    end

    return result
end

# The depth that a wave of the pupil shows in a detection plane. The focus shift of the plane
# turns the phase of the waves that travel in the sample. The waves past the critical angle
# decay there instead, and how much of their light is collected is set by the depth of the
# emitter, whatever the plane.
_plane_depth(kz_medium, z, focus) = iszero(imag(kz_medium)) ? focus : z

_check_vector_defocus(pupil, nₐ, λ, n_medium, n_immersion, z_stage, z) =
    _check_defocus_sampling(kpixelsize(pupil), size(pupil.Ex.field, 1),
        0.95 * min(nₐ, n_medium) / λ, (z, n_medium / λ), (-z_stage, n_immersion / λ))

"""
    amplitude(psf::VectorPSF, x::Real, y::Real, z::Real)

Compute complex vector amplitude at given position.

# Arguments
- `psf`: Vector PSF instance
- `x, y`: Lateral position in microns relative to PSF center
- `z`: Axial position in microns representing depth above the coverslip

# Returns
- Vector [Ex, Ey] of complex field amplitudes

# Notes
- z coordinate represents the depth above the coverslip
- z_stage in the PSF is the distance the stage was moved toward the objective
- Includes both UAF and SAF contributions automatically
- Not meaningful for rotating dipoles (throws an error if PSF has multiple pupils)
"""
function amplitude(psf::VectorPSF{T}, x::Real, y::Real, z::Real) where {T}
    if length(psf.vector_pupils) > 1
        error("amplitude() not meaningful for multiple dipole orientations; use intensity evaluation directly")
    end
    
    # Use the first (and only) pupil
    return _calculate_field_amplitude(
        psf.vector_pupils[1],
        psf.nₐ, psf.λ, psf.n_medium, psf.n_coverslip, psf.n_immersion, psf.z_stage,
        x, y, z
    )
end

"""
    (psf::VectorPSF)(x::Real, y::Real, z::Real)

Compute PSF intensity at given position by summing squared field amplitudes.

# Arguments
- `x, y`: Lateral position in microns relative to PSF center
- `z`: Axial position in microns representing depth above the coverslip

# Returns
- Total intensity |Ex|² + |Ey|²

# Notes
- For single dipole: evaluates intensity from field amplitude
- For rotating dipole: calculates incoherent sum over three orthogonal dipole orientations
"""
function (psf::VectorPSF)(x::Real, y::Real, z::Real)
    return sum(psf.vector_pupils) do pupil
        E = _calculate_field_amplitude(
            pupil,
            psf.nₐ, psf.λ, psf.n_medium, psf.n_coverslip, psf.n_immersion, psf.z_stage,
            x, y, z
        )
        abs2(E[1]) + abs2(E[2])
    end
end

# The public docstring is on the generic function in src/interfaces.jl.
dipole_fields(psf::VectorPSF, x::Real, y::Real, z::Real) =
    _in_plane(dipole_fields, psf, x, y, z, z)
function _in_plane(::typeof(dipole_fields), psf::VectorPSF, x, y, z, focus)
    return [_calculate_field_amplitude(v, psf.nₐ, psf.λ, psf.n_medium,
        psf.n_coverslip, psf.n_immersion, psf.z_stage, x, y, z, focus)
        for v in psf.vector_pupils]
end

# --- Evaluation on a grid of points ---

_separates(::VectorPSF, ::Real) = true
_lateral_limits(psf::VectorPSF) = _window_limits(first(psf.vector_pupils))

_dipole_field_grids(psf::VectorPSF, xs, ys, z::Real) =
    _in_plane(_dipole_field_grids, psf, xs, ys, z, z)
function _in_plane(::typeof(_dipole_field_grids), psf::VectorPSF{T}, xs, ys, z, focus) where {T}
    z, focus = promote(z, focus)
    p = first(psf.vector_pupils)    # all share their optics and grid
    # Not refused below the coverslip, where a table has samples; an image checks its emitter.
    _check_vector_defocus(p, psf.nₐ, psf.λ, psf.n_medium, psf.n_immersion, psf.z_stage, focus)
    N, kmax_val, halfwidth = size(p.Ex.field, 1), psf.nₐ / psf.λ, _alias_free_halfwidth(p)
    kpixel, center = 2 * kmax_val / (N - 1), (N + 1) / 2
    axial = map(CartesianIndices(p.Ex.field)) do I
        _, _, kr2, inside = _vector_pupil_sample(I[2], I[1], center, kpixel, kmax_val^2)
        kz = calculate_wave_vectors(kr2, psf.λ, psf.n_medium, psf.n_coverslip, psf.n_immersion)
        phase = cis(2π * calculate_axial_phase(
            _plane_depth(first(kz), z, focus), psf.z_stage, kz...))
        inside ? phase * kpixel^2 : zero(phase)
    end
    waves_x, waves_y = (_lateral_waves(u, N, kpixel, halfwidth) for u in (xs, ys))
    # The element type the fields have at one point.
    R = promote_type(T, eltype(xs), eltype(ys), typeof(z))
    return map(psf.vector_pupils) do pupil
        E = Array{Complex{R}}(undef, length(ys), length(xs), 2)
        for (c, component) in enumerate((pupil.Ex, pupil.Ey))
            # map, because Enzyme cannot reverse a broadcast of two element types
            E[:, :, c] = _grid_field(map(*, component.field, axial), waves_x, waves_y)
        end
        E
    end
end

"""
    pupil_at(psf::VectorPSF, z::Real; z_stage::Real=psf.z_stage)

Return the vector pupil(s) of `psf` with the axial defocus phase applied for an emitter
at depth `z` (μm above the coverslip) and stage position `z_stage`.

The pupils stored in `psf.vector_pupils` hold only the position-independent field
(dipole orientation, Fresnel transmission, apodization, aberrations). This function
multiplies in the defocus phase `exp(im·2π·(k_{z,medium}·z − k_{z,immersion}·z_stage))`,
returning the pupil whose Fourier transform is the field at depth `z`. The result is the
same field that `VectorPSF` evaluation integrates over (apart from the lateral `x`,`y`
phase tilt, which only shifts the PSF laterally and is therefore not applied here).

`psf` is not modified; the returned pupils are independent copies.

# Arguments
- `psf`: Vector PSF instance
- `z`: Emitter depth above the coverslip (μm)

# Keyword Arguments
- `z_stage`: Stage displacement from the nominal focal plane (μm). Defaults to the PSF's
  own `z_stage`, so `pupil_at(psf, z)` matches `amplitude(psf, x, y, z)`.

# Returns
- A `VectorPupilFunction` for a fixed-dipole PSF (single pupil), or a
  `Vector{VectorPupilFunction}` (one per x/y/z dipole orientation) for a free/rotating
  dipole PSF.

# Examples
```julia
psf = VectorPSF(1.4, 0.532, DipoleVector(1.0, 0.0, 0.0))
vp  = pupil_at(psf, 1.0)        # pupil for an emitter 1 μm above the coverslip
Ex  = vp.Ex.field               # complex H-polarization pupil at that depth
Ey  = vp.Ey.field               # complex V-polarization pupil at that depth
```

See also [`apply_defocus!`](@ref), [`amplitude`](@ref).
"""
function pupil_at(psf::VectorPSF, z::Real; z_stage::Real=psf.z_stage)
    defocused = [apply_defocus!(copy(vp), z, z_stage) for vp in psf.vector_pupils]
    return length(defocused) == 1 ? defocused[1] : defocused
end

"""
    update_pupils!(psf::VectorPSF) -> VectorPSF

Update the vector pupil functions based on stored Zernike coefficients and/or base pupil.
This is useful after modifying aberrations to regenerate the pupil fields.

# Arguments
- `psf`: VectorPSF to update

# Returns
- Updated VectorPSF

# Notes
- Requires either stored Zernike coefficients or a base pupil. Where both are stored, the
  base pupil is used, with a warning when the coefficients differ from it by more than 0.1 percent
- For rotating dipoles (multiple pupils), updates each pupil with the appropriate dipole orientation
- Returns the updated PSF for method chaining
"""
function update_pupils!(psf::VectorPSF)
    # Check if we have necessary components to update
    if isnothing(psf.base_pupil) && isnothing(psf.zernike_coeffs)
        throw(ArgumentError("Cannot update pupil: no base pupil or Zernike coefficients stored"))
    end

    isnothing(psf.base_pupil) || isnothing(psf.zernike_coeffs) ||
        _same_pupil(psf.base_pupil, PupilFunction(psf.nₐ, psf.λ, psf.n_medium,
            psf.zernike_coeffs; grid_size=size(psf.base_pupil.field, 1))) ||
        @warn "The stored base_pupil and Zernike coefficients give different aberrations, and " *
            "the PSF has that of base_pupil. To use changed coefficients, build a new " *
            "VectorPSF from them" _id = (:aberration, objectid(psf.base_pupil)) maxlog = 1

    # If we have Zernike coefficients but no base pupil, create it
    updated_base_pupil = psf.base_pupil
    if isnothing(updated_base_pupil) && !isnothing(psf.zernike_coeffs)
        updated_base_pupil = PupilFunction(
            psf.nₐ, psf.λ, psf.n_medium,
            psf.zernike_coeffs;
            grid_size=size(psf.vector_pupils[1].Ex.field, 1)
        )
    end

    # For single dipole case
    if length(psf.vector_pupils) == 1
        # Fill the vector pupil with updated components
        if !isnothing(updated_base_pupil)
            fill_vector_pupils!(psf.vector_pupils[1], psf.dipole, updated_base_pupil; normalize=true)
        else
            fill_vector_pupils!(psf.vector_pupils[1], psf.dipole; normalize=true)
        end
    else
        # For rotating dipole case, update each pupil with its corresponding dipole orientation
        dipoles = [
            DipoleVector(1.0, 0.0, 0.0),  # x-dipole
            DipoleVector(0.0, 1.0, 0.0),  # y-dipole
            DipoleVector(0.0, 0.0, 1.0)   # z-dipole
        ]
        
        for i in 1:length(psf.vector_pupils)
            if !isnothing(updated_base_pupil)
                fill_vector_pupils!(psf.vector_pupils[i], dipoles[i],
                    updated_base_pupil; normalize=false)
            else
                fill_vector_pupils!(psf.vector_pupils[i], dipoles[i]; normalize=false)
            end
        end
        _normalize_vector_pupils!(psf.vector_pupils)
    end

    return psf
end

"""
    integrate_pixels_amplitude!(
        result::AbstractArray{Complex{T},3},
        psf::VectorPSF,
        camera::AbstractCamera,
        emitter::AbstractEmitter;
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    ) where T <: Real

Special version of amplitude integration for VectorPSF that preserves polarization components.
Uses the flexible core integration function that handles vector returns.

# Arguments
- `result`: Pre-allocated 3D complex array where results will be stored, dimensions [y, x, pol]
- `psf`: VectorPSF instance
- `camera`: Camera geometry defining pixel edges
- `emitter`: Emitter with position information
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Not used: an image from this PSF is computed on one thread

# Returns
- The `result` array, filled with integrated complex amplitudes for each polarization

This returns a unit-photon field: emitter photons are ignored. Squaring a
pixel-integrated field is not pixel-integrated intensity; use `integrate_pixels`
for intensity images.
"""
function integrate_pixels_amplitude!(
    result::AbstractArray{Complex{T},3},
    psf::VectorPSF,
    camera::AbstractCamera,
    emitter::AbstractEmitter;
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
) where T <: Real
    return integrate_pixels_amplitude!(result, psf,
        camera.pixel_edges_x, camera.pixel_edges_y, emitter;
        _given(sampling)..., threaded=threaded)
end

"""
    integrate_pixels_amplitude(
        psf::VectorPSF,
        camera::AbstractCamera,
        emitter::AbstractEmitter;
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    )

Specialized version of amplitude integration for VectorPSF that preserves polarization components.

# Arguments
- `psf`: VectorPSF instance
- `camera`: Camera geometry defining pixel edges
- `emitter`: Emitter with position information
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Not used: an image from this PSF is computed on one thread

# Returns
- 3D array of integrated complex amplitudes with dimensions [y, x, pol]
  where pol index 1 = Ex and pol index 2 = Ey

This returns a unit-photon field: emitter photons are ignored. Squaring a
pixel-integrated field is not pixel-integrated intensity; use `integrate_pixels`
for intensity images.
"""
function integrate_pixels_amplitude(
    psf::VectorPSF,
    camera::AbstractCamera,
    emitter::AbstractEmitter;
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
)
    return integrate_pixels_amplitude(psf, camera.pixel_edges_x, camera.pixel_edges_y,
        emitter; _given(sampling)..., threaded=threaded)
end

"""
    integrate_pixels_amplitude(
        psf::VectorPSF,
        camera::AbstractCamera,
        emitters::Vector{<:AbstractEmitter};
        sampling::Union{Nothing,Integer}=nothing,
        threaded::Bool=true
    )

Integrate PSF complex amplitude over camera pixels for multiple emitters.
Special version for VectorPSF that preserves polarization components.

# Arguments
- `psf`: VectorPSF instance
- `camera`: Camera geometry defining pixel edges
- `emitters`: Vector of emitters with position information
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size)
- `threaded`: Not used: an image from this PSF is computed on one thread

# Returns
- 3D array of integrated complex amplitudes with dimensions [y, x, pol]
  where pol index 1 = Ex and pol index 2 = Ey

# Notes
- Results are the coherent sum of individual emitter field contributions

This returns a unit-photon field: emitter photons are ignored. Squaring a
pixel-integrated field is not pixel-integrated intensity; use `integrate_pixels`
for intensity images.
"""
function integrate_pixels_amplitude(
    psf::VectorPSF,
    camera::AbstractCamera,
    emitters::Vector{<:AbstractEmitter};
    sampling::Union{Nothing,Integer}=nothing,
    threaded::Bool=true
)
    return integrate_pixels_amplitude(psf, camera.pixel_edges_x, camera.pixel_edges_y,
        emitters; _given(sampling)..., threaded=threaded)
end


_amplitude_output_dims(::VectorPSF) = (2,)
_check_amplitude_integration(p::VectorPSF, support) =
    _check_vector_amplitude_integration(p, support)
