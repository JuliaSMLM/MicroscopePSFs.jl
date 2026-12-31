# src/psfs/types.jl

"""
    AbstractPSF

Abstract base type for all Point Spread Functions
"""
abstract type AbstractPSF end

# 2D PSF Types
"""
    Abstract2DPSF{T<:AbstractFloat}

Abstract type for all 2D point spread functions.
Parameterized by numeric type T.
"""
abstract type Abstract2DPSF{T<:AbstractFloat} <: AbstractPSF end

"""
    GaussianPSF{T<:AbstractFloat} <: Abstract2DPSF{T}

Isotropic 2D Gaussian PSF. The width `σ` must be finite and positive;
one outside 0.01 to 10 microns warns.

# Fields
- `σ`: Standard deviation in microns
"""
struct GaussianPSF{T<:AbstractFloat} <: Abstract2DPSF{T}
    σ::T

    function GaussianPSF{T}(σ::Real) where {T<:AbstractFloat}
        width = T(σ)
        _check_micron_length("Gaussian width σ", width, 0.01, 10)
        return new{T}(width)
    end
end

GaussianPSF(σ::T) where {T<:AbstractFloat} = GaussianPSF{T}(σ)
GaussianPSF(σ::Integer) = GaussianPSF(float(σ))

"""
    AiryPSF{T<:AbstractFloat} <: Abstract2DPSF{T}

2D Airy pattern PSF using paraxial, scalar model.

Field amplitude for a circular aperture is given by:
    A(r) = ν/√(4π) * (2J₁(νr)/(νr))
where:
    ν = 2π*nₐ/λ
    J₁ is the Bessel function of first kind, order 1
    r is the radial distance from optical axis

# Fields
- `nₐ`: Numerical aperture
- `λ`: Wavelength in microns
- `ν`: Optical parameter = 2π*nₐ/λ
"""
struct AiryPSF{T<:AbstractFloat} <: Abstract2DPSF{T}
    nₐ::T
    λ::T
    ν::T

    function AiryPSF(nₐ::Real, λ::Real)
        T = float(promote_type(typeof(nₐ), typeof(λ)))
        nₐ > 0 || throw(ArgumentError("Numerical aperture must be positive"))
        _check_wavelength(λ)
        ν = 2T(π) * nₐ / λ
        new{T}(T(nₐ), T(λ), ν)
    end
end

# 3D PSF Types
"""
    Abstract3DPSF{T<:AbstractFloat}

Abstract type for all 3D point spread functions.
"""
abstract type Abstract3DPSF{T<:AbstractFloat} <: AbstractPSF end

"""
    ScalarPSF{T} <: Abstract3DPSF{T}

Scalar 3D PSF using explicit pupil function representation.

# Fields
- `nₐ::T`: Numerical aperture
- `λ::T`: Wavelength in microns
- `n::T`: Refractive index
- `pupil::PupilFunction{T}`: Complex pupil function
- `zernike_coeffs::Union{Nothing, ZernikeCoefficients{T}}`: Zernike coefficients used to create this PSF (if applicable)

# Notes
Can be initialized with either a PupilFunction or ZernikeCoefficients
using the ScalarPSF factory function.
"""
struct ScalarPSF{T} <: Abstract3DPSF{T}
    nₐ::T
    λ::T
    n::T
    pupil::PupilFunction{T}
    zernike_coeffs::Union{Nothing, ZernikeCoefficients{T}}

    function ScalarPSF(nₐ::Real, λ::Real, n::Real, pupil::PupilFunction, zernike_coeffs::Union{Nothing, ZernikeCoefficients}=nothing)
        T = promote_type(typeof(nₐ), typeof(λ), typeof(n), real(eltype(pupil.field)))
        nₐ > 0 || throw(ArgumentError("NA must be positive"))
        n > 0 || throw(ArgumentError("refractive index must be positive"))
        n >= nₐ || throw(
            ArgumentError(
                "Numerical aperture nₐ=$nₐ must be <= refractive index n=$n"
            )
        )
        _same_optics(pupil.nₐ, nₐ) && _same_optics(pupil.λ, λ) || throw(ArgumentError(
            "The pupil was made for NA=$(pupil.nₐ), λ=$(pupil.λ), not for the NA=$nₐ, λ=$λ " *
            "given; build it for these optics"))
        # The samples belong to an NA and a wavelength. The index sets the defocus alone.
        if !_same_optics(pupil.n, n)
            pupil = PupilFunction(pupil.nₐ, pupil.λ, n, pupil.field)
        end
        energy = _pupil_energy(pupil)
        isfinite(energy) && energy > 0 || throw(ArgumentError(
            "The pupil's energy is $energy; it must be finite and positive"))
        isapprox(energy, 1; atol=0.01) || @warn "The pupil's energy is " *
            "$(round(energy; sigdigits=4)), so images hold that many times the photons. " *
            "Only a pupil that absorbs light has less than 1; for any other, " *
            "ScalarPSF(nₐ, λ, n; pupil) normalizes a copy"
        zc = zernike_coeffs
        if !isnothing(zc) && !(zc isa ZernikeCoefficients{T})
            zc = ZernikeCoefficients(T.(zc.mag), T.(zc.phase))
        end
        return new{T}(T(nₐ), T(λ), T(n), pupil, zc)
    end
end

"""
    VectorPSF{T<:AbstractFloat} <: Abstract3DPSF{T}

Vector PSF model using explicit pupil function representation.
Allows direct manipulation of pupil function for custom aberrations.

# Fields
- `nₐ::T`: Numerical aperture
- `λ::T`: Wavelength in microns
- `n_medium::T`: Sample medium refractive index
- `n_coverslip::T`: Cover slip refractive index
- `n_immersion::T`: Immersion medium refractive index
- `dipole::DipoleVector{T}`: Dipole orientation
- `z_stage::T`: Distance the sample stage was moved toward the objective (μm)
- `vector_pupils::Vector{VectorPupilFunction{T}}`: Vector of pupil functions containing field components.
  For a single dipole, this contains one pupil. For a rotating dipole, it contains three pupils
  for x, y, and z orientations.
- `base_pupil::Union{Nothing, PupilFunction{T}}`: Base pupil function representing system aberrations
- `zernike_coeffs::Union{Nothing, ZernikeCoefficients{T}}`: Zernike coefficients used to create this PSF (if applicable)
"""
struct VectorPSF{T<:AbstractFloat} <: Abstract3DPSF{T}
    nₐ::T
    λ::T
    n_medium::T
    n_coverslip::T
    n_immersion::T
    dipole::DipoleVector{T}
    z_stage::T
    vector_pupils::Vector{VectorPupilFunction{T}}
    base_pupil::Union{Nothing, PupilFunction{T}}
    zernike_coeffs::Union{Nothing, ZernikeCoefficients{T}}
end

"""
    SplinePSF{T<:AbstractFloat, IT<:AbstractInterpolation} <: AbstractPSF

A point spread function (PSF) represented as a B-spline interpolation.

# Fields
- `spline`: The B-spline interpolation object
- `x_range`: Range of x-coordinates used for uniform grid interpolation
- `y_range`: Range of y-coordinates used for uniform grid interpolation
- `z_range`: Range of z-coordinates for 3D PSFs, or `nothing` for 2D PSFs
- `x_min`, `x_max`, `y_min`, `y_max`, `z_min`, `z_max`: Cached bounds for fast evaluation
- `original_grid`: Original grid data used to create the interpolation
- `interp_order`: Interpolation order used (0=constant, 1=linear, 3=cubic)
- `least`: Smallest value the table gives: 0, or `-Inf` for a grid that holds negative samples
- `coverslip`: z of the coverslip for a table made from a `VectorPSF` whose NA exceeds `n_medium`,
  whose light depends on the depth above it; `-Inf` for any other table

# Notes
- Coordinates and ranges are in physical units (typically microns)
- PSF values are preserved from the original PSF that was sampled
- Bounds are cached as plain Float64 to avoid type-instability in hot loops
- Full implementation is in spline_psf.jl
"""
struct SplinePSF{T<:AbstractFloat, IT<:AbstractInterpolation} <: AbstractPSF
    spline::IT
    x_range::StepRangeLen{T}
    y_range::StepRangeLen{T}
    z_range::Union{StepRangeLen{T}, Nothing}
    x_min::T
    x_max::T
    y_min::T
    y_max::T
    z_min::T
    z_max::T
    original_grid::Array{T}
    interp_order::Int
    least::T
    coverslip::T
end

"""
    DipoleSplinePSF{T<:AbstractFloat, IT<:AbstractInterpolation} <: Abstract3DPSF{T}

Six spline tables on one grid that together give the image of a dye with any direction, fixed or
wobbling. With `E_x`, `E_y` and `E_z` the fields of dyes along the axes, they hold the real parts of
`E_x⋅E_x'`, `E_y⋅E_y'`, `E_z⋅E_z'`, `E_x⋅E_y'`, `E_x⋅E_z'` and `E_y⋅E_z'`.

# Fields
- `splines`: The six B-spline interpolations, in the order xx, yy, zz, xy, xz, yz
- `x_range`, `y_range`, `z_range`: Coordinates of the samples in microns
- `x_min`, `x_max`, `y_min`, `y_max`, `z_min`, `z_max`: Ends of the tables; `z_min` may lie above the
  first sample, see `SplinePSF`
- `interp_order`: Interpolation order (0=constant, 1=linear, 3=cubic)
- `coverslip`: z of the coverslip where the light depends on the depth above it, otherwise `-Inf`
"""
struct DipoleSplinePSF{T<:AbstractFloat, IT<:AbstractInterpolation} <: Abstract3DPSF{T}
    splines::NTuple{6,IT}
    x_range::StepRangeLen{T}
    y_range::StepRangeLen{T}
    z_range::StepRangeLen{T}
    x_min::T
    x_max::T
    y_min::T
    y_max::T
    z_min::T
    z_max::T
    interp_order::Int
    coverslip::T
end

# A PSF as one dye sees it: `mix` weighs the products of the fields of dyes along the axes, in the
# order xx, yy, zz, xy, xz, yz, or the first three alone for a dye that turns freely.
struct _DyeView{T<:AbstractFloat, P<:AbstractPSF, N, W<:Real} <: Abstract3DPSF{T}
    psf::P
    mix::NTuple{N,W}
end
const _TableView{T<:AbstractFloat, P<:DipoleSplinePSF, N, W<:Real} = _DyeView{T,P,N,W}

# The last fields may be left out: `least` follows from the grid.
_least(grid) = float(eltype(grid))(any(<(0), grid) ? -Inf : 0)
(::Type{S})(spline, x_range, y_range, z_range, x_min, x_max, y_min, y_max, z_min, z_max,
        original_grid, interp_order, least=_least(original_grid)) where {S<:SplinePSF} =
    S(spline, x_range, y_range, z_range, x_min, x_max, y_min, y_max, z_min, z_max,
        original_grid, interp_order, least, float(eltype(original_grid))(-Inf))

