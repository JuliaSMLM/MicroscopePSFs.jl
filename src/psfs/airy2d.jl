# src/psfs/airy2d.jl 

"""
    (psf::AiryPSF)(x, y)

Airy pattern intensity for circular aperture under paraxial approximation.
"""
function (psf::AiryPSF{T})(x::Real, y::Real) where {T}
    if T === Float32 && x isa Float32 && y isa Float32
        return Float32(abs2(_amplitude_float64(psf, x, y)))
    end
    a = amplitude(psf, x, y)
    return abs2(a)  # Could also write this calculation out explicitly if we want
end

function amplitude(psf::AiryPSF{T}, x::Real, y::Real) where {T}
    if T === Float32 && x isa Float32 && y isa Float32
        return Float32(_amplitude_float64(psf, x, y))
    end
    C = T === Float32 && x isa Float32 && y isa Float32 ? Float32 : Float64
    ν = _widen_for_square(psf.ν)
    r² = _widen_for_square(x)^2 + _widen_for_square(y)^2
    return ν / sqrt(4C(π)) * _airy_profile(r², ν)
end

# 2J₁(w)/w for w = νr. Within w = 1 it is the power series in w², which has no square root at
# the center and no small differences, so derivatives of every order keep their digits there.
const _AIRY_SERIES = ntuple(k -> (-1 / 4)^(k - 1) / (factorial(k - 1) * factorial(k)), 13)
function _airy_profile(r², ν)
    w² = r² * ν^2
    w² < 1 && return evalpoly(w², _AIRY_SERIES)
    w = sqrt(r²) * ν
    return 2 * besselj1(w) / w
end

function _amplitude_float64(psf::AiryPSF{Float32}, x::Real, y::Real)
    ν = Float64(psf.ν)
    if iszero(ν) || !isfinite(ν)
        ν = 2π * Float64(psf.nₐ) / Float64(psf.λ)
    end
    r² = Float64(x)^2 + Float64(y)^2
    return ν / sqrt(4π) * _airy_profile(r², ν)
end



"""
    AiryPSF(psf::GaussianPSF; λ::Real=0.532)

Convert a GaussianPSF to an approximate AiryPSF.

Uses the inverse of the Gaussian conversion relationship.

"""
function AiryPSF(psf::GaussianPSF; λ::Real=0.532)
    # Invert the relationship σ = 0.42λ/NA
    nₐ = 0.22 * λ / psf.σ
    return AiryPSF(nₐ, λ)
end



# Add pretty printing
function Base.show(io::IO, psf::AiryPSF)
    print(io, "AiryPSF(NA=$(psf.nₐ), λ=$(psf.λ)μm)")
end

