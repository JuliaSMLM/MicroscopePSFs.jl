# src/zernike/utils.jl

"""
Utility functions for working with Zernike polynomials and coefficients.
Provides core analysis functions.
Uses Noll indexing throughout.
"""

"""
    rms(coeffs::ZernikeCoefficients) -> Tuple{Float64,Float64}

Calculate RMS values for magnitude and phase coefficients (excluding piston): the root of the mean
of their squares over all terms, which falls as terms of zero are added.

The RMS of the wavefront in radians is another number, the root of the sum of the squares,
`sqrt(sum(abs2, coeffs.phase[2:end]))`, because each polynomial has an RMS of 1 over the pupil.
"""
function rms(coeffs::ZernikeCoefficients)
    # Get indices excluding piston (index 1)
    indices = [i for i in eachindex(coeffs.mag) if i > 1]
    
    # Calculate RMS excluding piston
    mag_rms = sqrt(sum(abs2, coeffs.mag[indices]) / length(indices))
    phase_rms = sqrt(sum(abs2, coeffs.phase[indices]) / length(indices))
    
    return (mag_rms, phase_rms)
end

"""
    significant_terms(coeffs::ZernikeCoefficients, 
                     threshold::Real=0.01) -> Vector{Tuple{Int,Float64,Float64}}

Return list of significant terms: (index, magnitude, phase) above threshold.
"""
function significant_terms(coeffs::ZernikeCoefficients, threshold::Real=0.01)
    mag_rms, phase_rms = rms(coeffs)
    terms = Tuple{Int,Float64,Float64}[]

    for i in eachindex(coeffs.mag)
        if abs(coeffs.mag[i]) > threshold * mag_rms ||
           abs(coeffs.phase[i]) > threshold * phase_rms
            push!(terms, (i, coeffs.mag[i], coeffs.phase[i]))
        end
    end

    share(a, rms) = iszero(a) ? 0.0 : abs(a) / rms
    return sort(terms, by=x -> max(share(x[2], mag_rms), share(x[3], phase_rms)),
        rev=true)
end