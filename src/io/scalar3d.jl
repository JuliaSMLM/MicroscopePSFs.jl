# src/io/scalar3d.jl

"""
I/O implementations for ScalarPSF type.
Handles saving and loading of complex pupil field data and Zernike coefficients.
"""

"""
    _save_psf_impl(file::_H5Parent, psf::ScalarPSF)

Save a ScalarPSF to an HDF5 file, including pupil function and any Zernike coefficients.
"""
function _save_psf_impl(file::_H5Parent, psf::ScalarPSF)
    # Save basic parameters
    params = create_group(file, "parameters")
    params["na"] = psf.nₐ
    params["lambda"] = psf.λ
    params["n"] = psf.n
    
    # Save Zernike coefficients if available
    if !isnothing(psf.zernike_coeffs)
        _io_save_zernike_coeffs(file, psf.zernike_coeffs)
    end
    
    # Save pupil field
    data = create_group(file, "data")
    _io_save_complex_array(data, "pupil_field", psf.pupil.field)
end

"""
    _load_psf_impl(file::_H5Parent, ::Type{ScalarPSF})

Load a ScalarPSF from an HDF5 file.
"""
function _load_psf_impl(file::_H5Parent, ::Type{ScalarPSF})
    # Load parameters
    params = file["parameters"]
    _io_check_required_fields(params, ["na", "lambda", "n"])
    
    nₐ = read(params["na"])
    λ = read(params["lambda"])
    n = read(params["n"])
    
    # Load pupil field
    data = file["data"]
    field = _io_load_complex_array(data, "pupil_field")
    
    # Load Zernike coefficients if available
    zernike_coeffs = _io_load_zernike_coeffs(file)
    
    # Create pupil function from field data
    pupil = PupilFunction(nₐ, λ, n, field)

    # Versions before 0.5.7, which wrote file format 1.0, normalized over the square grid and
    # evaluated inside the circular aperture, so a pupil filled to the corners was stored with
    # less than unit energy. In a later file the energy is what the caller gave.
    energy = _pupil_energy(pupil)
    if _file_version(file) < v"1.1" && !isapprox(energy, 1; atol=0.01)
        @warn "The stored pupil has energy $(round(energy; sigdigits=4)), so images from it held " *
            "that many times the photons; it is normalized to 1 now. If it was made for " *
            "another NA, wavelength or index, build the PSF again"
        normalize!(pupil)
    end
    
    # Create and return the ScalarPSF
    return ScalarPSF(nₐ, λ, n, pupil, zernike_coeffs)
end