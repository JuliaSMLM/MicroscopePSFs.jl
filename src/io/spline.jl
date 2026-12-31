# src/io/spline.jl

"""
I/O implementations for SplinePSF type.
Ensures proper saving and loading of the original data grid
and interpolation parameters needed to reconstruct the spline interpolant.
"""

"""
    _save_psf_impl(file::_H5Parent, psf::SplinePSF)

Save a SplinePSF to an HDF5 file, including the original grid data
used to create the spline interpolation.
"""
function _save_psf_impl(file::_H5Parent, psf::SplinePSF)
    # Store parameters
    params = create_group(file, "parameters")
    
    # Save interpolation order
    params["interp_order"] = psf.interp_order
    
    # Determine dimensionality
    is_3d = psf.z_range !== nothing
    params["dimensions"] = is_3d ? "3D" : "2D"
    
    # Save range information using helpers
    _io_save_range(params, "x_range", psf.x_range)
    _io_save_range(params, "y_range", psf.y_range)
    
    # Save z_range if this is a 3D PSF
    if is_3d
        _io_save_range(params, "z_range", psf.z_range)
        _io_save_depths(params, psf)
    end
    
    # Save the original grid data
    data = create_group(file, "data")
    data["original_grid"] = psf.original_grid
end

"""
    _load_psf_impl(file::_H5Parent, ::Type{SplinePSF})

Load a SplinePSF from an HDF5 file, reconstructing it using the standard constructor.
"""
function _load_psf_impl(file::_H5Parent, ::Type{SplinePSF})
    # Load parameters
    params = file["parameters"]
    _io_check_required_fields(params, ["interp_order", "dimensions"])
    
    interp_order = read(params["interp_order"])
    dimensions = read(params["dimensions"])
    
    # Load coordinate ranges
    x_range = _io_load_range(params, "x_range")
    y_range = _io_load_range(params, "y_range")
    
    # Load the original grid data
    data = file["data"]
    _io_check_required_fields(data, ["original_grid"])
    grid = read(data["original_grid"])
    
    # Create the appropriate SplinePSF based on dimensionality
    if dimensions == "3D"
        # Load z_range for 3D PSF
        z_range = _io_load_range(params, "z_range")
        z_min, coverslip = _io_load_depths(params)
        isfinite(coverslip) && return _table_3d(
            grid, x_range, y_range, z_range, interp_order, z_min, coverslip)
        # Create 3D SplinePSF using the standard constructor
        return SplinePSF(grid, x_range, y_range, z_range; order=interp_order)
    else
        # Create 2D SplinePSF
        return SplinePSF(grid, x_range, y_range; order=interp_order)
    end
end

# Where a table of a VectorPSF with light past the critical angle starts, and its coverslip.
function _io_save_depths(params, psf)
    psf.z_min > first(psf.z_range) && (params["z_min"] = psf.z_min)
    isfinite(psf.coverslip) && (params["coverslip"] = psf.coverslip)
    return nothing
end
function _io_load_depths(params)
    z_min = haskey(params, "z_min") ? read(params["z_min"]) : -Inf
    # Without the coverslip in the file, a table that starts below it still tells.
    return z_min, haskey(params, "coverslip") ? read(params["coverslip"]) : z_min
end

const _PRODUCTS = ("xx", "yy", "zz", "xy", "xz", "yz")

"""
    _save_psf_impl(file::_H5Parent, psf::DipoleSplinePSF)

Save the six tables of a DipoleSplinePSF as their samples, each `[y, x, z]`, in the group "data"
under the names xx, yy, zz, xy, xz and yz.
"""
function _save_psf_impl(file::_H5Parent, psf::DipoleSplinePSF)
    params = create_group(file, "parameters")
    params["interp_order"] = psf.interp_order
    _io_save_range(params, "x_range", psf.x_range)
    _io_save_range(params, "y_range", psf.y_range)
    _io_save_range(params, "z_range", psf.z_range)
    _io_save_depths(params, psf)
    data = create_group(file, "data")
    samples = _samples(psf)
    for (n, name) in enumerate(_PRODUCTS)
        data[name] = samples[:, :, :, n]
    end
end

"""
    _load_psf_impl(file::_H5Parent, ::Type{DipoleSplinePSF})

Load a DipoleSplinePSF from an HDF5 file. Its tables equal the saved ones up to rounding.
"""
function _load_psf_impl(file::_H5Parent, ::Type{DipoleSplinePSF})
    params, data = file["parameters"], file["data"]
    _io_check_required_fields(params, ["interp_order"])
    _io_check_required_fields(data, _PRODUCTS)
    ranges = map(name -> _io_load_range(params, name), ("x_range", "y_range", "z_range"))
    stacks = stack(name -> read(data[name]), _PRODUCTS)
    _check_products(stacks)
    return _dipole_tables(stacks, ranges...,
        read(params["interp_order"]), _io_load_depths(params)...)
end
