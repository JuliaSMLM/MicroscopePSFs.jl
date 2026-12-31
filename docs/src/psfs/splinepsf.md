# SplinePSF

The `SplinePSF` model provides an efficient representation of point spread functions using B-spline interpolation. Unlike other PSF models that are based on physical principles, SplinePSF is a computational acceleration technique that can significantly speed up PSF evaluations for complex models, or represent experimentally measured PSFs.

A `SplinePSF` has one image for every dye. For dyes that each have a direction of their own, see
[`DipoleSplinePSF`](dipolesplinepsf.md).

## Mathematical Model

The SplinePSF uses B-spline interpolation to rapidly evaluate a pre-computed PSF grid:

```math
I(x, y, z) = \sum_{i,j,k} c_{i,j,k} \beta^n(x - x_i) \beta^n(y - y_j) \beta^n(z - z_k)
```

where:
- ``c_{i,j,k}`` are the B-spline coefficients
- ``\beta^n`` is the B-spline basis function of order n (typically cubic, n=3)
- ``x_i, y_j, z_k`` are the knot points of the spline

## Constructor Options

SplinePSF offers several constructor methods for different use cases:

### From Another PSF Model (Most Common)

```julia
# 3D PSF
SplinePSF(psf::AbstractPSF, 
          x_range::AbstractRange,
          y_range::AbstractRange,
          z_range::AbstractRange;
          order::Integer=3)

# 2D PSF
SplinePSF(psf::AbstractPSF, 
          x_range::AbstractRange,
          y_range::AbstractRange;
          order::Integer=3)
```

### From Pre-computed PSF Data

```julia
# From 3D PSF stack
SplinePSF(psf_stack::AbstractArray{<:Real,3}, 
          x_range::AbstractRange,
          y_range::AbstractRange,
          z_range::AbstractRange;
          order::Integer=3)

# From 2D PSF image
SplinePSF(psf_image::AbstractArray{<:Real,2}, 
          x_range::AbstractRange,
          y_range::AbstractRange;
          order::Integer=3)
```

### Convenience Constructor with Auto-ranges

```julia
SplinePSF(psf::AbstractPSF; 
          lateral_range::Float64=2.0,
          axial_range::Float64=1.0,
          lateral_step::Float64=0.05,
          axial_step::Union{Nothing,Float64}=nothing,
          order::Integer=3)
```

### Parameters

- `psf`: Source PSF to sample or pre-computed PSF data
- `x_range`, `y_range`, `z_range`: Coordinate ranges for the grid points
- `order`: Interpolation order (default: 3 for cubic B-splines)
- `lateral_range`: Half-width of lateral (xy) sampling range in microns
- `axial_range`: Half-width of axial (z) sampling range in microns. A `VectorPSF` whose NA exceeds
  `n_medium` has no image more than λ/30 below the coverslip: emitters there are outside its table, and
  dark. When you give the z range yourself, start it at 0 or below: the table holds the two or three samples
  just below the coverslip that make it accurate there, or more where λ/30 takes more steps, and none
  deeper. The light past the critical angle falls with depth, fastest for a high NA over a low `n_medium`; a
  warning names the axial step it needs
- `lateral_step`: Step size in microns for lateral sampling
- `axial_step`: Step size in microns for axial sampling: 0.1 by default, and λ/(16n) for a `FourPiPSF`
  in a sample of index n, whose fringes repeat every λ/(2n). A table of a `FourPiPSF` with a step above λ/(8n) warns.
  A table made from another table takes the step of that table where it is finer than 0.1, and keeps the
  planes within the depths of that table

## Key Features

- **Performance Acceleration**: Images take 100 to 300 times less time than from the pupil models
- **Experimental PSF Support**: Can represent measured PSF data from calibration beads
- **Smooth Interpolation**: Cubic splines provide continuous second derivatives, except where
  the interpolation dips below zero between non-negative samples: the intensity is cut off at zero there
- **Flexible Precision**: Trade-off between accuracy and speed via grid density

## B-Spline Interpolation Orders

The SplinePSF uses different interpolation orders with specific trade-offs:

| Order | Name | Properties | Use Case |
|-------|------|------------|----------|
| 0 | Constant | Simple nearest neighbor, no continuity | Very fast, low accuracy |
| 1 | Linear | Continuous function, discontinuous derivatives | Good compromise |
| 3 | Cubic | Continuous second derivatives | Best accuracy (default) |

## Examples

Creating a SplinePSF:

```julia
# Create a source PSF to accelerate
scalar_psf = ScalarPSF(1.4, 0.532, 1.518)

# Define coordinate sampling grid
x_range = y_range = range(-2.0, 2.0, step=0.05)  # μm, 0.05μm step size
z_range = range(-1.0, 1.0, step=0.1)  # μm, 0.1μm step size

# Create a spline representation
spline_psf = SplinePSF(scalar_psf, x_range, y_range, z_range)

# Alternative: use the convenience constructor with auto-ranges
spline_psf_auto = SplinePSF(scalar_psf, 
                           lateral_range=2.0, 
                           axial_range=1.0,
                           lateral_step=0.05, 
                           axial_step=0.1)
```

The steps set the accuracy. For the PSF above, lateral and axial steps of 0.05 and 0.1 μm keep the
table within 0.2 percent of the peak; steps of 0.1 and 0.2 μm give errors of about 2 percent of the peak,
and 9 percent in its slope.

The table is zero outside its ranges, so light that falls outside the square is missing from every
image. Construction warns when a plane holds less than 90 percent of the light of the PSF. Share of
the light held, for NA 1.4, wavelength 0.6 μm and index 1.518:

| Half-width of the square | z = 0 | z = 0.5 μm | z = 1 μm |
|:------|:---|:---|:---|
| 1 μm | 96% | 92% | 70% |
| 2 μm (default) | 98% | 97% | 94% |
| 4 μm | 99% | 99% | 99% |

Nonfinite evaluation coordinates return NaN in both 2D and 3D. Finite
coordinates outside the sampled range return zero.

## Performance Considerations

- **Initial Construction**: A table of 81×81×21 samples takes about 0.03 s from a `ScalarPSF` and 0.2 s
  from a rotating-dipole `VectorPSF` with the default pupil grid, on one thread of a desktop computer
- **Evaluation Speed**: See the [times of the models](overview.md#Performance-and-Automatic-Differentiation)
- **Memory Usage**: Memory scales with grid size (O(nx×ny×nz)). When many tasks make images at once
  from a table larger than the processor's cache, reading the table sets the speed; use no finer
  steps than the accuracy needs
- **Interpolation Order**: Higher order provides more accuracy at slight computational cost
- **Boundary Handling**: Returns 0 for positions outside the grid boundaries.
  The boundaries belong to the table: derivatives there are those from inside.
  Rendering an emitter with finite z outside a 3D spline's sampled z range warns
  once, names the range, and returns a zero image. This applies to cameras,
  explicit edges, emitter batches, and a `PlanePSF` of the table.

## Working with Experimental PSFs

SplinePSF can be used with experimentally measured PSF data:

This example reads an HDF5 dataset named `psf`, stored in `[y, x, z]` order. It holds the counts
of a bead in each pixel, with the background subtracted.

```julia
# Define physical coordinates for the experimental PSF
using HDF5

pixel_size = 0.1  # μm in the image
z_step = 0.2      # μm between z-planes
measured_psf = h5read("path/to/measured_psf.h5", "psf")

# Create coordinate ranges
ny, nx, nz = size(measured_psf)
x_center = nx ÷ 2
y_center = ny ÷ 2
z_center = nz ÷ 2

x_range = range(-(x_center) * pixel_size, (nx-x_center-1) * pixel_size, length=nx)
y_range = range(-(y_center) * pixel_size, (ny-y_center-1) * pixel_size, length=ny)
z_range = range(-(z_center) * z_step, (nz-z_center-1) * z_step, length=nz)

# A SplinePSF holds density per μm²: divide each plane by its sum and by the pixel area
density = measured_psf ./ sum(measured_psf; dims=(1, 2)) ./ pixel_size^2

# Create the SplinePSF
experimental_psf = SplinePSF(density, x_range, y_range, z_range)
```

The samples are already integrated over the camera's pixel, so an image with that pixel size takes
one value per pixel. The default would integrate over the pixel a second time.

```julia
image = integrate_pixels(experimental_psf, camera, emitter; sampling=1)
```

Dividing by the sum counts as one photon the light that falls inside the measured square.

## Limitations

1. **Sampling Range**: Limited to positions within the sampled grid range
2. **Memory Requirements**: Can use significant memory for large, dense grids
3. **Initial Computation**: Requires upfront computation time to create
4. **No Physics Propagation**: Cannot directly model physical effects not in the source PSF
5. **Phase Information**: Limited phase accuracy in complex field representation

For standard usage patterns, camera integration, and comparison with other PSF types, see the [PSF Overview](overview.md).