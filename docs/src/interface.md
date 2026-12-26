# Interface

MicroscopePSFs.jl provides a consistent interface across all PSF types, making it easy to switch between different models with minimal code changes.

## Core Interface

All PSF types implement the following core interface methods:

### PSF Evaluation

```julia
# Evaluate PSF at specified position (call operator)
(psf::AbstractPSF)(x, y)      # 2D evaluation
(psf::AbstractPSF)(x, y, z)   # 3D evaluation

# Get complex amplitude
amplitude(psf::AbstractPSF, x, y)      # 2D amplitude
amplitude(psf::AbstractPSF, x, y, z)   # 3D amplitude
```

The coordinate system uses physical units (microns) with the origin at the PSF center.

### Pixel Integration

```julia
# Create camera and emitter
camera = IdealCamera(20, 20, 0.1)  # 20x20 pixels, 100nm pixel size
emitter = Emitter2D(1.0, 1.0, 1000.0)  # At (1μm, 1μm) with 1000 photons

# Generate realistic microscope image
pixels = integrate_pixels(psf, camera, emitter)

# For complex amplitude integration
pixels_amplitude = integrate_pixels_amplitude(psf, camera, emitter)

# Optional parameters
pixels = integrate_pixels(psf, camera, emitter; 
                         support=0.5,    # 0.5μm around the emitter in x and in y
                         sampling=4,     # 4×4 points per pixel
                         threaded=true)  # Use multithreading
```

The `integrate_pixels` function is the primary way to generate physically realistic microscope images, accounting for:
- PSF shape
- Camera pixel geometry
- Emitter position and intensity

### Optional Parameters

All integration functions accept these optional parameters:

1. **Support Region** (`support`): Limits calculations to regions where the PSF has significant contribution
   ```julia
   # Calculate only a square of 1μm around the emitter, 0.5μm to each side
   pixels = integrate_pixels(psf, camera, emitter, support=0.5)

   # Or specify an explicit region
   region = (-1.0, 1.0, -1.0, 1.0)  # (x_min, x_max, y_min, y_max) in μm
   pixels = integrate_pixels(psf, camera, emitter, support=region)
   ```

2. **Points per pixel** (`sampling`): A pixel value is the PSF integrated over the pixel, by a
   Gauss-Legendre rule with `sampling` points per axis. By default the number follows from the
   pixel size and λ/NA: 3 points up to a pixel of 0.4 λ/NA, and more for coarser pixels. A
   `GaussianPSF` and a `SplinePSF` are integrated exactly instead, but for the amplitude of a table.
   ```julia
   # Fewer points are faster and less accurate
   pixels = integrate_pixels(psf, camera, emitter, sampling=2)
   ```
   Largest pixel error as a share of the brightest pixel, for an Airy PSF of NA 1.4 and
   wavelength 0.6 μm over nine positions of the emitter within its pixel:

   | Pixel | `sampling=1` | `sampling=2` | `sampling=3` | default |
   |:------|:-----|:-----|:-----|:-----|
   | 0.10 μm | 9.3% | 0.14% | 0.001% | 0.001% |
   | 0.16 μm | 25% | 0.92% | 0.02% | 0.02% |
   | 0.20 μm | 41% | 2.3% | 0.08% | 0.002% |
   | 0.30 μm | 109% | 18% | 1.7% | 0.003% |

   A z dipole errs more: 0.45% and 2.9% with `sampling=2` at 0.10 and 0.16 μm. Two points are too
   few from about 0.17 μm, and from about 0.25 μm the total light goes wrong as well. `integrate_pixels`
   warns when `sampling` is above 1 and at most half of what the default would use.

   `sampling=1` is the value at the pixel center times the pixel area; it is right only for a
   [`SplinePSF`](psfs/splinepsf.md) made from pixel values. Any other number changes nothing in the
   image of a `SplinePSF`, and no number does for a `GaussianPSF`. More points take more time; for an `AiryPSF` the time grows with their square.

3. **Threading** (`threaded`): Controls parallelization
   ```julia
   # Disable multithreading (necessary for automatic differentiation)
   pixels = integrate_pixels(psf, camera, emitter, threaded=false)
   ```
   Threads are used for a `GaussianPSF`, an `AiryPSF` and PSF types of your own. The other models
   compute an image on one thread. To use more, make different images in different tasks.

The support parameter optimization is particularly valuable for multi-emitter simulations. The threading parameter is important when using these functions with automatic differentiation frameworks.

### Multi-Emitter Simulation

All PSF types support simulating images with multiple emitters:

```julia
# Create multiple emitters
emitters = [
    Emitter2D(1.0, 1.0, 1000.0),
    Emitter2D(1.5, 1.2, 800.0)
]

# Generate camera image with all emitters
pixels = integrate_pixels(psf, camera, emitters)

# Use support region for efficiency
pixels = integrate_pixels(psf, camera, emitters, support=0.5)

# Disable threading if using with automatic differentiation
pixels = integrate_pixels(psf, camera, emitters, threaded=false)
```

For incoherent emitters (typical fluorescence), intensities are summed using
`integrate_pixels`. `integrate_pixels_amplitude` returns a unit-photon field:
emitter photons are ignored. For multiple emitters, the result is the coherent
sum of their fields. Its `abs2` is not the image of mutually incoherent emitters;
use `integrate_pixels` for their image. Squaring a pixel-integrated field is not
pixel-integrated intensity. Pixel integration and squared magnitude do not commute;
use `integrate_pixels` for photon-count images.

## Working with PSFs

### Creating PSF Instances

Each PSF type has its own constructor with parameters specific to that model. For example:

```julia
# Create a GaussianPSF with sigma=150nm
psf_gaussian = GaussianPSF(0.15)

# Create an AiryPSF with NA=1.4 and wavelength=532nm
psf_airy = AiryPSF(1.4, 0.532)

# Create a VectorPSF with more parameters
# Note: Create a dipole vector for the orientation (z-axis in this case)
dipole_z = DipoleVector(0.0, 0.0, 1.0)  # Dipole along z-axis
psf_vector = VectorPSF(
    1.4,                # Numerical aperture
    0.68,               # Wavelength in microns
    dipole_z,           # Dipole orientation (along optical axis)
    n_medium=1.33,      # Sample medium refractive index
    n_immersion=1.518,  # Immersion medium refractive index
    n_coverslip=1.518   # Coverslip refractive index
)
```

### Using the Same Code with Different PSF Models

The common interface allows you to write generic code that works with any PSF type:

```julia
function analyze_psf_width(psf::AbstractPSF)
    # Generate intensity profile
    x = range(-1, 1, length=100)
    intensities = [psf(xi, 0.0) for xi in x]
    
    # Width of the sampled profile at half its peak intensity
    half_max_indices = findall(intensities .>= maximum(intensities) / 2)
    return x[last(half_max_indices)] - x[first(half_max_indices)]
end

# Works with any PSF model that implements the 2D interface
# Note: VectorPSF and ScalarPSF only support 3D evaluation with (x,y,z)
results_gaussian = analyze_psf_width(GaussianPSF(0.15))
results_airy = analyze_psf_width(AiryPSF(1.4, 0.532))
```

## Performance Considerations

The interface is designed to be both flexible and performant. For high-performance applications, consider:

1. Using the `support` parameter to limit calculations to relevant regions
2. Using SplinePSF to pre-compute complex PSFs for faster evaluation 
   (see [the times of the models](psfs/overview.md#Performance-and-Automatic-Differentiation))
3. Selecting the appropriate PSF model for your needs (simpler models are faster)
4. Calling `integrate_pixels` for an image, not the PSF at every pixel. The points of an image form a
   grid, on which a `SplinePSF` or a pupil model shares most of the work between points. The
   values are those of single points, up to rounding.

### Automatic Differentiation Compatibility

When using MicroscopePSFs.jl with automatic differentiation (AD) frameworks like ForwardDiff or Enzyme:

```julia
# Disable threading for AD compatibility
pixels = integrate_pixels(psf, camera, emitter, threaded=false)
```

Zygote differentiates single points, `psf(x, y)` or `psf(x, y, z)`, of a Gaussian, Airy, scalar or
spline PSF, but no images, which are filled in place.

Most AD frameworks do not support multithreading, so this parameter allows you to disable it when needed while maintaining threading performance in standard use cases.