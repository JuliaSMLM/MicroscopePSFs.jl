# VectorPSF

The `VectorPSF` model implements a comprehensive three-dimensional point spread function based on vectorial diffraction theory. It accounts for polarization effects, high-NA phenomena, dipole emission patterns, refractive index interfaces, and arbitrary aberrations.

## Mathematical Model

The VectorPSF is based on the vector Debye integral originally derived by Richards & Wolf and later extended for oriented dipole emission and stratified media by Sheppard–Török, Enderlein, and others. The expression for the electric field at the image plane is:

$$PSF(x - x_i, y - y_i, z_i, z_s) = \sum_{m=x,y} \sum_{n=p_x, p_y, p_z} |F[h(k_x, k_y)w_{m,n}A(k_x, k_y)e^{\iota 2\pi(k_x x_i+k_y y_i+k_{z\mathrm{med}} z_i-k_{z\mathrm{imm}}z_s)}]|^2$$

Where:
-  $(x_i, y_i, z_i)$ is the emitter position where $z_i$ represents the depth above the coverslip
-  $z_s$ is the distance the sample stage was moved toward the objective from nominal focus
-  $F$ denotes the Fourier transform operation 
-  $h(k_x, k_y)$ is the complex pupil function incorporating aberrations 
-  $w_{m,n}$ represents electric field components at the pupil plane
-  $A(k_x, k_y)$ is the apodization factor for energy conservation 
-  $k_{z\mathrm{med}}$ and $k_{z\mathrm{imm}}$ are z-components of wave vectors in the sample and immersion media

## Constructor and Parameters

```julia
VectorPSF(nₐ::Real, λ::Real, dipole::DipoleVector;
         base_pupil::Union{Nothing, PupilFunction}=nothing,
         base_zernike::Union{Nothing, ZernikeCoefficients}=nothing,
         n_medium::Real=1.33,
         n_coverslip::Real=1.52,
         n_immersion::Real=1.52,
         z_stage::Real=0.0, 
         grid_size::Integer=128)
```

### Required Parameters

- `nₐ`: Numerical aperture of the objective
- `λ`: Wavelength of light in microns
- `dipole`: Dipole orientation vector specified using `DipoleVector`

### Optional Parameters

The numerical aperture must satisfy `nₐ <= n_immersion`.

- `base_pupil`: Optional base aberration pupil function, made for the same NA and wavelength;
  its refractive index is not used (default: none)
- `base_zernike`: Zernike coefficients for aberrations; together with `base_pupil` only when that pupil was made from them (default: none)
- `n_medium`: Refractive index of the sample medium (default: 1.33, water)
- `n_immersion`: Refractive index of the immersion medium (default: 1.52, oil)
- `n_coverslip`: Refractive index of the coverslip (default: 1.52, glass)
- `z_stage`: Distance the sample stage was moved toward the objective (μm) (default: 0.0). It
  moves the focal plane from the coverslip into the sample
- `grid_size`: Generated pupil grid size (default: 128); a supplied `base_pupil`
  retains its own grid

The computed field is zero at and beyond `L/2` in either lateral coordinate
relative to the emitter, where `L = (grid_size - 1) * λ / (2nₐ)` in microns uses
the actual pupil grid size. A larger `grid_size` widens this field.
For NA 1.4, wavelength 0.6 microns, and grid 128, `L ≈ 27.21` microns and
`L/2 ≈ 13.61` microns. `support=Inf` selects the whole camera; explicit support
and spline sampling ranges may extend beyond the field.

## Depth and the coverslip

`z` is the emitter's depth above the coverslip. When the NA exceeds `n_medium`, as for an oil objective
and a watery sample, the light past the critical angle decays away from the coverslip and would grow
without bound below it. Labels on the coverslip and fitted depths scatter around 0, so depths to λ/30
below it are imaged, 20 nm at 0.6 μm. An emitter there gets a little more light than one on the coverslip.
In water, with pixels of 0.1 μm, 95 percent of the images of ten labels that scatter by 5 nm are within 0.6
percent of the brightest pixel at NA 1.4, and 1.8 percent at NA 1.49. One emitter at the limit is off by up
to 3 and 9 percent. Deeper emitters are refused, and the error says how many there are and how deep.

The PSF integrates to 1 over the plane at z = 0 and to less above it. To image an emitter in focus or on
either side of focus, keep its depth and set `z_stage`:

```julia
# An emitter 1 μm deep, with the focal plane near it
psf = VectorPSF(1.4, 0.6; n_medium=1.33, z_stage=1.0)
intensity = psf(0.0, 0.0, 1.0)
```

## Pupil sampling and high-NA accuracy

The pupil grid sets intensity accuracy at high NA. Use `grid_size >= 128` at
high NA; 128 is the default. Ordinary discretization error decreases as the grid
is refined, but depends on dipole orientation, position, wavelength, and indices.

An independent angular quadrature for `NA / n_medium = 0.982`, all indices 1.518,
wavelength 0.68 microns, and zero stage displacement gave these maximum relative
intensity errors over `(0,0,0)`, `(0.1,-0.2,0.3)`, `(0.2,0.1,0)`, and `(0,0,0.3)`
in microns. The fixed dipole was `(0.6,0,0.8)`. These measurements are examples,
not universal error bounds.

| `grid_size` | Rotating dipole | Fixed dipole |
|---:|---:|---:|
| 32 | 9.11% | 10.73% |
| 64 | 3.52% | 4.11% |
| 128 | 0.98% | 1.14% |
| 256 | 0.31% | 0.36% |

When `n_medium == n_coverslip`, construction and pupil refilling require
`NA <= 0.995 * n_medium`. The apodization diverges at grazing angles in an
index-matched sample, so grid sampling fails near 90 degrees. Real objectives
stay below this bound. The bound excludes catastrophic near-grazing sampling;
it does not promise a particular discretization accuracy for a coarse grid.
With a higher-index coverslip, Fresnel transmission cancels the medium-grazing
singularity, so this matched-index bound does not apply.

## Dipole Orientation Options

The VectorPSF supports both fixed and rotating dipole orientations:

### Fixed Dipole

```julia
# Create a VectorPSF with specific dipole orientation
dipole_xy = DipoleVector(0.707, 0.707, 0.0)  # 45° in XY plane
psf = VectorPSF(1.4, 0.532, dipole_xy, n_medium=1.33)
```

### Rotating Dipole (Isotropic Emission)

```julia
# No dipole specification required - uses incoherent average of x, y, z dipoles
psf = VectorPSF(1.4, 0.532, n_medium=1.33)
```

A `DipoleEmitter3D` carries an orientation of its own. A PSF made without a dipole draws it with the image of
that orientation, fixed or wobbling (`constraint`), and with the light that orientation sends into the objective; to
draw many, make a [`DipoleSplinePSF`](dipolesplinepsf.md) from it. For a PSF made with a dipole the orientation must be
the PSF's: `integrate_pixels` refuses another. A PSF that does not say which dipole it models, such as a `SplinePSF`
made from a fixed one, gives its own image and a warning. An `Emitter3D` takes the orientation of the PSF.

The two have different brightness. A PSF made with a dipole is normalized to it, so `photons` is the light in the
image. One made without a dipole takes `photons` as what the dye would give if it turned freely, and the image of a
fixed dye holds more or less, see [The light of a fixed dye](dipolesplinepsf.md#The-light-of-a-fixed-dye).

The rotating dipole model represents a freely rotating fluorophore by calculating the incoherent sum of three orthogonal dipole orientations.

## Key Features

- **Polarization Effects**: Models the vectorial nature of light propagation
- **Dipole Emission Patterns**: Accounts for the orientation of fluorescent dipoles
- **High-NA Accuracy**: Correctly handles the optical physics at high numerical apertures
- **Refractive Index Interfaces**: Models light propagation across media interfaces
- **Supercritical Angle Fluorescence**: Captures SAF effects for emitters near coverslip

## Refractive Index Interfaces

The VectorPSF accounts for refractive index mismatches:

```julia
# Water sample with oil immersion objective
psf = VectorPSF(
    1.4, 0.532, dipole_z,
    n_medium=1.33,   # Water sample
    n_immersion=1.52  # Oil immersion
)
```

## Supercritical Angle Fluorescence

A notable feature of the VectorPSF model is its ability to accurately capture Supercritical Angle Fluorescence (SAF), which occurs when light emitted by fluorophores near the coverslip is collected at angles exceeding the critical angle. SAF contribution decreases as the emitter moves away from the coverslip.

## Examples

```julia
# Create a basic VectorPSF with Z-oriented dipole
dipole_z = DipoleVector(0.0, 0.0, 1.0)
psf = VectorPSF(
    1.4,                # Numerical aperture
    0.532,              # Wavelength in microns
    dipole_z,           # Z-oriented dipole
    n_medium=1.33,      # Sample is water
    n_immersion=1.52   # Immersion oil
)

# Create a PSF with aberrations
zc = ZernikeCoefficients(15)
zc.phase[11] = 0.5  # Add 0.5 rad RMS of spherical aberration
psf_aberrated = VectorPSF(
    1.4, 0.532, dipole_z,
    n_medium=1.33,
    base_zernike=zc
)
```

## Limitations

1. **Computational Intensity**: Most computationally demanding PSF model
2. **Parameter Complexity**: Requires understanding of multiple physical parameters
3. **Speed**: The slowest PSF model, especially with fine grid sizes: about 4 ms for an image of
   20 by 20 pixels, 300 times a `SplinePSF`

For standard usage patterns, camera integration, and comparison with other PSF types, see the [PSF Overview](overview.md).

## Complex fields and the dipole frame

`dipole_fields(psf, x, y, z)` returns one `[Ex, Ey]` complex vector per mutually
incoherent dipole: one for a fixed orientation or three in x, y, z order for a
rotating dipole. Intensity is `sum(sum(abs2, E) for E in dipole_fields(...))`.
For a fixed dipole its only entry equals `amplitude`; rotating dipoles have
no single coherent amplitude.

Emitter z and dipole z share one frame: +z points from the coverslip into
the sample, away from the objective. `DipoleVector(1.0, 0, 1.0)` matches
lab dipole `[1, 0, 1]/√2`. Opposed objectives mirror `pz`: construct the
bottom fixed dipole as
`DipoleVector(px, py, -pz)`. See [Multi-channel PSFs](multichannel.md) for
analyzers, the 4Pi mirror rule, and photon normalization.

The sign is anchored by Backlund, Lew, Backer, Sahl, and Moerner,
*ChemPhysChem* **15**, 587 (2014), [Figure 3D](https://pmc.ncbi.nlm.nih.gov/articles/PMC3992256/#F3),
reprinting Lew, Backlund, and Moerner, [*Nano Letters* **13**, 3967 (2013)](https://doi.org/10.1021/nl304359p).
Membrane-normal dipoles appear shifted laterally toward the cell edge on
both sides of focus, with larger shifts farther from focus. This statement
does not depend on a z-axis or defocus sign convention.
