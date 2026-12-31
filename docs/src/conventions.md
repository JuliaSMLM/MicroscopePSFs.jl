# Conventions

This page documents the conventions used throughout MicroscopePSFs.jl.

## Coordinate System

MicroscopePSFs.jl uses the following coordinate system conventions:

- **Physical units**: All distances are in micrometers (μm)
- **Origin**: For PSF evaluation, the origin (0,0,0) is at the PSF center
- **Axes**:
  - x-axis: Lateral direction (positive right)
  - y-axis: Lateral direction (positive down)
  - z-axis: Axial direction (positive away from objective)

## Image and Camera Coordinates

When generating PSF images with `integrate_pixels`:

- Camera coordinates have (0,0) at the top-left corner of the top-left pixel
- Images are returned as Julia matrices with indices `[row, column]`
- This corresponds to `[y, x]` in the coordinate system
- The first element `[1, 1]` is the top-left pixel

## Normalization

PSF models use the following normalization conventions:

- **PSF evaluation**: PSF intensity is normalized to integrate to 1.0 over the entire $x,y$ plane.
  The exception is a `VectorPSF` whose NA exceeds the sample index `n_medium`: it is normalized
  for an emitter at the coverslip, z = 0. Part of that light reaches the objective only from
  within a fraction of a wavelength of the glass, so deeper emitters give less than 1. For NA
  1.49, wavelength 0.6 μm and a sample index of 1.33, the total is 0.64 at z = 0.2 μm and 0.54 at 1 μm
- **Amplitude**: Complex amplitudes are normalized such that `|amplitude|²` gives the normalized intensity
- **Camera images**: Images generated with `integrate_pixels` contain actual photon counts based on
  emitter.photons, which is the number of photons collected when the PSF integrates to 1
- **Dyes with a direction**: From a PSF that draws any direction, a `DipoleSplinePSF` or a `VectorPSF` made without a
  dipole, emitter.photons counts as for a dye that turns freely. The image of a fixed dye is brighter or darker than that of
  one that turns, by an amount that depends on the objective, the direction and the depth, see
  [DipoleSplinePSF](psfs/dipolesplinepsf.md). A `VectorPSF` made with a dipole is normalized to that dipole
- **Pixel values**: A pixel value is the PSF integrated over the pixel, times emitter.photons; see
  [Pixel Integration](interface.md)

## Aberrations

Aberrations are represented using Zernike polynomials:

- Zernike polynomials are normalized to give an RMS of 1.0
- Phase coefficients can be set with `zc[5, :phase] = 0.5` or `zc.phase[5] = 0.5`
- The Noll indexing scheme is used by default
- Positive z (defocus) corresponds to the emitter moving away from the objective

## Units

| Parameter   | Unit                |
|:------------|:--------------------|
| Wavelength  | Micrometers (μm)    |
| Position    | Micrometers (μm)    |
| Pixel size  | Micrometers (μm)    |
| Sigma       | Micrometers (μm)    |
| NA          | Dimensionless       |
| Refractive index | Dimensionless  |
| Zernike coefficients | Normalized (RMS=1) |

## Numerical Range

The PSFs are checked over this range:

| Quantity | Range |
|:---------|:------|
| Wavelength | 0.1 to 10 μm |
| Numerical aperture | 0.01 to 1.7, and not above the refractive index |
| Refractive index | 1 to 4 |
| Gaussian σ | 0.01 to 10 μm |
| Positions and pixel edges | within 10⁴ μm (1 cm) of the origin |
| Pixel size | at least 10⁻³ μm (1 nm) |
| Axial position z | within the depth the pupil grid resolves, a few μm at high NA; see below |
| Photons per emitter | up to 10¹² |

A wavelength or a Gaussian σ outside its range warns: a length given in nanometers falls there. A PSF
scales with its lengths, so an image is also right in nanometers or millimeters when every length is in
that unit: wavelength or σ, pixel edges, emitter positions, and the ranges and samples of a table, which
are density per unit of area.

Inside the ranges, every PSF gives finite, non-negative intensities for `Float32`, `Float64` and
integer inputs and any mix of them.

A `ScalarPSF` or `VectorPSF` sums over a grid of pupil samples, and defocus turns the phase from
one sample to the next. The sum resolves a defocus up to

```math
|z| = \frac{(N - 1)\,\lambda}{8\,\mathrm{NA}\,\tan\theta}, \qquad \sin\theta = 0.95\,\mathrm{NA}/n
```

with N the `grid_size` and n the sample index; when the NA exceeds the sample index, sin θ is
0.95. There the phase turns by a quarter cycle per sample at 95 percent of the aperture. A `VectorPSF`
adds the opposite turn from `z_stage`, so moving the focal plane to the emitter extends the depth.
Evaluation beyond the limit warns once and names the `grid_size` that resolves it. For a wavelength of
0.6 μm and the default grid of 128:

| Model | NA | Sample index | Limit |
|:------|:---|:-------------|:------|
| `ScalarPSF` | 1.4 | 1.518 | 3.7 μm |
| `ScalarPSF` | 1.2 | 1.33 | 4.8 μm |
| `ScalarPSF` | 0.8 | 1.0 | 10 μm |
| `VectorPSF`, `z_stage = 0` | 1.4 | 1.33 | 2.2 μm |

Against direct integration of the same models, the largest error within 1.5 to 2 μm of the axis, as a
share of the brightest value in the plane, was 1 to 4 percent at z = 1 μm and 5 to 13 percent at the limit. It
grows quickly beyond, and the image stops resembling a PSF at a few times the limit.

For a `VectorPSF`, z is the emitter's depth above the coverslip, not a defocus. When the
numerical aperture exceeds the sample's refractive index (`n_medium`), the pupil carries
evanescent waves, which decay above the coverslip and would grow without bound below it, making
light. Such a PSF refuses depths more than λ/30 below 0; to focus elsewhere, set `z_stage`, or use a `PlanePSF`,
whose `dz` moves the focus and leaves the depth. A `FourPiPSF` refuses such arms, since its mirrored arm sees the
negative depth.

Pixel edges may run upward or downward along each axis; a camera whose edges run downward sees the
mirrored image.

Pixel integration converts integer and rational pixel edges, emitter positions (x, y and z) and
photon counts, and an integer `support`, to floating point before any arithmetic. There, fixed-width integers such as
`Int`, `Int8` and `UInt8` give exactly the image of the same numbers given as `Float64`; a
`BigInt` gives `BigFloat`. A PSF evaluated directly at integer coordinates gives finite,
non-negative values; their number type is not promised.
Integer optical parameters, Zernike coefficients included, are accepted; with fixed-width
integers alone or with `Float64` the PSF is `Float64`. For a `Float32` PSF, give every
optical parameter as `Float32`.

A `SplinePSF` reproduces the samples it was built from. Between samples, cubic
interpolation can dip below zero, most where the samples are coarse compared with the width
of the PSF; the interpolated intensity is cut off at zero there. A table with negative samples, such as a
measured stack with its background subtracted, is interpolated as given.

`Float32` results carry `Float32` rounding, which grows with the size of the intermediate
values: the defocus phase, about 2π z n / λ, and positions far from the origin. For
example, an all-`Float32` scalar PSF of NA 1.4 stayed within 0.005 percent of the image peak of the
`Float64` one to 5 μm of defocus, and a `Float32` position 1 cm from the origin, which resolves
only about 1 nm, moved the image of a PSF a few nanometers wide by up to 2 percent. Use
`Float64` where that matters.

Outside the range, intermediate values such as squared wave numbers or pixel areas can
leave the range of the number type and give zero, infinity or `NaN`.

## Type Hierarchy

The package uses the following type hierarchy structure:

```
AbstractPSF
├── Abstract2DPSF
│   ├── GaussianPSF
│   └── AiryPSF
├── Abstract3DPSF
│   ├── ScalarPSF
│   └── VectorPSF
└── SplinePSF
```

## Performance Considerations

- For multi-emitter simulations, use the `support` parameter to limit computation to relevant regions
- Use `SplinePSF` to accelerate complex PSF models
- `integrate_pixels` uses multithreading by default for a `GaussianPSF`, an `AiryPSF` and PSF types of your own; the other models compute an image on one thread
- For automatic differentiation, you can disable threading with the `threaded=false` parameter
- Disabling threading is required for compatibility with most automatic differentiation frameworks