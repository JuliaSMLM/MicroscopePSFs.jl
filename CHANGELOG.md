# Changelog

Changes a caller has to act on. Full notes for every version are on the
[releases page](https://github.com/JuliaSMLM/MicroscopePSFs.jl/releases).

## [Unreleased]

Comparisons are with 0.5.7, at NA 1.4 and wavelength 0.6 μm.

- Pixel values are the PSF integrated over the pixel. Images of every model change, `GaussianPSF` included: the
  default image was off by up to 6 percent of its brightest pixel for 0.10 μm pixels and up to 8 percent for
  0.16 μm, and widths and photon counts fitted with these models change with it.
- `sampling` counts Gauss-Legendre points per axis, where it counted equally spaced ones, and its default
  follows from the pixel size and λ/NA (at least 3; it was 2). Leave it out: an explicit `sampling=2` is better
  than before for small pixels and worse for coarse ones, from about 0.27 μm for an Airy PSF and 0.22 μm for a z
  dipole, where the total light goes wrong too. `integrate_pixels` warns. `sampling=1` is still the pixel center.
- The pupil grid of a `ScalarPSF` is 128 by default; it was 64. The `grid_size` keyword sets it. A single point
  takes about 5 times longer.
- `SplinePSF`, `ScalarPSF`, `VectorPSF` and the wrappers over them compute an image on one thread, whatever
  `threaded` says; to use more threads, make different images in different tasks. On one thread, an image of 20
  by 20 pixels takes 8 to 12 times less time from a `SplinePSF`, about 190 times less from a `ScalarPSF` and more
  than 1,000 times less from a `VectorPSF`. An `AiryPSF` image takes about twice the time.
- Pupil PSFs are zero at and beyond L/2 from the emitter in either lateral coordinate,
  where L = (grid_size - 1) λ / (2 NA); images on frames wider than L change.
- A `SplinePSF` is cut off at zero where its interpolation dips below.
- PSFs with all parameters and coordinates in `Float32` return `Float32`.

Refused, where the image was not that of the inputs:

- `VectorPSF` with NA above `n_medium` at depths below the coverslip (z < 0), where images held more light than was
  emitted: move the focal plane with `z_stage`. A `SplinePSF` made from one starts at the coverslip.
- `ScalarPSF` with a pupil, and `VectorPSF` with a base pupil, made for another NA or wavelength. A pupil made for
  another index takes the index of the `ScalarPSF`, where its own set the defocus.
- `ScalarPSF` and `VectorPSF` with a pupil and Zernike coefficients that give another pupil; the coefficients were
  ignored. The positional `ScalarPSF` stores both without comparing them.
- `integrate_pixels` with a `DipoleEmitter3D` whose dipole is not the one the PSF models, or for a rotating
  dipole; the emitter's orientation was ignored.
- Positional `ScalarPSF` with a pupil of zero energy or NA above the medium index, and vector pupils with NA above
  the immersion index.

New warnings:

- `ScalarPSF` and `VectorPSF` beyond the defocus their pupil grid resolves.
- `SplinePSF`: an `axial_range` that reaches below the coverslip, a table that holds less than 90 percent of a plane's
  light, a stack that does not integrate to about 1, and an emitter outside the z range.
- `integrate_pixels` with a `DipoleEmitter3D` and a PSF that does not say which dipole it models, such as a `SplinePSF`.
- A wavelength outside 0.1 to 10 μm or a Gaussian width outside 0.01 to 10 μm.
- Positional `ScalarPSF` with a pupil whose energy is not 1: images hold that many times the photons. A file
  written before 0.5.7 with such a pupil loads normalized.

## [0.5.7] - 2026-11-02

### Changed

- `PupilFunction(zc)` reads `ZernikeCoefficients` magnitudes as absolute. The amplitude is
  `Σⱼ mag[j] Zⱼ`; it used to be `1 + Σⱼ mag[j] Zⱼ`. A caller holding offsets from unit
  amplitude must add 1 to `mag[1]`, and `VectorPSF(...; base_zernike)` and
  `ScalarPSF(...; zernike_coeffs)` read the same way.
  - `mag[5] = 0.06` on an all-zero vector now gives `0.06 Z₅`, not `1 + 0.06 Z₅`. It raises
    no error, and the normalized pupil is wrong.
  - All-zero magnitudes now give a zero pupil. `PupilFunction(zc)` returns it with no
    error; `ScalarPSF(...; zernike_coeffs)` and `VectorPSF(...; base_zernike)` refuse it.
    A phase-only pupil needs `mag[1] = 1`.
  - Coefficients from `ZernikeCoefficients(n)` already carry `mag[1] = 1` and need no edit
    for phase aberrations. Magnitude terms set on them now count at full size against the
    piston, where the added 1 used to halve them. To keep their earlier size relative to
    the piston, halve them.
