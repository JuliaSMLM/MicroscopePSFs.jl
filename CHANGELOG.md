# Changelog

Changes a caller has to act on. Full notes for every version are on the
[releases page](https://github.com/JuliaSMLM/MicroscopePSFs.jl/releases).

## [Unreleased]

- Pixel values are the PSF integrated over the pixel. `sampling` counts Gauss-Legendre points per axis,
  where it counted equally spaced ones, and its default follows from the pixel size and λ/NA (at
  least 3; it was 2). Every image but a Gaussian one changes: at NA 1.4 and wavelength 0.6 μm the
  brightest pixels of an Airy image drop by up to 2 percent of the peak for 0.1 μm pixels and 5
  percent for 0.16 μm. The default takes about twice the time; `sampling=2` takes a little less than
  before and errs by 0.1 to 0.9 percent for these pixels. `sampling=1` is still the pixel center.
- `VectorPSF` with NA above `n_medium` refuses depths below the coverslip (z < 0), where it returned
  images with more light than was emitted: move the focal plane with `z_stage`. The default z range of its
  `SplinePSF` starts at 0.
- `ScalarPSF` and `VectorPSF` warn once beyond the defocus their pupil grid resolves.
- `ScalarPSF` and `VectorPSF` refuse a pupil made for another NA, wavelength or index, and a pupil
  together with Zernike coefficients, which were ignored.
- Positional `ScalarPSF(nₐ, λ, n, pupil)` refuses a pupil whose energy is not 1. Use the `pupil`
  keyword, or `MicroscopePSFs.normalize!`. Loading a file that holds such a PSF fails the same way.
- `integrate_pixels` refuses a `DipoleEmitter3D` whose dipole is not the PSF's, or for a PSF without a
  fixed dipole; the orientation was ignored.
- `SplinePSF` warns when a table holds less than 90 percent of a plane's light, or when a stack does not
  integrate to about 1.
- Wavelengths outside 0.1 to 10 μm and Gaussian widths outside 0.01 to 10 μm are refused.
- An all-`Float32` rotating `VectorPSF` returns `Float32`, as a fixed one does.
- Vector pupils refuse numerical aperture above the immersion refractive index.
- Positional `ScalarPSF` refuses zero-energy pupils and NA above the medium index.
- Pupil PSFs are zero at and beyond L/2 from the emitter in either lateral coordinate,
  where L = (grid_size - 1) λ / (2 NA); images on frames wider than L change.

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
