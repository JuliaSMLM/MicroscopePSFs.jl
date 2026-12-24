# Changelog

Changes a caller has to act on. Full notes for every version are on the
[releases page](https://github.com/JuliaSMLM/MicroscopePSFs.jl/releases).

## [Unreleased]

- `SplinePSF`, `ScalarPSF`, `VectorPSF` and the wrappers over them compute an image on one thread, whatever
  `threaded` says; to use more threads, make different images in different tasks. The values are the
  same up to rounding: 13 digits, or 5 for `Float32` optics and positions. The time is shorter: on one
  thread, an image of 20 by 20 pixels takes 15 to 20 times less from a `SplinePSF`, and more than 1,000 times
  less from a `ScalarPSF` or `VectorPSF` at the default pupil grid, and so does a table made from one.
- Pixel values are the PSF integrated over the pixel. `sampling` counts Gauss-Legendre points per axis,
  where it counted equally spaced ones, and its default follows from the pixel size and λ/NA (at
  least 3; it was 2). Every image but a Gaussian one changes: at NA 1.4 and wavelength 0.6 μm the
  brightest pixels of an Airy image drop by up to 2 percent of the peak for 0.1 μm pixels and 5
  percent for 0.16 μm. The default takes about twice the time. `sampling=1` is still the pixel center.
- An explicit `sampling=2` is better than before for small pixels (0.1 and 0.9 percent at 0.10 and 0.16 μm)
  and worse for coarse ones: from about 0.27 μm for an Airy PSF and 0.22 μm for a z dipole, where the
  total light goes wrong too. `integrate_pixels` warns; leave `sampling` out.
- `VectorPSF` with NA above `n_medium` refuses depths below the coverslip (z < 0), where it returned
  images with more light than was emitted: move the focal plane with `z_stage`. The default table of its
  `SplinePSF` runs from z = 0 to 1 μm, and an explicit `axial_range`, which reaches as far below the
  coverslip as above it, is refused: give a z range that starts at 0.
- `ScalarPSF` and `VectorPSF` warn once beyond the defocus their pupil grid resolves.
- `ScalarPSF` refuses a pupil made for another NA, wavelength or index, and `VectorPSF` a base pupil made for
  another NA or wavelength.
- `ScalarPSF` and `VectorPSF` refuse a pupil together with Zernike coefficients, which were ignored, also when
  the pupil was made from them. The positional `ScalarPSF` still stores both.
- Positional `ScalarPSF(nₐ, λ, n, pupil)` refuses a pupil whose energy is not 1. Use the `pupil`
  keyword, or `MicroscopePSFs.normalize!`. A file that holds such a PSF loads normalized, with a warning.
- `integrate_pixels` refuses a `DipoleEmitter3D` whose dipole is not the PSF's, or for a PSF that does not
  know its dipole, a `SplinePSF` made from a fixed one included; the orientation was ignored. Use an
  `Emitter3D` there.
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
