# Changelog

Changes a caller has to act on. Full notes for every version are on the
[releases page](https://github.com/JuliaSMLM/MicroscopePSFs.jl/releases).

## [Unreleased]

- `DipoleSplinePSF`: draws every emitter with the image of its own direction, for dyes that cannot turn freely,
  in about twice the time of a `SplinePSF`. Made from a `VectorPSF` without a dipole, or from six stacks.
- A `VectorPSF` made without a dipole draws a `DipoleEmitter3D` with its direction; it refused one before. The
  photons of the emitter are then what its dye would give if it turned freely, so its image is brighter or
  darker than with `VectorPSF(nₐ, λ, dipole)`, which is normalized to its own dipole.
- `DipoleEmitter3D` has a keyword `constraint`: 1, the default, is a fixed dipole, and 0 one that turns freely.
- An emitter type of your own gets a direction by a method of `dipole_moments`. `DipoleMoments` holds the moments of a
  direction, and `supports_dipoles` tells whether a PSF draws one. A PSF type of your own that draws the direction of a
  `DipoleEmitter3D` in its own `integrate_pixels!` needs `supports_dipoles(::MyPSF) = true`: without it that emitter warns.
- `integrate_pixels` refuses a `DipoleEmitter3D` that is not the dipole of its PSF also where the emitter is out of reach of
  the camera; the image was dark.
- Loading a `VectorPSF` that was made without a dipole by 0.5.6 or older, also one saved again since, reverses its
  stored field of the dye along z, which those versions had with the wrong sign. No image of that PSF changes. A 4Pi PSF
  that pairs it with an arm of a later version was wrong and is now right. A PSF of a fixed, tilted dipole from such a
  file is still to be made anew. Files now carry the format version 1.2.0; earlier versions of the package read them, but for
  a `DipoleSplinePSF`.

## [0.5.8] - 2026-12-25

Comparisons are with 0.5.7, at NA 1.4 and wavelength 0.6 μm.

- Pixel values are the PSF integrated over the pixel. Images of every model change, `GaussianPSF` included: the
  default image was off by up to 4 percent of its brightest pixel for 0.10 μm pixels and up to 8 percent for
  0.16 μm, and widths and photon counts fitted with these models change with it.
- `sampling` counts Gauss-Legendre points per axis, where it counted equally spaced ones, and its default
  follows from the pixel size and λ/NA (at least 3; it was 2). Leave it out: an explicit `sampling=2` is better
  than before for small pixels and worse for coarse ones, from about 0.27 μm for an Airy PSF and 0.22 μm for a z
  dipole, where the total light goes wrong too. `integrate_pixels` warns. `sampling=1` is still the pixel center,
  but for a `GaussianPSF`, whose pixels are exact for any `sampling`.
- The pupil grid of a `ScalarPSF` is 128 by default; it was 64, which was off by up to 5 percent of the peak half
  a micron out of focus. The `grid_size` keyword sets it. A single point takes 4 to 5 times longer.
- `ScalarPSF(...; pupil)` stores a copy of the pupil and leaves the caller's as it was, where it normalized and
  shared it. To change the pupil of a PSF, change `psf.pupil.field`.
- `SplinePSF`, `ScalarPSF`, `VectorPSF` and the wrappers over them compute an image on one thread, whatever
  `threaded` says; to use more threads, make different images in different tasks. On one thread, an image of 20
  by 20 pixels takes 10 to 15 times less time from a `SplinePSF`, about 190 times less from a `ScalarPSF` and about
  1,000 times less from a `VectorPSF`. An `AiryPSF` image takes about twice the time.
- Pupil PSFs are zero at and beyond L/2 from the emitter in either lateral coordinate,
  where L = (grid_size - 1) λ / (2 NA); images that reach that far from an emitter change.
- The image of a `SplinePSF` is the exact integral of its spline over every pixel, for any `sampling` but 1, and
  for PSFs shifted by a `PlanePSF` too.
- A `SplinePSF` of non-negative samples is cut off at zero where its interpolation dips below, and so are the
  pixels of its images. One with negative samples, such as a measured stack with its background subtracted, is
  interpolated as given, as before.
- PSFs with all parameters and coordinates in `Float32` return `Float32`.
- Derivatives with ForwardDiff on the end of a table, and the second derivative at the center of an `AiryPSF`, are
  right. Some were 0.
- `PlanePSF(psf; dz)` of a `VectorPSF` whose NA exceeds `n_medium` keeps the light of the emitter's own depth. `dz`
  moved the emitter in depth as well, which changed the light past the critical angle: in water, a plane shifted by
  0.4 μm held 21 percent too little light for an emitter 0.05 μm above the coverslip. A depth fitted there with
  it and an unshifted plane was off by up to about 80 nm, depending on the focus and the background. Code that used
  `dz` to count z from another depth should add that depth to the z of the emitter instead. A saved `PlanePSF` of
  such a PSF changes in the same way.
- `SplinePSF(psf)` of a `FourPiPSF` takes 8 planes to a fringe, an axial step of λ/(16n), where it took 0.1 μm: about
  two to a fringe, off for NA 1.2 and index 1.518 by up to 40 percent of the peak at 532 nm and 11 percent at 680 nm.
  Such a table is larger. The default step of a table made from a table is that of its source where it is finer than
  0.1 μm.
- A table made from a table starts and ends where that table does. Planes beyond it were added as zeros: images were
  off by up to 13 percent just above a coverslip and 4 percent near another end, and there was light outside.
- **Make saved tables again** if they are of a `FourPiPSF` with an axial step above λ/(8n), of a `VectorPSF` whose NA
  exceeds `n_medium`, or of a `PlanePSF` of one. A table saved by an earlier version keeps its samples, right or wrong,
  and does not know its optics, so a shift of it gives no warning. If such a file warns that its planes do not integrate
  to 1, do not rescale it: it can hold samples from below the coverslip, or a part of the light only.
- A point, pixel center or depth on the end of a table that rounds to just outside is on it: 0.1 + 0.2 is more than 0.3,
  and an emitter 0.1 μm deep in a plane shifted by 0.2 μm was dark on a table to 0.3 μm.
- Pixel edges that run downward, as of a mirrored camera, give the mirrored image. With one axis of them the photons
  were negative.
- An emitter at `NaN` gives an image of `NaN` with a finite `support` too, where the image was zero.

Refused, where the image was not that of the inputs:

- `VectorPSF` with NA above `n_medium` at depths more than λ/30 below the coverslip (z = 0), 20 nm at 0.6 μm, where
  images held more light than was emitted: move the focal plane with `z_stage`. The error says how many emitters are
  too deep, and how deep. A `SplinePSF` made from one is zero there, also where its z range goes below. If the range
  starts at 0 or below, the table holds two or three samples below the coverslip, or more where its axial step is
  under 10 nm. A `PlanePSF` of one refuses the same depths, whatever its `dz`.
- `ScalarPSF` with a pupil, and `VectorPSF` with a base pupil, made for another NA or wavelength. A pupil made for
  another index takes the index of the `ScalarPSF`, where its own set the defocus.
- `ScalarPSF` and `VectorPSF` with a pupil and Zernike coefficients that give another pupil; the coefficients were
  ignored. The positional `ScalarPSF` stores both without comparing them.
- `integrate_pixels` with a `DipoleEmitter3D` whose dipole is more than 0.001 rad from the one the PSF models, or
  for a rotating dipole; the emitter's orientation was ignored.
- Positional `ScalarPSF` with a pupil of zero energy or NA above the medium index, and vector pupils with NA above
  the immersion index.

New warnings:

- `ScalarPSF` and `VectorPSF` beyond the defocus their pupil grid resolves.
- `SplinePSF`: a table that holds less than 90 percent of a plane's light, a stack that does not integrate to
  about 1, an emitter outside the depths it images, also through a `PlanePSF` of the table, and an axial step too
  long for the light past the critical angle, which falls fastest for a high NA over a low `n_medium`.
- A `z_offset` of a `MultiChannelPSF` on a `VectorPSF` whose NA exceeds `n_medium`, and either kind of shift on a table
  that this version makes from one: these still move the emitter in depth. Use `PlanePSF(psf; dz)`, or a table made
  from it, as the channel.
- A `SplinePSF` of a `FourPiPSF` with an axial step above λ/(8n).
- `update_pupils!` of a `VectorPSF` that stores both a pupil and coefficients, when the coefficients differ from the
  pupil by more than 0.1 percent. It rebuilds from the pupil, as before, and dropped the change in silence.
- A `ScalarPSF` or `VectorPSF` given a pupil and another description of it that differ by a constant phase, which
  shifts the fringes of a `FourPiPSF` made from it.
- `integrate_pixels` of an emitter without z on a `SplinePSF` whose z range leaves out 0: the image is dark.
- `integrate_pixels` with a `DipoleEmitter3D` and a PSF that does not say which dipole it models, such as a `SplinePSF`.
- A wavelength outside 0.1 to 10 μm or a Gaussian width outside 0.01 to 10 μm.
- Positional `ScalarPSF` with a pupil whose energy is not 1: images hold that many times the photons. A pupil that
  a version before 0.5.7 normalized over its square, and not over the aperture, loads normalized.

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
