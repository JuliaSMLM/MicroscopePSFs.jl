# DipoleSplinePSF

The image of a dye that cannot turn freely depends on its direction. Fitted with the PSF of a dye that
turns freely, its position is off by tens of nanometers when it is out of focus, by the same amount in
every frame. `DipoleSplinePSF` draws every emitter with the image of its own direction, for a simulation of
many molecules.

## Mathematical Model

While a dye is imaged, its direction ``p`` enters the image only through its second moments
``M_{ab} = \langle p_a p_b \rangle``. For a direction ``p`` and a rotational constraint ``g``
([Zhang and Lew](https://arxiv.org/abs/1811.09017)) they are

```math
M = g\, p\, p^T + \frac{1 - g}{3} I
```

with ``g = 1`` for a fixed dye and ``g = 0`` for one that turns freely. With ``E_a`` the field of a dye along
the axis ``a``, the image is

```math
I = 3 \sum_{a,b} M_{ab}\, B_{ab}, \qquad B_{ab} = \mathrm{Re}(E_a \cdot E_b^*)
```

The six different ``B_{ab}`` are images of the microscope alone. `DipoleSplinePSF` holds them as spline
tables on one grid. For each emitter they are mixed once, and the mixture is integrated over the pixels as
the table of a [`SplinePSF`](splinepsf.md) is.

## Constructors

```julia
# From a PSF that has the fields of dyes along x, y and z
DipoleSplinePSF(psf::AbstractPSF, x_range, y_range, z_range; order=3)
DipoleSplinePSF(psf::AbstractPSF; lateral_range=2.0, axial_range=1.0, lateral_step=0.05,
                axial_step=nothing, order=3)

# From six stacks [y, x, z, product], in the order xx, yy, zz, xy, xz, yz
DipoleSplinePSF(stacks::AbstractArray{<:Real,4}, x_range, y_range, z_range; order=3)
```

`psf` is a `VectorPSF` made without a dipole, or a `PlanePSF`, `AnalyzerPSF` or `FourPiPSF` over such ones:
those for which `supports_dipoles(psf)` is true. A `ScalarPSF` has no directions, and a table of images
lacks the fields, so neither can be turned into the six tables. The stacks are for a program that holds a
learned pupil: they carry whatever that program puts into its images, a blur included, which acts on all six
alike.

The ranges follow the rules of a `SplinePSF`, those at the coverslip included.

Tables made through an `AnalyzerPSF` hold the light of that polarization alone, about half. Draw each polarization from its own
tables with the photons of the dye. A channel of a [`MultiChannelPSF`](multichannel.md) must hold all the light, so do not put
them into one.

## Emitters with a direction

```julia
using MicroscopePSFs

free = VectorPSF(1.4, 0.6)                      # NA 1.4, 0.6 μm, dyes in water on a coverslip
x_range = y_range = range(-3.0, 3.0, step=0.05)
psf = DipoleSplinePSF(free, x_range, y_range, range(0.0, 0.5, step=0.05))

camera = IdealCamera(40, 40, 0.1)
fixed = DipoleEmitter3D(2.0, 2.0, 0.2, 1000.0, DipoleVector(1.0, 0.0, 1.0))
wobbling = DipoleEmitter3D(1.0, 1.0, 0.2, 1000.0, DipoleVector(0.0, 1.0, 0.0); constraint=0.6)
image = integrate_pixels(psf, camera, [fixed, wobbling])

# An emitter without a direction turns freely, and so does the dye of the PSF at a point
turning = integrate_pixels(psf, camera, Emitter3D(2.0, 2.0, 0.2, 1000.0))
density = psf(0.1, 0.0, 0.2)
```

`integrate_pixels` asks every emitter for its moments with `dipole_moments(emitter)`, which returns
`nothing` for a dye that turns freely, as for every emitter type that has no method of its own. A type of your
own with a direction needs one method:

```julia
MicroscopePSFs.dipole_moments(e::MyEmitter) = DipoleMoments(e.direction; constraint=e.constraint)
```

With `constraint=0` it turns freely, and any PSF draws it. Otherwise a PSF for which `supports_dipoles` is false throws. If a PSF
type of your own draws directions in its own `integrate_pixels!`, give it the method `supports_dipoles(::MyPSF) = true`.

`DipoleMoments(xx, yy, zz, xy, xz, yz)` takes the six moments themselves, for any other motion during the
exposure. The z of a direction is the z of the emitter: from the coverslip into the sample. ``p`` and ``-p`` are
the same dye.

A program that takes only a `SplinePSF` can have one for a single direction, on the same grid:

```julia
one_direction = SplinePSF(psf, DipoleVector(1.0, 0.0, 1.0); constraint=0.9)
```

## The light of a fixed dye

The photons of an emitter count as for a dye that turns freely. A dye along the axis of the objective sends another
share of its light into it than one in the plane of the camera, and its image is that much brighter or darker. For a pupil
without aberrations and a wavelength of 0.6 μm:

| Objective and sample | Depth | Freely turning: light over `photons` | In the plane, over that | 45° | Along the axis |
|:------|:---|:---|:---|:---|:---|
| NA 0.8, water | any | 1 | 1.36 | 0.82 | 0.28 |
| NA 1.2, water | any | 1 | 1.15 | 0.92 | 0.70 |
| NA 1.4, water | 0 | 1 | 0.92 | 1.04 | 1.17 |
| NA 1.4, water | 0.6 μm | 0.71 | 1.01 | 1.00 | 0.99 |
| NA 1.49, water | 0 | 1 | 0.88 | 1.06 | 1.24 |
| NA 1.49, water | 0.6 μm | 0.55 | 1.00 | 1.00 | 1.00 |
| NA 1.4, index 1.518 | any | 1 | 1.13 | 0.93 | 0.73 |

The light in the image is `photons` times the third column times the one of the direction, less what falls outside the
camera or the table. The third column is that of any `VectorPSF` with an NA above the index of the sample, which is normalized
for a dye at the coverslip and collects less from deeper ones, see [Normalization](../conventions.md#Normalization).

- `VectorPSF(nₐ, λ, dipole)` is normalized to its own dipole instead, at the coverslip. The same `DipoleEmitter3D` therefore
  has two brightnesses. From a `DipoleSplinePSF`, or a `VectorPSF` made without a dipole, it is that of
  `VectorPSF(nₐ, λ, dipole)` times the value of its direction in the row for depth 0, whatever its own depth.
- Neither the polarization of the laser nor how strongly it excites a direction is in `photons`. Put them into the photons of
  each emitter.
- Nor is the change of what a dye emits in total close to the glass, which no PSF of this package holds.

## Accuracy, time and memory

- Images of 12 fixed directions were compared with those from the fields, at four places in a pixel and depths a quarter of
  a step apart, for NA 1.2, 1.4 and 1.49 in water, wavelength 0.6 μm, lateral steps of 0.05 μm and pixels of 0.1 μm. The
  largest difference, in percent of the brightest pixel, for tables that start at the coverslip and for ones that start
  0.1 μm above it:

| Axial step | Start | First 1.5 steps | Between | Last 1.5 steps |
|:------|:---|:---|:---|:---|
| 0.05 μm | coverslip | 0.3 | 0.3 | 0.5 |
| 0.1 μm | coverslip | 0.5 | 0.3 | 1.9 |
| 0.05 μm | above it | 0.6 | 0.3 | 0.5 |
| 0.1 μm | above it | 3.0 | 2.2 | 1.9 |

  A spline is least exact near its ends, that of a `SplinePSF` too. Let the z range start at 0, and reach 1.5 steps deeper than
  the emitters.
- An image of a fixed dye takes about twice the time of a `SplinePSF`.
- The tables take the memory of the coefficients of six: 164 MB for 201×201×81 samples, 8 MB for 81×81×21.

A `VectorPSF` made without a dipole draws emitters with a direction too, without tables, more than 200 times slower.

For standard usage patterns, camera integration, and comparison with other PSF types, see the [PSF Overview](overview.md).
