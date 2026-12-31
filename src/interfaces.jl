# src/interfaces.jl

"""
    (psf::AbstractPSF)(x, y)

Evaluate normalized PSF intensity at position (x,y) relative to PSF center.

# Arguments
- `x, y`: Position in microns relative to PSF center

# Returns
- Intensity normalized to integrate to 1

# Coordinates
Input coordinates (x,y) are in physical units (microns) relative to PSF center.

# Examples
```julia
psf = AiryPSF(1.4, 0.532)  # NA=1.4, λ=532nm
intensity = psf(0.1, 0.2)  # Evaluate at (0.1μm, 0.2μm)
```
"""
function (psf::AbstractPSF)(x::Real, y::Real)
    error("PSF evaluation not implemented for $(typeof(psf))")
end

"""
    (psf::AbstractPSF)(x, y, z)

Evaluate PSF intensity at 3D position. z is axial distance from focus in microns.
"""
function (psf::AbstractPSF)(x::Real, y::Real, z::Real)
    error("3D PSF evaluation not implemented for $(typeof(psf))")
end

"""
    amplitude(psf::AbstractPSF, x::Real, y::Real)

Evaluate complex field amplitude at position (x,y) relative to PSF center.

# Arguments
- `x, y`: Position in microns relative to PSF center

# Returns
- Complex amplitude normalized such that |amplitude|² gives normalized intensity

# Coordinates
Input coordinates (x,y) are in physical units (microns) relative to PSF center.

# Examples
```julia
psf = AiryPSF(1.4, 0.532)
amp = amplitude(psf, 0.1, 0.2)
intensity = abs2(amp)  # Convert to intensity
```
"""
function amplitude(psf::AbstractPSF, x::Real, y::Real)
    error("Amplitude calculation not implemented for $(typeof(psf))")
end

"""
    amplitude(psf::AbstractPSF, x::Real, y::Real, z::Real)

Evaluate complex field amplitude in 3D. z is axial distance from focus in microns.
"""
function amplitude(psf::AbstractPSF, x::Real, y::Real, z::Real)
    error("3D amplitude calculation not implemented for $(typeof(psf))")
end

"""
    dipole_fields(psf::AbstractPSF, x, y, z)

Return the complex field components for each mutually incoherent dipole.

# Arguments
- `psf`: A PSF with a complex field, such as `ScalarPSF` or `VectorPSF`.
- `x, y, z`: Position relative to focus, in microns.

# Returns
A vector of component vectors: one `[E]` for a scalar field, one `[Ex, Ey]`
for a fixed vector dipole, or three `[Ex, Ey]` vectors in x, y, z dipole order
for a rotating dipole. Intensity is `sum(sum(abs2, E) for E in dipole_fields(...))`.
Intensity-only PSFs, including `SplinePSF`, throw `ArgumentError`: their
square-root amplitude has no phase and cannot enter an interference sum.

# Examples
```julia
psf = ScalarPSF(1.2, 0.68, 1.33)
fields = dipole_fields(psf, 0.1, 0.0, 0.2)
intensity = sum(sum(abs2, E) for E in fields)
```
"""
function dipole_fields(psf::AbstractPSF, x::Real, y::Real, z::Real)
    throw(ArgumentError(
        "$(typeof(psf)) stores intensity or has no complex field; " *
        "use a ScalarPSF or VectorPSF with phase information"))
end

"""
    supports_dipoles(psf::AbstractPSF) -> Bool

Whether `integrate_pixels` can draw an emitter with a direction of its own, see
[`dipole_moments`](@ref), with the image of that direction.

It can for a `VectorPSF` made without a dipole, for a `PlanePSF`, `AnalyzerPSF` or `FourPiPSF` over
such ones, and for a [`DipoleSplinePSF`](@ref). Any other PSF has one image for every dye. Given an
emitter with a direction, a PSF made for one dipole accepts that dipole alone, and one that does not say
which dipole it models throws, or warns for a `DipoleEmitter3D`. A PSF type of your own whose
`integrate_pixels!` draws directions itself needs the method `supports_dipoles(::MyPSF) = true`.

# Examples
```julia
supports_dipoles(VectorPSF(1.4, 0.6))                                # true
supports_dipoles(VectorPSF(1.4, 0.6, DipoleVector(1.0, 0.0, 0.0)))   # false
```
"""
supports_dipoles(::AbstractPSF) = false

# """
#     integrate_pixels(
#         psf::AbstractPSF, 
#         camera::AbstractCamera, 
#         emitter::AbstractEmitter;
#         sampling::Union{Nothing,Integer}=nothing
#     )

# Calculate integrated pixel values for given PSF, camera geometry, and emitter position. 
# This is the main interface for simulating microscope images of point emitters.

# # Arguments
# - `psf`: Point spread function (e.g., AiryPSF, ScalarPSF)
# - `camera`: Camera geometry defining pixel edges in microns
# - `emitter`: Emitter with position and intensity
# - `sampling`: Gauss-Legendre points per pixel axis

# # Returns
# - Array of pixel values with dimensions [y,x] (matrix indexed [row,col])
# - Values are photon counts: the PSF integral times emitter.photons
# - Array indices start at [1,1] for top-left pixel

# # Camera Coordinates
# The camera uses a coordinate system where:
# - (0,0) is at the top-left corner
# - x increases to the right
# - y increases downward
# - All units are in microns

# # Examples
# ```julia
# # Setup microscope components
# camera = IdealCamera(0:0.1:2.0, 0:0.1:2.0)  # 20x20 pixels, 100nm size
# psf = AiryPSF(1.4, 0.532)  # NA=1.4, λ=532nm
# emitter = Emitter2D(1.0, 1.0, 1000.0)  # At (1μm, 1μm) with 1000 photons

# # Generate image
# pixels = integrate_pixels(psf, camera, emitter)
# ```

# See also: [`AbstractPSF`](@ref), [`AbstractCamera`](@ref), [`AbstractEmitter`](@ref)
# """
# function integrate_pixels(
#     psf::AbstractPSF,
#     camera::AbstractCamera,
#     emitter::AbstractEmitter;
#     sampling::Union{Nothing,Integer}=nothing)
#     error("Pixel integration not implemented for $(typeof(psf))")
# end
