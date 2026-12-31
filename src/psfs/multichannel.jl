# Complex-field wrappers and the multi-channel forward model.

_psf_float(::Abstract3DPSF{T}) where {T} = T
function _psf_float(psf::SplinePSF{T}) where {T}
    isnothing(psf.z_range) && throw(ArgumentError(
        "$(typeof(psf)) has no z axis; use a 3D PSF"))
    return T
end
_psf_float(psf::AbstractPSF) = throw(ArgumentError(
    "$(typeof(psf)) has no z axis; use a 3D PSF"))

"""
    PlanePSF(psf::AbstractPSF; dz::Real)

Create a detection plane focused `dz` microns away.

# Arguments
- `psf`: A 3D PSF, including a 3D `SplinePSF`.
- `dz`: Required emitter-side focus shift in microns.

# Returns
A 3D PSF whose intensity, amplitude, and dipole fields evaluate `psf` at
`z + dz`. This is emitter-side high-NA defocus, which is not the same phase
as moving a camera in low-NA image space. A learned pupil absorbs the difference.

For a `VectorPSF` whose NA exceeds `n_medium`, z is also the depth above the coverslip, which
sets how much light past the critical angle is collected. There `dz` turns the phase of the
waves that travel in the sample and leaves the others at the depth `z`, so that every plane
holds the light of the one emitter it images. A table has one axis for both and is evaluated at
`z + dz`. A plane of a table made from such a `VectorPSF` warns; make the table from the plane
instead, `SplinePSF(PlanePSF(psf; dz), ...)`.

# Examples
```julia
plane = PlanePSF(ScalarPSF(1.2, 0.68, 1.33); dz=0.2)
intensity = plane(0.0, 0.0, 0.1)
```
"""
struct PlanePSF{T, P <: AbstractPSF} <: Abstract3DPSF{T}
    psf::P
    dz::T
    function PlanePSF(psf::P; dz::Real) where {P <: AbstractPSF}
        T = _psf_float(psf)
        isfinite(dz) && isfinite(T(dz)) || throw(ArgumentError(
            "dz must be finite; supply a finite focus shift"))
        !iszero(dz) && _is_table(psf) && isfinite(_coverslip(psf)) && @warn "This table was " *
            "made from a VectorPSF whose NA exceeds n_medium. A shift by dz=$dz μm gives it the " *
            "light of another emitter depth, not only another focus. Make the table from the " *
            "plane instead, SplinePSF(PlanePSF(psf; dz), ...)"
        return new{T,P}(psf, T(dz))
    end
end
# An integer z becomes floating point before the offset, so it cannot narrow or wrap.
(p::PlanePSF)(x::Real, y::Real, z::Real) = _seen_in_plane(_intensity, p, x, y, z)
amplitude(p::PlanePSF, x::Real, y::Real, z::Real) = _seen_in_plane(amplitude, p, x, y, z)
dipole_fields(p::PlanePSF, x::Real, y::Real, z::Real) =
    _seen_in_plane(dipole_fields, p, x, y, z)
_seen_in_plane(f::F, p::PlanePSF, x, y, z) where {F} =
    (z = _float_coordinate(z); _in_plane(f, p, x, y, z, z))

# `f(psf, x, y, z)` for an emitter at depth z, seen in a detection plane where its waves have the
# phase of the depth `focus`. The two differ for a VectorPSF, which has waves whose light depends on
# the depth, and for an analyzer behind one. Any other PSF has one axis, evaluated at `focus`.
_in_plane(f::F, psf::AbstractPSF, x, y, z, focus) where {F} = f(psf, x, y, focus)
_in_plane(f::F, p::PlanePSF, x, y, z, focus) where {F} =
    _in_plane(f, p.psf, x, y, z, focus + p.dz)

# What pixel integration asks of a PSF, read through the wrappers.
_lateral_scale(p::PlanePSF) = _lateral_scale(p.psf)
_is_table(p::PlanePSF) = _is_table(p.psf)
_table_step(p::PlanePSF) = _table_step(p.psf)
_has_exact_pixels(p::PlanePSF, z::Real, mix::Vararg{Real}) = _has_exact_pixels(p.psf, z + p.dz, mix...)
_exact_pixels!(result, p::PlanePSF, edges_x, edges_y, x₀, y₀, z::Real, mix::Vararg{Real,N}) where {N} =
    _exact_pixels!(result, p.psf, edges_x, edges_y, x₀, y₀, z + p.dz, mix...)
_lowest_depth(p::PlanePSF) = _lowest_depth(p.psf)
_check_table_depth(p::PlanePSF, emitter::AbstractEmitter, dz=0) =    # a plane needs a z
    has_z_coordinate(emitter) ? _check_table_depth(p.psf, emitter, dz + p.dz) : nothing
_coverslip_decay(p::PlanePSF) = _coverslip_decay(p.psf)
function _table_source(p::PlanePSF)
    _is_table(p) || return p, Float64(_lowest_depth(p)), -Inf, Inf
    source, depths... = _table_source(p.psf)
    return PlanePSF(source; dz = p.dz), (depths .- p.dz)...
end
_coverslip(p::PlanePSF) = _coverslip(p.psf) - (_is_table(p) ? p.dz : zero(p.dz))
_psf_dipole(p::PlanePSF) = _psf_dipole(p.psf)
supports_dipoles(p::PlanePSF) = supports_dipoles(p.psf)
_plane_light(p::PlanePSF, z) = _plane_light(p.psf, z)

_n_components(::AbstractPSF) = 0
_n_components(::ScalarPSF) = 1
_n_components(::VectorPSF) = 2
_n_components(p::PlanePSF) = _n_components(p.psf)

"""
    AnalyzerPSF(psf::AbstractPSF; component::Integer)

Pass one camera-frame polarization component of a vector field.

# Arguments
- `psf`: `VectorPSF`, or a `PlanePSF`, `FourPiPSF`, or `AnalyzerPSF` over one.
- `component`: Required component: 1 passes `Ex` (H), 2 passes `Ey` (V).

# Returns
A 3D PSF with the rejected component set to zero in every dipole field.
It is not renormalized: H and V intensities sum to the input intensity.
`amplitude` returns `[Ex, Ey]` for one dipole and errors for several dipoles.

# Examples
```julia
psf = VectorPSF(1.2, 0.68)
h = AnalyzerPSF(psf; component=1)
v = AnalyzerPSF(psf; component=2)
intensity = h(0.1, 0.0, 0.0) + v(0.1, 0.0, 0.0)
```
"""
struct AnalyzerPSF{T, P <: AbstractPSF} <: Abstract3DPSF{T}
    psf::P
    component::Int
    function AnalyzerPSF(psf::P; component::Integer) where {P <: AbstractPSF}
        _n_components(psf) == 2 || throw(ArgumentError(
            "An analyzer needs a vector field; use a VectorPSF or a wrapper over one"))
        component in (1, 2) || throw(ArgumentError(
            "component must be 1 (H) or 2 (V); select one of these components"))
        return new{_psf_float(psf),P}(psf, Int(component))
    end
end
_n_components(p::AnalyzerPSF) = _n_components(p.psf)
_lateral_scale(p::AnalyzerPSF) = _lateral_scale(p.psf)
_lowest_depth(p::AnalyzerPSF) = _lowest_depth(p.psf)
_coverslip_decay(p::AnalyzerPSF) = _coverslip_decay(p.psf)
_psf_dipole(p::AnalyzerPSF) = _psf_dipole(p.psf)
supports_dipoles(p::AnalyzerPSF) = supports_dipoles(p.psf)
(p::AnalyzerPSF)(x::Real, y::Real, z::Real) =
    sum(abs2(E[p.component]) for E in dipole_fields(p.psf, x, y, z))
dipole_fields(p::AnalyzerPSF, x::Real, y::Real, z::Real) =
    _in_plane(dipole_fields, p, x, y, z, z)
function _in_plane(::typeof(dipole_fields), p::AnalyzerPSF, x, y, z, focus)
    fields = map(copy, _in_plane(dipole_fields, p.psf, x, y, z, focus))
    for E in fields
        E[3 - p.component] = zero(eltype(E))
    end
    return fields
end

function _single_dipole_field(fields)
    length(fields) == 1 || error(
        "amplitude() not meaningful for multiple dipole orientations; " *
        "use intensity evaluation directly")
    return only(fields)
end
function _single_dipole_amplitude(fields, ::Val{1})
    return only(_single_dipole_field(fields))
end
function _single_dipole_amplitude(fields, ::Val{2})
    return _single_dipole_field(fields)
end
amplitude(p::AnalyzerPSF, x::Real, y::Real, z::Real) =
    _single_dipole_amplitude(dipole_fields(p, x, y, z), Val(_n_components(p)))
_in_plane(::typeof(amplitude), p::Union{VectorPSF,AnalyzerPSF}, x, y, z, focus) =
    _single_dipole_amplitude(_in_plane(dipole_fields, p, x, y, z, focus), Val(2))
_in_plane(::typeof(_intensity), p::Union{VectorPSF,AnalyzerPSF}, x, y, z, focus) =
    sum(sum(abs2, E) for E in _in_plane(dipole_fields, p, x, y, z, focus))

_mirror_signs(::ScalarPSF) = (1,)
function _mirror_signs(p::VectorPSF)
    count = length(p.vector_pupils)
    count == 1 && return (1,)
    count == 3 && return (1, 1, -1)
    throw(ArgumentError(
        "A 4Pi VectorPSF arm has $count pupils; " *
        "use 1 fixed-dipole pupil or 3 rotating-dipole pupils"))
end
_mirror_signs(p::Union{PlanePSF,AnalyzerPSF}) = _mirror_signs(p.psf)
_mirror_signs(p::AbstractPSF) = throw(ArgumentError(
    "A 4Pi arm needs a complex field; " *
    "replace $(typeof(p)) with a ScalarPSF or VectorPSF arm"))
_arm_wavelength(p::Union{ScalarPSF,VectorPSF}) = p.λ
_arm_wavelength(p::Union{PlanePSF,AnalyzerPSF}) = _arm_wavelength(p.psf)
_arm_tolerance(top, bottom) = sqrt(max(eps(_psf_float(top)), eps(_psf_float(bottom))))
_vector_psf(::AbstractPSF) = nothing
_vector_psf(p::VectorPSF) = p
_vector_psf(p::Union{PlanePSF,AnalyzerPSF}) = _vector_psf(p.psf)

function _check_fourpi_vectors(top, bottom)
    a, b = _vector_psf(top), _vector_psf(bottom)
    for v in (a, b)
        isnothing(v) && continue
        v.nₐ <= v.n_medium || throw(ArgumentError(
            "A 4Pi VectorPSF arm has evanescent components that grow " *
            "at negative emitter z; use n_medium ≥ NA"))
    end
    if !isnothing(a) && !isnothing(b) && length(a.vector_pupils) == 1
        pa = [a.dipole.px, a.dipole.py, -a.dipole.pz]
        pb = [b.dipole.px, b.dipole.py, b.dipole.pz]
        # Compare directions within the coarser arm's precision.
        na, nb = norm(pa), norm(pb)
        τ = _arm_tolerance(top, bottom)
        if !(isfinite(na) && isfinite(nb) && na > 0 && nb > 0 &&
             isapprox(pa / na, pb / nb; atol=τ, rtol=τ))
            throw(ArgumentError(
                "Fixed 4Pi dipoles must be mirrored; build the bottom arm with " *
                "DipoleVector(px, py, -pz) from the top dipole"))
        end
    end
end

"""
    FourPiPSF(top::AbstractPSF, bottom::AbstractPSF; phase::Real=0)

Interfere two opposed objectives about a shared focal plane.

# Arguments
- `top, bottom`: Complex-field arms with equal dipole and component counts
  and the same wavelength within relative tolerance `sqrt(eps(T))` of the coarser arm type.
  A fixed bottom dipole must mirror the top: `DipoleVector(px, py, -pz)`.
  Vector arms require `n_medium ≥ NA` to avoid evanescent growth at negative z.
- `phase`: Cavity phase in radians.

# Returns
A 3D PSF evaluating the top at `z` and bottom at `-z`, measured from the shared
focal plane. The images overlap with the same orientation: one arm has one
more mirror than the other, so the camera sees both arms' x and y components
in a common frame. For each dipole, fields combine as
`(Et + cis(phase) * s * Eb) / sqrt(2)`. The mirror signs are `(1, 1, -1)` for
rotating x, y, z dipoles and `(1,)` for fixed mirrored dipoles or scalar arms.
Dipole intensities add incoherently. `amplitude` returns a bare scalar for
scalar arms, `[Ex, Ey]` for one vector dipole, and errors for rotating dipoles.

Arms of unit energy give a channel of unit energy averaged over the fringe.
`p(φ) + p(φ + π) == top(x,y,z) + bottom(x,y,-z)` always holds
(up to rounding). Polarization-dependent cavity
phases use one `AnalyzerPSF(FourPiPSF(top, bottom; phase=φ); component=c)` per channel.

# Examples
```julia
arm = ScalarPSF(1.2, 0.68, 1.33)
p = FourPiPSF(arm, arm; phase=π/2)
intensity = p(0.0, 0.0, 0.1)
```
"""
struct FourPiPSF{T, A <: AbstractPSF, B <: AbstractPSF} <: Abstract3DPSF{T}
    top::A
    bottom::B
    phase::T
    function FourPiPSF(top::A, bottom::B; phase::Real=0) where {
        A <: AbstractPSF,B <: AbstractPSF}
        st, sb = _mirror_signs(top), _mirror_signs(bottom)
        length(st) == length(sb) && _n_components(top) == _n_components(bottom) ||
            throw(ArgumentError(
                "4Pi arms differ in dipole count or component count; " *
                "use two scalar arms, two fixed vector arms, or two rotating vector arms"))
        _check_fourpi_vectors(top, bottom)
        T = promote_type(_psf_float(top), _psf_float(bottom))
        λt, λb = _arm_wavelength(top), _arm_wavelength(bottom)
        isapprox(λt, λb; rtol=_arm_tolerance(top, bottom), atol=zero(T)) ||
            throw(ArgumentError(
                "4Pi arms have different wavelengths λ=$λt and λ=$λb; " *
                "use matching wavelengths for one optical frequency"))
        isfinite(phase) && isfinite(T(phase)) || throw(ArgumentError(
            "phase must be finite; supply a finite cavity phase"))
        return new{T,A,B}(top, bottom, T(phase))
    end
end
_n_components(p::FourPiPSF) = _n_components(p.top)
_lateral_scale(p::FourPiPSF) = min(_lateral_scale(p.top), _lateral_scale(p.bottom))
_psf_dipole(p::FourPiPSF) = _psf_dipole(p.top)
supports_dipoles(p::FourPiPSF) = supports_dipoles(p.top) && supports_dipoles(p.bottom)
# On the axis the two waves run through the sample against each other.
_fringe_period(p::FourPiPSF) = Float64(_arm_wavelength(p.top)) /
    (2 * max(_sample_index(p.top), _sample_index(p.bottom)))
_fringe_period(p::Union{PlanePSF,AnalyzerPSF}) = _fringe_period(p.psf)
_sample_index(::AbstractPSF) = 1.52    # an arm of a type that does not say
_sample_index(p::ScalarPSF) = Float64(p.n)
_sample_index(p::VectorPSF) = Float64(p.n_medium)
_sample_index(p::Union{PlanePSF,AnalyzerPSF}) = _sample_index(p.psf)
function dipole_fields(p::FourPiPSF, x::Real, y::Real, z::Real)
    # An integer z becomes floating point first: negating an unsigned z would wrap.
    z = _float_coordinate(z)
    Et = dipole_fields(p.top, x, y, z)
    Eb = dipole_fields(p.bottom, x, y, -z)
    return _interfere(p, Et, Eb)
end
# The root has the type of the PSF, so that one in single precision stays in it.
_interfere(p::FourPiPSF, Et, Eb) =
    [(a .+ cis(p.phase) .* sign .* b) ./ sqrt(oftype(p.phase, 2)) for (a, b, sign) in
        zip(Et, Eb, _mirror_signs(p.bottom))]
(p::FourPiPSF)(x::Real, y::Real, z::Real) =
    sum(sum(abs2, E) for E in dipole_fields(p, x, y, z))
amplitude(p::FourPiPSF, x::Real, y::Real, z::Real) =
    _single_dipole_amplitude(dipole_fields(p, x, y, z), Val(_n_components(p)))

# --- Evaluation on a grid of points: each wrapper as it is at one point ---

_separates(p::PlanePSF, z::Real) = _separates(p.psf, z)
_separates(::Union{AnalyzerPSF,FourPiPSF}, ::Real) = true
_lateral_limits(p::Union{PlanePSF,AnalyzerPSF}) = _lateral_limits(p.psf)
_lateral_limits(p::FourPiPSF) = map(_lateral_limits(p.top), _lateral_limits(p.bottom)) do a, b
    min(a[1], b[1]), max(a[2], b[2])
end

_separable_grid(f, p::PlanePSF, xs, ys, z::Real) = _is_table(p) ?
    _separable_grid(f, p.psf, xs, ys, _float_coordinate(z) + p.dz) :
    _from_field_grids(f, p, _dipole_field_grids(p, xs, ys, z))
_dipole_field_grids(p::PlanePSF, xs, ys, z::Real) =
    _seen_in_plane(_dipole_field_grids, p, xs, ys, z)
_dipole_field_grids(p::AnalyzerPSF, xs, ys, z::Real) =
    _in_plane(_dipole_field_grids, p, xs, ys, z, z)
function _in_plane(::typeof(_dipole_field_grids), p::AnalyzerPSF, xs, ys, z, focus)
    fields = _in_plane(_dipole_field_grids, p.psf, xs, ys, z, focus)
    for E in fields
        E[:, :, 3 - p.component] .= 0
    end
    return fields
end
function _dipole_field_grids(p::FourPiPSF, xs, ys, z::Real)
    z = _float_coordinate(z)
    Et = _dipole_field_grids(p.top, xs, ys, z)
    Eb = _dipole_field_grids(p.bottom, xs, ys, -z)
    return _interfere(p, Et, Eb)
end

const _FieldPSF = Union{ScalarPSF,VectorPSF,AnalyzerPSF,FourPiPSF}
_separable_grid(f, p::_FieldPSF, xs, ys, z::Real) =
    _from_field_grids(f, p, _dipole_field_grids(p, xs, ys, z))
_from_field_grids(::typeof(_intensity), p, fields) =
    sum(E -> dropdims(sum(abs2, E; dims=3); dims=3), fields)
function _from_field_grids(::typeof(amplitude), p, fields)
    E = _single_dipole_field(fields)
    return _n_components(p) == 1 ? dropdims(E; dims=3) : E
end

_n_dipoles(p::VectorPSF) = length(p.vector_pupils)
_n_dipoles(p::Union{PlanePSF,AnalyzerPSF}) = _n_dipoles(p.psf)
_n_dipoles(p::FourPiPSF) = _n_dipoles(p.top)

function _check_vector_amplitude_integration(psf, support)
    support == Inf || throw(ArgumentError(
        "Vector amplitude integration does not support finite support; " *
        "omit support or use support=Inf"))
    _n_dipoles(psf) > 1 && error(
        "integrate_pixels_amplitude() not meaningful for multiple dipole orientations")
end

"""
    integrate_pixels_amplitude(psf::Union{PlanePSF,AnalyzerPSF,FourPiPSF}, camera, emitter;
                               support=Inf, sampling=nothing, threaded=true)
    integrate_pixels_amplitude(psf::Union{PlanePSF,AnalyzerPSF,FourPiPSF}, camera, emitters;
                               support=Inf, sampling=nothing, threaded=true)

Integrate wrapper field amplitudes while preserving vector polarization components.

# Arguments
- `psf`: A plane, analyzer, or 4Pi PSF with a single coherent dipole.
- `camera`: Camera geometry defining pixel edges in microns.
- `emitter` or `emitters`: One emitter or a vector of emitters, summed coherently.
- `support`: Scalar wrappers retain the generic support options. Vector wrappers
  require `Inf`, as for `VectorPSF` integration without a support keyword.
- `sampling`: Gauss-Legendre points per pixel axis (default: chosen from the PSF and pixel size).
- `threaded`: Used only by a `PlanePSF` over a PSF type of your own; the others compute an
  image on one thread.

# Returns
A complex `[y, x, pol]` array for vector fields, with components `Ex` and `Ey`.
Scalar wrappers retain the generic complex matrix. Several incoherent dipoles
throw the same error as `VectorPSF` amplitude integration.
These are unit-photon fields: emitter photons are ignored. Squaring a
pixel-integrated field is not pixel-integrated intensity; use `integrate_pixels`
for intensity images.

# Examples
```julia
p = PlanePSF(VectorPSF(1.2, 0.68, DipoleVector(1.0, 0.0, 0.0)); dz=0.1)
camera = IdealCamera(4, 4, 0.1)
fields = integrate_pixels_amplitude(p, camera, Emitter3D(0.2, 0.2, 0.0, 1.0))
```
"""
function integrate_pixels_amplitude(
    psf::Union{PlanePSF,AnalyzerPSF,FourPiPSF}, camera::AbstractCamera,
    emitter::AbstractEmitter;
    support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}}=Inf,
    sampling::Union{Nothing,Integer}=nothing, threaded::Bool=true
)
    return integrate_pixels_amplitude(psf, camera.pixel_edges_x, camera.pixel_edges_y,
        emitter; support=support, _given(sampling)..., threaded=threaded)
end

function integrate_pixels_amplitude(
    psf::Union{PlanePSF,AnalyzerPSF,FourPiPSF}, camera::AbstractCamera,
    emitters::Vector{<:AbstractEmitter};
    support::Union{Real,Tuple{<:Real,<:Real,<:Real,<:Real}}=Inf,
    sampling::Union{Nothing,Integer}=nothing, threaded::Bool=true
)
    return integrate_pixels_amplitude(psf, camera.pixel_edges_x, camera.pixel_edges_y,
        emitters; support=support, _given(sampling)..., threaded=threaded)
end

_amplitude_output_dims(p::Union{PlanePSF,AnalyzerPSF,FourPiPSF}) =
    _n_components(p) == 2 ? (2,) : ()
function _check_amplitude_integration(p::Union{PlanePSF,AnalyzerPSF,FourPiPSF}, support)
    _n_components(p) == 2 && _check_vector_amplitude_integration(p, support)
    return nothing
end

_carries_split(::AbstractPSF) = false
_carries_split(::AnalyzerPSF) = true
_carries_split(p::PlanePSF) = _carries_split(p.psf)
_carries_split(p::FourPiPSF) = _carries_split(p.top) || _carries_split(p.bottom)

"""
    MultiChannelPSF(; channels, registration=nothing, transmission=nothing,
                    z_offset=nothing, reference=1)

Construct a collection of complete PSFs with a shared emitter coordinate frame.
This container is deliberately not an `AbstractPSF`; one-channel consumers must
handle its channels explicitly.

# Arguments
- `channels`: Nonempty collection of `AbstractPSF`s, each normalized alone.
- `registration`: One 2×3 matrix `[A t]` per channel, mapping absolute reference
  camera coordinates in microns to channel coordinates: `[xᵢ,yᵢ] = A*[x,y]+t`.
  It maps positions. A channel that is mirrored or turned against the reference sees
  the direction of a dye mirrored or turned with it: apply that reflection or rotation to
  `px` and `py` too, without the magnification or shear that `A` may hold.
  Defaults to identity; absolute coordinates keep registration valid after crops.
- `transmission`: Nonnegative fractions of the emitter's total photons; their
  sum must not exceed one beyond summation rounding. Defaults to equal splitting.
  A 4Pi port uses its fringe-average share: 0.5 for each of two complementary ports.
- `z_offset`: Per-channel emitter z shifts in microns, with the `PlanePSF.dz`
  sign convention. Defaults to zero. It moves the emitter, depth included, and warns for a
  `VectorPSF` whose NA exceeds `n_medium`, or a table made from one: see `PlanePSF`.
- `reference`: Reference channel index (default 1), whose registration and z
  shift must be identity and zero within `sqrt(eps(T))`.

# Returns
A `MultiChannelPSF{T,P}` with channel element type narrowed when homogeneous.
`T` is the promoted float type of supplied numeric arrays, restricted to
`Float32` or `Float64`; integer and rational inputs promote to `Float64`,
as do all-default inputs. All numeric entries must be finite. Each channel integrates
to one alone (4Pi phase channels on average over the fringe); this cannot be
checked by the constructor. Raw `AnalyzerPSF` channels and wrappers carrying
their photon split are refused: tabulate them into a `SplinePSF` scaled to unit
integral and put the split in `transmission`. See [`channel_position`](@ref)
for the forward law.

For 4Pi channels, fitted photons are the fringe-average total. A single 4Pi
channel at transmission 1 can predict up to twice that count at the fringe peak.
If transmissions sum below 1, photons mean photons before those losses.
Learned containers carry axial offsets in `z_offset`; `PlanePSF` is for building
model channels. Apply each offset once, so it is never applied twice.

# Examples
```julia
p = ScalarPSF(1.2, 0.68, 1.33)
mc = MultiChannelPSF(; channels=[p, PlanePSF(p; dz=0.2)])
position = channel_position(mc, 2, 1.0, 1.0, 0.1)
```
"""
struct MultiChannelPSF{T <: AbstractFloat, P <: AbstractPSF}
    channels::Vector{P}
    registration::Vector{Matrix{T}}
    transmission::Vector{T}
    z_offset::Vector{T}
    reference::Int
    function MultiChannelPSF(; channels, registration=nothing, transmission=nothing,
                             z_offset=nothing, reference=1)
        ch = collect(channels)
        N = length(ch)
        N > 0 || throw(ArgumentError("No channels supplied; provide at least one PSF"))
        all(p -> p isa AbstractPSF, ch) || throw(ArgumentError(
            "Every channel must be an AbstractPSF; replace invalid channels with PSFs"))
        any(_carries_split, ch) && throw(ArgumentError(
            "An AnalyzerPSF carries the photon split itself; " *
            "tabulate it into a SplinePSF scaled to unit integral " *
            "and put the split in transmission"))
        for (name, values) in (
            ("registration", registration), ("transmission", transmission),
            ("z_offset", z_offset))
            isnothing(values) || length(values) == N || throw(ArgumentError(
                "$name length must match channels; provide $N entries"))
        end
        registration = isnothing(registration) ? nothing : collect(registration)
        transmission = isnothing(transmission) ? nothing : collect(transmission)
        z_offset = isnothing(z_offset) ? nothing : collect(z_offset)
        if !isnothing(registration)
            all(r -> r isa AbstractMatrix && size(r) == (2, 3), registration) ||
                throw(ArgumentError(
                    "Each registration must be 2×3; supply matrices [A t] in microns"))
        end
        # Defaults do not widen supplied Float32 (or other float) data.
        numeric_type = nothing
        for (values, is_registration) in (
            (registration, true), (transmission, false), (z_offset, false))
            isnothing(values) && continue
            entries = is_registration ? Iterators.flatten(values) : values
            for v in entries
                v isa Real && isfinite(v) || throw(ArgumentError(
                    "Channel numeric values must be finite real numbers; " *
                    "replace non-finite or non-real values"))
                V = v isa Union{Integer,Rational} ? Float64 : typeof(float(v))
                numeric_type = isnothing(numeric_type) ? V : promote_type(numeric_type, V)
            end
        end
        T = isnothing(numeric_type) ? Float64 : numeric_type
        T in (Float32, Float64) || throw(ArgumentError(
            "Channel numeric type $T cannot be saved; pass Float32 or Float64 values"))
        reg = isnothing(registration) ?
              [T[1 0 0; 0 1 0] for _ in 1:N] : [Matrix{T}(r) for r in registration]
        tr = isnothing(transmission) ? fill(one(T) / N, N) : Vector{T}(transmission)
        dz = isnothing(z_offset) ? zeros(T, N) : Vector{T}(z_offset)
        all(r -> all(isfinite, r), reg) && all(isfinite, tr) && all(isfinite, dz) ||
            throw(ArgumentError(
                "Channel numeric values must remain finite after conversion; " *
                "use representable finite values"))
        all(t -> t >= 0, tr) || throw(ArgumentError(
            "transmission must be nonnegative; supply photon fractions ≥ 0"))
        τ = sqrt(eps(T))
        sum(tr) <= one(T) + 8N * eps(T) || throw(ArgumentError(
            "transmission sums to more than one; supply fractions of one total " *
            "photon budget, and normalize analyzer channels alone"))
        reference isa Integer && 1 <= reference <= N || throw(ArgumentError(
            "reference must be a channel index in 1:$N; select an existing channel"))
        all(abs.(reg[reference] .- T[1 0 0; 0 1 0]) .<= τ) && abs(dz[reference]) <= τ ||
            throw(ArgumentError(
                "The reference channel must have identity registration and zero " *
                "z_offset; express all transforms relative to it"))
        for i in 1:N
            abs(dz[i]) > τ && isfinite(_coverslip(ch[i])) && @warn "In channel $i, " *
                "z_offset=$(dz[i]) μm moves the emitter to another depth above the coverslip, not only " *
                "out of focus, and the light past the critical angle is wrong. Leave its z_offset " *
                "at 0 and use PlanePSF(psf; dz), or a table made from it, as the channel"
        end
        P = reduce(typejoin, typeof.(ch))
        return new{T,P}(Vector{P}(ch), reg, tr, dz, Int(reference))
    end
end

"""
    channel_position(mc::MultiChannelPSF, i, x, y, z) -> (xᵢ, yᵢ, zᵢ)

Map an emitter from the reference camera frame into channel `i`.

# Arguments
- `mc`: Multi-channel PSF container.
- `i`: Channel index.
- `x, y, z`: Reference-frame emitter position in microns, using absolute camera
  coordinates as in `SMLMData` pixel edges (not pixel indices).

# Returns
`(xᵢ, yᵢ, zᵢ)` with `[xᵢ,yᵢ] = A*[x,y]+t` from `registration[i]` and
`zᵢ = z + z_offset[i]`. The defining forward law is

    expected image i = N * mc.transmission[i] *
        integrate_pixels(mc.channels[i], camera_i, emitter at channel_position)

where `N` is the emitter's total photons and the integrated emitter has unit
photons. Each channel must integrate to one alone, with 4Pi phase channels
normalized on average over the fringe. The constructor cannot check arbitrary
channel normalization; it refuses raw `AnalyzerPSF` channels and wrappers carrying
their photon split. Tabulate these into a `SplinePSF` scaled to unit integral
and put the split in `transmission`.

For a 4Pi port, transmission is its fringe-average share, 0.5 for each of two
complementary ports. Fitted photons are the fringe-average total; a single 4Pi
channel at transmission 1 predicts up to twice that count at the fringe peak.
When transmissions sum below 1, photons mean photons before those losses.
Learned containers carry axial offsets in `z_offset`. Use `PlanePSF` for building
model channels, and never apply the same offset twice.

# Examples
```julia
p = ScalarPSF(1.2, 0.68, 1.33)
mc = MultiChannelPSF(; channels=[p, p], z_offset=[0.0, 0.2])
channel_position(mc, 2, 1.0, 2.0, 0.1)  # (1.0, 2.0, 0.3), up to rounding
```
"""
function channel_position(mc::MultiChannelPSF, i::Integer, x::Real, y::Real, z::Real)
    1 <= i <= length(mc.channels) || throw(ArgumentError(
        "Channel index must be in 1:$(length(mc.channels)); select an existing channel"))
    r = mc.registration[i]
    x, y, z = _float_coordinate(x), _float_coordinate(y), _float_coordinate(z)
    return (r[1,1] * x + r[1,2] * y + r[1,3],
            r[2,1] * x + r[2,2] * y + r[2,3], z + mc.z_offset[i])
end

Base.show(io::IO, p::PlanePSF) = print(io, "PlanePSF(", p.psf, "; dz=", p.dz, ")")
Base.show(io::IO, p::AnalyzerPSF) =
    print(io, "AnalyzerPSF(", p.psf, "; component=", p.component, ")")
Base.show(io::IO, p::FourPiPSF) =
    print(io, "FourPiPSF(", p.top, ", ", p.bottom, "; phase=", p.phase, ")")
Base.show(io::IO, mc::MultiChannelPSF) =
    print(io, "MultiChannelPSF(", length(mc.channels),
          " channels; reference=", mc.reference, ")")
