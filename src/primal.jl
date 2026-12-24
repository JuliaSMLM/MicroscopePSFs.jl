# src/primal.jl

# The plain value of a number, for comparisons. ForwardDiff orders two equal numbers by their
# derivatives, so a coordinate exactly on an edge would be inside or outside by the sign of its
# derivative. AD extensions add methods that unwrap their numbers.
_primal(x::Real) = x

# Whether a coordinate lies outside a range that includes both its ends.
_outside(u::Real, lo::Real, hi::Real) = (p = _primal(u); p < lo || p > hi)
