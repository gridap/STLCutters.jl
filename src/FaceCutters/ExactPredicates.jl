#
# Exact geometric predicates with Simulation of Simplicity (SoS).
#
# The background Cartesian mesh is translated by the infinitesimal vector
#     δ = (ε, ε², ε³),   0 < ε ≪ 1,
# which puts it in general position w.r.t. the surface. Every predicate is a polynomial
# in ε; its sign is the sign of the first non-zero coefficient. The ε-free coefficient
# is evaluated exactly (floating point filter + exact rational fallback); the remaining
# coefficients are simple differences/2x2 determinants whose signs are also exact.
#
# All predicates return +1 or -1, never 0.
#

const RBig = Rational{BigInt}
@inline _exact(x::Float64) = RBig(x)

@inline function _sgn(x)
  x > 0 ? 1 : (x < 0 ? -1 : 0)
end

# sign(a*b + c*d) exactly, where a,b,c,d are Float64 differences x1-x2 given as pairs.
# Filtered: error bound for the float evaluation of (a1-a2)*(b1-b2) + (c1-c2)*(d1-d2).
function _sign_ab_plus_cd(a1,a2,b1,b2,c1,c2,d1,d2)
  a, b, c, d = a1-a2, b1-b2, c1-c2, d1-d2
  t1, t2 = a*b, c*d
  det = t1 + t2
  errb = 8*eps(Float64)*(abs(t1) + abs(t2))
  if det > errb
    return 1
  elseif det < -errb
    return -1
  end
  ea = _exact(a1) - _exact(a2); eb = _exact(b1) - _exact(b2)
  ec = _exact(c1) - _exact(c2); ed = _exact(d1) - _exact(d2)
  return _sgn(ea*eb + ec*ed)
end

# Exact sign of the 2D orientation det[q-p, r-p] (in coordinates (i,j)).
function orient2d(p,q,r,i::Int,j::Int)
  # (q_i - p_i)(r_j - p_j) - (q_j - p_j)(r_i - p_i)
  _sign_ab_plus_cd(q[i],p[i],r[j],p[j], p[j],q[j],r[i],p[i])
end

# Exact sign of det[p2-p1, p3-p1, x-p1]  (= N⋅(x - p1), N = (p2-p1)×(p3-p1))
function orient3d(p1,p2,p3,x)
  u = p2 - p1; v = p3 - p1; w = x - p1
  m1 = u[2]*v[3] - u[3]*v[2]
  m2 = u[3]*v[1] - u[1]*v[3]
  m3 = u[1]*v[2] - u[2]*v[1]
  det = w[1]*m1 + w[2]*m2 + w[3]*m3
  perm = abs(w[1])*(abs(u[2]*v[3]) + abs(u[3]*v[2])) +
         abs(w[2])*(abs(u[3]*v[1]) + abs(u[1]*v[3])) +
         abs(w[3])*(abs(u[1]*v[2]) + abs(u[2]*v[1]))
  errb = 16*eps(Float64)*perm
  if det > errb
    return 1
  elseif det < -errb
    return -1
  end
  P1 = map(_exact,Tuple(p1)); P2 = map(_exact,Tuple(p2)); P3 = map(_exact,Tuple(p3)); Xe = map(_exact,Tuple(x))
  U = P2 .- P1; V = P3 .- P1; W = Xe .- P1
  N = (U[2]*V[3]-U[3]*V[2], U[3]*V[1]-U[1]*V[3], U[1]*V[2]-U[2]*V[1])
  return _sgn(W[1]*N[1] + W[2]*N[2] + W[3]*N[3])
end

# Exact sign of the a-th component of the triangle normal N = (p2-p1)×(p3-p1)
function normal_sign(p1,p2,p3,a::Int)
  b, c = mod1(a+1,3), mod1(a+2,3)
  orient2d(p1,p2,p3,b,c)
end

############################################################################################
# SoS predicates.
#
# Background coordinates are perturbed as x_a + δ_a with δ_a = ε^a, i.e. δ_1 ≫ δ_2 ≫ δ_3.
# Auxiliary coordinates (auxiliary lines/planes, see FaceCutter.jl) are perturbed by ε^4, an
# infinitesimal of lower order than any background one: an auxiliary line then crosses the
# infinitesimal loops created by exact degeneracies (whose size is O(ε^3)).
#
# The predicates take `ex`, the perturbation exponents of the three coordinates of the
# background entity involved (plane, line or vertex); default `(1,2,3)`. Each predicate is a
# polynomial in ε whose ε-free coefficient is evaluated exactly; if it vanishes, the sign is
# that of the coefficient of lowest exponent.

const BG_EXPONENTS = (1,2,3)

# Sign of the first non-zero coefficient, ordered by increasing exponent.
function _sos_sign(s0,terms...)
  s0 != 0 && return s0
  for (e,s) in sort!(collect(terms); by=first)
    s != 0 && return s
  end
  return 0
end

"""
    above_plane(xa, c) -> Bool

Is the surface point coordinate `xa` above the perturbed background plane `c + δ_a`?
A tie (`xa == c`) means *below*.
"""
@inline above_plane(xa::Real,c::Real) = xa > c

"""
    crossing_side(p, q, a, c, b, d; ex=(1,2,3)) -> ±1

Sign of `X_b - (d + δ_b)`, where `X = [p,q] ∩ {x_a = c + δ_a}` (the segment must cross
the perturbed plane, i.e. `above_plane(p[a],c) != above_plane(q[a],c)`), with
`δ_k = ε^ex[k]`.
"""
function crossing_side(p,q,a::Int,c::Real,b::Int,d::Real;ex=BG_EXPONENTS)
  @assert a != b
  sa = _sgn(q[a] - p[a]) # exact: q[a] != p[a] since the segment crosses the plane
  @assert sa != 0
  # Numerator: (p_b - d)(q_a - p_a) + (q_b - p_b)(c - p_a) + δ_a (q_b - p_b) - δ_b (q_a - p_a)
  s0 = _sign_ab_plus_cd(p[b],d,q[a],p[a], q[b],p[b],c,p[a])
  s = _sos_sign(s0, (ex[a],_sgn(q[b]-p[b])), (ex[b],-sa))
  return s*sa
end

"""
    line_side(p, q, l, b, c; ex=(1,2,3)) -> ±1

Orientation of the perturbed point `(l_b + δ_b, l_c + δ_c)` w.r.t. the directed segment
`p -> q`, all projected onto the `(b,c)` coordinate plane:
sign( (q_b-p_b)(l_c+δ_c-p_c) - (q_c-p_c)(l_b+δ_b-p_b) ). Antisymmetric in (p,q).
"""
function line_side(p,q,l,b::Int,c::Int;ex=BG_EXPONENTS)
  s0 = _sign_ab_plus_cd(q[b],p[b],l[c],p[c], p[c],q[c],l[b],p[b])
  # Terms: + δ_c (q_b - p_b) - δ_b (q_c - p_c)
  return _sos_sign(s0, (ex[c],_sgn(q[b]-p[b])), (ex[b],-_sgn(q[c]-p[c])))
end

"""
    vertex_side(p1, p2, p3, x; ex=(1,2,3)) -> ±1

Sign of orient3d(p1,p2,p3, x + δ) = N⋅(x + δ - p1), for a (background) vertex `x`.
"""
function vertex_side(p1,p2,p3,x;ex=BG_EXPONENTS)
  s0 = orient3d(p1,p2,p3,x)
  s0 != 0 && return s0
  s = _sos_sign(0, ((ex[a],normal_sign(p1,p2,p3,a)) for a in 1:3)...)
  s == 0 && error("Degenerate triangle")
  return s
end

"""
    line_crossing_coordinate(p1,p2,p3,a,l) -> Float64

Coordinate `X_a` of the intersection of the (unperturbed) line `{x_b = l_b, x_c = l_c}`
(parallel to axis `a`) with the plane of the triangle. Only used to *construct*
coordinates, never to take decisions.
"""
function line_crossing_coordinate(p1,p2,p3,a::Int,l)
  b, c = mod1(a+1,3), mod1(a+2,3)
  N = cross(p2-p1,p3-p1)
  return p1[a] - (N[b]*(l[b]-p1[b]) + N[c]*(l[c]-p1[c]))/N[a]
end

"""
    line_crossing_point(p1,p2,p3,a,l) -> Point

Intersection of the line through `l` parallel to axis `a` with triangle (p1,p2,p3),
constructed as a convex combination of the triangle vertices. The barycentric weights
are the (clamped, non-negative) areas of the projected sub-triangles: the point lies
on the triangle by construction, however ill-conditioned the intersection is.
Only used for construction; the line must pierce the triangle (`line_pierces`).
"""
function line_crossing_point(p1,p2,p3,a::Int,l)
  b, c = mod1(a+1,3), mod1(a+2,3)
  o(p,q) = (q[b]-p[b])*(l[c]-p[c]) - (q[c]-p[c])*(l[b]-p[b])
  w1, w2, w3 = o(p2,p3), o(p3,p1), o(p1,p2)
  s = sign(w1 + w2 + w3)
  w1, w2, w3 = max(s*w1,0.0), max(s*w2,0.0), max(s*w3,0.0)
  W = w1 + w2 + w3
  W > 0 || return (p1 + p2 + p3)/3
  return (w1*p1 + w2*p2 + w3*p3)/W
end

"""
    compare_line_crossings(t1, t2, a, l) -> ±1

Exact comparison of the a-coordinates of the crossings of the perturbed line
`{x_b = l_b + δ_b, x_c = l_c + δ_c}` with the planes of triangles `t1 = (p1,p2,p3)` and
`t2`. Returns sign(X_a(t1) - X_a(t2)). `ex`: perturbation exponents of the line coordinates.

Always evaluated in exact arithmetic (no float filter): it is only needed to order two
crossings on the same background edge, which is rare (≤ a few hundred calls per cut).
"""
compare_line_crossings(t1,t2,a::Int,l;ex=BG_EXPONENTS) = compare_line_crossings(t1,t2,a,perturbed_coordinates(l,ex))

############################################################################################
# General perturbed coordinates.
#
# A perturbed coordinate is x + Σ_{k=1}^{4} d_k ε^k with exact (rational) x and d. Background
# coordinates along axis a are x + ε^a; an auxiliary coordinate of a face normal to axis a is
# β₀ + λ ε^a + ε^4 (see `add_auxiliary_lines!`). Every predicate is affine in the perturbed
# coordinates, hence a polynomial P₀ + Σ_k ε^k P_k whose coefficients are exact linear
# combinations of the d's; its sign is that of the first non-zero coefficient. These methods
# are evaluated in exact arithmetic (no filter); they are used for auxiliary lines and for
# orderings along a line, both rare. The Float64 methods above are their fast
# specialisations for background coordinates (d = unit vector e_a).

struct PerturbedCoordinate
  x :: RBig
  d :: NTuple{4,RBig}
end
PerturbedCoordinate(x::Real,k::Int) = PerturbedCoordinate(RBig(x),ntuple(i -> i == k ? one(RBig) : zero(RBig), 4))

# Sign of x - y
function Base.cmp(x::PerturbedCoordinate,y::PerturbedCoordinate)
  _sos_sign(_sgn(x.x - y.x),((k,_sgn(x.d[k]-y.d[k])) for k in 1:4)...)
end
Base.isless(x::PerturbedCoordinate,y::PerturbedCoordinate) = cmp(x,y) < 0

# Sign of P₀ + Σ_k ε^k P_k
_sos_sign_coeffs(P0,P) = _sos_sign(_sgn(P0),((k,_sgn(P[k])) for k in 1:4)...)
_ex3(p) = map(_exact,Tuple(p))

"""
    crossing_side(p, q, a, c::PerturbedCoordinate, b, d::PerturbedCoordinate) -> ±1

Sign of `X_b - d`, `X = [p,q] ∩ {x_a = c}`, for perturbed coordinates `c`, `d`.
"""
function crossing_side(p,q,a::Int,c::PerturbedCoordinate,b::Int,d::PerturbedCoordinate)
  P, Q = _ex3(p), _ex3(q)
  sa = _sgn(Q[a] - P[a]); @assert sa != 0
  # (X_b - d)(q_a - p_a) = (p_b - d)(q_a - p_a) + (q_b - p_b)(c - p_a)
  P0 = (P[b] - d.x)*(Q[a] - P[a]) + (Q[b] - P[b])*(c.x - P[a])
  Pk = ntuple(k -> (Q[b] - P[b])*c.d[k] - (Q[a] - P[a])*d.d[k], 4)
  return sa*_sos_sign_coeffs(P0,Pk)
end

"""
    line_side(p, q, Lb::PerturbedCoordinate, Lc::PerturbedCoordinate, b, c) -> ±1

Orientation of the perturbed point `(Lb, Lc)` w.r.t. the directed segment `p -> q`
projected onto the `(b,c)` plane.
"""
function line_side(p,q,Lb::PerturbedCoordinate,Lc::PerturbedCoordinate,b::Int,c::Int)
  P, Q = _ex3(p), _ex3(q)
  P0 = (Q[b] - P[b])*(Lc.x - P[c]) - (Q[c] - P[c])*(Lb.x - P[b])
  Pk = ntuple(k -> (Q[b] - P[b])*Lc.d[k] - (Q[c] - P[c])*Lb.d[k], 4)
  return _sos_sign_coeffs(P0,Pk)
end

_normal(P1,P2,P3) = (U = P2 .- P1; V = P3 .- P1;
  (U[2]*V[3]-U[3]*V[2], U[3]*V[1]-U[1]*V[3], U[1]*V[2]-U[2]*V[1]))

"""
    vertex_side(p1, p2, p3, X::NTuple{3,PerturbedCoordinate}) -> ±1

Sign of `N ⋅ (X - p1)`, `N = (p2 - p1) × (p3 - p1)`, for a perturbed point `X`.
"""
function vertex_side(p1,p2,p3,X::NTuple{3,PerturbedCoordinate})
  P1 = _ex3(p1); N = _normal(P1,_ex3(p2),_ex3(p3))
  P0 = sum(N[i]*(X[i].x - P1[i]) for i in 1:3)
  Pk = ntuple(k -> sum(N[i]*X[i].d[k] for i in 1:3), 4)
  s = _sos_sign_coeffs(P0,Pk)
  s == 0 && error("Degenerate triangle")
  return s
end

"""
    compare_line_crossings(t1, t2, a, L::NTuple{3,PerturbedCoordinate}) -> ±1

`sign(X_a(t1) - X_a(t2))` for the line `{x_b = L_b, x_c = L_c}` (perturbed coordinates;
`L_a` is ignored) and the planes of the triangles `t1`, `t2`.
"""
function compare_line_crossings(t1,t2,a::Int,L::NTuple{3,PerturbedCoordinate})
  b, c = mod1(a+1,3), mod1(a+2,3)
  # X_a(t) = p1_a - [N_b (L_b - p1_b) + N_c (L_c - p1_c)] / N_a
  function coeffs(t)
    P1 = _ex3(t[1]); N = _normal(P1,_ex3(t[2]),_ex3(t[3]))
    x0 = P1[a] - (N[b]*(L[b].x - P1[b]) + N[c]*(L[c].x - P1[c]))/N[a]
    return x0, ntuple(k -> -(N[b]*L[b].d[k] + N[c]*L[c].d[k])/N[a], 4)
  end
  (x1,d1), (x2,d2) = coeffs(t1), coeffs(t2)
  s = _sos_sign_coeffs(x1 - x2, d1 .- d2)
  s == 0 && error("Two triangles cross a line at the same point (self-intersecting surface?)")
  return s
end

# Background-coordinate form of the general method (exponents `ex`)
perturbed_coordinates(l,ex) = ntuple(i -> PerturbedCoordinate(l[i],ex[i]), 3)

"""
    crossing_above(P, a, L::NTuple{3,PerturbedCoordinate}, xa::PerturbedCoordinate) -> Bool

Is the crossing of the line `{x_b = L_b, x_c = L_c}` (parallel to axis `a`) with the plane of
triangle `P` above `x_a = xa`? (`N_a ≠ 0` for a pierced triangle.)
"""
function crossing_above(P,a::Int,L::NTuple{3,PerturbedCoordinate},xa::PerturbedCoordinate)
  X = ntuple(i -> i == a ? xa : L[i], 3)
  # N⋅(X - p1) = N_a (xa - X_a(t)) along the line
  return -vertex_side(P...,X)*normal_sign(P...,a) > 0
end

"""
    line_pierces(P, a, L::NTuple{3,PerturbedCoordinate}) -> Bool

Does the perturbed line `{x_b = L_b, x_c = L_c}` (parallel to axis `a`) pierce triangle `P`?
"""
function line_pierces(P,a::Int,L::NTuple{3,PerturbedCoordinate})
  b, c = mod1(a+1,3), mod1(a+2,3)
  s1 = line_side(P[1],P[2],L[b],L[c],b,c)
  s2 = line_side(P[2],P[3],L[b],L[c],b,c)
  s3 = line_side(P[3],P[1],L[b],L[c],b,c)
  return s1 == s2 == s3
end
