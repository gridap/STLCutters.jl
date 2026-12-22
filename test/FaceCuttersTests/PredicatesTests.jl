# Brute-force check of the SoS predicates: inputs on a coarse integer lattice (so that
# exact ties are very frequent) are compared against a 1024-bit evaluation with an
# explicit tiny perturbation δ = (ε, ε², ε³), ε = 1e-30.
module FaceCutterPredicatesTests

using Test, Random, LinearAlgebra
using Gridap: Point, VectorValue
using STLCutters
using STLCutters: above_plane, crossing_side, line_side, vertex_side, compare_line_crossings, perturbed_coordinates, PerturbedCoordinate

setprecision(BigFloat,1024)
const EPS = big"1e-30"
# Perturbation exponents of the three coordinates: background (1,2,3), or with one
# auxiliary coordinate (exponent 4), as used by auxiliary lines.
const EXS = [(1,2,3),(1,4,3),(4,2,3),(1,2,4)]
delta(ex) = map(e -> EPS^e, ex)
bsign(x) = x > 0 ? 1 : (x < 0 ? -1 : 0)
B(p) = map(BigFloat,Tuple(p))

rng = MersenneTwister(1234)
rp() = Point(Float64.(rand(rng,-3:3,3))...)
rp(s) = Point((Float64.(rand(rng,-3:3,3)) ./ s)...)   # non-integer lattice (inexact in binary for s=3)

@testset "crossing_side" begin
  n = 0
  for it in 1:20000
    s = rand(rng,(1,3,10))
    p, q = rp(s), rp(s)
    a = rand(rng,1:3); b = rand(rng,setdiff(1:3,a))
    c = rand(rng,-3:3)/s; d = rand(rng,-3:3)/s
    above_plane(p[a],c) == above_plane(q[a],c) && continue
    n += 1
    ex = rand(rng,EXS); DELTA = delta(ex)
    P, Q = B(p), B(q)
    t = (c + DELTA[a] - P[a])/(Q[a]-P[a])
    Xb = P[b] + t*(Q[b]-P[b])
    @test crossing_side(p,q,a,c,b,d;ex) == bsign(Xb - d - DELTA[b])
    @test crossing_side(q,p,a,c,b,d;ex) == crossing_side(p,q,a,c,b,d;ex)
  end
  @test n > 1000
end

@testset "line_side" begin
  for it in 1:20000
    s = rand(rng,(1,3,10))
    p, q, l = rp(s), rp(s), rp(s)
    p == q && continue
    a = rand(rng,1:3); b, c = mod1(a+1,3), mod1(a+2,3)
    ex = rand(rng,EXS); DELTA = delta(ex)
    P, Q, L = B(p), B(q), B(l)
    Lb, Lc = L[b] + DELTA[b], L[c] + DELTA[c]
    ref = bsign((Q[b]-P[b])*(Lc-P[c]) - (Q[c]-P[c])*(Lb-P[b]))
    @test line_side(p,q,l,b,c;ex) == ref
    @test line_side(q,p,l,b,c;ex) == -ref
  end
end

@testset "vertex_side" begin
  for it in 1:20000
    s = rand(rng,(1,3,10))
    p1,p2,p3,x = rp(s),rp(s),rp(s),rp(s)
    norm(cross(p2-p1,p3-p1)) == 0 && continue
    ex = rand(rng,EXS); DELTA = delta(ex)
    P1,P2,P3,X = B(p1),B(p2),B(p3),B(x)
    Xd = X .+ DELTA
    U = P2 .- P1; V = P3 .- P1; W = Xd .- P1
    N = (U[2]*V[3]-U[3]*V[2], U[3]*V[1]-U[1]*V[3], U[1]*V[2]-U[2]*V[1])
    @test vertex_side(p1,p2,p3,x;ex) == bsign(sum(W .* N))
  end
end

@testset "compare_line_crossings" begin
  for it in 1:5000
    s = rand(rng,(1,3,10))
    t1 = (rp(s),rp(s),rp(s)); t2 = (rp(s),rp(s),rp(s))
    l = rp(s); a = rand(rng,1:3); b, c = mod1(a+1,3), mod1(a+2,3)
    ex = rand(rng,EXS); DELTA = delta(ex)
    n1 = cross(t1[2]-t1[1],t1[3]-t1[1]); n2 = cross(t2[2]-t2[1],t2[3]-t2[1])
    (n1[a] == 0 || n2[a] == 0) && continue
    function X(t)
      P = map(B,t); L = B(l)
      U = P[2] .- P[1]; V = P[3] .- P[1]
      N = (U[2]*V[3]-U[3]*V[2], U[3]*V[1]-U[1]*V[3], U[1]*V[2]-U[2]*V[1])
      P[1][a] - (N[b]*(L[b]+DELTA[b]-P[1][b]) + N[c]*(L[c]+DELTA[c]-P[1][c]))/N[a]
    end
    dX = X(t1)-X(t2)
    abs(dX) < big"1e-200" && continue # coincident crossings (only possible for overlapping triangles)
    ref = bsign(dX)
    @test compare_line_crossings(t1,t2,a,l;ex) == ref
  end
end

# General perturbed coordinates (`PerturbedCoordinate`): x + Σ_k d_k ε^k with random small rational d's
# (including λ ε^a terms of auxiliary coordinates), against the explicit evaluation.
rd() = ntuple(k -> rand(rng,(0,0,1,-1,2)) // rand(rng,(1,2,3)), 4)
function rpc(s)
  x = rand(rng,-3:3)/s
  PerturbedCoordinate(x,rd())
end
val(c::PerturbedCoordinate) = BigFloat(c.x) + sum(BigFloat(c.d[k])*EPS^k for k in 1:4)

@testset "PerturbedCoordinate predicates vs explicit ε" begin
  for it in 1:5000
    s = rand(rng,(1,3,10))
    p, q = rp(s), rp(s)
    a = rand(rng,1:3); b = rand(rng,setdiff(1:3,a))
    c, d = rpc(s), rpc(s)
    if p[a] != q[a]
      P, Q = B(p), B(q)
      t = (val(c) - P[a])/(Q[a]-P[a])
      ref = bsign(P[b] + t*(Q[b]-P[b]) - val(d))
      ref != 0 && @test crossing_side(p,q,a,c,b,d) == ref
    end
    b2, c2 = mod1(a+1,3), mod1(a+2,3)
    Lb, Lc = rpc(s), rpc(s)
    if p != q
      P, Q = B(p), B(q)
      ref = bsign((Q[b2]-P[b2])*(val(Lc)-P[c2]) - (Q[c2]-P[c2])*(val(Lb)-P[b2]))
      ref != 0 && @test line_side(p,q,Lb,Lc,b2,c2) == ref
    end
    p3 = rp(s); X = (rpc(s),rpc(s),rpc(s))
    if norm(cross(q-p,p3-p)) != 0
      P1,P2,P3 = B(p),B(q),B(p3)
      U = P2 .- P1; V = P3 .- P1; W = val.(X) .- P1
      N = (U[2]*V[3]-U[3]*V[2], U[3]*V[1]-U[1]*V[3], U[1]*V[2]-U[2]*V[1])
      ref = bsign(sum(W .* N))
      ref != 0 && @test vertex_side(p,q,p3,X) == ref
    end
    x, y = rpc(s), rpc(s)
    ref = bsign(val(x) - val(y))
    ref != 0 && @test cmp(x,y) == ref
  end
end

@testset "PerturbedCoordinate methods == fast methods on background coordinates" begin
  for it in 1:5000
    s = rand(rng,(1,3,10))
    p, q, l, p3 = rp(s), rp(s), rp(s), rp(s)
    ex = rand(rng,EXS)
    a = rand(rng,1:3); b = rand(rng,setdiff(1:3,a)); c, d = rand(rng,-3:3)/s, rand(rng,-3:3)/s
    above_plane(p[a],c) != above_plane(q[a],c) &&
      @test crossing_side(p,q,a,PerturbedCoordinate(c,ex[a]),b,PerturbedCoordinate(d,ex[b])) == crossing_side(p,q,a,c,b,d;ex)
    b2, c2 = mod1(a+1,3), mod1(a+2,3)
    p != q && @test line_side(p,q,PerturbedCoordinate(l[b2],ex[b2]),PerturbedCoordinate(l[c2],ex[c2]),b2,c2) == line_side(p,q,l,b2,c2;ex)
    norm(cross(q-p,p3-p)) != 0 && @test vertex_side(p,q,p3,perturbed_coordinates(l,ex)) == vertex_side(p,q,p3,l;ex)
  end
end

end # module
