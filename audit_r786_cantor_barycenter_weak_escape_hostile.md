# Hostile audit of R-786: Cantor barycenter and weak escape

## 0. Verdict

**PASS after two precision repairs.**

The midpoint reroot, almost-sure four-time separation, weak-law barycenter,
simplex common-secret firewall, fixed-data Bernoulli orthogonal catalogue,
finite-rank characterization of norm tightness, sweeping estimate and
private-phase centered-square firewall are correct at their stated scope.

The audit found and repaired two statements in the primary.

1. From

   ```text
   |<m,b_d>|>=delta
   ```

   and weak subsequential convergence one gets

   ```text
   |<m,b>|>=delta,
   ```

   not equality with the originally chosen lower bound.  Formula (2.3) now
   has the correct inequality.
2. The zero child in (3.8) retains the first endpoint while changing the
   second; the one child changes both.  The verdict now says that each child
   changes the complete endpoint pair and that the two branches collectively
   move both slots.  It no longer suggests that each child separately moves
   both endpoint coordinates.

Neither repair changes the open gate or the negative scope.  R-786 proves no
multiple-mixing theorem and constructs no cofinal graph-origin
counterexample.

---

## 1. Midpoint reroot and the four physical times

For

```text
x_d=sum_(j<d-1)omega_j3^j,
k_d=M_d-x_d,
2M_d+epsilon_d=C_d,                                (1.1)
```

the two midpoint exponents satisfy exactly

```text
M_d-k_d=x_d,
M_d+k_d+epsilon_d=C_d-x_d.                         (1.2)
```

Covariance `QU^n=V^nQ` and equivariance of
`S(q)=|q|^2-int|q|^2` therefore give

```text
V^(M_d)Phi_(k_d)^(epsilon_d)(xi)
 =S(Q Delta^*(U^(x_d) tensor U^(C_d-x_d))xi).      (1.3)
```

The fixed-mark identity is also exact:

```text
<V^(-M_d)m,H_d>=<m,V^(M_d)H_d>.                    (1.4)
```

For two independent paths, their largest differing digit tends to infinity
almost surely.  If it is `J`, balanced ternary domination gives

```text
|x_d(omega)-x_d(eta)|>=(3^J+1)/2.                 (1.5)
```

The two within-leaf gaps and the two crossed start/end gaps obey the uniform
bound

```text
C_d-2x_d >=(3^(d-1)+1)/2,
C_d-x_d(omega)-x_d(eta)>=(3^(d-1)+1)/2.            (1.6)
```

Together with (1.5), these are all six pairwise differences among the four
times.  Hence R-786's almost-sure separation statement is complete, not just
a same-role separation statement.

---

## 2. Weak laws and the barycenter

A closed bounded ball in a separable Hilbert space is compact metrizable in
the weak topology.  The leaf laws therefore have weak-probability
subsequential limits.  On that weak ball every coordinate

```text
z -> <z,h>
```

is bounded and continuous.  Thus weak convergence of the laws and weak
convergence of their barycenters give

```text
int<z,h>dmu(z)=<b,h>.                               (2.1)
```

The corrected inequality `|<m,b>|>=delta` proves only that the weak
barycenter is nonzero.  It gives neither convergence of norms nor norm
tightness.  This distinction is essential because the norm and the scalar
product of two independently sampled leaves are not weakly continuous.

The finite-depth identity

```text
||b_d||^2=E_(omega,eta)<Y_d(omega),Y_d(eta)>        (2.2)
```

is valid.  Almost-sure decay of the two-leaf inner product would close the
branch by bounded convergence.  Endpoint separation alone does not prove
that decay: the inner product is the covariance of two complete conditional
squares.  Relative spatialization retains four conditional replicas and all
eight elementary endpoint slots.  Rerooting changes the anchor chart but
does not delete a complete leaf packet, so the term remains full top.

---

## 3. The separable simplex firewall

At level `d`, a regular simplex of `N_d` vertices in dimension `N_d-1` has
Gram table

```text
<z_s,z_t>=r^2                         (s=t),
<z_s,z_t>=-r^2/(N_d-1)                (s!=t),
sum_s z_s=0.                                         (3.1)
```

Putting successive simplexes in mutually orthogonal finite-dimensional
blocks and adding one common vector `ay_0` gives exact barycenter `ay_0`.
Every path's block component converges weakly to zero because the norm of a
fixed vector's projection onto the new block tends to zero.  Distinct paths
eventually have different prefixes, and hence

```text
<X_d(omega),X_d(eta)>
 =|a|^2-r^2/(N_d-1) ->|a|^2.                       (3.2)
```

The construction is contained in one separable Hilbert direct sum and is
not norm tight.  It correctly refutes the proposed inference

```text
Cantor branching + common weak barycenter
 -> uncountably many orthogonal limit vectors.                    (3.3)
```

It is explicitly not a graph-origin response model.

The child ledger was rechecked.  At depth `d+1`, the zero child has endpoints

```text
(x,C_d+3^d-x),                                     (3.4)
```

while the one child has

```text
(x+3^(d-1),C_d+2*3^(d-1)-x).                      (3.5)
```

Neither complete pair equals the parent `(x,C_d-x)`, but (3.4) retains its
first endpoint.  No leafwise martingale identity follows.

---

## 4. Fixed Bernoulli data and norm tightness

For the three-valued Bernoulli variable used in R-786,

```text
EX=0,       EX^2=1,       EX^4=2.                  (4.1)
```

With independent lanes and

```text
Y_(d,x)=X_x^2 Z_(C_d-x)^2-1,                       (4.2)
```

one gets exactly

```text
E Y_(d,x)=0,
||Y_(d,x)||_2^2=2*2-2+1=3.                        (4.3)
```

Distinct complement starts use distinct coordinates in each lane, so their
inner product is zero.  The leaf Gram matrix is `3I`, and the barycenter
norm is `3/N_d`.  This verifies both sides of the scope statement: fixed
bounded observables can destroy norm tightness, but this particular
barycenter tends to zero.

The Bessel/net argument proving maximal failure of norm tightness is valid.
For uniformly norm-bounded laws, the equivalence with finite-dimensional
tail estimates is also correct.  Strong tightness gives a uniform finite-rank
approximation after discarding small mass; conversely, nested projections
with expected squared tails at most `2^(-4j)` and Markov's inequality produce
compact sets with arbitrarily large mass.  One fixed finite-dimensional
tube would not be enough, and the primary does not claim otherwise.

The example uses `Q=I`, the diagonal channel.  It is not promoted to a
pairwise-separated graph-cluster stress.

---

## 5. Sweeping and private phases

For a fixed centered `h` and any `N` distinct integers, the number of ordered
pairs with difference at most `L` is at most `(2L+1)N`.  Mixing controls all
remaining fixed-vector correlations uniformly once `L` is fixed.  This
proves the stated arbitrary-set average decay and its norm-precompact finite
net extension.

The conclusion does not apply to locked moving tests.  The private-phase
construction is algebraically correct.  Independent centered Steinhaus
phases make the amplitudes

```text
q_(d,k)=p_(d,k)sqrt(1+alpha V^(k-M_d)m)             (5.1)
```

globally orthonormal, while

```text
S(q_(d,k))=alpha V^(k-M_d)m,
V^(-k)S(q_(d,k))=alpha V^(-M_d)m.                  (5.2)
```

Squaring deletes the private phases and leaves marked pairing `alpha`.
Because each `(d,k)` is assigned its own phase lane, the catalogue is not
the response of one fixed finite-projective antidiagonal payload.  It is a
square/Bessel implication stress only.

---

## 6. Final scope ledger

```text
midpoint reroot and fixed mark;                              VERIFIED
all six four-time gaps escape for two independent paths;    VERIFIED
persistent scalar -> nonzero weak barycenter;                VERIFIED
weak law -> norm-tight law;                                  FALSE
Cantor divergence -> orthogonal path limits;                 FALSE
fixed Bernoulli data -> norm-tight leaf catalogue;            FALSE
finite-dimensional tail characterization;                   VERIFIED
fixed-vector arbitrary-set sweeping;                         VERIFIED
private orthonormal amplitudes -> square decay;               FALSE
two-leaf conditional square -> automatic proper face;         FALSE
cofinal graph-origin common-secret release;                    OPEN.
```

The primary's exact remaining target
`G_Cantor-full-top-graph-secret-release` is correctly scoped as sufficient
and open.  The finite and abstract firewalls do not prove that this route is
necessary or exhaustive.  No proof or counterexample to universal multiple
mixing is obtained.
