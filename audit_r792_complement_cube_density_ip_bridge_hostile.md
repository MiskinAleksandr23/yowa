# Hostile audit of R-792: complement-cube density versus finite unions

## 0. Verdict

**PASS after one wording precision repair in the frozen primary, with one
harmless normalization note.**

The phase-density estimate is correct, the odd-parity obstruction is exact,
and the four-point period-two construction simultaneously realizes a WAP
cross coefficient, a PSD leaf Gram kernel and a positive centered-square
packet.  The primary also keeps the decisive scope firewall: this compact
model is not mixing, uses `Q=I`, and is not the fixed same-`T`, full-top
graph-origin channel.  It therefore refutes only the proposed soft
density/WAP/PSD implication.  It is neither a counterexample to multiple
mixing nor a proof of it.

The audit raised two precision points.

1. A triangular family of level colorings always has a subsequence which
   stabilizes pointwise on every fixed member of `FIN`.  What levelwise
   density fails to provide is a **density-preserving** coherent coloring,
   or even a nonempty pointwise limit.  The drifting half-cubes have empty
   pointwise limit.  The frozen primary now states this distinction
   explicitly and also records that its physical row map is not additive.
2. With `0<epsilon<1`, the centered-square construction gives
   `S(q)=epsilon Y`, not literally `Y`.  This is harmless: all phase
   thresholds and marked averages scale by `epsilon`, the Gram kernel
   scales by `epsilon^2`, and one may recover the displayed marked scalar
   by replacing `m` with `m/epsilon`.  No implication under audit is
   sensitive to this fixed nonzero normalization.

The frozen primary checker also corrected two initially malformed forbidden
scope strings.  The independent checker below expands their mathematical
coverage and pins the final primary report, checker and manifest without
editing them.

---

## 1. The density bound

Let

```text
a_d=E_F z_d(F),       |z_d(F)|<=B,       |a_d|>=delta>0.
```

Choose `omega_d` with

```text
Re(conjugate(omega_d)a_d)=|a_d|.
```

After a subsequence, `omega_d -> omega`.  Since `|a_d|<=B`,

```text
Re(conjugate(omega)a_d)
 >= |a_d|-B|omega-omega_d|
 >= delta/2                                             (1.1)
```

on a tail.  Put `X_d(F)=Re(conjugate(omega)z_d(F))` and

```text
p_d=P(X_d(F)>=delta/4).
```

Then `-B<=X_d<=B`, while outside the selected sector
`X_d<delta/4`.  Hence

```text
delta/2
 <= E X_d
 <= p_d B+(1-p_d)delta/4,

p_d >= (delta/4)/(B-delta/4)
     = delta/(4B-delta)
     >= delta/(4B).                                  (1.2)
```

There is no hidden sign assumption: `delta<=B` follows from the hypotheses,
so the denominator is positive.  The primary states the slightly weaker
last bound and its phase choice is global at each depth, not leafwise.

This argument yields only a threshold and a positive fraction of each
retained cube.  It contains no union-closure statement.

---

## 2. Triangular coherence and the parity firewall

For

```text
D_n={F subset {0,...,n-1}:n-1 in F},
```

the density is exactly `1/2`.  Every two elements of `D_n` meet in `n-1`,
so no two can serve as disjoint finite-unions generators.  For every fixed
finite `F`, membership in `D_n` occurs at most at
`n=1+max(F)` and is false thereafter.  Thus diagonal compactness does
produce a coherent pointwise limit, but that limit is empty and retains
none of the level density.  This is the exact triangular quantifier gap.

The stronger coherent example is

```text
A_odd={empty != F subset N: |F| is odd}.             (2.1)
```

It has density `1/2` in every positive-dimensional Boolean cube.  If
`F<G` and both lie in `A_odd`, then `F union G` has even cardinality.
Consequently `A_odd` contains no two-generator unbased finite-unions set,
and therefore no IP set.

At the same time, let `F_0` be odd and let the pairwise disjoint variable
blocks `E_1,...,E_k` all be even.  Every point of

```text
F_0 union union_(i in I) E_i,       I subset {1,...,k},          (2.2)
```

is odd.  Hence affine cubes of arbitrary finite rank do not remove the
base/coset obstruction.  This proves exactly the negative arrow needed by
R-792.

The invocation of R-236 is also correctly conditional.  Only after one has
a licensed fixed mixing correlation `c`, an additive row map and a
root-proper sequence may one color its finite-sums hull.  Hindman supplies
a homogeneous block subsystem but does not prescribe its color.  A bad
color would place a root-proper IP set inside a fixed modulus level set,
which R-236 forbids; therefore the licensed homogeneous subsystem is good.
Nothing here spatializes the triangular R-792 leaves into such a fixed
correlation.

The frozen primary's extension to one fixed physical translate `b` is
valid.  If `p` is the idempotent supported on a hypothetical bad IP family,
write `lambda=R_p Delta`.  Commutativity and `p+p=p` give

```text
R_b R_p Delta
 =R_b R_(p+p) Delta
 =R_b R_p lambda
 =R_b(product)
 =product.                                                (2.3)
```

Thus one fixed translate cannot preserve badness.  This does not cover the
depth-dependent midpoint translates `b_d` of the literal complement cube;
that moving-root replacement remains open.

---

## 3. The compact WAP/PSD/centered-square stress

Let `s,t` be orthonormal real vectors and define

```text
pi(a,b)s=s,          pi(a,b)t=(-1)^a t,
y_0=(s-t)/2,         m=s+t.                         (3.1)
```

For ternary subset sums `x_F`, parity gives

```text
Y_n(F)=pi(x_F,C_n^+-x_F)y_0
      =(s-(-1)^|F|t)/2,

<m,Y_n(F)>=(1-(-1)^|F|)/2=1_(|F| odd).             (3.2)
```

The average of the two parity leaves is `s/2`, so the fixed mark sees
`1/2` at every depth.

The scalar coefficient

```text
c(a,b)=<m,pi(a,b)y_0>=(1-(-1)^a)/2                 (3.3)
```

has a two-element translation orbit.  It is therefore a
finite-dimensional unitary coefficient, hence Fourier--Stieltjes and WAP.
It is not positive definite: `c(0,0)=0` and `c(1,0)=1`, impossible for a
nonzero positive-definite function.  The primary explicitly makes this
distinction.

For any finite leaf list, the Gram form is

```text
sum_(i,j) conjugate(alpha_i)alpha_j <Y_i,Y_j>
 = |sum_i alpha_i|^2/4
   +|sum_i alpha_i(-1)^|F_i||^2/4
 >=0.                                                   (3.4)
```

Thus the leaf kernel is genuinely Hermitian PSD; it is not being used to
claim that (3.3) is a Toeplitz positive-definite scalar.

On the four equiprobable sign points `(s,t) in {+-1}^2`, the same formulas
are Koopman formulas.  Each `Y_n(F)` is centered and takes values in
`{-1,0,1}`.  For fixed `0<epsilon<1`,

```text
q_n(F)=sqrt(1+epsilon Y_n(F))
```

is real, bounded and strictly positive under the square.  Since
`E Y_n(F)=0`,

```text
q_n(F)^2-E q_n(F)^2=epsilon Y_n(F).                (3.5)
```

Moreover `q_n(F)=pi(r_n(F))q_0`, because Koopman translations commute with
pointwise functional calculus.  Thus the WAP coefficient, Gram positivity
and centered-square realization are simultaneous rather than three
unrelated examples.

---

## 4. What the endpoint arithmetic does and does not license

For `F subset {0,...,n-1}` put

```text
x_F=sum_(j in F)3^j,
C_n^+=sum_(j=0)^n3^j.
```

Then

```text
C_n^+-x_F >=3^n,
C_n^+-2x_F >=(3^n+1)/2.                         (4.1)
```

Only `x_F` can stay bounded, and for fixed `L` there are only `O_L(1)`
such ternary subsets.  Hence the fraction of odd leaves whose three roots
`0,x_F,C_n^+-x_F` are not `L`-separated is `O_L(2^-n)`.

This is a **single-row root ledger**.  It does not turn the stress into the
full two-leaf/eight-slot graph compiler and does not repair the following
binding defects:

* `s` is a nonconstant mean-zero invariant vector;
* `t` is period two;
* `pi(0,b)=I`, so an entire group direction is invisible;
* the source action is therefore not mixing;
* `Q=I` is the diagonal channel;
* no fixed R-789/R-786 full-top payload, replicas, readers and graph-cluster
  chronology are realized.

In particular

```text
<s,pi(a,b)s>=1
```

along every escaping sequence.  The persistent barycenter in this model is
exactly the compact invariant component which the missing graph-origin
transfer would have to exclude.  The primary's caveat is therefore not
cosmetic; it is what prevents the example from being a dynamical
counterexample.

---

## 5. Checker audit and final ledger

The primary checker correctly exercises one exact density grid, drifting
half-cubes, odd parity, ternary endpoint margins, the four-point square and
real Gram forms.  Its finite-orbit WAP comment is mathematically valid but
only lightly tested.  The independent checker adds:

* the symbolic sharp density constant over several rational parameters;
* complex Hermitian Gram tests and the explicit non-PD scalar minor;
* the exact two-element group-translation orbit;
* multiple centered-square scales and the Koopman orbit identity;
* explicit nonmixing/invariant-direction checks;
* independent live scope markers for every graph-origin and theorem claim.

The frozen logical ledger is:

```text
persistent bounded cube average
 -> one fixed-phase sector with density >=delta/(4B);       VERIFIED

level density
 -> density-preserving coherent coloring of FIN;            FALSE

coherent positive density
 -> unbased bad two-generator finite-unions pattern;         FALSE
                                                        odd parity

WAP cross coefficient + PSD leaf Gram + centered square
 -> bad IP subsystem;                                        FALSE
                                                        compact stress

compact stress
 -> mixing, pairwise-separated graph-origin top channel;     FALSE

actual graph-origin phase sector
 -> off-diagonal idempotent membership;                       OPEN

proof or counterexample to universal multiple mixing;        NOT CLAIMED
```

No primary file was modified by this audit.
