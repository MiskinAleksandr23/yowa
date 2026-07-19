# R-249: exchangeable stars and product slabs do not force the product

## 0. Result and exact boundary

Fix `r>=3`.  There is an axis-exchangeable projective family

```text
eta_d on X^([r]^d),        d=0,1,...,
```

with all of the following properties.

1. Every proper family of complete parallel slabs is a product family of
   copies of `eta_(d-1)`, in every direction.
2. Through every cell, the complete arms in distinct directions are iid
   conditional on the cell, with the rerooted kernel of the common line
   law.
3. All forward and adjoint R-151 zero-face identities hold on the complete
   `L^2` spaces, in every direction and orientation.
4. The laws are invariant under finite permutations of the axes and under
   permutations of the `r` labels on each axis, and have a projective
   limit over countably many axes.
5. The common line law is nonproduct.  Moreover it has a centered unit
   scalar observable whose top correlation is any number of the form
   `a^r`, `0<|a|<1`.  Thus the coefficient can be fixed strictly between
   the product and deterministic scalar endpoints at every depth.

The construction is Haar measure on the hard tensor code
`W^(tensor d)`, with

```text
W={u in F_2^[r]: sum_i u_i=0},
```

and an independent exposed biased sign at each cell.  It is an actual
probability model, not merely a moment table.

This disproves the literal implication

```text
axis exchangeability + projectivity + proper slabs + all stars
 + all R-151 reductions  =>  product.
```

There is an important sharp qualification.  The full cell exposes the
hard `F_2` coordinate, so the full line joining has a deterministic linear
factor.  Projecting to the scalar soft observable gives a full-support
noisy-parity line, but destroys conditional independence of two arms by
an explicit positive amount.  Consequently this note does **not** give a
strictly soft/no-hard-factor completion of the package.  It does show that
the hypotheses listed in the branch, as stated, cannot force the product,
even when the retained scalar coefficient is soft.

The missing origin datum is exactly the R-109 equation saying that
`eta_(d+1)` is the off-diagonal cluster of the diagonal system on
`(X^([r]^d),eta_d)` along the same marked integer row.  For the natural
Bernoulli temporal lift, that cluster is product and differs maximally from
`eta_(d+1)`.

## 1. The finite and infinite arrays

Let

```text
A=F_2,
E=A^[r],
W={u in E: sum_(i in [r])u_i=0}.
```

For `d>=0`, put

```text
V_d=W^(tensor d) subset A^([r]^d),       V_0=A.       (1.1)
```

Choose `K^(d)` Haar-uniform on the finite vector space `V_d`.  Independently
choose signs `(Z_v)_(v in [r]^d)` iid with

```text
P(Z_v=1)=(1+a)/2,        E Z_v=a,       0<|a|<1.     (1.2)
```

The cell variable and its law are

```text
X_v=(K_v,Z_v) in X=A times {+-1},
mu=Haar_A tensor nu_a.                                (1.3)
```

Let `eta_d` be the law of the whole cell array.  The cell space is the same
finite standard probability space at every depth.

After choosing an axis and viewing an array as `r` slabs, there is the
canonical identification

```text
V_d=W tensor V_(d-1)
   ={(k_0,...,k_(r-1)) in V_(d-1)^r:
                                      sum_i k_i=0}.   (1.4)
```

The second equality follows either from a basis of `W`, or from equality
of the two dimensions `(r-1)dim V_(d-1)`.  It holds in every direction
because all tensor factors in (1.1) are the same.

### Lemma 1.1 (proper complete slabs)

For every `d>=1`, every axis, and every proper `J subsetneq [r]`, the slabs
with labels in `J` have law

```text
eta_(d-1)^tensor J.                                  (1.5)
```

#### Proof

Restriction `W->A^J` is onto for every proper `J`: choose one omitted
coordinate to make the total sum zero.  Tensoring with `V_(d-1)` shows
that the restriction in (1.4) is onto `V_(d-1)^J`.  Haar measure pushes
forward to Haar measure, which is the product of the uniform laws on the
factors.  The exposed noise variables in distinct slabs are iid.  This
proves (1.5).  QED.

Restriction to any one coordinate face therefore sends `eta_d` to
`eta_(d-1)`.  These restrictions are consistent.  Kolmogorov extension
gives a law `eta_infty` on cells indexed by

```text
[r]^((N))={v in [r]^N: v_j=0 for all but finitely many j}. (1.6)
```

Every permutation of finitely many axes and every permutation of the
labels in finitely many axes preserves the finite-dimensional laws.  Thus
`eta_infty` is fully axis-exchangeable, not merely spreadable in an
ordered list of axes.

## 2. The exact conditional-iid star

For `v in [r]^d`, let `Star(v)` consist of `v` and all cells which differ
from `v` in exactly one coordinate.

### Lemma 2.1 (star restriction of the tensor code)

The image of

```text
V_d -> A^Star(v)                                      (2.1)
```

is exactly the set of star patterns satisfying the `d` incident-line
equations

```text
sum_(b in [r]) k_(v with v_j replaced by b)=0,
                                      j=1,...,d.      (2.2)
```

There is no further relation on the star.

#### Proof

Permuting labels reduces to `v=0^d`.  Induct on `d`.  Write a member of
`V_d=W tensor V_(d-1)` as `r` old arrays

```text
(q_0,...,q_(r-1)),        sum_b q_b=0.                (2.3)
```

Choose `q_0` extending the prescribed old star.  For
`b=1,...,r-2`, choose `q_b` with its prescribed origin value; evaluation
at one cell is onto on `V_(d-1)`.  Set

```text
q_(r-1)=sum_(b=0)^(r-2) q_b.                         (2.4)
```

Its origin is the prescribed last value exactly when the new incident
line equation holds.  This realizes every pattern satisfying (2.2).
The reverse inclusion is immediate from the definition of `V_d`.  QED.

### Corollary 2.2 (all rerooted conditional-iid stars)

Conditional on `X_v=(k,z)`, the `d` noncentral arms through `v` are iid.
Their common law is the conditional law of the other `r-1` cells of the
base line given that its distinguished cell is `(k,z)`.

#### Proof

Haar measure pushed through (2.1) is uniform on its image.  After the
center hard bit is fixed, the `d` equations in (2.2) involve disjoint
groups of `r-1` remote bits.  Hence those groups are independent and each
is uniform subject to its sum being `k`.  All remote exposed noises are
iid with law `nu_a` and are independent of the center noise.  This is
precisely the rerooted line kernel.  Label symmetry gives every choice of
center role.  QED.

Passing to (1.6), the countably many arms at every cell are conditionally
iid.  Thus the conclusion is not a finite-depth approximation and uses
one fixed value of `a` at all depths.

## 3. The line defect and its fixed soft scalar witness

The common line law `lambda` is simple.  Its hard coordinates are uniform
on `W`, and its noise coordinates are iid `nu_a`.  Every proper marginal
is therefore `mu^J`, while

```text
sum_i K_i=0                                           (3.1)
```

almost surely, so `lambda` is nonproduct.

Define the real centered unit observable

```text
f(k,z)=(-1)^k z.                                      (3.2)
```

Since `k` is fair, `E_mu f=0` and `||f||_2=1`.  On every axis line,

```text
product_(i in [r]) f(K_i,Z_i)
 =(-1)^(sum_i K_i) product_i Z_i
 =product_i Z_i.                                     (3.3)
```

Consequently

```text
int product_i f(x_i) d lambda=a^r,       0<|a^r|<1.  (3.4)
```

The projected sign tuple `(f(X_i))_i` has every proper marginal fair
product.  Fourier inversion therefore gives the full-support soft law

```text
2^(-r)(1+a^r product_i y_i).                         (3.5)
```

Equation (3.4), however, must not be confused with strict softness of the
full cell channel: (3.1) remains exposed in `X`.

## 4. Full forward and adjoint R-151 reductions

We state the conditional-law form, which implies the operator identities
on all of `L^2` because every space here is finite.

Fix an innermost direction at depth `d`, choose slab `0` as target, and
write

```text
Y_i=(K_i,Z_i) in X^([r]^(d-1)),       i in [r].       (4.1)
```

By (1.4), conditional on the remote slabs `Y_1,...,Y_(r-1)`,

```text
K_0=sum_(i=1)^(r-1)K_i,
Z_0 is a fresh iid noise slab.                        (4.2)
```

Let `R` restrict a slab to any transverse coordinate face.  It follows
immediately from (4.2) that the conditional law of `R Y_0` given all the
remote slabs depends only on `(R Y_i)_(i>0)` and is exactly the preceding
level target kernel.  This is the full forward zero-face identity.

Conversely, conditional on `Y_0`, the remote hard tuple is uniform on

```text
{(k_1,...,k_(r-1)) in V_(d-1)^(r-1):
                                  sum_i k_i=K_0},     (4.3)
```

and all remote noises are fresh iid.  The image of (4.3) under coordinatewise
restriction `R` is uniformly the affine set with sum `R K_0`.  Indeed,
given face lifts for the first `r-2` remote slabs, the last slab can be
chosen to make the full sum `K_0`; all fibers of this linear restriction
have the same cardinality.  Therefore the conditional law of
`(R Y_i)_(i>0)` given the entire target depends only on `R Y_0` and is the
preceding-level reverse kernel.  This is the full adjoint identity.

In R-151 notation, for every face pullback `J_d`, these two statements are

```text
C_d J_d=J_d^(tensor (r-1)) C_(d-1),
A_d J_d^(tensor (r-1))=J_d A_(d-1),                  (4.4)
P_d J_d=J_d P_(d-1).                                 (4.5)
```

The proof was independent of the chosen directions and target labels, so
all orientations are included.

## 5. Fresh-axis endpoint sequences: the valid conclusion and the false one

Fix a base axis `q` in the infinite array and its central line
`(X_b)_(b in [r])`.  For every fresh axis `j!=q`, let `B_j^b` be the arm
through `X_b` in direction `j`, with the center deleted.

For a proper `J subsetneq [r]`, the entire arrays in the `q`-slabs indexed
by `J` are independent by Lemma 1.1.  Hence

```text
((X_b,(B_j^b)_(j!=q)))_(b in J)                      (5.1)
```

is a product family.  In particular, two endpoint arm sequences really
can be made independent this way.  Conditional on their endpoints, each
sequence is iid by Corollary 2.2.  Thus de Finetti legitimately gives that
the two directing kernels `kappa_(X_b)` and `kappa_(X_c)` are independent.

This is only the already known two-coordinate marginal of the base line.
It says nothing about all `r` endpoint sequences together.  In the present
model the hard parts obey, for every fixed location in all fresh axes,

```text
sum_(b in [r])K_(b,location)=0.                       (5.2)
```

Thus the last endpoint sequence retains the top secret of the other
`r-1` sequences while every proper subfamily in (5.1) is product.

The common invalid step is to transpose one fresh-axis plane and identify
the missing endpoint sequence with a further member of a proper slab
family.  After transposition, the complete slabs whose product law is
being used have changed.  The two descriptions share individual cells,
but their complete arm sigma-fields are not the same face.  Equation
(5.2) is a pointwise countercheck: every licensed proper-face independence
survives, while the asserted full endpoint independence fails.

An Aldous--Hoover or de Finetti representation does not repair this.  Its
directing variable may live in the full `r`-coalition sector and be
independent of every proper endpoint family.  Here (5.2) is exactly such a
sector.  Exchangeability of the fresh axes only makes its copies
exchangeable; it does not make the full-coalition directing variable
measurable from a proper face.

## 6. Why the scalar projection is not a strict-soft countermodel

Let `F_v=f(X_v)=(-1)^(K_v)Z_v`.  This visible line has the full-support
law (3.5).  Nevertheless its arms are not conditionally independent.

For an arm in direction `j`, put

```text
R_j=product_(b!=v_j)F_(v with v_j replaced by b).    (6.1)
```

Given the hidden hard center `H=(-1)^(K_v)`,

```text
E(R_j|H)=H a^(r-1),                                  (6.2)
```

and distinct arms are independent.  Since

```text
E(H|F_v)=a F_v,                                      (6.3)
```

we obtain, for `j!=k`,

```text
E(R_j|F_v)=a^r F_v,
E(R_j R_k|F_v)=a^(2r-2).                             (6.4)
```

The product of the two conditional means is `a^(2r)`, so the conditional
independence defect is

```text
a^(2r-2)(1-a^2)>0.                                   (6.5)
```

This calculation is also a useful audit of what the full-cell conditioning
in Section 2 accomplishes: exposing `K_v` removes the common posterior
mixture and makes the arms independent.  Hiding it makes the line soft but
loses the star.  No no-hard-factor all-depth completion is claimed here.

More generally, a hidden-state attempt cannot preserve the star merely by
calling the state latent.  If a posterior `pi_x` mixes arm kernels
`q_h`, then two arms have law `int q_h^tensor 2 d pi_x(h)`.  Equality with
the product of the one-arm mixtures implies, by testing `phi tensor phi`,

```text
Var_(pi_x)(int phi dq_h)=0                            (6.6)
```

for every bounded `phi`.  On a countable determining class, `q_h` is
therefore posterior-almost-surely constant.  A latent which genuinely
changes an arm must either be revealed by the center or creates exactly
the dependence seen in (6.5).

## 7. The exact absent same-sequence graph identity

The true R-109 hierarchy contains an automorphism

```text
S_d=T^(times [r]^d)
```

and one marked row `p(m)` such that

```text
eta_(d+1)
 =lim_m Law_(eta_d)((S_d^(p_i(m))Y)_(i in [r])).      (7.1)
```

Nothing in Sections 1--6 constructs (7.1).  The finite spaces supporting
`eta_d` admit no nontrivial mixing invertible automorphism.  More
concretely, take the natural iid temporal lift of the static tower and let
`S_d` be the Bernoulli shift.  Along every separated row, the right side
of (7.1) is

```text
eta_d^tensor r,                                      (7.2)
```

whereas the left side has the hard slab equation

```text
sum_i K_i=0.                                         (7.3)
```

For a fixed cell `u` in a slab, use

```text
F_i(Y_i)=(-1)^(K_i(u)).                               (7.4)
```

Their product has expectation `1` under `eta_(d+1)` and `0` under (7.2).
Using the soft scalar (3.2) instead gives `a^r` versus `0`.  Thus the
dynamic equation is not an unrecorded consequence of the static package;
it fails on an explicit fixed cylinder.

The all-depth conditions in this note therefore leave precisely the
same-sequence off-diagonal provenance, or some new consequence peculiar to
that provenance, as the unresolved input.  Axis Ramsey symmetrization and
fresh-slab de Finetti arguments alone cannot supply it.

