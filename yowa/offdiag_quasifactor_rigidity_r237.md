# R-237: cyclic off-diagonal quasifactors and the separated-replica theorem

## 0. Scope and outcome

Let `T` be an invertible mixing automorphism and suppose, after passing to
a subsequence on a countable determining algebra, that

```text
Delta_m=(id,T^(a_m),T^(b_m))_*mu -> eta,                 (0.1)
min(|a_m|,|b_m|,|a_m-b_m|) -> infinity.                 (0.2)
```

Disintegrate over the first coordinate,

```text
eta(dx,dy,dz)=mu(dx) eta_x(dy,dz).                       (0.3)
```

This note isolates what is forced by the **cyclic graph origin**, as
opposed to what is true for an arbitrary equivariant map from `x` to a
coupling.  The conclusions are as follows.

1. The familiar barycenter, equivariance, Markov-intertwiner, spectral,
   entropy, and product-plus-singular conclusions use only the limiting
   joining.  They do not use (0.1).  In particular, every nonproduct
   kernel has a canonical form

   ```text
   eta_x=c mu^2+(1-c)zeta_x,                             (0.4)
   ```

   where the residual fibers are singular to `mu^2` and mutually singular
   for two typical anchors.  A nonconstant kernel therefore defines a
   mixing quasifactor with a nonseparable Hellinger realization; it does
   not define a compact or nonmixing factor.
2. There is a precise new cyclic-origin consequence.  For every finite
   `q`, the conditionally independent `q`-replica law

   ```text
   eta^[q](dx,dw_1,...,dw_q)
     =mu(dx) product_(j=1)^q eta_x(dw_j),  w_j=(y_j,z_j), (0.5)
   ```

   is itself an ordinary off-diagonal cluster joining of `T` along one
   sequence of `2q+1` **pairwise separated** integer times.  This follows
   from nested use of (0.1), followed by a countable diagonalization; no
   limits are exchanged.  Consequently every nontrivial response
   quasifactor can be decoded, to arbitrary accuracy, by one fixed finite
   statistic on a sufficiently large separated cloud of remote orbit
   sites.
3. The preceding decoder raises arity from `3` to `2q+1`.  It supplies no
   role-local or two-point observable.  Turning it into one would require
   identifying two noncongruent moving role blocks or interchanging the
   graph-stage and replica limits.  The exact anchor-loss calculation is
   recorded below.
4. Singular fibers do not imply deterministic or Latin fibers.  The
   process-level soft noisy-parity joining has `c=0`, pairwise singular
   conditional laws, a mixing quasifactor, and no deterministic division.
   Its hard XOR endpoint and every soft parameter are nevertheless not
   cyclic off-diagonal limits of the Bernoulli shift: disjoint cylinders
   make every separated cluster product.  Thus the example tests all
   abstract kernel inferences while failing exactly the cyclic tag.
5. The strongest additional all-depth tag is the same-sequence recursive
   sum-grid identity and its zero-face cochannel reductions.  Neither the
   XOR nor the soft Bernoulli joining satisfies that identity.  No
   one-level barycenter, absolute-continuity, quasifactor-entropy, or
   compactness argument recovers it.

All times are signed.  No ordering of `0,a_m,b_m` is used.

## 1. The complete one-level conditional-coupling ledger

Twofold mixing and (0.2) give all three pair marginals:

```text
eta_(x,y)=eta_(x,z)=eta_(y,z)=mu^2.                    (1.1)
```

It follows by disintegration that, on one conull set,

```text
(eta_x)_y=(eta_x)_z=mu,
integral eta_x dmu(x)=mu^2.                            (1.2)
```

Diagonal invariance of every `Delta_m` gives diagonal invariance of `eta`.
Uniqueness of disintegration, after the usual modification on a
`T`-invariant conull set, gives

```text
eta_(Tx)=(T times T)_*eta_x.                           (1.3)
```

For `F in L^2(mu^2)` define the conditional Markov operator

```text
C F(x)=integral F(y,z)deta_x(y,z).                     (1.4)
```

Then `C:L^2(mu^2)->L^2(mu)` is a positive unital contraction,
`C^*1=1`, and, with `U f=f o T`,

```text
C(U tensor U)=U C,                                    (1.5)
C(f tensor 1)=integral f dmu,
C(1 tensor g)=integral g dmu.                         (1.6)
```

Moreover, for bounded `h,f,g`, (0.1) is exactly

```text
integral h C(f tensor g)dmu
 =lim_m integral h (U^(a_m)f)(U^(b_m)g)dmu.           (1.7)
```

Thus `C` is the weak stable limit of the multiplicative maps

```text
C_m(f tensor g)=U^(a_m)f U^(b_m)g.                    (1.8)
```

The three parastrophes come from the coupled exponent pairs

```text
(a_m,b_m),  (-a_m,b_m-a_m),  (-b_m,a_m-b_m).          (1.9)
```

They are not three independently chosen Markov kernels.  At one level,
however, (1.9) gives only the three conditional versions of the same
joining and the Bayes identity

```text
integral h C_0(f,g)dmu
 =integral f C_1(h,g)dmu
 =integral g C_2(h,f)dmu.                             (1.10)
```

Every pairwise-independent invariant joining already has (1.2)--(1.6)
and (1.10).  The intertwiner also gives the standard spectral necessary
condition: if `C` is nonzero on `L^2_0(mu^2)`, the polar part of `C^*`
identifies a nonzero common subrepresentation of `U` and `U tensor U`.
This is a necessary condition for a defect, not a cyclic-origin
classification.

## 2. Canonical product plus mutually singular fibers

Because mixing implies weak mixing, `T^3` is ergodic on `(X^3,mu^3)`.
Take the Lebesgue decomposition of the invariant measure `eta` relative to
`mu^3`.  Its Radon--Nikodym derivative is `T^3`-invariant and is therefore
constant.  Hence there is a unique `c in [0,1]` such that

```text
eta=c mu^3+(1-c)eta^perp,       eta^perp perpendicular mu^3.  (2.1)
```

When `c<1`, projection of (2.1) to any two roles and (1.1) show that every
pair marginal of `eta^perp` is still `mu^2`.  Disintegrating (2.1) over the
anchor gives (0.4), where

```text
zeta_x perpendicular mu^2 for a.e. x,
integral zeta_x dmu(x)=mu^2,                           (2.2)
(zeta_x)_y=(zeta_x)_z=mu.                             (2.3)
```

There is a sharper fiber statement.  Hellinger affinity is measurable by
finite generating partitions and is preserved by pushforward.  The map

```text
(x,x') |-> H(zeta_x,zeta_x')                          (2.4)
```

is invariant under `T times T`, hence constant.  Applying the canonical
common-part construction to the invariant joining
`mu(dx)zeta_x(dw)` shows that a positive constant in (2.4) would create a
nonzero component absolutely continuous with respect to `mu times mu^2`,
contrary to (2.2).  Therefore

```text
zeta_x perpendicular zeta_x' for mu^2-a.e. (x,x').   (2.5)
```

Equivalently, for typical anchors, the exact common submeasure of
`eta_x,eta_x'` is `c mu^2`, and

```text
H(eta_x,eta_x')=c,
d_TV(eta_x,eta_x')=1-c.                               (2.6)
```

These statements are consequences of invariance, ergodicity of the
product action, and the barycenter.  They do not use the approximation by
powers in (0.1).

Two useful consequences delimit the cases.

* If `eta` is ergodic, then `c` is `0` or `1`; a nonproduct ergodic limit
  is globally singular to `mu^3`.
* Local full support is irrelevant.  Every finite coding of `eta_x` may be
  equivalent to the corresponding product law while the full process
  measures in (2.2) are singular.

## 3. The response quasifactor is mixing, not compact

Let

```text
Q=sigma(x |-> eta_x)                                  (3.1)
```

be the completed response factor.  Equation (1.3) makes it a factor of
`(X,mu,T)`.  Hence `Q` is mixing.  If the kernel is nonconstant, `Q` is
nonatomic: an atomic ergodic factor would be a finite cyclic factor, which
cannot be mixing unless it is trivial.

Pushforward by `T times T` is an isometry for Hellinger distance.  This
does not make `Q` a compact isometric factor.  In the nonconstant case,
(2.5)--(2.6) put an uncountable conull family of fibers at one fixed
positive Hellinger distance.  Its Hellinger realization is nonseparable.
The usual theorem that a mixing system has no nontrivial separable compact
factor is therefore inapplicable in precisely the required place.  In the
ordinary weak topology on `Prob(X^2)` the space is separable, but
pushforward need not be an isometry for a compact metric generating that
topology.

The entropy statement is equally limited:

```text
h(T|Q)=h(T)-h(Q) when the finite-entropy formula applies,
h(Q)<=h(T).                                           (3.2)
```

In particular, after a legitimate Pinsker localization to a zero-entropy
factor, `Q` also has zero entropy.  Zero-entropy mixing factors need not be
compact.  Thus neither entropy nor quasifactor compactness forces the
kernel to be constant.

## 4. Separated conditional replicas are actual off-diagonal clusters

This is the main origin-sensitive result of the note.

It is the triple/quasifactor specialization of the conditional-iid star
law obtained independently in R-235.  The proof here is phrased directly
in terms of the original graph sequence and additionally records the
ordinary fully-separated diagonal realization; the agreement is a useful
cross-audit of the limit order and signed-time quantifiers.

### Theorem 4.1 (separated-replica realization)

For every integer `q>=1`, there are index arrays

```text
m_1(k)<m_2(k)<...<m_q(k),       k=1,2,...,             (4.1)
```

which can be chosen so that all `2q+1` times

```text
0, a_(m_1(k)),b_(m_1(k)),...,a_(m_q(k)),b_(m_q(k))    (4.2)
```

are pairwise separated as `k->infinity`, and the corresponding graph
joinings converge to `eta^[q]` in (0.5).

#### Proof

For bounded functions `h,f_j,g_j`, put

```text
I(m_1,...,m_q)
 =integral h(x) product_(j=1)^q
       f_j(T^(a_(m_j))x)g_j(T^(b_(m_j))x)dmu(x).      (4.3)
```

Hold `m_1,...,m_(q-1)` fixed and let `m_q->infinity`.  The product of
`h` and the first `q-1` pairs is one fixed bounded anchor observable, so
(1.7) gives

```text
lim_(m_q) I
 =integral h product_(j<q)C_(m_j)(f_j,g_j)
                    C(f_q,g_q)dmu.                    (4.4)
```

Repeat from right to left.  No two limits are interchanged.  The resulting
nested limit is

```text
lim_(m_1) lim_(m_2)...lim_(m_q) I(m_1,...,m_q)
 =integral h(x) product_(j=1)^q C(f_j,g_j)(x)dmu(x),  (4.5)
```

which is exactly the rectangle moment of (0.5).

Choose countable Boolean algebras generating all coordinate sigma fields.
At accuracy `1/k`, first choose `m_1(k)` for the outermost limit, then
`m_2(k)` far enough for the next limit, and so on.  When choosing a later
index, the finitely many earlier time values are fixed.  By (0.2), both
`a_m` and `b_m` eventually escape every fixed finite set and remain
separated from one another.  We may therefore additionally require every
new value to be at distance greater than `k` from all earlier values.
Diagonalizing over the first `k` algebra rectangles proves both convergence
and full pairwise separation in (4.2).  A monotone-class argument identifies
the limiting probability as (0.5).  QED.

Every two distinct one-coordinate marginals of `eta^[q]` are `mu^2`:
within one pair this is the barycenter in (1.2), across different replicas
it follows from conditional independence and the fixed one-coordinate
marginals in (1.2), and the anchor is independent of every single remote
coordinate.  Thus Theorem 4.1 creates genuine higher-order
pairwise-independent off-diagonal clusters, not a collision configuration.

### Corollary 4.2 (finite separated-cloud decoder)

Let `H in L^2(Q)` be bounded, centered, and nonzero.  For every
`epsilon>0` there are `q` and a bounded function `D` on `(X^2)^q`, which
may be chosen simple on a finite rectangle algebra, such that

```text
||H-E(H|W_1,...,W_q)||_2<epsilon,                     (4.6)
integral H(x)D(w_1,...,w_q)deta^[q]
   >||H||_2^2-O(epsilon).                             (4.7)
```

Indeed, for a countable measure-determining family `(phi_l)` on `X^2`, the
conditional strong law gives

```text
q^(-1)sum_(j<=q)phi_l(W_j) -> eta_x(phi_l)            (4.8)
```

simultaneously in `l`.  Hence infinitely many conditional replicas recover
the kernel `eta_x`, and therefore `Q`.  Martingale convergence gives
(4.6); take the conditional expectation itself for `D` and then approximate
it in the limiting law by a finite rectangle-simple function.  Combining
with Theorem 4.1 turns (4.7) into a nonzero ordinary `(2q+1)`-point
correlation along the fully separated times (4.2).

This is a real cyclic-origin statement: an arbitrary equivariant kernel
has abstract replicas, but (0.1) makes every finite replica law an actual
one-orbit off-diagonal cluster.

## 5. Why the replica theorem does not descend to two points

At graph stage `m`, write

```text
L_m(f,g)=U^(a_m)f U^(b_m)g.                            (5.1)
```

An empirical response uses several pairs with the common anchor at time
zero.  Squaring such a response produces two noncongruent moving role
clouds which share that anchor.  Twofold mixing applies to fixed
observables at two translated copies of one fixed shape; it does not apply
to these growing, noncongruent clouds.

Literal sum-grid alignment can make the two shapes congruent.  It also
moves one of their anchors.  In the simplest aligned term the desired
same-anchor product is replaced by

```text
<F_m,U^(b_l-a_l)F_m>,                                  (5.2)
```

where `F_m` is itself the complete moving response block.  For fixed `m`,
letting `l->infinity` makes (5.2) tend to zero by twofold mixing.  Letting
`m` first retains the conditional response.  Equating the two answers is
exactly an exchange of the graph-stage and replica limits.

Equivalently, (4.7) uses one fixed observable on the product system
`X^(2q)`, not one fixed observable on `X`.  There is no canonical factor
map intertwining `T^(times 2q)` with `T`, and mixing is not reflected from
an arbitrary product extension back to the base in this direction.  Thus
Theorem 4.1 raises the failed order and does not lower it.

## 6. Arbitrary graph approximation is universal

The word “graph” alone supplies no rigidity on a nonatomic standard
space.  The following elementary purification statement makes the cyclic
restriction explicit.

### Proposition 6.1 (two-automorphism graph density)

Let `lambda` be any probability on `X^3` with all one-coordinate marginals
`mu`, where `(X,mu)` is standard nonatomic.  There are
`R_n,S_n in Aut(X,mu)` such that

```text
(id,R_n,S_n)_*mu -> lambda.                            (6.1)
```

#### Proof

Take refining finite generating partitions `A^n,B^n,C^n` in the three
roles.  For atoms `A_i,B_j,C_k`, split `A_i` into pieces of masses

```text
lambda(A_i times B_j times C_k).                       (6.2)
```

Split each `B_j` and each `C_k` into pieces with the same labels and
masses.  Atomlessness supplies measure-preserving bijections from every
source piece to the corresponding `B`-piece and, independently, to the
corresponding `C`-piece.  Their unions are automorphisms `R_n,S_n`.  The
graph law then agrees with `lambda` on the whole finite rectangular table.
A diagonal refinement proves (6.1).  QED.

If `lambda` is pairwise independent, the construction reproduces every
pair table as well.  What it does not preserve is

```text
R_n=T^(a_n),  S_n=T^(b_n),                             (6.3)
```

or even commutation with `T`.  Thus determinism of the approximants,
singularity of their graphs, and finite-table purification cannot
distinguish a cyclic off-diagonal limit.  The restrictive datum is the one
cyclic subgroup in (6.3), together with its cross-scale consequences.

## 7. XOR and soft noisy-parity audits

Let `Omega={-1,1}^Z`, let `mu` be fair product measure, and let `T` be the
bilateral shift.  For `-1<=rho<=1`, define the invariant process joining
`Lambda_rho` by taking the time coordinates iid with one-site density

```text
p_rho(x,y,z)=2^(-3)(1+rho xyz).                        (7.1)
```

Every pair of complete role processes is independent Bernoulli.  Given the
anchor process `x`,

```text
(Lambda_rho)_x
 =product_(n in Z) [2^(-2)(1+rho x_n y_n z_n)].       (7.2)
```

For `0<|rho|<1`, this kernel is not deterministic: even after `x,y` are
known, every `z_n` passes through a nondegenerate binary channel.  It has
no Latin divisions.  Nevertheless it is globally singular to `mu^2`.
Indeed, the one-site Hellinger affinity with the fair product law is

```text
h_0=(sqrt(1+rho)+sqrt(1-rho))/2 <1,                   (7.3)
```

so the bilateral product affinity is zero.  For two typical independent
anchors `x,x'`, infinitely many coordinates differ, and at each differing
coordinate the affinity between the two kernels is

```text
sqrt(1-rho^2)<1.                                      (7.4)
```

Hence their full product affinity is zero.  Thus (7.2) realizes exactly
the `c=0` geometry of Section 2 while remaining soft and nondeterministic.
The map `x |-> (Lambda_rho)_x` is injective for `rho!=0`, since

```text
E(y_n z_n | x)=rho x_n.                               (7.5)
```

Its response quasifactor is therefore the Bernoulli shift itself: it is
mixing and has positive entropy, not compact.

Despite all these properties, `Lambda_rho` is not a cyclic off-diagonal
cluster of this Bernoulli shift.  If three cylinder functions use windows
of radius `L`, then for

```text
min(|a|,|b|,|a-b|)>2L                                 (7.6)
```

their coordinate blocks are disjoint and their correlation factors
exactly.  Approximation in `L^1`, with an error uniform under all shifts,
extends this to arbitrary bounded measurable functions.  Therefore every
separated triple graph joining of the Bernoulli shift converges to
`mu^3`.

At `|rho|=1`, (7.1) is the hard XOR/XNOR joining.  It is again Bernoulli as
a diagonal system (two roles determine the third) and fails cyclic origin
by the same cylinder proof.  More generally, the established norm-one
sign endpoint theorem rules out a hard parity factor in a cyclic cluster
of any mixing `Z`-automorphism: the same-sequence sum grid makes the
process law an idempotent binary convolution coset; its annihilator is an
ideal in `F_2[u,u^(-1)]`.  A nonzero ideal gives a finite factor, forbidden
by mixing, while the zero ideal gives the full Bernoulli law and zero
separated top coefficient.

The soft case is different.  A one-site marginal (7.1) is the universal
binary pairwise-independent law with top coefficient `rho`.  An actual
cyclic cluster with that visible marginal need not have the memoryless
full-process kernel (7.2).  Excluding every such full kernel for
`0<|rho|<1` is precisely the soft threefold-mixing problem; the finite
visible law alone contains no further constraint.

## 8. The all-depth cyclic tag

The cyclic sequence supplies more than Theorem 4.1.  Put

```text
eta_0=mu,
Omega_d=X^({0,1,2}^d),
S_d=T^(times {0,1,2}^d),                               (8.1)
eta_(d+1)=lim_(m->omega)
    (id,S_d^(a_m),S_d^(b_m))_*eta_d.                  (8.2)
```

Using one fixed ultrafilter only selects the later cluster points; every
finite part can be recovered by nested ordinary subsequences.  At every
depth, each proper family of innermost slabs is a product of copies of the
preceding law, and (8.2) retains the same original exponent sequence.  If
`C_d` is the conditional cochannel from the two remote innermost slabs to
the root slab and `J_d` is pullback from the literal new zero face, then
the graph recursion gives the exact forward and adjoint reductions

```text
C_d J_d=(J_d tensor J_d)C_(d-1),
C_d^*(J_d tensor J_d)=J_d C_(d-1)^*.                  (8.3)
```

Static projective face consistency gives only a compression of (8.3), not
the reducing identities themselves.

The Bernoulli XOR and soft laws in Section 7 fail (8.2) immediately.  Their
diagonal systems are Bernoulli, so applying any separated exponent pair to
`eta_d` gives the product of three copies, whereas (8.2) retains the
nonproduct line law.  All known soft finite-depth and projective coupling
models reproduce the slab marginals but fail either (8.2), (8.3), or the
joint cross-level provenance of the same cyclic powers.

## 9. Registry verdict

The precise hierarchy of constraints is now:

```text
arbitrary equivariant coupling
  => barycenter + Markov intertwiner + product/singular geometry;

arbitrary deterministic graph approximation
  => no additional finite-table constraint;

one cyclic off-diagonal graph sequence
  => separated conditional-replica realization
     + coupled parastrophes
     + same-sequence recursive grids and cochannel reductions. (9.1)
```

The separated-replica theorem is the strongest new quasifactor statement:
it turns the abstract infinite-replica decoder into honest finite
off-diagonal correlations at arbitrarily high finite orders.  Its exact
unresolved descent is to replace the fixed statistic on `X^(2q)` by two
fixed observables on `X` without moving the common anchor or exchanging
nested limits.  This step is not supplied by singularity, entropy,
Hellinger separation, graph purification, or the soft/hard finite visible
channel.
