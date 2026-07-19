# R-736: collective one-`T` gap averages and the compactness boundary

## 0. Verdict

R-730's signed-gap multiplicity has a clean collective consequence.  Let

```text
S_d={s_u:u in[r]^d},       N_d=r^d,
A_d=N_d^(-1)sum_(u in[r]^d) U^(s_u)                  (0.1)
```

on the centered Koopman space of the original mixing transformation.  For
every centered `f` and every integer `H>=0`,

```text
||A_df||_2^2
 <=[(2H+1)/N_d]||f||_2^2
   +sup_(|g|>H)|<U^g f,f>|.                          (0.2)
```

Consequently `A_df->0` for every fixed centered test.  The convergence is
uniform on every norm-precompact family of centered tests, and more generally
on every bounded family with a uniform Rajchman autocorrelation envelope.
This is the exact Blum--Hanson gain supplied by the physical word-gap
dispersion.

The result is sharp at the moving-test boundary.  In one two-sided Bernoulli
shift, for every finite time set and every `eta>0` there is a centered sign
`F` with

```text
||F||_infinity=||F||_2=1,
||A_dF||_2>=1-eta.                                    (0.3)
```

Moreover `F` can be chosen orthogonal to every Walsh chaos of degree below an
arbitrarily prescribed `q`.  The construction is exact: take the product of
odd-length block-majority signs on `q` disjoint long contiguous blocks.  Each
factor is almost unchanged by all finitely many shifts, while the product has
no Walsh monomial of degree below `q`.  Thus on the Bernoulli centered space

```text
||A_d||=1                                             (0.4)
```

for every finite `d`, even after restricting the input to the orthogonal
complement of any fixed cell-degree sector.

This answers the R-445 localization question with a necessary distinction.
The **full R-445 ledger** does retain a positive coefficient along `Y_d`; that
direction is a common-word diagonal/collision statistic.  It is not a
complete-injective pair arm, and its local payload may have unbounded
projective complexity.  The coarser registered facts

```text
uniform L-infinity bound + positive role-top Hilbert norm              (0.5)
```

do not force any positive slice with simultaneously bounded physical cell
degree and bounded local projective complexity.  The Bernoulli construction
is an exact same-`T` stress for that functional-analytic implication.  It is
not a PI off-diagonal cluster and is not a counterexample to multiple mixing.

The sharp positive replacement is a compactness/tightness interface.  Norm
precompactness inside one fixed centered mixing Koopman representation gives
a uniform Rajchman envelope.  Separately, after placing the varying hierarchy
spaces into a **specified canonical inductive limit**, norm precompactness
gives uniform tightness for every increasing cell-degree filtration.  These
are one conclusion only when the embeddings intertwine a common mixing
Koopman unitary.  If the typed bounded local-projective dictionaries are dense
in the common hierarchy space, the same finite-net argument gives one depth-
independent complexity bound.  Weaker sufficient hypotheses are exactly
uniform Rajchman decay plus uniform cell-degree and projective tightness.  None
is derived from the marked coefficient `beta`.

Thus R-736 proves a collective one-`T` decay theorem and its sharp bounded
high-degree stress, but the origin-to-compact-envelope step remains open.

---

## 1. Signed word-gap input

Use the R-730 thinning of the marked row and its recursively separated
hierarchy scales.  For

```text
s_u=sum_(j=1)^d p_(u_j)(m_j),       u in[r]^d,        (1.1)
```

R-730 proves

```text
M_d(g):=#{(u,v):s_v-s_u=g}<=N_d=r^d                 (1.2)
```

for every signed integer `g`.  Since `M_d(0)=N_d`, all word times are
distinct.  The proof allows persistent within-row relations such as gaps `n`
and `n+1`; no false digitwise mixed-radix uniqueness is used.

Let `T` be the original invertible mixing transformation and

```text
U f=f o T,                 H_0=L2_0(mu).              (1.3)
```

Define (0.1) on `H_0`.  It is a convex average of powers of the one Koopman
unitary, hence `||A_d||<=1`.  Its normalization is `N_d^(-1)`.  This is not
the `N_d^(-1/2)` central-limit normalization used by the hierarchy synthesis,
and the two must never be interchanged.

---

## 2. Exact Blum--Hanson estimate

### Theorem 2.1 (one-vector bound)

For every `f in H_0` and every integer `H>=0`, (0.2) holds.

#### Proof

Unitarity and the signed time convention give

```text
||A_df||_2^2
 =N_d^(-2)sum_(u,v)<U^(s_u)f,U^(s_v)f>
 =N_d^(-2)sum_g M_d(g)<U^g f,f>.                    (2.1)
```

For `|g|<=H`, use `M_d(g)<=N_d` and
`|<U^g f,f>|<=||f||_2^2`.  There are at most `2H+1` such signed gaps, so the
near contribution is at most

```text
(2H+1)N_d^(-1)||f||_2^2.                            (2.2)
```

For `|g|>H`, bound every correlation by its displayed supremum and use
`sum_g M_d(g)=N_d^2`.  This gives the second term in (0.2).  Although the
right side was obtained by absolute values, the left side is already real and
nonnegative.  QED.

Mixing says, for each fixed centered `f`,

```text
omega_f(H)=sup_(|g|>H)|<U^g f,f>| ->0.               (2.3)
```

First choose `H` so that (2.3) is small and then let `d->infinity` in
(0.2).  Therefore

```text
A_df ->0 in L2                    (f fixed).          (2.4)
```

No mixing rate is needed.

### Theorem 2.2 (uniform Rajchman families)

For a bounded family `K subset H_0`, put

```text
R_K=sup_(f in K)||f||_2,
omega_K(H)=sup_(f in K,|g|>H)|<U^g f,f>|.            (2.5)
```

If `omega_K(H)->0`, then

```text
sup_(f in K)||A_df||_2^2
 <=(2H+1)R_K^2/N_d+omega_K(H) ->0                   (2.6)
```

in the same iterated choice `H` then `d`.

Every norm-precompact `K` has this uniform Rajchman property.  Indeed, fix a
finite `delta`-net `f_1,...,f_J` in `K`.  If `||f-f_i||<=delta`, then uniformly
in the signed integer `g`,

```text
|<U^g f,f>-<U^g f_i,f_i>|
 <=delta(||f||+||f_i||).                             (2.7)
```

Mixing handles the finite net and then `delta->0`.  Hence (2.6) is uniform on
`K`.

Equivalently, `A_d->0` strongly on `H_0`, and this strong convergence is
uniform on compact subsets.  For every compact operator `L` on `H_0`,

```text
||A_d L|| ->0.                                       (2.8)
```

The compactness is on one fixed Koopman Hilbert space.  No comparison of
unrelated depth spaces is hidden in Theorem 2.2.

---

## 3. Exact Bernoulli bounded high-degree stress

Let

```text
Omega={-1,1}^Z,
mu=(fair sign)^Z,
(Tx)_k=x_(k+1).                                      (3.1)
```

For an odd-length contiguous integer interval `I`, define its majority sign

```text
M_I(x)=sign(sum_(k in I)x_k).                         (3.2)
```

There are no ties.  Global sign reversal shows `E M_I=0`, and
`|M_I|=1`.

### Lemma 3.1 (one block is uniformly stable on a finite window)

Let `|I|=L` be odd and `0<=|t|<=S<L`.  Then

```text
P(M_(I+t)!=M_I)
 <=min(1,(2S+1)/sqrt(L-S)),                          (3.3)

||U^tM_I-M_I||_2^2
 <=4(2S+1)/sqrt(L-S).                                (3.4)
```

#### Proof

Put `k=|t|`.  The two intervals overlap in `n=L-k>=L-S` coordinates.  Write
the two block sums as `C+B_0` and `C+B_1`, where `C` is the overlap sum and
each boundary sum has absolute value at most `k`.  If the two signs differ,
then `|C|<=k`.  The random walk `C` has at most `2k+1<=2S+1` lattice values in
that interval, and every point mass is at most

```text
2^(-n)binom(n,floor(n/2))<=n^(-1/2).                 (3.5)
```

This proves (3.3).  Two signs have squared difference four exactly on the
disagreement event, proving (3.4).  QED.

Choose `q` pairwise disjoint odd intervals `I_1,...,I_q`, all of length `L`,
and put

```text
F_(q,L)=product_(a=1)^q M_(I_a).                     (3.6)
```

The original blocks are independent, each factor is a centered fair sign,
and hence

```text
E F_(q,L)=0,
||F_(q,L)||_infinity=||F_(q,L)||_2=1.                (3.7)
```

Telescoping products of signs and using the `L2` triangle inequality gives

```text
||U^tF_(q,L)-F_(q,L)||_2
 <=2q sqrt((2S+1)/sqrt(L-S))                         (3.8)
```

for every `|t|<=S`.  The shifted intervals need not remain independent;
only the original disjointness used in (3.7), and the telescoping estimate is
deterministic.

### Lemma 3.2 (exact escape from every fixed cell degree)

Let `P_(<=K)` be the Walsh projection onto characters supported on at most
`K` Bernoulli coordinates.  Then

```text
P_(<=K)F_(q,L)=0                  whenever K<q.       (3.9)
```

#### Proof

The Walsh expansion of each centered `M_(I_a)` has no constant term.  Since
the intervals are disjoint, every character in the product expansion meets
each of the `q` blocks and therefore has support size at least `q`.  QED.

### Theorem 3.3 (moving high-degree tests defeat every finite average)

Let `S={n_1,...,n_N}` be any finite set of signed times and

```text
A=N^(-1)sum_(j=1)^N U^(n_j).                         (3.10)
```

Choose an anchor `n_* in S` and put

```text
S_*=max_j|n_j-n_*|.                                  (3.11)
```

Given `q` and `eta>0`, choose an odd `L>S_*` so that

```text
sqrt(L-S_*)>=4q^2(2S_*+1)/eta^2.                    (3.12)
```

Place `q` disjoint contiguous blocks of length `L` and let `F=F_(q,L)`.
Equations (3.8) and (3.12) give

```text
sup_j||U^(n_j)F-U^(n_*)F||_2<=eta.                  (3.13)
```

Because (3.10) is a normalized positive average,

```text
||AF-U^(n_*)F||_2<=eta,
||AF||_2>=1-eta.                                     (3.14)
```

Take `q_d->infinity` and `eta_d->0` for the finite time set `S_d` from
R-730.  Then the resulting centered bounded tests satisfy

```text
P_(<=K)F_d=0                         (d large, K fixed),
||A_dF_d||_2->1.                                     (3.15)
```

Since `A_d` is a contraction and `eta` can be arbitrarily small for each
fixed `d`, (0.4) follows.  In fact the norm remains one after restricting to
`(P_(<=K)H_0)^perp` for every fixed `K`.

This stress is stronger than the elementary orbit choice `f_n=U^{-n}f`: it
is bounded by one, centered, almost invariant under the whole finite word-time
set, and has an exact growing lower Walsh degree.

---

## 4. What R-445 does and does not localize

For one fixed clipping level, R-445 proves

```text
||Pi_(role-top)H_d||_2>=c=tau^2/(4sigma)>0,           (4.1)
||H_d||_infinity<=C_L.                               (4.2)
```

Boundedness plus (4.1) alone has no cell-degree consequence.  To see this in
the same Bernoulli base, form on the product of `s` remote role copies

```text
R_d(x_1,...,x_s)=product_(j=1)^s F_d(x_j).           (4.3)
```

Every role factor is centered, so `R_d` is exactly full role-top;
`||R_d||_infinity=||R_d||_2=1`.  Its Walsh support has degree at least `q_d`
in every role and total degree at least `s q_d`.  Thus (4.1)--(4.2), even with
the best constants, do not imply a nonzero bounded cell-degree projection.
All role copies in (4.3) use the same Bernoulli transformation; no family of
independent transformations is being introduced.

There are two firewalls around this stress.

1. The functions `R_d` are an implication stress for the Hilbert/top/bounded
   conclusions, not the actual regression generated by one fixed marked PI
   row.  The Bernoulli shift is mixing of all orders, so separated
   off-diagonal clusters are product.  Equation (4.3) is not claimed to be a
   bad PI cluster.
2. The stress is rank one across the `s` role factors, but its physical cell
   degree tends to infinity.  It therefore refutes a conclusion requiring
   simultaneous bounded cell degree and bounded local projective complexity;
   it does not refute every high-degree projective-exposure strategy.  R-728's
   diffuse-character stress separately shows that Hilbert norm does not bound
   the relevant projective mass.

The full R-445 calculation contains more information than (4.1)--(4.2).  It
also gives

```text
|<H_d,Y_d>|>=tau^2/2,                                (4.4)
```

after the fixed clipping choice.  Thus a positive diagonal direction is
already known.  But

```text
Y_d=B_[d]y                                            (4.5)
```

uses the same word address across the remote roles.  It is a collision/common-
word statistic, whereas R-519/R-733 require centered pair-local payloads with
the complete physical occurrence typing and eventually `2R` distinct
addresses.  Moreover the base cochannel payload `y=Cf` may have infinite
tensor rank.  Therefore (4.4) is not the bounded-complexity complete-injective
slice required by Route A.

The conclusion is precise:

```text
R-445 forces a positive diagonal slice;                         PROVED
R-445 forces a positive bounded-complexity CI pair slice;       OPEN
bounded role-top norm alone forces bounded cell degree;         FALSE
```

---

## 5. The exact extra compactness/tightness interface

### 5.1 Uniform Rajchman control for the collective average

The weakest hypothesis used by Theorem 2.2 is not literal compactness but

```text
lim_(H->infinity)
 sup_(h in K,|g|>H)|<U^g h,h>|=0.                    (5.1)
```

This uniform Rajchman envelope is exactly the missing term in (0.2).  Norm
precompactness in the fixed Koopman space is one clean sufficient condition.
Uniform `L-infinity` and `L2` bounds are not sufficient, by (3.15).

### 5.2 Uniform cell-degree tightness

Varying hierarchy Hilbert spaces must first be typed.  Suppose there are
canonical face isometries into one inductive-limit space

```text
I_d:H_d ->H_infinity                                 (5.2)
```

and increasing physical cell-degree projections `P_K` on `H_infinity` with

```text
P_K ->I strongly.                                    (5.3)
```

If the embedded response family

```text
C=closure{I_d H_d:d>=1}                              (5.4)
```

is norm compact, then

```text
sup_(h in C)||(I-P_K)h||_2 ->0.                      (5.5)
```

Indeed, approximate `C` by a finite norm net, use (5.3) on the net, and use
that every `I-P_K` is a contraction.  If `||H_d||>=c`, then for one fixed `K`

```text
||P_K I_dH_d||>=c/2                                  (5.6)

```

at every sufficiently large depth.  The stress (3.15) is exactly a bounded
noncompact family for which (5.5) fails maximally.

The genuinely weaker sufficient assumption is simply (5.5) itself.  Calling
the vectors precompact without the embeddings (5.2) would be meaningless.

### 5.3 From compactness to bounded projective complexity

Assume in addition that, in the physically typed sector selected by `P_K`,
the union of nested bounded local-projective dictionaries

```text
D_(K,1) subset D_(K,2) subset ...                    (5.7)
```

is norm dense.  Here the dictionary index records all quantities needed by
R-733: centered cell-local rank, coefficient `ell1` mass, factor
`L-infinity` bounds, and the finite physical cut/state.  Compactness of `C`
then gives, for every `delta>0`, one finite index `J` with

```text
sup_(h in C) dist(P_Kh,D_(K,J))<=delta.              (5.8)
```

Proof: choose a finite `delta`-net in `P_KC`, approximate each net point by
the dense union, and take the maximum of the finitely many dictionary
indices.  This is the exact finite-net mechanism absent from (4.1)--(4.2).

If the physical response form is contractive and both synthesized arm vectors
are in the unit ball, approximation by `delta` changes a normalized quadratic
arm value by at most `2delta`.  Without the unit-ball normalization the bound
depends on the two vector norms (or is `2delta+delta^2` when the reference
vector has norm at most one).  Hence a positive moving normalized arm plus
(5.8) yields the bounded-complexity moving payload premise of R-733.  One
still must prove that the compact response lies in the correct pair/complete-
injective typed sector; compactness cannot repair a collision address pattern
such as (4.5).

Thus a clean sufficient package is

```text
uniform Rajchman envelope in the relevant Koopman representation
+ canonical common hierarchy embedding
+ norm-precompact typed response family for the degree filtration
+ density of the bounded local-projective CI dictionaries
+ positive physical arm provenance.                              (5.9)
```

The first gives the collective mixing estimate; the second and third give
cell-degree tightness; the fourth gives uniform complexity; the fifth is the
R-519 normalization/type gate.  If the common embeddings intertwine a single
mixing Koopman unitary, their norm precompactness also implies the first item.
Without that equivariance, it does not.  None of the five items follows from
the scalar `beta` or the role-top norm lower bound.

---

## 6. Firewalls and proof status

1. **Convex normalization only.**  The estimate for `A_d` uses
   `N_d^(-1)` and total coefficient `ell1` mass one.  It is not a statement
   about the CLT-normalized hierarchy sum.
2. **Fixed or uniformly Rajchman tests.**  Ordinary mixing is pointwise.
   Moving bounded tests can have `||A_dF_d||->1`.
3. **One transformation, limited conclusion.**  Section 3 is an exact
   Bernoulli Koopman construction, but it supplies no nonproduct PI
   off-diagonal cluster and no failure of multiple mixing.
4. **Role top is not cell local.**  A full interaction across roles may live
   at arbitrarily high address-cell degree.
5. **Diagonal is not complete-injective.**  R-445's known `Y_d` coefficient
   stays in the common-word collision incidence.
6. **Compactness needs a common space.**  The embeddings (5.2) and compatible
   physical degree projections must be specified before a cross-depth
   precompactness claim is meaningful.
7. **Projective density needs physical typing.**  Algebraic tensor density in
   an unrestricted Hilbert tensor product does not preserve the R-519 cut,
   centered pair payload, complete-injective rectangle, or `N_d^(-R)`
   normalization.

The exact handoff is therefore

```text
R-730 signed-gap multiplicity
 -> fixed/compact-test collective Koopman decay;                  PROVED

uniform Rajchman + cell-degree/projective tightness
 -> bounded-complexity localization after physical typing;       PROVED

R-445 marked beta
 -> that compact/tight physically typed response family;         OPEN

same-T bounded high-degree moving family
 -> boundedness/topness alone cannot supply the missing step;     PROVED STRESS
```

R-736 is a candidate primary result pending independent audit.  It neither
registers a full origin bridge nor claims a counterexample.
