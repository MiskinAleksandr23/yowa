# R-271: common-anchor replicas versus sparse Blum--Hanson averaging

## 0. Scope and verdict

Let `r>=3` be a least failed mixing order, put `s=r-1`, and write a
normalized centered bad row as

```text
H_m=product_(i=1)^s U^(p_i(m))f_i,                    (0.1)
```

where the `f_i` are fixed bounded centered observables.  After weak
compactness and thinning one may have

```text
H_m -> v weakly,                 v!=0,                 (0.2)
```

and the common-anchor replica selection makes

```text
<H_m,H_n> -> ||v||_2^2                                  (0.3)
```

on pairs for which all `2s` physical times are pairwise separated.

This note tests whether sparse Blum--Hanson, van der Corput, tensor
Koopman representations, or weak-mixing Cesaro theorems contradict
(0.2)--(0.3).  The conclusions are exact.

1. The Hilbert tensor lifts

   ```text
   G_m=tensor_(i=1)^s U^(p_i(m))f_i                   (0.4)
   ```

   always have Cesaro norm tending to zero after all cross-row times have
   been separated.  This is a direct tensor Blum--Hanson calculation.
2. The pointwise multiplication map which sends `G_m` to `H_m` is not a
   bounded or closable map on that Hilbert tensor completion.  If (0.2)
   holds, the Cesaro averages in (0.4) are an explicit nonclosability
   witness: their tensor norms tend to zero while their products tend
   strongly to `v` after hereditary Banach--Saks thinning.
3. There is one fixed standard Bernoulli automorphism, hence a system
   mixing of all orders, carrying an exact stationary common-anchor array
   with every origin-free Hilbert/Cesaro feature in (0.2)--(0.3).  In that
   model, for every `0<|rho|<1`,

   ```text
   H_m -> rho A weakly,
   ||N^(-1)sum_(m<=N)H_m-rho A||_2^2=(1-rho^2)/N,
   <H_m,H_n>=rho^2                    (m!=n),          (0.5)
   ```

   every proper coalition is an orthonormal weak-null sequence, and the
   tensor lifts are orthonormal.  Thus their Cesaro norm is `N^(-1/2)`,
   whereas diagonal multiplication gives (0.5).
4. The same model quantifies anchor loss.  If outer translations have
   distinct times, the translated `H_m` average has norm `N^(-1/2)` and
   tends to zero.  The nonzero limit survives only when a positive
   fraction of the replicas retain the same anchor time.
5. Independent-label multiple Cesaro averaging also vanishes.  The bad
   configurations are exactly the selector diagonal
   `m_1=...=m_s`, of density `N^(1-s)` in `[N]^s`.  Coupled-label
   averaging retains `rho A`; rolewise averaging dilutes its correlation
   to `rho N^(1-s)`.
6. The stress can be written with arbitrary prescribed fully separated
   integer labels and literal powers of the one Bernoulli generator, but
   then the role observables depend on the replica label.  Equivalently,
   they are obtained from fixed prototypes by commuting track
   permutations, not by powers of the cyclic generator alone.  This is
   the sole missing hypothesis and it is essential: imposing fixed
   `f_1,...,f_s` in (0.1) turns the desired sparse-Cesaro assertion into a
   sufficient induction step for Rokhlin's conjecture.

Accordingly, no standard Blum--Hanson theorem applies after diagonal
multiplication.  A successful version must prove a new cyclic-origin
continuity statement specifically for products of one fixed list of
observables.  It cannot follow merely from weak convergence, stationary
common-anchor replicas, all-cross-row separation, tensor orthogonality,
ordinary weak mixing of all orders in Cesaro, or even from placing all of
those data in one fixed Bernoulli system.

All time variables below are signed unless a positive stress labeling is
chosen explicitly.

---

## 1. The exact tensor Blum--Hanson statement

Let `T` be mixing and let `f_1,...,f_s in L^2_0(mu)`.  Suppose integer
arrays `p_i(m)` have the cross-row separation property

```text
min_(i,j)|p_i(m)-p_j(n)| -> infinity
as min(m,n)->infinity, m!=n.                          (1.1)
```

Only the same-role part of (1.1) is needed in this section.  On the
Hilbert tensor product `K=L^2(mu)^tensor_2 s`, put

```text
G_m=tensor_(i=1)^s U^(p_i(m))f_i.                     (1.2)
```

### Proposition 1.1 (sparse tensor Blum--Hanson)

Under (1.1),

```text
||N^(-1)sum_(m=1)^N G_m||_K ->0.                      (1.3)
```

The conclusion remains true along every subsequence satisfying (1.1).

#### Proof

For `m!=n`,

```text
<G_m,G_n>
 =product_(i=1)^s <f_i,U^(p_i(n)-p_i(m))f_i>.         (1.4)
```

Fix `epsilon>0`.  Mixing and (1.1) give `M` such that, for distinct
`m,n>=M`, the first factor in (1.4) has modulus at most `epsilon`; the
other factors are bounded by `product_(i>1)||f_i||_2^2`.  Expanding the
square of (1.3), the diagonal contributes `O(1/N)`, pairs involving one
of the first `M` indices contribute `O(M/N)`, and the remaining pairs
contribute at most

```text
epsilon product_(i>1)||f_i||_2^2.                    (1.5)
```

First let `N->infinity`, then `epsilon->0`.  The subsequence statement is
identical.  QED.

If `f_i in L^infinity`, pointwise multiplication is defined on algebraic
simple tensors by

```text
Gamma(g_1 tensor ... tensor g_s)=product_i g_i.       (1.6)
```

It is not continuous for the Hilbert tensor norm.  A least-order defect
makes the failure exact rather than hypothetical.

### Proposition 1.2 (a defect is a cyclic nonclosability witness)

Assume in addition that

```text
Gamma G_m=H_m ->v weakly in L^2(mu),       v!=0.      (1.7)
```

There is a subsequence `m_k` such that

```text
||N^(-1)sum_(k<=N)G_(m_k)||_K ->0,                    (1.8)
||N^(-1)sum_(k<=N)H_(m_k)-v||_2 ->0.                  (1.9)
```

Consequently `Gamma` is not closable on the algebraic span of these
orbit tensors with the inherited Hilbert tensor norm.

#### Proof

Equation (1.8) is Proposition 1.1.  Hilbert Banach--Saks applied to the
weak convergence in (1.7) supplies a subsequence for (1.9); use that
subsequence in (1.8).  If `Gamma` were closable, convergence of the inputs
to zero and convergence of their images to `v` would force `v=0`.  QED.

This proof does not assert that raw multiplication is closable in some
other tensor norm.  In projective or Haagerup-type norms multiplication
is bounded, but the averages in (1.8) need not tend to zero.  The two
requirements use incompatible topologies.

---

## 2. A fixed Bernoulli common-anchor array

Fix `s>=2` and `rho in (-1,1)\{0}`.  At every time `t in Z`, independently
over `t`, take the following variables:

```text
A_t                         a fair sign;
R_(m,i,t)                   fair signs, m>=1, 1<=i<s;
E_(m,t)                     signs of mean rho, m>=1.  (2.1)
```

All variables displayed in (2.1) are mutually independent except for the
stated means.  Define

```text
Y_(m,i,t)=R_(m,i,t)                         (i<s),
Y_(m,s,t)=A_t E_(m,t) product_(i<s)R_(m,i,t).          (2.2)
```

Let `Omega` be the resulting countable product standard probability
space, and let `T` shift the time coordinate.  This is a two-sided
Bernoulli automorphism.  In particular it is invertible and mixing of all
orders: disjoint cylinder windows are independent, and bounded measurable
functions follow by uniform `L^1` approximation with finite cylinders.

Write

```text
A=A_0,       Y_(m,i)=Y_(m,i,0),
H_m=product_(i=1)^sY_(m,i)=A E_(m,0).                 (2.3)
```

### Lemma 2.1 (exact conditional-replica law)

For each `m`, the joint sign law of `(A,Y_(m,1),...,Y_(m,s))` has density

```text
2^(-(s+1))(1+rho a product_i y_i).                    (2.4)
```

Conditional on `A`, the remote rows
`(Y_(m,1),...,Y_(m,s))`, `m>=1`, are iid.  Every family of at most `s`
distinct variables chosen from the anchor and all remote rows is jointly
independent and fair.

#### Proof

For fixed `A=a` and remote row `y`, the first `s-1` coordinates determine
the `R` signs and

```text
E_(m,0)=a product_i y_i.                               (2.5)
```

The probability is therefore

```text
2^(-(s-1)) 2^(-1)(1+rho a product_i y_i),             (2.6)
```

which proves (2.4).  Different rows use disjoint `R,E` variables once
`A` is fixed.

For the last assertion, expand a finite row marginal relative to the fair
product law:

```text
product_(m in F)(1+rho A product_iY_(m,i)).            (2.7)
```

Every nonconstant Walsh character in (2.7) is a symmetric difference of
complete star hyperedges

```text
{A,Y_(m,1),...,Y_(m,s)}.                               (2.8)
```

The smallest nonempty support has size `s+1`.  Hence every Walsh moment
on at most `s` distinct variables vanishes, which is equivalent to the
claimed independence.  QED.

Thus the array has exactly the proper-product and conditional-iid laws
forced by a least-order common-anchor replica construction.  It does so
inside one fixed all-orders-mixing transformation.

### Lemma 2.2 (hereditary strong Cesaro common core)

Put `v=rho A`.  Then

```text
H_m=v+Z_m,             Z_m=A(E_(m,0)-rho),             (2.9)
```

and the `Z_m` are pairwise orthogonal, centered, with

```text
||Z_m||_2^2=1-rho^2.                                  (2.10)
```

Consequently

```text
H_m ->v weakly,                                       (2.11)
<H_m,H_n>=rho^2=||v||_2^2                 (m!=n),     (2.12)
||N^(-1)sum_(j=1)^N H_(m_j)-v||_2^2
   =(1-rho^2)/N                                       (2.13)
```

for every list of distinct replica labels `m_1,...,m_N`.  In particular
the strong Cesaro convergence is hereditary under every subsequence.

#### Proof

Equations (2.9)--(2.10) are immediate.  For `m!=n`, independence of the
two biased noises gives

```text
E[(E_m-rho)(E_n-rho)]=0.                              (2.14)
```

Thus the `Z_m` form a bounded orthogonal sequence and are weakly null.
Equations (2.11)--(2.13) follow by expanding the relevant norms.  QED.

The model therefore satisfies not only an average positive Gram energy
but the exact ordinary pair limit on every distinct pair.

### Lemma 2.3 (every proper coalition is orthonormal)

For nonempty proper `I subsetneq {1,...,s}`, put

```text
K_(m,I)=product_(i in I)Y_(m,i).                       (2.15)
```

Then `(K_(m,I))_(m>=1)` is an orthonormal sequence in `L^2(Omega)`.

#### Proof

Every `K_(m,I)` is a sign and has mean zero by Lemma 2.1.  For `m!=n`,
the product `K_(m,I)K_(n,I)` selects a proper nonempty part of each of two
star rows.  It is not one of the Walsh supports in (2.7), so its
expectation is zero.  QED.

This is stronger than the weak-null proper-coalition conclusion available
from lower-order mixing.

---

## 3. Tensor collapse and selector-diagonal dilution

Define the Hilbert tensor lifts

```text
G_m=tensor_(i=1)^sY_(m,i)
       in L^2(Omega)^tensor_2 s.                       (3.1)
```

For every fixed role `i`, the variables `Y_(m,i)` are orthonormal as `m`
varies.  For `i<s` this is immediate from the independent `R` tracks.  For
`i=s`, the product for two labels contains an unpaired fair `R` sign from
each row.  Hence `(G_m)` is orthonormal and

```text
||N^(-1)sum_(m<=N)G_m||_2=N^(-1/2).                   (3.2)
```

On the other hand, algebraic pointwise multiplication gives

```text
Gamma G_m=H_m,
||Gamma[N^(-1)sum_(m<=N)G_m]-rho A||_2
 =sqrt((1-rho^2)/N).                                  (3.3)
```

This is an exact stationary realization of the nonclosability pattern in
Proposition 1.2.

There is an equally explicit independent-label audit.  For role labels
`m_1,...,m_s`, Lemma 2.1 gives

```text
E[A product_(i=1)^sY_(m_i,i)]
 =rho 1_(m_1=...=m_s).                                (3.4)
```

Indeed, unless all labels agree, at least one row contributes a nonempty
proper subset of its remote variables, so the Walsh moment vanishes.

Put

```text
B_(i,N)=N^(-1)sum_(m=1)^N Y_(m,i),
D_N=N^(-1)sum_(m=1)^N product_iY_(m,i).                (3.5)
```

Then

```text
||B_(i,N)||_2=N^(-1/2),                               (3.6)
E[A product_i B_(i,N)]=rho N^(1-s),                   (3.7)
E[A D_N]=rho,
||D_N-rho A||_2^2=(1-rho^2)/N.                        (3.8)
```

Thus separate Cesaro averaging of the roles samples `[N]^s`; only its
`N` diagonal selector points carry the response.  Coupled-label averaging
samples precisely those points.  Weak mixing of all orders in box Cesaro
form is fully compatible with a bad sparse diagonal.

The distinction persists for arbitrary scalar weights.  If `c_m` have
finite support, Lemma 2.2 gives

```text
||sum_m c_mH_m||_2^2
 =rho^2|sum_m c_m|^2+(1-rho^2)sum_m|c_m|^2,           (3.9)

||sum_m c_mG_m||_2^2=sum_m|c_m|^2.                   (3.10)
```

Zero-sum random phases erase the common core.  Positive or unweighted
coefficients retain it.  Randomization therefore does not turn the tensor
estimate into an estimate for the unweighted diagonal average.

---

## 4. Outer translations and exact anchor loss

Let `U` be the Koopman operator of the Bernoulli time shift.  From (2.3),

```text
U^tH_m=A_tE_(m,t),              U^tv=rho A_t.          (4.1)
```

For distinct replica labels `m!=n`,

```text
<U^aH_m,U^bH_n>=rho^2 1_(a=b).                        (4.2)
```

For the same replica label, the value is `1` when `a=b` and zero when
`a!=b`.  More generally the residual family

```text
U^t(H_m-v)=A_t(E_(m,t)-rho),       (m,t) in N x Z,     (4.3)
```

is orthogonal.

Suppose `m_1,...,m_N` are distinct and let `t_1,...,t_N` be arbitrary.
If `k_t=|{j:t_j=t}|`, expansion using (4.2) gives

```text
||N^(-1)sum_(j<=N)U^(t_j)H_(m_j)||_2^2
 ={1-rho^2 over N}+{rho^2 over N^2}sum_t k_t^2.       (4.4)
```

In particular:

* if the outer shifts are pairwise distinct, (4.4) equals `1/N`;
* if all outer shifts equal one common anchor `t`, (4.4) tends to
  `rho^2` and the average tends strongly to `rho A_t`;
* persistence is exactly measured by the collision mass
  `N^(-2)sum_t k_t^2` of the anchor labels.

Classical sparse Blum--Hanson makes the outer shifts distinct and hence
proves the first bullet.  It cannot be used while retaining the common
anchor required for the replica response.  This is the quantitative
anchor-loss fork.

---

## 5. Arbitrary fully separated physical labels

The preceding construction can be decorated with any requested integer
separation.  For example, choose

```text
p_(m,i)=2^(sm+i),              m>=1, 1<=i<=s.          (5.1)
```

Then all values are positive, within-row gaps tend to infinity, and

```text
min_(i,j)|p_(m,i)-p_(n,j)| ->infinity
as min(m,n)->infinity, m!=n.                          (5.2)
```

Define bounded centered observables

```text
f_(i,m)=U^(-p_(m,i))Y_(m,i).                          (5.3)
```

They satisfy the literal one-generator identities

```text
U^(p_(m,i))f_(i,m)=Y_(m,i),
product_iU^(p_(m,i))f_(i,m)=H_m.                      (5.4)
```

Thus every physical time in every pair of late rows is separated, while
all equations in Sections 2--4 remain exact.

There is also a fixed-prototype formulation.  Let `S_m` be the
measure-preserving automorphism which swaps replica track `1` with track
`m` at every time and fixes the anchor track.  Then `S_mT=TS_m`, and for
fixed prototypes `g_i=Y_(1,i)`,

```text
Y_(m,i)=S_mg_i,
f_(i,m)=U^(-p_(m,i))S_mg_i.                           (5.5)
```

The model therefore has one fixed mixing `T`, one fixed finite list of
prototype observables, exact equivariance, arbitrary physical separation,
and a huge commuting symmetry group.

The missing condition is precisely

```text
f_(i,m)=f_i                 independently of m.       (5.6)
```

Track permutations in the centralizer are not powers of the cyclic
generator.  Replacing (5.5) by (5.6) would turn this stress into a mixing
`Z`-counterexample, which is not asserted.  The labels in (5.1) alone
cannot substitute for (5.6).

---

## 6. Why the desired sparse theorem is theorem-strength

Consider the following proposed extension of Blum--Hanson.

> **Fixed-role sparse product property `BH_s`.**  For every mixing
> automorphism `T`, every fixed bounded centered
> `f_1,...,f_s`, and every array satisfying the all-cross-row separation
> (1.1),
> 
> ```text
> ||N^(-1)sum_(m<=N) product_iU^(p_i(m))f_i||_2 ->0.  (6.1)
> ```

For `s=1`, (6.1) is the classical strong-mixing Blum--Hanson calculation.
For `s>=2`, it is not a consequence of that theorem.

### Proposition 6.1 (induction strength of `BH_s`)

If a transformation is mixing through order `s` and satisfies `BH_s`,
then it is mixing of order `s+1`.

#### Proof

If order `s+1` failed, the least-order centering reduction would give
fixed bounded centered `f_0,...,f_s` and normalized separated rows such
that, after an ordinary subsequence,

```text
int f_0 product_(i=1)^sU^(p_i(m))f_i dmu ->c!=0.      (6.2)
```

Thin recursively so that every time in a new row is far from every time
in all earlier rows.  This gives (1.1) without changing (6.2).  Pairing
the average in (6.1) with the fixed `f_0` makes its limit equal `c`, a
contradiction.  QED.

Thus a proof of `BH_s` for arbitrary mixing transformations, iterated in
`s`, proves the full multiple-mixing assertion.  Calling it a sparse
Blum--Hanson lemma does not reduce its theorem strength.

There are useful sufficient hypotheses, but each is additional.  For
example, if the complementary moving products form an `L^2`-precompact
family, ordinary mixing is uniform on a finite epsilon-net and one may
apply the one-role Blum--Hanson theorem.  Uniform alpha-mixing, a
quantitative mixing rate plus a controlled block complexity, or boundedness
of `Gamma` on the relevant cyclic tensor closure likewise closes (1.8)--
(1.9).  None follows from qualitative twofold mixing.

---

## 7. Quantifier and circularity audit

1. **All cross gaps.**  Proposition 1.1 and (5.2) use the strong condition
   that times in two different late rows are all separated.  This does not
   improve the original problem: any normalized bad sequence can be
   thinned recursively to have this property.
2. **Ordinary versus Cesaro.**  The replica pair correlations in (2.12)
   are exact ordinary statements.  Cesaro is used only to test a proposed
   contradiction.  No Cesaro conclusion is promoted to the target
   ordinary limit.
3. **Weak mixing of all orders in Cesaro.**  Equations (3.4)--(3.8) show
   exactly how an independently averaged selector box loses the coupled
   diagonal.  A density-one or box-average theorem cannot exclude a sparse
   bad sequence.
4. **Van der Corput.**  Applying it to `H_m` asks for the Gram terms
   `<H_m,H_n>`, which are `2s`-site correlations.  At the least failed
   order only correlations with at most `s` clusters are known.  The
   common-anchor replica theorem forces these Gram terms to be positive
   rather than small.
5. **Tensor powers.**  Proposition 1.1 already grants the strongest
   Hilbert-tensor decay.  Applying diagonal multiplication after that
   limit is invalid by Proposition 1.2 and the exact Bernoulli identities
   (3.2)--(3.3).
6. **Outer translations.**  Formula (4.4) shows that the operation which
   makes Blum--Hanson applicable also separates the anchors and removes
   the response.  Keeping a common anchor restores the nonzero term.
7. **Fixed observables.**  The stress is not a multiple-mixing
   counterexample.  Equations (5.3)--(5.6) record the sole deliberately
   absent datum.  Any argument using that datum must use it before taking
   the Hilbert/Cesaro limit; it cannot recover it afterward from labels,
   stationarity, or centralizer equivariance.
8. **Signed times.**  All positive labels in (5.1) already satisfy the
   adverse separation requirements.  Allowing negative or interlaced
   times does not strengthen a universal Blum--Hanson inference.

---

## 8. Registry classification

The strongest positive lemma is Proposition 1.1: all-cross-row separation
does force the Hilbert tensor Cesaro average to zero.  The strongest
origin-free obstruction is the fixed Bernoulli construction, which
simultaneously has stationary conditional replicas, exact hereditary
common-core convergence, exact collision-free Gram energy, orthogonal
proper coalitions, tensor decay, selector-box dilution, and outer-shift
Blum--Hanson decay.

The exact unresolved step is one of the following equivalent-strength
cyclic-origin upgrades:

```text
fixed role observables + one cyclic generator
    => continuity/closability of diagonal multiplication
       on the selected orbit tensors;                         (8.1)

or

fixed role observables + all-cross-row separation
    => the sparse product estimate BH_s.                      (8.2)
```

Upgrade (8.2) is already a sufficient induction step by Proposition 6.1.
Upgrade (8.1) is only useful if it is proved on exactly the sequences in
Proposition 1.2; generic multiplication is nonclosable.  Hence neither may
be imported as a standard Hilbert-space or weak-mixing lemma.

The replica/Blum--Hanson family is therefore blocked unless a materially
new theorem exploits the fixed-observable cyclic product identity before
the singular diagonal restriction.  More replica density, independent
Cesaro averaging, tensor powers, random phases, or separated outer
translations merely reproduce one of the exact zero limits above.
