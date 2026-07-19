# R-439: iid-window martingales and finitary coding-radius collisions

## 0. Verdict

This branch tests a nonalgebraic one-dimensional route: approximate every
moving orbit read by a function of a local iid window, then use disjointness
of the windows at a separated row.  It gives a clean quantitative theorem,
but only under an additional factor-of-iid or finitary-coding hypothesis.

Let `xi=(xi_j)_(j in Z)` be iid.  For bounded observables `Y_i` and disjoint
source windows `W_i`, put `Y_i^loc=E(Y_i|W_i)`.  Then

```text
|E product_i Y_i-product_i E Y_i|
 <=sum_i ||Y_i-Y_i^loc||_1.                          (0.1)
```

For a stationary finite-alphabet finitary factor with coding radius `R`, a
hybrid-source coupling gives the stronger joint-law estimate

```text
||Law(X_(n_1),...,X_(n_r))-Law(X_0)^(tensor r)||_TV
 <=r P(R>floor((g-1)/2)),                             (0.2)
```

where `g=min_(i!=j)|n_i-n_j|`.  Consequently every product of contractions
has mixing defect at most twice the right side.  In particular, a top row
coefficient `|rho|` with centered coordinate reads forces

```text
P(R>floor((g-1)/2)) >= |rho|/(2r).                   (0.3)
```

Every measurable factor of iid is also covered qualitatively by (0.1),
because its finite-window martingale errors tend to zero.  Thus factors of
iid are mixing of all orders, with (0.1) recording the exact observable-wise
rate.

The mechanism does not start from ordinary twofold mixing.  Pair mixing is
a fixed-test limit and supplies neither an iid source representation nor a
coding/coalescence tail.  Nontrivial zero-entropy mixing systems, rank-one
systems, and general non-Bernoulli mixing systems lie outside the premise.
Adding an independent Bernoulli coordinate does not make the old observable
a function of that coordinate.  Therefore (0.1)--(0.3) identify a sharp
sufficient hypothesis and a necessary tail obstruction, not an unrestricted
order descent.

The proof is valid for arbitrary finite alphabets and bounded interactions;
no parity or linear structure is used.

---

## 1. The deterministic iid-window inequality

Let `(B^Z,lambda^Z,S)` be an iid shift.  Fix bounded random variables
`Y_1,...,Y_r` with `||Y_i||_infinity<=1`.  For sub-sigma-fields
`W_1,...,W_r`, define

```text
Y_i^loc=E(Y_i|W_i),
alpha_i=||Y_i-Y_i^loc||_1.                           (1.1)
```

### Lemma 1.1 (disjoint-window martingale bound)

If the sigma-fields `W_i` are mutually independent, then

```text
|E product_(i=1)^r Y_i-product_(i=1)^r E Y_i|
 <=sum_(i=1)^r alpha_i.                              (1.2)
```

#### Proof

Conditional expectations are contractions in `L^infinity`, so every
`|Y_i^loc|<=1`.  Telescoping one factor at a time gives the pointwise bound

```text
|product_iY_i-product_iY_i^loc|
 <=sum_i|Y_i-Y_i^loc|.                               (1.3)
```

The localized variables are independent and preserve their means:

```text
E product_iY_i^loc=product_iE Y_i^loc=product_iE Y_i. (1.4)
```

Integrating (1.3) proves (1.2).  QED.

For anchored observables of the iid shift, take

```text
W_(i,L)=sigma(xi_j:|j-n_i|<=L),
Y_(i,L)=E(Y_i|W_(i,L)).                               (1.5)
```

If `min_(i!=j)|n_i-n_j|>2L`, these windows are disjoint.  Hence

```text
|E product_iY_i-product_iEY_i|
 <=sum_i ||Y_i-Y_(i,L)||_1.                          (1.6)
```

The lemma also allows different left and right radii, provided the resulting
integer intervals are disjoint.

### Corollary 1.2 (measurable factors of iid)

Let `X_n=F(S^n xi)` be any stationary factor of iid, and let
`f_1,...,f_r` be fixed bounded functions of one output coordinate.  Put

```text
a_i(L)=||f_i(X_0)-E(f_i(X_0)|xi_[-L,L])||_1.          (1.7)
```

For a separated row with minimum gap greater than `2L`,

```text
|E product_i f_i(X_(n_i))-product_iE f_i(X_0)|
 <=sum_i a_i(L).                                     (1.8)
```

Since the iid windows increase to the full source sigma-field, the
martingale convergence theorem gives `a_i(L)->0`.  First choose one fixed
`L`, and only then let the row gaps exceed `2L`; (1.8) proves mixing of every
fixed order.  There is no moving-observable or limit-exchange step.

For a cylinder read of output radius `b`, replace `L` by `L+b`.  For a
bounded interaction of several coordinates in one cluster, localize the
entire fixed cluster before separating it from the other clusters.

---

## 2. Finitary codes: a joint-law coupling with an explicit tail

Assume now that `A` is finite and `F:B^Z->A` is a shift-equivariant
finitary code.  A coding radius `R(xi)<infinity` means that

```text
F(xi) is fixed by xi_[-R,R]: every extension of that block
has the same output.                                  (2.1)
```

Put `X_n=F(S^nxi)` and

```text
tau(L)=P(R>L).                                        (2.2)
```

### Theorem 2.1 (disjoint-cell hybrid coupling)

Let `n_1<...<n_r`.  Choose pairwise disjoint deterministic integer cells
`C_i` with

```text
[n_i-L_i,n_i+L_i] subset C_i.                        (2.3)
```

Then there is a coupling of `(X_(n_i))_(i<=r)` with independent variables
`(X_i')_(i<=r)`, each having the law of `X_0`, such that

```text
P((X_(n_i))_i !=(X_i')_i)<=sum_i tau(L_i).            (2.4)
```

Consequently

```text
||Law((X_(n_i))_i)-Law(X_0)^(tensor r)||_TV
 <=sum_i tau(L_i).                                    (2.5)
```

#### Proof

For each `i`, construct a full iid field `xi^(i)` as follows.  On `C_i` it
equals the original field `xi`; off `C_i` use a fresh iid field belonging
only to `i`.  The cells are disjoint, so the random sources used by the full
fields `xi^(1),...,xi^(r)` are disjoint.  The fields are therefore
independent, and each has the original iid law.

Let

```text
X_i'=F(S^(n_i)xi^(i)).                                (2.6)
```

These outputs are independent with the required marginal.  If the original
coding radius at `n_i` is at most `L_i`, (2.3) says that the original and
hybrid sources agree on a certifying block, so `X_(n_i)=X_i'`.  A union
bound gives (2.4), and the coupling characterization of total variation
gives (2.5).  QED.

For minimum gap

```text
g=min_(i!=j)|n_i-n_j|,
L=floor((g-1)/2),                                    (2.7)
```

the symmetric blocks in (2.3) are disjoint and can be extended to Voronoi
cells.  Thus

```text
||Law((X_(n_i))_i)-Law(X_0)^(tensor r)||_TV<=r tau(L). (2.8)
```

For arbitrary contractions `f_i:A->[-1,1]`, total variation gives

```text
|E product_i f_i(X_(n_i))-product_iE f_i(X_0)|
 <=2r tau(floor((g-1)/2)).                            (2.9)
```

The constant two is the usual conversion from total variation to tests in
`[-1,1]`.  If the `f_i` are centered and the left side has modulus at least
`rho`, rearranging (2.9) proves (0.3).

### Asymmetric and block-code forms

If the output is certified by `[n-R^-,n+R^+]`, choose the boundary of
adjacent cells at any point between their anchors.  The right side of (2.5)
becomes the sum of the corresponding probabilities that a certifying
interval exits its assigned cell.  A fixed output block of radius `b` is
covered by

```text
2r tau(floor((g-1)/2)-b)                             (2.10)
```

when the argument of `tau` is nonnegative.

The proof also applies to a random finite query set rather than an interval:
replace `{R<=L_i}` by the event that a certifying query set is contained in
`C_i`.  What matters is **certified containment in deterministic disjoint
cells**.

---

## 3. Why random disjointness alone is not enough

It is tempting to condition on the event that the realized random coding
neighborhoods of the `r` sites are disjoint and then declare the outputs
independent.  This is generally invalid.  The neighborhoods are selected
from the same source; conditioning on their shapes or on their disjointness
can couple the values they reveal.

The hybrid proof avoids this selection bias.  The cells are fixed before the
source is sampled, the replacement fields are genuinely independent, and a
coding certificate is used only to show equality under the coupling.  The
same distinction applies to randomized decision trees and stopping sets:

```text
random query sets happen to be disjoint
        does not imply conditional independence;
certified query sets stay in preassigned disjoint cells
        gives the coupling bound (2.5).               (3.1)
```

If `E_i` is the event that the `i`th certified query set leaves its cell,
the sharp form retained by the proof is

```text
TV<=P(union_i E_i)<=sum_iP(E_i),                      (3.2)
```

so dependence between the escape events need not be discarded when it can
be estimated directly.

---

## 4. Neighboring mixing coefficients

The coding estimate is an observable/source version of a standard block
factorization bound.  If a stationary finite-alphabet name has an absolute
regularity coefficient `beta(a,b)` between two specified separated block
sigma-fields, their joint law is within `beta` of the product law (under the
total-variation convention used here).  Splitting an ordered `r`-tuple one
gap at a time yields

```text
||Law(X_(n_1),...,X_(n_r))-tensor_iLaw(X_(n_i))||_TV
 <=sum_(j=1)^(r-1) beta_j,                            (4.1)
```

where `beta_j` is the coefficient for the actual left/right blocks at the
`j`th split.  Uniform `beta(g)->0` therefore implies all-order mixing.

Ordinary measure-theoretic twofold mixing is much weaker.  It says

```text
mu(A intersect T^(-n)B)-mu(A)mu(B)->0                (4.2)
```

for each fixed pair `A,B`.  It does not take a supremum over the moving
block atoms created by the other row sites.  Replacing (4.2) by a uniform
coefficient in (4.1) is precisely the moving-block uniformity absent from
the multiple-mixing problem.

Likewise, an arbitrary stationary process may be generated sequentially
from iid uniforms using conditional kernels, but the construction can retain
an infinite boundary condition or have no coalescence time.  A coupling-from-
the-past or `g`-measure uniqueness estimate with tail `tau` would recover
(2.9); pair mixing does not supply that tail.

---

## 5. Stress tests and rate boundary

### 5.1 An iid random-address process with arbitrarily slow decay

Let `(R_n,Z_n)` be iid, where `R_n` is nonnegative integer-valued with mass
function `p` and `Z_n` is a fair sign independent of all radii.  Define

```text
X_n=Z_(n+R_n).                                        (5.1)
```

This is a finite-output finitary factor with coding radius at most `R_n`.
For `d>0`,

```text
E X_0X_d=P(R_0=d+R_d)=sum_(s>=0)p_(s+d)p_s.           (5.2)
```

The coefficient tends to zero, but there is no universal rate.  Given any
candidate rate `b(d)->0`, choose a sparse sequence `d_j`, `j>=1`, with
`b(d_j)<2^(-j-2)`, and take `p_0=1/2`, `p_(d_j)=2^(-j-1)`.  Then the single
`s=0` term in (5.2) is `2^(-j-2)`, so the proposed rate fails along that
subsequence.  The
coding tail in (2.9), rather than qualitative finitariness, is the necessary
quantitative datum.

### 5.2 Finite block codes and changing models

For any one finite separated shape, a block code whose window spans the
shape can realize an arbitrary finite interaction law.  As the shape moves,
the required block-code radius moves as well.  A sequence of such codes says
nothing about one fixed process.  In one fixed code, (2.9) forces every
fixed-order separated interaction to decay.

The regenerative hyperedge process of R-419 has the same ledger.  A large
shape is active only when the origin lies at the start of its rare renewal
block.  Its top coefficient is the block-start intensity times the local
interaction coefficient and therefore tends to zero.  This is a marker-tail
version of the escape probability in (3.2).

### 5.3 Why a Bernoulli product extension does not help

Given an arbitrary mixing system `(X,T)`, the product of `T` with an iid
shift is still mixing.  But an old observable `f(x)` is independent of the
new iid coordinate; its conditional expectations on iid windows are the
constant `E f`, not approximations to `f`.  Thus adding random bits does not
create the source representation required by Lemma 1.1.

Nontrivial zero-entropy mixing transformations give an especially clear
boundary: they cannot be recovered as nontrivial factors of a finite-entropy
completely-positive-entropy Bernoulli source, while their fixed partitions
can still witness all the moving-block issues in (4.2).  Rank-one and other
non-Bernoulli mixing systems likewise need not have a finitary iid coding.

---

## 6. Exact frontier

The proved implications are

```text
finite iid-window L1 approximation + separated windows
       => (0.1);

finitary iid coding with tail tau + minimum gap g
       => joint TV at most r tau(floor((g-1)/2));

persistent r-row defect rho
       => coding tail at half the gap at least rho/(2r).       (6.1)
```

These statements are alphabet-free, interaction-free, and retain the exact
one-dimensional orbit provenance.  They close factor-of-iid, finitary,
coupling-from-the-past, and any other model which supplies the required
localization tail.

They do not provide that tail from twofold mixing.  Doing so would turn the
fixed-test limit (4.2) into uniform moving-block decoupling and would already
prove the desired induction step.  Thus the branch yields a useful
quantitative exclusion criterion for any proposed countermodel, but no
unrestricted multiple-mixing theorem is claimed.
