# Independent hostile audit of R-683

## Verdict

The scoped mathematical claims in `posterior_transport_r683.md` survive the
audit after two local clarifications recorded below.  In particular, the
common-tail theorem is an exact consequence of sigma-algebra containment,
the reverse martingale theorem, and conditional-expectation contraction.
It does not compare posterior laws from two different rows and supplies no
order descent.

This verdict is deliberately narrow.  It certifies the stated posterior
ledger, its finite countermodels, and the strength classification.  It does
not certify Rokhlin's multiple-mixing conjecture, a cross-row peacock, a
bicausal gluing, or a fixed proper-role localization theorem.

## 1. Signed chronological normalization

Suppose a bad row is

```text
(a_0(m),...,a_(r-1)(m))
```

with all pairwise differences escaping.  The following operations in the
source report are legitimate.

1. There are only `r!` order permutations.  One infinite subsequence has a
   fixed permutation `sigma` satisfying

   ```text
   a_(sigma(0))(m)<...<a_(sigma(r-1))(m)
   ```

   for every retained `m`.  Thus the sets are relabeled once, not by a
   moving permutation.

2. Put `b_m=a_(sigma(0))(m)` and replace every time by `a_i(m)-b_m`.
   With `U^n f=f o T^n`, invariance gives

   ```text
   integral product_i U^(a_i(m)) 1_(A_i) dmu
    = integral product_i U^(a_i(m)-b_m) 1_(A_i) dmu.
   ```

   This is valid for negative `b_m` because `T` is invertible.

3. The normalized adjacent gaps are among the original pairwise
   differences.  Hence they all tend to infinity.  In particular
   `N_m=n_1(m)->infinity`.

Failure of an ordinary limit supplies a subsequence on which the bounded
correlation defect converges to a nonzero `rho`: first retain a subsequence
whose absolute defect is bounded below, then a convergent subsubsequence.
No Cesaro or density-one change is hidden here.

The audit checker tests a fixed nonidentity ordering of named roles across
several signed rows and checks common-translation invariance in the stated
Koopman sign convention.

## 2. Least-failed-order posterior lemma

Let `r>=3` be the least failed order, let `S=1_(B_0)`, and let

```text
X_(j,m)=U^(n_j(m))1_(B_j),
G_(m,I)=sigma(X_(j,m):j in I).
```

For a proper `I subsetneq {1,...,r-1}`, every atom of
`(S,(X_j)_(j in I))` is an intersection of at most `r-1` fixed sets or
their complements at pairwise-separated times.  Mixing of all lower orders
therefore makes its finite table converge to the product table.  For an atom
`C` of `G_(m,I)`, including atoms of probability zero under the limiting
table only through the denominator-free expression,

```text
integral |E(S-p|G_(m,I))| dmu
  =sum_C |E((S-p)1_C)|.
```

Thus every proper posterior tends to `p` in ordinary `L1`.

For the full remote rectangle

```text
D_m={X_(1,m)=...=X_(r-1,m)=1},
```

lower-order mixing gives

```text
P(D_m)->product_(j>=1) p_j.
```

Consequently

```text
c_m=E((S-p)1_(D_m))
   =[E(S1_(D_m))-product_j p_j]
     +p[product_(j>=1)p_j-P(D_m)]
   ->rho.
```

For any integrable mean-zero `F`,

```text
||F||_1=2 sup_C |integral_C F dmu|.
```

Taking `F=E(S-p|G_(m,r-1))` and `C=D_m` yields exactly the claimed
`liminf >=2|rho|`.  This proof uses indicators and atoms directly, so no
functional-analytic reformulation weakens the measurable-set conclusion.

The independent checker verifies all these identities for hard and soft
parity laws, including complements, zero-mass hard-parity atoms, and both
signs of the top coefficient.

## 3. Tail sigma-algebras and the tower identity

Let `alpha` be the finite join of the level-set partitions of the finitely
many fixed readers.  Set

```text
F_N^+=join_(ell>=N) U^ell alpha,
T_+=intersection_N F_N^+,
Z_N=E(S|F_N^+),
H=E(S|T_+).
```

The inclusions used in Theorem 3.1 are exact:

```text
sigma(X_(j,m)) subseteq U^(n_j(m)) alpha subseteq F_(N_m)^+
```

for every `j>=1`, because `n_j(m)>=N_m=n_1(m)`.  Therefore
`G_(m,k) subseteq F_(N_m)^+` for every chronological cut `k`.  The tower
property then gives, with no approximation,

```text
E(Z_(N_m)|G_(m,k))
 =E(E(S|F_(N_m)^+)|G_(m,k))
 =E(S|G_(m,k))=M_(m,k).
```

The fields `F_N^+` decrease with `N`; their intersection is `T_+`.
Reverse martingale convergence gives

```text
||Z_N-H||_1->0.
```

Since `N_m->infinity`, conditional-expectation contraction gives

```text
||M_(m,k)-E(H|G_(m,k))||_1
 <=||Z_(N_m)-H||_1->0.
```

The right side is independent of `k`, so the statement is genuinely
uniform over the finitely many cuts.  It is not uniform over arbitrary
readers or over a growing number of cuts, and the source makes neither
claim.

All inclusions and conditional expectations are understood modulo null
sets in the completed sigma-algebras.  Conditional expectation and the
tower property are invariant under changing representatives, so the
standard-space/null-set convention introduces no extra hypothesis.

## 4. Common-source convex order

For one fixed row the fields

```text
G_(m,0) subseteq ... subseteq G_(m,r-1)
```

are nested.  Hence, for

```text
tilde M_(m,k)=E(H|G_(m,k)),
```

the tower property gives

```text
E(tilde M_(m,k+1)|G_(m,k))=tilde M_(m,k).
```

This proves the rowwise convex-order chain.  Moreover

```text
E(H|sigma(tilde M_(m,k)))=tilde M_(m,k),
```

so the displayed coupling to the common terminal `H` really is a martingale
coupling.  Quadratic Pythagoras and conditional Jensen then give the exact
energy identities and equality cases in the source.

For two different rows, however, their observation fields need not be
nested.  Knowing that both posterior laws are below `Law(H)` in convex order
does not compare them.  Even their literal coupling on the source space need
not satisfy either cross-row martingale equation.  The audit checker builds
two incomparable finite observation fields of one common source and verifies
simultaneously:

* each posterior is a conditional expectation of the same `H`;
* each is below `H` by every finite call-function test;
* neither conditional mean of one row posterior given the other equals the
  conditioning posterior.

Thus the report correctly stops before a cross-row peacock or bicausal
claim.

## 5. Bregman and weighted-cut identities

For a bounded martingale coupling `E(W|V)=V` and a differentiable convex
`phi` on an open neighborhood of the ranges,

```text
E[phi'(V)(W-V)]=0,
```

so the Bregman cost is exactly the difference of endpoint convex energies.
The same calculation telescopes along a finite martingale.  Therefore
strict convexity detects equality of one increment but cannot select one
martingale coupling among couplings with fixed endpoint laws.

The source was locally clarified at the binary-entropy endpoints.  The
function

```text
v log v+(1-v)log(1-v)
```

is not differentiable at `0,1`.  Under a martingale coupling, the fibers
`V=0` and `V=1` force `W=V` almost surely.  With the usual extended KL
convention, conditioning on `V` (or smooth endpoint regularization) gives
the same entropy-difference identity.  No endpoint derivative is now used
literally.

For the adjacent-cut variables, the checked identity is

```text
Q_(k+1)=E(h_k(Y_k)Q_k|R_(k+1)).
```

Here `h_k Q_k` is `R_k`-measurable and `R_(k+1) subseteq R_k`, so orthogonal
projection gives the Pythagorean formula.  The multiplier changes the target
with `k`; `(Q_k)` is not silently treated as a Doob martingale.

## 6. Parity equality cases

For

```text
nu_theta(x)=2^(-r)(1+theta product_i x_i),
```

direct summation gives every proper marginal as the fair product law.  With
`S=X_0`, all proper reveal posteriors vanish and the full posterior is

```text
theta product_(j>=1) X_j.
```

For the moving-prefix cut ledger,

```text
Q_0=1,
Q_k=theta product_(i>=k)X_i  (1<=k<r),
Q_r=theta.
```

Thus `X_k Q_k=Q_(k+1)` for every interior cut `k>=1`; every interior
projection gap is exactly zero, including at the hard endpoints.  The audit
checker exhausts `3<=r<=7`, positive, negative, zero, soft, and hard values
of `theta` with exact rational arithmetic.

## 7. Realizability stresses

### Primitive finite-shape Markov compiler

For a normalized shape

```text
0=d_0<...<d_(r-1)=K
```

and `|theta|<1`, every de Bruijn edge in the source transition kernel has
strictly positive probability.  Row sums are one.  For a fixed successor,
the two possible predecessor values of coordinate `x_0` cancel the parity
term because `d_0=0`; hence the uniform `K`-word law is stationary.  Any
target `K`-word is appended in `K` steps, so the `K`th transition matrix is
strictly positive.  The finite-state chain is primitive, and its stationary
two-sided shift is mixing of all finite orders.

Summing the uniform stationary law over unused coordinates gives exactly

```text
2^(-r)(1+theta product_j e_j)
```

on the selected shape.  The audit checker independently verifies row sums,
column stationarity, `K`-step reachability, and selected laws for positive
and negative signed shapes.  This compiler depends on the one shape and is
not an infinite fixed-reader bad row.

### Fitted Bernoulli row

The source now spells out the offsets.  For the left Bernoulli shift
`(Tx)_q=x_(q+1)`, a reader at site `-t_i` is moved by `U^(t_i)` to site zero.
Choosing the first `r-1` component readers and the final
`N product_j A_j` reader therefore realizes the soft-parity table on one
prescribed row.  The offsets, hence the cylinder readers, depend on that
row.  The example refutes only a universal one-row inequality.

### Gaussian zigzag

The coefficients in the report satisfy

```text
sum_(n>=1)|a_n|=sum_(k>=1)3*16^(-k)=1/5,
```

so the continuous spectral density obeys `w>=1-2/5=3/5`.  Its covariance
coefficients tend to zero.  For finite Gaussian blocks at pairwise escaping
translates, every cross-covariance tends to zero, hence the joint Gaussian
law tends to the product; the Gaussian shift is mixing of all orders.

The sign-posterior magnitude is

```text
c_n=(2/pi)arcsin(a_n).
```

Because `arcsin` is strictly increasing on the positive coefficient range,
the sequence of symmetric two-point posterior laws grows from `2k-1` to
`2k` and shrinks from `2k` to `2k+1`.  This rules out either global
chronological convex-order direction while remaining an all-orders-mixing
stress, not a counterexample to the target.

### Common-terminal bouquet

Exact enumeration confirms that every proper coalition is independent of
the secret, the full posterior is `theta` times the share parity, and two
different row posteriors have squared distance

```text
2 theta^2(1-theta^2).
```

Thus a common terminal alone gives no cross-row compactness or summable
energy.  The bouquet is correctly labeled abstract/moving-reader and is not
claimed as an off-diagonal limit of fixed readers.

## 8. Exact frontier and circularity audit

The proved conclusion of Theorem 3.1 is a star:

```text
row posterior  --->  common terminal H
```

for every row separately.  It supplies neither arrows between rows nor a
way to delete a physical role.  The Gaussian and bouquet models verify that
the missing arrows are not generic consequences of a common source,
stationarity, mixing powers, or convex order.

The proposed fixed proper-role localization conclusion in Section 10 would
produce a nonzero ordinary correlation defect involving `q<r` fixed
observables on a pairwise-separated row.  At a least failed order this
directly contradicts lower-order mixing.  Therefore such a universal
localization theorem is target-sufficient; it is not an intermediate lemma
proved by R-683.  The source correctly classifies this as the unresolved
order-descent step and does not smuggle it into a compactness, transport, or
strict-convexity assertion.

The quantifier audit found no replacement of ordinary convergence by a
subsequence after the initial legitimate extraction of a bad convergent
subsequence, no moving reader in the positive tail theorem, no assumption
that each originally named time is positive, no arithmetic-progression
restriction, and no induction from order three to all higher orders.

## 9. Repairs and verification

Two scope-preserving repairs were made with `apply_patch`:

1. Lemma 5.1 now states an open-neighborhood differentiability hypothesis,
   and its entropy corollary treats endpoint posterior values with the
   extended KL convention.
2. The fitted Bernoulli stress now gives the explicit cylinder offsets for
   the chosen shift convention.

Run both checkers:

```text
python3 verify_r683_posterior_transport.py
python3 verify_audit_r683_posterior_transport.py
```

Expected final lines:

```text
all exact R-683 posterior-transport checks passed
all independent hostile R-683 audit checks passed
```

The independent checker covers signed normalization, indicator posteriors,
the finite tower/contraction/common-source ledger, endpoint martingale
fibers, all parity cut identities, primitive signed-shape compilers,
Bernoulli offsets, common-terminal separation, and the Gaussian coefficient
zigzag.  It does not claim to computationally prove an infinite
measure-theoretic theorem.

Final SHA-256 values are reported externally after the files are frozen, so
the audit report does not contain a self-invalidating hash of itself.
