# R-561: normal pairings, triangular extraction, and the Fredholm obstruction

## 0. Scope and outcome

Assume that `T` is mixing and that `r>=3` is its least failed mixing order.
At `r=3`, after centering and thinning, there are bounded functions
`h,f,g` and separated rows `(0,a_m,b_m)` such that

```text
x_m=U^(a_m)f ->0 weak-star in L-infinity,
y_m=U^(b_m)g ->0 weak-star in L-infinity,
int h x_m y_m dmu ->lambda!=0.                       (0.1)
```

The bilinear form

```text
B(x,y)=int hxy dmu                                   (0.2)
```

is separately normal.  This note tests whether normality plus the special
`Z`-orbit origin forces compactness or a forbidden two-point correlation.

The exact conclusions are these.

1. The defect may be witnessed by centered unimodular `h,f,g`.  After an
   arbitrarily small further thinning, the orbit synthesis maps `X,Z` from
   `ell2` into `L2(mu)` satisfy

   ```text
   X^*X=I+trace-class,
   Z^*Z=I+trace-class,
   Z^*M_hX=lambda I+trace-class.                      (0.3)
   ```

   Here `M_h` is unitary because `|h|=1`.  The trace-class errors can be
   made as small as desired.  Thus the strongest triangular extraction is
   an infinite Fredholm identity block, not a compact operator.

2. Dunford--Pettis gives weak compactness of
   `M_h:L-infinity->L1`, but (0.1) proves that it is not norm compact on the
   weak-star-null row.  Kadec--Pelczynski kills only the disjoint-support
   branch; uniform boundedness leaves the equiintegrable/Rademacher branch.
   Weak Banach--Saks annihilates separate Cesaro averages but loses the
   synchronized diagonal by a factor `1/N`.

3. Grothendieck--Pietsch factorization is exact here:

   ```text
   |B(x,y)|
    <=||h||_1 ||x||_(L2(|h|dmu/||h||_1))
                ||y||_(L2(|h|dmu/||h||_1)).          (0.4)
   ```

   For unimodular `h`, this is just the invariant `L2(mu)` factorization
   through a unitary multiplier.  It supports an orthonormal diagonal and
   supplies no Schatten, compact, or summability conclusion.

4. An exact abstract XOR array has

   ```text
   B(x_i,y_j)=delta_(ij)                              (0.5)
   ```

   while all coordinate sequences are bounded weak-star null and every
   proper same-row marginal is product.  It simultaneously saturates
   normality, uniform integrability, Hilbert factorization, Kadec--
   Pelczynski, and Banach--Saks.  This is a sharp countermodel to every
   origin-blind compactness assertion.

5. The XOR array does not automatically have separated same-orbit
   provenance.  Its direct shift realization fixes the parity sign and is
   nonmixing; the matched role times also have bounded difference.  In a
   Bernoulli shift, fixed finite Walsh observables have exactly zero triple
   correlation once `|a|`, `|b|`, and `|a-b|` exceed their supports.  A
   general mixing same-orbit realization of the separated XOR diagonal
   would itself be a counterexample to multiple mixing, so it cannot be
   assumed or rejected by the Banach-space identities.

The route therefore gives a fully quantified orbit-subsequence theorem and
a sharp abstract countermodel.  It does not produce compactness, a fixed
two-point Koopman coefficient, or order descent.  The missing property is a
`Z`-equivariant successor relation between the two extracted `ell2` bases;
an arbitrary sparse bad row supplies no such relation.

---

## 1. Reduction to a separately normal form

Let a bad triple joining be a cluster of

```text
(x,T^(a_m)x,T^(b_m)x),
|a_m|,|b_m|,|a_m-b_m|->infinity.                     (1.1)
```

Its proper marginals are product.  The centered top multilinear form is
nonzero.  On a nontrivial standard mixing probability space, centered
unimodular functions span `H_0`: identify the nonatomic space with the
circle and use its nonconstant Fourier characters.  Multilinearity and
`L2` continuity therefore give centered unimodular witnesses

```text
|h|=|f|=|g|=1,
int h U^(a_m)f U^(b_m)g dmu ->lambda!=0.             (1.2)
```

After multiplying one witness by a scalar phase, take `lambda>0` if
desired.

Mixing implies weak-star nullity.  For example, if `q in L1`, approximate
`q` in `L1` by an `L2` function and use

```text
int q U^n f dmu -> int qdmu int fdmu=0.              (1.3)
```

Thus the sequences in (0.1) are bounded weak-star null.

The form (0.2) corresponds to

```text
M_h:L-infinity(mu)->L1(mu),       M_hx=hx.            (1.4)
```

For fixed `y`, `hy in L1`, and for fixed `x`, `hx in L1`.  Hence `B` is
separately `sigma(L-infinity,L1)` continuous.  Joint sequential
weak-star continuity is exactly what fails in (0.1).

### General least order

For `r=s+1`, choose centered unimodular witnesses
`f_0,...,f_s` and put

```text
h=f_0,
x_m=product_(j=1)^(s-1) U^(p_j(m))f_j,
y_m=U^(p_s(m))f_s.                                  (1.5)
```

The sequence `y_m` is weak-star null by mixing.  For fixed `q in L1`,
approximate `q` by a bounded test.  The pairing with `x_m` is an
`s`-point correlation, strictly below order `r`, so least-order minimality
makes it tend to zero.  Thus (1.5) reduces every least-order defect to the
same bilinear problem.  Only at `r=3` is `x_m` itself one Koopman translate;
at higher order it is a moving lower-order word.

---

## 2. What Dunford--Pettis does and does not say

The image of the `L-infinity` unit ball under (1.4) is dominated by
`|h|`:

```text
|M_hx|<=|h|.                                         (2.1)
```

It is uniformly integrable.  The Dunford--Pettis compactness criterion
therefore gives

```text
M_h(B_(L-infinity)) is relatively weakly compact in L1. (2.2)
```

Moreover, weak-star nullity of `x_m` gives

```text
M_hx_m ->0 weakly in L1,                             (2.3)
```

because the dual tests of `L1` are precisely `L-infinity` functions.

There is no norm conclusion.  For the unimodular witnesses,

```text
||M_hx_m||_1=1.                                      (2.4)
```

Indeed, (0.1) alone gives the quantitative lower bound

```text
||M_hx_m||_1>=|B(x_m,y_m)|/||y_m||_infinity.         (2.5)
```

The classical Dunford--Pettis property of `C(K)` spaces concerns sequences
which are weakly null against the **full** dual of `L-infinity=C(K)`, not
merely weak-star null against the predual `L1`.  Equations (2.2)--(2.4)
therefore show that no retained defect sequence can be Banach-weak null.
Singular functionals in `(L-infinity)^*` may detect it.  Replacing
weak-star convergence by weak convergence is an invalid strengthening of
mixing.

If `M_h` were norm compact, (2.3) and relative norm compactness would force
`||M_hx_m||_1->0`, contradicting (2.5).  The defect thus certifies
noncompactness of this particular image sequence.  On a nonatomic space
that is expected: a nonzero multiplication operator contains infinitely
many Rademacher directions.

---

## 3. Quantified triangular extraction

The separate normality which fails on the diagonal is very effective away
from it.  This gives the strongest theorem of the route.

### Theorem 3.1 (trace-class Fredholm compression)

Assume (1.2), and let `epsilon>0`.  There is a subsequence, relabelled by
`i`, and synthesis operators

```text
X,Z:ell2->L2(mu),
Xe_i=x_i,
Ze_i=conjugate(y_i),                                 (3.1)
```

such that

```text
||X^*X-I||_(S1)<epsilon,
||Z^*Z-I||_(S1)<epsilon,                             (3.2)

||Z^*M_hX-lambda I||_(S1)<epsilon.                   (3.3)
```

For `epsilon<min(1,|lambda|)`, `X` and `Z` are isomorphic embeddings and
`Z^*M_hX` is invertible.  Its essential norm is `|lambda|`.

#### Proof

All three sequences

```text
x_m,
conjugate(y_m),
M_hx_m                                                 (3.4)
```

are weakly null in `L2`.  The first two assertions follow from mixing; the
third follows because `M_h` is a fixed bounded `L2` operator.  Their norms
are one.

For fixed `i`, separate normality gives

```text
<M_hx_i,conjugate(y_j)>->0       as j->infinity,      (3.5)
```

and the reverse fixed-`j` limit also vanishes.  Recursively select the
`k`-th new row so that every new Gram or cross entry involving an earlier
row is smaller than a prescribed number `eta_i eta_k`, where
`sum_i eta_i<infinity`.  At the same time require

```text
|<M_hx_i,conjugate(y_i)>-lambda|<eta_i^2.             (3.6)
```

Choose the `eta_i` so that the sum of the absolute values of all displayed
errors is below `epsilon`.

An infinite matrix whose entries are absolutely summable is trace class,
with trace norm at most the sum of the entry moduli.  Equations
(3.5)--(3.6) therefore give (3.2)--(3.3).  Since
`M_h` is unitary on `L2` when `|h|=1`, all maps are correctly typed.
Neumann's lemma gives the invertibility claims.  Compact perturbations do
not change essential norm, proving the last assertion.  QED.

### Interpretation

The cross-row matrix is, up to arbitrarily small trace-class error,

```text
lambda  0       0      ...
0       lambda  0      ...
0       0       lambda ... .                         (3.7)
```

This is not a precursor of compactness.  It is the identity on an infinite
Hilbert block.  The same theorem would hold for a pair of abstract
Rademacher systems, where the errors are exactly zero.

---

## 4. Kadec--Pelczynski and the disjoint/equiintegrable split

Fix `1<=p<infinity`.  Every sequence in (1.2) and (3.4) is uniformly
bounded in `L-infinity`, hence uniformly `p`-equiintegrable:

```text
sup_m int_(|v_m|>K)|v_m|^p dmu=0       once K exceeds the bound. (4.1)
```

The Kadec--Pelczynski decomposition separates, after a subsequence, an
equiintegrable part from a part supported on pairwise disjoint measurable
sets `E_i`.  Uniform boundedness makes the latter vanish quantitatively:

```text
||v_i 1_(E_i)||_p<=C mu(E_i)^(1/p)->0.                (4.2)
```

Thus no seminormalized disjoint `ellp` branch can carry (0.1).  What
remains is the equiintegrable branch.  Kadec--Pelczynski does not make that
branch norm compact; independent Rademacher signs lie in it.

At `p=2`, Theorem 3.1 is the exact quantitative refinement.  For finite
scalars `(c_i)`, (3.2) gives

```text
(1-epsilon)||c||_2^2
 <=||sum_i c_ix_i||_2^2
 <=(1+epsilon)||c||_2^2,                             (4.3)
```

and the same for the `y_i`.  Hence the surviving geometry is the allowed
`ell2` branch, not a compact branch.  No passage `p->infinity` is valid:
Rademacher sums have fixed-`p` size `Theta(sqrt(N))` but `L-infinity` size
`N`.

---

## 5. Exact Grothendieck--Pietsch/Hilbert factorization

For general nonzero `h`, put

```text
dnu=|h|dmu/||h||_1,
theta=h/|h|.                                         (5.1)
```

Cauchy--Schwarz gives the exact domination

```text
|B(x,y)|
 <=||h||_1||x||_(L2(nu))||y||_(L2(nu)).              (5.2)
```

This is the relevant Grothendieck--Pietsch factorization.  In the real
case it is implemented by

```text
Jx=x,
Ky=theta y,
B(x,y)=||h||_1 <Jx,Ky>_(L2(nu)).                     (5.3)
```

For complex functions one uses the conjugate Hilbert space in the second
slot.  No compact map occurs in (5.3).

The covariance tradeoff is explicit.  Usually `nu` is not `T` invariant,
so (5.3) does not turn the translates into a unitary representation.  For
the unimodular witnesses, however, `nu=mu`; the representation is unitary
and the intervening multiplier `M_h` is itself unitary.  The outcome is
then exactly the noncompact compression (3.3).

Pietsch domination and absolute summability control arbitrary finite
families through Hilbert square functions.  They do not say that the
factor maps are Hilbert--Schmidt or compact.  An orthonormal basis passing
through the identity Hilbert operator is the elementary counterexample.

There is also no Grothendieck double-limit contradiction.  For the thinned
matrix

```text
c_(ij)=B(x_i,y_j),                                   (5.4)
```

both iterated limits are zero:

```text
lim_i lim_j c_(ij)=lim_j lim_i c_(ij)=0.             (5.5)
```

The nonzero value lies on the synchronized diagonal `i=j`.  The exact
Kronecker matrix `delta_(ij)` already has (5.5), so Grothendieck's criterion
does not compare the needed diagonal with either Fubini order.

---

## 6. Weak Banach--Saks and the missing diagonal

Weak Banach--Saks in `L1` gives a subsequence whose Cesaro means of
`M_hx_i` converge to zero in norm.  Theorem 3.1 supplies the explicit
Hilbert estimate

```text
||N^(-1)sum_(i<=N)x_i||_2
 <=sqrt((1+epsilon)/N),                              (6.1)
```

and similarly for `y_i` and `M_hx_i`.  Hence their `L1` Cesaro means also
vanish.

Separate averaging loses the defect:

```text
B(N^(-1)sum_(i<=N)x_i,
  N^(-1)sum_(j<=N)y_j)
 =lambda/N+o(1/N).                                   (6.2)
```

The synchronized average does not:

```text
1/N sum_(i<=N)B(x_i,y_i)->lambda.                    (6.3)
```

Equivalently,

```text
B(N^(-1/2)sum_(i<=N)x_i,
  N^(-1/2)sum_(j<=N)y_j)->lambda.                    (6.4)
```

The normalized sums in (6.4) have bounded, not vanishing, `L2` norm.
Thus Banach--Saks proves exactly the scaling already compatible with an
orthonormal diagonal.

In tensor language,

```text
t_N=1/N sum_(i<=N)x_i tensor y_i                     (6.5)
```

has Hilbert-tensor norm `Theta(N^(-1/2))`, while the multiplication
functional takes the nonzero value approaching `lambda`.  This does not
contradict bounded bilinearity on `L-infinity`: pointwise multiplication is
not continuous for the Hilbert tensor norm on a nonatomic space.

---

## 7. Exact Rademacher/XOR countermodel

Let `s=r-1>=2`.  On a product sign space take a fixed fair sign `H` and
independent fair signs

```text
epsilon_(j,m),          1<=j<s, m>=1.                (7.1)
```

Define the `s` moving roles by

```text
X_(j,m)=epsilon_(j,m),                  1<=j<s,
X_(s,m)=H product_(j<s)epsilon_(j,m).                 (7.2)
```

Then

```text
H product_(j=1)^s X_(j,m)=1                           (7.3)
```

for every `m`.  The same-row law of
`(H,X_(1,m),...,X_(s,m))` is the hard XOR law: every proper coordinate
marginal is product.

Each role sequence is bounded weak-star null.  For a cylinder test, choose
`m` outside its finite support; at least one fresh fair sign in (7.2) has
zero conditional mean.  Approximation extends the conclusion to every
`L1` test.

The complete cross-row identity is

```text
E[H product_(j=1)^s X_(j,m_j)]
 =1   if m_1=...=m_s,
 =0   otherwise.                                    (7.4)
```

Indeed, after the two copies of `H` cancel, role `j<s` contributes
`epsilon_(j,m_j)epsilon_(j,m_s)`, whose mean is zero unless
`m_j=m_s`.

At `r=3`, put

```text
x_m=epsilon_m,
y_m=H epsilon_m,
h=H.                                                 (7.5)
```

Then

```text
B(x_i,y_j)=delta_(ij),
M_hx_i=y_i.                                          (7.6)
```

Thus (3.2)--(3.3) hold with zero error and `lambda=1`.  The sequences are
orthonormal in `L2`, uniformly integrable in every finite `Lp`, and have
Rademacher `ell2` spreading.  Their Cesaro means have exact `L2` square
`1/N`.  The multiplier is a unitary.  This single example simultaneously
blocks all origin-free compactness, disjointness, summability, and
Banach--Saks inferences audited above.

---

## 8. Can the XOR diagonal have one-orbit provenance?

The abstract construction does not answer that question.

### 8.1 Its direct shift extension fails the hypotheses

Shift the row index `m` in every epsilon track and leave `H` fixed.  Then
the variables in (7.2) are translates, but `H` is a nonconstant invariant
function, so the transformation is not ergodic or mixing.  Moreover the
matched raw and parity roles occur at the same row index; their translate
gap is bounded.  This extension therefore has neither required property.

### 8.2 Exact Bernoulli--Walsh audit

For the two-sided Bernoulli shift, let

```text
chi_A=product_(k in A)epsilon_k                       (8.1)
```

for a finite set `A subset Z`.  Fixed Walsh characters satisfy

```text
int chi_H U^a chi_F U^b chi_G dmu
 =1  iff H symmetric_difference (F+a)
          symmetric_difference (G+b)=empty,
 =0  otherwise.                                     (8.2)
```

If `F,G` are nonempty and `|a|`, `|b|`, `|a-b|` exceed the three support
diameters and offsets, the sets in (8.2) are pairwise disjoint.  Their
symmetric difference cannot be empty, so the correlation is zero.  Finite
Walsh expansion gives the same conclusion for centered cylinder
observables, and approximation is the usual all-orders mixing proof.

Thus the canonical mixing Rademacher orbit cannot realize (7.6) along a
separated row.  It can realize the identity compression with `a_i=b_i`
(take `h=1` and the same coordinate orbit), showing that same-orbit origin
without the escaping internal gap is still insufficient.

### 8.3 The general status

A family `(x_m,y_m)` by itself specifies no stationary joint law at all
other integer translates.  To write

```text
x_m=U^(a_m)f,
y_m=U^(b_m)g                                           (8.3)
```

one must extend its correlations to a positive-definite, translation-
consistent `Z` process.  The Banach-space theorems do not construct such an
extension.  If a mixing extension satisfied (8.3), the separation in
(1.1), and (7.3), it would already be a failure of mixing of order `r`.
Ruling out every such extension is the original multiple-mixing problem,
not a consequence of Kadec--Pelczynski or Grothendieck factorization.

The XOR array is therefore a sharp identity-level stress, not a claimed
mixing counterexample.

---

## 9. Why no forbidden fixed two-point correlation emerges

The synthesis maps in Theorem 3.1 remember the selected rows but not a
fixed successor action on their indices.  In general

```text
U^(a_(i+1)-a_i)x_i=x_(i+1),
U^(b_(i+1)-b_i)y_i=y_(i+1),                          (9.1)
```

and both exponents depend on `i`.  An arbitrary separated sequence may be
superlacunary, so no thinning makes either difference constant.  Therefore
`X` and `Z` do not intertwine one bilateral shift on `ell2` with a fixed
power of `U`.

For `alpha,beta in ell2`, (3.3) gives the static identity

```text
<M_h Xalpha,Zbeta>
 =lambda<alpha,beta>+<Kalpha,beta>,       K in S1.   (9.2)
```

This is a coefficient of the fixed multiplication operator `M_h`, not a
coefficient `<F,U^nG>` at an escaping lag.  Packing the `i`-th matched row
into fixed vectors assigns it coefficients `alpha_i,beta_i`, which tend to
zero.  Selecting the moving lag `b_i-a_i` therefore loses the individual
matched weight unless a new coherent shift relation is proved.  Bessel's
inequality is the same `ell2` capacity obstruction.

Adjoint composition does not help:

```text
M_h^*M_h=M_(|h|^2)=I                                (9.3)
```

for the unimodular witnesses.  The Gram is maximally noncompact.  Replacing
the synchronized compression in (3.3) by an independently ordered limit
would erase `lambda`, while identifying the two limits would be the same
forbidden diagonal/Fubini exchange as in (5.5).

A genuinely new theorem would have to use the integer labels to turn
(3.3) into a compact Koopman intertwiner or a fixed-lag coefficient.  None
of the normal Banach-pairing tools supplies that step.

---

## 10. Exact gap and mechanism registry

- **Family.** Separately normal `L-infinity` multilinear forms,
  Dunford--Pettis weak compactness, Kadec--Pelczynski decomposition,
  Grothendieck--Pietsch Hilbert factorization, weak Banach--Saks, and
  cross-row triangular extraction.
- **Proposed mechanism.** Use weak-star nullity of each moving role and
  separate normality to turn a nonzero synchronized product into a compact
  factor or a fixed two-point Koopman correlation forbidden by mixing.
- **Strongest proved theorem.** Centered unimodular witnesses admit a
  further same-orbit thinning for which the two orbit synthesis maps are
  almost isometries and their multiplication compression is
  `lambda I+S1`, with arbitrarily small trace-class error.  This is a fully
  quantified one-`T` statement and proves a Fredholm noncompact block, not
  compactness.
- **Exact unresolved gap.** Produce, from the arbitrary integer labels, a
  fixed `ell2` successor action intertwined with one Koopman power, or
  otherwise turn the noncompact multiplier compression into a compact
  Koopman intertwiner.  Sparse rows provide no constant increment, and
  separate normality controls only ordered off-diagonal limits.
- **Strength classification.** The triangular theorem, weak compactness,
  factorization, and Banach--Saks estimates are exact but strictly weaker
  than order descent.  The abstract XOR array refutes every version which
  omits same-orbit separated provenance.  Bernoulli Walsh characters show
  that this provenance is a real extra constraint, not a relabelling.
- **Tests.** Exact Rademacher biorthogonality, general hard XOR proper
  marginals, the complete Kronecker cross-row tensor, `1/sqrt(N)`
  Banach--Saks scale, trace-class diagonal extraction, finite Walsh
  symmetric-difference correlations, bounded-gap same-orbit identity, and
  superlacunary absence of a successor shift.
- **Adversarial objections retained.** The XOR process is not a mixing
  separated same-orbit realization.  The Kadec--Pelczynski theorem leaves
  the equiintegrable branch.  Pietsch factorization has no Schatten bound.
  Full-dual weak convergence is not supplied by mixing.  No moving test is
  treated as fixed, no rate of mixing is used, and no diagonal limit is
  exchanged with an ordered limit.

**Status.** Completed exact normal-pairing/compactness audit.  The report
proves the trace-class Fredholm compression theorem and supplies a sharp
XOR countermodel, but no compactness, fixed two-point decay, order descent,
or unrestricted multiple-mixing conclusion.
