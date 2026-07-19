# R-178: interlevel decoder syzygies and nonlinear parity collapse

## 0. Scope and verdict

Work in the rigorous trivial-stabilizer normal form of R-170.  Thus a
centered sign process

```text
G=X_0,                     E G=0
```

is mixing through every order below a least failed order `r>=3`, and there
are pairwise-separated Laurent rows

```text
p_m=sum_(i=0)^(r-1)u^(n_i(m)),
muhat(p_m)->rho!=0.                                      (0.1)
```

For the tail gcds `d_M`, every map

```text
Z_M=Phi_(d_M)X                                            (0.2)
```

is almost surely invertible on the source law.  Choose Boolean finite-window
decoders

```text
F_M=D_M(Z_M),                 ||F_M-G||_2<=eta_M,
eta_M->0.                                                  (0.3)
```

If `M<N` and `e_(M,N)=d_N/d_M`, then, on the common source,

```text
F_N=D_N(Phi_(e_(M,N))Z_M).                               (0.4)
```

This note tests whether comparing (0.3) and (0.4) supplies the cross-level
syzygy missing from R-173.  It gives a new exact classification, but no
order descent.

1. Every fixed finite Boolean expression in coherent decoder outputs
   collapses strongly to its restriction to the diagonal where every
   decoder input equals `G`.  At one site that restriction lies in
   `span{1,G}`.  In particular the product of two pulled-back decoders tends
   to the constant one, and its centered norm tends to zero.
2. Products of decoder rows obey a parity law: an odd number converges to
   the original bad `r`-row parity, while an even number converges to one.
   Thus an odd word retains all `r` roles and an even word loses the signal,
   rather than producing a nonzero proper-role detector.
3. Cross-level Walsh expansions do contain exact support cancellations.
   For a product of `k` quotient/decoder cycles, every local residual is

   ```text
   epsilon+d_M c_i,             epsilon=k mod 2.          (0.5)
   ```

   If `d_M` is a nonunit and `epsilon=1`, all `r` residuals are nonzero.
   If `epsilon=0`, some residuals may vanish, but the entire Boolean word is
   near the constant one and its centered `L2` norm vanishes.  Isolating a
   nonconstant Fourier summand from that cancellation would require exactly
   the uncontrolled Walsh/certificate mass which is not available.

The theorem covers arbitrary nonlinear fixed finite expressions and uses no
Walsh `l1` extraction.  Its sharp boundary is growing interlevel complexity:
if the number of decoder inputs grows, diagonal collapse requires the sum of
their classification errors to vanish.  Almost-sure invertibility supplies
no such complexity-times-error estimate.

The unit-gcd, stabilized-nonunit, strict Frobenius, biased-Bernoulli, and
centered R-170 branches are audited below.  Negative and interlaced times are
handled entirely in the Laurent ring.

---

## 1. Exact pullback coherence

For signs, (0.3)--(0.4) give

```text
||F_M-F_N||_2<=eta_M+eta_N,                             (1.1)
P(F_M!=F_N)<=((eta_M+eta_N)^2)/4.                       (1.2)
```

Put

```text
R_(M,N)=F_MF_N.                                        (1.3)
```

Pointwise, `|R_(M,N)-1|=|F_M-F_N|`.  Consequently

```text
||R_(M,N)-1||_2<=eta_M+eta_N,
E R_(M,N)>=1-(eta_M+eta_N)^2/2,
||R_(M,N)-E R_(M,N)||_2<=eta_M+eta_N.                  (1.4)
```

Thus the most immediate cross-level ratio has no nondecaying centered
part.  This conclusion is on the original source law.  It does not assert
that `mu_M=law(Z_M)` and `mu_N=law(Z_N)` are equal, nor that `Phi_e` is a
measure-preserving self-map of either symbolic model.

### Theorem 1.1 (fixed finite nonlinear diagonal collapse)

Let `k` be fixed, let `M_1(j),...,M_k(j)->infinity`, and let

```text
Psi:{-1,1}^k->[-1,1]                                   (1.5)
```

be fixed.  Define its diagonal restriction by

```text
psi_Delta(s)=Psi(s,...,s)=alpha+beta s.                (1.6)
```

Then

```text
||Psi(F_(M_1(j)),...,F_(M_k(j)))-psi_Delta(G)||_2^2
 <=sum_(ell=1)^k eta_(M_ell(j))^2 ->0.                 (1.7)
```

The same conclusion holds for a moving family of Boolean expressions of
bounded arity after passing to a subsequence on which its diagonal
restriction is fixed.  If the arity is allowed to grow, (1.7) remains valid
provided the sum on the right tends to zero.

#### Proof

The two expressions in (1.7) agree whenever every `F_(M_ell)=G`.  Their
difference is at most two.  Since signs satisfy

```text
P(F_M!=G)=||F_M-G||_2^2/4<=eta_M^2/4,                  (1.8)
```

the union bound gives (1.7).  Every function on the two-point diagonal has
the affine form (1.6).  There are only four Boolean diagonal restrictions,
which proves the bounded-arity moving statement after a subsequence.  QED.

If the expression in Theorem 1.1 is centered, its limit is `beta G` because
`E G=0`.  Hence a fixed finite interlevel expression has only two possible
centered outcomes:

```text
beta=0:       its centered L2 norm tends to zero;
beta!=0:      it recovers the already known fixed sign G.               (1.9)
```

Neither is a new detector.  The second outcome can retain the known defect
only when it is placed in all `r` remote roles.

### Fixed local offsets

The same proof permits finitely many fixed offsets.  An input
`U^aF_M` converges strongly to `U^aG`; therefore a fixed finite nonlinear
expression converges to one fixed block observable of `G`.  At fewer than
`r` pairwise-separated role centers its centered correlations vanish by the
already known lower mixing orders.  If the offsets or the number of inputs
move without a complexity-times-error bound, Theorem 1.1 supplies no
compactness.  This is the exact quantifier boundary, not a missing use of
the fixed-offset theorem.

---

## 2. Remote rows: odd retains the defect, even becomes constant

Let

```text
A_m=chi_(p_m)(X)=product_i U^(n_i(m))G,
P_(m,M)=product_i U^(n_i(m))F_M.                       (2.1)
```

Telescoping products of signs gives, uniformly in the row index,

```text
||P_(m,M)-A_m||_2<=r eta_M.                            (2.2)
```

### Proposition 2.1 (interlevel row parity)

For fixed `k` and levels `M_1,...,M_k`,

```text
||product_(ell=1)^k P_(m,M_ell)-A_m^k||_2
 <=r sum_(ell=1)^k eta_(M_ell).                        (2.3)
```

Consequently, as the decoder accuracies tend to zero,

```text
k odd:       product_ell P_(m,M_ell) -> A_m;
k even:      product_ell P_(m,M_ell) ->1.             (2.4)
```

#### Proof

Replace the factors `P_(m,M_ell)` one at a time by the same sign `A_m` and
use (2.2).  Since `A_m^2=1`, (2.4) follows.  QED.

The proposition is stronger than a comparison of two Walsh expansions: it
classifies the complete nonlinear Boolean products before any scalar
coefficient is selected.  An even product may have many nonconstant Fourier
terms, but their aggregate centered part tends to zero.  An odd product has
the original `r`-role defect and has not lowered its order.

More generally, apply Theorem 1.1 separately at each role and center the
resulting local words.  A role whose diagonal restriction is constant has
vanishing centered norm.  Every other role converges to a scalar multiple
of `G`.  Thus a product involving `s<r` nonconstant remote roles tends to
zero by order-`s` mixing, whereas the case `s=r` is precisely the available
failed order.  No product law for the full `r`-fold joining is asserted.

---

## 3. Quotient cycles and the exact interlevel residual ledger

For `m>=M`, put

```text
q_(m,M)=p_m/d_M,
Q_(m,M)=chi_(q_(m,M))(Z_M).                            (3.1)
```

Then, pointwise on the source,

```text
Q_(m,M)=chi_(p_m)(X)=A_m.                              (3.2)
```

Normalize the decoder approximation by this exact quotient parity:

```text
C_(m,M)=Q_(m,M)P_(m,M).                               (3.3)
```

Equations (2.1)--(2.2) imply

```text
||C_(m,M)-1||_2<=r eta_M.                              (3.4)
```

Hence every fixed product of interlevel cycles is again near one, and its
centered norm is bounded by the sum of the right sides of (3.4).

The following ledger records exactly where apparent lower-cluster terms can
occur.  It uses finite Walsh expansions only as a pointwise algebraic
bookkeeping device; no coefficient is extracted and no Walsh norm is used.

### Theorem 3.1 (odd nonunit cycles keep all roles; even syzygies vanish in aggregate)

Fix a base level `M`, levels `M_1,...,M_k>=M`, and one later row
`m>=max_l M_l`.  Write

```text
e_l=d_(M_l)/d_M.                                       (3.5)
```

In the Walsh expansion of `product_l C_(m,M_l)`, a term indexed by local
decoder words `a_(l,i)` pulls back to the source character with Laurent
polynomial

```text
(k mod 2)p_m+sum_(l,i)u^(n_i(m))d_(M_l)a_(l,i)
 =sum_i u^(n_i(m))
      ((k mod 2)+d_M sum_l e_l a_(l,i)).               (3.6)
```

If `d_M` is a nonunit and `k` is odd, every one of the `r` local residuals
in (3.6) is nonzero.  Once the finitely many decoders are fixed, all `r`
translated residual supports are pairwise separated for sufficiently late
rows.

If `k` is even, a local residual may be zero through the genuine
interlevel syzygy

```text
sum_l e_l a_(l,i)=0.                                  (3.7)
```

Nevertheless the entire Boolean product satisfies

```text
||product_l C_(m,M_l)-1||_2
 <=r sum_l eta_(M_l),
||product_l C_(m,M_l)-E product_l C_(m,M_l)||_2
 <=r sum_l eta_(M_l).                                 (3.8)
```

Thus the support-lowering even sectors do not yield a fixed nondecaying
centered detector at the aggregate level.

#### Proof

At level `M_l`, a decoder character `chi_a(Z_(M_l))` pulls back to
`chi_(d_(M_l)a)(X)`.  The `k` quotient characters contribute `k p_m`, which
is `(k mod 2)p_m` over `F_2`.  Grouping the source polynomial around the
`r` row centers proves (3.6).

If an odd residual vanished, then

```text
1=d_M sum_l e_l a_(l,i),                              (3.9)
```

so `d_M` would divide a Laurent unit and would itself be a unit.  This is
impossible in the stated branch.  Finiteness of the chosen decoder windows
and pairwise separation in (0.1) give the cluster statement.  For even `k`,
(3.7) is possible.  Finally, (3.8) follows by telescoping (3.4), and the
centered norm is no larger than the distance to the constant one.  QED.

Theorem 3.1 is the exact answer to the proposed interlevel cancellation.
Unlike the one-level residual `1+d_Ma`, a two-level decoder ratio has source
word

```text
d_M(a+e_(M,N)b),                                      (3.10)
```

which can vanish.  But this zero residual belongs to the near-constant
ratio `F_MF_N`.  The theorem does not claim that every individual
nonconstant Walsh sector is small: under the non-Haar law the Walsh
characters are not orthogonal.  Passing from (3.8) to one favorable sector
would reintroduce an uncontrolled Walsh `l1` or certificate-mass estimate,
which has deliberately not been used.

---

## 4. The growing-complexity boundary

For a Boolean expression with decoder inputs indexed by a finite set `I`,
the proof of Theorem 1.1 gives the rate-free estimate

```text
P(some decoder input differs from its source sign)
 <=(1/4)sum_(j in I)eta_j^2.                           (4.1)
```

Thus bounded arity is not essential; the sufficient condition is

```text
sum_(j in I_M)eta_j^2 ->0.                             (4.2)
```

No converse complexity control follows from almost-sure invertibility.  A
candidate syzygy whose number of decoder occurrences grows may keep the
right side of (4.1) bounded away from zero.  Rechoosing each decoder to be
more accurate changes its window and can change the required occurrence
count.  This is a nonlinear classification-error version of R-173's
certificate-weight boundary, obtained without Fourier extraction.

Normalizing a vanishing discrepancy does not solve the problem.  The functions

```text
(F_MF_N-E(F_MF_N))/||F_MF_N-E(F_MF_N)||_2             (4.3)
```

may move through ever larger windows and have no nonzero strong limit.
Qualitative mixing cannot test this normalized moving family as one fixed
observable.

---

## 5. Mandatory branch audits

### 5.1 Unit tail gcd

If the normalized tail gcd is the unit `d_M=1`, then `Z_M=X`.  One may take
the exact decoder `F_M=G`, with zero error.  Every interlevel ratio is
identically one and every normalized cycle is the tautology

```text
chi_(p_m)(X) product_i U^(n_i(m))G=1.                 (5.1)
```

In (3.6), an odd residual `1+a` may vanish because the unit divides one;
this is exactly (5.1), not a centered detector.  Approximate alternative
decoders collapse to the same diagonal by Theorem 1.1.  For global-Sidon or
superlacunary bad rows, the collision bound of R-173 still prevents any
bounded family of common shifts from lowering the `r` physical sites.  The
interlevel comparison adds no geometry in the unit chart.

### 5.2 Stabilized nonunit gcd

If `d_M=d` is eventually a fixed nonunit, every late output process is the
same `Z=Phi_dX`; the different `D_M` are merely different finite
approximations to the same measurable inverse coordinate.  Here `e_l=1`
and (3.6) becomes

```text
sum_i u^(n_i(m))((k mod 2)+d sum_l a_(l,i)).           (5.2)
```

Odd products have `r` nonzero clusters.  Even products can cancel but are
near constant.  R-167 additionally forces `wt(p_m/d)->infinity`; decoder
coherence supplies no bounded presentation of those quotients and no CA
cycle between distinct laws, since the chart transition is already the
identity.

### 5.3 Strict Frobenius growth

Let

```text
p_M=(1+u+u^2)^(2^M)=1+u^(2^M)+u^(2^(M+1)),
d_M=p_M.                                               (5.3)
```

Then the tail gcd grows strictly and `q_(M,M)=1`, while

```text
Z_N=Phi_(d_N/d_M)Z_M.                                 (5.4)
```

The quotient characters agree after pullback exactly as in (3.2).  Formula
(3.6) remains the whole interlevel algebra: an odd product at base `M` has
`r` nonzero residual clusters because `p_M` is a nonunit; an even product
may use divisibility syzygies but is near constant.  Although
`d_(M+1)/d_M` can have low weight, (5.4) relates two different symbolic
laws.  Decoder coherence does not turn it into a cellular fixed point, so
R-167's low-weight CA fixed-point theorem cannot be invoked.

The toral top-only Frobenius state shows that the Laurent identities alone
permit the persistent coefficient and all proper-row zeros; it is
nonmixing.  Hence no additional scalar conclusion may be inserted before
using the fixed-source mixing hypothesis.

### 5.4 Biased Bernoulli Frobenius inverse tower

For iid biased bits with sign mean `g!=0`, the strict Frobenius family (5.3)
has

```text
muhat(p_M)=g^3!=0,
H_(d_M)=0,                                             (5.5)
```

and every cellular chart is almost surely invertible.  Its finite inverse
decoders obey (0.4) and therefore every conclusion of Sections 1--4.  Yet
the source is Bernoulli of all orders: correlations of centered fixed block
observables at separated times vanish.  Odd decoder words recover only the
uncentered coordinate `G`, even words recover one, and centered interlevel
ratios vanish in `L2`.

This model has exact compatible inverses at every level and strict degree
growth, so it rules out any conclusion based only on the interlevel decoder
equations.  It is not a least-order witness: its one-site mean and all
proper raw row moments are nonzero.

### 5.5 Centered R-170 normal form

R-170 is the legitimate branch for the hypothetical obstruction.  Its
threshold lift is centered, preserves the original arbitrary separated bad
rows and every lower mixing order, and has trivial periodic translation
stabilizer for every Laurent kernel.  Therefore the decoders (0.3) exist
for the original fixed centered sign, with no quotient loss.

Theorem 1.1 then has no constant odd component: every centered fixed finite
interlevel word either tends to zero or to a scalar multiple of `G`.
Proposition 2.1 says that the latter retains the defect only across all `r`
roles.  Theorem 3.1 says that every odd nonunit quotient cycle retains all
`r` residual clusters, while every even support-lowering aggregate has
vanishing centered norm.  This audit uses only the trivial-stabilizer and
centered conclusions of R-170; it does not import any local-tag
standardization assertion.

The centered asymmetric primitive Markov process used in R-170 supplies the
complementary stress test.  All its Laurent maps are almost surely
invertible and all interlevel decoders exist, but it mixes of every order,
so no fixed nondecaying detector is produced by coherence alone.

---

## 6. Exact surviving target

The interlevel comparison proves more than the single-level calculation in
one respect: it identifies every bounded nonlinear decoder syzygy before
Fourier expansion.  It also closes that bounded route.

To obtain an order descent from the actual off-diagonal inverse tower, one
still needs at least one of the following genuinely new inputs:

```text
(A) a growing interlevel Boolean word for which
    sum of decoder classification errors ->0,
    while its diagonal restriction cancels at least one role and its
    centered norm stays bounded below;

(B) a cross-level compactness theorem producing a fixed nonzero strong
    limit from normalized discrepancies;

(C) a source-specific identity preventing cancellation among the even
    low-cluster Fourier sectors without using an uncontrolled Walsh l1
    norm.                                                       (6.1)
```

Alternative (A), as written, is impossible for same-site decoder inputs by
Theorem 1.1 unless additional moving offsets or quotient characters are
used; those additions must then be controlled uniformly.  Alternative (B)
is absent in the biased-Bernoulli and centered-Markov inverse towers.
Alternative (C) is precisely information not contained in the chart
coherence equations.

Thus no `<r`-cluster syzygy and no fixed nondecaying detector has been
obtained.  The new theorem is a sharp no-go classification: bounded
interlevel coherence collapses to parity, and the first possible escape is
growing complexity tied quantitatively to decoder error and to the actual
one-generator off-diagonal origin.

## 7. Quantifier audit

1. Every fixed decoder window, every fixed interlevel expression, and every
   local offset is chosen before the late bad-row index tends to infinity.
2. Pairwise separation is used only after all residual supports in (3.6)
   are fixed.  No ordering or positivity of the integer times is used.
3. Negative times are Laurent monomials; divisibility and (3.6) are valid in
   `F_2[u,u^(-1)]` without change.
4. Theorem 1.1 is an `L2` classification-error estimate.  It assumes no
   Fourier orthogonality, Walsh `l1` bound, decoder radius bound, or mixing
   rate.
5. Low-cluster terms in an even Walsh expansion are not individually called
   small.  Only their complete Boolean aggregate is proved near constant.
6. No equality of `mu_M` and `mu_N`, no cellular fixed point, and no source
   centralizer is inferred from the almost-sure chart isomorphism.
7. The biased-Bernoulli and toral laws are stress models, not least-order
   mixing counterexamples.  The centered R-170 lift is used only
   conditionally on the assumed hypothetical obstruction.
