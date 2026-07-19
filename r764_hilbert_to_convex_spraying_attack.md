# R-764: Hilbert-flat to convex spraying normalization attack

## 0. Verdict

There is no lossless soft conversion from the physical unit Hilbert flat

```text
H_M=M^(-1/2)sum_(e=1)^M h_e                         (0.1)
```

to positive scalar shift weights of bounded total mass.  The obstruction is
already exact on one completed finite table; it is independent of the
relative-gap catalogue considered in the other R-764 attack.

Squaring the flat coefficients gives the probability vector `p_e=1/M`, but

```text
sum_e p_e h_e=H_M/sqrt(M).                          (0.2)
```

Consequently every fixed linear reader loses exactly `M^(-1/2)`, and the
quadratic response of the synthesized vector loses exactly `M^(-1)`.  The
same loss appears if the marked diagonal coefficient itself is renormalized
from `M^(-1/2)` to `M^(-1)`.

The loss is sharp in a rule-independent sense.  If all address vectors have
the same response to one fixed reader, any nonnegative coefficients which
retain an order-one response must have total mass of order `sqrt(M)`.  For
the flat coefficients themselves,

```text
max_e w_e=M^(-1/2) ->0,
sum_e w_e=sqrt(M),
(max_e w_e)(sum_e w_e)=1.                           (0.3)
```

Thus the small maximum atom does not satisfy the bounded-mass
Blum--Hanson premise.  In its standard near/far estimate the near part stays
of order one.

Random signs, Khintchine averaging, Maurey sampling, and importance or
leverage-score sampling do not improve this tradeoff:

```text
coefficient squares / convex normalization
    -> linear loss M^(-1/2), quadratic loss M^(-1);       SHARP

random signs
    -> preserve identity-Gram energy but can lose the
       fixed all-plus reader by M^(-1/2);                 SHARP

unbiased Maurey reconstruction of H_M
    -> positive coefficient mass sqrt(M);                EXACT

importance / leverage reconstruction of H_M
    -> expected positive coefficient mass sqrt(M),
       for every sampling law;                            EXACT

any bounded-positive-mass conversion retaining every
fixed JOINT response
    -> impossible as a soft implication;                 PROVED

an origin-specific same-T graph theorem producing native
bounded-mass positive shift weights with the inherited mark
    -> still possible and still OPEN.
```

The identity-Gram stress shows that preservation of Hilbert energy is not
release.  A coherent rank-one contraction shows that replacing cross terms
by a positive diagonal mixture can lose `M^(-1)` even for a positive marked
operator.  The fixed-mark R-762 locked-source stress makes the distinction
inside the actual release ledger: an active-set leverage distribution keeps
a positive **diagonal mixture**, but its convex barycenter and its marked
quadratic response vanish, while `lambda=kappa=1` remains unchanged.

All normalization statements below are per completed table.  They do not
assume that a first-swap factorization constant is uniform across depths.
A separate finite WAP or Hilbert factorization may suffice on each fixed
active infinite table.  Growth of the address count alone is therefore not
a no-go for the first swap.  The present obstruction concerns the later
release/spraying step, where the same selected rows must retain a uniformly
positive JOINT marked response.

The identity-Gram and coherent rank-one models are abstract contraction
stresses, and the R-762 conditional-source model is not an actual separated
nonproduct graph hierarchy.  No result here proves or disproves multiple
mixing.

---

## 1. Three normalizations which must not be identified

Let `calH` be a Hilbert space and let

```text
h_1,...,h_M in calH,       H_M=M^(-1/2)sum_e h_e.   (1.1)
```

In the protected graph route the `h_e` may be images of orthogonal address
basis vectors under a contraction, conditional-source vectors, or translated
copies of a physical payload.  The algebra in this section uses no extra
structure.

There are three different objects:

```text
unit Hilbert synthesis:  H_M=M^(-1/2)sum_e h_e;

convex barycenter:       b_p=sum_e p_e h_e,
                        p_e>=0, sum_e p_e=1;

positive diagonal mix:  Gamma_p=sum_e p_e |h_e><h_e|.    (1.2)
```

The third line is an operator mixture, not the pure vector state
`|b_p><b_p|` and not `|H_M><H_M|`.  For a bounded marked operator `A`,

```text
<H_M,A H_M>=M^(-1)sum_(e,f)<h_e,A h_f>,
<b_p,A b_p>=sum_(e,f)p_e p_f<h_e,A h_f>,
Tr(A Gamma_p)=sum_e p_e<h_e,A h_e>.                (1.3)
```

Only the first two expressions contain coherent cross terms.  Positivity of
`A` does not equate any two lines in (1.3).

The physical diagonal trace used at the R-762 entrance is a fourth scalar,

```text
D_M(A)=M^(-1/2)sum_e<h_e,A h_e>.                   (1.4)
```

Changing (1.4) to a probability average does not preserve its scale:

```text
M^(-1)sum_e<h_e,A h_e>=D_M(A)/sqrt(M).             (1.5)
```

Equations (1.2)--(1.5) are typing identities.  A positive diagonal mixture
cannot be relabeled as a fixed linear JOINT reader of a barycenter.

### Proposition 1.1 (exact square-weight loss)

For the flat coefficients `c_e=M^(-1/2)`, put `p_e=|c_e|^2=1/M`.  Then

```text
b_p=H_M/sqrt(M).                                   (1.6)
```

Hence, for every bounded linear reader `ell` and bounded operator `A`,

```text
ell(b_p)=ell(H_M)/sqrt(M),
<b_p,A b_p>=<H_M,A H_M>/M.                         (1.7)
```

If the address flat has `L=M^t` coordinates, the corresponding losses are
`L^(-1/2)=M^(-t/2)` and `L^(-1)=M^(-t)`.

#### Proof

Equation (1.6) is

```text
M^(-1)sum_e h_e=M^(-1/2)H_M.
```

Apply `ell` once and the sesquilinear form induced by `A` twice.  The
`L`-coordinate assertion is the same calculation.  QED.

This loss does not depend on orthogonality, mixing, the mark, or how the
vectors were produced.  To undo it one must multiply the probability
weights by `sqrt(M)`, returning to total coefficient mass `sqrt(M)`.

---

## 2. A sharp bounded-mass no-go

The preceding calculation uses the particular rule `p_e=|c_e|^2`.  The
same tradeoff holds for every positive reweighting on a simple fixed-reader
stress.

### Proposition 2.1 (equal-response lower bound)

Fix a scalar `rho!=0`.  Suppose one fixed reader `ell` satisfies

```text
ell(h_e)=rho/sqrt(M),             1<=e<=M.          (2.1)
```

Then `ell(H_M)=rho`.  For arbitrary coefficients `w_e>=0`,

```text
ell(sum_e w_e h_e)=rho M^(-1/2)sum_e w_e.          (2.2)
```

In particular:

1. if `sum_e w_e<=C`, the retained response is at most
   `C|rho|/sqrt(M)`;
2. if its magnitude is at least `theta|rho|`, then
   `sum_e w_e>=theta sqrt(M)`;
3. every convex distribution, including every leverage distribution, has
   the same response `rho/sqrt(M)`.

All three bounds are equalities.

#### Proof

Sum (2.1) with the coefficients `M^(-1/2)` and `w_e`.  QED.

Thus no choice of positive weights can exploit a hidden subset in the
equal-response configuration.  The conclusion is stronger than failure of
the square-weight rule: no bounded-mass algorithm, even one adapted to the
completed vectors and the reader, preserves this fixed response uniformly.

There is a quadratic version.  Take a unit vector `h` and

```text
h_e=h/sqrt(M).                                     (2.3)
```

Then `H_M=h`.  For every positive coefficient family and `A=I`,

```text
||sum_e w_e h_e||^2=(sum_e w_e)^2/M.               (2.4)
```

An order-one quadratic response again requires total mass of order
`sqrt(M)`.  This is realized by the rank-one contraction

```text
K:ell2([M])->calH,
K delta_e=h/sqrt(M),       ||K||=1.                (2.5)
```

It is therefore legal as an abstract protected-contraction stress.  It is
not asserted to be the completed map of an actual R-519 graph hierarchy.

### 2.1 Why `max w_e ->0` is not enough

For distinct integer shifts `n_e`, a standard positive-weight
Blum--Hanson near/far calculation has the form

```text
||sum_e w_e U^(n_e)f||_2^2
 <=(2K+1) delta S ||f||_2^2 + eta S^2,             (2.6)

S=sum_e w_e,       delta=max_e w_e,                (2.7)
```

when correlations farther than `K` are bounded by `eta`.  Harmless fixed
catalogue constants have been suppressed.

For convex flat weights,

```text
S=1,          delta=1/M,       delta S=1/M.        (2.8)
```

For the physical Hilbert coefficients,

```text
S=sqrt(M),    delta=1/sqrt(M), delta S=1.          (2.9)
```

Thus (2.9) has a vanishing largest coefficient but not a vanishing near
mass.  Even if all off-diagonal correlations are zero, its diagonal square
mass is

```text
sum_e w_e^2=1.                                     (2.10)
```

The usual bounded-mass spraying lemma cannot turn a unit Hilbert flat into
a vanishing convex average.  Equation (2.6) does not rule out a stronger
chronology theorem tailored to a completed table; it identifies the extra
quantitative input such a theorem would need.

---

## 3. Random signs and Khintchine do not preserve the reader

Let independent Rademacher signs `epsilon_e` define

```text
H_epsilon=M^(-1/2)sum_e epsilon_e h_e.             (3.1)
```

For a fixed reader `ell`, put `r_e=ell(h_e)`.  Orthogonality of the signs
gives

```text
E_epsilon |ell(H_epsilon)|^2
 =M^(-1)sum_e|r_e|^2.                              (3.2)
```

The original all-plus response is

```text
ell(H_M)=M^(-1/2)sum_e r_e.                        (3.3)
```

There is no lower comparison from (3.3) to (3.2).  In the equal-response
configuration (2.1), the left side of (3.2) is `|rho|^2/M` while (3.3) is
`rho`.  Khintchine therefore loses the sharp linear factor `M^(-1/2)` on
the fixed reader.

For a quadratic marked response put

```text
B_(e,f)=<h_e,A h_f>.
```

Then

```text
R_+=<H_M,A H_M>=M^(-1)sum_(e,f)B_(e,f),
E_epsilon <H_epsilon,A H_epsilon>
    =M^(-1)sum_e B_(e,e).                          (3.4)
```

Random signs erase the cross terms.  There is no lower comparison even for
`A>=0`.  For (2.3) and `A=I`, every `B_(e,f)=1/M`, so

```text
R_+=1,
E_epsilon <H_epsilon,A H_epsilon>=1/M.             (3.5)
```

Choosing the signs after inspecting a moving current reader does not repair
the fixed JOINT statement: it changes the reader/coefficients after
completion and still produces signed, not positive, shift weights.  Such an
adaptive selection would need its own physical role factorization and
chronology proof.

---

## 4. Maurey sampling preserves the vector only at mass `sqrt(M)`

Let `I_1,...,I_s` be iid uniform on `[M]`.  The unbiased empirical
reconstruction of (1.1) is

```text
Hhat_s=(sqrt(M)/s)sum_(j=1)^s h_(I_j),
E Hhat_s=H_M.                                       (4.1)
```

Every realization of (4.1) has total positive coefficient mass exactly
`sqrt(M)`, counting repetitions.  Let

```text
A_M=sum_e||h_e||^2.
```

Independence gives the exact mean-square error

```text
E||Hhat_s-H_M||^2=(A_M-||H_M||^2)/s.               (4.2)
```

For the identity-Gram family, `A_M=M` and `||H_M||=1`; hence the error is
`(M-1)/s`.  Small relative error requires more than order `M` samples, but
no sample count changes the coefficient mass in (4.1).

The genuine convex empirical average is instead

```text
bhat_s=s^(-1)sum_j h_(I_j),
E bhat_s=H_M/sqrt(M).                              (4.3)
```

It has the sharp loss (1.7).  A favorable trace bound can reduce the sample
count needed in (4.2); it cannot change either (4.1)'s total mass or (4.3)'s
normalization.

---

## 5. Importance and leverage sampling have the same invariant mass

Let `p_e>0`, `sum_e p_e=1`, and sample `I` with law `p`.  The unbiased
one-sample estimator is

```text
X=h_I/[sqrt(M)p_I],
E X=H_M.                                            (5.1)
```

Its expected positive coefficient mass is independent of `p`:

```text
E[1/(sqrt(M)p_I)]
 =sum_e p_e/[sqrt(M)p_e]=sqrt(M).                  (5.2)
```

Its second moment is

```text
E||X||^2=M^(-1)sum_e ||h_e||^2/p_e.                (5.3)
```

Cauchy--Schwarz shows that (5.3) is minimized by
`p_e proportional ||h_e||` on the nonzero support, with minimum

```text
M^(-1)(sum_e||h_e||)^2.                            (5.4)
```

Reader-specific importance sampling replaces `||h_e||` by
`|ell(h_e)|`; it can reduce variance for that reader, but (5.2) is
unchanged.  Normalizing the sampled coefficients to total mass one restores
the factor `M^(-1/2)` loss.  If the leverage scores concentrate on few
addresses, their largest probability atom need not tend to zero.

Both sharp stresses defeat leverage for complementary reasons:

* in the identity-Gram family all norm leverage scores are equal;
* in the coherent rank-one family all norm and fixed-reader leverage scores
  are equal.

No distributional cleverness changes the coefficient normalization in
either model.

---

## 6. The identity-Gram and coherent rank-one stresses

### 6.1 Identity Gram: energy is not release

Let `h_1,...,h_M` be orthonormal.  Then

```text
||H_M||^2=1,
||H_epsilon||^2=1                    for every sign vector,
||M^(-1)sum_e h_e||^2=1/M.                         (6.1)
```

Taking the fixed reader `ell(x)=<H_M,x>` gives

```text
ell(H_M)=1,
E|ell(H_epsilon)|^2=1/M.                           (6.2)
```

Moreover the release quotient for the final coherent sum is

```text
kappa=||sum_e h_e||^2/sum_e||h_e||^2=1.            (6.3)
```

Thus random signs preserve the whole irrelevant Hilbert energy while the
fixed all-plus direction and the required square-root coherent gain are
absent.  A statement only about expected norm cannot replace the JOINT
reader or `G_row-release`.

### 6.2 Coherent rank one: diagonalization loses the response

For (2.3),

```text
H_M=h,
M^(-1)sum_e |h_e><h_e|=M^(-1)|h><h|,
M^(-1)sum_e h_e= h/sqrt(M).                        (6.4)
```

The all-plus pure response against `A=I` is one.  Both the square-weight
barycenter quadratic response and the positive diagonal mixture response
are `1/M`.  This proves that neither coefficient squaring nor sign
diagonalization universally retains a coherent positive mark.

The two stresses should not be conflated.  Identity Gram has maximal
directional spread but no coherent release; rank one has maximal coherence
but exposes the full normalization loss when its cross terms are discarded.

---

## 7. The fixed-mark locked-source stress

R-762 supplies an exact conditional-source family with

```text
N=2L,
M=binom(2L,2)=L(2L-1),                             (7.1)
```

and only the `L` matching edges active.  For those edges

```text
h_j=rho_m B_j,
E|h_j|^2=c,
E[m|h_j|^2]=a>0,                                   (7.2)
```

while different `h_j` are orthogonal and

```text
<m,h_j>=0.                                         (7.3)
```

The physical marked diagonal entrance is

```text
D_M=M^(-1/2)sum_e E[m|h_e|^2]
   =aL/sqrt(M) ->a/sqrt(2)>0.                      (7.4)
```

Uniform coefficient squaring changes it to

```text
M^(-1)sum_e E[m|h_e|^2]
   =aL/M=D_M/sqrt(M) ->0.                          (7.5)
```

This is the exact linear normalization loss inside the marked release
ledger.

Leverage over the active support seems at first to evade (7.5).  Giving the
`L` active edges probability `1/L` has maximum atom `1/L->0` and keeps the
**diagonal mixture**

```text
L^(-1)sum_(j<=L)E[m|h_j|^2]=a.                    (7.6)
```

But its convex barycenter is

```text
b_L=L^(-1)sum_(j<=L)h_j,
||b_L||^2=c/L,
E[m|b_L|^2]=a/L,                                   (7.7)
```

and the fixed linear mark response is zero by (7.3).  Equation (7.6) is a
mixture of marked energies; it is not the marked energy of the synthesized
shift average in (7.7).

Furthermore, the active-support law is read from the completed conditional
source map and replaces the physical uniform address flat by a different
measure.  In this stress the matching itself can be listed in advance, but
that fact supplies no origin-blind rule which identifies an analogous
active support in an actual graph hierarchy while preserving its fixed
mark, role typing, and chronology.

Most importantly, reweighting does not alter the exact release ledgers:

```text
lambda_k=1,
kappa_j=1.                                         (7.8)
```

The full Cartesian protected flat still vanishes.  The example therefore
separates a positive sparse diagonal mixture from the coherent JOINT
response needed by the endpoint.

This is a conditional-source implication stress, not a nonproduct
same-`T` graph construction.  Its role is to block a soft positivity or
sampling inference, not an origin-specific theorem.

---

## 8. Quantifier boundary: first swap versus release

Every identity in Sections 1--7 is stated for one completed address set of
size `M`.  No cross-depth factorization constant occurs.

For the first `b_1 <-> a_2` swap, it can be enough to prove that each fixed
active infinite response table is WAP, or factors through some finite
Hilbert/reflexive object with a constant `C_d` depending on the already
fixed depth.  One then performs the double-limit argument within that
table.  The present calculation does not require `sup_d C_d<infinity` and
does not turn growth of `M` or of the shape count into a first-swap
counterexample.

The release gate has a different quantifier.  Along the selected legal rows
the inherited marked entrance is bounded below by a depth-independent
constant, and the route must retain a positive endpoint coefficient.  A
conversion which loses `M^(-1/2)` at those rows sends that scalar to zero.
Undoing the loss creates mass `sqrt(M)`, outside the bounded-mass spraying
lemma.  This is the normalization firewall proved here.

Accordingly the exact handoff is

```text
per-table finite WAP / separated factorization
 -> the corresponding legal first swap;                        POSSIBLE,
                                                        not attacked here

unit Hilbert address flat
 -> convex probability weights preserving its fixed response; NO SOFT
                                                                 ARROW

unit Hilbert address flat
 -> positive weights preserving response with mass sqrt(M);    TRIVIAL /
                                                                  EXACT

such unbounded-mass weights + ordinary small-max-atom BH
 -> vanishing sprayed average;                                 NOT IMPLIED

actual same-T origin + inherited JOINT mark
 -> native bounded-mass positive weights or a stronger
    quantitative cancellation theorem;                         OPEN.
```

### `G_Hilbert-to-convex-origin` (one sufficient origin lemma)

A sufficient replacement for the failed soft arrow would produce, on the
same selected actual rows and before collision deletion,

1. a fixed finite catalogue of physically typed readers/templates for that
   row;
2. nonnegative scalar shift weights of uniformly bounded total mass;
3. maximum atom tending to zero in every catalogue component;
4. an identity or lower bound transferring the original fixed JOINT marked
   scalar to those same weighted averages with an order-one constant; and
5. the legal chronology needed to spray those averages.

The word "same" in item 4 is essential.  A positive diagonal leverage
mixture such as (7.6), a random-sign energy such as (6.1), or an adaptive
post-completion reader is a different observable.

Rank-one tower arguments avoid the firewall because their shift weights are
native column/intersection probability masses: they are nonnegative and
have total mass at most one before Blum--Hanson is invoked.  They are not
obtained by squaring the coefficients of a unit Hilbert address vector and
then claiming that its original reader survived.

The current R-764 normalization conclusion is therefore sharp but limited:
the four generic transformations do not prove `G_Hilbert-to-convex-origin`
or `G_row-release`.  A new graph-origin identity may still do so.
No result here proves or disproves multiple mixing.
