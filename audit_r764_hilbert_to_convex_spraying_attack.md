# Independent hostile audit of R-764 Hilbert-to-convex spraying

## 0. Verdict

**ACCEPT, with no material defect.**

All normalization losses in the frozen primary are exact.  Squaring the
coefficients of a unit Hilbert flat produces a probability barycenter
smaller by `M^(-1/2)` and a quadratic response smaller by `M^(-1)`.
Conversely, every unbiased positive reconstruction of the original flat
has expected coefficient mass `sqrt(M)`.  Equal-response and coherent
rank-one families show that both alternatives are sharp and cannot be
improved by inspecting the completed vectors or the reader.

The weighted Blum--Hanson estimate has the correct controlling product
`delta S`.  For the physical coefficients `delta=M^(-1/2)` and
`S=sqrt(M)`, the product and the diagonal square mass both equal one.
Thus a vanishing largest coefficient alone is not spraying.

Random signs preserve identity-Gram norm but erase the fixed all-plus
reader and coherent cross terms at exactly the claimed scale.  Uniform
Maurey sampling, arbitrary importance sampling, and norm- or
reader-leverage sampling obey the stated variance and invariant-mass
identities.  None converts the physical flat into positive bounded-mass
weights while retaining its original fixed response.

The R-762 locked-source specialization is also exact.  Active-support
leverage gives a diffuse probability law and retains a positive diagonal
mixture, but its convex barycenter has norm square `c/L` and marked
quadratic response `a/L`.  It does not change `lambda=kappa=1` or create a
Cartesian release.

The scope is correctly limited.  These are release-normalization
obstructions on completed finite tables.  They do not attack the
possibility of a separate WAP/reflexive factorization for each fixed active
infinite first-swap table, and they do not require a factorization constant
uniform across depths.  An origin-specific same-`T` identity producing
native probability masses or a stronger cancellation theorem remains
open.  No multiple-mixing theorem or counterexample is claimed.

The verified ledger is

```text
coefficient squares normalized to probability
 -> linear loss M^(-1/2), quadratic loss M^(-1);       EXACT / SHARP

positive reconstruction retaining an order-one equal response
 -> coefficient mass at least order sqrt(M);          EXACT / SHARP

physical Hilbert coefficients
 -> max atom tends to zero but delta*S=1;              EXACT

random signs
 -> identity-Gram norm retained, fixed reader may lose
    M^(-1/2) in rms and coherent quadratic response M^(-1); SHARP

unbiased Maurey/importance reconstruction
 -> expected positive coefficient mass sqrt(M);       EXACT

R762 active-support leverage diagonal mixture
 -> convex barycenter or coherent JOINT release;       FALSE

generic normalization attacks
 -> G_Hilbert-to-convex-origin or G_row-release;        NOT PROVED

per-table WAP first-swap route;                        UNTOUCHED
```

---

## 1. Typing and square-weight loss

For

```text
H_M=M^(-1/2)sum_e h_e,
p_e=1/M,
b_p=sum_e p_eh_e,
```

one has the vector identity

```text
b_p=H_M/sqrt(M).
```

It follows for every linear reader `ell` and bounded operator `A` that

```text
ell(b_p)=ell(H_M)/sqrt(M),
<b_p,A b_p>=<H_M,A H_M>/M.
```

No independence, orthogonality, or positivity assumption is used.  For
`L=M^t` address coordinates the losses become `M^(-t/2)` and `M^(-t)`.

The primary also correctly distinguishes three different objects:

```text
|H_M><H_M|,
|b_p><b_p|,
Gamma_p=sum_e p_e|h_e><h_e|.
```

The last is a mixed diagonal operator and has no coherent cross terms.  For
a marked operator `A`, `Tr(A Gamma_p)` is not generally the marked response
of either synthesized vector.  Positivity of `A` does not repair this
typing mismatch.

The same scale appears for a diagonal entrance.  Replacing its physical
coefficient `M^(-1/2)` by `M^(-1)` multiplies the scalar by
`M^(-1/2)` exactly.

---

## 2. Sharp positive-mass lower bound

Assume a bounded fixed reader satisfies

```text
ell(h_e)=rho/sqrt(M)
```

for every address.  Then `ell(H_M)=rho`, while for arbitrary nonnegative
weights

```text
ell(sum_e w_eh_e)=rho M^(-1/2)sum_e w_e.
```

Consequently bounded total mass gives a response of order at most
`M^(-1/2)`, and retaining a fixed positive fraction of `rho` requires mass
at least that fraction times `sqrt(M)`.  Equality holds.

This stress can be realized with uniform reader norm: take a fixed unit
vector `h`, put `h_e=h/sqrt(M)`, and use `ell(x)=<h,x>`.  Then `H_M=h` and

```text
||sum_e w_eh_e||^2=(sum_e w_e)^2/M.
```

The map `K delta_e=h/sqrt(M)` is a contraction of norm one, since its
defining coefficient vector has `ell2` norm one.  Thus the sharpness example
does not hide an unbounded reader or an illegal abstract protected norm.

---

## 3. Weighted Blum--Hanson ledger

For distinct integer shifts and nonnegative weights, expansion of the norm
square gives

```text
||sum_e w_eU^(n_e)f||_2^2
 <=(2K+1)delta S||f||_2^2+eta S^2,
S=sum_e w_e,
delta=max_e w_e,
```

when far correlations are bounded by `eta`.  The interval of radius `K`
around any distinct integer shift contains at most `2K+1` other indexed
shifts, which proves the near-pair bound.

For convex flat weights, `S=1`, `delta=1/M`, and the diagonal mass is
`1/M`.  For the physical coefficients,

```text
S=sqrt(M),
delta=1/sqrt(M),
delta S=1,
sum_e w_e^2=1.
```

Even with all off-diagonal correlations zero, the physical synthesis has
unit norm.  Repeated physical shifts could only make the near clustering
harder; the distinct-shift calculation is already sufficient for the
normalization no-go.

---

## 4. Random signs

For `H_epsilon=M^(-1/2)sum_e epsilon_eh_e` and
`r_e=ell(h_e)`, Rademacher orthogonality gives

```text
E|ell(H_epsilon)|^2=M^(-1)sum_e|r_e|^2.
```

In the equal-response family this equals `|rho|^2/M`, whereas the all-plus
reader equals `rho`.  Thus the rms response loses `M^(-1/2)` sharply.

For `B_(e,f)=<h_e,A h_f>`, sign averaging keeps only the diagonal:

```text
E<H_epsilon,A H_epsilon>=M^(-1)sum_eB_(e,e).
```

In the coherent rank-one family with `A=I`, the all-plus quadratic response
is one and the sign-averaged response is `1/M`.  In the identity-Gram
family every signed flat still has norm one, while its fixed all-plus
reader has mean-square `1/M`.  Energy preservation is therefore not
coherent release.

Adaptive sign choice would also create signed rather than positive weights
and would change the coefficients after inspecting a completed reader.  It
is not a hidden proof of the required fixed JOINT statement.

---

## 5. Maurey, importance, and leverage sampling

For iid uniform samples `I_1,...,I_s`, the unbiased estimator

```text
Hhat_s=(sqrt(M)/s)sum_j h_(I_j)
```

has positive coefficient mass exactly `sqrt(M)` in every realization.  If
`A_M=sum_e||h_e||^2`, independence gives

```text
E||Hhat_s-H_M||^2=(A_M-||H_M||^2)/s.
```

For identity Gram this is `(M-1)/s`.  The genuinely convex empirical
average has mass one but expectation `H_M/sqrt(M)`.

For an arbitrary sampling law `p_e>0`, the unbiased one-sample estimator

```text
X=h_I/[sqrt(M)p_I]
```

has

```text
E[coefficient mass]=sqrt(M),
E||X||^2=M^(-1)sum_e||h_e||^2/p_e.
```

Cauchy--Schwarz minimizes the second moment at
`p_e proportional ||h_e||`, with minimum
`M^(-1)(sum_e||h_e||)^2`.  Reader-specific importance changes the variance
criterion, not the expected coefficient mass.  Equal-norm and coherent
rank-one stresses make the relevant leverage laws uniform, so leverage
cannot locate a favorable hidden subset.

---

## 6. R-762 locked-source specialization

For `N=2L` and `M=L(2L-1)`, exactly `L` matching edges have protected
vectors

```text
h_j=rho_mB_j,
E|h_j|^2=c,
E[m|h_j|^2]=a>0,
```

and all other edges vanish.  Distinct active vectors are orthogonal and
`<m,h_j>=0`.  Therefore the physical diagonal entrance is

```text
D_M=aL/sqrt(M)->a/sqrt(2),
```

while uniform coefficient squaring gives `aL/M=D_M/sqrt(M)->0`.

Putting leverage mass `1/L` on each active edge has largest atom `1/L` and
retains the diagonal operator mixture scalar `a`.  Its synthesized
barycenter is different:

```text
b_L=L^(-1)sum_jh_j,
||b_L||^2=c/L,
E[m|b_L|^2]=a/L.
```

The last equality follows because all marked cross terms contain
`B_jB_k`, whose expectation vanishes for `j!=k`.  Hence both barycenter
responses vanish even though the diagonal mixture stays positive.

The underlying R-762 release calculation still has `lambda_k=1` at every
diagonal release and `kappa_j=1` at every pair split, including the final
empty-tail split by orthogonality.  Reweighting a diagonal mixture does not
alter those physical ledgers, and the full Cartesian protected flat still
vanishes.

This is a fixed-mark conditional-source implication stress, not an actual
same-`T` nonproduct graph hierarchy.  It blocks a generic positivity or
sampling inference only.

---

## 7. Scope and handoff

The no-go concerns converting the physical Hilbert synthesis on the same
selected rows into positive bounded-mass spraying weights while retaining
an order-one inherited JOINT response.  That is a release question, whose
lower bound must be uniform along the selected depths.

The first-swap WAP question has different quantifiers.  It may be handled
inside each fixed active infinite table by a finite reflexive
factorization with a constant depending arbitrarily on the frozen depth.
Nothing in the normalization examples disproves or weakens that possibility.

Accordingly `G_Hilbert-to-convex-origin` is a valid sufficient origin gate,
not a theorem supplied by generic Hilbert geometry.  Rank-one tower proofs
start with native column/intersection probability masses; they do not
obtain them by squaring a Hilbert flat and silently preserve its reader.

The remaining alternatives are an actual same-`T` identity producing such
native weights with the inherited mark, a stronger quantitative
cancellation theorem, or a direct proof of `G_row-release`.  All remain
open.
