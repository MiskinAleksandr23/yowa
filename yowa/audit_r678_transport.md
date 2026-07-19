# Independent audit of R-678 ordered-gap transport

Date: 2026-07-16 UTC.

Audited files:

* `ordered_gap_transport_r678.md`;
* `verify_r678_ordered_gap_transport.py`;
* the cited R-015, R-024, R-025, R-419, R-577, R-624, R-640,
  R-650, R-667, and R-674 records.

The registries were not edited.  This audit adds
`verify_audit_r678_transport.py` and applies only the local repairs listed in
Section 7 to the R-678 report.  The original R-678 checker is unchanged.

## 0. Verdict

**ACCEPT after local quantifier, scope, overlap, and TeX repairs.**  There is
no theorem-level counterexample.

The following claims are correct:

* the endpoint prediction inequality and its finite-name remote-tail
  consequence, in both time orientations;
* the pathwise line divergence identity and the expected signed-current and
  unsigned-load formulas, with the stated integrability assumptions;
* the exact diameter-`D` crossing count and unit intensity of a single
  stationary interval root;
* collision-anchor descent for arbitrary signed/interlaced separated rows;
* the universal finite **separately filtered scalar** root theorem, including
  complex conjugations, `c=0`, and all zero-polynomial cases;
* the abstract parity calculation and the primitive stationary compiler for
  one fixed finite shape.

The original report needed two substantive wording corrections, not changes
to its proofs.  First, a finite-row predictor is bounded below by `|c_m|`, so
the limiting defect gives a uniform `|rho|-epsilon` lower bound, not literally
`|rho|` on every finite row.  Second, Theorem 5.1 classifies the rank-one
kernel obtained from two separately filtered scalar readers.  A jointly
shared random root has a diagonal, generally higher-rank root kernel and is
outside that theorem even though its final averaged bilinear form is scalar.

The novelty is correspondingly narrow.  The endpoint/tail and compiler
material is already in R-015/R-577/R-624; the general cluster factorization
is R-640 Lemma 3.1 and the forced collision count is the R-025 boundary.  What
is distinct in R-678 is the complex Laurent-unit interpretation for two
separate scalar filters and the oriented one-dimensional current/load ledger.
Neither closes Rokhlin's problem.

## 1. Endpoint corridor and finite-name quantifiers

Let `q=t_r-d`, with `1<=d<=t_r-t_(r-1)`.  Then every earlier role has
`t_i-q<=0`, so

```text
L_q=product_(i<r) U^(t_i-q) f_i
```

is measurable with respect to `F_0^-`.  Conditional expectation gives the
bilinear identity

```text
int L_q U^d f_r dmu
 =int L_q E(U^d f_r | F_0^-) dmu.
```

This formulation is valid for complex functions too; writing it as a Hilbert
inner product without conjugating the second factor would not be.  Cauchy--
Schwarz gives (2.2).  No mixing hypothesis is used.

With `U^n f=f o T^n`, equivariance has the orientation

```text
U^(-d) E(U^d f | F_0^-)=E(f | F_(-d)^-).
```

Thus, for each fixed `d`, all sufficiently large rows satisfy the bound.
Taking the row limit first and then `d->infinity` is legitimate; reverse
martingale convergence gives the projection onto

```text
D_P^-=intersection_(d>=1) F_(-d)^-.
```

This deterministic tail is invariant and is contained in the whole-system
Pinsker algebra.  For a nongenerating partition it need not be the entire
Pinsker algebra.  Reversing time gives the first-role/future-tail statement,
with no sign change beyond reversing the filtration.

For contractions, the exact finite-row statement is

```text
||E(U^d f_r | F_0^-)||_2 >= |c_m|
```

for every integer root in the last gap.  Consequently, for every fixed
`epsilon>0`, this norm is at least `|rho|-epsilon` simultaneously throughout
the last gap once `m` is large.  This repairs the former literal `|rho|`
wording.

The finite-name reduction also has the right quantifier order.  The bounded
role readers are fixed, so choose one finite simple approximation to each of
the finitely many readers before taking the row limit.  A telescoping product
bound, invariance of `U`, and fixed `L-infinity` bounds make the approximation
error uniform in all row times.  Centering the simple functions preserves
measurability in the one finite partition they generate.  Indicator
witnesses need no approximation.

This corridor is weaker than R-577's all-role deterministic-tail replacement
and R-624's Pinsker/causal-relay package.  It does not produce a fixed
lower-order reader.

## 2. Line mass, divergence, current, load, and diameter

For one transport of mass `m` from `x` to `y`, define its oriented cut
indicator to be `+m` on `x<=e<y`, `-m` on `y<=e<x`, and zero elsewhere.
Its difference at consecutive cuts is `+m` at `e=x`, `-m` at `e=y`, and zero
elsewhere.  Summing over the finitely many jump offsets proves

```text
W_e-I_e=J_e-J_(e-1)
```

pathwise.  The signs are correct for both positive and negative jumps.

Write `w=E W_0`.  For fixed `e`, a jump `u>0` has exactly `u` possible
stationary sources crossing the cut to the right.  A jump `u<0` has exactly
`|u|` sources crossing it to the left.  Hence

```text
E J_e=w sum_u u p(u),
E K_e=w sum_u |u| p(u),
E I_e=w.
```

Because `p` has finite support, every pathwise sum is finite and

```text
E|J_e| <= E K_e < infinity.
```

Thus all exchanges of finite sums and expectation are licensed; ergodicity
is unnecessary.  Stationarity makes expected divergence zero but does not
make the constant expected current zero.

The same formulas hold on a finite periodic model after choosing integer
lifts of every jump and averaging the root uniformly around the period.
Offsets may wind around the cycle more than once; the lift records that
winding.  On an abstract finite cycle without a chosen lift, incoming mass
and divergence remain intrinsic, but signed current, absolute load, and mean
displacement do not.  The R-678 theorem itself is correctly stated on the
line, and its checker correctly calls the finite calculation a periodic
lift.

The hull `[x,x+D]` crosses `e+1/2` iff

```text
e-D+1 <= x <= e,
```

which gives exactly `D` starts, including `D=0` with none.  Charge `a` on
every hull edge therefore contributes exactly `Da` locally.  If each
translated interval instead chooses one relative root edge with any
probability law, the translated starts contributing to a fixed edge range
once over all relative offsets, so their total expected root intensity is
exactly one.  The summability statement (3.7) requires the now-explicit
nonnegative superposition/intensity interpretation; Tonelli then makes the
expected local load the displayed series.

## 3. Collision anchoring and arbitrary signed rows

Sorting is legal only after passing to one fixed temporal-order subsequence
and relabeling the reader/time pairs together.  A common translation then
normalizes the earliest time.  This handles negative and interlaced role
labels without changing any correlation.

For fixed anchors `p in L` and `q in R`, the rooted addresses are

```text
b_i=t_i-t_p  (i in L),
b_i=t_i-t_q  (i in R).
```

There are finitely many address-difference sequences.  Successive ordinary
subsequences make each one either constant or divergent in absolute value.
Constant difference is an equivalence relation, internal offsets define
fixed block observables `F_C`, and different class bases are pairwise
separated.  Since `b_p=b_q=0`, the two anchors share a class and there are at
most `r-1` classes.  Lower-order mixing therefore gives the claimed product
of fixed block means.  A one-class case is simply the corresponding fixed
block mean and needs no mixing convention of order one.

The collision-lag sign is also correct.  Translation invariance gives

```text
K_(p,q)(m)=C_m(t_q(m)-t_p(m)).
```

The argument is simultaneous over all anchor pairs after another finite
diagonal thinning if desired.  It never assumes positive original times,
comparable gaps, arithmetic progressions, or role labels already in temporal
order.

The example in the original checker is only one exact cluster pattern.  The
proof above, and the new affine signed-row regression, establish the general
statement.  The theorem is not a new cluster-factorization result: it is the
forced-anchor specialization of R-640 Lemma 3.1, together with the collision
count already isolated around R-025.

## 4. Universal scalar filter theorem

With the convention that the inner product is linear in its first variable,

```text
<U^s A,U^t B>=<U^(s-t) A,B>.
```

Therefore

```text
q_k=sum_(s-t=k) alpha_s conjugate(beta_t),
sum_k q_k z^k=P(z)Q^sharp(z).
```

The conjugate belongs only on the second filter.  For a fair Bernoulli shift
oriented by `U xi_j=xi_(j+1)`, taking `A=xi_0`, `B=xi_j` gives
`C_(A,B)(k)=1_(k=j)`.  These bounded centered coordinate tests separately
read every Laurent coefficient.  Thus universality is already forced by one
fair Bernoulli shift and, in fact, by this coordinate subclass.

If `c!=0`, coefficient separation gives

```text
P(z)Q^sharp(z)=c.
```

For nonzero finite Laurent polynomials, the lowest and highest product
coefficients each have a unique extreme factorization.  Hence widths add.
The constant product has width zero, so both factors are monomials.  The
product exponent forces the original exponents to agree, and the coefficient
is `a conjugate(b)=c`.  For `c=0`, Bernoulli separation gives a zero Laurent
product; the integral-domain property forces `P=0` or `Q=0`.  These cover all
zero cases.  A lag-`ell` extractor has exponent difference `ell`, with the
same orientation.

The universality class must not be enlarged silently.  Two separately
filtered readers have a root-pair coefficient kernel

```text
K_(s,t)=alpha_s conjugate(beta_t),
```

which has rank at most one.  A shared root of law `gamma` instead has

```text
K_(s,t)=gamma_s 1_(s=t).
```

Its rank is the number of positive atoms, and it gives
`sum_s gamma_s <U^sA,U^sB>=<A,B>`.  This jointly coupled diagonal kernel is
not excluded by Theorem 5.1.  It can be represented by a vector fibre with a
common root index, although the final bilinear form is scalar after
averaging.  Replacing it by two independent scalar averages gives diagonal
coefficient `sum_s alpha_s beta_s` and the attenuation in (5.7).

Thus the theorem is exact for finite rank-one/separately filtered scalar
rootings.  It is not a theorem about arbitrary joint scalar bilinear kernels,
shared random roots, vector labels, or the matrix clocks of R-674.  Section 6
now describes three audited mechanism choices rather than claiming an
exhaustive trichotomy.

## 5. Parity and primitive Markov stress

For

```text
nu_rho(x)=2^(-r)(1+rho product_i x_i),
```

summing any omitted sign kills the Walsh term, so every proper marginal is
fair product.  At cut `j`, direct summation gives

```text
E(product_(i>j) X_i | X_1,...,X_j)
 =rho product_(i<=j) X_i,
```

with squared `L2` norm `rho^2`.  A diameter-`D` shape repeats this same
selected-role projection at each of its `D` physical cuts.  The sum is
`D rho^2`; these are not orthogonal martingale increments and no energy is
spent from cut to cut.

For a shape `A` containing `0` and `D`, the order-`D` transition is

```text
P(x_D | x_0,...,x_(D-1))
 =1/2 (1+rho product_(a in A) x_a).
```

Summing over `x_D` gives row sum one because `D in A`; summing over the one
predecessor coordinate gives column sum one because `0 in A`.  Thus the
uniform `D`-block law is stationary.  If `|rho|<1`, every de Bruijn edge is
positive.  Appending the `D` symbols of any target reaches that target from
any source, and the all-plus state has a self-loop.  The chain is primitive,
hence its two-sided stationary shift is strongly mixing and therefore mixing
of every finite order.

The stationary `(D+1)`-block law is exactly the displayed Walsh law, and the
syndromes on consecutive translates are iid signs of mean `rho`; the new
checker verifies their joint three-step law, not only one marginal.  Full
physical-past conditioning contains the selected left-role algebra, so its
projection norm can only be larger than `|rho|` at each cut.

For `|rho|=1`, some transitions vanish and the primitive conclusion is not
made.  Hard parity is only an abstract sharpness test.  Each soft compiler
depends on one finite shape and has memory `D`; it is not one fixed process
with a persistent coefficient on an infinite separated row.  No example is
promoted to a Rokhlin counterexample.

## 6. Duplication and novelty ledger

| Record | R-678 overlap | Audit classification |
|---|---|---|
| R-015 | endpoint/future-tail information and zero-entropy localization | Section 2 tail consequence is not new |
| R-024 | finite-stage process realizations versus infinite coherence | compiler is a finite-shape stress only |
| R-025 | cross-alignment classes and forced collision counts | Theorem 4.1 uses the same boundary in a simpler rooted setting |
| R-419 | signed-row sorting, parity, ordered gaps, and no uniform largest-gap descent | parity/order stress is repeated; oriented flux is different |
| R-577 | deterministic-tail replacement and the same arbitrary-shape primitive recurrence | Section 7 compiler is an exact re-audit, not novelty |
| R-624 | finite-name Pinsker tails, gap predictors, and diffuse mergers | corridor is strictly weaker than the registered package |
| R-640 | bounded-difference cluster factorization and Laurent charge filters | Theorem 4.1 is a direct corollary; the complex rank-one unit theorem is distinct |
| R-650 | stationary mass conservation, Palm intensity, and shared-root covariance | root-tag boundary is repeated; oriented line current/load is a refinement |
| R-667 | `F_2` Laurent-domain no-finite-translate-cycle theorem | same domain motif, but not the complex-unit/bilinear classification |
| R-674 | vector/matrix clocks and typed collisions | outside the scalar rank-one theorem |

The finite scalar theorem is elementary Laurent-unit rigidity, but its exact
rank-one bilinear rooting formulation is not in the cited records.  The line
ledger adds the signed first moment and unsigned absolute first moment of a
chosen integer displacement.  These are valid narrow mechanism exclusions,
not order descent.

## 7. Repairs applied and executable audit

The following exact local repairs were applied to
`ordered_gap_transport_r678.md`:

1. scope the headline scalar conclusion to two separately filtered readers;
2. write (2.5) as a bilinear integral so complex conjugation is unambiguous;
3. replace the finite-row `|rho|` claim by `|c_m|`, hence the uniform
   `|rho|-epsilon` consequence;
4. state the nonnegative intensity interpretation and `D_m>=1` behind (3.7);
5. repair `U^{,b_i-b_iC}` in (4.4) and the missing backslash in (4.5);
6. describe a shared root as a joint diagonal kernel outside the rank-one
   theorem, even though the final root average is scalar;
7. replace the purported exhaustive trichotomy by three audited mechanism
   choices;
8. repair both stray commas before `dmu` in (9.1);
9. split the R-640/R-674 overlap row and record that Theorem 4.1 is R-640's
   cluster lemma with a forced anchor collision.

`verify_audit_r678_transport.py` adds exact regressions for:

* both endpoint orientations in a nonreversible rational Markov shift;
* positive, negative, zero, and multiple-winding jumps on finite periodic
  lifts, plus diameter and root-intensity counts;
* Gaussian-rational sesquilinear filters, width addition, lag orientation,
  Bernoulli coefficient separation, and zero-polynomial cases;
* the non-rank-one shared-root kernel;
* every cut and anchor pair of a genuinely signed/interlaced affine row and
  the exact sign in `K_(p,q)=C(t_q-t_p)`;
* parity laws for positive, negative, soft, and hard parameters; and
* stationarity, positivity, primitivity, the selected Walsh marginal, and
  three consecutive iid syndromes for several arbitrary finite shapes.

Both R-678 checkers pass direct execution and byte compilation.  The source
registries `registry.md` and `RESERVATIONS.md` were not edited.
