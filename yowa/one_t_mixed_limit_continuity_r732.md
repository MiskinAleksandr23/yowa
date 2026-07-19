# R-732: one-`T` mixed-limit continuity and the uniform Rajchman wall

## 0. Verdict

There is a genuine one-transformation theorem behind the linear part of the
mixed-history problem, but it stops before the complete history characters.

Let `U` be the Koopman unitary of one invertible mixing probability
transformation.  If, for finitely many independently moving indices,

```text
U^(k_q(m)) -> A_q                                      (WOT),    (0.1)
```

then every nested limit of the pure-power word

```text
U^[sum_q k_q(m_q)]                                      (0.2)
```

is `product_q A_q`, independently of the nesting order.  This uses only
separate WOT continuity with all other factors fixed.  Each `A_q` lies in
the abelian von Neumann algebra `W*(U)`, so the final fixed operators
commute.  No joint WOT multiplication is invoked.  For escaping signed
times, mixing makes every `A_q` the constants projection.

This aligns every finite-depth **pure Koopman skeleton**.  It does not align
a complete mixed history, whose correlation is an alternating word with
moving multiplication operators between the powers.

There is also an exact positive continuity criterion for those moving
tests.  Fix a maximal Rajchman spectral measure `sigma_*` for `U` on the
centered space.  If all response-weighted cross-spectral densities which
occur while one hierarchy level moves lie in one norm-precompact subset of
`L1(sigma_*)`, then their Fourier decay is uniform.  A finite-net argument
then licenses adjacent level swaps at every fixed finite depth.  A single
all-depth conclusion additionally requires a depth-uniform summable error
modulus; fixed-depth compactness alone does not provide it.

The compact spectral envelope is not a consequence of common one-`T`
origin, commutativity, mixing, or the Rajchman property of each individual
measure.  In the two-sided Bernoulli shift, for the coordinate sign `f` and

```text
f_n=U^(-n)f,
```

every cross measure has Rajchman density `z^(-n)` relative to Haar measure,
but

```text
<U^n f_n,f>=1.                                          (0.3)
```

The densities have modulus one and are uniformly integrable, yet are not
norm precompact.  Separately, the multiplication operators
`M_(f_n)` converge to zero in WOT while

```text
M_(f_n)^2=I.                                            (0.4)
```

Thus even one all-orders-mixing transformation contains the exact moving-
test and same-index multiplication obstruction.  This is a functional-
analytic stress, not a multiple-mixing counterexample.

Consequently R-732 does **not** identify the physical same-order `01` and
`10` limits of R-726.  It proves the strongest presently licensed positive
lemma—pure-power alignment and compact-envelope interchange—and isolates
the remaining one-`T` theorem: compact or uniformly Rajchman control of the
actual response-weighted moving full-history tests, with an all-depth
modulus.  No full proof, counterexample, or failure of B0 is claimed.

---

## 1. Koopman and spectral setup

Let

```text
H=L2(mu),                 H_0=1^perp,
P f=(integral f dmu)1,    U f=f o T.                         (1.1)
```

Mixing is exactly

```text
U^n ->P in WOT as |n|->infinity,                            (1.2)
```

or `U^n->0` on `H_0`.  All integer times below are signed.

Choose a dense sequence `(e_j)` in `H_0` and a summable positive
normalization to form a maximal spectral measure

```text
sigma_*=sum_j c_j sigma_(e_j).                              (1.3)
```

Each summand is Rajchman by mixing.  A finite-head/tail argument shows that
`sigma_*` is Rajchman.  Every vector spectral measure, and hence every cross
spectral measure

```text
sigma_(f,g)(A)=<E(A)f,g>,                                  (1.4)
```

is absolutely continuous with respect to `sigma_*`.  Write

```text
phi_(f,g)=d sigma_(f,g)/d sigma_* in L1(sigma_*).           (1.5)
```

With one fixed Fourier convention,

```text
<U^n f,g>=integral z^n phi_(f,g)(z) d sigma_*(z).           (1.6)
```

The phase convention is immaterial to every decay statement.

---

## 2. The pure-power semitopological theorem

### Theorem 2.1 (all finite-depth pure Koopman words)

Let `d<infinity`.  For `1<=q<=d`, suppose a subsequence has been selected
such that

```text
U^(k_q(m)) ->A_q in WOT.                                  (2.1)
```

For every permutation `pi` of the `d` independently moving indices, the
nested WOT limit exists and equals

```text
lim_(m_(pi(1))) ... lim_(m_(pi(d)))
 U^[sum_(q=1)^d k_q(m_q)]
   =A_1 A_2 ... A_d.                                      (2.2)
```

The order in which the displayed limits are nested is irrelevant.

#### Proof

All powers belong to `W*(U)`, and this von Neumann algebra is WOT closed and
abelian.  Hence `A_q in W*(U)` and the fixed limit operators commute.

Take the innermost index first.  Every other power is then a fixed bounded
operator.  For fixed bounded `B,C`, the map

```text
X |-> B X C                                               (2.3)
```

is WOT continuous, because on one fixed test pair it merely replaces the
two test vectors by `C xi` and `B* eta`.  Thus the innermost factor may be
replaced by its WOT limit.  Repeat one index at a time.  Only after all
indices have been removed do we use commutativity of the fixed `A_q` to see
that every nesting order gives the same product.  At no point are two
simultaneously moving WOT limits multiplied.  `square`

### Corollary 2.2 (mixing, signed affine scales, and common shifts)

If every `|k_q(m)|->infinity`, then `A_q=P`, so (2.2) equals `P`.  On
`H_0` it is zero.  The assertion is unchanged for fixed nonzero integer
dilations of the sequences.

There is also exact uniformity for a literal common Koopman translation:

```text
<U^(n+c)f,U^c g>=<U^n f,g>                                (2.4)
```

for every signed `c`.  This is the only orbit motion which cancels without
an additional estimate.  Role-dependent or level-dependent translations
do not reduce to (2.4).

Theorem 2.1 is stronger than an informal appeal to commutativity, but its
type is narrow: it applies to unbroken words of powers on one Hilbert
space.  A multiple correlation has the form

```text
<1,M_(f_0)U^(q_1)M_(f_1)...U^(q_s)f_s>,             (2.5)
```

and the intervening multiplication operators prevent collapsing it to
(2.2).  Doing so would already assert higher-order mixing at the first
unknown arity.

---

## 3. Uniform Rajchman envelopes

### Lemma 3.1 (the exact uniform condition)

For a family `K subset L1(sigma_*)`, define

```text
omega_K(R)
 =sup_(phi in K, |n|>=R)
    |integral z^n phi(z) d sigma_*(z)|.                     (3.1)
```

The family is uniformly Rajchman precisely when `omega_K(R)->0`.
Norm precompactness in `L1(sigma_*)` is a sufficient condition.

#### Proof

First fix `phi in L1(sigma_*)`.  Approximate it in `L1` by a trigonometric
polynomial `p`.  The Fourier coefficient of `p sigma_*` is a finite linear
combination of shifted Fourier coefficients of the Rajchman measure
`sigma_*`, and therefore tends to zero.  The approximation error bounds
every Fourier coefficient by `||phi-p||_1`.  Thus `phi sigma_*` is
Rajchman.

Now let `K` be norm precompact.  For any `epsilon>0`, choose a finite
`epsilon`-net `phi_1,...,phi_J`.  Choose `R` so the Fourier coefficients of
all `phi_j sigma_*` have modulus below `epsilon` for `|n|>=R`.  Every
`phi in K` is within `epsilon` of some `phi_j`, so its coefficient is below
`2epsilon`.  This proves (3.1).  `square`

### Corollary 3.2 (compact moving tests)

If families `C,D subset H_0` are norm precompact, then

```text
sup_(f in C,g in D)|<U^n f,g>| ->0.                         (3.2)
```

Indeed the cross-measure map is continuous from bounded subsets of
`H_0 times H_0` to finite complex measures in total variation, so the
density family in (1.5) is norm precompact.  Equivalently, approximate
`C,D` by finite nets directly and use (1.2).

The same statement has the compact-sandwich form

```text
||K U^n L|| ->0                                           (3.3)
```

for compact operators `K,L` on `H_0`: approximate them in operator norm by
finite-rank operators and use entrywise mixing on the finite-dimensional
corners.

Weak compactness or uniform integrability of the densities is not enough
for the uniform conclusion (3.1).  It can be enough to show that one fixed
weak-star cluster measure stays Rajchman, as in the fixed-cluster theorem of
R-297, but it does not control a Fourier index moving together with the
density.

---

## 4. A fixed-depth interchange theorem

The following abstract form states exactly what must be verified for a
response-weighted hierarchy test.

Let `C_d(k_1,...,k_d)` be a bounded scalar history coefficient.  For each
level `q`, suppose there is a level-deleted coefficient
`D_q C_d(k_1,...,hat k_q,...,k_d)` and a finite representation

```text
C_d(k)-D_q C_d(k_hat_q)
 =sum_(nu=1)^(J_q)
   integral z^[g_(q,nu)(k_q)]
     phi_(q,nu;k_hat_q)(z) d sigma_(q,nu)(z),          (4.1)
```

where:

1. every `sigma_(q,nu)` is one fixed Rajchman measure;
2. `|g_(q,nu)(k_q)|->infinity` for every `nu`;
3. as all other level indices vary, each density family in (4.1) is
   uniformly Rajchman—norm precompactness in its `L1` space is sufficient;
4. the deletion operations commute and the resulting lower-depth arrays
   satisfy the same hypotheses.

### Theorem 4.1 (uniform level removal)

Under these hypotheses, the `k_q` limit in (4.1) is uniform in every other
level index and equals `D_q C_d`.  Consequently:

```text
all nested orders at this fixed depth have the same limit;        (4.2)

every cofinal diagonal schedule with all displayed gaps escaping
has that same limit.                                               (4.3)
```

#### Proof

For each summand in (4.1), Lemma 3.1 gives a tail modulus independent of
`k_hat_q`.  Their finite sum gives

```text
sup_(k_hat_q)|C_d(k)-D_qC_d(k_hat_q)|
 <=omega_q(min_nu |g_(q,nu)(k_q)|) ->0.               (4.4)
```

This is the uniform convergence needed by the elementary Moore--Osgood
interchange theorem.  Remove the levels one at a time.  Commutativity of
the exact deletion maps makes the final lower-depth coefficient independent
of the removal order.  Along a diagonal schedule the same telescoping has
at most `d` errors, each controlled uniformly by (4.4).  `square`

For a sequence of depths tending to infinity, the fixed-depth estimate is
not enough.  One needs, for example,

```text
sum_(q<=d) omega_q(R_(q,d)) ->0                             (4.5)
```

along the physical schedules, or one common depth-independent summable
majorant.  This is an additional quantitative hypothesis, not a consequence
of applying Theorem 4.1 separately at every depth.

### Corollary 4.2 (what would align `01` and `10`)

Apply Theorem 4.1 to one fixed determining test of the R-726 depth-two
block.  If its two chronology boundaries admit (4.1), then the two orders
of the `10` limit agree:

```text
L_10^arrow=L_10^leftarrow.                               (4.6)
```

The exact finite transpose identity of R-726 would then give

```text
L_01^arrow=transpose_* L_10^arrow.                       (4.7)
```

Repeating this for a countable determining class identifies the laws.  At
greater fixed depth, adjacent level swaps generate every permutation, so
the same criterion aligns all level orders.

Corollary 4.2 is conditional.  The complete history characters have not
been shown to possess (4.1) with a uniformly Rajchman density family.  Their
moving densities are precisely where the outer hierarchy indices can absorb
the inner spectral phase.

---

## 5. The Bernoulli moving-orbit obstruction

Let `T` be the two-sided fair Bernoulli shift and let

```text
f(x)=x_0,                  U^n f(x)=x_n.                    (5.1)
```

The cyclic subspace generated by `f` is the bilateral shift, and the
spectral measure of `f` is Haar measure `m` on the circle:

```text
<U^k f,f>=1_(k=0).                                       (5.2)
```

Put `f_n=U^(-n)f`.  Then

```text
<U^k f_n,f>=1_(k=n),                                    (5.3)
```

so, with the convention of (1.6),

```text
d sigma_(f_n,f)/dm=z^(-n).                              (5.4)
```

Every measure in (5.4) is Rajchman; the density family even has constant
modulus one and is uniformly integrable.  Nevertheless

```text
sup_n |<U^n f_n,f>|=1.                                  (5.5)
```

It is not norm precompact.  For `n!=m`, Haar invariance gives

```text
||z^(-n)-z^(-m)||_(L1(m))=4/pi.                         (5.6)
```

Thus the failure occurs inside one common Koopman orbit with Lebesgue—and
hence Rajchman—spectrum.

There are two operator statements, and their types must remain separate.

1. On the centered Hilbert space,

   ```text
   U^n ->0,        U^(-n)->0                    (WOT),
   U^n U^(-n)=I.                                      (5.7)
   ```

   Independent nested limits of `U^(M-N)` are zero by Theorem 2.1, while
   the synchronized diagonal `M=N` is the identity.  This is failure of
   joint, not separate, WOT continuity.

2. On `L2(mu)`, let `A_n=M_(f_n)`.  Bernoulli mixing and cylinder density
   give

   ```text
   A_n ->0 in WOT,             A_n^2=I.               (5.8)
   ```

   The `A_n` are commuting multiplication operators in the one physical
   algebra, but their same-index product does not equal the product of their
   WOT limits.

The vector stress (5.3), the pure-power stress (5.7), and the multiplier
stress (5.8) are related but are not identified with one another.  None is
a bad off-diagonal cluster: the Bernoulli shift is mixing of all orders.
They refute only the proposed inference from qualitative one-`T` mixing and
individual Rajchman decay to uniform moving-test or same-index continuity.

---

## 6. Mandatory chronology and stress audit

### 6.1 R-604

R-604 already proves the genuine one-`T` affine Fubini theorem: at every
fixed finite depth, independently taken nonzero affine scales have product
coordinatewise diagonal, while synchronized scales have
`lambda_(sum a_q)` or the literal diagonal.  It also proves the fixed
cochannel equation

```text
V_(R_(a v(m))nu)=V_nu W_(a,m)                             (6.1)
```

after `nu` has product remote marginal.  This is compatible with Theorem
2.1.  It cannot be applied to the singular finite graph state before the
first limit.

The remaining R-604 estimate

```text
R_(-v_m)Delta_(2v_m)-R_(-v_m)lambda_2 ->0               (6.2)
```

is exactly a moving-test uniformity statement.  A compact Rajchman envelope
for its response-weighted tests would imply it; ordinary weak convergence
and individual Rajchman decay do not.

### 6.2 R-606

R-606 keeps every positive integer dilation in one fixed mixing source, but
its lower bound may decay with the dilation.  It explicitly leaves open the
compatibility of infinitely many moving separated Laurent rows with one
uniform bias.  Cyclic roots, commuting dilations, and a countable catalogue
therefore do not supply the compact envelope or the all-depth modulus (4.5).

### 6.3 R-726

At finite indices,

```text
Theta_01(M,N)=transpose_* Theta_10(N,M).                 (6.3)
```

Theorem 2.1 validates every unbroken pure-power shadow of this identity.
The complete `01`/`10` block character is a product over many cells, so its
operator word contains moving multipliers and is outside Theorem 2.1.
Without the additional hypothesis of Corollary 4.2, (6.3) still gives only
the opposite-order transpose.

The R-726 full-support Fourier stress is finite and not one-`T`; it does not
refute an origin theorem.  It does prove that line, cross, open-corner, and
R-724 Gram data alone cannot manufacture the missing compact spectral
envelope.

### 6.4 R-727

R-727 shows that licensed grouped Gram data have zero possible flat angle.
Even granting a conditional residual-PSD inequality on every history-cube
edge gives only the sharp baseline `kappa<=1-1/d`.  Thus an equality of a
few scalar orderings or pure Koopman legs is not enough.  A successful
spectral theorem must coherently control the actual complete mixed-history
tests and retain a quantitative lower frame across depths.

The earlier R-605 and R-666 audits point to the same boundary in compatible
operator types: synchronized dagger energy survives WOT-null cochannels,
and separately Rajchman ordered cumulants with commuting multiplication
orbits need not have a proved positive-cone decay theorem.

---

## 7. Exact surviving theorem

The strongest positive implication proved here is

```text
pure powers of one U
 -> all independently nested finite-depth orders align;          (7.1)

response-weighted cross densities in a uniform Rajchman envelope
 -> adjacent swaps and all fixed-depth orders align;             (7.2)

one depth-uniform summable envelope
 -> the same control survives a depth-growing schedule.          (7.3)
```

Only (7.1) is automatic from one-`T` mixing.  The new input in (7.2) may be
supplied by norm-precompact response readers, compact/Schatten sandwiches,
a genuinely finite coherent coefficient field, or another theorem proving
the uniform modulus directly.  None has been extracted from the marked PI
row.

An origin-sensitive proof would therefore have to establish, for the
actual R-726/R-727 history tests, either:

```text
one fixed norm-precompact family of cross-spectral densities,
or an equivalent uniform Rajchman tail bound,
with a summable depth ledger and the physical lower response retained. (7.4)
```

The Bernoulli orbit (5.3)--(5.8) shows why the words “common Koopman orbit”
cannot replace (7.4).  R-604 shows why independent-scale Fubini cannot
replace synchronized return stability.  R-606 shows why all dilations
cannot replace a uniform moving-source estimate.  R-726 and R-727 show why
finite chronology, positivity, and Gram PSD cannot replace coherent
interleaved exposure.

**Status:** pure-power and compact-envelope continuity proved; physical
compact-envelope provenance and all-depth quantitative lower frame remain
open.  No multiple-mixing conclusion is asserted.

---

## 8. Reproducibility

The checker `verify_r732_one_t_mixed_limit_continuity.py` uses only exact
integer and rational arithmetic for the structural ledgers.  It verifies:

1. independent pure-power nesting versus synchronized signed cancellation
   in the bilateral-shift model;
2. common-translation covariance and every finite-depth exponent order;
3. the Haar cross-density identity (5.3)--(5.5) and noncompact orbit
   separation;
4. exact compact finite-rank sandwich evacuation;
5. the R-726 `01`/opposite-order-`10` support identity and failure of the
   same-order identity; and
6. the frozen mandatory R-604/R-606/R-726/R-727 checkers and scope markers.
