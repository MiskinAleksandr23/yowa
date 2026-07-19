# Independent R-757 hostile audit: protected source and covariance transfer

## 0. Verdict

**ACCEPT after material scope correction and chronology clarifications.**
The positive theorem in the corrected primary is valid: for each fixed
R-512 protected level, the completed two-arm marginal has an abstract
countable exchangeable extension and hence a post-limit conditional-iid
dilation.  The construction applies the same finite outer map to every arm
of an already available abstract extension, takes the one prescribed
physical two-arm limit, and only then extracts a tight subsequential limit
on the countable product.  It neither creates physical extra graph arms nor
interchanges two hierarchy limits.

The original Section 4.1 was materially overtyped.  For

```text
Y_n=f circ T^n,       Z_n=f circ T^(3n),       m_n=Y_nZ_n,
```

the unmarked pair is a literal one-`T` graph row, but `m_n` is a moving
function of both remote coordinates.  It is not a fixed observable in a
third off-diagonal role.  The primary and its checker now say exactly this,
and the fictitious time-zero role has been removed.  The same correction
does not weaken the intended implication stress: it still proves that
all-order mixing of the underlying Bernoulli system does not control this
derived moving-test covariance.

Two further overclaims were removed.  `G_mark-ext` is a convenient
sufficient gate for the present PSD-entrance route, not a proved logically
necessary step for every possible proof.  Also, the finite three-arm
collider contradiction uses required independent fair **pair marginals**;
it does not call a merely finite extension iid.

Audited corrected snapshots:

```text
b8669de04cd6f58733c1d1cdb8c415a3fea88738c370f2a9dbd2510063960e1c  r757_covariance_transfer.md
61290304725dc56cd187ad59c5341567b2d29bd46a923b8c6c433c97ccda081f  verify_r757_covariance_transfer.py
```

No proof or counterexample for the Rokhlin multiple-mixing problem is
certified by this audit.

---

## 1. Protected chronology and the depth index

The corrected convention is explicit:

```text
rho_d^arm = protected two-arm marginal of eta_(d+1),
Y_d=Omega_d^t,                                           d>=0.
```

This agrees with R-512.  Its `P_d^arm` acts on `L2(Omega_d^t)` and is the
arm correlation operator of `eta_(d+1)`.  Thus `rho_0^arm` is the
anchor-deleted R-425 pair, not a marginal of `eta_0`; there is no remaining
off-by-one ambiguity.

At the base, the countable extension is literal:

```text
int kappa_x^(tensor N) dmu(x).
```

Suppose a countable exchangeable extension of `rho_(d-1)^arm` has already
been constructed.  R-512's protected-plane calculation says that the next
finite physical two-arm stage applies

```text
Psi_m=Phi_m^(tensor t):Y_(d-1)->Y_d
```

to both complete arms.  Applying the same `Psi_m` to every coordinate of
the **abstract** countable extension produces an exchangeable law `Xi_m`.
Its first two coordinates are exactly

```text
(Psi_m times Psi_m)_*rho_(d-1)^arm,
```

so the prescribed R-512 outer limit of that marginal is `rho_d^arm`.
Nothing here asserts that coordinates three onward are graph arms or
proper-product roles.

R-151 fixes compact metrizable models for these hierarchy weak limits.
Convergence of the first-two marginal gives uniform tightness of its
one-coordinate marginal.  Exchangeability gives the same bound on every
coordinate; choosing compact `K_j` with complement mass at most
`epsilon 2^(-j)` makes `product_j K_j` a compact set of countable-product
mass at least `1-epsilon`.  Prokhorov supplies a subsequential limit.
Every finite coordinate permutation is continuous, so its invariance is
weakly closed.  Since the first-two marginal already converges along the
whole prescribed row, passing to this subsequence does not change that
marginal.

This is one fixed-depth induction.  The extensions for different `d` need
not be projectively compatible, and no outer-axis reflection or opposite
iterated limit is used.  The primary's caveats on those points are correct.

---

## 2. De Finetti and the correlation operator

A countably exchangeable law on the standard Borel arm space has the
Hewitt--Savage/de Finetti form

```text
rho_d^arm(dy^0,dy^1)
 =int theta(dy^0)theta(dy^1)dPi_d(theta).
```

The map `Q_dh(theta)=theta(h)` is well defined on the one-arm `L2` quotient:
if `h=0` almost surely for the one-arm marginal `nu_d`, then

```text
int theta({h!=0})dPi_d(theta)=nu_d({h!=0})=0.
```

Jensen gives `||Q_dh||_2<=||h||_2`, and direct integration gives

```text
<f,P_d^arm h>=<Q_df,Q_dh>,       P_d^arm=Q_d^*Q_d.
```

This source is a variable on a probability dilation.  It need not be
measurable from either physical arm, visible in the graph row, realizable
by an extra time of the original `T`, or compatible across depths.  The
corrected report consistently preserves all four distinctions.

---

## 3. Marked extension and previsibility

The corrected definition uses one countably exchangeable marked law, or
equivalently a projectively consistent family on these standard Borel
spaces.  Disintegrating over the fixed mark and applying de Finetti gives a
directing measure `Theta`; conditional on

```text
mathcal C=sigma(m,Theta),
```

the arms are iid and `m` is source measurable.

Proposition 2.2 is valid with its now-explicit joint-convergence
hypothesis.  A base-source mark `m_0(x)` is held fixed while the common arm
map is applied to every replica.  Tightness on the compact bounded mark
range times the countable arm space gives a relative exchangeable limit.
The hypothesis that the marked two-arm law itself is carried through the
same prescribed outer limits is essential: convergence of the unmarked
pair alone would not identify any post-limit mark.  The proof now states
that no such upgrade is being made silently.

Consequently, a fixed rolewise formula, a pure-top property, or
measurability after a completed depth does not imply previsibility before
the limits that created that depth.  The R-749 chronology warning and the
proper-face warning are correctly typed as negative statements, not as a
new positive origin lemma.

---

## 4. Polarization constants and source measurability

For real `m`, `||m||_infinity<=B`, put `m=m_+-m_-` and

```text
q_(sigma,epsilon)
 =M^(-1/2)sum_e
   ||sqrt(m_sigma)Q(X_e+epsilon Y_e)||_2^2.
```

Conditional iid arms and `m in mathcal C` first give the indispensable
identity

```text
E[m X_e(Y^0)conjugate(Y_e(Y^1))]
 =E[m(QX_e)conjugate(QY_e)].
```

Without source measurability of the mark this step is false.  With it, real
polarization gives exactly

```text
4S=q_(+,+)-q_(+,-)-q_(-,+)+q_(-,-).
```

If `S>=tau`, nonnegativity of the two subtracted terms implies

```text
q_(+,+)+q_(-,-)>=4tau.
```

Hence one selected term is at least `2tau`.  Since `m_+,m_-<=B`, removing
the weight yields, for the corresponding sign,

```text
M^(-1/2)sum_e ||Q(X_e plus-or-minus Y_e)||_2^2
 >=2tau/B.
```

The constants and the `M^(-1/4)` direct-sum normalization are exact.  The
functions `X_e plus-or-minus Y_e` are arm local only because both inputs
have already been placed on the same protected one-arm space.  The result
produces an all-equal protected Gram lower bound; it does not release edge
labels and proves neither diagonal spread nor pair coherence.

---

## 5. Bernoulli collider and origin scope

For independent fair signs `Y,Z` and `m=YZ`, all three two-coordinate
marginals of `(m,Y,Z)` are product and

```text
E(m|Y)=E(m|Z)=E(Y|m)=E(Z|m)=0,       E[mYZ]=1.
```

Thus proper marked faces do not force source adaptation.  The unmarked arm
pair is product.  In an iid-mixture representation, if
`a(C)=E(Y|C)`, then `0=E[YZ]=E[a(C)^2]`; the conditional sign law is
therefore fair almost surely.  If `m` were in that source, the arms would
be independent of it, contradicting `m=YZ`.

The finite extension obstruction is also exact.  Exchangeability of one
mark with three arms forces

```text
m=Y_1Y_2=m=Y_1Y_3=m=Y_2Y_3
```

almost surely.  Exhaustion of the sign states leaves only

```text
(m,Y_1,Y_2,Y_3)=(1,-1,-1,-1),(1,1,1,1),
```

whereas the required marked pair law has `P(m=-1)=1/2` and every unmarked
pair independent fair.  No marked three-arm extension exists.

For the Bernoulli shift, the two graph coordinates at `n` and `3n` are
independent and separated by `2n`; the derived mark `m_n=Y_nZ_n` keeps
`E[m_nY_nZ_n]=1`.  This is a moving-test covariance on a genuine unmarked
one-`T` row.  It is not a third fixed graph coordinate, a completed
nonproduct protected hierarchy, the normalized R-753 edge response, or a
counterexample to multiple mixing.

---

## 6. Surviving scope and checker assessment

The audited implication ledger is therefore:

```text
R-512 protected chronology
 -> unmarked post-limit conditional-iid dilation;       PROVED

previsible mark plus joint marked convergence
 -> marked infinite extendibility;                      PROVED

marked infinite extendibility plus positive DER scalar
 -> covariance part of a protected all-equal Gram;      PROVED conditionally

registered origin hypotheses
 -> marked extension/source adaptation;                 OPEN

G_mark-ext or response estimate (3.3);                  SUFFICIENT FOR ROUTE,
                                                       NOT NECESSARY IN GENERAL

G_diagonal-spread and G_pair-coherence;                 OPEN.
```

The primary checker correctly labels its finite scope.  It verifies common
pushforward preservation, the exact polarization constant, the collider,
the marked-extension obstruction, the two-time separation, and textual
origin guards.  It does not computationally certify tightness, de Finetti,
the actual DER marked extension, diagonal spread, pair coherence, or the
full multiple-mixing theorem.  The independent checker accompanying this
audit repeats the finite algebra with a different multi-depth mixture and
complex-valued polarization implementation and enforces the corrected
scope statements.
