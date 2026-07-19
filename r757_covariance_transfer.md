# R-757: protected source dilation, marked extendibility, and covariance transfer

## 0. Verdict

There is a useful positive statement hidden behind the R-519 protected
Gram operator.  At every completed hierarchy depth, its two complete arms
admit a **post-limit conditional-iid dilation**.  More precisely, with the
R-512 indexing

```text
rho_d^arm = protected two-arm marginal of eta_(d+1),
Y_d=Omega_d^t,                                           d>=0,       (0.0)
```

there is a probability law `Pi_d` on probability measures on `Y_d` such
that

```text
rho_d^arm(dy^0,dy^1)
 =int theta(dy^0)theta(dy^1)dPi_d(theta),             (0.1)
```

and hence

```text
P_d^arm=Q_d^*Q_d,
(Q_dh)(theta)=int h dtheta.                           (0.2)
```

The proof uses exactly the R-512 protected-plane chronology.  The base
R-425 arm pair has conditionally iid replicas.  Every finite outer graph
step applies the same map to each of the two physical arms; applying that
map coordinatewise to an **abstract** countable arm extension preserves
exchangeability.  Tightness and weak closure then preserve infinite
extendibility; de Finetti gives (0.1).  No extra physical graph arm is
inserted in this argument.

This does **not** produce a visible anchor factor inside the completed
two-arm joining, a projectively compatible source for all depths, or extra
unweighted graph arms of one `T`.  The variable `theta` is a post-limit
dilation variable.

The source result isolates the marked obstruction sharply.  If the actual
DER mark has a **marked infinitely extendible** protected realization --
one mark, unchanged when arbitrarily many protected arms are permuted --
then relative de Finetti puts that mark in the common source.  Conditional
covariance vanishes, and a direct-sum polarization gives a normalized
positive R-519 Gram term.  For a real mark `m`, `||m||_infinity<=B`, and a
positive marked all-common scalar at least `tau`, one of two arm-local
polarizations satisfies

```text
M^(-1/2)sum_e ||Q_d(X_e plus-or-minus Y_e)||_2^2
 >=2tau/B.                                           (0.3)
```

Thus marked infinite extendibility would close the covariance part of
`G_PSD-identification` at the all-equal node.  It says nothing about the
later `G_diagonal-spread` gate.

The registered hypotheses do not supply this marked extension.  A fixed
rolewise pure-top mark is not the same thing as a previsible common-source
mark.  The distinction is exact already for one Bernoulli graph row.  If
`Y,Z` are independent fair signs and

```text
m=YZ,
```

then every proper marginal of `(m,Y,Z)` is product and

```text
E[mYZ]=1,
E(Y|C)=E(Z|C)=0                                      (0.4)
```

for the unique unmarked iid directing source.  The whole marked response
is conditional covariance.  There is no exchangeable three-arm extension
carrying the same fixed mark: it would force the same parity constraint on
every arm pair, contradicting the required fair-product pair marginals.
This derived marked table is realized from fixed sign payloads at two
escaping times of one Bernoulli shift; its marked coefficient is identically
one.  The mark itself is a moving function of both graph arms, not a third
fixed one-`T` role.  Pairwise mixing therefore cannot remove it as a
moving-test covariance.

The Bernoulli row is an all-orders-mixing product graph row, not a
nonproduct protected hierarchy, and the scalar stress does not satisfy the
full R-753 normalized edge premise.  It is a source-typed implication
stress, not a counterexample to multiple mixing.

A clean surviving sufficient hypothesis for this route is

```text
G_mark-ext:
the joint law of the actual inherited DER mark and the protected R-519
two-arm marginal, taken on the same physical row and chronology, admits
an abstract marked infinitely extendible realization, or the response
admits an equivalent source-adaptation estimate.                     (0.5)
```

Only the marked two-arm marginal in (0.5) is asserted to be physical; its
additional exchangeable arms would again belong to a probability dilation.

Unmarked protected extendibility is proved below.  `G_mark-ext` remains
open and is not claimed to be logically necessary for every possible
proof: the response estimate in (3.3), or a different entrance argument,
could replace it.  No proof or counterexample for the Rokhlin
multiple-mixing problem is claimed.

---

## 1. The exact R-519 source

At the base R-425 cut, write

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),
y in X^t.                                             (1.1)
```

Before deleting the anchor, the two-arm star is

```text
mu(dx)kappa_x(dy^0)kappa_x(dy^1).                    (1.2)
```

Thus the literal base source is

```text
mathcal C_0=sigma(x).                                (1.3)
```

After anchor deletion, `mathcal C_0` is latent.  It need not be a
sigma-field of the two-arm coordinate space.  This is already important:
retaining `x` as another physical role restores a visible source but also
retains an old nonproduct arm-plus-anchor marginal, so it is not the
proper-product endpoint.

At later completed depths R-512 registers the correlation operator
`P_d^arm` of the protected marginal of `eta_(d+1)` on `Y_d` and proves

```text
0<=P_d^arm<=I.                                       (1.4)
```

Positivity alone would not identify a conditional-square source.  The
protected chronology contains more information, however: it preserves
finite replica extensions.

### Theorem 1.1 (unmarked protected source dilation)

For every fixed completed depth `d`, the protected two-arm law
`rho_d^arm` is infinitely extendible.  Consequently it has a representation
(0.1), and its correlation operator has the factorization (0.2).

#### Proof

Use (0.0), and let

```text
Y_d=Omega_d^t                                      (1.5)
```

be one complete protected arm.  At depth zero, for every `n>=2`, (1.2)
has the extension

```text
rho_0^[n](dy^1,...,dy^n)
 =int kappa_x^(tensor n)(dy^1,...,dy^n)dmu(x).       (1.6)
```

Assume the protected arm pair at the preceding depth has an exchangeable
extension to countably many abstract arms.  In the R-512 induction, one
finite outer graph step acts on each of the two physical complete arms
through the same map

```text
Psi_m=Phi_m^(tensor t):Y_(d-1)->Y_d.                 (1.7)
```

Apply `Psi_m` to every arm in the abstract countable extension.  This gives
an exchangeable law `Xi_m` on `Y_d^N`, and its first two coordinates have
law

```text
(Psi_m times Psi_m)_*rho_(d-1)^arm.                 (1.8)
```

R-512's one prescribed outer weak limit, along the same row and without
changing its order, says that (1.8) tends to `rho_d^arm`.

Use the compact metrizable models fixed for the R-151/R-512 hierarchy
weak limits.  The one-coordinate marginals of `Xi_m`
converge to the one-arm marginal of `rho_d^arm`, hence are uniformly tight.
Exchangeability then makes the whole sequence `(Xi_m)` tight on the
countable product.  Explicitly, for `epsilon>0`, choose compact sets
`K_j subset Y_d` with

```text
sup_m Xi_m{y_j notin K_j}<epsilon 2^(-j).            (1.9)
```

The product of the `K_j` is compact, and the union bound gives mass at
least `1-epsilon`.  Prokhorov gives a subsequential limit `Xi`.
Finite-coordinate permutations are continuous, so exchangeability is
closed under this limit, while the already convergent first two-coordinate
marginal of `Xi` is `rho_d^arm`.  Therefore `rho_d^arm` has one countable
exchangeable extension.  The subsequence is taken only after the prescribed
two-arm limit and does not alter that limit or interchange hierarchy axes.

De Finetti on the standard Borel arm space gives a random directing
measure `Theta_d` with law `Pi_d` and the representation (0.1).  For
`h in L2(Y_d)`, define `Q_dh(theta)=theta(h)`.  Direct calculation gives

```text
<f,P_d^arm h>
 =int conjugate(theta(f))theta(h)dPi_d(theta)
 =<Q_df,Q_dh>,                                      (1.10)
```

which is (0.2).  QED.

### 1.1 What Theorem 1.1 does not say

The proof extracts an exchangeable extension after the completed two-arm
limit.  It does not assert any of the following:

```text
Theta_d is measurable from either physical arm;
Theta_d is an extra coordinate in the original graph row;
the extensions at different d are projectively compatible;
three or more arms form a proper-product graph cluster;
the directing source has an unweighted one-T realization.       (1.11)
```

Indeed, retaining three complete R-425 arms would leave the nonproduct
two-arm law as a proper marginal.  Theorem 1.1 is a probability dilation,
not an arity-amplification operation.

This explains the exact meaning of a "common source" in the completed
R-519 ledger.  One may use `mathcal C_d=sigma(Theta_d)` on the dilation.
One may not silently identify it with a visible physical past or with the
original time-zero anchor.

---

## 2. When a mark really is adapted

The unmarked extension has a marked relative version, but only for marks
which are present before the common arm pushforwards.

### Definition 2.1 (marked protected extendibility)

A marked two-arm law `tilde rho(dm,dy^0,dy^1)` is marked infinitely
extendible if it is the `(m,y^1,y^2)` marginal of one countably
exchangeable law.  Equivalently, on these standard Borel spaces it has a
projectively consistent family

```text
tilde rho^[n](dm,dy^1,...,dy^n)                     (2.1)
```

which is invariant under every permutation of the arms while leaving the
single mark `m` fixed.

Relative de Finetti then gives a source

```text
mathcal C=sigma(m,Theta)                             (2.2)
```

such that the arms are iid conditional on `mathcal C`.  In particular the
mark is `mathcal C`-measurable.

### Proposition 2.2 (previsible marks propagate)

Suppose a bounded mark `m_0(x)` is measurable at the base source (1.3), is
kept unchanged by the finite outer maps (1.7), and the joint law of this
unchanged mark and the two arms is carried through each prescribed outer
weak limit along the same row.  Then each resulting completed marked
protected arm pair has a marked infinitely extendible dilation carrying
this mark.

#### Proof

At the base use

```text
int delta_(m_0(x))(dm) kappa_x^(tensor n)(dy^1,...,dy^n)dmu(x). (2.3)
```

Push every arm, but not `m`, through (1.7).  The tightness argument in
Theorem 1.1 applies on the product of the compact mark range and the
countable arm space.  Its limit is exchangeable relative to the unchanged
mark and has the prescribed marked two-arm marginal by the joint-convergence
hypothesis.  Conditional de Finetti proves the assertion.  No unmarked
limit is silently upgraded to marked convergence.  QED.

The word **previsible** is essential.  A formula which uses both completed
arms, even if it uses one fixed rolewise payload at every finite row, is not
the unchanged mark in (2.3).

### Proposition 2.3 (normalized covariance transfer)

Let `(m,Y^0,Y^1)` have a marked infinitely extendible realization.  Let
`mathcal C` be (2.2), let

```text
(Qh)(mathcal C)=E[h(Y^0)|mathcal C],                (2.4)
```

and let `m` be real with `||m||_infinity<=B`.  For an edge set `E`,
`|E|=M`, take arm-local square-integrable functions `X_e,Y_e` and put

```text
S=M^(-1/2)sum_e Re E[m X_e(Y^0)conjugate(Y_e(Y^1))]. (2.5)
```

If `S>=tau>0`, then for one sign `epsilon in {+1,-1}`,

```text
M^(-1/2)sum_e ||Q(X_e+epsilon Y_e)||_2^2
 >=2tau/B.                                          (2.6)
```

#### Proof

Conditional iid and source measurability give

```text
E[m X_e(Y^0)conjugate(Y_e(Y^1))]
 =E[m (QX_e)conjugate(QY_e)].                       (2.7)
```

Write `m=m_+-m_-`.  For `sigma in {+,-}` and
`epsilon in {+1,-1}`, define the nonnegative quantities

```text
q_(sigma,epsilon)
 =M^(-1/2)sum_e
   ||sqrt(m_sigma) Q(X_e+epsilon Y_e)||_2^2.         (2.8)
```

Real polarization gives exactly

```text
4S=q_(+,+)-q_(+,-)-q_(-,+)+q_(-,-).                (2.9)
```

Hence

```text
q_(+,+)+q_(-,-)>=4tau,                              (2.10)
```

so one of those two terms is at least `2tau`.  Since
`0<=m_sigma<=B`, dropping the weight gives (2.6), with `epsilon=+1`
in the first case and `epsilon=-1` in the second.  QED.

The direct-sum normalization in (2.8) is exactly the R-756
`M^(-1/4)` scaling.  If every `X_e` and `Y_e` belongs to the all-equal
complete-arm payload catalogue, so does their finite polarization.  Thus
(2.6) is a protected normalized Gram lower bound at `pi_all`; it neither
releases role-edge labels nor proves pair coherence.

For a finite complex marked catalogue one first performs the usual finite
phase polarization and then applies Proposition 2.3 to its real signed
pieces.  This changes only a depth-independent constant.

---

## 3. Fixed pure-top is not source-previsible

There are three different assertions:

```text
the role payload formula does not change with depth;
the marked test is pure top on the two physical arms;
the mark is present in the source before the arms are replicated.       (3.1)
```

Only the third assertion implies Proposition 2.2.

The distinction is already visible in the R-425 inherited witness.  If
`F` is the old complete-arm product test, the anchor-deleted top witness is

```text
F(y^0)F(y^1).                                       (3.2)
```

Its rolewise formula is fixed and it is full top on the deleted output,
but it is a function of the two arms, not a retained function of the
deleted anchor.  It can sometimes be handled by an additional armwise
factorization, but source measurability does not follow from (3.2).

The R-749 label has the opposite chronology issue.  At one already
completed grouped depth it is measurable on that completed anchor and the
grouped relative square is valid.  The label is then chosen from the
whole-depth flat and transported to the physical interleaved row.  It was
not fixed before the outer limits which created that same completed depth.
Calling its finite cylinder representative "a function of the original
point" does not repair the order: every finite graph test is such a
function, and graph-measurability is not closed under a moving weak limit.

Proper-face product laws also do not imply source adaptation.  They kill
fixed centered tests which omit a role.  The covariance residual uses the
mark together with both complete arms and is a full-role test.  Pairwise
mixing controls each fixed pair after earlier parameters are frozen; it
does not control a test which contains the later arm parameter.

The weakest quantitative replacement for exact marked extendibility is a
response-norm adaptation estimate.  If `m_d^src` is a uniformly bounded
source-measurable mark on one protected dilation and

```text
M_d^(-1/2)sum_e
 E[(m_d-m_d^src)X_(d,e)conjugate(Y_(d,e))]=o(1),     (3.3)
```

then the positive DER response transfers to `m_d^src`, and Proposition 2.3
applies.  Plain `L2` approximation of marks is sufficient only when the
normalized combined response tensor has a uniform `L2` bound.  Bounding
each summand separately would require the much stronger error
`o(M_d^(-1/2))`.

Equation (3.3), or marked infinite extendibility itself, is a sufficient
adaptedness input absent from the current route ledger.

---

## 4. The Bernoulli collider is a source-typed stress

Let `Y,Z` be independent fair signs and put

```text
m=YZ.                                                (4.1)
```

Then `(m,Y,Z)` is the three-sign parity law.  Every two-coordinate marginal
is product, and

```text
E(m|Y)=E(m|Z)=0,
E(Y|m)=E(Z|m)=0,
E[mYZ]=1.                                           (4.2)
```

Thus `m` is a centered full two-arm pure-top mark.  The unmarked arm law is
product, so in every iid-mixture representation its directing arm measure
is almost surely the fair-sign law.  Indeed, if `a(C)=E(Y|C)`, then

```text
0=E[YZ]=E[a(C)^2],                                  (4.3)
```

and hence `a(C)=0`; for a sign this fixes the whole conditional law.  If
the mark were source measurable while the arms were conditionally iid,
it would therefore be independent of `(Y,Z)`, contradicting `m=YZ`.

There is an equivalent finite-extension proof.  Suppose one mark and three
exchangeable arms had the required two-arm marked marginal.  The pairs
`(Y_1,Y_2)` and `(Y_1,Y_3)` would give

```text
m=Y_1Y_2=Y_1Y_3
```

almost surely, so `Y_2=Y_3`.  But every unmarked arm pair must have the
independent fair-sign law.  This is impossible.  Hence the marked law is
not marked infinitely extendible, although its unmarked two-arm law is.

### 4.1 Derived moving mark on a literal two-arm one-`T` row

Take the two-sided fair Bernoulli shift and the fixed coordinate sign `f`.
On the literal two-arm graph row at times

```text
n, 3n                                                 (4.4)
```

put

```text
Y_n=f circ T^n,
Z_n=f circ T^(3n),
m_n=Y_nZ_n.                                          (4.5)
```

the two displayed coordinate signs are already independent for every `n`,
and their gap `2n` escapes.  The **derived marked augmentation** nevertheless
has scalar

```text
E[m_nY_nZ_n]=1                                      (4.6)
```

for every `n`.  The mark uses one fixed rolewise product recipe and one
fixed observable `f`; no additional decoder is selected with `n`.  But
`m_n` is not `g circ T^a` at a third graph time for one fixed observable
`g`: it is a moving function of both remote graph roles.  Thus the unmarked
two-arm row is a literal one-`T` graph row, whereas `(m_n,Y_n,Z_n)` is a
derived marked augmentation, not a three-role off-diagonal joining.  Its
dependence on the second arm cannot be frozen as an anchor test before that
arm index is selected.

Absorbing the two factors of `m` into `Y` and `Z` turns (4.6) into the
constant square.  That square lies in the proper/baseline sector, not in
the protected full-arm top sector.  This is the two-sign version of the
R-756 warning that coupled polarization may select a large self energy
without selecting the required top Gram.

The derived-mark stress proves only the following negative implication:

```text
unmarked protected source + proper marked faces + fixed rolewise formula
+ pairwise/all-order mixing
 -> source adaptation of the mark;                          FALSE. (4.7)
```

It does not refute a theorem using the actual nonproduct completed mark,
does not give the R-753 normalized all-edge response, and is not a dynamical
counterexample.

---

## 5. Exact handoff

The covariance part of the protected entrance now has the following typed
ledger.

```text
R-512 protected chronology
 -> unmarked post-limit conditional-iid source dilation;       PROVED

previsible source mark before every common arm pushforward
 -> marked infinite extendibility;                             PROVED

marked infinite extendibility + positive normalized DER scalar
 -> positive normalized protected pi_all Gram;                 PROVED
                                                                conditionally

fixed rolewise pure-top mark + proper faces + mixing
 -> marked infinite extendibility/source adaptation;           FALSE as a
                                                                soft implication

actual completed inherited DER mark and same one-T chronology
 -> G_mark-ext or response adaptation (3.3);                    OPEN

G_mark-ext -> covariance part of G_PSD-identification;         PROVED
                                                                conditionally
G_diagonal-spread and G_pair-coherence;                         still OPEN.
```

For this route, the next productive question is no longer whether an
abstract common source exists: Theorem 1.1 supplies one.  It is whether the
actual positive DER mark can be included in the same protected exchangeable
extension without changing the row, the ordinary-limit order, or the mark,
or whether the weaker response estimate (3.3) can be proved directly.  This
is the same-row marked common-anchor gate for the present argument, not a
claim that every possible proof must pass through `G_mark-ext`.
