# R-875: the strict arbitrary-arity gate is a pure `2s`-cumulant wall

## 0. Verdict

**NO SCHUR RELEASE PROVED / EXACT `2s`-CUMULANT TYPING / ROLE-DELETION,
POLARIZATION AND REROOT DESCENTS REJECTED / DYNAMIC MULTIROW PARITY
FIREWALL CONSTRUCTED.**

Fix `s>=3` in the strict branch of the repaired R-871 reduction.  Thus one
mixing zero-entropy transformation is already known to be mixing of every
order at most `s`, and there are fixed bounded centered nonzero functions
`phi_1,...,phi_s` and tail-fully-separated literal packets

```text
xi_j=product_(a=1)^s U^(n_(a,j))phi_a / product_a||phi_a||_2, (0.1)
```

with

```text
G_j=||xi_j||_2^2 ->1,
C_(i,k)=<xi_i,xi_k> ->theta,              0<theta<1.          (0.2)
```

The hoped-for three-row release would force, along a legal late triple,

```text
C_(i,k)-C_(i,j)C_(j,k)/G_j ->0.                             (0.3)
```

R-871 instead gives the limit `theta(1-theta)>0` for every sufficiently
late triple in its selected tail.

The new exact fact is that every crossed coefficient in (0.2) is, in the
relevant cluster limit, a **pure joint cumulant of order `2s`**.  Indeed its
`2s` physical times are mutually escaping, while every subcollection of at
most `s` coordinates has product law by the already known lower mixing.
Every nontrivial partition of `2s` indices has a block of size at most `s`,
and the cumulant of that centered product block is zero.  Therefore

```text
lim C_(i,k)=lim kappa_(2s)(bar phi_(1,i),...,bar phi_(s,i),
                          phi_(1,k),...,phi_(s,k)).             (0.4)
```

This is a sharpening, not a release.  Lower mixing identifies the first
uncontrolled object exactly; it does not make that object vanish.  The
Schur term in (0.3) is a difference between one `2s`-cumulant and a product
of two `2s`-cumulants.  It is not a lower-order cumulant or a tower-property
identity.

Sections 3--5 show that proper faces, finite polarization, currying,
multi-packet rerooting and conditional Schur complements do not legally
lower this arity.  Sections 6--7 give a stronger firewall than R-871's
one-time noisy-parity example.  For every `s>=2`, every number of packet
rows `m>=3`, and every `0<rho<1`, an explicit law has

* all marginals of at most `s` physical variables product;
* a symmetric noisy-parity top channel of strength `rho` in every row;
* packet Gram `G_j=1`, `C_(i,k)=rho^2=theta`;
* the exact positive Schur and even conditional-covariance residual
  `theta(1-theta)`;
* nonzero pure `2s`-cumulants and zero controlled lower coefficients;
* an iid-time lift whose complete proper role-process faces in each
  one-row channel are product, whose finite-block Walsh channel is explicit,
  and whose one-row law is invariant under every reroot permutation.

The lift is Bernoulli and has positive entropy.  It is not a separated
scalar-power graph joining of one zero-entropy transformation, hence is not
a counterexample to the gate or to multiple mixing.  It proves the exact
negative statement that no argument using only the lower marginal table,
top-cumulant algebra, role deletion, finite polarization, one-row reroot
symmetry, positivity, or Schur conditioning can establish (0.3).

The remaining lemma is still

### `G_zero-entropy-same-T-s-packet-2s-cumulant-Schur-release(s)`

> For the literal fixed centered packets (0.1) on one mixing zero-entropy
> `T` which is mixing through order `s`, show that same-one-`T` chronology
> forbids a strict equicorrelated tail.  Equivalently, force (0.3) for some
> legal late triples, or otherwise rule out the coherent nonzero pure
> `2s`-cumulants in (0.4).

This is the cumulant-normalized form of
`G_graph-origin-s-packet-scalar-Schur-release`.  It remains open for every
`s>=2`; R-875 proves neither the induction step nor Rokhlin's theorem.

---

## 1. Exact input and quantifiers

Only the repaired R-871 strict branch is used.  Normalize

```text
d=product_a||phi_a||_2,
X_(a,j)=U^(n_(a,j))phi_a,
xi_j=d^(-1)product_a X_(a,j).                                (1.1)
```

The selected row sequence has two distinct separation properties.

1. Within each row, all `n_(a,j)` separate.  Mixing of order `s`, applied
   to the fixed functions `|phi_a|^2`, gives `G_j->1`.
2. Across any fixed finite collection of distinct selected rows, all
   physical packet times separate.  In particular the `2s` times in every
   crossed coefficient and the `3s` times in every late three-row block are
   mutually escaping.

The crossed tail Gram was obtained from weak convergence, not from
`2s`-fold mixing.  R-875 does not change that construction.  It only asks
what lower mixing says about the limiting `2s`-variable law after the Gram
has already been selected.

For any sequence of late row pairs `(i_l,k_l)`, pass, if necessary, to a
subsequence on which the joint laws of the bounded scalar readers

```text
(bar X_(1,i_l),...,bar X_(s,i_l),
 X_(1,k_l),..., X_(s,k_l))                                  (1.2)
```

converge.  All conclusions below concern this finite reader law; no cluster
ergodicity and no uniform mixing rate are assumed.  Mixing through order
`s` makes every marginal of (1.2) of size at most `s` the product of its
one-coordinate laws.  Since every reader in (1.2) is centered, every
nonempty such mixed moment is zero.

---

## 2. The crossed Gram is exactly the first uncontrolled cumulant

For bounded complex random variables `Z_1,...,Z_q`, use the standard joint
cumulants determined by

```text
E product_(l=1)^q Z_l
 =sum_(pi partition of [q]) product_(B in pi) kappa(Z_l:l in B). (2.1)
```

Apply (2.1) to the `2s` limiting readers in (1.2).  If `pi` is not the
one-block partition, at least one block `B` has

```text
1<=|B|<=s.                                                    (2.2)
```

That block has product law.  For `|B|=1` its cumulant is its zero mean; for
`2<=|B|<=s` independence makes its joint cumulant zero.  Hence every
nontrivial partition term in (2.1) vanishes and

```text
E product_(a=1)^s bar X_(a,i) X_(a,k)
 =kappa_(2s)(bar X_(1,i),...,bar X_(s,i),
             X_(1,k),...,X_(s,k))                            (2.3)
```

in the pair-cluster limit.  Dividing by `d^2` gives (0.4).  Thus lower
mixing has removed every decomposable contribution to the Gram; the
surviving `theta` is an irreducible top cumulant.

The same observation applies independently to `C_(i,j)`, `C_(j,k)` and
`C_(i,k)`.  It supplies no relation among the three top cumulants.  In
particular,

```text
R_(i,j,k)=C_(i,k)-C_(i,j)C_(j,k)/G_j                         (2.4)
```

is not the `2s`-cumulant of a role-deleted face.  Its second term is a
product of numbers computed on two different pair blocks.  The same-row
quantity `G_j` uses only the `s` fixed functions `|phi_a|^2`; its proof and
typing are different from (2.3).

There is also no hidden `3s`-order conditional-independence statement.
Known mixing controls every collection of at most `s` of the `3s` physical
times.  A face containing complete packets from two rows already has size
`2s` and lies beyond the induction hypothesis.

---

## 3. Proper faces and finite polarization give a zero descent

Let the one-row cluster channel be

```text
K:L2(mu^s)->L2(mu),
Lambda(f_0;f_1,...,f_s)=<bar f_0,K(f_1 tensor ... tensor f_s)>. (3.1)
```

Every proper-face channel is expectation onto constants.  Consequently,
when the root reader and the active remote readers are centered,

```text
Lambda(f_0;f_1,...,f_(a-1),1,f_(a+1),...,f_s)=0              (3.2)
```

for every omitted role `a`.  More generally every coefficient missing a
remote role is zero.  Finite polarization takes linear combinations of
these multilinear coefficients, so it cannot manufacture a nonzero
coefficient whose monomial omits a role.  Constants are not killed: the
proper-face Markov channel sends `1` to `1`; the zero statement is only for
centered/full-top responses.

Currying does not evade this fact.  Fixing nonconstant readers `h_a` in
`s-2` roles can define a nonzero algebraic bilinear form

```text
B(f_0;f_p,f_q)=Lambda(f_0;f_p,f_q,(h_a)_(a notin {p,q})).     (3.3)
```

But on a graph row its pullback still contains

```text
product_(a notin {p,q}) U^(n_(a,j))h_a.                      (3.4)
```

Those are `s-2` additional moving packets.  Absorbing (3.4) into an
observable makes that observable depend on `j`; integrating it into a
kernel gives a signed, generally nonpositive functional rather than a
proper-face conditional Markov channel.  Thus (3.3) is not the fixed
centered two-packet syntax of R-870.

This gives the exact no-descent statement supported by the hypotheses:
integration against constants kills the centered top response, while
integration against nonconstant readers retains every physical role.

---

## 4. Rerooting produces strict channels, not an inverse

Rerooting one graph row at role `b` subtracts `n_(b,j)` from every time and
permutes the old root into a remote coordinate.  It is a legal way to curry
the same `(s+1)`-linear coefficient.  It does not produce an inverse of
`K`, an isometry, or a common two-role channel.  The remote tensor space and
the distinguished root reader change, and combining reroots across several
packet rows introduces row-dependent translations.

At the scalar level all `s+1` currying operators can be strict
contractions simultaneously.  The firewall in Section 6 is stronger: its
one-row density depends only on the product of all `s+1` signs, so it is
invariant under every coordinate permutation.  Every reroot therefore has
the same strict coefficient `rho`.  Exact reroot symmetry plus all proper
faces product still does not force norm attainment or a two-role response.

The `theta=1` edge was different.  There conditional Pythagoras supplied an
exact decoder, and rerooted independence fed the Haar-coset theorem.  In
the strict branch there is positive conditional noise and no decoder to
which that theorem applies.

---

## 5. The Schur projection is not a proper-face conditioning

The operator used in R-871 is

```text
P_j=|xi_j><xi_j|/G_j.                                       (5.1)
```

It is the rank-one Hilbert projection onto one whole `s`-packet vector.
It is not conditional expectation onto a coordinate face of the cluster.
The proper-product identities therefore provide no tower law for
`P_i P_j P_k` and no reason for (2.4) to vanish.

Even replacing (5.1) by genuine conditioning on the middle packet would
not follow from the current marginal table.  The explicit firewall below
has packet signs `H_j` satisfying

```text
E[H_i|H_j]=theta H_j,
E[H_i H_k|H_j]=theta,
Cov(H_i,H_k|H_j)=theta(1-theta)>0.                            (5.2)
```

Thus its full conditional covariance equals the rank-one Schur residual.
Positivity accepts the strict residual; eliminating it requires the
missing graph chronology, not a generic conditional-covariance inequality.

---

## 6. An exact multirow, all-arity Schur firewall

Fix `s>=2`, `m>=3` and `0<rho<1`.  Let

```text
X                         be a fair sign,
B_1,...,B_m               be independent signs with E B_j=rho,
A_(a,j), 1<=a<s, 1<=j<=m be independent fair signs,           (6.1)
```

all mutually independent.  Put

```text
Y_(a,j)=A_(a,j)                                  (a<s),
Y_(s,j)=X B_j product_(a<s)A_(a,j),
H_j=product_(a=1)^sY_(a,j)=X B_j.                           (6.2)
```

This elementary law has the following exact properties.

### 6.1 Lower faces

For each row `j`,

```text
P(X=x,Y_(1,j)=y_1,...,Y_(s,j)=y_s)
 =2^(-(s+1))(1+rho x product_a y_a).                         (6.3)
```

Therefore every proper marginal of the `s+1` variables in one row is the
fair product law.  More globally, every selection of at most `s` variables
from

```text
{X} union {Y_(a,j):1<=a<=s,1<=j<=m}                          (6.4)
```

is fair and independent.  To see this, if a selected row is incomplete,
one unobserved fair `A_(a,j)` masks its possible `Y_(s,j)`.  A selection of
size at most `s` can contain at most one complete row and, if it does, no
other variable; that row is itself uniform because `X B_j` is fair.

In fact any selection which is incomplete in every row is product and
independent of `X`, with no cardinality restriction.  Thus the construction
models both the known order-`s` physical marginal ledger and every one-row
proper face.

The marginal containing all remote variables from two complete rows is not
product: its two packet parities have correlation `rho^2`.  This is not a
defect in the advertised ledger.  That marginal contains `2s` physical
variables, whereas lower mixing controls only at most `s`; nor is it a
proper face of either individual `(s+1)`-coordinate row cluster.  The model
must not be reinterpreted as saying that row arrays grouped into `s` giant
roles have a product remote face.

### 6.2 Strict top response and the three-row residual

Equations (6.1)--(6.2) give

```text
E[H_j|X]=rho X,
||H_j||_2^2=1,
E[H_i H_k]=rho^2=theta                    (i!=k).             (6.5)
```

Hence for distinct `i,j,k`,

```text
<H_i,(I-|H_j><H_j|)H_k>
 =theta-theta^2=theta(1-theta)>0.                            (6.6)
```

Conditioning on the full sign `H_j` gives exactly (5.2), so the firewall
survives a stronger operation than the rank-one calculation.

### 6.3 Pure top cumulants

All readers are centered.  For two distinct rows, every subcollection of
the `2s` variables

```text
Y_(1,i),...,Y_(s,i),Y_(1,k),...,Y_(s,k)                      (6.7)
```

of size at most `s` is product.  The partition argument of Section 2 gives

```text
kappa_(2s)(Y_(1,i),...,Y_(s,i),Y_(1,k),...,Y_(s,k))
 =E[H_iH_k]=rho^2.                                           (6.8)
```

Likewise the one-row top cumulant is

```text
kappa_(s+1)(X,Y_(1,j),...,Y_(s,j))=rho.                      (6.9)
```

Thus nonzero top response, a strict equicorrelated Gram, and all currently
controlled lower cumulants coexist exactly at every arity.

---

## 7. Iid-time lift and the complete Walsh ledger

Take independent copies of the whole construction (6.1)--(6.2) at every
time `t in Z` and use the shift.  This is a Bernoulli, hence mixing, process.
For a fixed packet row, every proper collection of the complete coordinate
processes

```text
X=(X_t)_t, Y_1=(Y_(1,j,t))_t,...,Y_s=(Y_(s,j,t))_t           (7.1)
```

is an independent family of fair Bernoulli processes.  The full law is
invariant under every permutation of these `s+1` processes.

The finite-block channel is exact.  For finite time sets `E_a subset Z`,
write `Y_(a,E_a)=product_(t in E_a)Y_(a,j,t)` and
`X_E=product_(t in E)X_t`.  Conditional independence over time gives

```text
E[product_(a=1)^s Y_(a,E_a) | (X_t)_t]
 =rho^|E| X_E,     if E_1=...=E_s=E,
 =0,               otherwise.                               (7.2)
```

Equivalently, the only nonconstant Walsh coefficients are synchronized
full-role coefficients.  Deleting one role makes every centered coefficient
zero; constants still map to constants.  Every one-row reroot has the same
formula.

The single-row memoryless noisy-parity channel in (7.2) is the construction
already recorded in R-207, Proposition 6.1.  What is new here is its use as
an all-arity cumulant/reroot firewall together with the multirow extension
(6.1)--(6.8), which realizes the exact strict Schur residual while retaining
all order-`s` physical marginals.

The multirow copy retains (6.5)--(6.8) at each time.  It is therefore a
dynamic, complete-process and three-row strengthening of the static
one-row parity firewall in R-871.

Its scope is equally important.  The shift has positive entropy, and the
coordinate joining in (7.1) was imposed directly.  It is not obtained as a
weak limit of mutually separated scalar powers of one zero-entropy `T`.
Indeed a Bernoulli base is mixing of all orders, so its separated graph
clusters are product.  The construction is not a graph counterexample; it
isolates which information a successful proof must use.

---

## 8. What remains

The attack ledger is now

```text
lower mixing through order s
 ->all <=s-coordinate cluster marginals product;                 PROVED

crossed s-packet Gram
 ->pure irreducible 2s-th cumulant;                               PROVED

proper-face deletion / constant insertion
 ->expectation onto constants / centered top response zero;      PROVED

finite polarization
 ->nonzero fixed two-role Markov channel;                         NO ARROW

currying with nonconstant readers
 ->literal deletion of the other moving packets;                 NO ARROW

all one-row reroots
 ->strict contraction impossible;                                FALSE SOFTLY

proper-face conditioning
 ->rank-one or full middle-packet Schur residual zero;            FALSE SOFTLY

dynamic multirow parity law
 ->all lower ledgers + pure 2s cumulant + positive Schur return;  PROVED

dynamic firewall
 ->zero-entropy same-one-T graph counterexample;                  NONE

same-one-T zero-entropy chronology
 ->2s-cumulant Schur release (0.3);                               OPEN

least-order induction step / universal multiple mixing;           OPEN
Rokhlin's theorem;                                                 OPEN.
```

In plain terms, the extra roles do not average away the obstruction.  They
hide it at the first order not covered by the induction hypothesis: two
complete `s`-packets make one irreducible `2s`-point correlation.  What is
still missing is a genuinely dynamical zero-entropy lemma saying that such
correlations, when all packet times come from powers of the same `T`, cannot
maintain the strict common component `0<theta<1` across three separated
rows.
