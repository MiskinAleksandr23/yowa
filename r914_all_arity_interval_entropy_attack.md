# R-914: every finite arity has one fixed packet palette and a `3s`-interval entropy bound

## 0. Verdict

**THE AUDITED R-904 FIXED-PALETTE ARGUMENT EXTENDS TO EVERY FIXED FINITE
`s>=2` / FINITE-VALUED PURE `s`-TENSOR RE-EXPOSURE IS LEGAL BEFORE THE
GRAPH TAIL IS SELECTED / THE FIXED SCHUR PAIR HAS UNIFORM POSITIVE
ONE-SITE MUTUAL INFORMATION / ITS MOVING BLOCK LAW HAS UNIFORM
`3s H(P_[0,N))=o(N)` COMPLEXITY / THE EXACT TOTAL-CORRELATION IDENTITY
REDUCES EVERY ARITY TO THE SAME UNPROVED TEMPORAL ANTI-SCREENING DEFICIT /
AN ALL-ARITY CONSTANT-WORD PARITY LAW SATURATES THAT DEFICIT WHILE
RETAINING EVERY ORDER-`s` LOWER FACE / ONE SUPERLACUNARY GAP TRACK GIVES
THE SAME `K^2` ROW-PACKING FIREWALL / NO STRICT GATE `G_s`, INDUCTION
STEP, OR MULTIPLE-MIXING THEOREM IS PROVED.**

Fix one finite `s>=2` and work at a least failed order `r=s+1` in the
audited R-871/R-875 setup.  After Pinsker-first localization, `T` is one
invertible zero-entropy transformation which is mixing through order `s`.
The nonproduct graph cluster has a nonzero full-top channel

```text
K_top:(L2_0(mu))^(tensor s) ->L2_0(mu).                         (0.1)
```

Centered finite-valued functions are dense in `L2_0`.  Therefore the
nonzero channel can be re-exposed on one pure tensor

```text
v=phi_1 tensor ... tensor phi_s,                               (0.2)
```

where every `phi_a` is fixed, centered, finite-valued, and nonzero.  This
choice is made before selecting graph rows.  The R-871 tail selection and
the audited all-arity norm-one exclusion then give literal packets

```text
xi_j=d^(-1) product_(a=1)^s U^(n_(a,j))phi_a,
d=product_a ||phi_a||_2,

xi_j ->eta weakly,        ||xi_j||_2^2 ->1,
<xi_i,xi_k> ->theta=||eta||_2^2,       0<theta<1,              (0.3)
```

uniformly on the selected late Gram tail.  No already selected witness is
quantized, and no approximation is made after a row has been chosen.

Let

```text
P=join_(a=1)^s sigma(phi_a).                                  (0.4)
```

This is one fixed finite partition.  All normalized packets have one fixed
finite alphabet `A`.  For every sufficiently late ordered triple `i<j<k`,
put

```text
X_t=U^t xi_i,
Y_t=U^t(xi_k-theta xi_j),       W_t=(X_t,Y_t).                 (0.5)
```

With the complex covariance convention stated in Section 1,

```text
Cov(X_0,Y_0) ->theta(1-theta)>0.                              (0.6)
```

The alphabets `A` and `A-theta A` do not move.  Consequently there is a
constant `gamma_s>0`, depending on this fixed witness but not on the late
triple, such that

```text
I(X_0;Y_0)>=gamma_s.                                         (0.7)
```

The length-`N` joint output reads only the `3s` translated `P`-name
intervals at the physical centres of rows `i,j,k`.  Hence

```text
H(W_[0,N)) <=3s H(P_[0,N))=o(N),                             (0.8)
```

uniformly in the triple, its diameter, and every legal `N`-first/rows-late
diagonal.  For `s=2`, (0.8) is exactly the six-interval estimate of R-904.
No `3s`-fold mixing is used.

For a frozen triple define temporal total correlation by

```text
TC_N(Z)=sum_(t<N)H(Z_t)-H(Z_[0,N)),
Omega_N=TC_N(X)+TC_N(Y)-TC_N(W).                             (0.9)
```

Then the exact identity is

```text
I(X_[0,N);Y_[0,N))=N I(X_0;Y_0)-Omega_N.                    (0.10)
```

Thus every arity has the same remaining entropy lemma: prove, along some
legal moving diagonal, a linear deficit of `Omega_N` from its endpoint
`N I(X_0;Y_0)`.  Such a deficit would contradict (0.8).  It is not proved.

Sections 5--6 extend the R-909 firewalls.  A genuine finite law has all
order-`s` physical marginals product, all one-row proper faces product, the
strict Gram and Schur covariance, but constant temporal words and only
`O(1)` block mutual information.  Separately, after thinning just one row
gap track to a signed superlacunary sequence, at most `K^2` rows can be
packed into `K` dense intervals.  These are exact negative results about
generic finite entropy and packing strategies, not graph counterexamples.

---

## 1. Input, conventions, and the legal finite-valued exposure

Use the complex Hilbert convention

```text
<f,g>=int conjugate(f) g dmu,
Cov(Z,V)=E[conjugate(Z-EZ)(V-EV)].                            (1.1)
```

The real case is the special case in which conjugation is invisible.  The
number

```text
theta=||Kv||_2^2/||v||_2^2                                  (1.2)
```

is therefore real and nonnegative, so the coefficient in
`xi_k-theta xi_j` needs no conjugation.

Let

```text
D_fin={f in L2_0(mu): f has finite essential range}.          (1.3)
```

Every element of `D_fin` is bounded.  Finite simple functions are dense in
`L2(mu)`, and subtracting the mean preserves finite range, so `D_fin` is
dense in `L2_0(mu)`.  It follows that the algebraic span of

```text
f_1 tensor ... tensor f_s,             f_a in D_fin,          (1.4)
```

is dense in `(L2_0)^(tensor s)`.  If `K_top` killed every pure tensor in
(1.4), linearity would kill their algebraic span and continuity would kill
all of `K_top`, contrary to (0.1).  Hence a pure finite-valued tensor (0.2)
has `Kv!=0`.  None of its factors can be zero.

This selection takes place at the exact legal point

```text
Pinsker-first zero-entropy localization
 ->nonproduct (s+1)-cluster
 ->full-top channel K_top
 ->finite-valued pure tensor v
 ->literal graph rows and fully separated Gram tail.          (1.5)
```

It does **not** claim that functions frozen later in R-871 can be rounded
without changing their channel.  It returns to the channel-exposure step.

Apply the R-871 selector to this `v`.  Mixing through order `s`, applied to
the fixed functions `|phi_a|^2`, gives the same-row norm limit in (0.3).
Weak convergence gives the crossed Gram selector; no `2s`-fold mixing is
being inserted.  The nonzero response gives `theta>0`, while the audited
R-871 norm-one argument excludes `theta=1` for every pure bounded centered
`s`-tensor.  Thus the selected finite-valued witness lies in the strict
branch `0<theta<1`.

The same order-`s` mixing, now applied to the centered `phi_a`, gives

```text
m_j:=E xi_j ->0.                                            (1.6)
```

After relabelling, the selected physical times are tail-fully-separated:
for every fixed `R`, all distinct centres among any sufficiently late
finite collection of rows are more than `R` apart.  In particular, after
`N` is fixed one may choose `i<j<k` so late that their `3s` centres are
pairwise more than `3N` apart.  Constants and tail thresholds below may
depend on the fixed finite `s` and the fixed witness; no assertion is
uniform in `s`.

---

## 2. The fixed Schur palette and the conjugated covariance

Write

```text
A={d^(-1) product_(a=1)^s z_a:
       z_a in essential_range(phi_a)}.                         (2.1)
```

This is a fixed finite subset of `C`, and every `xi_j` takes values in
`A`.  Thus the two variables in (0.5) take values in the fixed alphabets

```text
A,                         B=A-theta A.                       (2.2)
```

Let `C_(p,q)=<xi_p,xi_q>`.  From (1.1), for a late triple,

```text
Cov(X_0,Y_0)
 =C_(i,k)-theta C_(i,j)
  -conjugate(m_i)(m_k-theta m_j).                            (2.3)
```

The tail Gram convergence is uniform in late distinct pairs, and (1.6) is
uniform after a tail threshold.  Therefore (2.3) converges uniformly over
late triples to

```text
theta-theta^2=theta(1-theta)>0.                              (2.4)
```

Choose a tail threshold and `delta_s>0` so that

```text
|Cov(X_0,Y_0)|>=delta_s                                     (2.5)
```

for every later ordered triple.  Put

```text
M_X=max_(x in A)|x|,       M_Y=max_(y in B)|y|.               (2.6)
```

If `p` is the joint law of `(X_0,Y_0)` and `q=p_X tensor p_Y`, then

```text
Cov(X_0,Y_0)=sum_(x,y)(p(x,y)-q(x,y)) conjugate(x)y,
delta_s<=M_X M_Y ||p-q||_1.                                 (2.7)
```

Using natural logarithms, Pinsker gives

```text
I(X_0;Y_0)=D(p||q)
 >=(1/2)||p-q||_1^2
 >=delta_s^2/(2 M_X^2 M_Y^2)=:gamma_s>0.                    (2.8)
```

Changing the entropy base only rescales `gamma_s`.  This proves (0.7)
without a moving regression coefficient, moving quantizer, or moving
alphabet.  The limiting real number `theta` is used in every triple.

Notice that (2.3) is a Schur-inspired pair, not the exact finite-row
orthogonal residual

```text
C_(i,k)-C_(i,j)C_(j,k)/||xi_j||_2^2.                        (2.9)
```

The fixed coefficient `theta` is chosen precisely to keep the output
palette fixed.  Uniform convergence makes its covariance equally strict.

---

## 3. Uniform `3s`-interval complexity

For `l in {i,j,k}` and `1<=a<=s`, the length-`N` role name used by row `l`
is measurable with respect to

```text
(sigma(phi_a))_[n_(a,l),n_(a,l)+N).                         (3.1)
```

Consequently the complete pair block in (0.5) is measurable with respect
to the join of exactly `3s` such role-name intervals.  Since
`sigma(phi_a)<=P`, stationarity and entropy subadditivity give, for every
triple and every `N`,

```text
H(W_[0,N))
 <=sum_(l in {i,j,k}) sum_(a=1)^s
      H(P_[n_(a,l),n_(a,l)+N))
 =3s H(P_[0,N)).                                           (3.2)
```

The system has zero entropy, hence

```text
h_P(N):=H(P_[0,N))=o(N).                                  (3.3)
```

The right side of (3.2) knows neither the row indices nor the diameter of
their physical centres.  Thus

```text
sup_(late triples) H(W_[0,N))/N
 <=3s h_P(N)/N ->0.                                       (3.4)
```

This remains valid in the mandatory order

```text
choose N and all finite accuracy requirements
 ->choose i<j<k late enough that the 3s centres are >3N apart
 ->read the N-anchor blocks.                               (3.5)
```

Disjointness is useful for below-gap mixing statements but is not needed
for the entropy upper bound itself.  Equation (3.2) uses only one-generator
interval entropy.  It invokes neither mixing of the `3s` role blocks nor a
moving-partition entropy theorem.

In particular,

```text
I(X_[0,N);Y_[0,N))<=H(W_[0,N))<=3s h_P(N)=o(N)             (3.6)
```

uniformly along every legal moving diagonal.

---

## 4. Exact temporal redundancy and the remaining all-arity gate

For a finite stationary process `Z`, define

```text
TC_N(Z)=sum_(t=0)^(N-1)H(Z_t)-H(Z_[0,N)).                    (4.1)
```

For the stationary pair process `W_t=(X_t,Y_t)`, expand the three block
entropies:

```text
I(X_[0,N);Y_[0,N))
 =sum_(t<N) I(X_t;Y_t)
  -TC_N(X)-TC_N(Y)+TC_N(W).                                (4.2)
```

Stationarity of the frozen triple turns the sum into `N I(X_0;Y_0)`.  With

```text
Omega_(i,j,k;N)=TC_N(X)+TC_N(Y)-TC_N(W),                    (4.3)
```

we obtain the exact identity

```text
I(X_[0,N);Y_[0,N))
 =N I(X_0;Y_0)-Omega_(i,j,k;N).                             (4.4)
```

Nonnegativity gives only

```text
Omega_(i,j,k;N)<=N I(X_0;Y_0).                              (4.5)
```

For each fixed triple, all three output processes are finite factors of a
zero-entropy system, so (3.6) forces

```text
Omega_(i,j,k;N)/N ->I(X_0;Y_0).                             (4.6)
```

Thus almost complete temporal screening is forced on every frozen triple.
The physical gaps of that triple are fixed, so the limit `N->infinity`
cannot be exchanged with the below-gap selection in (3.5).

The exact sufficient missing assertion at arity `s` is:

### `G_R914-fixed-reader-temporal-redundancy-deficit(s)`

> Under the finite-valued strict packet hypotheses (0.3), there are
> `c_s>0`, `N_q->infinity`, and ordered triples
> `i_q<j_q<k_q`, chosen after `N_q` so that all their `3s` physical centres
> are pairwise more than `3N_q` apart, for which
>
> ```text
> Omega_(i_q,j_q,k_q;N_q)
>  <=N_q I(X_(q,0);Y_(q,0))-c_s N_q.                        (4.7)
> ```

By (4.4), (4.7) says that the moving block mutual information is at least
`c_s N_q`.  This contradicts the uniform upper bound (3.6).  The assertion
(4.7) is not proved for any `s`; it is the all-arity form of the audited
R-907 temporal anti-screening gate, not a consequence of one-site mutual
information.

This reduction is useful but does not identify the gates at different
arities.  For `s>2`, every packet still contains all `s` fixed readers, and
the R-875 pure `2s`-cumulant wall prevents deletion of roles.  Proving the
case `s=2` alone would not prove (4.7) for `s>=3`.

---

## 5. All-arity constant-temporal parity firewall

Fix `s>=2`, `m>=3`, and `0<rho<1`.  Let

```text
S                                      be a fair sign,
B_1,...,B_m                            be iid signs with E B_l=rho,
A_(a,l), 1<=a<s, 1<=l<=m              be independent fair signs, (5.1)
```

all mutually independent.  Define the `s` physical roles in row `l` by

```text
Z_(a,l)=A_(a,l)                              (a<s),
Z_(s,l)=S B_l product_(a<s) A_(a,l),
H_l=product_(a=1)^s Z_(a,l)=S B_l.                      (5.2)
```

### 5.1 Exact controlled-face ledger

For one row,

```text
P(S=u,Z_(1,l)=z_1,...,Z_(s,l)=z_s)
 =2^(-(s+1))(1+rho u product_a z_a).                     (5.3)
```

Summing out any coordinate kills the only nonconstant character.  Hence
every proper marginal of the `s+1` variables in (5.3) is the fair product
law.

More globally, every selection of at most `s` variables from

```text
{S} union {Z_(a,l):1<=a<=s,1<=l<=m}                      (5.4)
```

is fair and independent.  Indeed, if every selected row is incomplete,
an omitted fair mask makes its selected roles uniform even conditional on
`S`.  If one complete row of `s` roles is selected, the cardinality bound
leaves no other variable, and its unconditional law is uniform because the
fair `S` masks its parity.  This is exactly the marginal size controlled by
mixing through order `s`; it makes no false claim about two complete rows,
which contain `2s` physical roles.

Rows are iid conditional on `S`.  Their packet signs satisfy

```text
E H_l=0,                 E|H_l|^2=1,
E[H_l|S]=rho S,          E[H_l H_q]=rho^2=:theta          (l!=q). (5.5)
```

Thus for distinct rows `1,2,3`,

```text
X=H_1,                    Y=H_3-theta H_2,
Cov(X,Y)=theta(1-theta)>0,
I(X;Y)=:gamma_(s,rho)>0.                                (5.6)
```

The law has the same pure `2s` top-cumulant obstruction recorded in R-875.

### 5.2 Constant words saturate the redundancy endpoint

For a horizon `N`, repeat every role sign constantly in time:

```text
Z_(a,l,t)=Z_(a,l),                 0<=t<N.                (5.7)
```

Then `X_t=X` and `Y_t=Y`, so

```text
I(X_[0,N);Y_[0,N))=gamma_(s,rho),                         (5.8)
```

while

```text
TC_N(X)=(N-1)H(X),
TC_N(Y)=(N-1)H(Y),
TC_N(W)=(N-1)H(X,Y),
Omega_N=(N-1)gamma_(s,rho).                               (5.9)
```

Thus (4.4) is saturated with only `O(1)` block mutual information despite
strict one-site dependence at all `N` anchors.

There is also a literal finite sign-field realization.  If the `3s`
physical intervals belonging to three rows are disjoint, assign on them

```text
V_(n_(a,l)+t)=Z_(a,l),          1<=a<=s, 1<=l<=3, 0<=t<N. (5.10)
```

Then the literal `s`-endpoint packet product equals `H_l` at every anchor,
and every collection of at most `s` role words is product.  Any parity
cycle in which each requested sign-field vertex occurs an even number of
times holds pointwise.  Nevertheless the block Schur information is (5.8).

The law (5.7)--(5.10) depends on the requested finite horizon.  Its constant
words are not mixing, and no consistent extension to all horizons as
separated powers of fixed readers of one stationary mixing zero-entropy
`T` is asserted.  It is therefore not a graph counterexample.  It proves
that controlled faces, finite entropy inequalities, literal finite packet
products, parity cycles, and the strict Schur covariance do not by
themselves imply (4.7).

---

## 6. One-gap-track superlacunary packing at every arity

Although an `s`-packet row has `s` centres, one invariant gap is enough for
the R-909 packing obstruction.  Choose the first two roles and put

```text
d_j=n_(2,j)-n_(1,j).                                      (6.1)
```

Full within-row separation gives `|d_j|->infinity`.  Pass to a subsequence
and choose one sign `sigma in {-1,1}` so that

```text
e_j=sigma d_j>0,                  e_(j+1)>3e_j.           (6.2)
```

All strict Gram, fixed-palette, and full-separation conclusions pass to
this subsequence.

### Lemma 6.1 (one-track finite dense-interval packing)

Let `U=union_(q=1)^K J_q`, where every integer interval `J_q` has diameter
at most `L`.  Consider row indices `j` with `e_j>L` for which an arbitrary
common translation `tau_j` places **all** `s` row centres in `U`:

```text
n_(a,j)+tau_j in U,                  1<=a<=s.             (6.3)
```

Then at most `K^2` distinct rows satisfy (6.3).

#### Proof

In particular the first two translated centres lie in `U`, and their
common translation cancels:

```text
d_j in U-U=union_(q,r)(J_r-J_q).                          (6.4)
```

Reflection by `sigma` is harmless because `U-U` is symmetric.  Each of the
at most `K^2` difference intervals in (6.4) has diameter at most `2L`.
For two successive eligible tail gaps,

```text
e_(j+1)-e_j>2e_j>2L.                                    (6.5)
```

Thus a difference interval contains at most one `e_j`, proving the bound.
`square`

### Corollary 6.2 (fresh rows versus fixed interval compression)

Fix `K,C`.  Suppose that at horizon `N` every physical role evaluation in
a family of moving Schur triples lies in a union of `K` intervals of
diameter at most `CN`, and take the rows late enough that `e_j>CN`.  Lemma
6.1 leaves at most `K^2` row indices and hence at most `K^6` ordered row
triples, independently of `s`.  Moreover the entire family is measurable
with respect to the fixed `P`-names on those `K` intervals, so

```text
H(all role evaluations)<=K H(P_[0,CN+1))=o(N).           (6.6)
```

For any one fixed triple, if its chosen common anchor translations are
pairwise at distance at least `r_N`, one selected endpoint must occupy
`r_N`-separated points of `U`.  There are at most

```text
K(1+CN/r_N)                                              (6.7)
```

such anchors.  Across all possible triples the count is at most

```text
K^7(1+CN/r_N)=o(N)              when r_N->infinity.      (6.8)
```

Thus a positive density of fresh, mutually separated instances cannot be
obtained while all roles remain compressed into a fixed number of dense
intervals.  The conclusion does not control a growing number of intervals
and does not prove (4.7).  It closes only that proposed packing strategy.

---

## 7. Dependency, arity, and quantifier audit

The all-arity extension uses the audited R-871/R-875 reduction only at
these points:

```text
K_top!=0 and pure-tensor density
 ->legal finite-valued pure tensor;                         PROVED HERE

mixing through order s on one row
 ->packet mean zero and same-row norm one;                  AUDITED INPUT

weak graph convergence plus recursive thinning
 ->uniform strict tail Gram;                                AUDITED INPUT

all-arity norm-one exclusion
 ->theta<1 for the re-exposed pure tensor;                  AUDITED INPUT

fixed finite palette plus scalar zero entropy
 ->uniform 3s-interval o(N) block complexity;               PROVED HERE

strict tail Gram
 ->uniform conjugated covariance and one-site MI gamma_s;   PROVED HERE

entropy expansion
 ->exact TC redundancy identity;                            PROVED HERE

order-s lower faces / finite entropy laws
 ->linear temporal redundancy deficit;                     NO ARROW

one superlacunary row-gap track
 ->K^2 dense-interval row packing;                          PROVED HERE

G_R914-fixed-reader-temporal-redundancy-deficit(s);         OPEN
strict graph gate G_s;                                      OPEN
least-failed-order induction step;                          OPEN
universal multiple mixing;                                  OPEN
same-one-T graph counterexample;                            NONE.
```

The conjugation check is explicit in (2.3).  Crossed Gram entries still
contain `2s` physical readers and are never evaluated using unproved
`2s`-fold mixing.  The block entropy bound counts `3s` fixed-partition
intervals but makes no `3s`-fold independence claim.  The parity firewall
asserts productness only for the controlled order-`s` faces.  Finally, all
limits are for one fixed finite `s`; neither `gamma_s` nor the entropy
threshold is uniform as `s->infinity`.

R-914 therefore removes the moving-palette and moving-partition defects at
every least failed finite order.  What survives, separately at every
arity, is the same global question: can the literal fully separated powers
of fixed centered readers of one mixing zero-entropy generator screen
their synchronous Schur dependence at essentially every temporal anchor?
Nothing here answers that question.
