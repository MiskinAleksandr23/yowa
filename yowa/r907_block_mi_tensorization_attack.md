# R-907: the strict one-site Schur information can be completely absorbed by temporal redundancy

## 0. Verdict

**AN EXACT TOTAL-CORRELATION IDENTITY ISOLATES THE MISSING INEQUALITY /
EVERY FROZEN STRICT TRIPLE HAS BLOCK MUTUAL INFORMATION TENDING TO INFINITY,
BUT ITS RATE IS ZERO / NO UNIFORM MOVING-TRIPLE RATE FOLLOWS / CHAIN RULE,
PAST PREDICTION, CONDITIONAL TELESCOPING, SHEARER, BELOW-GAP PAIRWISE MIXING
AND SCALAR CYCLES DO NOT SUPPLY THE DEFICIT / AN EXACT MIXING ZERO-ENTROPY
SCALAR STRICT-GRAM FIREWALL SATURATES THE REDUNDANCY BOUND / THE FIREWALL'S
REPLICA INDEX IS NOT A POWER OF THE SCALAR GENERATOR / BLOCK-MI RELEASE AND
TRIPLE MIXING REMAIN OPEN.**

Work in the finite-valued strict `s=2` branch exposed in R-904.  Thus `T`
is an invertible mixing zero-entropy scalar `Z` action, `phi,psi` are fixed
centered finite-valued readers, and

```text
xi_l=d^(-1)(U^(a_l)phi)(U^(b_l)psi),
xi_l ->eta weakly,
||xi_l||_2^2 ->1,
<xi_l,xi_m> ->theta=||eta||_2^2 in (0,1).               (0.1)
```

For a late ordered triple `i<j<k`, put

```text
X_t=U^t xi_i,
Y_t=U^t(xi_k-theta xi_j),
W_t=(X_t,Y_t).                                           (0.2)
```

R-904 proves, uniformly over every fixed or moving triple,

```text
I(X_0;Y_0)>=gamma>0,
H(W_[0,N))<=6 H(P_[0,N))=o(N),                          (0.3)
```

where `P=sigma(phi) join sigma(psi)` is one fixed finite partition.  The
second bound remains legal when `N` is chosen first and the six physical
centres are subsequently chosen more than `3N` apart.

The new exact identity is

```text
I(X_[0,N);Y_[0,N))
 =sum_(t<N) I(X_t;Y_t)
  -TC_N(X)-TC_N(Y)+TC_N(W),                              (0.4)
```

where

```text
TC_N(Z)=sum_(t<N) H(Z_t)-H(Z_[0,N))                     (0.5)
```

is temporal total correlation.  For a stationary frozen triple, define

```text
Omega_N=TC_N(X)+TC_N(Y)-TC_N(W).                         (0.6)
```

Then (0.4) becomes

```text
I(X_[0,N);Y_[0,N))=N I(X_0;Y_0)-Omega_N.                (0.7)
```

Consequently the exact missing chronological assertion is not ordinary
MI tensorization.  It is an **anti-screening bound** which prevents the
overlap of the temporal redundancies of `X` and `Y` from absorbing all of
their synchronous information.  A sufficient form is

### `G_R907-fixed-reader-temporal-redundancy-deficit`

> Under (0.1), there are `c>0`, `N_r->infinity`, and late triples
> `i_r<j_r<k_r`, selected after `N_r` so that their six physical
> `P`-intervals are pairwise more than `3N_r` apart, for which
>
> ```text
> Omega_(r,N_r)
> <=N_r I(X_(r,0);Y_(r,0))-cN_r.                        (0.8)
> ```

By (0.7), this is exactly the R-904 linear block-MI gate.  By (0.3), it
contradicts zero entropy.  It is not proved.

There is one modest positive result.  For each **fixed** late triple,

```text
I(X_[0,N);Y_[0,N)) ->infinity,                           (0.9)
```

because the joint process and the product of its two mixing marginals are
distinct ergodic processes.  But (0.3) simultaneously gives

```text
I(X_[0,N);Y_[0,N))=o(N).                                (0.10)
```

No uniform rate in (0.9) is available when the triple moves with `N`.
The below-gap requirement forbids first freezing a triple and then taking
`N` past its fixed physical gaps.  This is the exact quantifier obstruction.

Finally, an exact scalar firewall shows that no argument using only
stationarity, mixing, zero entropy, a strict weak Gram tail, the Schur
covariance and a common finite alphabet can prove (0.8).  On a countable
Cartesian product of any mixing zero-entropy scalar system, construct

```text
zeta_l=A B_l,              E B_l=rho,
zeta_l ->rho A weakly,
<zeta_l,zeta_m>=rho^2=theta,
Cov(zeta_i,zeta_k-theta zeta_j)=theta(1-theta).          (0.11)
```

All translated vector processes are factors of the same mixing
zero-entropy scalar generator.  Nevertheless, conditional on the root
block `A_[0,N)`, the two Schur sides are independent, and hence

```text
I((zeta_i)_[0,N);
  (zeta_k-theta zeta_j)_[0,N))
 <=H(A_[0,N))=o(N)                                      (0.12)
```

uniformly in distinct `i,j,k`.  Thus (0.7) is asymptotically saturated by
the redundancy overlap.

The construction is not a counterexample: `l` labels independent product
coordinates (equivalently, commuting replicas), not scalar times, and
`zeta_l` is not asserted to equal
`(U^(a_l)phi)(U^(b_l)psi)` for two fixed readers.  What remains unexploited
is exactly that literal fixed-reader, fully separated, one-orbit origin.

---

## 1. Exact quantifiers and the already proved upper bound

Let

```text
A_l={a_l,b_l}.                                           (1.1)
```

Full physical separation means that, after thinning, every difference
between distinct entries of the tail family `(A_l)` escapes in absolute
value.  For the entropy diagonal the legal order is

```text
choose N and an accuracy catalogue;
then choose i<j<k late enough that
 min{|c-c'|:c!=c', c,c' in A_i union A_j union A_k}>3N;
then read the N-anchor blocks.                            (1.2)
```

The output alphabets of `X_t` and `Y_t` are fixed because `phi,psi` and
the scalar `theta` are fixed.  Each `W_[0,N)` is measurable with respect
to the six translated `P`-name intervals at the centres in (1.2), so

```text
H(W_[0,N))<=6h_P(N),
h_P(N):=H(P_[0,N))=o(N).                                (1.3)
```

The estimate is uniform in the positions of those intervals.  In
particular, for every legal moving diagonal,

```text
gamma
 <=I(X_0;Y_0)
 <=I(X_[0,N);Y_[0,N))
 <=H(W_[0,N))
 <=6h_P(N)=o(N).                                        (1.4)
```

The first block lower bound is just data processing under projection to
time zero.  It is constant, not linear.

There are two forbidden quantifier exchanges.

1. Freeze `i,j,k` and send `N->infinity`.  This proves a zero information
   rate, but eventually the fixed physical gaps are smaller than `3N`.
   It cannot be inserted into the moving below-gap selection.

2. For each `N`, choose a new far triple and invoke convergence for the
   corresponding frozen process.  The prediction and ergodic thresholds
   depend on that new process.  Qualitative mixing gives no uniform bound
   for this moving family.

Thus neither the fixed-process entropy limit nor the fixed-process ergodic
limit supplies a legal moving lower rate.

---

## 2. The temporal-total-correlation identity

For a finite vector `Z^N=(Z_0,...,Z_(N-1))`, set

```text
TC_N(Z)=D(Law(Z^N) || product_(t<N) Law(Z_t))
       =sum_(t<N)H(Z_t)-H(Z^N).                          (2.1)
```

Apply this to `X`, `Y`, and `W=(X,Y)`.  Expanding entropies gives

```text
I(X^N;Y^N)
 =H(X^N)+H(Y^N)-H(W^N)
 =sum_t[H(X_t)+H(Y_t)-H(W_t)]
   -TC_N(X)-TC_N(Y)+TC_N(W),                            (2.2)
```

which is (0.4).  Stationarity gives (0.7).

Coordinatewise data processing shows

```text
TC_N(W)>=max(TC_N(X),TC_N(Y)).                           (2.3)
```

This yields only

```text
Omega_N<=min(TC_N(X),TC_N(Y)).                           (2.4)
```

and nonnegativity of block MI yields

```text
Omega_N<=N I(X_0;Y_0).                                  (2.5)
```

The desired conclusion needs a **linear deficit** from the sharp upper
bound (2.5).  Shannon inequalities do not give one.

The simplest saturation model already lives on a mixing zero-entropy
scalar system.  For any nonconstant finite observable `C`, take

```text
X_t=Y_t=C(T^t x).                                       (2.6)
```

Then

```text
I(X_0;Y_0)=H(C),
I(X^N;Y^N)=H(C_[0,N))=o(N),
Omega_N=N H(C)-H(C_[0,N))=N I(X_0;Y_0)-o(N).            (2.7)
```

This model has neither the Schur law nor separated packet provenance.  It
proves the exact information-theoretic point: temporal redundancy may
screen essentially every repeated copy of a positive one-site MI.

---

## 3. Chain rule and conditional-MI telescoping

Let `W_<t=(X_[0,t),Y_[0,t))`.  Chain rule in the order of the `Y` block
gives

```text
I(X^N;Y^N)
 =sum_(t<N) I(X^N;Y_t |Y_<t)
 >=sum_(t<N) I(X_t;Y_t |W_<t).                          (3.1)
```

Indeed, split `X^N` into `X_<t` and `X_[t,N)`, then project the latter to
`X_t`.  Thus the positive-density conditional innovation proposed in
R-904 is sufficient.

It does not follow from unconditional one-site MI.  The exact screening
identity at each time is

```text
I(X_t;Y_t)-I(X_t;Y_t|W_<t)
 =I(X_t;W_<t)-I(X_t;W_<t|Y_t).                          (3.2)
```

The right side is interaction information and has no fixed sign before
the subtraction.  Summing (3.2) does not telescope to a boundary term
with a useful sign.  In the common-process example (2.6),

```text
I(X_t;Y_t|W_<t)=H(C_t|C_<t),                            (3.3)
```

whose average tends to zero even though the unconditional term is
`H(C)>0` at every time.

R-904's uniform entropy estimate actually quantifies the screening for the
hypothetical strict packet tail:

```text
sum_(t<N) I(X_t;Y_t|W_<t)
 <=sum_(t<N) H(W_t|W_<t)
 =H(W^N)
 <=6h_P(N)=o(N).                                        (3.4)
```

For each fixed `epsilon>0`, the fraction of anchors at which

```text
I(X_t;Y_t|W_<t)>=epsilon                                (3.5)
```

is at most `6h_P(N)/(epsilon N)` and tends to zero,
uniformly over moving triples.  Therefore any successful chronology lemma
must directly contradict this near-complete temporal screening; chain rule
alone records it rather than prevents it.

---

## 4. Pinsker past and martingale prediction point the other way

For a fixed finite-alphabet stationary process `W` which is a factor of a
zero-entropy transformation,

```text
h(W)=H(W_0 | sigma(W_(-1),W_(-2),...))=0.               (4.1)
```

Thus `W_0` is measurable with respect to its full temporal past.  If

```text
F_L=sigma(W_(-1),...,W_(-L)),                            (4.2)
```

the martingale predictors satisfy

```text
E[1_{W_0=w}|F_L] ->1_{W_0=w} in L1                     (4.3)
```

for every symbol `w`.  Equivalently,

```text
H(W_0|F_L) downarrow 0.                                 (4.4)
```

There is no uniform prediction radius over the moving partitions
`W=W_(i,j,k)`.  A proposed radius `L(epsilon)` independent of the triple
would be a genuinely new fixed-reader theorem, not a consequence of zero
entropy.

For the present moving family, (1.3) is stronger than separate pointwise
prediction: it makes the average within-block prediction cost uniformly
`o(1)`.  Hence Pinsker localization cannot itself create the desired
innovations.  It explains how their unconditional dependence can be
stored in a common deterministic past.

---

## 5. Every frozen triple is distinguishable, but without a rate

Fix one late triple with nonzero covariance.  Let `Q` be the stationary
law of the joint process `(X,Y)`, and let

```text
R=Law(X) tensor Law(Y)                                  (5.1)
```

be the stationary independent product of its marginals.  Both `Q` and `R`
are mixing and hence ergodic: `Q` is a factor of the mixing system `T`, and
`R` is a product of two mixing factors.

Choose the bounded one-site score

```text
f(x,y)=Re[conjugate(x-E X_0)(y-E Y_0)].                  (5.2)
```

Its `Q`-mean is the nonzero covariance, whereas its `R`-mean is zero.  The
ergodic theorem supplies threshold events `E_N`, measurable from the first
`N` paired symbols, such that

```text
Q_N(E_N)->1,
R_N(E_N)->0.                                             (5.3)
```

Data processing for relative entropy gives

```text
I(X^N;Y^N)=D(Q_N||R_N)
 >=d_bin(Q_N(E_N)||R_N(E_N))->infinity.                 (5.4)
```

Indeed, if `q_N=Q_N(E_N)->1` and `r_N=R_N(E_N)->0`, then the first term
`q_N log(q_N/r_N)` in the binary divergence tends to infinity, while the
second term is bounded below.  Also `D(Q_N||R_N)` is nondecreasing in `N`
by data processing under deletion of the last coordinate.  Thus (5.4) is
a genuine full-sequence divergence, not merely an unbounded subsequence.

This proves (0.9).  It is the full conclusion obtainable from qualitative
ergodicity of a frozen pair.  There is no speed in Birkhoff's theorem, and
mixing transformations can have arbitrarily slow correlation and
prediction rates.  Moreover, for every fixed triple zero entropy gives

```text
N^(-1)D(Q_N||R_N)
 =N^(-1)[H(X^N)+H(Y^N)-H(W^N)] ->0.                    (5.5)
```

The divergence threshold in (5.4) depends on the triple.  Once that triple
is frozen, its physical gaps are fixed; sending `N` beyond the threshold
may violate the below-gap condition.  Choosing a later triple to obtain
larger gaps changes `Q`, `R`, and the threshold.  Therefore (5.4) cannot be
diagonalized into (0.8) without a new uniform chronological estimate.

---

## 6. What below-gap mixing actually gives

Fix `N` first.  The partition `P_[0,N)` has finitely many atoms.  Ordinary
twofold mixing therefore implies that for two physical centres `c,c'`,

```text
Law(P_[c,c+N),P_[c',c'+N))
 ->Law(P_[0,N)) tensor Law(P_[0,N))                     (6.1)
```

in total variation as `|c-c'|->infinity`.  Since there are only fifteen
pairs among six centres, the triple in (1.2) can legally be chosen so that
every pair of physical role blocks is as close to product as desired.

This is only pairwise block independence.  It gives no lower bound on the
entropy or information of the six-way law.  The finite algebraic model is
sharp.  Let `C_N` be a binary vector space of dimension `d_N=o(N)` whose
projection to every coordinate is nonzero; the repetition code already
has `d_N=1`.  Choose five independent uniform codewords

```text
R_1,...,R_5 in C_N,
R_6=R_1+...+R_5.                                        (6.2)
```

Every proper five-block face is product-uniform, while at every one of the
`N` coordinates

```text
R_1(t)+...+R_6(t)=0.                                    (6.3)
```

Nevertheless

```text
H(R_1,...,R_6)=5d_N=o(N).                               (6.4)
```

Thus even exact proper-face independence of the entire role blocks and a
top constraint repeated at every anchor are compatible with sublinear
total entropy.  This is a finite-block information firewall, not a
stationary graph joining.  It proves that Shearer or submodularity cannot
turn (6.1) and synchronous top dependence into a linear lower bound.

Shearer's inequality is in the wrong direction for the desired release:
it controls a global entropy by an average of covering marginals.  Here
all relevant block marginal entropies are themselves `o(N)`, and the code
model saturates the possibility that the same `d_N` hidden bits support
all `N` synchronous constraints.

---

## 7. Translated scalar cycles do not provide a signed information bound

Write the literal packet edge as in R-904,

```text
P_q(t)=phi(T^t x)psi(T^(t+q)x).                          (7.1)
```

Endpoint alignment changes the correlation configuration.  For example,
aligning the `phi` endpoints of lengths `p,q` produces

```text
P_p(t)P_q(t)
 =phi(T^t x)^2 psi(T^(t+p)x)psi(T^(t+q)x).              (7.2)
```

The strict Gram lower bound concerns two original selected rows at the
same anchor.  It supplies no lower bound for (7.2), whose palette includes
`phi^2` and whose time tuple is different.  Decomposing `phi^2` into its
mean and centred part merely exposes another possible triple correlation.

The rectangle identity

```text
P_p(t)P_p(t+q)P_q(t)P_q(t+p)
 =phi(T^t x)^2 psi(T^(t+p+q)x)^2
  [phi psi](T^(t+p)x)[phi psi](T^(t+q)x)                (7.3)
```

is exact but unsigned.  Entropy submodularity and data processing can use
it only to give upper bounds unless a new correlation lower bound is known
for the right side.

There is a literal scalar cycle firewall to any argument based on the
identity alone.  On any mixing zero-entropy scalar system take a finite
sign observable `C` and the coboundary edges

```text
E_q(t)=C(T^t x)C(T^(t+q)x).                              (7.4)
```

All sign rectangle cycles equal one pointwise, for every `p,q,t`, while

```text
H((E_q)_[0,N))<=2H(C_[0,N))=o(N)                        (7.5)
```

uniformly in `q`.  Hence exact bounded-degree cycle consistency is fully
compatible with zero temporal innovation.  This model does not have the
strict Gram tail (0.1), so it is not a counterexample; it shows that a
successful cycle proof must transfer the strict selected-row lower bound
to a new cycle configuration.  No such reversible transfer has been
derived.

Superlacunary row centres create a further combinatorial obstruction:
boundedly many sums and differences of the chosen endpoints remain sparse.
A bounded-degree cycle family therefore need not cover a positive density
of anchors or physical times with bounded multiplicity.  Neither Shearer
nor a bounded-reuse entropy argument starts without an additional
positive-density transfer theorem.

### 7.1 Varying the triple at every anchor loses the interval bound

One might try to avoid prediction for a frozen process by choosing a new
strict triple `(i_t,j_t,k_t)` at every anchor `t`.  Its raw physical reader
catalogue is

```text
C_N=union_(t<N) {
 a_(i_t)+t,b_(i_t)+t,
 a_(j_t)+t,b_(j_t)+t,
 a_(k_t)+t,b_(k_t)+t}.                                  (7.6)
```

For one fixed triple, `C_N` is covered by six intervals of length `N`,
which is exactly why (1.3) holds.  For `N` unrelated triples, (7.6) may be
a union of `6N` sparse points or short intervals.  Zero entropy gives no
sublinear bound on such a moving sparse name: qualitative mixing can make
an arbitrarily long finite sparse catalogue nearly product.

Therefore a varying-triple attack must prove both of the following at
once:

```text
many Schur instances retain a conditional information lower bound;
their physical reader catalogue has O(1) dense-interval cover or
some other uniformly o(N) entropy certificate.                           (7.7)
```

Endpoint reuse does not supply (7.7) formally.  Put

```text
d_l=b_l-a_l.                                             (7.8)
```

At one legal below-gap block the six length-`N` reader intervals are
pairwise disjoint, so their raw incidence graph is a matching.  Creating
an endpoint intersection requires translating an anchor by a difference
of two centres, whose absolute value is greater than `3N`; that translated
instance lies outside the dense anchor block on which (1.3) is charged.

A common anchor translation preserves `d_l`.  Aligning both endpoints of
rows `l,m` therefore requires `d_l=d_m`.  The legal thinning used in the
R-898 projection argument may make the escaping gaps distinct and
superlacunary.  Aligning only one endpoint leaves the other endpoints
separated by `d_l-d_m`; after the same thinning every fixed nonzero
difference has only finitely many representing pairs.  Hence no
bounded-degree endpoint/cycle scheme is forced to give a positive-density
family with bounded reader reuse.

This is not an impossibility theorem for an unbounded adaptive construction.
It identifies its additional burden: a successful varying-triple proof
needs a new positive-density alignment/entropy-compression lemma which is
not implied by scalar order, full separation or the existing strict Gram.

---

## 8. Exact mixing zero-entropy scalar strict-Gram firewall

This section constructs (0.11)--(0.12) rigorously.

Let `(Z,nu,S)` be any nontrivial atomless invertible mixing zero-entropy
system.  On the countable product

```text
Omega=Z^{ {0,1,2,...} },
T=product_(r>=0) S,                                     (8.1)
```

the scalar transformation `T` is mixing.  This is immediate first for
cylinder events and then for all measurable events by approximation.  It
also has zero entropy: every finite partition is entropy-metric
approximable by a finite-coordinate cylinder partition, and every finite
product of copies of `S` has entropy zero.

Choose a fair sign `A` on coordinate zero and, on every coordinate
`l>=1`, the same biased-sign observable `B_l`, with

```text
E A=0,
E B_l=rho,                    0<rho<1.                  (8.2)
```

The coordinate processes `(B_l(T^t))_(t in Z)` are independent copies as
`l` varies and are independent of the root process `A(T^t)`.

Define at time zero

```text
zeta_l=A B_l.                                             (8.3)
```

Then `E zeta_l=0`, `||zeta_l||_2=1`, and for `l!=m`,

```text
<zeta_l,zeta_m>=E(B_l B_m)=rho^2=:theta in (0,1).        (8.4)
```

Moreover

```text
zeta_l-rho A=A(B_l-rho).                                 (8.5)
```

The vectors on the right are mutually orthogonal with a common bounded
norm, hence converge weakly to zero.  Therefore

```text
zeta_l ->eta=rho A weakly,
||eta||_2^2=theta.                                       (8.6)
```

For distinct `i,j,k`, put

```text
X=zeta_i,
Y=zeta_k-theta zeta_j=A(B_k-theta B_j).                 (8.7)
```

An exact calculation gives

```text
Cov(X,Y)
 =E[B_i(B_k-theta B_j)]
 =rho^2(1-theta)
 =theta(1-theta)>0.                                     (8.8)
```

Both alphabets are fixed independently of the indices, so (8.8) gives one
fixed positive one-site MI lower bound.

For a block of length `N`, write `A^N,B_l^N` for the corresponding root
and coordinate process names.  Conditional on `A^N`,

```text
X^N is a function of (A^N,B_i^N),
Y^N is a function of (A^N,B_j^N,B_k^N),                 (8.9)
```

and the three `B` blocks are independent.  Hence

```text
X^N independent Y^N given A^N.                          (8.10)
```

Data processing through the common root yields

```text
I(X^N;Y^N)<=H(A^N)=o(N),                                (8.11)
```

uniformly for every distinct triple.  Also

```text
H(X^N,Y^N)
 <=H(A^N)+H(B_i^N)+H(B_j^N)+H(B_k^N)=o(N),              (8.12)
```

with one uniform entropy profile because all coordinate processes are
identically distributed.

If the product-face form is desired, add an independent fair coordinate
process `V_l` for each row and set

```text
R_l=V_l,
S_l=A B_l V_l,
R_l S_l=zeta_l.                                         (8.13)
```

At one site every pair among the root and distinct remote cells is product,
and conditional on the entire root process the row processes are iid.
This does not change (8.3)--(8.12).

The construction matches all of the following:

```text
one scalar mixing zero-entropy anchor action;             YES
fixed finite packet and Schur alphabets;                  YES
weak limit eta, norm-one rows and strict tail Gram;       YES
exact Schur covariance theta(1-theta);                    YES
uniform o(N) block complexity and full screening;         YES
relative-iid replicas over a root process;                YES
row label l equals a scalar T-time;                       NO
zeta_l=(U^(a_l)phi)(U^(b_l)psi) for fixed phi,psi;        NO
```

It is therefore a scalar stationary firewall, not a graph-origin
counterexample.  It proves that the missing inequality must use the final
two `NO` inputs, not merely the laws of the stationary Schur processes.

### 8.1 A near-literal common-endpoint boundary

The complementary R-908 attack gives an even closer diagnostic.  On any
mixing zero-entropy scalar system choose fixed signs

```text
E S=0,                 E B=rho in (0,1),
zeta_l=S U^(c_l)B,     |c_l-c_m|->infinity.              (8.14)
```

Then

```text
zeta_l ->rho S weakly,
||zeta_l||_2=1,
<zeta_l,zeta_m> ->rho^2,
Cov(zeta_i,zeta_k-rho^2 zeta_j) ->rho^2(1-rho^2).        (8.15)
```

This uses two fixed readers and literal scalar powers, obeys every edge
cycle identity, and its moving Schur block reads only one common `S`
interval and three translated `B` intervals.  Hence its entropy is bounded
by `4H((sigma(S) join sigma(B))_[0,N))=o(N)` uniformly in the row indices.

It fails exactly two hypotheses of (0.1): `B` is not centered, and all
first endpoints coincide instead of being fully separated.  Centering `B`
replaces it by `B-rho` and kills the weak limit and strict Gram.  Moving the
`S` endpoints apart removes the common root unless one already has the
unknown higher-order graph correlation.  Thus neither centeredness nor
full physical separation is cosmetic in a prospective anti-screening
proof.

---

## 9. Exact surviving lemma and dependency status

The direct entropy route now has the following ledger:

```text
finite-valued fixed-reader strict packet tail;                         PROVED R-904
uniform one-site Schur MI gamma;                                      PROVED R-904
uniform six-interval moving block complexity o(N);                    PROVED R-904
fixed-triple block MI diverges with no rate;                           PROVED R-907
one-site MI ->linear block MI by Shannon/chain/Shearer;                NO ARROW
below-gap pairwise role-block mixing ->linear top information;        NO ARROW
zero entropy/Pinsker past ->positive temporal innovations;             OPPOSITE
bounded scalar cycles ->positive-density anti-screening;              NO ARROW
literal fixed-reader scalar chronology ->redundancy deficit (0.8);    OPEN
redundancy deficit +R-904 upper bound ->closure of strict G_2;         CONDITIONAL
```

The minimal missing statement is (0.8), equivalently the R-904 linear
block-MI gate.  A stronger but more causal sufficient statement is

```text
liminf_r N_r^(-1) sum_(t<N_r)
 I(X_(r,t);Y_(r,t)|W_(r,[0,t)))>0.                     (9.1)
```

The strict firewall shows that neither statement follows from scalar
stationarity, mixing, zero entropy, fixed alphabets, strict Gram data or
relative-iid channel structure.  Section 7 shows that scalar cycle
identities alone also do not release it.  What remains is a new theorem
which couples the strict correlation lower bound to the literal placement
of two fixed readers at fully separated powers of the same `T`.

R-907 proves neither (0.8), the strict gate `G_2`, triple mixing, any
higher-order gate, nor the universal Rokhlin multiple-mixing implication.
