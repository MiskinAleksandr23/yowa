# R-687 — Replica-index partitions, polarization, and diagonal signal localization

## 0. Verdict

Assume that `r>=3` is the least failed mixing order and freeze an arbitrary
signed, pairwise-separated bad row.  After that row is frozen, twofold
mixing really does permit any prescribed finite number of approximately iid
common translates of its whole finite name.  All errors and all forbidden
physical-address differences can be chosen after the row is frozen; no
mixing rate or higher-order mixing is used.

The replica-index algebra can then be solved exactly.  If `P` is the
limiting `r`-role row law and `Q` is the product of its one-role marginals,
minimality gives

```text
P_S=Q_S                         for every proper S subset [r].       (0.1)
```

For `K` iid copies, a rolewise recombination is indexed by a map
`alpha:[r]->[K]`.  Its expectation factors over the fibers of `alpha`.
Consequently

```text
E_(P^K) product_i f_i(X_i^(alpha(i)))
 - E_(Q^K) product_i f_i(X_i^(alpha(i)))
 = 0                            unless alpha is constant.           (0.2)
```

For centered bounded readers, the finite-row error in every nonconstant
term is at most the square of the largest proper correlation error.  Thus
the full defect is supported exactly on the `K` aligned diagonals among the
`K^r` index assignments.

This yields a sharp partition-lattice theorem.  V-statistics contain the
top defect with dilution `K^(1-b)` at a partition with `b` blocks;
collision-free U-statistics contain no top defect.  Exact Möbius inversion,
joint-cumulant estimators, signed/Hadamard polarization, and randomized
rolewise recombination merely isolate, dilute, or reweight the same aligned
diagonal.  On the ambient sign cube, a contractive Rademacher projection
onto that diagonal proves that no uniformly sign-cube-bounded multilinear
coefficient scheme can amplify it beyond the norm already carried by the
full-row terms.  For nonuniform two-point alphabets the artificial sign
flips need not preserve the physical alphabet, so this contractivity
statement is not silently transferred to the physical `L^infinity` norm.

There is also a nonlinear, adaptive form.  Under (0.1), every randomized
transcript which omits at least one role in every replica has exactly the
same law under `P^K` and `Q^K`.  If the probability of ever completing a
replica is `c`, its output laws have total variation at most `c`.  Hence a
bounded proper-stop detector cannot be hidden inside a polarization
identity.

Most importantly, equality of replica indices is not equality of scalar
time addresses.  Every signal-carrying constant `alpha` has the original
row shape and optimally recentered radius

```text
R+ceil((max_i t_i-min_i t_i)/2),                              (0.3)
```

which diverges along a separated row.  A nonconstant assignment can create
a physical collision only by prescribing a row-dependent difference of
replica shifts, precisely where qualitative mixing gives no estimate for
the moving whole-row name.

Thus the strongest rigorous conclusion of this branch is **diagonal signal
localization** for every finite replica-index polarization, including
adaptive ones.  It does not produce a fixed proper-role correlation.  The
unsupported step remains

```text
moving aligned full-row diagonal
       ==> bounded fixed proper-role reader with nonzero correlation. (0.4)
```

No such step is asserted here, and no proof of unrestricted multiple
mixing is claimed.

## 1. Least failed order and the finite pure-top limit

Suppose, toward a minimal-order contradiction, that `r>=3` is least such
that mixing of order `r` fails.  There are fixed measurable sets
`A_1,...,A_r`, signed times

```text
t_m=(t_(1,m),...,t_(r,m)),
g_m=min_(i!=j)|t_(i,m)-t_(j,m)| -> infinity,                 (1.1)
```

and, after an ordinary subsequence, a fixed sign and `delta>0` for which
the rectangle defect has that sign and modulus at least `delta`.  Put

```text
f_i=1_(A_i)-mu(A_i),             |f_i|<=1,
c_(B,m)=int product_(i in B) f_i o T^(t_(i,m)) dmu.          (1.2)
```

Expanding the rectangle into centered terms and using minimality of `r`
gives

```text
c_(B,m)->0            for every nonempty proper B subset [r],
limsup_m |c_([r],m)|>0.                                      (1.3)
```

This step uses arbitrary signed pairwise-separated subtuples, not merely
times tending to `+infinity` or arithmetic progressions.

Let `P_m` be the finite law of

```text
X_(i,m)=f_i o T^(t_(i,m)),               i in [r].            (1.4)
```

After a further subsequence, the laws on the fixed finite alphabet
converge to `P`.  Let `Q` be the product of the fixed one-coordinate laws.
Every proper marginal of `P_m` tends to the corresponding marginal of
`Q`, by lower-order mixing; hence (0.1) holds.  Moreover

```text
rho=E_P product_i X_i
```

has the nonzero signed defect inherited from (1.3).  This compactness is
used only to expose exact finite algebra.  All constructions below are
also quantified directly at `P_m`, so no ultrafilter or subsequential
convergence is substituted for the required ordinary limit.

For a general finite name alphabet, (0.1) says that `P-Q` is a pure
top-order interaction.  If `Q` gives positive mass to its support and
`h=dP/dQ-1`, then

```text
E_Q(h | X_S)=0                    for every proper S subset [r]. (1.5)
```

This is an identity, not an assumption that pairwise independence implies
joint independence.

## 2. Legal finite replica extraction

### Theorem 2.1 (row first, shifts second)

Let `T` be twofold mixing, `mathcal P` a finite measurable partition, and
fix finite `K`, `eta>0`, a spacing floor `L`, and a finite forbidden set
`D subset Z`.  There are

```text
q_1=0,q_2,...,q_K                                             (2.1)
```

such that

```text
|q_a-q_b|>L,       q_a-q_b notin D       (a!=b),
d_TV(Law((mathcal P o T^(q_a))_(a<=K)), Law(mathcal P)^K)<eta. (2.2)
```

The shifts may all be selected successively toward `+infinity`.  This is
valid even when the original row contains negative times.

#### Proof

Having selected `q_1,...,q_(k-1)`, let `mathcal C` be the finite algebra
generated by the corresponding translates of `mathcal P`.  For each atom
`C` of `mathcal C` and atom `A` of `mathcal P`, twofold mixing gives

```text
mu(C intersect T^(-q)A)-mu(C)mu(A) ->0       as q->+infinity. (2.3)
```

There are finitely many pairs and finitely many forbidden choices of `q`.
Choose `q_k` beyond their thresholds, with the sum of the new finite-table
errors below a preassigned stage budget.  Summing stage budgets below
`eta` and inducting proves (2.2).  Only two sets are mixed in (2.3).
`square`

For row `m`, first freeze `m`, then take `mathcal P_m` to be the finite
partition generated by its whole finite role-name packet, and only then
apply Theorem 2.1.  If `H` is a statistic of the `K` packets with
`||H||_infty<=M`, (2.2) gives

```text
|E_actual H-E_(P_m^K)H| <= 2M eta.                           (2.4)
```

The convention is `d_TV=sup_A|P(A)-Q(A)|`.

The legal triangular order for a coefficient scheme of total scale `W_j`
is:

1. choose finite `K_j`, all coefficients, and the desired final error;
2. choose `m_j` so every proper correlation error is small enough compared
   with that already fixed finite scale;
3. freeze `P_(m_j)`;
4. choose the `q_(j,a)` with `eta_j` small enough compared with the same
   scale.

Qualitative convergence permits both choices.  What is illegal is choosing
the shifts for one row, replacing that row by a later one, and retaining
the old mixing estimate.

## 3. Exact recombination and diagonal localization

Let `X^1,...,X^K` be iid with row law `P`.  For a map
`alpha:[r]->[K]`, write

```text
M_alpha=product_(i=1)^r f_i(X_i^(alpha(i))).                 (3.1)
```

For each used replica `a`, let `B_a=alpha^(-1)({a})`.  Independence of
the replicas gives the exact fiber formula

```text
E_(P^K) M_alpha=product_(a:B_a nonempty)
                         E_P product_(i in B_a) f_i(X_i).     (3.2)
```

### Theorem 3.1 (exact pure-top diagonal localization)

If `P` and `Q` have identical proper marginals, then

```text
E_(P^K)M_alpha-E_(Q^K)M_alpha
 = E_P product_i f_i-E_Q product_i f_i,   if alpha is constant,
 = 0,                                     otherwise.          (3.3)
```

Indeed, a nonconstant `alpha` has at least two nonempty fibers, each a
proper role set, so every factor in (3.2) is the same for `P` and `Q`.

For the finite centered bad row, suppose

```text
0<=epsilon<=1,
max_(empty!=B proper [r]) |c_(B,m)| <= epsilon.               (3.4)
```

The product law `Q` has zero expectation for every recombined monomial.
If `alpha` is nonconstant, (3.2) has at least two proper factors, and hence

```text
|E_(P_m^K)M_alpha|<=epsilon^2.                               (3.5)
```

For a finite multilinear combination

```text
Phi_w=sum_(alpha in [K]^r) w_alpha M_alpha,                   (3.6)
```

put `W_off=sum_(alpha nonconstant)|w_alpha|`.  Combining
(2.4), (3.3), and (3.5) gives the completely quantified estimate

```text
|E_actual Phi_w
  -c_([r],m) sum_(a=1)^K w_(a,...,a)|
 <=epsilon^2 W_off+2 eta ||Phi_w||_infty.                    (3.7)
```

This remains useful for coefficients growing with `K`: choose the finite
coefficient table before `m`, then make `epsilon` and `eta` correspondingly
small.  It produces no fixed reader because every surviving term in (3.7)
is an aligned full row.

## 4. The partition lattice, V-statistics, and U-statistics

Let `Pi_r` be the partition lattice ordered by refinement: `pi<=sigma`
means that every block of `pi` lies in a block of `sigma`.  For
`pi in Pi_r` define

```text
F_pi=product_(B in pi) [K^(-1) sum_(a=1)^K product_(i in B)X_i^a],
G_pi=(K)_(|pi|)^(-1)
     sum_(alpha:ker(alpha)=pi) product_i X_i^(alpha(i)),       (4.1)
```

where `(K)_b=K(K-1)...(K-b+1)` and `K>=|pi|`.  Thus `F_pi` is a
V-statistic allowing replica-index collisions and `G_pi` is the associated
collision-free U-statistic.

Put `c_B=E_P product_(i in B)X_i`.  Expanding (4.1) and grouping maps by
their kernel gives

```text
E F_pi=K^(-|pi|) sum_(sigma>=pi)
                    (K)_(|sigma|) product_(C in sigma)c_C,
E G_pi=product_(B in pi)c_B.                                  (4.2)
```

Pointwise, if `A_pi=K^(|pi|)F_pi` and
`B_pi=(K)_(|pi|)G_pi`, then

```text
A_pi=sum_(sigma>=pi)B_sigma,
B_pi=sum_(sigma>=pi)mu(pi,sigma)A_sigma,                      (4.3)
mu(pi,sigma)=product_(C in sigma)
       (-1)^(b_C-1)(b_C-1)!,                                 (4.4)
```

where `b_C` is the number of `pi`-blocks contained in `C`.  These are exact
finite identities; no limit is exchanged.

If all proper centered moments vanish and `c_[r]=rho`, (4.2) collapses to

```text
E F_pi=K^(1-|pi|)rho,
E G_pi=0       for pi<top,             E G_top=rho.            (4.5)
```

Thus deleting replica collisions deletes the top signal.  Multiplying a
V-statistic by `K^(|pi|-1)` restores its mean only because it amplifies the
rare event that all block labels coincide.

For `K>=r`, the same conclusion appears in the unbiased cumulant estimator.
With

```text
kappa_r=sum_(pi in Pi_r)(-1)^(|pi|-1)(|pi|-1)!
                       product_(B in pi)c_B,                  (4.6)
```

the exact U-statistic estimator is

```text
widehat kappa_r=sum_pi (-1)^(|pi|-1)(|pi|-1)! G_pi.           (4.7)
```

Every `G_pi` with `pi<top` omits at least one role in every replica.  The
only term in (4.7) which can see a pure-top law is `G_top`, the original
aligned full-row average.

## 5. Exact tables for `r=3` and `r=4`

Write `c_12=c_{\{1,2\}}`, and similarly.  The `r=3` V-table is

| `pi` | exact `E F_pi` |
|---|---|
| `123` | `c_123` |
| `ij|k` | `[(K)_2 c_ij c_k+K c_123]/K^2` |
| `1|2|3` | `[(K)_3 c_1c_2c_3+(K)_2(c_12c_3+c_13c_2+c_23c_1)+Kc_123]/K^3` |

The corresponding pointwise Möbius identities are

```text
(K)_2 G_(ij|k)=K^2 F_(ij|k)-K F_123,
(K)_3 G_(1|2|3)
 =K^3F_(1|2|3)-K^2 sum_(ij|k)F_(ij|k)+2K F_123.      (5.1)
```

For `r=4`, all fifteen partitions are covered by the following type table;
the displayed formula applies to every labeling of that type.

| `pi` | exact numerator `K^(|pi|) E F_pi` |
|---|---|
| `1234` | `K c_1234` |
| `ijk|l` | `(K)_2 c_ijk c_l+K c_1234` |
| `ij|kl` | `(K)_2 c_ij c_kl+K c_1234` |
| `ij|k|l` | `(K)_3 c_ij c_k c_l+(K)_2(c_ijk c_l+c_ijl c_k+c_ij c_kl)+Kc_1234` |
| `1|2|3|4` | `(K)_4 c_1c_2c_3c_4+(K)_3 sum_(ij|k|l)c_ijc_kc_l+(K)_2[sum_(ij|kl)c_ijc_kl+sum_(ijk|l)c_ijkc_l]+Kc_1234` |

Here each sum runs over the `6`, `3`, or `4` labeled partitions indicated.
The exact `r=4` Möbius table is

```text
(K)_2G_pi=K^2F_pi-KF_1234                    (|pi|=2),

(K)_3G_(ij|k|l)=K^3F_(ij|k|l)
 -K^2(F_(ijk|l)+F_(ijl|k)+F_(ij|kl))+2KF_1234,

(K)_4G_(1|2|3|4)=K^4F_(1|2|3|4)
 -K^3 sum_(ij|k|l)F_(ij|k|l)
 +K^2 sum_(ij|kl)F_(ij|kl)
 +2K^2 sum_(ijk|l)F_(ijk|l)-6KF_1234.        (5.2)
```

For a pure-top law these tables read

```text
r=3: rho, rho/K, rho/K^2          at 1,2,3 blocks;
r=4: rho, rho/K, rho/K^2, rho/K^3 at 1,2,3,4 blocks.           (5.3)
```

No parity-dependent cancellation changes this conclusion: `r=4` has the
extra `2+2` products in (5.2), but they vanish for an exact pure-top law
and tend to zero at a least bad row.

## 6. Signed/Hadamard polarization is a contractive diagonal projection

Consider a real-coefficient formal multilinear polynomial on the sign cube

```text
Phi_w(x)=sum_(alpha in [K]^r)w_alpha product_i x_i^(alpha(i)). (6.1)
```

For independent signs `epsilon_(j,a)`, `j<r`, set

```text
y_j^a=epsilon_(j,a)x_j^a                       (j<r),
y_r^a=[product_(j<r)epsilon_(j,a)]x_r^a.                    (6.2)
```

Average `Phi_w(y)` over all `2^((r-1)K)` sign arrays.  A monomial survives
exactly when `alpha(j)=alpha(r)` for every `j<r`.  Therefore

```text
D Phi_w=E_epsilon Phi_w(y)
       =sum_(a=1)^K w_(a,...,a) product_i x_i^a.              (6.3)
```

Every map `x->y` preserves the sign cube, so

```text
||D Phi_w||_infty<=||Phi_w||_infty.                           (6.4)
```

The sign-cube norm of the diagonal polynomial is exactly its coefficient
`ell^1` norm: choose `x_1^a=sign(w_(a,...,a))` and all other coordinates
`1`.
Hence

```text
sum_a|w_(a,...,a)|<=||Phi_w||_infty.                          (6.5)
```

This is an exact signed/Hadamard audit, valid for both odd and even `r`.
For soft parity with top coefficient `rho`, (3.3) and (6.5) imply

```text
|E_(P_rho^K)Phi_w-E_(Q^K)Phi_w|
 <=|rho| ||Phi_w||_infty.                                    (6.6)
```

Signed coefficients can cancel off-diagonal terms, but cannot turn them
into top signal or obtain sign-cube-bounded amplification beyond the
aligned terms.  When a centered coordinate has a nonuniform two-point
alphabet, multiplication by an auxiliary sign generally leaves that
alphabet.  Thus (6.4)--(6.5) are an ambient algebraic bound, not a claim
that the same projection is contractive for every physical alphabet norm.

## 7. Nonlinear and adaptive proper-stop theorem

### Theorem 7.1 (replica completion is necessary)

Let finite laws `P,Q` on `A_1 x ... x A_r` agree on every proper marginal,
and take `K` iid rows.  Consider any finite randomized decision tree whose
output is measurable with respect to its external seed and transcript and
which queries individual role coordinates `(a,i)`, possibly repeatedly
and adaptively from previous answers.  Completion means that all `r`
distinct roles of one replica have been queried at least once.

1. If every leaf omits at least one role in every replica, the complete
   transcript and output laws under `P^K` and `Q^K` are identical.
2. Let `C` be the event that the tree ever queries all `r` roles of some
   replica.  Its probability of first completion is the same under `P^K`
   and `Q^K`; call it `c`.  The output laws have total variation at most
   `c`.  For outputs bounded by `1`, the expectation difference is at most
   `2c`.

#### Proof

Fix the external random seed.  A noncompleting leaf specifies values on a
proper coordinate set `S_a` in each replica.  Its probability is
`product_a P_(S_a)(x_(S_a))`, which is unchanged when `P` is replaced by
`Q`.  The same holds at every boundary node immediately before the first
query which completes a replica.  These boundary nodes are disjoint, so
their total probability `c` agrees.  The two transcript measures have a
common noncompletion submeasure of mass `1-c`; their remaining submeasures
both have mass `c`, proving the TV bound.  Average over the seed. `square`

If each role independently chooses a uniform replica label, a single
recombined query completes a row with probability

```text
P(alpha constant)=K/K^r=K^(1-r).                            (7.1)
```

For several recombinations one must count roles accumulated across rounds.
If, in each of `N` rounds, every role receives a fresh label independently
and uniformly from `[K]`, then for any fixed replica the probability that
all roles have visited it is `[1-(1-1/K)^N]^r`.  Consequently the
first-completion probability is at most

```text
K[1-(1-1/K)^N]^r <= N^r K^(1-r).                           (7.2)
```

The smaller bound `N K^(1-r)` would count only completions occurring
within a single round and is false once queries accumulate.  Theorem 7.1,
whose exact bound is in terms of the actual completion probability `c`, is
unaffected: majority votes, random pivots, U-statistic subsampling, and
stopping-time polarization remain uninformative on the noncompletion
branch.

## 8. Replica-index collisions versus scalar time addresses

For common shifts `q_1,...,q_K`, the physical center queried by role `i`
in monomial `alpha` is

```text
a_i=t_(i,m)+q_(alpha(i)).                                  (8.1)
```

If every reader has the symmetric local support `[-R,R]`, its optimally
recentered physical radius is exactly

```text
Rad(alpha)=R+ceil([max_i a_i-min_i a_i]/2).                  (8.2)
```

For a signal-carrying constant `alpha`, the `q` cancels from the diameter,
giving (0.3).  Since the row is pairwise separated, this radius diverges.

An index collision `alpha(i)=alpha(j)` leaves physical separation
`t_(i,m)-t_(j,m)` unchanged.  Conversely, a physical collision between
possibly different replicas requires

```text
q_b-q_a=t_(i,m)-t_(j,m)+u-v,                                (8.3)
```

where `u,v` are local reader offsets.  This is a row-dependent prescribed
difference, not a consequence of partition-lattice equality.

After the row is frozen, all unwanted collisions between distinct replicas
can be excluded legally.
For a desired clearance `H` and finite supports `U_i`, exclude the finite
set

```text
D_(m,H)={t_i-t_j+u-v+d:
          i,j in [r], u in U_i, v in U_j, |d|<=H}.            (8.4)
```

Theorem 2.1 then chooses replica differences outside `D_(m,H)`.  It can
also handle superlacunary shapes and arbitrary negative roots.  What it
cannot do is guarantee approximate iid whole-row packets at the prescribed
difference (8.3): the relevant mixing threshold depends on the already
moving packet `P_m`.

## 9. Hard/soft parity and quasigroup stress tests

For signs and `|rho|<=1`, let

```text
P_rho(x)=2^(-r)(1+rho product_i x_i).                        (9.1)
```

Every proper marginal is fair product, while the full parity mean is
`rho`.  Hard parity is `rho=+-1`; soft parity has `0<|rho|<1`.  Equations
(3.3), (4.5), and Theorem 7.1 are exact for both.  In particular, soft
replica averages can concentrate exponentially while every proper-stop
transcript remains exactly uninformative.

The obstruction is not binary.  Let `G` be a finite abelian group and let
`H` be the uniform law on

```text
x_1+...+x_r=0 in G.                                          (9.2)
```

Every proper marginal of `H` is uniform product.  So does any soft mixture
`P_theta=(1-theta)Q+theta H`, `0<=theta<=1`.  More generally, the uniform
graph law of an `(r-1)`-ary quasigroup has uniform product proper
marginals: deleting any coordinate leaves a bijective parametrization.
Thus parity signs are only the rank-one Fourier instance of the pure-top
finite-name phenomenon.

## 10. Literal one-shape compilers

The finite stress laws above have exact stationary realizations at every
one frozen signed shape.

### 10.1 Typed Bernoulli compiler

For any distinct signed roots `h_1,...,h_r`, let `(V_n)_(n in Z)` be iid
site vectors with law `P` and define the typed reader for role `i` to read
coordinate `i` at site `-h_i`.  With the usual shift convention,

```text
(f_i o T^(h_i+q))_(i<=r)=(V_(q,i))_(i<=r).                  (10.1)
```

Different common shifts are literally iid.  This covers negative and
superlacunary roots and realizes hard/soft parity or quasigroup laws.  It
is a Bernoulli system, hence not a counterexample to multiple mixing.  The
reader offset depends on the prescribed shape, so it refutes only a
rowwise polarization lemma which forgets fixed-reader compatibility across
infinitely many rows.

### 10.2 Homogeneous primitive finite-state compiler

For a normalized shape

```text
0=d_1<...<d_r=D
```

and `|rho|<1`, use the `D`-block sign chain which appends `z` with

```text
P(z|x_0,...,x_(D-1))
 =1/2[1+rho z product_(i<r)x_(d_i)].                         (10.2)
```

The uniform `D`-block law is stationary: summing over the forgotten
`x_0` kills the interaction term.  Every transition is positive, the de
Bruijn graph is strongly connected and has a self-loop, so the chain is
primitive.  Its selected shape has exactly law (9.1).  Again the memory
and mixing threshold depend on `D`; this is a one-shape compiler, not a
global counterexample.

## 11. Audit of the proposed descent mechanisms

The following materially different replica-index constructions were
checked.

* **Rolewise V-averaging.**  `F_(1|...|r)` has pure-top mean
  `rho/K^(r-1)`.  Multiplication by `K^(r-1)` recovers `rho`, but exactly
  amplifies assignments in which all role labels coincide.  Its physical
  support still contains the original full row.
* **Collision-free U-statistics.**  Removing all repeated replica labels
  makes every touched replica proper and makes the pure-top expectation
  exactly zero, not merely small.
* **Möbius/cumulant inversion.**  Formulas (4.3), (5.1), and (5.2) are
  exact, but the inverse contains `G_top`; all other U-terms are proper and
  have zero pure-top response.
* **Signed/Hadamard polarization.**  The contractive projection (6.3)
  proves on the ambient sign cube that all response is the diagonal Fourier
  part and that a uniformly sign-cube-bounded coefficient scheme cannot
  amplify it.  This norm claim is not imported unchanged to a nonuniform
  physical alphabet.
* **Randomized and adaptive polarization.**  Theorem 7.1 shows that a
  nonlinear threshold or stopping rule is uninformative until it completes
  a full replica.
* **Forcing physical address collisions.**  Equation (8.3) can reduce the
  number of physical sites, but prescribes a row-dependent shift difference.
  Free sparse iid extraction does not provide mixing at that difference;
  choosing it after the row gives no qualitative estimate for the moving
  whole-row observable.

The coefficient/error diagonal itself is not the obstruction.  Every
finite coefficient scale can be fixed first and paid for by later
qualitative choices of `m` and `q`.  The obstruction which survives all
six schemes is geometric and typed: the only response is carried by the
same moving full-row diagonal whose radius is (0.3).

## 12. Exact frontier

The rigorously proved chain is

```text
least bad row
 -> finite pure-top limiting law
 -> sparse iid replicas chosen after freezing the row
 -> exact diagonal localization for every finite multilinear polarization
 -> exact proper-stop indistinguishability for every finite adaptive one.
                                                                    (12.1)
```

None of these arrows supplies a bounded fixed proper-role reader.  A
uniformly tight proper-role detector with nonzero advantage would finish:
freeze a radius, a proper role set, and a finite atom along a subsequence,
then contradict lower-order mixing.  But Theorem 3.1 and (8.2) show that
replica-index polarization supplies only the escaping branch, not that
tightness premise.

Accordingly, the exact unresolved step (0.4) is theorem-strength.  The
present package does not treat a density-one family, Cesaro average, or
restricted configuration as a substitute for arbitrary pairwise-separated
ordinary convergence.

## 13. Reproducibility

Run

```bash
python3 verify_r687_replica_partition_polarization.py
```

The checker uses exact rational arithmetic.  It verifies all `r=3` and
`r=4` partition formulas and Möbius coefficients, the V/U pure-top table,
the signed diagonal projection and its norm, finite-row recombination
bounds, adaptive incomplete transcripts, the completion TV bound, ternary
quasigroup proper marginals, physical-address/radius formulas, the typed
Bernoulli address identity, and the primitive finite-state compiler.
