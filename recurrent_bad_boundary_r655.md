# R-655: recurrent bad boundaries, killed walks, and the missing promotion

## 0. Scope and verdict

Let `T` be an invertible mixing probability automorphism, let
`r=s+1>=3` be the least failed mixing order, and suppose that one ordinary
signed row

```text
p(m)=(0,p_1(m),...,p_s(m)),
sep(p(m)):=min_(i!=j)|p_i(m)-p_j(m)| -> infinity       (0.1)
```

has graph joinings

```text
Delta_(p(m))=(Id,T^(p_1(m)),...,T^(p_s(m)))_*mu
                  -> lambda != Pi:=mu^r.              (0.2)
```

All proper marginals of `lambda` are product.  This note asks whether the
bad scalar level which produced (0.2) can be promoted to a recurrent point,
an invariant or quasi-stationary law, a harmonic functional, a Doob
transform, a minimal component, or a return cycle on the compact joining
boundary.

The answer splits cleanly.

* There is a strong new **fixed-boundary transience theorem**.  If an
  `r`-joining `eta` has every proper marginal product, then

  ```text
  B_g eta -> Pi as g leaves every finite subset of
  G=Z^r/Z(1,...,1).                                   (0.3)
  ```

  This includes partially escaping rows such as `(0,n,0,...,0)` and
  `(0,n,n,0,...,0)`.  Pairwise separation of the translating row is not
  needed.  The proof splits the roles into bounded coordinates and
  absolute-value escaping coordinates and uses both proper product
  marginals.  It works for arbitrary signs and every finite `r`.

* Consequently the scalar orbit profile of every bad boundary point lies
  in `c_0(G)`.  Every positive defect level on that orbit is finite, the
  orbit closure is the one-point compactification `G union {infinity}`, and
  its only recurrent/minimal point is `Pi`.  For arbitrary translates
  `t_N` and arbitrary finite sets `F_N subset G` with `|F_N|->infinity`,

  ```text
  |F_N|^(-1) sum_(g in F_N) delta_(B_(t_N+g)eta)
       -> delta_Pi.                                   (0.4)
  ```

  No Folner hypothesis is needed in (0.4), because `eta` is already on the
  proper-product boundary.

* There is a quantitative **killed-boundary theorem**.  Let `D` be any
  compact subset of the proper-product stratum with `Pi notin D`, let a
  finite-step random walk put weight `w>0` on one nonzero root increment
  `h`, and let `K_D` be the walk killed on leaving `D`.  Define the finite
  integer

  ```text
  N_D(h)=min{N>=1:
       for every eta in D some 1<=n<=N has B_(nh)eta notin D}. (0.5)
  ```

  Then

  ```text
  ||K_D^(N_D(h))1||_infinity <=1-w^(N_D(h)),
  ||K_D^(kN_D(h))1||_infinity <=(1-w^(N_D(h)))^k.      (0.6)
  ```

  Thus the unconditioned survival mass always vanishes exponentially.  Any
  quasi-stationary eigenvalue satisfies

  ```text
  alpha <=(1-w^(N_D(h)))^(1/N_D(h))<1.                (0.7)
  ```

  Conditioned laws are tight because `D` is compact, but their normalization
  divides by exponentially disappearing mass.  A resulting Doob chain is
  state-dependent and is not the original root convolution.

* For the global graph map `g |-> Delta_g`, the exact averaging premise is
  different.  Every Reiter sequence on `G` is root-separated in
  probability: fixed-width neighborhoods of the collision hyperplanes have
  asymptotic mass zero.  Its graph-joining pushforward converges to
  `delta_Pi`.  Hence every fixed scalar bad level in the full parameter
  lattice has upper Banach density zero.  This uses lower-order mixing to
  enter the tail compactum, and is not inferred merely from (0.3).

* The familiar independent two-step identity is completely rigorous and
  slightly stronger than usually stated.  If `q` is directional and `u` is
  any free ultrafilter on `G`, then

  ```text
  E_u E_q Delta=Pi.                                   (0.8)
  ```

  In particular `E_pE_qDelta=Pi` for directional `p,q`.  Formula (0.8)
  is an ordered Fubini limit.  It says nothing about the synchronized
  pushforward `m |->(m,m)`.  Indeed

  ```text
  p(m)-p(m)=0
  ```

  gives `Delta` exactly, whereas both independent iterated limits of
  `Delta_(p(m)-p(n))` are `Pi`.

The strongest promotion theorem proved here is therefore conditional but
sharp: positive Reiter mass, a recurrent bad point, an invariantly
supported bad law, a zero-leakage quasi-stationary law, a continuous
nonconstant harmonic detector, a nonproduct minimal component, or a
nonzero-sum return cycle would each force product and close the proposed
route.  The hypothesis (0.2) supplies none of them.  It supplies only an
unbounded sparse bad set and one ordinary tangent limit.

Superlacunary and moment-curve WAP markers, directional-indecomposable
ultrafilters, metastable killed intervals, primitive finite-state Markov
completions, and noisy-parity joinings all realize the same failure at the
appropriate abstract or finite level.  What remains special about the real
problem is the simultaneous all-scale common-source identity

```text
Delta_g=(T^(g_0),...,T^(g_(r-1)))_*mu                (0.9)
```

for one fixed mixing `T`, together with one ordinary escaping sequence.
Every single admissible noisy-sum shape, and every sufficiently small fixed
finite correlation catalogue, can be imitated by a primitive Markov system;
the system and memory then change with the catalogue.  No recurrence
principle for the single fixed all-catalogue orbit map is proved here.

Accordingly, this note does **not** prove mixing of order `r`, and none of
its stress models is claimed to be a counterexample to the Rokhlin problem.

The exact finite assertions are checked by
`verify_r655_recurrent_bad_boundary.py`.

---

## 1. The signed root action and the bad detector

### 1.1 Joining compactum

Put

```text
G=Z^r/Z(1,...,1) ~= Z^s.                              (1.1)
```

For `a=[(a_0,...,a_(r-1))] in G` and a diagonally invariant self-joining
`eta`, define

```text
B_a eta=(T^(a_0) times ... times T^(a_(r-1)))_*eta.   (1.2)
```

Diagonal invariance makes (1.2) independent of the representative, and

```text
B_aB_b=B_(a+b),       B_aDelta=Delta_a,       B_aPi=Pi. (1.3)
```

We always allow negative and interlaced coordinates.  A representative can
be normalized by `a_0=0`, but it is not reordered unless explicitly said.
The quotient group is torsion-free, so `nh` leaves finite subsets of `G`
for every `h!=0`.

Let `J_r(T)` be the compact metrizable joining space, with a metric from a
countable generating probability algebra.  Define the proper-product
stratum

```text
P_r={eta in J_r(T):
       eta_I=mu^I for every proper I subsetneq {0,...,r-1}}. (1.4)
```

It is compact and invariant under every `B_a`.

The complete separated tail compactum is

```text
C_r(T)=intersection_(R>=1)
       closure{Delta_a:sep(a)>=R}.                    (1.5)
```

Least-order minimality gives

```text
C_r(T) subset P_r.                                    (1.6)
```

Indeed every proper projection of a row in (1.5) is a separated graph row
of order at most `s`, where mixing is assumed.  The set `C_r(T)` is compact
and `G`-invariant: adding a fixed root vector preserves separation tending
to infinity.  The joining `lambda` belongs to it.  Since the class is
invariant and closed, Theorem 2.2 applied to the orbit of `lambda` also
shows `Pi in C_r(T)`.

### 1.2 A centered rectangle detects the defect

Since `lambda!=Pi`, a bounded rectangle separates them.  Because all proper
marginals agree with product, centering each factor changes neither the
difference nor its value.  Thus there are bounded centered functions
`f_i in L^infinity(mu)`, `0<=i<r`, such that

```text
Phi(eta)=int product_(i<r) f_i(x_i) deta,
gamma:=Phi(lambda)!=0,            Phi(Pi)=0.           (1.7)
```

After multiplication by one complex phase, one may take
`Re gamma>0`; using the modulus avoids making that choice.  Fix

```text
0<epsilon<|gamma|,
D_epsilon={eta in C_r(T):|Phi(eta)|>=epsilon}.         (1.8)
```

Then `D_epsilon` is nonempty and compact, and `Pi notin D_epsilon`.  It is
not invariant; Sections 3 and 4 quantify exactly how it leaks.

The global scalar graph table and the tangent table at `lambda` are

```text
c(a)=Phi(Delta_a),
c_lambda(b)=Phi(B_b lambda).                          (1.9)
```

For every **fixed** `b`, ordinary convergence (0.2) gives, with the same
index `m`,

```text
c(p(m)+b)->c_lambda(b).                               (1.10)
```

This is the valid diagonal provenance statement.  It does not compare
`p(m)+p(m)` with an independently iterated pair of indices.

---

## 2. Full escape on the proper-product boundary

### Lemma 2.1 (weak tensors, with no relative-gap hypothesis)

Let `D` be a nonempty finite role set.  If integers `n_i(k)` satisfy
`|n_i(k)|->infinity` for every `i in D`, then, for bounded `f_i`,

```text
tensor_(i in D) U^(n_i(k))f_i
   -> tensor_(i in D)(int f_i dmu)1
       weakly in L2(mu^D).                            (2.1)
```

No condition on `n_i(k)-n_j(k)` is required.

#### Proof

Against an elementary tensor `tensor_i h_i`, the matrix coefficient in
(2.1) factors under `mu^D` as

```text
product_(i in D)<h_i,U^(n_i(k))f_i>.                 (2.2)
```

Two-sided mixing sends each factor to
`<h_i,1> int f_i dmu`; the sign of `n_i(k)` is irrelevant.  Elementary
tensors are dense and the vectors are uniformly bounded.  QED.

### Theorem 2.2 (full quotient escape)

For every `eta in P_r`,

```text
B_g eta->Pi                  as g leaves finite subsets of G. (2.3)
```

This is an ordinary net statement and hence holds along every sequence or
free ultrafilter which leaves finite sets.

#### Proof

It is enough to treat an arbitrary sequence `g(k)->infinity` in `G` and
show that each subsequence has a product-convergent further subsequence.
Normalize `g_0(k)=0`.  Passing to a further subsequence, every bounded
integer coordinate is constant and every remaining coordinate escapes in
absolute value.  Set

```text
C={i:g_i(k)=c_i for all k},
D={i:|g_i(k)|->infinity}.                             (2.4)
```

The root role `0` lies in `C`, while `D` is nonempty because `g(k)` leaves
finite subsets of the quotient.  Therefore both `C` and `D` are nonempty
proper role sets.  The hypothesis `eta in P_r` gives

```text
eta_C=mu^C,                  eta_D=mu^D.               (2.5)
```

Disintegrating the fixed coupling `eta` across this split defines a
contraction

```text
K_eta^(C,D):L2(mu^D)->L2(mu^C),
K_eta^(C,D)F=E_eta(F(x_D)|x_C).                       (2.6)
```

For a bounded rectangle, its `B_(g(k))eta` moment is

```text
< product_(i in C) U^(c_i) conjugate(f_i),
  K_eta^(C,D)(tensor_(i in D)U^(g_i(k))f_i) >.        (2.7)
```

Lemma 2.1 sends the tensor in (2.7) weakly to the tensor of its means.  The
fixed bounded operator (2.6) preserves weak convergence and sends the
constant one to one.  Finally the `C`-marginal in (2.5) factors the
remaining integral.  The limit of (2.7) is

```text
product_(i<r) int f_i dmu.                            (2.8)
```

Rectangle density proves convergence to `Pi`.  Every subsequence had such
a further subsequence, proving (2.3).  QED.

The roles in `C` may include several coordinates.  This is why rows such
as `(0,n,0)` are covered: the bounded roles already have a product joint
marginal.  Conversely, the roles in `D` may move together.  Their relative
gaps are immaterial because their joint marginal is `mu^D` before the fixed
conditional contraction is applied.

### Corollary 2.3 (`c_0` profile and exact orbit topology)

For every continuous `Psi` on `J_r(T)` and every `eta in P_r`,

```text
g |->Psi(B_g eta)-Psi(Pi) belongs to c_0(G).           (2.9)
```

If `eta!=Pi`, its stabilizer is trivial and

```text
closure{B_g eta:g in G}
 ={B_g eta:g in G} union {Pi},                        (2.10)
```

equivariantly homeomorphic to the one-point compactification of the
discrete group `G`.

#### Proof

Equation (2.9) is Theorem 2.2.  If `B_h eta=eta` for `h!=0`, then
`B_(nh)eta=eta` for all `n`, while `nh->infinity`; Theorem 2.2 forces
`eta=Pi`.  Thus the orbit map is injective, and (2.3) extends it to a
continuous bijection from `G union {infinity}` to (2.10).  Compact-to-
Hausdorff makes it a homeomorphism.  QED.

In particular, for every `epsilon>0`,

```text
{g:|Phi(B_g eta)|>=epsilon} is finite.                 (2.11)
```

Applied to (1.9), this says `c_lambda in c_0(G)`.  The original graph table
`c` may have infinitely many bad points, but every tangent profile obtained
from a proper-product boundary has only finitely many fixed-height bad
offsets.

### Corollary 2.4 (all diffuse finite-set averages are product)

Let `eta in P_r`, let `t_N in G`, and let `F_N subset G` be arbitrary finite
sets with `|F_N|->infinity`.  Then

```text
M_N=|F_N|^(-1)sum_(g in F_N)delta_(B_(t_N+g)eta)
       ->delta_Pi.                                    (2.12)
```

More generally, (2.12) holds for probability weights `nu_N` whenever
`max_g nu_N({g})->0`.

#### Proof

Fix continuous `Psi` and `delta>0`.  By (2.9), there is a finite `K` such
that `|Psi(B_g eta)-Psi(Pi)|<delta` off `K`.  At most `|K|` points of the
translate `t_N+F_N` lie in `K`.  Hence

```text
|int Psi dM_N-Psi(Pi)|
 <=delta+2||Psi||_infinity |K|/|F_N|.                 (2.13)
```

The weighted version replaces the last ratio by
`|K|max_g nu_N({g})`.  QED.

This is the strongest invariant-measure statement for the orbit of the
fixed boundary point.  It is stronger than a density-one directional-
chamber statement and does not use amenability.

---

## 3. The two-independent-step collapse

The ordered two-remainder collapse and its IP/idempotent consequence are
the prior R-250/R-236 baseline.  They are derived again below in the signed
root notation needed here.  The new strengthening is that, after the inner
directional step has entered `P_r`, the outer ultrafilter need only be free;
Sections 2, 4, 5, and 6 then develop the fixed-boundary, invariant-law, and
quasi-stationary consequences which do not follow from idempotence alone.

### 3.1 Directional ultrafilters

Call an ultrafilter `q` on `G` directional if it contains

```text
R_H={a:sep(a)>=H}                                     (3.1)
```

for every `H`.  Compactness gives the unique ultralimit

```text
E_q eta=q-lim_a B_a eta.                             (3.2)
```

If `q` is directional, lower-order mixing and projection give

```text
lambda_q:=E_qDelta in P_r.                            (3.3)
```

For ultrafilters `p,q`, define the ordered Fubini sum by

```text
A in p+q
 iff {a:{b:a+b in A} in q} in p.                     (3.4)
```

Because `B_a` is continuous for each fixed `a`,

```text
E_(p+q)=E_p o E_q.                                    (3.5)
```

There is no interchange of the two ultrafilters in (3.5).

### Theorem 3.1 (one directional inner step, one arbitrary free outer step)

If `q` is directional and `u` is any free ultrafilter on `G`, then

```text
E_uE_qDelta=E_(u+q)Delta=Pi.                          (3.6)
```

In particular, for all directional `p,q`,

```text
E_pE_qDelta=E_qE_pDelta=Pi.                           (3.7)
```

#### Proof

By (3.3), `lambda_q in P_r`.  A free ultrafilter contains the complement of
every finite subset of `G`, so Theorem 2.2 gives

```text
u-lim_a B_a lambda_q=Pi.                              (3.8)
```

Equations (3.5) and (3.8) prove (3.6).  Applying the same argument in both
orders proves (3.7).  QED.

The conditional-operator proof is also worth recording.  For a split with
anchor `0` and remote roles `{1,...,s}`, `lambda_q` has remote marginal
`mu^s`.  Its fixed contraction

```text
K_q:L2(mu^s)->L2(mu)                                 (3.9)
```

is applied to the remote tensor of Koopman translates.  Along a fully
directional outer filter every factor tends weakly to its mean, so the
rectangle moment becomes product.  Theorem 2.2 shows that even partial
outer escape suffices, by changing the `C,D` split.

### 3.2 Ordinary two-index formulation

Let `a_m` and `b_n` be ordinary separated rows with joining limits in
`P_r`.  Then

```text
lim_m lim_n Delta_(a_m+b_n)=Pi,
lim_n lim_m Delta_(a_m+b_n)=Pi.                       (3.10)
```

For the first equality, the inner limit at fixed `m` is `B_(a_m)lambda_b`,
and then `a_m` leaves finite subsets.  The reverse equality is identical.
One may diagonalize either iterated limit to an ordinary sequence by
choosing the inner index after the outer index and after the finite list of
tests.  That construction still has two independently chosen indices.

### 3.3 The diagonal index is a different coupling

Let `omega` be an ultrafilter on the row indices and let `q` be its
pushforward under `m |->p(m)`.  Three couplings on two copies of the index
set are different:

```text
omega box omega:   first one index, then the other (Fubini);
omega box^op omega: the reverse Fubini order;
d_*omega:          d(m)=(m,m) (synchronized diagonal). (3.11)
```

The first two give (3.10).  The third gives the actual rows
`2p(m)`, whose joining limit is not determined by (3.10).  With an inverse
sign the distinction is even literal:

```text
lim_m lim_n Delta_(p(m)-p(n))=Pi,
Delta_(p(m)-p(m))=Delta                 for every m.   (3.12)
```

All signs are legal in `G`, and `-q` is directional whenever `q` is.
Equation (3.12) is the simplest reason no recurrent return may be obtained
by replacing a synchronized cancellation with an Ellis product.

### Corollary 3.2 (directional indecomposability of a bad ultrafilter)

If `q` is directional and `E_qDelta!=Pi`, then `q` cannot be written

```text
q=u+v                                                   (3.13)
```

with `v` directional and `u` free.  In particular it is neither a sum of
two directional ultrafilters nor a directional idempotent.

This does not eliminate bad ultrafilters.  It says that any bad ultrafilter
is forced into the prime/indecomposable part of the directional boundary,
precisely where minimal-ideal recurrence cannot be inferred.

---

## 4. Recurrence, invariant laws, and return cycles

### Proposition 4.1 (no nonproduct recurrence)

For `eta in P_r`, the following are equivalent:

```text
eta is recurrent under some sequence g_k leaving finite subsets;
eta belongs to a nonempty minimal G-subflow of P_r;
eta=Pi.                                                (4.1)
```

If `eta!=Pi`, some neighborhood `U` of `eta` has finite return set

```text
{g:B_g eta in U}.                                     (4.2)
```

#### Proof

Theorem 2.2 makes every escaping translate tend to `Pi`, proving the first
claim and (4.2).  Every orbit closure contains `Pi`; a minimal closed
invariant subset which contains any point therefore contains `{Pi}` and
must equal it.  QED.

### Proposition 4.2 (unique invariant law on the whole tail stratum)

Every `G`-invariant Borel probability `M` on `P_r` is

```text
M=delta_Pi.                                           (4.3)
```

The same conclusion holds on every compact invariant subset, in particular
on `C_r(T)`.

#### Proof

Fix `h!=0` and let `d` be a compatible bounded metric on `P_r`.  Invariance
and Theorem 2.2 give

```text
int d(eta,Pi)dM
 =int d(B_(nh)eta,Pi)dM ->0                           (4.4)
```

by dominated convergence.  The nonnegative integrand has integral zero, so
`eta=Pi` for `M`-almost every `eta`.  QED.

### Proposition 4.3 (escaping random-walk stationarity and harmonicity)

Let `kappa` be a probability on `G` such that

```text
kappa^(*n)(K)->0             for every finite K subset G. (4.5)
```

This holds, for example, for every lazy adapted finite-support walk on
`Z^s`; a local central limit bound gives
`sup_g kappa^(*n)(g)=O(n^(-s/2))`.  Put

```text
(P_kappa F)(eta)=sum_a kappa(a)F(B_a eta).            (4.6)
```

Then:

1. every `P_kappa`-stationary probability on `P_r` is `delta_Pi`;
2. every bounded continuous `P_kappa`-harmonic function on `P_r` is
   constant;
3. for every `eta in P_r`, `P_kappa^n delta_eta->delta_Pi`.

#### Proof

For fixed `eta` and continuous `F`, Theorem 2.2 and (4.5) give

```text
P_kappa^nF(eta)
 =sum_g kappa^(*n)(g)F(B_g eta)->F(Pi).               (4.7)
```

If `M` is stationary, integrate (4.7) and use dominated convergence:
`int FdM=int P_kappa^nF dM->F(Pi)`.  If `H=P_kappa H`, then
`H(eta)=P_kappa^nH(eta)->H(Pi)`.  The last assertion is (4.7).  QED.

This theorem does not depend on whether the location walk is recurrent.
For `r=3`, the nearest-neighbor walk on `G=Z^2` is recurrent but its law
still leaves every finite set in probability.  For `r>=4`, that walk is
transient.  Both regimes erase the boundary point.

A discontinuous orbit norm can evade Proposition 4.3.  On the one-point
compactification, the function which is one on all finite orbit points and
zero at `Pi` is harmonic for many walks, but it is discontinuous exactly at
the product boundary.  Thus a surviving operator or singularity norm is
not a continuous harmonic detector.

### Proposition 4.4 (return-cycle ledger)

Suppose a finite sequence of root increments satisfies

```text
B_(a_k)...B_(a_1)eta=eta,
h=a_1+...+a_k.                                        (4.8)
```

If `h!=0` and `eta in P_r`, then `eta=Pi`.  If `h=0`, (4.8) is the group
identity for every joining and has no rigidity content.

Thus random-walk returns to their lattice starting point are synchronized
zero-sum cancellations.  They are not the two independent escaping steps
of Theorem 3.1.

---

## 5. Compact bad levels and quasi-stationary leakage

### Lemma 5.1 (uniform finite exit along a cyclic direction)

Let `D subset P_r` be compact with `Pi notin D`, and let `h!=0`.  Then the
integer `N_D(h)` in (0.5) exists and is finite.

#### Proof

For every `eta in D`, Theorem 2.2 gives `B_(nh)eta->Pi`; hence
`B_(nh)eta notin D` for some positive `n`.  The relatively open sets

```text
O_n={eta in D:B_(nh)eta notin D},       n>=1,          (5.1)
```

cover `D`.  A finite subcover exists.  Taking the largest index in it gives
`N_D(h)`.  QED.

Equivalently, no point of `D` has an `h`-arithmetic bad run of length
`N_D(h)`.  This is a uniform conclusion for one fixed compact level; no
mixing rate and no numerical bound on `N_D(h)` are asserted.

### Theorem 5.2 (quantitative killed-kernel gap)

Let `kappa` have finite support and suppose a support word

```text
w=(a_1,...,a_l),
h=a_1+...+a_l!=0,
beta=product_(j=1)^l kappa(a_j)>0.                    (5.2)
```

For bounded Borel `F` on `D`, define

```text
K_DF(eta)=sum_a kappa(a)1_D(B_aeta)F(B_aeta).         (5.3)
```

Put `N=N_D(h)` and `L=lN`.  Then

```text
||K_D^L1||_infinity <=1-beta^N,
||K_D^(kL)1||_infinity <=(1-beta^N)^k.                (5.4)
```

In particular the killed spectral radius on bounded functions obeys

```text
r(K_D)<= (1-beta^N)^(1/L)<1.                          (5.5)
```

If one nonzero `h` itself has mass `w=kappa(h)>0`, take `l=1`, `beta=w`,
and recover (0.6)-(0.7).

#### Proof

Consider the single length-`L` increment path obtained by repeating the
word `w` exactly `N` times.  It has probability `beta^N`.  Starting from
any `eta in D`, Lemma 5.1 supplies some `1<=n<=N` for which the state at
the end of the `n`th copy is `B_(nh)eta notin D`.  Thus this entire path is
excluded from survival, uniformly in the starting point.  This proves the
first inequality.  Apply the Markov property after each surviving block to
iterate it.  Positivity on `B_b(D)` gives

```text
||K_D^n||=||K_D^n1||_infinity.                       (5.5a)
```

Taking `L`th roots in the operator-norm bound proves (5.5).  QED.

### Corollary 5.3 (every quasi-stationary law has genuine leakage)

Suppose a probability `nu` on `D` and `alpha in [0,1]` satisfy the left
quasi-stationary equation

```text
nu K_D=alpha nu.                                      (5.6)
```

Then

```text
alpha^L=nu K_D^L1<=1-beta^N,
alpha<1.                                              (5.7)
```

There is no stationary (`alpha=1`) bad law.  More generally, for the exit
time `tau_D`,

```text
sup_(eta in D)P_eta(tau_D>kL)<=(1-beta^N)^k.          (5.8)
```

The number in (5.7) depends on `D`, `kappa`, and the chosen word.  Section
8.2 gives finite intervals with quasi-stationary eigenvalues tending to
one, so there is no universal gap over changing bad regions.

### 5.1 Tight conditioning is not retained mass

Whenever `P_eta(tau_D>n)>0`, define the conditional law

```text
nu_n^eta=Law(B_(S_n)eta | tau_D>n).                   (5.9)
```

Because `D` is compact, the family in (5.9) is tight and has subsequential
limits.  Equation (5.8), however, says the denominator used in (5.9)
vanishes exponentially.  Tightness of the normalized conditional laws does
not produce a positive stationary mass in the original joining boundary.

Nor does an arbitrary subsequential limit of (5.9) automatically satisfy
(5.6).  A Yaglom conclusion additionally needs convergence of consecutive
conditionals and survival ratios, or an appropriate Perron theorem.  If a
quasi-stationary limit does exist, (5.7) still forces `alpha<1`.

### 5.2 Doob transforms and the barycenter source term

Assume `alpha>0`.  If a strictly positive right eigenfunction satisfies

```text
K_Dh=alpha h,                                         (5.10)
```

the killed Doob kernel is

```text
K_D^h(eta,B_aeta)
 =kappa(a)1_D(B_aeta)h(B_aeta)/(alpha h(eta)).        (5.11)
```

It is state-dependent because of the survival indicator and the ratio of
`h` values.  It cannot equal the original translation convolution on a
compact bad level: equality would require zero leakage and hence
`alpha=1`, contradicting (5.7).

Extend a quasi-stationary `nu` by zero outside `D`.  Its one-step un-killed
law has the exact decomposition

```text
P_kappa^*nu=alpha nu+(1-alpha)xi,                     (5.12)
```

where `xi` is the normalized exit law.  Since the root action is affine,
the joining barycenters obey

```text
P_kappa bar_eta_nu
 =alpha bar_eta_nu+(1-alpha)bar_eta_xi.                (5.13)
```

The source term in (5.13) is precisely what prevents harmonicity.  A
stationary distribution for the Doob chain weights paths by (5.11); it is
not an unweighted off-diagonal row and satisfies no equation obtained by
deleting the exit term from (5.13).

---

## 6. A genuine Reiter promotion theorem for the global graph table

The fixed-boundary averages in Corollary 2.4 and the global graph averages
below have different proofs.  A finite graph joining `Delta_g` need not
belong to `P_r`, especially near a collision hyperplane.  Reiter averaging
first makes those hyperplanes negligible, after which lower-order mixing
puts every limit in `C_r(T)`.

### Lemma 6.1 (Reiter mass escapes every collision band)

Let `nu_N` be probabilities on `G` such that

```text
||tau_hnu_N-nu_N||_TV->0             for every fixed h in G. (6.1)
```

Then for every `R`,

```text
nu_N{g:sep(g)<R}->0.                                 (6.2)
```

#### Proof

For each pair `i!=j`, the root difference

```text
ell_ij(g)=g_i-g_j:G->Z                               (6.3)
```

is a nonzero surjective homomorphism.  Its pushforward `sigma_N` is a
Reiter sequence on `Z`.  If `sigma_N([-R,R])` stayed above `delta>0`, choose
finitely many fixed translates of `[-R,R]` which are pairwise disjoint.
By (6.1), each translated interval would eventually have mass at least
`delta/2`; choosing more than `2/delta` intervals contradicts total mass
one.  Thus every fixed root band has mass tending to zero.  There are only
finitely many pairs, so a union bound proves (6.2).  QED.

The same disjoint-translate argument shows `max_gnu_N({g})->0`, but that
alone would not imply root separation for graph points; (6.2) is the needed
lower-order input.

### Theorem 6.2 (global graph Reiter averages converge to product)

Under the least-order hypothesis, every Reiter sequence (6.1) satisfies

```text
M_N=int_G delta_(Delta_g)dnu_N(g) ->delta_Pi.          (6.4)
```

This includes uniform laws on arbitrary translates of every Folner
sequence.

#### Proof

Take a weak cluster point `M` of `M_N`.  For continuous `F` on `J_r(T)`,

```text
|int F(B_h eta)dM_N-int F(eta)dM_N|
 <=2||F||_infinity ||tau_hnu_N-nu_N||_TV,             (6.5)
```

so `M` is `G`-invariant.  For every integer `R>=1`, put

```text
K_R=closure{Delta_g:sep(g)>=R}.
```

Lemma 6.1 gives `M_N(K_R)->1`.  Since `K_R` is closed, Portmanteau gives
`M(K_R)=1`.  Intersecting these countably many full-measure closed sets
gives

```text
M(C_r(T))=1,                 C_r(T) subset P_r.        (6.6)
```

Proposition 4.2 forces `M=delta_Pi`.  Every cluster point is the same, so
the whole sequence converges.  QED.

### Corollary 6.3 (zero upper Banach density of every bad scalar level)

For `epsilon>0`, put

```text
A_epsilon={g in G:|Phi(Delta_g)|>=epsilon}.            (6.7)
```

Then for every Folner sequence `F_N` and arbitrary translates `t_N`,

```text
|A_epsilon intersection (t_N+F_N)|/|F_N| ->0.         (6.8)
```

Thus `d^*(A_epsilon)=0`; in particular it is not piecewise syndetic.

#### Proof

Apply Theorem 6.2 to the uniform laws on `t_N+F_N`.  The joining set
`{|Phi|>=epsilon}` is closed and does not contain `Pi`, so the portmanteau
theorem gives (6.8).  QED.

This is a real closing promotion theorem under a fully quantified
persistence premise:

```text
positive Reiter/Folner mass of one fixed bad level
  => invariant probability on C_r(T) with nonproduct mass
  => contradiction.                                  (6.9)
```

What (0.2) says is only that `A_epsilon` contains an unbounded separated
sequence.  A zero-upper-Banach-density set can easily do that.

### 6.4 Exact persistence hierarchy

For a fixed detector and threshold, the following ledger is now complete.

| Persistence premise | Consequence | Status here |
|---|---|---|
| infinitely many separated bad parameters | one directional cluster | given by (0.2), insufficient |
| bad directional ultrafilter | nonproduct `E_qDelta` | possible only in the indecomposable boundary |
| directional finite-sums/idempotent support | `E_q^2Delta=E_qDelta` | impossible by Theorem 3.1 |
| positive Reiter or upper Banach mass | invariant bad boundary law | impossible by Theorem 6.2 |
| recurrent bad boundary point | escaping return to itself | impossible by Proposition 4.1 |
| zero-leakage quasi-stationarity | `alpha=1` | impossible by Theorem 5.2 |
| nonconstant continuous harmonic detector | retained harmonic defect | impossible by Proposition 4.3 |
| nonproduct minimal component | recurrent nonproduct point | impossible by Proposition 4.1 |
| nonzero-sum return cycle | nontrivial stabilizer | impossible by Proposition 4.4 |

The missing arrow is from the first line to any later line.  No compactness
principle supplies it.

---

## 7. What common off-diagonal origin actually retains

The abstract joining `lambda` alone has the proper-marginal equations,
diagonal invariance, and the transient root action of Section 2.  Its
off-diagonal origin adds the following exact data.

### 7.1 Fixed-translate ordinary provenance

For every finite list of fixed root offsets `b^(1),...,b^(k)`,

```text
B_(b^(j))lambda
 =lim_m Delta_(p(m)+b^(j))              for every j,  (7.1)
```

with one common ordinary index `m`.  A diagonal extraction handles any
countable list.  This gives the tangent table (1.10), but Section 2 proves
that tangent table is `c_0`; it gives no remote return.

### 7.2 Common-source catalogue positivity

At every finite graph stage and for every finite catalogue of rows
`a^(1),...,a^(k)`, there is one joint law

```text
Gamma_A=(x |->(T^(a_i^(j))x)_(j,i))_*mu.              (7.2)
```

Its `j`th row marginal is `Delta_(a^(j))`.  If two integer labels in the
catalogue coincide, the corresponding variables are literally equal.
The family (7.2) is projectively consistent, positive on every squared
cylinder polynomial, and stationary under adding one integer to all
labels.  These are the exact overlap identities of one stationary orbit
process, not merely identities of isolated `r`-joinings.

For catalogues built from `p_i(m)+b_i^(j)`, compactness gives joint ordinary
subsequential limits while retaining all fixed within-role offsets.  What
does not survive is a map identifying two independent scale indices with
the same `m`; that is why (3.11) remains unavoidable.

### 7.3 Why finite catalogues do not close the route

Section 8.4 gives an explicit primitive Markov completion of a prescribed
finite pure-top shape.  More generally, take finitely many non-translation-
equivalent finite sign shapes `A_1,...,A_k`.  Let `mu_theta` be the unique
one-dimensional DLR Gibbs state (equivalently, the transfer-matrix Gibbs
state) for the finite-range interaction whose formal local energy is

```text
sum_j theta_j sum_n product_(a in A_j)X_(n+a).         (7.3)
```

This notation specifies the interaction; it is not a claimed infinite-
volume Radon--Nikodym density with respect to the iid state.

At the iid point, the susceptibility matrix is

```text
partial_(theta_j) E_theta product_(a in A_i)X_a |_(theta=0)
 =sum_n E_0[chi_(A_i)chi_(A_j+n)]
 =1_(i=j).                                            (7.4)
```

The inverse function theorem realizes every sufficiently small prescribed
finite correlation vector.  In one dimension a finite-range strictly
positive Gibbs law is a primitive finite-memory Markov chain.  Thus any
fixed finite list of sufficiently small bad and neighboring scalar values
can be imitated in an all-orders-mixing system.

The chain, its memory, and its observables depend on the catalogue.  A
single fixed mixing `T` realizing a nonvanishing escaping catalogue would
be the original multiple-mixing counterexample.  Hence the genuinely
surviving extra property is **uniform infinite-catalogue coherence for one
fixed common-source orbit map**, not a finite recurrence identity on the
compact boundary.

---

## 8. Adversarial models

### 8.1 Sparse transient compact flow and escaping finite returns

Let

```text
Y=Z union {infinity}                                  (8.1)
```

be the one-point compactification, with `S(n)=n+1` and
`S(infinity)=infinity`.  The marker `e(n)=1_(n=0)`, `e(infinity)=0` is
continuous.  Its bad return set at the marked point is `{0}`; the unique
invariant probability on `Y` is `delta_infinity`.

Finite periodic markers

```text
e_L(n)=1_(n=0 mod L)                                  (8.2)
```

are recurrent with first return `L` and invariant bad mass `1/L`.  For odd
`L`, on the balanced integer window `[-(L-1)/2,(L-1)/2]` they agree exactly
with `e`.
Thus recurrent finite cycles converge pointed-locally to a nonrecurrent
compact boundary when the return time is not uniform.  The checker verifies
`L=5,7,11,17` and an absorbing finite path whose only invariant support is
the product sink.

This defeats any compactness argument which records a return at each finite
stage but lets the return word or neighborhood depend on the stage.

### 8.2 Killed intervals: tight quasi-stationarity with vanishing mass

On the orbit `Z subset Y`, take the lazy symmetric walk

```text
kappa(-1)=kappa(0)=kappa(1)=1/3                       (8.3)
```

and kill it outside `D_L={-L,...,L}`.  Its substochastic matrix is
tridiagonal.  The Perron eigenvalue is

```text
alpha_L=(1+2cos(pi/(2L+2)))/3 <1,
alpha_L->1.                                           (8.4)
```

The quasi-stationary law is proportional to the positive sine eigenvector,
and the Doob stationary law is proportional to its square.  This realizes
a perfectly tight quasi-stationary completion for every fixed `L`.  When
the killed walk is initialized from that quasi-stationary law, its
unconditioned survival mass is exactly `alpha_L^n` and tends to zero.

The checker's rational variant uses a lazy walk with hold probability
`1/2` and neighbor probabilities `1/4`.  For interval lengths
`3,5,9,17`, every row of a finite power has mass below one.  The exact
two-state QSD has

```text
nu=(1/2,1/2),             nu Q=(3/4)nu.               (8.5)
```

For odd length `N=2R+1`, survival from the center through the earliest exit
horizon `R+1` is

```text
1-2/4^(R+1),                                         (8.6)
```

and the uniform Rayleigh quotient is `1-1/(2N)`.  These approach one and
show why Theorem 5.2 has no system-independent numerical gap.

### 8.3 Moment curves, superlacunarity, WAP, and the diagonal

For `s>=2`, set

```text
v_n=(n,n^2,...,n^s) in Z^s.                           (8.7)
```

Every nonzero ordered difference `v_n-v_m` has a unique representation:
the first coordinate gives `d=n-m`, and the second gives
`d(n+m)`, hence both `n-m` and `n+m`.  Therefore translating the marker
`1_{ {v_n} }` by `v_n` converges locally to `delta_0`.  The set is
translation-finite, and its indicator satisfies the Grothendieck double-
limit criterion; it is WAP.  The vectors are root-separated for large
`n` after using coordinates `0,n,n^2,...,n^s`.

For a sharper synchronized stress choose a root-proper integer vector `v`,
superlacunary `M_k`, put `h_k=M_kv`, and define

```text
F=1_{ {2h_k:k>=1} }.                                  (8.8)
```

Then

```text
F(h_i+h_j)=1_(i=j).                                   (8.9)
```

Both iterated limits of the matrix in (8.9) are zero, while its synchronized
diagonal is one.  Likewise `1_{ {-h_i+h_j=0} }` is the identity matrix:
independent inverse steps vanish and the same-index inverse returns exactly.

The hard triangular table `1_(i<=j)` is not WAP: its two iterated limits
are one and zero.  WAP excludes that order-exchange pathology, but the WAP
identity table (8.9) proves that it does not control the synchronized
diagonal.  Thus neither triangular compactifications nor Arens regularity
supplies the missing coupling.

The checker uses
`M=(4,16,256,65536,4294967296)` and exact integer arithmetic.  It verifies
all twenty nonzero ordered differences of five moment-curve points are
unique, the local profiles become literal singletons, and a scaled version
of (8.9) equals `(1/3)delta_(ij)`.

### 8.4 Primitive finite-state Markov completions

Fix an alphabet `Z/q`, a shape

```text
D=(0=d_0<d_1<...<d_(r-1)=K),                          (8.10)
```

and `-1/(q-1)<theta<1`.  On the `q^K` register states, shift left and append
`z` with probability

```text
P(z|x_0,...,x_(K-1))
 =q^(-1)[1+theta(q 1_(z+sum_(d in D\{K})x_d=0)-1)].  (8.11)
```

Every allowed de Bruijn edge has positive transition probability.  The
uniform register law is stationary:
for a fixed successor, summing over the dropped symbol `x_0` makes the
bracket in (8.11) sum to `q`.  After `K` steps every register can reach
every other with positive probability, so the chain is primitive.

The selected `r`-tuple has exact law

```text
q^(-r)[1+theta(q 1_(sum_i x_i=0)-1)].                 (8.12)
```

Every proper marginal is product, while the full contrast is
`theta(q-1)` and the total-variation distance from product is
`|theta|(q-1)/q`.  Thus one primitive, recurrent finite-state system can
carry the entire pure-top ledger at an arbitrarily remote **fixed** shape.
Increasing the span increases the memory and changes the system.

The checker exhausts all transitions, all proper coalitions, and the full
positive `K`th power in the cases

```text
(q,theta,D)=(2,1/3,(0,1,3)),
            (2,1/3,(0,2,5)),
            (3,1/4,(0,1,3)).                          (8.13)
```

For the 32-state middle case, the minimum entry of `P^5` is `1/243`, the
shape TV distance is `1/6`, its top moment is `1/3`, and the mean state
return time is `32`.  Finite recurrence and primitivity do not give a
uniform return at the next catalogue scale.

### 8.5 Pairwise-independent noisy parity

For arbitrary finite `r` and `|rho|<=1`, put on signs

```text
nu_rho(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i).                        (8.14)
```

Every proper marginal is independent fair sign, while the full parity
moment is `rho`.  Put iid copies of (8.14) at every integer time.  Each role
process is the same Bernoulli system and the common root action uses actual
powers of its shift.  For one-site-per-role tests,

```text
E product_i X_i(t_i)=rho 1_(t_0=...=t_(r-1)).         (8.15)
```

Thus every fixed top detector has a `c_0` orbit profile and the joining has
the exact transient geometry of Section 2.  It is not an off-diagonal graph
cluster of its Bernoulli marginal, which mixes of all orders.  Its missing
datum is exactly the common-source graph passage (0.2).

On a period-five torus, the checker exhausts all `2^15` configurations for
`r=3`, `rho=1/3`, and root shift `(0,1,3)`.  Every proper role-process
marginal is iid product.  Modulo `5`, the full coordinate stabilizer is the
diagonal subgroup, equivalently the normalized finite root quotient has
trivial stabilizer; after lifting to the integer root group the stabilizer
is `5G`.  The selected direction first returns after five steps.  A fixed
two-time window has TV distances

```text
(7/36,0,0,0,0,7/36),                                 (8.16)
```

while the correctly moving staggered triple moment stays `1/3`.  On the
integer line there is no nonzero return and every fixed window eventually
becomes product.  Finite compact recurrence is therefore invisible at any
fixed observation scale when the recurrence scale escapes.

### 8.6 Prime ultrafilters do not create a return

Push an ultrafilter through a superlacunary bad sequence.  The local marker
profile is a singleton, and (8.9) makes its Fubini square evaluate to zero
while its synchronized square evaluates to one.  Such an ultrafilter can
be prime relative to the directional sum semigroup; for an actual bad graph
ultrafilter, Corollary 3.2 proves the needed relative indecomposability
without assuming any external ultrafilter classification.

Passing to a minimal ideal therefore changes the ultrafilter.  The selected
idempotent evaluates the graph boundary at `Pi`; it does not make the
original prime bad point recurrent.

---

## 9. Strongest surviving theorem and exact gap

The recurrence/quasi-stationary route proves all of the following for
arbitrary negative times and every finite `r`.

1. Every proper-product boundary point has a `c_0(G)` root orbit and exact
   one-point-compactification orbit closure.
2. Every diffuse finite-set empirical law on that fixed orbit converges to
   `delta_Pi`; every invariant or escaping-walk stationary probability on
   the whole proper-product stratum is `delta_Pi`.
3. Every continuous harmonic boundary functional is constant.
4. Every compact bad level has a finite deterministic exit horizon along
   each nonzero cyclic root direction and a quantitative killed-walk
   spectral-radius gap.  Any quasi-stationary law has `alpha<1`; conditioned
   tightness is paid for by exponentially vanishing mass.
5. Every global Reiter average of graph joinings converges to `delta_Pi`,
   and every scalar bad level has zero upper Banach density.
6. Every two-independent-step directional Ellis product sends `Delta` to
   `Pi`; a bad directional ultrafilter is necessarily indecomposable.
7. No nonproduct minimal component or nonzero-sum return cycle exists.

The exact unresolved implication is

```text
one unbounded separated graph-bad sequence for one fixed mixing T
   ?=> any recurrent/Reiter/idempotent/zero-leakage persistence. (9.1)
```

The left side is compatible with a globally sparse, locally `c_0` bad set.
All abstract compact, WAP, Markov, and parity stresses in Section 8 exhibit
that behavior while omitting some part of the one-fixed-`T` common-source
origin.  Conversely, adding that missing origin together with an escaping
fixed-height defect is already the open problem.  Therefore (9.1) is a
solution-strength promotion theorem, not a consequence of recurrence or
compactness established here.

---

## 10. Checker, quantifier audit, and self-audit

### 10.1 Reproduction

Run

```text
python3 verify_r655_recurrent_bad_boundary.py
```

The checker uses exact `Fraction` arithmetic for all probabilities and
matrix products, and integer arithmetic for the sparse marker catalogues.
It verifies:

* sparse recurrent cycles and their transient pointed limit;
* killed interval leakage, an exact quasi-stationary eigenrelation, and
  metastable survival with no universal gap;
* moment-curve difference uniqueness and synchronized/Fubini marker tables;
* primitive finite-state noisy-sum completions and every proper marginal;
* the full finite-torus noisy-parity joining and all proper role-process
  marginals.

At handoff the checker SHA-256 is

```text
8f101361d586632b8af4d34cb05ca30a5a4c0250e9d826560c6e24ab7ef82e96
```

### 10.2 Quantifier audit

1. **Ordinary sequence.**  The hypothesis (0.2) is one ordinary weak limit.
   Fixed translations in (1.10) retain that same index.  No ultrafilter is
   used to manufacture `lambda`.
2. **Signed times.**  Theorem 2.2 uses absolute-value escape after a
   subsequence.  Both signs of every Koopman power are covered by mixing.
3. **Partial escape.**  Quotient escape is enough on `P_r`; not every remote
   coordinate must move.  The constant-role and moving-role marginals are
   separately product.
4. **Graph averages.**  Theorem 6.2 does not apply Theorem 2.2 directly to
   finite `Delta_g`.  Lemma 6.1 and lower-order mixing first put the limiting
   distribution in `C_r(T)`.
5. **Independent versus diagonal.**  Every occurrence of `E_pE_q` means the
   ordered Fubini coupling (3.4).  Equations involving the same `m` remain
   synchronized and are never replaced by a product ultrafilter.
6. **Quasi-stationarity.**  Compactness gives tight conditioned laws, not
   existence or uniqueness of a QSD.  Whenever a QSD exists, (5.7) gives
   strict leakage.  No unproved Yaglom convergence is used.
7. **Finite models.**  Period, memory, torus size, or the system itself
   changes across the finite families.  None is a fixed-system escaping
   counterexample.
8. **All finite orders.**  The only order-dependent input is that every
   proper marginal of the least-order cluster is product.  All subsequent
   escape, recurrence, and killed-kernel arguments work for arbitrary
   finite `r`.

### 10.3 Claims deliberately not made

* No theorem promotes an infinite sparse bad sequence to positive density,
  an IP set, a recurrent point, or a zero-leakage QSD.
* No operator norm, singularity norm, or entropy is asserted continuous at
  `Pi`; discontinuous moving-witness quantities can survive weak escape.
* No global Doob transform is identified with an off-diagonal sequence.
* No same-index doubled or inverse row is evaluated by an Ellis product.
* No multiple-mixing theorem and no counterexample to it is claimed.

The route is therefore closed as a recurrence-only argument.  Reopening it
requires a new theorem about the one-fixed-`T`, all-catalogue common-source
orbit map which rules out the sparse transient alternative in (9.1).
