# R-389: adaptive entropy blocks and the sparse graph-span boundary

## 0. Verdict

Let `r>=3` be the least failed mixing order.  The Pinsker reduction is
valid, but only in its relative form: the extension over the Pinsker factor
is relatively `K` and relatively mixing of every fixed finite order.  It
replaces each fixed witness by its conditional expectation on the Pinsker
factor.  Hence a hypothetical least-order failure descends to a mixing
zero-entropy factor at the same order.  No claim that an arbitrary
positive-entropy mixing system is `K` is used.

For a finite generator `P` of the zero-entropy factor, let

```text
E_L=H_mu(P_[0,L)),
K_L=H_lambda(all r role blocks of length L),
Delta_L=rE_L-K_L.                                        (0.1)
```

Here `lambda` is a nonproduct proper-product cluster joining.  Every proper
role process is product, and the exact information ledger is

```text
0<=Delta_L<=E_L=o(L),                                    (0.2)
TC(Y_0^[L],...,Y_(r-1)^[L])=Delta_L,                     (0.3)
I(Y_A^[L];Y_(A^c)^[L])=Delta_L,                          (0.4)
H(Y_A^[L]|Y_(A^c)^[L])=|A|E_L-Delta_L.                  (0.5)
```

More generally, the conditional mutual information of disjoint nonempty
role sets `A,B` given `C` is zero if `A union B union C` is proper, and is
`Delta_L` if those sets exhaust all roles.  Since a nonproduct invariant
joining has a singular component relative to the ergodic product process,

```text
Delta_L increases to infinity,       Delta_L/L->0.        (0.6)
```

There is a genuine positive adaptive-diagonal theorem.  If `g_m` is the
minimum pairwise gap of the physical row, one can choose a deterministic
step function

```text
L_m->infinity,       L_m/g_m->0                           (0.7)
```

such that the full physical `r`-block law at length `L_m` is arbitrarily
close in total variation to the corresponding `lambda` block law at that
same moving length.  The tolerance can be below the Fannes scale.  Thus

```text
Delta_(m,L_m)=Delta_(L_m)+o(1)->infinity,                 (0.8)
```

while all proper role-block laws are asymptotically product.  This uses no
mixing rate: each length is frozen until all convergence and gap thresholds
for that length have passed.

The route stops after this lemma.  Let `D_m` be the span of the row and
`S_m=D_m+L_m` the hull length.  The one-source graph identity and proper
productness give

```text
(r-1)E_(L_m)-o(1)
 <=H_mu(P on union_i[p_i(m),p_i(m)+L_m))
 <=E_(S_m).                                               (0.9)
```

Zero entropy says `E_(S_m)=o(S_m)`, but the required sparse-block entropy
is already at most

```text
(r-1)L_m log|P|=o(S_m).                                  (0.10)
```

Thus the source window spanning the huge gaps can carry all proper-product
names at zero entropy.  To contradict (0.9) one would need a comparison
such as `E_(S_m)<(r-1)E_(L_m)`, or a uniform finite-cylinder mixing rate;
neither follows from `E_N/N->0`.  The ratio contains two uncontrolled
zero quantities and the diverging scale `S_m/L_m`.

Hard and noisy zero-entropy quasigroup joinings realize the exact finite
information ledger.  Mixing rank-one processes can delay remote decoding
beyond arbitrary schedules; mixing zero-entropy horocycle-type systems have
finite generators and rich sparse names; a Bernoulli extension over a
zero-entropy Pinsker base shows why positive entropy must first be removed.
None supplies a one-`T` bad row.  The strongest result is (0.7)--(0.9), not
a least-order descent.

---

## 1. The exact Pinsker/relative-`K` reduction

Let `(X,mu,T)` be an invertible automorphism of a standard Lebesgue
probability space and let `mathcal P=Pi(T)` be its completed Pinsker factor.
No ergodicity, mixing, finite-entropy, or rate hypothesis is needed for the
factor theorem itself.  Its precise statement is: for every fixed finite
`q`, every fixed bounded `f_1,...,f_q`, and every signed array satisfying

```text
min_(i!=j)|n_i(m)-n_j(m)|->infinity,                    (1.0)
```

one has

```text
|| E(product_(i=1)^q U^(n_i(m))f_i | mathcal P)
   -product_(i=1)^q U^(n_i(m))E(f_i|mathcal P) ||_2 ->0.  (1.1)
```

This is relative mixing of all finite orders over the Pinsker factor.  The
functions and the arity are fixed before `m` varies; no uniformity over a
growing partition or a changing function is asserted.

Here is a quantified proof audit.  The base `mathcal P` has entropy zero.
If `mathcal C` is an invariant intermediate factor with zero entropy
relative to `mathcal P`, the entropy addition formula gives
`h(T on mathcal C)=0`; maximality of the Pinsker factor then forces
`mathcal C=mathcal P` modulo null sets.  Thus the relative Pinsker algebra
of the extension `X -> X_mathcalP` is just the base, and the relative
Rokhlin--Sinai theorem makes the extension relatively `K`.

The uniform relative-`K` mixing lemma makes the conditional covariance of
one fixed bounded finite-relative-past test with an arbitrary unit-bounded
sufficiently remote relative-future test tend to zero in `L^1`, uniformly
in the latter test.  Approximate the fixed `f_i` by finite relative-window
tests, sort the times, and peel off the left endpoint successively.  Under
(1.0) every adjacent ordered gap tends to infinity, so the finitely many
uniform covariance errors tend to zero and give the `L^1` version of
(1.1).  The difference is uniformly bounded; hence

```text
||D_m||_2^2<=||D_m||_infinity ||D_m||_1->0,             (1.1a)
```

which proves the displayed `L^2` claim.  If the ordering changes, a
hypothetical bad subsequence has a further subsequence with one fixed
ordering; subtracting its earliest signed time commutes with conditional
expectation on the invariant `mathcal P` and preserves the norm.  This
proves (1.1) for arbitrary signed rows under exactly (1.0).  It is not an
extra `K` hypothesis on `T`.

Suppose `T` is mixing through order `r-1` and a fixed centered tuple
`f_0,...,f_(r-1)` has a nonzero separated order-`r` limit.  Put

```text
g_i=E(f_i|mathcal P).                                     (1.2)
```

Integrating (1.1) shows that the `g_i` retain the same limiting defect.  In
particular they are not all zero.  Factors inherit every already known
lower mixing order.  If the Pinsker factor mixed at order `r`, (1.1) would
then imply order-`r` mixing for the original fixed tuple, a contradiction.
Therefore the Pinsker factor is mixing through order `r-1`, fails at order
`r`, and its factor transformation has

```text
h_(mu_mathcalP)(T_mathcalP)=0.                            (1.3)
```

After replacing the system by that factor, write simply `h_mu(T)=0`.

This argument does not assert that every positive-entropy mixing system is
`K`.  If `mathcal P` is trivial, the relative theorem says a `K` system has
no such least-order defect.  In general the obstruction may live in a
nontrivial zero-entropy Pinsker factor.

A nontrivial aperiodic zero-entropy factor has a finite generator by the
finite-generator theorem; fix one and call it `P`.  If one works with a
countable coding instead, first choose a finite subpartition and a finite
orbit window detecting the fixed defect.  Every entropy below is then
finite, and an increasing finite-code diagonal gives the same conclusion.

The fixed defect really can be retained in a finite `P`-name.  If the
projected witnesses have common bound `M`, approximate each `g_i` by a
bounded function `a_i` measurable in one fixed finite two-sided `P`-window,
with `||g_i-a_i||_1<=eta` and `||a_i||_infinity<=M`.  Uniformly in every
time tuple,

```text
| integral product_i U^(n_i)g_i-integral product_i U^(n_i)a_i |
 <=r M^(r-1)eta.                                         (1.4)
```

Choose `eta` below the original defect margin and translate the common
finite local window into `[0,L_0)`.  Hence one fixed finite block table,
not a tuple-dependent observable, already detects the top defect.

---

## 2. The stationary cluster and its exact information ledger

After a finite-permutation subsequence and common translation, write

```text
0=p_0(m)<p_1(m)<...<p_(r-1)(m),
g_m=min_(i<j)(p_j(m)-p_i(m))->infinity.                   (2.1)
```

This normalization loses no negative configuration: sort the arbitrary
signed tuple first and subtract its earliest entry.  Put

```text
lambda_m=(T^(p_0(m)),...,T^(p_(r-1)(m)))_*mu.             (2.2)
```

On a countable generating algebra, pass to a subsequence such that
`lambda_m->lambda` and the fixed defect survives.  Then

```text
(T^(times r))_*lambda=lambda,
(pi_J)_*lambda=mu^J       for every proper J subset [r],
lambda!=mu^r.                                               (2.3)
```

The first assertion is diagonal invariance.  The second uses the known
mixing order `|J|<=r-1` with fixed tests.  Applying the complete two-sided
`P`-name map shows that every proper family of role **processes** consists
of independent copies of the source process.

Let

```text
P_[0,L)=join_(t=0)^(L-1)T^(-t)P,
E_L=H_mu(P_[0,L)),
K_L=H_lambda(join_(i<r)pi_i^(-1)P_[0,L)),
Delta_L=rE_L-K_L.                                        (2.4)
```

For every proper `J`,

```text
H_lambda(Y_J^[L])=|J|E_L.                                (2.5)
```

Subadditivity and projection to `r-1` roles give

```text
(r-1)E_L<=K_L<=rE_L,
0<=Delta_L<=E_L.                                         (2.6)
```

For finite alphabets,

```text
Delta_L
 =D_KL(Law_lambda(Y_[r]^[L]) || Law_mu(P_[0,L))^(tensor r))
 =TC_lambda(Y_0^[L],...,Y_(r-1)^[L]).                    (2.7)
```

It follows immediately that for every nonempty proper `A subset [r]`,

```text
I(Y_A^[L];Y_(A^c)^[L])=Delta_L,
H(Y_A^[L]|Y_(A^c)^[L])=|A|E_L-Delta_L.                  (2.8)
```

There is also a complete conditional-mutual-information formula.  Let
`A,B,C` be pairwise disjoint, with `A,B` nonempty.  Then

```text
I(Y_A^[L];Y_B^[L]|Y_C^[L])
 =0,          A union B union C subsetneq [r],
 =Delta_L,   A union B union C=[r].                       (2.9)
```

In the first case all displayed roles lie in one proper product process.
In the second, expand CMI into the four entropies; the first three role
sets are proper and (2.5) leaves `rE_L-K_L`.

Zero entropy gives

```text
E_L/L->0,       Delta_L/L->0.                            (2.10)
```

The sequence `Delta_L` is nondecreasing by data processing.  It is in fact
unbounded for a generating `P`.  Let `Q` be the product law of the `r`
complete role processes.  It is ergodic because `T^(times r)` is mixing.
In the Lebesgue decomposition of the invariant `lambda`-process relative
to `Q`, any absolutely continuous density is invariant and hence constant.
Since `lambda!=Q`, there is a nonzero singular component, so

```text
D_KL(lambda_process||Q)=infinity.                         (2.11)
```

For a zero-entropy finite generator, the one-sided future name generates
the whole invertible process: `H(P|P_[1,infinity))=h(T,P)=0`, and shifting
this identity recovers every past symbol.  Monotone convergence of relative
entropy on `P_[0,L)` therefore gives

```text
Delta_L increases to infinity.                           (2.12)
```

The divergence is absolute but sublinear; it supplies no positive
information rate.

---

## 3. A rate-free adaptive block diagonal

For the physical row define the length-`L` role names

```text
Y_(i,m)^[L]=(P(T^(p_i(m)+t)x))_(0<=t<L),
nu_(m,L)=Law_mu((Y_(i,m)^[L])_(i<r)).                    (3.1)
```

For each fixed `L`, convergence of the joining on the finite partition
`P_[0,L)` gives

```text
||nu_(m,L)-nu_(infinity,L)||_TV ->0,                     (3.2)
```

where `nu_(infinity,L)` is the `lambda` block law.  This statement is not
uniform in `L`.

### Theorem 3.1 (slow adaptive diagonal with entropy control)

There is a deterministic integer sequence `L_m` such that

```text
L_m->infinity,       L_m/g_m->0,                         (3.3)
||nu_(m,L_m)-nu_(infinity,L_m)||_TV ->0,                 (3.4)
|H(nu_(m,L_m))-H(nu_(infinity,L_m))|->0.                 (3.5)
```

It may be chosen so that

```text
Delta_(m,L_m):=rE_(L_m)-H(nu_(m,L_m))->infinity,          (3.6)
```

and every proper role marginal is product in total variation up to `o(1)`.
Consequently all formulas (2.8)--(2.9) hold for the physical moving blocks
with an additive `o(1)` error.

#### Proof

Choose increasing lengths `ell_j` such that

```text
Delta_(ell_j)>=j.                                         (3.7)
```

Let `q=|P|`.  Choose `epsilon_j downarrow0` so fast that the finite-alphabet
Fannes modulus obeys

```text
omega_j:=epsilon_j r ell_j log q+h_2(epsilon_j)<=1/j.    (3.8)
```

For each fixed `ell_j`, (3.2) supplies a threshold after which the total
variation distance is at most `epsilon_j`.  Since `g_m->infinity`, enlarge
that threshold so that

```text
g_m>=j ell_j                                             (3.9)
```

thereafter.  Make the resulting thresholds
`M_1<M_2<...` strictly increasing.  For

```text
M_j<=m<M_(j+1),       set L_m=ell_j.                     (3.10)
```

Define `L_m` arbitrarily for the finitely many `m<M_1`.

Then `L_m/g_m<=1/j`, proving (3.3), and (3.4) follows from the chosen
threshold.  The alphabet of the full block has at most `q^(rL_m)` points,
so Fannes' inequality gives (3.5) from (3.8).  Since each physical role
marginal has entropy exactly `E_(L_m)`,

```text
|Delta_(m,L_m)-Delta_(L_m)|<=omega_j,                    (3.11)
```

which proves (3.6).  Marginalization contracts total variation; applying
Fannes to every one of the finitely many role subsets proves the last
claim.  QED.

No mixing modulus was selected.  The construction simply holds the block
length fixed until convergence at that length is already valid.  The
choice is sequence- and system-dependent and can grow arbitrarily slowly.
It is a genuine simultaneous diagonal, not the iterated statement
“first `m`, then `L`.”

Any fixed top cylinder correlation is also preserved.  Choose its finite
role windows inside `[0,L_0)` after a common translate.  For
`L_m>=L_0`, it is a marginal of (3.4), so its physical value remains within
`o(1)` of the nonzero `lambda` value.  Thus the adaptive construction does
not lose the original witness while making the information defect diverge.

### 3.1 Countable codings

If only a countable generator is fixed, choose increasing finite
subpartitions `P^(j)` and lengths `ell_j` which detect KL defect at least
`j`.  At stage `j`, freeze the finite alphabet and apply (3.2), Fannes, and
(3.9).  Defining the stage as in (3.10) gives a moving finite code with the
same conclusions.  What is not obtained is one finite alphabet whose block
entropy represents an infinite-entropy factor; no such assertion is needed
for the fixed defect.

---

## 4. The one-source graph-span entropy ledger

Let

```text
D_m=p_(r-1)(m)-p_0(m),       S_(m,L)=D_m+L,
F_(m,L)=union_(i<r)(p_i(m)+[0,L)).                       (4.1)
```

The graph parametrization gives the exact identity

```text
H(nu_(m,L))
 =H_mu(join_(n in F_(m,L))T^(-n)P).                      (4.2)
```

The sparse set `F_(m,L)` lies in one interval of length `S_(m,L)`, while
each individual role block is a factor of the full name.  Hence

```text
E_L<=H(nu_(m,L))<=min(rE_L,E_(S_(m,L))).                 (4.3)
```

Along Theorem 3.1's diagonal, projection to any `r-1` roles and the proper
product approximation improve the lower bound to

```text
(r-1)E_(L_m)-o(1)
 <=H(nu_(m,L_m))
 =rE_(L_m)-Delta_(m,L_m)
 <=E_(S_m),                                               (4.4)
```

where `S_m=S_(m,L_m)`.  Formula (4.4) is the strongest direct entropy
constraint supplied by synchronized graph origin.

Zero entropy does not contradict it.  Since `D_m>=g_m` and
`L_m/g_m->0`,

```text
L_m/S_m->0.                                               (4.5)
```

For a `q`-symbol generator,

```text
(r-1)E_(L_m)/S_m
 <=(r-1)L_m log q/S_m ->0.                               (4.6)
```

The zero-entropy upper bound says only

```text
E_(S_m)/S_m->0.                                          (4.7)
```

Thus both sides of (4.4), normalized by the physical hull, vanish.  The
proper-product blocks occupy zero density in that hull, so even maximal
entropy on the sparse union is compatible with zero KS entropy.

To compare (4.6) and (4.7) without normalization one would need control of

```text
E_(S_m)/E_(L_m)
 =[E_(S_m)/S_m]/[E_(L_m)/L_m] * [S_m/L_m].               (4.8)
```

The numerator and denominator in the first ratio both tend to zero with no
comparison between them, while the final factor tends to infinity.  Zero
entropy gives no upper bound on (4.8).  Subadditivity and decreasing entropy
increments do not repair this:
an admissible concave sublinear profile such as `E_N asymp sqrt N` has
`E_S/E_L->infinity` whenever `L=o(S)`.

In particular, the hoped-for inequality

```text
E_(S_m)<(r-1)E_(L_m)                                     (4.9)
```

is not a consequence of zero entropy.  Nor may one use fixed-`L` mixing
uniformly for `P_[0,L_m)`: Theorem 3.1 obtained convergence only by choosing
`L_m` after all the individual thresholds, and it yields (4.4), not (4.9).

### 4.1 Total correlation is large absolutely and negligible on the span

The adaptive top information satisfies

```text
Delta_(m,L_m)->infinity,
Delta_(m,L_m)/L_m->0,
Delta_(m,L_m)/S_m->0.                                    (4.10)
```

The first statement is (3.6).  The second follows from
`Delta_(m,L_m)<=E_(L_m)+o(1)=o(L_m)`; the third follows from (4.5).
Thus adaptive hardening produces unbounded pure-top information but still
zero density both in the role block and in the graph span.  Shannon,
Shearer, Han, and conditional-mutual-information inequalities see exactly
the consistent finite law (2.5)--(2.9) and cannot change this density
ledger.

---

## 5. Remote prediction at zero entropy has the opposite quantifier

For a finite generator `P` of an invertible zero-entropy system, define

```text
mathcal F_N^+=sigma(P o T^n:n>=N).                         (5.1)
```

The entropy identity used after (2.11) gives, for every `N`,

```text
mathcal F_N^+=mathcal B       mod mu.                      (5.2)
```

Indeed the symbol at time `N-1` is measurable from its future; iterating
backward recovers every earlier symbol.  Hence for every finite-valued
`Z`, cutoff `N`, and `epsilon>0`, there is a finite `M>=N` and a decoder
measurable from `P_[N,M]` whose error is below `epsilon`.

There is no bound on `M-N`.  The valid order is

```text
cutoff N fixed -> enlarge the decoding window until it succeeds.          (5.3)
```

To fit a prescribed physical gap one needs the reverse, uniform assertion
that a successful window exists before the next role block.  Zero entropy
does not give it.  Mixing through order `r-1` only proves that a decoder
using a fixed bounded number of remote time clusters cannot predict a fixed
nonconstant variable with positive advantage.  It therefore forces active
support to grow, exactly the direction which makes (5.3) less compatible
with a fixed gap.

This explains why Theorem 3.1 succeeds without producing a decoder.  It
waits as long in `m` as the chosen finite block requires.  It does not show
that the zero-entropy future reconstruction of one role fits inside a
window selected from the geometry of the same row.

There is a sharp one-fixed-system stress.  In a nonatomic mixing-of-all-
orders zero-entropy system with finite generator, choose independent fair
bits `B,R_1,...,R_(s-1)` as measurable functions and set

```text
Z_i=R_i                    (i<s),
Z_s=B+R_1+...+R_(s-1) mod 2.                              (5.4)
```

Using (5.2) successively, approximate each `Z_i` from a disjoint remote
interval, with arbitrarily prescribed gaps between the intervals.  The
full parity with `B` tends to one and every proper subfamily tends to the
uniform product law.  The interval endpoints and decoder functions move,
and they can be forced beyond any prescribed support-complexity schedule.
This is compatible with (4.6): finitely many independent bits in a very
long sparse hull have zero entropy density.  It is not a fixed-observable
off-diagonal row and hence is not a multiple-mixing counterexample.

---

## 6. Exact and structural stress tests

### 6.1 Zero-entropy quasigroup and noisy-XOR stationary joinings

Put `s=r-1`, choose a prime `q>s`, and take nonzero
`c_1,...,c_s in F_q` with `sum_i c_i=1`.  Let

```text
X_1,...,X_s iid uniform in F_q,
N independent with law kappa,
X_0=sum_(i=1)^s c_iX_i+N.                                (6.1)
```

Give every role the rotation `R(x)=x+1`.  The coefficient sum makes (6.1)
invariant under `R^(times r)`.  Every proper role marginal is product: if
`X_i` is omitted, its missing uniform summand makes `X_0` uniform and
independent of the retained roles.

Every nonempty temporal block of one role is determined by its initial
phase.  Thus

```text
E_L=log q,
K_L=(r-1)log q+H(kappa),
Delta_L=log q-H(kappa)                                   (6.2)
```

for every `L`, and (2.8)--(2.9) hold exactly.  If
`kappa=delta_0`, every role is a deterministic quasigroup function of its
complement.  If `kappa` is nonuniform with full support, the top defect is
positive but every complementary deterministic common factor is trivial.
Both systems have zero temporal entropy.  They show that the entropy/CMI
ledger alone distinguishes neither hard from noisy top dependence nor a
fixed lower-order statistic.

Finite rotations are not mixing and cannot have separated off-diagonal
product marginals: powers recur modulo `q`.  The same ledger can be placed
on an odometer, but compactness again makes graph limits graphs.  These are
tests of the entropy inference, not forged one-`T` counterexamples.

### 6.2 Arbitrarily slow finite-generator and rank-one processes

The diagonal in Theorem 3.1 depends on the full collection of convergence
thresholds for the partitions `P_[0,ell_j)`.  Qualitative mixing gives no
upper bound on those thresholds in terms of `ell_j`, and zero entropy gives
no upper bound on the remote decoding endpoint in (5.3).  Cutting-and-
stacking/rank-one constructions can place the next informative tower scale
beyond any previously prescribed schedule while retaining zero entropy and
mixing.  Restricted-growth examples similarly have growing finite-window
decoders with no compact template.

Thus no universal formula such as `L_m=L(g_m)` follows from the hypotheses.
The existence theorem is necessarily tailored to the selected cluster
sequence.  Slow systems do not refute it; they explain why its step lengths
may be arbitrarily long and why it cannot be turned into a uniform graph-
span inequality.

At the level of entropy profiles, zero entropy permits widely different
sublinear growth.  Profiles comparable to a power `N^beta`, `0<beta<1`,
are fully compatible with all subadditivity/concavity inequalities and make
`E_S/E_L` diverge for every `L=o(S)`.  The proof uses only that such a
profile is not excluded by entropy axioms; the rank-one stress supplies the
corresponding absence of a universal dynamical rate.

### 6.3 Horocycle-type zero-entropy Lebesgue-spectrum coding

The time-one map of a classical compact horocycle flow is mixing of all
orders, has zero entropy and countable Lebesgue spectrum, and admits a
finite generator.  For each fixed block partition and fixed number of
roles, all-order mixing permits sparse translates which are as close to
product as desired.  Their span can be taken arbitrarily larger than the
blocks, so the joint sparse-name entropy is nearly additive while its
entropy per unit hull length is zero.

This stress rules out the intuition that a zero-entropy finite coding must
have spectrally or geometrically simple sparse names.  Absolute-continuous
spectrum and excellent fixed-cylinder mixing still provide no uniform rate
for a growing `P_[0,L_m)` and no comparison of the two zero quantities in
(4.8).  The horocycle map is mixing of all orders, so it is not a bad-row
example.

### 6.4 Positive-entropy extensions over Pinsker

Let `S` be a mixing zero-entropy system and let `R` be Bernoulli.  Then

```text
T=S times R                                                (6.3)
```

is mixing and has positive entropy, its Pinsker factor is the `S` factor,
and the extension over that factor is relatively Bernoulli, hence relative
`K`.  Any correlation or stationary role-joining test depending only on
`S` survives unchanged in `T`, while a product generator for `T` has a
linear Bernoulli entropy term.

Therefore applying a raw positive-entropy block budget before conditional
projection can only swamp the zero-entropy defect.  Equation (1.1) first
removes the relative-`K` part and retains the fixed defect on Pinsker.  This
is the exact reduction; it neither assumes all positive-entropy mixing
systems are `K` nor concludes that a nontrivial zero-entropy Pinsker factor
is impossible.

---

## 7. Signed rows, all orders, and the first failed inequality

All information formulas depend only on role subsets, so they hold for
every finite `r`.  Sorting a signed tuple uses one of finitely many temporal
orders; after a subsequence it is fixed, and common translation gives
(2.1).  Blocks may instead be centered around each `p_i(m)`; their lengths,
disjointness condition, entropy, and diagonal proof are unchanged up to an
irrelevant factor of two.  No one-sided mixing hypothesis is introduced.

The strongest legal chain of implications is

```text
least-order defect
 -> exact relative-Pinsker projection to a zero-entropy factor
 -> nonproduct stationary proper-product process joining
 -> Delta_L increasing to infinity but Delta_L=o(L)
 -> tailored L_m=o(g_m) preserving all finite information identities
 -> graph-span lower bound (r-1)E_(L_m)-o(1)<=E_(S_m).     (7.1)
```

The desired contradiction would require one of

```text
E_(S_m)/E_(L_m)<r-1,
a mixing modulus uniform for the moving partition P_[0,L_m),
or a zero-entropy decoder whose endpoint is o(g_m).        (7.2)
```

None follows from zero entropy or relative `K`.  The first failed numerical
inference is

```text
E_N/N->0 and L_m/S_m->0
   => E_(S_m)=o(E_(L_m)),                                 (7.3)
```

which is false even at the level of admissible sublinear entropy profiles.
The first failed dynamical inference is exchanging the convergence
`m->infinity` for each fixed block with a growing block chosen independently
of its convergence thresholds.  Theorem 3.1 avoids that exchange by a slow
diagonal, but then yields only the compatible inequality (4.4).

---

## 8. Registry verdict

R-389 is completed as a positive diagonal lemma and a negative entropy
descent audit.  The valid Pinsker reduction is (1.1)--(1.3).  The exact
total-correlation, entropy, and CMI ledger is (2.5)--(2.12).  The new
rate-free result is Theorem 3.1: a deterministic `L_m->infinity` with
`L_m=o(g_m)` preserves the full moving block law at the Fannes scale and can
make its top information defect diverge while all proper role blocks become
product.

The decisive remaining inequality is (4.4).  Proper-product sparse names
need only `o(S_m)` entropy because their physical density in the graph hull
is zero.  Zero entropy supplies the same `o(S_m)` upper scale and no
comparison to `E_(L_m)`.  Remote-tail determinism has an uncontrolled
window endpoint; slow rank-one systems, horocycle coding, stationary hard
and noisy quasigroups, and positive-entropy relative-`K` extensions all
stress the exact missing uniformity.  No fixed lower-order correlation or
least-order induction is obtained.
