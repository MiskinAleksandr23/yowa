# R-069: stationary clocks, renewal scenery, and schedule capacity

## 0. Scope and verdict

Fix a mixing invertible probability automorphism `T`.  This branch asks
whether a bad separated `r`-point correlation of `T` can be placed, with a
nonvanishing coefficient, inside a two-point correlation of two fixed
bounded observables of one probability automorphism whose mixing follows
from twofold mixing of `T`.

There is a useful exact model.  A bilateral Bernoulli marker process is
decorated at each marker by an independent `mu`-distributed scenery seed.
During a long marker gap the same seed is reused, so a fixed destination
observable can contain any prescribed moving product of the `T`-orbit of
that seed.  For every prescribed separated tuple sequence one obtains one
invertible Bernoulli automorphism and fixed bounded `F,G` such that

```text
<F,G o S^(k_m)>=w_m c_m                                  (0.1)
```

exactly.  Arbitrary negative entries in the original tuples cause no
change.  The coefficient `w_m` is the stationary frequency of the marker
channel which spans the auxiliary lag.  It necessarily tends to zero.

The same loss is intrinsic to all regenerative implementations audited
here.  If an iid renewal block has length `L`, the probability that two
sites distance `k` use one scenery is

```text
b(k)=E[(L-k)_+]/E[L] -> 0.                               (0.2)
```

This is the Kac residual-life ledger, with no assumed rate.  Every bounded
dependence produced only by a common renewal block is at most a constant
times `b(k)`, even after arbitrary nonlinear processing or replication
inside the block.  Infinite-mean gaps do not repair the construction:
they do not admit a nontrivial stationary probability renewal process of
positive marker intensity.

There are three complementary capacity statements.

1. A stationary endpoint state cannot emit arbitrary escaping internal
   tuple shapes with nonvanishing probability.  In a two-block encoding of
   an `r>=3` tuple, one endpoint contains at least two tuple coordinates;
   exact matching forces a stationary integer-valued internal gap to tend
   to infinity, hence its channel probability tends to zero.
2. Disjoint schedule blocks obey a Bessel bound which is valid for arbitrary
   nonlinear bounded observables, not only linear sums of tags.  The
   schedule coefficients are `l^1`.  Coupling deeper and deeper nested
   product tails is killed by reverse-martingale convergence.
3. Exact complete code words of increasing length have uniformly vanishing
   probability in every nontrivial mixing stationary countable-alphabet
   process.  Globally coherent nested periodic phases instead form a finite
   or odometer factor and prevent mixing.

These results do not exclude every coherent construction.  The surviving
case is reuse through one non-regenerative common core, for example one
global `T`-scenery transported by an escaping stationary cocycle.  Such
skew products really are mixing.  However, their endpoint schedule
variables remain tight, while their path cocycle supplies only one additive
common translation.  Turning the latter into an arbitrary prescribed
`(r-1)`-parameter tuple is exactly the unconstructed nonlinear dilation.
The Bessel and martingale lemmas deliberately leave this common-core term
untouched rather than misclassifying it as another tag.

Thus R-069 gives an exact weighted bounded encoding and sharp no-go theorems
for stationary local-state, regenerative, orthogonal-block, and nested-tail
schedule channels.  It does not prove multiple mixing and does not claim a
universal impossibility for nonlocal coherent reuse.

## 1. Target and normalization

At a least failed order `r>=3`, after centering and passing to a subsequence,
one may assume that bounded `f_0,...,f_(r-1)` and integer tuples satisfy

```text
int f_i dmu=0,
n_0(m)=0,
D_m:=min_(i<j)|n_i(m)-n_j(m)| -> infinity,
c_m:=int_X product_(i<r) U^(n_i(m))f_i dmu -> c !=0.    (1.1)
```

Here `U^n f=f o T^n`.  Common translation gives `n_0=0` even when some
times are negative.  If the order of the times varies, there are only
finitely many ordering permutations and one works on each corresponding
subsequence.  None of the arguments below uses an ordering; only `D_m`
appears.

A successful clock construction would give an invertible mixing probability
automorphism `S`, fixed centered bounded `F,G`, auxiliary lags
`|k_m|->infinity`, and a fixed `lambda !=0` such that

```text
<F,G o S^(k_m)>=lambda c_m+o(1).                        (1.2)
```

An identity with `lambda=w_m->0` is not useful.  Mixing of `S` then says
only that a bounded correlation multiplied by an already vanishing number
tends to zero.

## 2. A genuine mixing skew clock and the endpoint-tightness theorem

Let `(Omega,P,sigma)` be an invertible mixing probability system and let
`a:Omega->Z` be measurable.  Define

```text
S_a(omega,x)=(sigma omega,T^(a(omega))x),               (2.1)
A_n(omega)=sum_(j=0)^(n-1)a(sigma^j omega),  n>0,       (2.2)
```

with the usual negative-time cocycle
`A_(-n)(omega)=-A_n(sigma^(-n)omega)`.  The law `P x mu` is exactly
invariant, and

```text
S_a^(-1)(omega,x)
 =(sigma^(-1)omega,T^(-a(sigma^(-1)omega))x).           (2.3)
```

**Lemma 2.1 (mixing random clock).**  If

```text
|A_n| -> infinity in probability as |n|->infinity,     (2.4)
```

then `S_a` is mixing.

**Proof.**  It is enough to use bounded clock functions and fiber simple
tensors.  For `Phi=alpha tensor f` and `Psi=beta tensor g`, the coefficient
is

```text
int_Omega conjugate(alpha(omega)) beta(sigma^n omega)
  <f,U^(A_n(omega))g> dP(omega).                        (2.5)
```

Split `f,g` into constants and centered parts.  The constant-constant term
mixes under `sigma`; the mixed terms are zero after fiber integration.  For
centered `f,g`, first choose `K` so that the fiber coefficient is uniformly
small on `|A_n|>=K`, and then use (2.4) on the complement.  Tensor density
and bounded approximation of the clock functions finish the proof.  The
same calculation applies for negative `n`.  QED.

For example, on a bilateral iid clock, increments in `{1,2}` give
`|A_n|>=|n|`.  This supplies an explicit invertible mixing extension of
every mixing `T`, with one global scenery point reused forever.

The most direct schedule observables in this extension are finite endpoint
clusters.  For a partition `[r]=I disjoint_union J`, write

```text
F(omega,x)=alpha(omega)
 product_(i in I) U^(p_i(omega))f_i(x),
G(omega,x)=beta(omega)
 product_(j in J) U^(q_j(omega))f_j(x),                (2.6)
```

where all `p_i,q_j` are finite integer-valued random variables.  Then
`G o S_a^k` has fiber sites

```text
A_k(omega)+q_j(sigma^k omega),   j in J.               (2.7)
```

The cocycle gives only a common translation to the destination cluster;
it does not change any of its internal gaps.

**Proposition 2.2 (stationary endpoint tightness).**  Let `E_(m,k)` be the
event that the sites in (2.6)--(2.7), up to one common translation and the
fixed assignment of the functions, equal the target sites `n_i(m)`.  Then,
uniformly in the auxiliary lag `k`,

```text
P(E_(m,k)) ->0.                                         (2.8)
```

The same holds for a finite sum of such monomials and for a random choice
among finitely many partitions of `[r]`.

**Proof.**  Since `r>=3`, one of `I,J` contains at least two indices.  If it
is `I`, put

```text
R_I(omega)=max_(i,i' in I)|p_i(omega)-p_i'(omega)|.
```

Matching the target implies `R_I>=D_m`.  Since `R_I` is finite almost
surely, `P(R_I>=D_m)->0`.  If the larger cluster is `J`, use the identically
distributed destination variable

```text
R_J=max_(j,j' in J)|q_j-q_j'|;
```

the common `A_k` cancels.  A finite union does not change the conclusion.
QED.

Consequently a literal target channel carried by `E_(m,k_m)` contributes at
most

```text
||alpha||_infinity ||beta||_infinity
 product_i||f_i||_infinity P(E_(m,k_m))=o(1).           (2.9)
```

This obstruction is independent of the mixing rate of either system.  It
also explains why making the accumulated clock very complicated does not
repair a local decoder: path accumulation can move the whole destination
cluster, but an arbitrary separated tuple has a diverging internal gap at
one endpoint.

Proposition 2.2 is scoped to literal finite-cluster decoding.  An identity
obtained by a nonlocal cancellation among infinitely many base functions is
not being silently put into this class.

## 3. Exact bounded encoding by Bernoulli renewal scenery

The following construction is the strongest positive result of the round.
It makes the schedule loss completely explicit.

Choose distinct positive auxiliary lags `k_m`.  On

```text
Omega=({0,1} x X x [0,1])^Z                            (3.1)
```

take the bilateral product law for which the first coordinate `M_j` is
Bernoulli with parameter `p in (0,1)`, the scenery seed `x_j` has law `mu`,
and `u_j` is uniform.  Let `S` be the bilateral shift.  It is an invertible
Bernoulli automorphism, hence mixing of all orders.  If desired, `S x T` is
a literal mixing extension of `T`; the observables below ignore the extra
factor.

Markers are the sites with `M_j=1`.  For a marker `j`, let

```text
L(j)=min{ell>=1:M_(j+ell)=1}.                           (3.2)
```

These are geometric renewal gaps.  Set `L_m=k_m+1`.  At a marker with
`L(j)=L_m`, declare the gap to have type `m` when `u_j<=rho_m`, where
`0<rho_m<=1` is arbitrary.  Distinctness of the `k_m` makes the type
unambiguous.  Filler gaps have no type.

For a site `t`, let `j(t)=max{j<=t:M_j=1}` and let its age be `t-j(t)`.
Almost surely these are finite.  Put

```text
P_m(x)=product_(i=1)^(r-1) U^(n_i(m))f_i(x),

F(omega)=1_{M_0=1} f_0(x_0),
G(omega)=sum_m 1_{the gap containing 0 has type m}
                  1_{age(0)=k_m} P_m(x_(j(0))).        (3.3)
```

At most one summand in `G` is nonzero, so

```text
||F||_infinity<=||f_0||_infinity,
||G||_infinity<=product_(i=1)^(r-1)||f_i||_infinity.   (3.4)
```

Both observables are fixed, even though `G` contains the entire prescribed
schedule.  Negative `n_i(m)` are legitimate because `T` is invertible.

**Proposition 3.1 (exact weighted bounded decoder).**  For every `m`,

```text
<F,G o S^(k_m)>=w_m c_m,
w_m=p^2(1-p)^(k_m) rho_m.                               (3.5)
```

**Proof.**  If the marker at zero begins a type-`m` gap, then there is no
new marker through time `k_m`, the age at time `k_m` is `k_m`, and the same
seed `x_0` occurs in both observables.  Their fiber product integrates to
`c_m`.  A different type in the same gap cannot contribute because the
`k_m` are distinct.  If a new marker occurs before time `k_m`, the seed used
by the shifted `G` is independent of `x_0`; its contribution is zero because
`int f_0 dmu=0`.  Finally,

```text
P(M_0=1,L(0)=k_m+1,u_0<=rho_m)
 =p^2(1-p)^(k_m)rho_m.                                  (3.6)
```

QED.

This is an actual fixed-bounded-observable encoding in one demonstrably
mixing probability system, but `w_m->0`.  Dividing `G` by `w_m` destroys
boundedness and, under two-block square-integrability, encounters the
Bessel estimate in Section 7.

The same model can be viewed dynamically as a random-restart scenery.  In
one marker gap the displayed process follows the finite orbit segment
`x,T x,T^2x,...`; at the next marker it refreshes to an independent
`mu`-point.  Formula (3.5) uses a moving product stored at the end of the
segment.  The restart is precisely what makes mixing elementary, and its
stationary frequency is precisely what attenuates the signal.

## 4. The Kac bridge bound and replication inside blocks

The geometric factor in (3.5) is not the relevant limitation.  General
finite-mean renewal gaps can decay arbitrarily slowly, but their bridge
probability always vanishes.

Let iid blocks `B_j` have a positive integer length `L_j`, auxiliary type
and code data, and an independent scenery seed `x_j~mu`.  Assume
`bar L=E L<infinity`.  The exact stationary discrete suspension is

```text
widehat Omega={(B,a):B in calB^Z, 0<=a<L(B_0)},

widehat P(H)=1/(bar L) E sum_(a=0)^(L_0-1)1_H(B,a),     (4.1)
```

with the invertible map

```text
theta(B,a)=(B,a+1),                 a+1<L_0,
theta(B,L_0-1)=(shift B,0).                            (4.2)
```

The sum in (4.1) proves invariance directly.  For an aperiodic roof law the
standard renewal theorem gives mixing; the geometric law of Section 3 is
already a Bernoulli realization and requires no renewal theorem.

**Lemma 4.1 (stationary bridge formula).**  For `k>=0`,

```text
widehat P(0 and k lie in one block)
 =b(k):=E[(L-k)_+]/E L ->0.                            (4.3)
```

**Proof.**  A block of length `L` has exactly `(L-k)_+` starting ages whose
translate by `k` remains in that block.  Insert this count in (4.1).
Dominated convergence, with dominating variable `L`, gives the limit.  QED.

Suppose two endpoint variables, bounded respectively by `M_F,M_G`, use a
common scenery only when their sites lie in one block.  Couple the model to
one in which the destination scenery is independently resampled.  The two
products differ only on the bridge event, and hence the entire scenery
dependence is bounded by

```text
2 M_F M_G b(k).                                         (4.4)
```

Using `4 M_F M_G b(k)` also bounds the corresponding centered covariance
without tracking the means.  This total-variation estimate is unaffected
by applying an arbitrary bounded nonlinear function to any number of
replicas stored inside the same block.

There is a useful schedule ledger.  If a type-`m` block contains `N_m(B)`
starting ages at which the two fixed endpoint rules realize schedule `m`
at lag `k_m`, then its stationary channel weight is

```text
w_m=E N_m(B)/E L,
N_m(B)<=(L-k_m)_+,
w_m<=b(k_m)->0.                                         (4.5)
```

Thus tiling one long word with many copies, using a majority vote, or
placing all earlier schedules inside every later word cannot beat Kac: a
typical stationary point must still lie in a block spanning `k_m`.

If block types are disjoint and type `m` has probability `q_m`, even the
cruder bound is informative:

```text
w_m<=q_m E[L 1_(type=m)]/(q_m E L),
sum_m E[L 1_(type=m)]/E L=1.                            (4.6)
```

In particular distinct occupation channels have summable stationary
weights.  Replicating type `m` at `N_m` disjoint ages costs
`q_mN_m/E L`, and finite mean forces the resulting channel weights to tend
to zero.

Finally, infinite mean is not a probability workaround.  A stationary
simple marker process on `Z` has intensity `alpha=P(M_0=1)`.  Its Palm mean
return time is `1/alpha` by Kac.  If `alpha=0`, then

```text
P(there is any marker)<=sum_(j in Z)P(M_j=1)=0.         (4.7)
```

Hence a nonempty stationary renewal process has positive intensity and
finite Palm mean gap.  A null-recurrent or transient monotone schedule can
have the desired long excursions only after leaving the category of
stationary probability clocks.

## 5. Countable positive recurrent clocks

The renewal ledger is the atom-return ledger for a positive recurrent
chain.  Let `(Z_n)` be an irreducible aperiodic positive recurrent Markov
chain on a countable state space, with stationary law `pi`, and use its
bilateral natural extension.  The path shift is invertible and mixing.  For
any state `o`,

```text
E_o tau_o=1/pi_o.                                       (5.1)
```

If an iid scenery is refreshed on every return to `o`, the excursions are
regeneration blocks.  In stationary time the probability that one
excursion bridges a lag `k` is

```text
B_o(k)=E_o[(tau_o-k)_+]/E_o tau_o ->0.                  (5.2)
```

All the bounds (4.4)--(4.5) apply verbatim.

There are two still simpler state-capacity observations.

* For disjoint state sets `A_m`, the stationary weights `pi(A_m)` are
  summable and hence tend to zero.
* If a schedule is specified by one of infinitely many distinct values of a
  state emission `phi(Z_n)`, its weights are atoms of the fixed stationary
  pushforward `phi_*pi` and hence tend to zero.  Moving the observation time
  does not change that distribution.

Overlapping complete path words do not evade rarity.

**Lemma 5.1 (uniform word rarity).**  Let `(Y_n)_(n in Z)` be a nontrivial
mixing stationary process on a finite or countable alphabet.  Then

```text
q_N:=sup_w P((Y_0,...,Y_(N-1))=w) ->0.                 (5.3)
```

**Proof.**  If `q_N` did not tend to zero, choose arbitrarily long words
whose probabilities are bounded below by `delta>0`.  At each fixed prefix
length there are at most `1/delta` such positive-mass prefixes.  A diagonal
subsequence therefore gives a one-sided infinite word `y` all of whose
prefix cylinders have mass at least `delta`.  Their decreasing intersection

```text
A={Y_j=y_j for every j>=0}
```

has positive mass.  Mixing gives
`P(A intersect sigma^(-n)A)->P(A)^2>0`, so for every sufficiently large
`n` the two prescribed futures are compatible.  Thus `y` has every
sufficiently large integer as a period.  Two consecutive such periods make
`y` constant.  For a constant future event, `A subset sigma^(-1)A` and the
two sets have equal mass, so `A` is invariant modulo null sets.  Ergodicity
then gives `P(A)=1`, making the coordinate process trivial, a contradiction.
QED.

Lemma 5.1 covers exact growing words even when the selected words at
successive scales are not nested.  A wildcard event of fixed positive mass
is not a complete word and is not claimed to be rare.  Such an event carries
only a common selector; distinguishing infinitely many schedules inside it
requires new innovations, which are governed by the martingale bounds in
Section 7.

## 6. Bernoulli additive clocks: affine motion or atom dilution

One possible response to endpoint tightness is to encode the schedule in a
path sum rather than in the endpoint state.  The simplest iid version has a
sharp dichotomy.

**Lemma 6.1 (concentration of an iid lattice clock).**  Let `xi_j` be iid
with law `rho` on `Z^d` and `C_n=sum_(j=0)^(n-1)xi_j`.  Either `rho` is a
point mass, in which case

```text
C_n=n a                                                   (6.1)
```

is one affine ray, or

```text
Q_n:=sup_(z in Z^d)P(C_n=z) ->0.                        (6.2)
```

**Proof.**  Choose `a_0` in the support and let `H` be the subgroup generated
by the differences of support points.  If `H={0}`, the law is a point mass.
Otherwise `H` is a nonzero free abelian group.  Regard `xi-a_0` as a law
`eta` whose support generates `H`.  On the compact dual of `H`, its Fourier
transform satisfies `|eta_hat(chi)|<1` except at the identity: equality in
the triangle inequality would make `chi` constant on the support, hence
trivial on `H`.  Fourier inversion gives

```text
sup_h eta^(*n)({h})
 <=int_(dual H)|eta_hat(chi)|^n dchi ->0                (6.3)
```

by dominated convergence.  QED.

Thus a bounded decoder which fires only when an iid accumulated vector
equals a prescribed schedule has weight at most `Q_(k_m)`.  A deterministic
clock has no dilution, but returns to the rank-one affine family.

Lemma 6.1 does not rule out averaging over a whole escaping tail of schedule
indices.  This is an important quantifier.  If `c_q->c`, a probability
distribution supported on `q->infinity` would retain the average `c` even
though every individual atom vanishes.  What is missing is an invariant
fiber action for which the random-walk endpoint `q` acts as the arbitrary
tuple shape `s_q`.  Relative powers of one global `T`-point give only the
additive common exponent; a product action loses the diagonal; moving among
the graph laws of the shapes requires a stationary law on an infinite
schedule orbit.  The next sections show why the standard tag and nested
implementations of that missing action lose their mass, but no conclusion
is asserted for an unknown coherent action.

## 7. Bessel capacity for arbitrary nonlinear schedule blocks

The Hilbert loss is not limited to observables written as linear sums of
tags.  It applies to any nonlinear bounded functions when only one
independent schedule block is shared at a time.

Let

```text
(Z,nu)=product_(m>=1)(Z_m,nu_m).                        (7.1)
```

For each `m`, let `Lambda_m` be a joining of two copies of `nu` in which the
pair of `m`-th blocks has an arbitrary joining `lambda_m`, while every other
block on both sides is mutually independent and independent of that pair.
For `F in L^2(nu)`, put

```text
P_mF=E(F|Z_m)-E F.                                      (7.2)
```

**Proposition 7.1 (nonlinear block Bessel bound).**  For fixed
`F,G in L^2(nu)`,

```text
int F(z)G(z')dLambda_m-EF EG
 =int P_mF(z_m)P_mG(z'_m)dlambda_m,                     (7.3)

sum_m |int F G dLambda_m-EF EG|
 <=||F-EF||_2 ||G-EG||_2.                              (7.4)
```

In particular the individual schedule coefficients tend to zero.

**Proof.**  Integrating all unshared coordinates gives (7.3).  The centered
one-coordinate subspaces are mutually orthogonal, and `P_m` is the
orthogonal projection onto the `m`-th such subspace.  Hence Bessel gives

```text
sum_m||P_mF||_2^2<=||F-EF||_2^2                        (7.5)
```

and similarly for `G`.  Apply Cauchy--Schwarz to the sum of the bounds
`||P_mF||_2||P_mG||_2`.  QED.

An arbitrary number `N_m` of replicas, a likelihood ratio, a threshold, or
a majority gate inside schedule block `m` is already included in the
single standard space `Z_m`.  Proposition 7.1 sees only the sensitivity of
the final fixed nonlinear observable to that whole block.  Grouping
disjoint families of coordinates into `Z_m` therefore rules out the usual
proposal `N_m approximately 1/w_m` for amplifying a rare marker event.

Nested product channels have an equally simple ledger.  Let

```text
calT_m=sigma(Z_j:j>=m).                                 (7.6)
```

Suppose a joining couples the two copies only through their `calT_m` tails
and makes the complementary coordinates independent.  Its centered
coefficient is at most

```text
||E(F|calT_m)-EF||_2 ||E(G|calT_m)-EG||_2 ->0,          (7.7)
```

because the independent product tail is trivial and reverse-martingale
convergence applies.  Thus putting schedule `m` deeper in a nested infinite
word does not help fixed observables.  Any fixed bounded nonlinear decoder
is approximable in `L^2` by a finite prefix; its sensitivity to a coupled
tail tends to zero.

The same statement has an abstract filtration form.  If `calF_m` is an
increasing filtration and schedule `m` is carried only by the martingale
innovation

```text
D_mF=E(F|calF_m)-E(F|calF_(m-1)),                       (7.8)
```

then the innovation energies are summable and the corresponding two-sided
coefficients are `l^1`.  This is the precise sense in which overlapping code
words may reuse their prefix but cannot give every new level a fixed amount
of bounded sensitivity.

There is one deliberate exception.  On

```text
C x product_m Z_m                                       (7.9)
```

the projections onto the common core `C` are not orthogonal as `m` varies.
The Bessel argument kills only the schedule petals; it leaves the core
coefficient.  If `C` is fixed by the clock, it is a nonmixing factor.  If it
is transported by a mixing action such as `T`, it is legitimate coherent
reuse, but making its one cyclic orbit perform the arbitrary schedule is
the original unresolved dilation problem.

## 8. Nested phases: compact factor or regenerative loss

A common hierarchical-marker proposal chooses a phase modulo every growing
period.  Its obstruction is exact.  Suppose for some `L>1` there is a
measurable phase

```text
theta:Omega->Z/LZ,
theta(sigma omega)=theta(omega)+1 mod L.                (8.1)
```

Then `theta` is a factor map onto a finite cyclic rotation.  That rotation
is not mixing, so neither is `sigma`.  Compatible phases modulo
`L_1|L_2|...` give the corresponding odometer factor; already the first
nontrivial finite quotient prevents mixing.

Thus a nested code with a globally coherent origin at every scale can reuse
schedule mass, but pays a compact clock factor.  Randomly refreshing the
phase in spatial cells removes the compact factor.  The cells are then
finite regeneration blocks, and the probability that one phase cell spans
lag `k` is exactly of the Kac form (4.3).  This gives a concrete dichotomy
for the usual nested-marker implementations:

```text
global coherent phase  -> nonmixing compact factor;
local refreshed phase  -> mixing, but bridge weight ->0.              (8.2)
```

Lemma 5.1 and Proposition 7.1 cover two less rigid versions.  Complete long
words themselves become rare in a mixing clock, while schedule information
placed only in successive tail innovations has vanishing `L^2` sensitivity.
A positive-mass intersection of partially specified nested events is a
common selector, not an infinite collection of free schedule channels; its
unresolved contribution belongs to the core (7.9).

## 9. Coherent scenery switching and the remaining tail-average loophole

Refreshing scenery makes the Kac proof transparent.  One can instead keep
one global `x` and use the renewal process only as a clock.  For example,

```text
S(omega,x)=(sigma omega,T^(a(omega))x)                 (9.1)
```

with `a>=1` is mixing by Lemma 2.1.  More generally `a` may count markers;
positive marker intensity and the ergodic theorem make its sums escape.
This is exact stationary coherent reuse, and it does not pay a probability
for retaining the same scenery.

It still does not enumerate arbitrary tuple shapes.  A fixed endpoint
cluster has stationary internal offsets and is blocked by Proposition 2.2.
The path cocycle adds one common exponent.  If the schedule index is a
local state of a positive recurrent clock, its distribution is tight.  If
it is the number of renewals since the first endpoint, it is a relative path
quantity tending to infinity, but the second endpoint alone has no
stationary absolute counter from which to recover it.  An absolute state
satisfying

```text
J(sigma omega)=J(omega)+1                               (9.2)
```

cannot have a probability distribution invariant under `sigma`.  Resets
restore positive recurrence and reintroduce (4.3); compactifying `J`
reintroduces Section 8.

The convergence `c_q->c` means that exact selection of one `q` is stronger
than necessary.  A conceivable decoder could average over many tail shapes
with total mass one.  The no-go results locate what such a decoder cannot
be:

* it cannot be a stationary local emission, whose law is tight;
* it cannot follow one surviving renewal excursion, whose bridge mass is
  `b(k)`;
* it cannot be a sum of escaping orthogonal or nested-tail schedule blocks,
  by (7.4) and (7.7);
* it cannot use an exact global nested phase in a mixing clock.

What remains is a genuinely nonlocal common-core map which sends the
escaping path cocycle to a probability distribution on the arbitrary graph
shapes while retaining the same `x`-diagonal.  Product fibers provide a
group action but lose that diagonal.  The graph laws retain it, but moving
among their infinite orbit has no invariant probability local-state clock.
Constructing a different invariant coherent action, and proving it mixing
without assuming the desired higher-order limit, is the first unresolved
assertion.  It is not supplied by stationary renewal theory.

## 10. Tests and sharp boundaries

1. **Geometric renewal.**  Section 3 gives the exact coefficient
   `p^2(1-p)^(k_m)rho_m c_m` in a bilateral Bernoulli system.  There is no
   hidden failure of invertibility, stationarity, or mixing.
2. **Heavy-tailed finite-mean renewal.**  Formula (4.3), rather than an
   exponential estimate, is the correct bound.  It may decay arbitrarily
   slowly, so no quantitative mixing rate has been inserted; it still tends
   to zero.
3. **Infinite-mean renewal.**  Kac and (4.7) show that the proposed stationary
   probability marker law does not exist except for the empty marker
   process.
4. **Countdown Markov chain.**  States `(type,age)` move deterministically
   through a block and choose a fresh iid type at its end.  Its stationary
   law is `pi(type=m,age=a)=q_m/E L` for `a<L_m`; positive recurrence is
   exactly `E L<infinity`.  The schedule-start weights and bridge tail are
   (4.5).  Adding a length-one filler makes the chain aperiodic and its
   natural extension mixing.
5. **Iid vector walk.**  A nondegenerate clock spreads every exact endpoint
   atom by Lemma 6.1; a degenerate clock moves on one affine ray.  This does
   not dispose of tail averages, which are recorded as the coherent gap.
6. **Many-copy amplification.**  Replicas inside one rare bridge remain
   supported on that bridge and obey (4.4).  Replicas assigned to disjoint
   schedule groups obey the nonlinear Bessel bound (7.4).  A nested infinite
   collection obeys (7.7) unless it leaves a common tail/core.
7. **Nested periodic markers.**  A consistent random shift of periods
   `L_m` is an odometer coordinate and is not mixing.  Refreshing those
   shifts locally returns to the Kac branch of the dichotomy.
8. **Arbitrary negative original times.**  The Bernoulli decoder stores
   `U^(n_i(m))f_i` directly, and the endpoint theorem uses only time
   differences.  No positivity or monotone ordering of the original tuple
   has been assumed.

## 11. Precise frontier

For the following well-defined classes, an unweighted bounded decoder is
ruled out:

* finite endpoint products with stationary integer offset emissions in an
  escaping-cocycle skew product;
* iid or positive recurrent regenerative scenery switches whose dependence
  is carried by a common finite excursion;
* distinct complete marker words of growing length in a nontrivial mixing
  finite/countable-alphabet clock;
* independent disjoint schedule blocks, including arbitrary fixed nonlinear
  processing and any finite or countable replication inside each block;
* deeper and deeper independent nested-tail blocks;
* globally phase-aligned periodic or odometer marker codes, because their
  clock is not mixing.

The exact first unresolved assertion is to build a stationary nonlocal
common-core action which simultaneously has all of the following:

1. one invariant probability law and one invertible transformation;
2. mixing proved from twofold mixing of `T` alone;
3. two fixed bounded observables;
4. an auxiliary one-parameter orbit whose conditional shape distribution
   escapes through the arbitrary prescribed tuple tail with total signed
   mass bounded away from zero; and
5. coherent reuse of the same base point, rather than product sceneries or
   orthogonal schedule tags.

The renewal and capacity lemmas show that this assertion cannot be obtained
by replacing an infinite deterministic counter with a positive recurrent
one, by making its words longer, or by nonlinear amplification of its rare
states.  Producing the remaining common-core action would be a new
theorem-strength dilation, not a routine stationary-clock construction.
