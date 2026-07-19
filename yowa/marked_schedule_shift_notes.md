# R-101: marked schedule shifts and the loss of the literal graph at infinity

## 0. Outcome

Let `r=s+1` be a least failed mixing order and retain a homogeneous sign
witness

```text
G:X->{-1,+1},       integral G dmu=0,
q_j=product_(i=1)^s U^(d_i(j))G -> F weakly,
<G,F>!=0.                                                   (0.1)
```

The rows can be thinned so that every two sites in different tail rows are
far apart, every proper collection of the `s` **selector tracks** has the
full Bernoulli finite-window law, and

```text
<q_j,q_k> -> ||F||_2^2       as min(j,k)->infinity, j!=k.  (0.2)
```

For one role put

```text
E_(i,k)(x)_a=T^(d_i(k+a))x,       a in Z,
e_i(j)=d_i(j+1)-d_i(j),
(R_(i,k)z)_a=T^(e_i(k+a-1))z_(a-1).                      (0.3)
```

Then `E_(i,k)(x)` is fixed pointwise by `R_(i,k)`.  Moreover, with

```text
(C_(i,k)z)_a=T^(-d_i(k+a))z_a,                            (0.4)
```

one has `C_(i,k) R_(i,k)=B C_(i,k)`, where
`(Bz)_a=z_(a-1)`.  Thus every `R_(i,k)` is a literal gauge conjugate of the
Bernoulli coordinate shift on `(X^Z,mu^Z)`, while the gauge sends the
scheduled graph to the constant path `(...,x,x,...)`.

Random tail reindexing produces a shift-invariant process joining `Xi` on
`(X^Z)^s` such that

```text
Xi_I=(mu^Z)^I       for every proper I subsetneq {1,...,s},
E_Xi P_0P_a=||F||_2^2>0       (a!=0),                  (0.5)
```

where `P_a(z)=product_i G(z_(i,a))`.  In particular `Xi` has a nonconstant
shift-invariant full-coalition secret and every proper coalition is a
Bernoulli process.

The hoped-for rigidity implication would be immediate if the moving
`R_(i,k)` converged to fixed ergodic coordinate actions in a topology in
which their invariance passed to `Xi`: separate invariance under one
ergodic action in every role forces the product joining.  That passage is
false.  On the reference product law,

```text
U_(R_(i,k)) -> P_constants weakly, but not strongly,                  (0.6)
```

whereas the moving marginal

```text
nu_(i,k)=(E_(i,k))_*mu
```

is singular, is supported on `Fix(R_(i,k))`, and only converges weakly to
`mu^Z`.  The exact graph relation is stored in the forbidden pairing of a
moving weakly-null transformation with a moving singular law.

This is not merely a missing presentation.  An exact multi-track Bernoulli
construction below shows that arbitrary nonproduct proper-independent
limits can be approximated by joint laws whose role marginals are singular
fixed laws of arbitrary unequal `R_(i,k)`.  Hence product proper window
laws, a full secret, all literal moving invariances, and even superlacunary
or profinitely trivial schedule marks do not yield the hypotheses of the
fixed-action privacy theorem.  The only feature absent from the adversary
is the one-origin identity

```text
(E_(1,k)(x),...,E_(s,k)(x))      with the same x in every role.       (0.7)
```

Using (0.7) to upgrade weak marked convergence to a fixed standard action
would itself be an order-reduction theorem of the strength required in the
original problem.

## 1. A tail selection with process-level proper privacy

All assertions in this section use only mixing through order `s`, which is
available at a least failed order `r=s+1`.

Choose a countable bounded algebra `A` dense in `L^2(mu)`.  After passing to
a subsequence of the bad rows, still indexed by `j`, we may impose

```text
min |d_i(j)-d_h(l)| -> infinity
```

whenever `(i,j)!=(h,l)` and `min(j,l)->infinity`, as well as
`|d_i(j)|->infinity`.  In particular,

```text
|e_i(j)|=|d_i(j+1)-d_i(j)| -> infinity.                (1.1)
```

We impose two additional families of gliding-hump conditions.

### Lemma 1.1 (proper-track tail product laws)

The rows can be chosen so that, for every proper
`I subsetneq {1,...,s}`, every finite `A0 subset Z`, and every family of
bounded functions `f_(i,a)`,

```text
 integral product_(a in A0) product_(i in I)
          f_(i,a)(T^(d_i(k+a))x) dmu(x)
 -> product_(a in A0) product_(i in I) integral f_(i,a)dmu.           (1.2)
```

The assertion first holds on the chosen countable algebra and then for all
bounded measurable functions by `L^1` approximation.  Negative values of
`a` cause no issue once `k>max|a|`.

**Proof.**  At the stage at which a new row is chosen, let `b` be any one
of the finitely many products already formed from earlier selected rows.
For a proper role set `I`, lower-order mixing gives

```text
 integral b product_(i in I) f_i o T^(d_i(m)) dmu
 -> (integral b dmu) product_(i in I) integral f_i dmu.               (1.3)
```

Indeed the right side of the integral contains the fixed `b`-block and
`|I|` mutually separated moving blocks, hence at most
`|I|+1<=s` clusters.  Enumerate the algebra tests and require error at most
`2^(-j)` for the first `j` tests when selecting row `j`.  Peel off the
latest row of any fixed finite window and iterate (1.3).  The accumulated
error tends to zero with the least row index.  A diagonal enumeration and
bounded approximation prove (1.2).  Notice that this argument fails
exactly for `I={1,...,s}`: the old block plus the new full row has `s+1=r`
clusters.  QED.

### Lemma 1.2 (constant full-row Gram tail)

The same subsequence can satisfy

```text
 <q_j,q_k> -> ||F||_2^2
```

whenever `j!=k` and `min(j,k)->infinity`.

**Proof.**  Put `w_j=q_j-F`.  This sequence is weakly null.  When choosing
the new row require

```text
|<w_j,w_l>|<=2^(-j)       (l<j),                       (1.4)
```

in addition to the conditions of Lemma 1.1.  Also
`<w_j,F>->0`.  Expanding
`<F+w_j,F+w_k>` proves the claim.  QED.

Since mixing of order `s` evaluates the mean of one full remote row,
`integral q_jdmu->0`, and therefore `integral Fdmu=0`.  The hypothesis
`<G,F>!=0` gives `||F||_2>0`.

## 2. The literal scheduled graph and its twisted shifts

Extend the selected schedule arbitrarily to negative row indices; no tail
law below depends on that extension.  On `X^Z` use the right coordinate
shift

```text
(Bz)_a=z_(a-1).                                        (2.1)
```

For a tail origin `k`, define `E_(i,k)`, `R_(i,k)`, and `C_(i,k)` by
(0.3)--(0.4).

Equivalently, before recentering there is one literal schedule-tagged map

```text
(R_i z)_j=T^(d_i(j)-d_i(j-1))z_(j-1),
(C_i z)_j=T^(-d_i(j))z_j,                              (2.1a)
```

and `R_(i,k)=theta^k R_i theta^(-k)`, with the convention for `theta`
used in Section 3.  Thus the finite-stage action is genuinely fixed once
the entire schedule is retained; it becomes moving precisely when one
recenters at a random tail index in order to obtain stationary laws.

### Lemma 2.1 (exact fixed graph and gauge identity)

For every `x`, role `i`, and `k`,

```text
R_(i,k) E_(i,k)(x)=E_(i,k)(x),
C_(i,k)R_(i,k)=B C_(i,k),
C_(i,k)E_(i,k)(x)=(...,x,x,...).                       (2.2)
```

Every map in (2.2) is invertible.  Both `C_(i,k)` and `R_(i,k)` preserve
the reference product law `mu^Z`; hence `R_(i,k)` is conjugate to the
Bernoulli shift `B` on that reference space.

**Proof.**  At coordinate `a`,

```text
 T^(e_i(k+a-1)) T^(d_i(k+a-1))x=T^(d_i(k+a))x,
```

which is the first identity.  Also

```text
 T^(-d_i(k+a)) T^(e_i(k+a-1))z_(a-1)
 =T^(-d_i(k+a-1))z_(a-1).
```

This is the `a`th coordinate of `BC_(i,k)z`.  The last identity is
immediate.  Coordinatewise powers of `T` and coordinate permutations
preserve `mu^Z`.  QED.

Let

```text
nu_(i,k)=(E_(i,k))_*mu.                                (2.3)
```

Lemma 1.1 for a singleton role says

```text
nu_(i,k) -> mu^Z                                      (2.4)
```

on every finite cylinder.  Nevertheless
`nu_(i,k)(Fix(R_(i,k)))=1`.  In the nontrivial mixing case `mu` is
nonatomic; by the gauge identity, `Fix(R_(i,k))` corresponds to constant
paths, a `mu^Z`-null set.  Thus every `nu_(i,k)` is singular to its weak
limit.

### Lemma 2.2 (weak, not strong, collapse of the shifts)

On `L^2(mu^Z)`,

```text
U_(R_(i,k)) -> P_constants             in WOT.         (2.5)
```

The convergence is not strong on the centered subspace unless the system
is trivial.

**Proof.**  Take two tensor cylinders.  Under `R_(i,k)`, each output
coordinate uses one input coordinate.  Nonoverlapping input coordinates
factor under `mu^Z`.  At an overlap the relevant factor has the form

```text
integral f(T^(e_i(k+a))x)g(x)dmu(x),
```

which tends to `(integral f)(integral g)` by (1.1) and twofold mixing.
Tensor approximation gives (2.5).  Each `U_(R_(i,k))` is unitary, so a
nonzero centered vector keeps its norm while its weak limit is zero.  QED.

An especially transparent certificate of the missing joint continuity is

```text
h_k=U_(R_(i,k))^(-1)h ->0 weakly,
U_(R_(i,k))h_k=h                                      (2.6)
```

for every fixed centered `h in L^2(mu^Z)`; this follows by taking adjoints
in (2.5).  Equivalently, in graph-joining notation,

```text
Delta_(e_k)->mu tensor mu,
Delta_(e_k) o Delta_(-e_k)=Delta_0                    (2.7)
```

while composition of the weak limits is the product kernel.  Weak graph
convergence does not preserve cancellation of a moving inverse.

## 3. Random tail reindexing: exact finite laws and the surviving secret

Put

```text
Lambda_k=(E_(1,k),...,E_(s,k))_*mu in Prob((X^Z)^s).   (3.1)
```

Equivalently, under `Lambda_k` the coordinate `(i,a)` is
`T^(d_i(k+a))x` for one common `x`.  Let `theta` be the left selector
shift, `(theta z)_a=z_(a+1)`, simultaneously in every role.  The identity

```text
Lambda_(k+1)=theta_*Lambda_k                           (3.2)
```

is literal.  Hence every weak cluster point of

```text
Xi_N=N^(-1)sum_(k=N+1)^(2N) Lambda_k                  (3.3)
```

is `theta`-invariant.  It is enough to take projective limits on a
countable generating algebra; after replacing the standard space by a
compact metric Borel model this is ordinary weak convergence of
probability measures.

For every proper role set `I`, Lemma 1.1 gives

```text
Xi_I=(mu^Z)^I.                                        (3.4)
```

Define

```text
P_a(z)=product_(i=1)^s G(z_(i,a)).                    (3.5)
```

Then Lemma 1.2 gives, in every cluster point,

```text
E_Xi P_a=0,
E_Xi P_aP_b=||F||_2^2       (a!=b).                   (3.6)
```

Thus `Xi` is not `(mu^Z)^s`.

There is in fact an autonomous soft secret.  Let `I_theta` be the invariant
sigma-field and put

```text
H=E_Xi(P_0 | I_theta).                                (3.7)
```

The mean ergodic theorem and (3.6) give

```text
||H||_2^2=lim_N N^(-1)sum_(a=0)^(N-1)<P_0,P_a>
          =||F||_2^2>0.                               (3.8)
```

Moreover `sigma(H)` is independent of every proper role-process
sigma-field.  Indeed, for a bounded function `psi(H)`, its conditional
expectation on a proper role set is invariant under the Bernoulli shift on
the marginal (3.4), hence is constant by ergodicity.  This is exact privacy,
not only vanishing first correlation.

For each `k`, however, `Lambda_k` is supported on

```text
product_i Fix(R_(i,k))                                (3.9)
```

and is unchanged by applying `R_(i,k)` in any one role.  Formulae
(3.4), (3.6), and (3.9) are the strongest simultaneous finite-window,
privacy, secret, and literal-invariance data furnished by the schedule.

## 4. What fixed-action invariance would prove

The desired consequence is elementary once the actions stop moving.

### Lemma 4.1 (separate ergodic invariance kills a joining)

Let `(Omega,nu)` be a standard probability space.  For each
`i=1,...,s`, let `A_i` be an ergodic `nu`-preserving automorphism.  If a
probability `rho` on `Omega^s` has one-role marginals `nu` and is invariant
under

```text
Id x ... x A_i x ... x Id
```

for every `i`, then `rho=nu^s`.

**Proof.**  For bounded `f(x_i)` and `g(x_(-i))`, invariance permits the
replacement of `f` by every Cesaro average
`N^(-1)sum_(n<N)f o A_i^n`.  This average converges in `L^2(nu)` to
`integral f dnu`.  Conditioning `g` on `x_i` justifies the `L^2` limit and
shows that role `i` is independent of its complement.  Remove the roles
one at a time.  QED.

The same conclusion holds if the limiting operation in one role is the
independent-refresh Markov kernel.  Therefore, if (3.9) passed through
(3.3) to a fixed Bernoulli coordinate action, it would contradict (3.6)
and eliminate the least bad order.

It does not pass.  The exact identity at stage `k` is

```text
integral phi o R_(i,k) dLambda_k=integral phi dLambda_k.              (4.1)
```

Both the test and the singular measure move.  WOT convergence in Lemma 2.2
only controls a fixed test against the fixed reference law `mu^Z`; it gives
no estimate on (4.1).  Conjugating instead by `C_(i,k)` makes every action
the fixed shift `B`, but it sends every role marginal to the law of a
constant path and sends the one-origin joint graph to

```text
x |-> ((...,x,x,...),..., (...,x,x,...)).              (4.2)
```

Thus the fixed-action chart destroys Bernoulli privacy, while the privacy
chart has no fixed action.  This gauge tradeoff is exact.

## 5. Exact multi-track Bernoulli adversary to the compactness step

The failure in Section 4 occurs for arbitrary proper-independent secret
laws; it is not peculiar to a hypothetical bad transformation.

### Theorem 5.1 (fixed-singular approximation theorem)

Let `Omega` be compact metrizable, let `nu_(i,k)->nu` weakly, and let
`A_(i,k):Omega->Omega` be Borel maps such that

```text
nu_(i,k)(Fix(A_(i,k)))=1.                              (5.1)
```

Let `rho` be any probability on `Omega^s` with

```text
rho_I=nu^I          for every proper I subsetneq {1,...,s}.           (5.2)
```

Then there are probabilities `rho_k` on `Omega^s` satisfying

```text
(rho_k)_I=product_(i in I)nu_(i,k)   for every proper I,
rho_k(product_i Fix(A_(i,k)))=1,
rho_k ->rho weakly.                                      (5.3)
```

In particular every `rho_k` is separately invariant under all the moving
`A_(i,k)`.

**Proof.**  By Prokhorov's theorem choose a coupling `c_(i,k)` of `nu` and
`nu_(i,k)` whose two coordinates have distance tending to zero in
probability.  Disintegrate it as a kernel `K_(i,k)(y,dz)` from `nu` to
`nu_(i,k)`.  Sample `(y_1,...,y_s)` with law `rho`, and, conditionally on
it, sample the `z_i` independently with laws `K_(i,k)(y_i,.)`.  Call the
law of `z` by `rho_k`.  If `I` is proper, (5.2) says that the `y_i`,
`i in I`, are independent with law `nu`; applying independent rolewise
kernels gives the first identity in (5.3).  The second follows from (5.1).
More explicitly,

```text
integral K_(i,k)(y,Fix(A_(i,k)))dnu(y)=1,
```

so the integrand is one for `nu`-almost every `y`; every coordinate
`y_i` under `rho` has marginal `nu`, and a finite intersection gives the
claimed product support.  On that support each coordinate action is the
identity, which also proves the asserted separate invariance.
The coupling has `max_i d(y_i,z_i)->0` in probability, so uniform
continuity proves `rho_k->rho`.  QED.

Here is a fully explicit instantiation.  Let

```text
X={-1,+1}^Z,       mu=Haar,       T=the Bernoulli shift,
Omega=X^Z,         nu=mu^Z.                               (5.4)
```

Choose any schedules whose tail finite windows are mutually separated;
for example

```text
d_i(j)=i B_j,
B_(j+1)>B_j^2,
B_j is divisible by j!.                                 (5.5)
```

Then `nu_(i,k)=(E_(i,k))_*mu ->nu`, every
`nu_(i,k)` is supported on `Fix(R_(i,k))`, the increments for different
roles are unequal, and all increments are superlacunary.
For the convergence assertion, a finite cylinder uses finitely many
selector coordinates and finitely many Bernoulli coordinates inside each
copy of `X`; the corresponding integers `d_i(k+a)+t` are distinct for all
large `k`, so its law is eventually the required independent product law.

On the compact abelian group `Omega`, take independent Haar variables
`Z_1,...,Z_(s-1)` and an independent fair sign `H`, viewed as the constant
element of `Omega`, and set

```text
Z_s=H product_(i=1)^(s-1) Z_i.                         (5.6)
```

Let `rho` be the law of `(Z_1,...,Z_s)`.  Every proper role marginal is
`nu^I`, while

```text
product_(i=1)^s Z_i=H                                  (5.7)
```

is a nonconstant full-coalition secret.  Theorem 5.1 produces `rho_k`
with exact proper product marginals, exact invariance under all unequal
twisted schedule shifts, and `rho_k->rho`.

This adversary preserves precisely the topology, privacy, secret, and
moving-invariance assertions used in a proposed marked-limit proof.  It is
not a counterexample to multiple mixing: the role origins in `rho_k` are
coupled through separate kernels and do not have the single common origin
(0.7).

## 6. Why the usual schedule compactifications do not repair the passage

### 6.1 Discrete and one-point marks

Mark a recentered row by

```text
(e_i(k+a))_(i,a in finite window).                     (6.1)
```

In the discrete alphabet `Z`, (1.1) makes these laws non-tight.  In the
one-point compactification every finite window converges to the all-`infty`
mark (or to signed infinities after separating signs).  The evaluation map

```text
(n,x) |-> T^n x                                       (6.2)
```

has no deterministic continuous extension at infinity.  On functions its
only weak limit is the nonmultiplicative Markov projection `P_constants`.

### 6.2 WOT and graph-joining marks

The WOT compactification records `U^n->P_constants`; the joining
compactification records `Delta_n->mu tensor mu`.  Equations (2.6)--(2.7)
show that neither compactification retains multiplication, inverse
cancellation, or application to moving singular measures.  Keeping the
whole pair `(Delta_n,Delta_(-n))` records an algebraic cancellation which
is not continuous at its limit and therefore still does not define a
standard limiting automorphism.

### 6.3 Profinite and Bohr residues

The example (5.5) can be arranged so that every `e_i(j)` is eventually
divisible by each fixed integer.  Hence

```text
e_i(j)->0 in the profinite completion of Z,
|e_i(j)|->infinity in Z.                               (6.3)
```

If `n |-> U_T^n` extended continuously from the profinite completion, (6.3)
would give `U_T^(e_i(j))->I`; mixing gives WOT convergence to
`P_constants!=I`.  Thus the profinite mark preserves arithmetic residues
but is dynamically incompatible with a nontrivial mixing action.

Likewise a continuous extension from the Bohr compactification would make
every matrix coefficient almost periodic.  A centered mixing coefficient
tends to zero at integer infinity, while a nonzero almost-periodic sequence
cannot tend to zero there.  No nontrivial centered Koopman representation
has the required extension.

### 6.4 Ultrafilters and nonstandard marks

A hyperinteger schedule retains (2.2) internally, but every free-ultrafilter
WOT shadow of `U_T^n` is `P_constants`.  The moving vector identity
`U^nU^(-n)h=h` is external to that shadow.  Passing to a separable standard
factor therefore gives a Markov kernel rather than an invertible
measure-preserving action.  The fixed-action privacy lemma cannot be
applied to the internal action and then transferred without exactly the
missing joint-continuity theorem.

### 6.5 Random permutations and de Finetti tails

Randomizing or permuting the selector labels can make the proper tracks
exchangeable and can retain the invariant parity secret.  It does not
retain a fixed adjacency operation: the arrow from label `j` to `j+1`
uses the marked difference `e_i(j)`, and after a random permutation it is
a moving ordered-pair mark.  The Bernoulli law (5.6) is already fully
exchangeable in the selector coordinate and still admits the approximants
of Theorem 5.1.  Exchangeability therefore does not repair (4.1).

## 7. Quantifier and indicator audit

1. All schedule distances and increments are absolute; negative original
   times and either sign of an increment are allowed.
2. Lemma 1.1 controls every fixed finite selector window for every proper
   role set.  It does not claim full-role window independence.
3. The random tail construction is ordinary weak convergence of finite
   distributions, not density-one convergence of the original mixing
   assertion.  It is used only to test an intermediate compactness route.
4. Formula (3.6) is an ordinary nonzero indicator/sign correlation in the
   limit and proves that the limit is not product.  It does not by itself
   return a bad finite row with fewer roles.
5. Lemma 4.1 is a valid fixed-action theorem.  The unproved statement would
   be that the moving identities (4.1) produce its fixed actions.
6. Theorem 5.1 rules out deriving that statement from weak finite-window
   convergence, product proper marginals, full-secret recovery, and moving
   invariance alone.  Its approximants deliberately lack the one-origin
   off-diagonal identity; no counterexample to the conjecture is asserted.

## 8. Status

Literal schedule tags can be preserved in either of two exact ways:

```text
privacy coordinates:  proper marginals -> Bernoulli,
                      R_(i,k) moves and converges only weakly;

gauge coordinates:    R_(i,k) -> one fixed Bernoulli shift,
                      scheduled marginals -> constant-path laws.       (8.1)
```

No standard compactification considered here preserves both sides.  The
strongest surviving positive statement is Lemma 4.1: any mechanism that
does produce fixed ergodic coordinate invariances immediately kills the
secret.  The exact unresolved step is a one-origin, off-diagonal-specific
joint compactness theorem upgrading (4.1) despite singular moving graph
laws.  Theorem 5.1 shows that this step cannot follow from the complete
finite-window privacy and marked-invariance ledger; it must use additional
compatibility among all roles coming from their common point `x`.  Proving
such compatibility strong enough to pass the action would eliminate the
least failed order and is therefore theorem-strength.
