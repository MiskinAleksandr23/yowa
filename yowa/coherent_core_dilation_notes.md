# R-083: coherent common-core dilations and graph-bundle gauge collapse

## 0. Scope and verdict

Fix a mixing invertible probability automorphism `T` and a prescribed bad
separated tuple sequence.  R-069 left open one deliberately nonregenerative
possibility: keep one global `T`-point forever, let a random-walk or
permutation cocycle move a fixed endpoint decoder through an escaping tail of
schedule indices, and average the corresponding bad correlations.  The
individual endpoint atoms may tend to zero while their total tail mass is
one, so neither a renewal bridge estimate nor an atom-by-atom Bessel estimate
addresses this proposal.

There is an exact algebraic obstruction for the natural graph-bundle class.
Represent the common point by the graph field

```text
Delta_p(x)_c=T^(p(c))x,                                (0.1)
```

where `c` ranges over a countable schedule/role set.  Let the clock act by a
permutation of the graph coordinates followed by coordinatewise powers of
`T`.  If this action preserves an invariant probability carried on one
common-core graph, then its coordinate twists are necessarily

```text
a(c)=b+p'(c)-p(rho(c)).                                (0.2)
```

After the graph is trivialized by its anchor, the entire skew/groupoid
extension is just the scalar cocycle

```text
(omega,x) |-> (sigma omega,T^(b(omega))x).             (0.3)
```

Iteration makes the consequence especially transparent:

```text
A_n(c)+p_omega(rho_n(c))
   =B_n+p_(sigma^n omega)(c).                          (0.4)
```

The raw source coordinate `rho_n(c)` may be a random-walk endpoint supported
on schedule indices tending to infinity, and every one of its atoms may tend
to zero.  Its arbitrary shape value in (0.4) is canceled exactly by the
accumulated twist `A_n(c)`.  What survives is one common scalar translation
`B_n` and the stationary endpoint graph.

If all coordinate twists are forbidden, (0.2) instead says that the graph
potential changes by one constant along every permutation orbit.  A
one-generator orbit is therefore affine.  Thus the proposed mechanism has a
sharp dichotomy:

```text
arbitrary graph schedule + invariant common core
       -> coboundary twists -> exact schedule cancellation;

untwisted permutation + invariant common core
       -> affine schedule only.                        (0.5)
```

This obstruction is nonregenerative and makes no rarity estimate.  It
applies to arbitrary bounded endpoint observables, not only graph cylinders,
because the graph trivialization is a measure-space conjugacy.  It also
gives an explicit test model: an iid `{1,2}` random walk visits only tail
indices and has maximal endpoint atom `O(n^(-1/2))`; the uniquely compatible
twisted graph action is nevertheless conjugate to `sigma x T`, and the
random schedule cancels pathwise.

The theorem does not classify every conceivable common-core dilation.  It
rules out cocycles into coordinate permutations and coordinatewise actions
on graph-shape fields, including their coinduced and random-walk versions.
A surviving construction would have to use a nonlinear common-core action
which is not a graph-bundle gauge transformation, or a measure-valued fiber
which cannot be trivialized by one anchor.  Proving such a construction
mixing from twofold mixing of `T` remains theorem strength.

## 1. The target and the tail-average loophole

At a least failed order `r>=3`, normalize the first time to zero and choose
centered bounded functions so that

```text
n_0(m)=0,
min_(i!=j)|n_i(m)-n_j(m)| -> infinity,
c_m=int_X product_(i<r) f_i(T^(n_i(m))x)dmu(x) -> c!=0.
                                                               (1.1)
```

R-069 showed that a decoder which selects one exact schedule atom with
weight `w_m` only gives `w_m c_m`, and stationary local schedule states are
tight.  Exact selection is stronger than necessary.  If probability laws
`pi_N` satisfy

```text
pi_N({m>=M})->1 for every fixed M,                     (1.2)
```

then bounded convergence on the tail gives

```text
sum_m pi_N(m)c_m ->c.                                  (1.3)
```

No lower bound on an individual atom of `pi_N` is needed.  The present note
therefore tests a clock path endpoint `Q_N` for which

```text
Q_N->infinity in probability,
sup_m P(Q_N=m)->0,                                     (1.4)
```

while a fixed endpoint coordinate is transported to the graph row encoding
`(n_i(Q_N))_(i<r)`.

The obstruction below does not dispute (1.3).  It shows that the invariant
common-core action never presents `c_(Q_N)` to the two fixed endpoints: the
same equation which preserves the common graph cancels `n_i(Q_N)` before
the correlation is evaluated.

## 2. Common-core graph bundles

We first record the exact measurable model.  Let `(Omega,P,sigma)` be an
invertible probability system, let `C` be a nonempty countable set, and let

```text
p:Omega x C -> Z                                       (2.1)
```

be measurable.  For each `omega`, define

```text
Delta_omega:X->X^C,
(Delta_omega x)_c=T^(p(omega,c))x.                     (2.2)
```

Choose one anchor `c_* in C`.  On the image of `Delta_omega`, the inverse is

```text
x=T^(-p(omega,c_*))(Delta_omega x)_(c_*).              (2.3)
```

Thus `Delta_omega` is a measurable probability-space isomorphism from
`(X,mu)` to its graph law

```text
lambda_omega=(Delta_omega)_*mu.                        (2.4)
```

The graph-bundle probability is

```text
nu(domega,dy)=P(domega)lambda_omega(dy).               (2.5)
```

It is supported on one common `T`-point in every fiber; it is not the product
law on `X^C`.

Let `rho_omega` be a measurable permutation of `C`, and let
`a(omega,c)` be integer valued.  The most general coordinate-permutation/
power map of this type is

```text
(R_omega y)_c=T^(a(omega,c))y_(rho_omega(c)),          (2.6)

widehat S(omega,y)=(sigma omega,R_omega y).            (2.7)
```

Each `R_omega` preserves the product law `mu^C`, but product-law invariance
is not relevant to coherent reuse.  We ask when it transports the graph law
`lambda_omega` to `lambda_(sigma omega)`.

We use the following elementary consequence of mixing.

**Lemma 2.1 (essential freeness).**  If `T` is a nontrivial mixing
automorphism, then

```text
mu({x:T^k x=x})=0                                      (2.8)
```

for every nonzero integer `k`.

**Proof.**  The fixed set of `T^k` is `T`-invariant, so ergodicity gives
measure zero or one.  In the latter case `T^k=Id` almost surely.  For a set
`A` of measure strictly between zero and one,
`mu(A intersect T^(-jk)A)=mu(A)` for every `j`, contrary to mixing.  QED.

## 3. The gauge-collapse theorem

**Theorem 3.1 (graph-bundle gauge collapse).**  In the setting of Section 2,
the following are equivalent.

1. For almost every `omega`,

   ```text
   (R_omega)_*lambda_omega=lambda_(sigma omega).        (3.1)
   ```

2. There is a measurable integer-valued `b(omega)` such that, for every
   `c in C`,

   ```text
   a(omega,c)+p(omega,rho_omega(c))
      =b(omega)+p(sigma omega,c).                       (3.2)
   ```

When these conditions hold, `widehat S` preserves `nu`, and the map

```text
Iota(omega,x)=(omega,Delta_omega x)                    (3.3)
```

is a probability-space conjugacy between `widehat S` and the scalar skew
product

```text
S_b(omega,x)=(sigma omega,T^(b(omega))x).              (3.4)
```

In particular, all coordinate-permutation data are a gauge choice on the
common-core probability space.

Because `sigma` is an invertible factor and the conditional laws in (2.5)
are unique, global invariance `widehat S_*nu=nu` is itself equivalent to
(3.1).  Thus the theorem characterizes invariant graph-bundle probability,
not an extra fiberwise hypothesis.

**Proof.**  Direct substitution gives

```text
(R_omega Delta_omega x)_c
 =T^(a(omega,c)+p(omega,rho_omega(c)))x.                (3.5)
```

If (3.2) holds, then

```text
R_omega Delta_omega x
 =Delta_(sigma omega)(T^(b(omega))x),                  (3.6)
```

which proves (3.1), invariance, and the conjugacy.

Conversely, put

```text
q_c=a(omega,c)+p(omega,rho_omega(c)),
p'_c=p(sigma omega,c).                                 (3.7)
```

Condition (3.1) says that the graph laws of
`x |->(T^(q_c)x)_c` and `x |->(T^(p'_c)x)_c` agree.  Project to coordinates
`c,d`.  Under the first graph law the second coordinate is a fixed power
`T^(q_d-q_c)` of the first; under the second it is `T^(p'_d-p'_c)`.  Equality
of the two graph measures implies equality of these two powers almost
everywhere.  Lemma 2.1 gives

```text
q_d-q_c=p'_d-p'_c.                                    (3.8)
```

Therefore `q_c-p'_c` is independent of `c`; call it `b(omega)`.  Choosing
the fixed anchor `c_*` makes `b` measurable and proves (3.2).  QED.

There is also a fiberwise-free group version.  Let a countable group
`Gamma` act freely by probability automorphisms on `X`, replace the integer
potential `p(omega,c)` by `g(omega,c) in Gamma`, and let the coordinate map
use labels `alpha(omega,c) in Gamma`.  Graph preservation is equivalent to

```text
alpha(omega,c)g(omega,rho_omega(c))
 =g(sigma omega,c)b(omega)                             (3.9)
```

for one `b(omega) in Gamma`, and the graph-bundle action is conjugate to
the core cocycle `x |->b(omega)x`.  Equation (3.9) is the noncommutative
gauge identity; no abelian Fourier argument is involved.

Even without the coordinate formula (2.6), the anchor (2.3) shows that every
fiber-preserving automorphism of this graph bundle is conjugate to a
measurable cocycle `V_omega in Aut(X,mu)`.  Thus a graph-shape groupoid never
creates a second common-core degree of freedom.  The content of Theorem 3.1
is that coordinate permutations and coordinatewise `T`-actions force
`V_omega=T^(b(omega))`.  Allowing an arbitrary `V_omega` is a genuine
enlargement, but then its invariance and mixing properties no longer follow
from the advertised permutation/coinduction construction or from twofold
mixing of `T`.

## 4. Iteration and exact cancellation of a tail schedule

For `n>0`, put

```text
B_n(omega)=sum_(j=0)^(n-1)b(sigma^j omega).            (4.1)
```

Let `rho_omega^((n))` be the source-coordinate permutation and
`A_n(omega,c)` the accumulated coordinate twist defined by

```text
(R_(sigma^(n-1)omega)...R_omega y)_c
 =T^(A_n(omega,c))y_(rho_omega^((n))(c)).              (4.2)
```

Iterating the conjugacy (3.6) yields both

```text
widehat S^n Iota(omega,x)
 =Iota(sigma^n omega,T^(B_n(omega))x),                 (4.3)
```

and the raw-coordinate identity

```text
A_n(omega,c)+p(omega,rho_omega^((n))(c))
 =B_n(omega)+p(sigma^n omega,c).                       (4.4)
```

This is the promised exact cancellation.  A random walk in the permutation
group may send `c` to a schedule coordinate whose potential is an arbitrary
large integer.  In the invariant common-core law, the accumulated twist is
its negative coboundary plus the one scalar `B_n`.

For fixed endpoint coordinates `c_1,...,c_s`, subtracting (4.4) gives

```text
[A_n(c_i)+p(omega,rho_n(c_i))]
 -[A_n(c_j)+p(omega,rho_n(c_j))]
 =p(sigma^n omega,c_i)-p(sigma^n omega,c_j).            (4.5)
```

The path endpoint has disappeared from every internal gap.  The right side
has one fixed stationary distribution.  In particular, for

```text
R(omega)=max_(i,j)|p(omega,c_i)-p(omega,c_j)|,          (4.6)
```

stationarity gives, uniformly in `n`,

```text
P(max internal endpoint gap>D)=P(R>D)->0.              (4.7)
```

This is not an atom-mass estimate.  The schedule endpoint may be completely
diffuse over an escaping tail; its shape is removed algebraically before
the stationary endpoint law is read.

## 5. An explicit random-walk tail model

We now make every quantifier in the tempting construction concrete.  Extend
the prescribed shapes arbitrarily from positive indices to all `m in Z`,
and write

```text
p(m,i)=n_i(m),       0<=i<r,       p(m,0)=0.           (5.1)
```

Let

```text
C=Z x {0,...,r-1}.                                    (5.2)
```

On the bilateral Bernoulli shift

```text
Omega={1,2}^Z,
xi_j(omega)=omega_j,                                  (5.3)
```

put

```text
Q_n=sum_(j=0)^(n-1)xi_j.                              (5.4)
```

Then `Q_n>=n`, and the binomial local bound gives

```text
sup_q P(Q_n=q)=2^(-n)binom(n,floor(n/2))=O(n^(-1/2)). (5.5)
```

Thus the endpoint is entirely in the schedule tail and every atom vanishes.

Let the one-step coordinate permutation be

```text
rho_omega(m,i)=(m+xi_0(omega),i),                     (5.6)
```

and choose the twists forced by (3.2), with `b=1`:

```text
a(omega,(m,i))
 =1+p(m,i)-p(m+xi_0(omega),i).                        (5.7)
```

On the graph law

```text
y_(m,i)=T^(p(m,i))x,                                  (5.8)
```

define

```text
(R_omega y)_(m,i)
 =T^(a(omega,(m,i)))y_(m+xi_0(omega),i).              (5.9)
```

Substitution gives the pathwise identity

```text
(R_omega Delta_p x)_(m,i)
 =T^(1+p(m,i))x
 =(Delta_p(Tx))_(m,i).                                (5.10)
```

Consequently the graph-bundle automorphism is conjugate to

```text
(omega,x)|->(sigma omega,Tx).                          (5.11)
```

It is an invertible mixing probability automorphism because both factors
are mixing.  Thus there is no defect in invariance, invertibility, or the
mixing proof.

After `n` steps the fixed row `(0,i)` has raw source row `(Q_n,i)`, but

```text
(R_omega^((n))y)_(0,i)
 =T^(n+p(0,i)-p(Q_n,i))y_(Q_n,i).                     (5.12)
```

On the common graph this is

```text
(R_omega^((n))Delta_p x)_(0,i)=T^(n+p(0,i))x.         (5.13)
```

The hoped-for `n_i(Q_n)` appears once from the source graph coordinate and
once with the opposite sign in the invariant twist.

For example, take the fixed graph cylinders

```text
F(y)=f_0(y_(0,0)),
G(y)=product_(i=1)^(r-1)f_i(y_(0,i)).                  (5.14)
```

Their time-`n` fiber sites are

```text
p(0,0),
n+p(0,1),...,n+p(0,r-1),                              (5.15)
```

not

```text
0,n_1(Q_n),...,n_(r-1)(Q_n).                          (5.16)
```

The construction therefore tests exactly the tail-average loophole and
fails it by an identity, despite (5.5).

## 6. Why omitting the twists gives only affine schedules

Suppose first that `p` and `rho` are deterministic and no coordinate twists
are allowed.  Equation (3.2) becomes

```text
p(rho(c))-p(c)=b                                      (6.1)
```

with the same integer `b` for every coordinate.  Hence

```text
p(rho^n(c))=p(c)+nb.                                  (6.2)
```

Along each orbit of the one generator, the potential is affine.  If
`C=Z x {0,...,r-1}` and `rho(m,i)=(m+1,i)`, then

```text
p(m,i)=d_i+mb.                                        (6.3)
```

All role differences `p(m,i)-p(m,j)=d_i-d_j` are fixed; the graph shape
does not change at all.

For the random walk of Section 5, an untwisted invariant graph would require

```text
p(m+s,i)-p(m,i)=b_s                                   (6.4)
```

for every step `s` in the support.  Since `1` is in the support,
`p(m,i)=d_i+mb_1`, and consistency forces `b_s=s b_1`.  Randomizing the
permutation does not enlarge the shape family.

Arbitrary schedules can therefore be installed in the potential `p` only
by installing their discrete derivative in `a`.  That derivative telescopes
as (4.4).  This proves the dichotomy (0.5).

## 7. Coinduction and group actions

The same calculation audits coinduction.  Let a countable group `H` act on
a countable coordinate set `C`, and consider a coordinate-twisted action

```text
(R_g y)_c=T^(kappa(g,c))y_(g.c).                       (7.1)
```

with the usual cocycle identity needed for `R_gR_h=R_(gh)`.  Suppose the
common graph

```text
y_c=T^(p(c))x                                          (7.2)
```

is invariant.  Theorem 3.1, applied to each `g`, gives integers `b(g)` with

```text
kappa(g,c)+p(g.c)=p(c)+b(g).                           (7.3)
```

The action law and essential freeness imply

```text
b(gh)=b(g)+b(h).                                       (7.4)
```

Thus `b:H->Z` is a homomorphism, and the restriction of the entire
coinduced action to the common graph is conjugate to

```text
x |->T^(b(g))x.                                       (7.5)
```

For a one-generator subgroup, `b(g^n)=n b(g)`.  Coinduction has only two
relevant invariant laws:

* on the product law `mu^C`, coordinate displacement can prove mixing, but
  the coordinates are independent and there is no common source point;
* on a one-core graph law, all coordinate displacement is gauge and the
  action collapses to the homomorphism (7.5).

The compatible-root coinduction of R-074 belongs to the first branch.  It
is a valid mixing product extension and retains a chosen diagonal coordinate
for integer powers, but it does not turn arbitrary graph rows into one
stationary common-core schedule.  Replacing its product law by a graph law
triggers (7.3)--(7.5).

For a cocycle of random group elements over a base, the same proof gives a
scalar cocycle `b(omega)` rather than a homomorphism.  Its accumulated value
is `B_n`; the random group endpoint may escape in many directions, but its
action on the invariant common core is still only `T^(B_n)`.

## 8. Mixing and arbitrary bounded decoders

The gauge theorem is not restricted to coordinate monomials.  The map
`Iota` in (3.3) is a probability-space isomorphism.  Every fixed bounded
observable `widehat F` on the graph bundle pulls back to one fixed bounded
function

```text
F(omega,x)=widehat F(omega,Delta_omega x),             (8.1)
```

and similarly for `widehat G`.  Hence

```text
<widehat F,widehat G o widehat S^n>_(L^2(nu))
 =<F,G o S_b^n>_(L^2(P x mu)).                         (8.2)
```

There is no nonlinear graph decoder left outside the scalar skew product.

For completeness, if `sigma` is mixing and

```text
|B_n|->infinity in probability                         (8.3)
```

as `|n|->infinity`, then `S_b` is mixing using only twofold mixing of `T`.
For simple tensors the centered fiber coefficient is

```text
int_Omega conjugate(alpha(omega))beta(sigma^n omega)
 <f,U_T^(B_n(omega))g>dP(omega).                       (8.4)
```

Choose `K` so that the last inner product is small for `|B_n|>=K`, and use
(8.3) on the complement.  Constants are handled by mixing of `sigma`, and
tensor approximation finishes the proof.

Suppose a proposed graph-bundle decoder claimed, for centered fixed
observables and some `k_N->infinity`,

```text
<widehat F,widehat G o widehat S^(k_N)>
 =sum_m pi_N(m)c_m+o(1),                              (8.5)
```

where `pi_N` satisfies the tail condition (1.2).  The right side tends to
`c!=0` by (1.3).  If the claimed extension is mixing, the left side tends
to zero.  Theorem 3.1 identifies the failure before invoking that
contradiction: the coordinate formula actually contains the canceled
expression (4.4), so (8.5) is not a valid computation for the invariant
graph law.

If `b=0`, the common core is fixed and is a nontrivial invariant factor.  If
`b` is a coboundary, a fiber gauge change again produces a fixed common-core
factor.  An escaping `B_n` gives the legitimate mixing branch, but only the
single additive translation already audited in R-069.

## 9. Stationary graph states versus path endpoints

There are two ways to name a schedule, and neither supplies the missing
tail average in this class.

1. **Absolute endpoint state.**  If the graph potential or row label is part
   of the probability state at time `n`, it has the same stationary law at
   every `n`.  Every probability law on a countable shape family is tight.
   A fixed decoder therefore cannot have its absolute schedule distribution
   escape through all tails.

2. **Relative path endpoint.**  A random-walk displacement such as `Q_n`
   can satisfy (1.4).  It is not an absolute stationary state.  Acting with
   it on independent product coordinates loses the common point; acting
   with it on a common graph forces the gauge identity (4.4) and cancels its
   shape.

One may try to store an absolute origin `J` so that the endpoint can recover
the relative displacement.  Exact covariance would require

```text
J(sigma omega)=J(omega)+xi_0(omega)                    (9.1)
```

with an escaping sum.  No probability distribution on an infinite
translation orbit is invariant.  Compactifying the origin creates a compact
factor; making it positive recurrent makes the absolute state tight.  The
new point here is that adjoining all graph coordinates does not evade this
origin problem: on a common-core graph their transition functions are the
gauge coboundary (3.2).

## 10. Exact boundary of the obstruction

The following class is now exhausted.

* The fiber is a countable family of `T`-orbit coordinates of one common
  point, possibly with a clock-dependent graph potential.
* The clock acts through arbitrary coordinate permutations or a cocycle of
  such permutations.
* Each coordinate is additionally acted on by a power of `T`, or more
  generally by a label in a free common-core group action.
* The invariant probability is carried on the corresponding common-core
  graph bundle.
* Endpoint observables are arbitrary fixed bounded measurable functions.

Within this class, graph preservation is equivalent to the gauge equation
(3.2)/(3.9), the action is conjugate to a scalar core cocycle, and an
escaping schedule endpoint cancels exactly.  Pure permutations without the
gauge correction preserve only affine graph potentials.

The result does not rule out:

* a nonlinear map of one core which is not generated by coordinatewise
  actions and permutations;
* a fiber law which coherently superposes graph measures but has no
  measurable anchor trivialization;
* a nonstandard limiting object whose graph-origin tag survives although
  no standard countable graph bundle represents it; or
* an additional identity derived from the actual off-diagonal orbit which
  couples the clock path to the core beyond a skew/groupoid action.

Any such proposal must give its invariant probability explicitly and prove
mixing without using the desired higher-order conclusion.  The random-walk
model of Section 5 is the adversarial test: merely distributing total mass
over tail schedule indices is not enough.  The construction must avoid both
product-fiber loss of the diagonal and graph-fiber gauge cancellation.

## 11. Final status

R-069's coherent-common-core loophole is closed for permutation, twisted
permutation, groupoid, and coinduced graph-shape actions.  The obstruction
is exact one-generator consistency:

```text
arbitrary moving shape = graph potential,
invariance correction  = its coboundary,
iteration               = telescoping cancellation.   (11.1)
```

A probability-preserving random-walk endpoint can visit the prescribed tail
with total mass one and vanishing atoms, and the resulting extension can be
invertible and mixing.  But on the invariant common graph it reads only one
affine scalar `T`-cocycle.  Reopen this route only with a common-core
dilation outside graph-bundle gauge actions, together with an independent
proof of its mixing.
