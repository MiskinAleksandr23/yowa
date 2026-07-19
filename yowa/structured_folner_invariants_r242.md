# R-242: structured Folner almost-invariants and the continuous-band boundary

## 0. Outcome

Let `r=s+1>=3` be a least failed order, let `T` be mixing, and suppose that

```text
Phi_m(x)=(x,T^(d_(1,m))x,...,T^(d_(s,m))x),
Delta_m=(Phi_m)_*mu -> lambda,
delta_m=min_(i!=j)|d_(i,m)-d_(j,m)| -> infinity              (0.1)
```

after the harmless normalization `d_(0,m)=0`.  Assume that the invariant
sigma algebra

```text
I=Inv(lambda,T^(tensor r))                                    (0.2)
```

is nontrivial.  R-229 supplies fixed bounded real centered functions `f_i`
such that, with

```text
F(x_0,...,x_s)=product_(i=0)^s f_i(x_i),
a=int F d lambda,
h=E_lambda(F-a|I),
beta=||h||_2^2>0,                                             (0.3)
```

the invariant component is seen by a pure full tensor.

This note records the exact spectral content of the resulting source
vectors.  Put

```text
v_m=product_(i=1)^s U^(d_(i,m))f_i,
a_m=int f_0 v_m dmu,
H_m=f_0v_m-a_m,
q_(m,L)=A_L H_m,
A_L=L^(-1)sum_(k=0)^(L-1)U^k.                                (0.4)
```

Choosing `L_j` first and the graph stage `m_j` afterward gives bounded
centered vectors `q_j=q_(m_j,L_j)` with

```text
q_j ->0 weakly,
||q_j||_2^2 ->beta,
||U^kq_j-q_j||_infinity <=2|k| sup_m||H_m||_infinity/L_j,     (0.5)
```

for every fixed `k`.  Their spectral measures satisfy

```text
sigma_(q_j) -> beta delta_1 weakly.                            (0.6)
```

The unaveraged measures have the different exact limit

```text
sigma_(H_m) -> sigma_(F-a,lambda),
sigma_(F-a,lambda)({1})=beta.                                 (0.7)
```

Every finite-stage measure `sigma_(H_m)` is Rajchman and atomless.  The atom
in the limiting measure is created only after changing the graph row.  By
taking the graph stage late
enough, its mass may be squeezed into a prescribed arc much narrower than
`1/L_j`; this is a choice of diagonal, not a uniform estimate.

There is one genuine strengthening beyond generic amenable
almost-invariance.  The remote block has the fixed convolution limit

```text
tau=sigma_(f_1)*...*sigma_(f_s),
sigma_(v_m) ->tau.                                            (0.8)
```

Its whole stationary process converges on every fixed finite window to the
pointwise product of `s` independent copies of the fixed `f_i` processes.
Every source-space weak limit `v` of `v_m` satisfies

```text
sigma_v<=tau.                                                 (0.9)
```

The component selector improves this to a fixed **continuous overlap**, not
to an atom.  Along the same slow diagonal put

```text
p_j=f_0q_j.                                                   (0.10)
```

Then

```text
sigma_(p_j) ->beta sigma_(f_0),                               (0.11)
```

and the cross-spectral measures of `(p_j,v_(m_j))` converge to a measure
`zeta` with

```text
zeta(T)=beta,
|zeta(A)|^2<=beta sigma_(f_0)(A) tau(A).                       (0.12)
```

Consequently there is a nonzero positive measure `rho` such that

```text
rho<=beta sigma_(f_0),        rho<=tau.                        (0.13)
```

Both dominating measures, and hence `rho`, are Rajchman and atomless.  In
particular the Folner selector does **not** strengthen (0.9) to equality for
a source weak limit, does not put an atom in `tau`, and does not give a
spectral gap contradiction.

Two stresses live in one fixed Bernoulli shift.  A moving majority with an
independent one-time pad realizes (0.5)--(0.13) sharply: its remote padded
process has exactly Haar spectrum at every stage, its product with the
fixed anchor is a slow majority, and both moving source vectors converge
weakly to zero while their pairing tends to one.  A Rokhlin-tower phase
gives the same weak-null almost-invariant packet without any probability
calculation.  Adding rolewise pads makes the majority stress a full-top,
all-proper-product joining with synchronized finite replicas.

The property present in the genuine off-diagonal row and absent from both
stresses is now exact:

> `v_m` is the product of one fixed finite list of fixed observables at
> pairwise escaping powers of the same generator, and `H_m=f_0v_m-a_m` at
> every finite stage.

The stresses use a majority window or a tower partition which changes with
the selector scale.  They nevertheless satisfy every consequence of that
fixed-product origin proved here, including (0.8), the fixed-window process
limit, and the finite-replica spectral ledger.  A further theorem must use
the literal finite-stage product identity itself.  No such theorem is
proved by spectral concentration, least-order marginal privacy, or finite
replication alone.

---

## 1. The pure-top component packet

Write `S=T^(tensor r)`.  Least-order minimality gives

```text
lambda_J=mu^J                  for every proper J subset {0,...,s}.    (1.1)
```

Moreover every ergodic component of `lambda` has the same proper product
marginals.  Equivalently, for a proper coalition `J`,

```text
E_lambda(phi(x_J)|I)=int phi dmu^J.                            (1.2)
```

Thus `I` is independent of every proper coordinate coalition.  Approximating
a nonconstant `I`-measurable function by rectangles and expanding each
coordinate factor into its mean plus centered part gives (0.3).  Every
proper-support centered term has zero invariant projection by (1.1) and
ergodicity of the corresponding Cartesian power; hence some full-support
centered tensor has nonzero invariant projection.

The normalization in (0.1) loses nothing.  Replacing every original time
`n_i(m)` by `n_i(m)-n_0(m)` is a change of source variable by
`T^(n_0(m))`, and all signed pairwise differences are unchanged.

For later use record three identities following from (1.2).  Let

```text
V(x_1,...,x_s)=product_(i=1)^s f_i(x_i).                       (1.3)
```

Since `h` is real, invariant, centered, and `I`-measurable,

```text
int h^2 phi(x_J)d lambda=beta int phi dmu^J                    (1.4)
```

for every proper `J`.  Also

```text
int h f_0(x_0)V(x_1,...,x_s)d lambda
 =int hF d lambda
 =int h E(F-a|I)d lambda
 =beta.                                                       (1.5)
```

The last equality remains valid when `a=0`; it is the component variance,
not the barycentric bad coefficient.

## 2. Slow graph diagonal and separated finite replicas

On the limiting joining define

```text
Q_L=A_L^S(F-a).                                                (2.1)
```

The mean ergodic theorem gives

```text
Q_L ->h strongly in L2(lambda).                               (2.2)
```

For fixed `L`, equivariance `Phi_m T=S Phi_m` and graph convergence give

```text
||q_(m,L)||_2^2 ->||Q_L||_(L2(lambda))^2.                     (2.3)
```

The same is true for every fixed joint moment or correlation involving
finitely many translates of `q_(m,L)`, `f_0`, and `v_m`: after expanding
`A_L`, it is one finite sum of fixed rectangular joining tests.  Choose
`L_j->infinity`, and then choose `m_j` so that (2.3) and the first `j`
tests in a countable determining list are accurate to `1/j`, while

```text
delta_(m_j)>jL_j.                                             (2.4)
```

This proves `||q_j||_2^2->beta`.

There is a useful finite-replica strengthening.  At stage `j`, first choose
any finite set of block starts

```text
B_j={b_(0,j),...,b_(N_j,j)}                                   (2.5)
```

whose intervals `[b,b+L_j)` are pairwise disjoint.  The size, diameter, and
spacing of `B_j` may all grow.  On `lambda`, unitarity and invariance of `h`
give, uniformly in the chosen starts,

```text
||S^bQ_(L_j)-h||_2=||Q_(L_j)-h||_2.                           (2.6)
```

Only after this finite family has been fixed, take `m_j` late enough to
transfer all its pair moments and to satisfy

```text
delta_(m_j)>3(diam(B_j)+L_j).                                 (2.7)
```

Then, for `q_(b,j)=U^bq_j`,

```text
max_(b,c in B_j)||q_(b,j)-q_(c,j)||_2 ->0,
||q_(b,j)||_2^2 ->beta.                                      (2.8)
```

Every summand realizing this finite family is a literal orbit grid at the
times

```text
d_(i,m_j)+b+k,     0<=i<=s, b in B_j, 0<=k<L_j.               (2.9)
```

Condition (2.7), together with the disjointness of the block intervals,
makes all cells belonging to different roles or different replica blocks
pairwise distinct.  Repeated cells inside a power of one block average are
kept with their correct multiplicity; no deterministic grid is silently
identified with a convex average.

This construction can make `q_j` approximately invariant under an
arbitrarily large prescribed finite set of shifts.  It does not assert one
uniform graph stage for all shifts.  Its quantifier order is

```text
L_j and finite replica list -> graph stage m_j.                (2.10)
```

Reversing (2.10) is exactly the false graph-stage/Folner commutation from
R-229.

## 3. Weak limits and the two spectral scales

Let

```text
C=sup_m||H_m||_infinity<infinity.                             (3.1)
```

The interval boundary identity is pointwise:

```text
(U-I)q_j=L_j^(-1)(U^L_j-I)H_(m_j).                            (3.2)
```

Hence, for fixed signed `k`,

```text
||U^kq_j-q_j||_infinity<=2C|k|/L_j.                           (3.3)
```

Every weak cluster point is invariant.  Since `T` is ergodic and each
`q_j` is centered, that cluster point is zero.  Therefore

```text
q_j ->0 weakly,               ||q_j||_2^2->beta.              (3.4)
```

Let `nu_j=sigma_(q_j)`.  Equation (3.3) and (3.4) imply, for every fixed
`k`,

```text
hat(nu_j)(k)=<q_j,U^kq_j> ->beta.                              (3.5)
```

Thus `nu_j->beta delta_1`.  More quantitatively,

```text
int |z-1|^2 dnu_j(z)<=4C^2/L_j^2,                             (3.6)
```

so all but `O((epsilon L_j)^(-2))` spectral mass lies in a fixed
`epsilon`-arc about `1`.  This estimate alone says nothing uniform at the
moving scale `epsilon=O(1/L_j)`.

The unaveraged vectors retain more information.  For every fixed `k`,
graph convergence gives

```text
<H_m,U^kH_m> -> <F-a,S^k(F-a)>_(L2(lambda)).                   (3.7)
```

Fourier coefficients determine measures on the circle, so

```text
sigma_(H_m) ->sigma_(F-a,lambda).                              (3.8)
```

The spectral theorem and (0.3) give

```text
sigma_(F-a,lambda)({1})=||E(F-a|I)||_2^2=beta.                 (3.9)
```

For each fixed `m`, mixing of `T` makes `sigma_(H_m)` Rajchman and hence
atomless.  There is no finite-stage invariant vector.

The diagonal can be refined to track the escaping atom exactly.  Given
`L_j`, choose continuity radii `epsilon_j` for the limit measure with

```text
epsilon_j L_j ->0,
sigma_(F-a,lambda)({|arg z|<=epsilon_j}) ->beta.               (3.10)
```

For this fixed arc, take `m_j` far enough that its `sigma_(H_m)` mass is
within `1/j` of the limit mass, in addition to all preceding requirements.
Then

```text
sigma_(H_(m_j))({|arg z|<=epsilon_j}) ->beta.                  (3.11)
```

Since

```text
nu_j=|D_(L_j)|^2 sigma_(H_(m_j)),
D_L(z)=L^(-1)sum_(k<L)z^k,                                   (3.12)
```

and `D_(L_j)->1` uniformly on the arcs in (3.10), (3.11) also accounts for
asymptotically all of `nu_j`.  The atom may therefore be squeezed at any
preselected rate by taking `m_j` later.  This statement is deliberately a
diagonal existence result; it is not a rate uniform in graph rows.

## 4. The fixed remote convolution spectrum

For every fixed integer `k`, order-`s` mixing gives

```text
<v_m,U^kv_m>
 =int product_(i=1)^s U^(d_(i,m))(f_i U^k f_i)dmu
 ->product_(i=1)^s <f_i,U^kf_i>.                              (4.1)
```

The right side is the `k`-th Fourier coefficient of

```text
tau=sigma_(f_1)*...*sigma_(f_s).                              (4.2)
```

This proves `sigma_(v_m)->tau`.  The same regrouping proves a stronger
finite-window statement.  For fixed times `k_1,...,k_l` and nonnegative
integers `p_t,q_t`,

```text
int product_t (U^(k_t)v_m)^(p_t)(overline(U^(k_t)v_m))^(q_t)dmu

=int product_(i=1)^s U^(d_(i,m))
       [product_t (U^(k_t)f_i)^(p_t)
                  (overline(U^(k_t)f_i))^(q_t)]dmu.           (4.3)
```

Order-`s` mixing factors (4.3) over `i`.  Polynomial approximation on the
fixed bounded range shows convergence of the whole stationary process on
every fixed finite window to

```text
Y_k=product_(i=1)^s f_i(T^kx_i)                               (4.4)
```

on `s` independent copies of `(X,mu,T)`.

If `v_(m_j)->v` weakly in the source `L2(mu)`, then for every trigonometric
polynomial `P`, weak lower semicontinuity gives

```text
int |P|^2 d sigma_v
 =||P(U)v||_2^2
 <=liminf_j||P(U)v_(m_j)||_2^2
 =int |P|^2 d tau.                                           (4.5)
```

Approximation of nonnegative continuous functions, followed by regularity,
proves `sigma_v<=tau`.  Equivalently, in the cluster joining let

```text
Q:L2(mu^s)->L2(mu),
QG(x_0)=E_lambda(G(x_1,...,x_s)|x_0).                         (4.6)
```

Then `Q` is a contraction intertwining `U^(tensor s)` with `U`,
`v=QV`, and spectral projections give the same domination directly.

Nothing here makes (4.5) an equality.  Norm may escape when `v_m` converges
weakly.  The Folner selector does not change that lower-semicontinuity
direction.

## 5. Modulating the selector: exact equality and continuous overlap

The invariant selector does yield a fixed equality after multiplication by
one proper coalition.  On the joining, (1.4) and invariance of `h` give

```text
<hf_0,S^k(hf_0)>
 =int h^2 f_0(x_0)f_0(T^kx_0)d lambda
 =beta <f_0,U^kf_0>.                                         (5.1)
```

Therefore

```text
sigma_(hf_0)=beta sigma_(f_0).                                (5.2)
```

Choose the slow graph diagonal to transfer the first `j` Fourier
coefficients involving `p_j=f_0q_j`.  Strong convergence `Q_(L_j)->h` and
(5.1) then give

```text
sigma_(p_j) ->beta sigma_(f_0).                               (5.3)
```

This equality concerns the moving spectral measures.  A source weak limit
`p` need only satisfy `sigma_p<=beta sigma_(f_0)`.

Let `E_S` be the spectral resolution of `S` on `L2(lambda)` and define the
cross-spectral measure

```text
zeta(A)=<E_S(A)(hf_0),V>.                                    (5.4)
```

Its total mass is, by (1.5),

```text
zeta(T)=<hf_0,V>=beta.                                       (5.5)
```

The remote proper marginal is `mu^s`, so the spectral measure of `V` on
`lambda` is exactly `tau`.  Cauchy--Schwarz inside each spectral projection
gives

```text
|zeta(A)|^2<=beta sigma_(f_0)(A) tau(A).                      (5.6)
```

The finite cross-spectral measures of `(p_j,v_(m_j))` converge to `zeta`
coefficient by coefficient; in particular their zero-lag pairing tends to
`beta`.

For completeness, put `kappa=beta sigma_(f_0)+tau`, and write the two
positive densities as `b_0,b_1` with respect to `kappa`.  Since `zeta` is
nonzero, (5.6) says that the set on which both densities are positive has
positive `kappa`-measure.  Thus

```text
d rho=min(b_0,b_1)d kappa                                    (5.7)
```

is nonzero and satisfies (0.13).

Every centered spectral measure of a mixing transformation is Rajchman.
The convolution `tau` is Rajchman, and absolute continuity with respect to
a Rajchman measure preserves the Rajchman property.  Hence `rho` is
continuous.  The invariant atom in (0.6)--(0.7) has become a continuous
common band after multiplication by a centered coordinate.  There is no
legitimate implication

```text
beta delta_1<=tau,       tau({1})>0,       or sigma_v=tau.     (5.8)
```

Multiplication by `f_0` is bounded on `L2`, but it is not a Koopman
intertwiner and has no spectral-measure monotonicity of the form needed in
(5.8).

## 6. One Bernoulli moving-majority stress saturates the ledger

Let one ambient Bernoulli shift carry mutually independent iid fair-sign
tracks

```text
(W_t), (A_(0,t)),...,(A_(r-2,t)).                              (6.1)
```

For odd `N`, put

```text
M_N(t)=sign(sum_(u=0)^(N-1)W_(t+u)).                          (6.2)
```

Define `r` role processes by

```text
X_i^N(t)=A_(i,t)                         (0<=i<r-1),
X_(r-1)^N(t)=M_N(t) product_(i=0)^(r-2)A_(i,t).               (6.3)
```

For every fixed `N`, their joint process is a finite-window factor of the
ambient Bernoulli shift and is mixing of all orders.  Every proper family
of role processes has product fair-Bernoulli law.  If the last role is
omitted this is immediate; if it is retained and role `j<r-1` is omitted,
the independent process `A_j` is a coordinatewise one-time pad.

The full top tensor is exactly

```text
product_(i=0)^(r-1)X_i^N(t)=M_N(t).                           (6.4)
```

On each fixed finite time set the majorities converge jointly to one fair
invariant sign `H`, independent of all pad tracks.  Hence the role joinings
converge to a nonergodic all-proper-product joining whose component label is
`H`.  In the notation above `a=0`, `h=H`, and `beta=1`.

Take `L_j->infinity`, and then take `N_j` so large that every majority
window used in the chosen finite replica list differs from every other in
`o(N_j)` sites.  The standard central-binomial estimate gives

```text
max_(|t|<=R_j) P(M_(N_j)(t)!=M_(N_j)(0))->0                  (6.5)
```

whenever `N_j` is chosen after the finite span `R_j`.  Therefore

```text
q_j=A_(L_j)M_(N_j)(0)
```

has norm tending to one, is weakly zero, obeys the same pointwise interval
boundary bound as (3.3), and all prescribed separated block replicas
synchronize.  Its spectral measures tend to `delta_1`.

Now take role zero as the anchor.  The product of all remote roles is

```text
V_N(t)=product_(i=1)^(r-1)X_i^N(t)=A_(0,t)M_N(t).              (6.6)
```

Conditional on the whole `W` track, multiplication of the iid pad
`A_0(t)` by the deterministic sign path `M_N(t)` preserves its product
law.  Consequently `V_N` is **exactly** an iid fair-sign process for every
`N`, not just asymptotically.  Thus

```text
sigma_(V_N)=m_T=sigma_(A_0),                                  (6.7)
```

where `m_T` is Haar measure on the spectral circle.  Moreover (6.5) gives

```text
p_j=A_(0,0)q_j -> A_(0,0)M_(N_j)(0)=V_(N_j)(0) in L2,         (6.8)
```

so

```text
sigma_(p_j)->m_T,
<p_j,V_(N_j)(0)>->1.                                         (6.9)
```

Both `p_j` and `V_(N_j)(0)` converge weakly to zero in the source space.
Thus their weak shadows have spectral measure zero, strictly below the
Haar limit, while the moving pairing retains full norm.  This simultaneously
falsifies the proposed upgrades of (0.9) to equality and of (0.13) to an
atom.

The model even has the pure full tensor, proper-coalition privacy,
finite-stage mixing, arbitrary finite synchronized replicas, fixed Haar
remote spectrum, and exact selector-weighted overlap.  What it does not
have is

```text
X_i^N(t)=f_i(T^(d_i(N)+t)x)
```

for one fixed list of observables `f_i` and powers of the same marginal
transformation.  The last role map changes with `N` through the unbounded
majority window.

## 7. Rokhlin-tower stress in the same Bernoulli shift

The majority calculation is not using a special feature of Gaussian
scaling.  In the same aperiodic Bernoulli shift, choose a Rokhlin tower

```text
B_R,TB_R,...,T^(R-1)B_R                                     (7.1)
```

covering measure at least `1-epsilon_R`, with `epsilon_R->0`.  Define a
bounded level sign `c_R` to be `+1` on the first half of the tower and
`-1` on the second half; define it arbitrarily on the complement and
subtract its mean.  Only the middle cut, the top, and the tower error can
change under one shift, so

```text
||Uc_R-c_R||_2^2=O(R^(-1)+epsilon_R),
||c_R||_2^2 ->1.                                             (7.2)
```

The centered `c_R` converge weakly to zero by ergodicity, and their spectral
measures converge to `delta_1`.  If a pointwise interval-boundary identity
is desired, take

```text
q_j=A_(L_j)c_(R_j),
L_j||Uc_(R_j)-c_(R_j)||_2 ->0.                                (7.3)
```

Then `q_j-c_(R_j)->0` in `L2`, while

```text
||(U-I)q_j||_infinity<=2 sup_R||c_R||_infinity/L_j.           (7.4)
```

Adding an independent fair-sign pad `A_t` and putting

```text
v_j=A_0c_(R_j)                                                (7.5)
```

makes every nonzero-lag autocorrelation of `v_j` vanish exactly, because
the pad correlation vanishes.  Thus `sigma_(v_j)=||c_(R_j)||_2^2m_T`, while
`A_0v_j=c_(R_j)` is almost invariant.  This is the tower analogue of
(6.6)--(6.9).

Tower height and tower partition move with `j`.  They provide no fixed
finite-translate representation of `v_j`.  The stress shows that boundedness,
weak nullity, spectral collapse, a fixed continuous padded spectrum, and
even a pointwise Folner boundary do not isolate graph origin.

## 8. What is genuinely left of off-diagonal origin

The proved hierarchy is:

```text
nontrivial invariant component
  -> weak-null bounded q_j with sigma_(q_j)->beta delta_1
  -> finite separated synchronized replicas
  -> fixed remote convolution law tau
  -> selector-modulated equality beta sigma_(f_0)
  -> nonzero continuous overlap rho<=beta sigma_(f_0),tau.     (8.1)
```

Every arrow in (8.1) is realized by the majority model, and the purely
spectral arrows are also realized by the tower model.  Therefore none can
be used to infer a fixed eigenfunction, a uniform Rajchman rate, strong
compactness, or equality of a weak shadow's spectral measure.

The only retained datum not realized by those stresses is the literal
finite-stage identity

```text
v_m=product_(i=1)^s U^(d_(i,m))f_i                              (8.2)
```

with the `f_i` fixed once and for all and the `d_i(m)` powers of one fixed
generator.  Formula (4.3) is the strongest currently proved consequence of
(8.2).  The padded majority already has exactly the same fixed-window
process law and convolution spectrum, so a successful theorem must use
(8.2) in a way not expressible solely through those limits.

One sufficient but presently unproved statement would be a uniform
selector-multiplication lemma:

```text
If v_m has the form (8.2), delta_m->infinity, L_m=o(delta_m),
then ||A_(L_m)(f_0v_m-int f_0v_m)||_2 ->0.                     (8.3)
```

Applied to (0.4), (8.3) would exclude a nonergodic least-order cluster.
It is strictly stronger than ordinary mixing and is false as soon as the
fixed-product clause is removed, by Sections 6--7.  It is also only the
nonergodic-component branch; an ergodic nonproduct cluster has no `h` and
is untouched.

## 9. Quantifier and circularity audit

1. Every graph use fixes `L`, the finite replica list, the spectral
   polynomial or arc, and the finite test list before choosing `m`.  No two
   limits are exchanged.
2. Signed and interlaced original times are retained.  Only absolute gaps
   and a common normalization are used.
3. The atom in (0.7) belongs to the limiting joining representation.  No
   individual source vector has an atom, and the source vectors `q_j` are
   weakly zero.
4. The equality in (0.8) is for moving spectral measures.  A source weak
   limit has only the one-sided domination (0.9).
5. The equality in (0.11) is again a moving-measure statement.  It does not
   make multiplication by `f_0` a spectral intertwiner.
6. Least-order mixing is applied to `s=r-1` fixed remote blocks in (4.1)
   and (4.3), never to `r` moving blocks or to a test depending on the graph
   stage.
7. The separated replicas are finite at every selection step.  Their
   number and span may grow only because the graph stage is chosen after
   them.
8. Neither a spectral gap nor strong ergodicity is assumed.  The weak-null
   norm-preserving packets are expected for an amenable action.
9. The majority and tower models are stresses, not counterexamples to
   multiple mixing.  Their selector windows or tower partitions move, and
   their role maps are not fixed powers of one marginal observable.
10. The candidate (8.3) is identified as a new origin theorem, not inferred
    from spectral concentration, domination, or finite replication.

## 10. Exact frontier

The component/Folner mechanism does add one fixed spectral invariant to
R-229: the variance `beta` creates a nonzero continuous common submeasure
of the anchor spectrum and the remote convolution spectrum, even when the
barycentric full-tensor coefficient is zero.  It does not create an atom
in either band and does not prevent complete loss of norm in source weak
limits.

The next valid step must exploit the fixed finite product of fixed
one-generator translates in (8.2) before passing to the graph limit.  A
claim stated only in terms of almost-invariance, weak limits, spectral
measure convergence or domination, proper-coalition privacy, or finitely
many separated replicas is already refuted by the explicit Bernoulli
majority/pad construction above.
