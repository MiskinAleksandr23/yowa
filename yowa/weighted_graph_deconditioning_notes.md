# R-088: deconditioning bounded matching weights on off-diagonal graphs

## 0. Verdict

The finite-partition relative square from R-085 cannot be deconditioned by
any of the following positive procedures:

```text
ergodically averaging the source density,
mixing diagonal translates of the conditioned graph,
passing to a convex or extreme atom of the matching event,
layer cake or Paley--Zygmund selection,
adding independent rejection marks,
using several auxiliary copies and averaging them, or
iterating the finite-rank Markov channel.
```

There is a sharp origin-sensitive theorem.  Let

```text
Delta_s=(id,T^s)_*mu
```

and let `eta_m<=C Delta_(s_m)` be probability measures with one fixed
`C<infinity` and `|s_m|->infinity`.  If `eta_m` is asymptotically invariant
under the diagonal action `D=T tensor T`, then

```text
eta_m -> mu tensor mu.                                  (0.1)
```

More generally, take any boundedly weighted graph and average its diagonal
translates with a Reiter probability on `Z`.  The resulting ordinary weak
limit is product.  Thus invariantizing a bounded matching selector deletes
the signal rather than converting it into an unweighted off-diagonal
signal.  This conclusion is an ordinary weak-limit statement; Cesaro
averaging is used only to audit a proposed construction, not as a substitute
for multiple mixing.

For one fixed finite remote partition `Q`, the same loss is visible in the
operator formula

```text
P_Q=J^* E_Q J,
<f tensor conjugate(g),D^k_* kappa_Q>
 =<E_Q J(U^k f),E_Q J(U^k g)> ->0                    (0.2)
```

for centered `f,g`.  The map `E_QJ` has finite rank and mixing makes
`U^k f` weakly null.  Consequently every diagonal translate of the fixed
finite square disperses to product.  The exact relative square is invariant
only after refining `Q`; at that point the density bounds diverge.

A finite-block Bernoulli factor gives an exact complete-row-matching
adversary.  At any prescribed finite separated shape it has a noisy parity
law, its unweighted two-endpoint correlation is zero, and the inverse-
frequency matching density has mean one and weighted endpoint correlation
`rho^2`.  Layer cake has only one nonzero layer, rejection sampling is
literal conditioning on that layer, and arbitrarily many iid auxiliary
copies retain the same weighted signal.  Hence no stagewise probabilistic
deweighting lemma is available even under the exact matching form.

The only untested information is compatibility across infinitely many bad
rows of one fixed stationary process.  Exploiting that compatibility to
produce an ordinary correlation of at most `r-1` separated clusters would
be a new order-reduction theorem.  None of the deconditioning operations
above supplies it.

## 1. Setup and conventions

Let `T` be an invertible mixing probability-preserving transformation.  Put

```text
D=T tensor T on X x X,
Delta_s=(id,T^s)_*mu.                                  (1.1)
```

Every `Delta_s` is exactly `D`-invariant, because

```text
D(id,T^s)x=(id,T^s)Tx.                                (1.2)
```

If `|s_m|->infinity`, twofold mixing says

```text
Delta_(s_m) -> mu tensor mu                            (1.3)
```

on rectangles, hence on a fixed countable determining algebra.

At a least failed order `r>=3`, write `d=r-1` and let a separated graph
sequence converge to

```text
lambda(dx,dz)=mu^d(dz)K_z(dx),
Jf(z)=int f(x)K_z(dx).                                 (1.4)
```

For a finite partition `Q={B}` of the remote space, with
`p_B=mu^d(B)>0`, the finite relative square is

```text
kappa_Q=sum_B p_B mu_B tensor mu_B,
P_Q=J^*E_QJ,                                           (1.5)
```

and at graph stage `m` its matching weight is

```text
w_(m,Q,s)(x)
 =sum_B 1_B(pi_m x)1_B(pi_m T^s x)/p_(m,B).            (1.6)
```

After normalization its bound is uniform in `m,s` once `Q` is frozen:

```text
0<=w_(m,Q,s)<=C_Q<infinity.                            (1.7)
```

The endpoint measure is

```text
eta_(m,Q,s)=(id,T^s)_*(w_(m,Q,s)mu),
eta_(m,Q,s)<=C_Q Delta_s.                              (1.8)
```

All assertions below allow arbitrary signs of the original times.  Only
absolute separation and `|s|->infinity` are used.

## 2. Uniform domination plus diagonal invariance

### Theorem 2.1 (bounded invariantized graphs are product)

Let `s_m` be integers with `|s_m|->infinity`.  Let `eta_m` be probabilities
on `X^2` such that

```text
eta_m<=C Delta_(s_m)                                   (2.1)
```

for one constant `C`.  Suppose that on a countable determining algebra
`A` of `X^2`, closed under `D` and `D^(-1)`,

```text
eta_m(D^(-1)E)-eta_m(E)->0 for every E in A.           (2.2)
```

Then `eta_m->mu^2` on `A`.

#### Proof

Take any subsequence and then a further subsequence on which all cell
probabilities on `A` converge.  It defines a probability `eta` on the
generated sigma algebra.  From (2.1), (1.3), and passage to the limit on
`A`,

```text
eta(E)<=C mu^2(E),       E in A.                       (2.3)
```

A monotone-class argument gives `eta<=C mu^2` on the full sigma algebra.
Thus `eta=h mu^2` for some `0<=h<=C`.  Equation (2.2), first on `A` and
then on the full sigma algebra, says that `eta` is `D`-invariant, so

```text
h o D=h  mu^2-almost everywhere.                       (2.4)
```

Mixing of `T` implies mixing, in particular ergodicity, of `D`: on product
rectangles this is the product of two two-point mixing limits, and the
general assertion follows by a monotone class.  Hence `h` is constant.
Since `eta` is a probability, `h=1`.  Every subsequential limit is `mu^2`,
which proves the theorem.  `square`

This proof uses neither a mixing rate nor a topology on the full measure
algebra.  Equivalently one may work in a compact metric realization and
pass domination against nonnegative continuous functions.

### Corollary 2.2 (a bounded nonproduct selector must remain noninvariant)

Assume that for fixed bounded centered endpoint tests `f,g`,

```text
|int f tensor g d eta_m|>=delta>0.                     (2.5)
```

Then (2.2) fails.  More explicitly, after passage to a subsequence there is
one fixed cell `E` in the determining algebra such that

```text
limsup_m |eta_m(D^(-1)E)-eta_m(E)|>0.                 (2.6)
```

Otherwise Theorem 2.1 would make the left side of (2.5) tend to zero.
This gives a fixed witness to the loss of invariance, but that witness still
contains the two complete remote rows when (1.8) is expanded.  It is not a
lower-order off-diagonal correlation.

### Corollary 2.3 (finite invariance-defect certificate)

Fix `C,delta>0` and fixed bounded centered `f,g`.  There are finitely many
cells `E_1,...,E_M` in the determining algebra, an `epsilon>0`, and an
`S<infinity` such that, whenever `|s|>=S`, `eta<=C Delta_s` is a
probability, and

```text
|int f tensor g d eta|>=delta,                         (2.7)
```

one has

```text
max_(j<=M)|eta(D^(-1)E_j)-eta(E_j)|>=epsilon.          (2.8)
```

Otherwise enumerate the algebra and choose `s_m->infinity` and `eta_m`
for which (2.7) holds while the invariance defects of its first `m` cells
are at most `1/m`.  Theorem 2.1 gives `eta_m->mu^2`, contradicting (2.7).
Approximation of `f,g` by algebra-simple functions is uniform under
`eta<=C Delta_s`, because both marginals of `Delta_s` are `mu`.

Thus a fixed bounded matching square not only fails invariance: its failure
has a finite, uniformly positive certificate.  Expanding that certificate
still leaves the complete matching selector, so this compactness statement
does not lower the orbit-site count.

The same argument applies to signed invariantization.  If finite signed
measures `zeta_m` satisfy

```text
|zeta_m|<=C Delta_(s_m),
zeta_m(X^2)->c,
zeta_m o D^(-1)-zeta_m->0                              (2.9)
```

on the determining algebra, then every limit is `h mu^2` with invariant
signed density `h`, hence `h=c`; consequently

```text
zeta_m->c mu^2.                                        (2.10)
```

In particular a uniformly dominated centered signed top-Hoeffding selector
also dies under asymptotic invariantization.  Positivity is needed to call
the intermediate object a probability, but not for this no-go conclusion.

### Exact invariance is even more rigid

For fixed `s`, the graph system `(graph(T^s),D,Delta_s)` is isomorphic to
`(X,T,mu)`.  Since mixing implies ergodicity, a `D`-invariant density with
respect to `Delta_s` is constant.  Thus an exactly invariant conditioning
of one graph is already the unweighted graph.  The issue in R-085 is not a
missing normalization: its source density is necessarily noninvariant.

## 3. Reiter and ergodic averaging erase the selector

Let `a_m` be probabilities on `Z`.  Write `tau a(k)=a(k-1)` and assume the
Reiter condition

```text
||tau a_m-a_m||_(ell^1)->0.                            (3.1)
```

For example, `a_m` may be uniform on an interval of length `N_m->infinity`.

### Theorem 3.1 (no positive translation-average deconditioning)

Let `eta_m<=C Delta_(s_m)` be probabilities as in Theorem 2.1 and define

```text
bar eta_m=sum_(k in Z)a_m(k)D^k_*eta_m.                (3.2)
```

Then

```text
bar eta_m ->mu^2.                                      (3.3)
```

#### Proof

By exact invariance of the graph reference,

```text
D^k_*eta_m<=C D^k_*Delta_(s_m)=C Delta_(s_m),          (3.4)
```

so the same domination holds for `bar eta_m`.  Moreover

```text
||D_*bar eta_m-bar eta_m||_TV
 <=sum_k |a_m(k-1)-a_m(k)|
 =||tau a_m-a_m||_1 ->0.                              (3.5)
```

Apply Theorem 2.1.  `square`

In source-density notation, (3.2) is precisely averaging
`w_m o T^(-k)` before pushing to the graph.  Therefore translating and
ergodically averaging the moving source density cannot turn its positive
weighted endpoint covariance into an ordinary off-diagonal obstruction.
It turns the endpoint law into product.

There are only two elementary translation regimes:

1. Translate the selector together with its two endpoint-row copies.  The
   same selected correlation is merely moved; no source density is removed.
2. Translate the selector relative to fixed endpoint tests and use a Reiter
   average to make it invariant.  Theorem 3.1 forces product.

A point mass `a_m=delta_(k_m)` may retain a selected correlation, but it is
not Reiter and supplies no invariance.  Convexity alone does not bridge the
two regimes.

## 4. A fixed finite relative square disperses under diagonal translation

The finite square in (1.5) satisfies

```text
kappa_Q<=p_*^(-1)mu^2,
p_*=min_(B in Q)p_B.                                  (4.1)
```

Consequently mixing of `D` directly gives

```text
D^k_*kappa_Q ->mu^2 as |k|->infinity.                 (4.2)
```

There is also an exact finite-rank proof.  Let `U^k f=f o T^k`.  For
centered `f,g`,

```text
int f(x)conjugate(g(y)) d(D^k_*kappa_Q)(x,y)
 =<E_QJ(U^k f),E_QJ(U^k g)>.                          (4.3)
```

Mixing makes `U^k f` and `U^k g` weakly null.  Since `E_QJ` has rank at
most `|Q|`, it sends bounded weakly null sequences to norm-null sequences,
which proves (4.2) on rectangle tests.

This identifies the noncommuting requirements exactly:

```text
fixed Q:       bounded density and finite rank, but diagonal translates
               disperse to product;
Q generating:  the full relative square becomes invariant, but p_*->0
               and the density bounds diverge.                         (4.4)
```

More generally, if `b_N` is any Reiter sequence on `Z`, then

```text
sum_k b_N(k)<E_QJ(U^k f),E_QJ(U^k g)> ->0.             (4.5)
```

Indeed the coefficient in (4.3) belongs to `c_0(Z)`, while every Reiter
probability loses its mass on each fixed finite subset.  For completeness,
if a finite set retained mass `epsilon`, approximate translation invariance
would give nearly the same mass to any fixed finite list of sufficiently
separated translates of that set; choosing more than `2/epsilon` disjoint
translates contradicts total mass one.  This is the operator form of
Theorem 3.1.

## 5. What atom extraction actually proves

For one graph stage or one limiting joining put

```text
a_B=int f(x)1_B(z)dlambda,
m_B=a_B/p_B.                                           (5.1)
```

The matching square is exactly

```text
delta_Q=sum_B |a_B|^2/p_B=sum_B p_B|m_B|^2.           (5.2)
```

Thus `delta_Q>=delta` implies that some atom satisfies

```text
|E(f(X)|Z in B)|=|m_B|>=sqrt(delta).                  (5.3)
```

Layer cake, Paley--Zygmund, a density increment, and an extreme-component
selection can do no more than extract such a `B`.  The selected source is
the law conditioned on the complete remote-row atom `B`; it is not `mu`.

If `Q` is a product partition, choose an orthonormal basis on each remote
coordinate with constant vector `1`.  At a least failed order, proper
product marginals give

```text
int f(x) product_(j=1)^d psi_(j,alpha_j)(z_j)dlambda=0
if some alpha_j=0.                                    (5.4)
```

Hence every term in (5.2) lies in the full top Hoeffding component.  No
atom extraction exposes dependence on a proper subrow.

The same fact has a martingale formulation.  For every proper
`J subsetneq {1,...,d}`,

```text
E(f(X)|Z_J)=0.                                         (5.5)
```

Reveal the remote coordinates in any order.  The conditional-expectation
martingale is zero until the final coordinate is revealed; the entire
increment may occur in its last step.  Conditioning on the already revealed
`d-1` coordinates does not turn that last increment into an unconditional
two-point correlation.  It still uses all `r` roles.

## 6. Exact stationary complete-row adversary

This section tests every proposed finite-stage inference while retaining the
special origin of the matching weight.

Fix `d=r-1>=2`, distinct integers `a_1,...,a_d`, and `0<=|rho|<=1`.  On a
Bernoulli base let

```text
Z^i_t,  1<=i<=d, t in Z,   be independent fair signs,
N_t be independent signs with E N_t=rho.              (6.1)
```

Define the stationary finite-block factor

```text
R^i_t=Z^i_t,
F_t=N_t product_(i=1)^d Z^i_(t+a_i).                  (6.2)
```

The shift on the process `(F_t,R^1_t,...,R^d_t)` is a factor of a Bernoulli
shift, hence is mixing of all orders.  At the formal orbit tuple

```text
(0,a_1,...,a_d),                                      (6.3)
```

put

```text
L_t=(R^1_(t+a_1),...,R^d_(t+a_d)),
phi(l)=product_i l_i.                                 (6.4)
```

Then

```text
E(F_t|L_t=l)=rho phi(l),                               (6.5)
P(F=f,L=l)=2^(-(d+1))(1+rho f phi(l)).                (6.6)
```

Every proper marginal in (6.6) is product.  In particular the only
dependence is the full noisy-parity interaction.  For distinct `t,u`, the
pairs `(F_t,L_t)` and `(F_u,L_u)` are independent, since their underlying
base variables have disjoint indices.

The inverse-frequency complete-row matching density is

```text
W_(t,u)=2^d 1_(L_t=L_u)
       =product_(i=1)^d(1+L_(t,i)L_(u,i)).             (6.7)
```

It satisfies the exact identities

```text
E W_(t,u)=1,
E F_tF_u=0,
E F_tF_u W_(t,u)=rho^2.                               (6.8)
```

Moreover

```text
P(L_t=L_u)=2^(-d),
E(F_tF_u|L_t=L_u)=rho^2,                              (6.9)
||W_(t,u)-1||_1=2(1-2^(-d)),
E[W_(t,u)log W_(t,u)]=d log 2.                        (6.10)
```

Thus the selector is bounded for fixed `d`, is not rare in any
stage-dependent sense, and nevertheless stays a definite distance from
one.  Pinsker or entropy inequalities merely measure the full-row selection
cost; they do not transfer (6.8) to the unweighted law.

Even a small bounded perturbation of the source law has the same issue.  Put

```text
W_epsilon=1+epsilon phi(L_t)phi(L_u),  0<epsilon<1.    (6.11)
```

Then `1-epsilon<=W_epsilon<=1+epsilon`, `EW_epsilon=1`,
and

```text
E[F_tF_u W_epsilon]=epsilon rho^2                     (6.12)
```

while the unweighted correlation is still zero.  Thus uniform
integrability, strict positivity, and arbitrarily small `L^infinity`
distance from one do not justify deleting the selector.  The signal scales
with that distance, exactly as a change-of-measure estimate permits.  If one
insists on the literal equality kernel, the convex softening
`(1-alpha)+alpha W_(t,u)` is also a positive mean-one density, has weighted
correlation `alpha rho^2`, and can be made arbitrarily close to one by taking
`alpha` small.

The top term in (6.7) is

```text
F_0 F_s product_(i=1)^d R^i_(a_i)R^i_(s+a_i),         (6.13)
```

with the formal `2r` orbit sites

```text
{0,a_1,...,a_d} union {s,s+a_1,...,s+a_d}.            (6.14)
```

Every lower term in (6.7) has expectation zero in (6.8).  The offsets
`a_i` may have arbitrary signs.  They may be chosen with any prescribed
finite minimum gap, and then `s` may be taken beyond their diameter so that
all sites in (6.14) are pairwise separated.

This does not contradict multiple mixing: one fixed system (6.2) realizes
one fixed finite shape, not infinitely many escaping shapes with the same
fixed endpoint observable.  It does prove that no lemma using only one
stage, or any fixed finite list of stages uniformly over systems, can remove
the matching density.

## 7. Audit of the proposed deconditioning mechanisms

### 7.1 Layer cake and Paley--Zygmund

In (6.7), `W` takes only the values `0` and `2^d`.  Every nontrivial layer
set is exactly `{L_t=L_u}` and has the conditional correlation (6.9).
Layer cake therefore reproduces the complete-row conditioning verbatim.
Paley--Zygmund only supplies its already known positive probability.

For unequal atom masses, layer sets are unions of events
`{L_t=L_u=B}`.  Formula (5.3) is the strongest possible conclusion and
still conditions on all remote roles.

### 7.2 Convex and extreme decomposition

The finite square decomposes as

```text
kappa_Q=sum_B p_B(mu_B tensor mu_B).                  (7.1)
```

An extreme atom may have a biased endpoint law, but both copies are sampled
from `mu_B`, not from `mu`.  In (6.6), conditioning on `L=l` gives endpoint
mean `rho phi(l)` and hence product-copy correlation `rho^2`.  Selecting the
extreme component has simply exposed the original full parity label.

### 7.3 Translating and averaging the source density

Aligned translation of `(F_t,L_t)` leaves (6.8) unchanged.  Translating the
matching event away from fixed endpoints makes it independent in the
Bernoulli test and gives zero.  A positive Reiter average interpolates
between these operations and is covered exactly by Theorem 3.1: its weak
endpoint limit is product.

For a direct source calculation, if

```text
bar w_(m,N)=N^(-1)sum_(k=0)^(N-1)w_m o T^k,            (7.2)
```

then

```text
||bar w_(m,N) o T-bar w_(m,N)||_1<=2C/N.              (7.3)
```

If `int w_m dmu=1`, then for every fixed `h in L^1` the mean ergodic theorem
also gives

```text
sup_(0<=w_m<=C, int w_m=1)
 |int h bar w_(m,N)dmu-int h dmu| ->0.                 (7.4)
```

The moving endpoint test is not fixed, but Theorem 3.1 handles its endpoint
measure and still shows that any ordinary invariantized limit is product.

### 7.4 Several auxiliary shifts

Choose distinct `t_1,...,t_N` in (6.2).  The pairs `(F_(t_j),L_(t_j))` are
iid.  The weighted U-statistic satisfies

```text
E [1/(N(N-1)) sum_(j!=k)
       F_(t_j)F_(t_k)2^d1_(L_(t_j)=L_(t_k))]=rho^2,   (7.5)
```

whereas the same average without the matching kernel has expectation zero.
The bounded U-statistic law of large numbers makes the two quantities tend
to `rho^2` and `0`, respectively.  Thus adding many aligned copies
reinforces the selected law; it does not make the selector removable.
If the selectors are averaged relative to fixed endpoints in order to gain
invariance, Theorem 3.1 applies and the signal vanishes.

### 7.5 Independent rejection marks and common random features

For `0<=W<=C`, adjoining an independent uniform `V` and accepting when

```text
V<=W/C                                                    (7.6)
```

realizes the `W`-weighted law after conditioning.  In (6.7) with `C=2^d`,
this is exactly the event `L_t=L_u`.  The accept event still depends on both
complete moving rows and changes the source measure.

There is an equivalent common-feature identity.  On the label group
`G={-1,1}^d`, character orthogonality gives

```text
2^d1_(l=l')=sum_(chi in dual(G))chi(l)conjugate(chi(l')). (7.7)
```

A uniform character index shared by both endpoints realizes the right side
as an unweighted expectation over that index.  But a time-invariant shared
index is a nontrivial invariant factor, so the extension is not mixing.  If
the two endpoint indices are taken from a mixing stationary mark process,
their joint law tends to the independent law and the centered character
signal disappears.  Conditioning them to agree recreates (7.6).

Thus rejection marks either preserve the moving conditioning or introduce
a nonmixing common factor.

### 7.6 Markov-channel powers

For the noisy-parity law (6.6), with endpoint sign `F`,

```text
JF=rho phi(L),       J^*phi=rho F,
P_QF=J^*JF=rho^2 F.                                  (7.8)
```

Hence

```text
P_Q^kF=rho^(2k)F.                                     (7.9)
```

Markov powers attenuate rather than amplify a strict noisy signal.  At
`|rho|=1`, the eigenvalue-one space says that the complete remote row
determines the endpoint parity; every proper remote subrow remains
independent.  Thus even the deterministic endpoint of the spectral
dichotomy need not lower the number of roles.

The abstract Markov chain generated by `P_Q` is an invariant coupling, not
an ordinary off-diagonal graph chain under `mu`.  Realizing its conditional
transitions by graph stages reintroduces fresh complete-row selectors.

### 7.7 Martingale and change-of-measure transfer

If `|H_m|<=1`, `int H_m dmu->0`, and
`|int H_m w_m dmu|>=delta`, then

```text
||w_m-1||_1>=delta-o(1).                              (7.10)
```

So an `L^1` deweighting conclusion is impossible without genuinely new
input.  Equation (6.10) shows this separation can be maximal at a fixed
partition while all proper marginals are product.  Sequential conditional
expectations are blocked by (5.5).

### 7.8 Collision and cluster audit

If the auxiliary separation `s_m` exceeds the diameter of the first row,
the selected Gram term has the `2r` separated sites (6.14).  If `s` is held
fixed while the original shape escapes, the sites form exactly `r`
clusters:

```text
{0,s}, {a_1,a_1+s},...,{a_d,a_d+s}.                   (7.11)
```

This is the same failed order, not `r-1`.

One can force an endpoint to collide with remote role `j`; then (7.11) has
only `d=r-1` clusters.  The top coefficient in the noisy-parity test becomes

```text
E[L_j product_(i=1)^d L_i]
 =E[product_(i!=j)L_i]=0                              (7.12)
```

for `d>=2`.  Thus the only evident collision that reaches a lower-order
configuration deletes the signal exactly.  This prevents a hidden use of
lower-order mixing in the fixed-`s` regime.

## 8. Quantifier and provenance audit

1. The domination theorem concerns ordinary weak cluster points.  Reiter or
   Cesaro averages appear only as candidate invariantization mechanisms and
   are proved to lose the signal.

2. The graph shift `s_m`, the bad-row stage `m`, and a finite partition `Q`
   have separate limits.  No mixing threshold is made uniform in `m`.

3. Negative original times cause no issue.  The finite Bernoulli test uses
   two-sided coordinates and arbitrary signed `a_i`; an auxiliary `s` is
   chosen outside a finite difference set.

4. The analysis applies for every `r>=3`.  The case `r=2` is the given
   twofold mixing hypothesis.

5. Bounded domination is retained only for fixed `Q`.  Refining a nonatomic
   remote partition forces `p_*->0`, so Theorem 2.1 cannot be silently
   applied to the exact relative square.

6. A conditioned or rejection-sampled endpoint law is not an off-diagonal
   joining unless its source is `mu`.  Asymptotically correct marginals do
   not restore this provenance.

7. The Bernoulli adversary is not claimed to be a bad escaping sequence.
   It is an exact stationary, mixing, origin-compatible test of every
   finite-stage deconditioning inference.

## 9. Exact frontier

The strongest complete implication of this branch is

```text
uniformly bounded weighted graph
 + diagonal asymptotic invariance
 + |s_m|->infinity
 => product endpoint limit.                            (9.1)
```

Thus source averaging, convex translation mixtures, and fixed-partition
Markov regularization cannot remove the weight while retaining the relative
square signal.  Complete-row matching is not a benign technical selector:
the finite-block process (6.2) realizes it as the entire top-order parity
interaction.

Any reopening must exploit a new compatibility property across infinitely
many row maps `pi_m` from one fixed automorphism.  It must produce an
ordinary `mu`-off-diagonal correlation with at most `r-1` separated
clusters, not merely an invariant singular relative square or a conditioned
graph.  Proving that compatibility is exactly the unresolved
order-reduction step; none of the deconditioning mechanisms audited here
provides it.
