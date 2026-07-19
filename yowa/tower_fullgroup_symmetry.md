# R-145: tower/full-group symmetries and the selective-Markov barrier

## 0. Scope and outcome

Let `T` be an invertible mixing probability automorphism and, after a common
translation of the times, write

```text
Phi_m(x)=(x,T^(d_1(m))x,...,T^(d_s(m))x),
lambda_m=(Phi_m)_*mu,                                      (0.1)
```

where all pairwise differences among `0,d_1(m),...,d_s(m)` tend to
infinity.  The signs of the `d_i(m)` are arbitrary.  For

```text
C_d(Q)=T^d Q T^(-d),                                     (0.2)
```

the graph law has the exact symmetry

```text
(Q,C_(d_1(m))(Q),...,C_(d_s(m))(Q))_*lambda_m=lambda_m.  (0.3)
```

This note reopens the tower/orbit-full-group route at (0.3), allowing both
moving maps and randomized maps.  The following points are proved.

1. A randomized family whose anchor barycenter converges strongly to an
   ergodic Markov operator, while every remote conjugate converges in mean
   strongly to the identity, would force anchor--remote independence even
   for a singular cluster joining.
2. There is an exact finite-partition duality.  The least possible sum
   of the anchor-randomization error and all remote-fixing errors is exactly
   the `L^1` dependence of the anchor partition on the **joint** remote
   partition.  Hyperfinite/full-group averaging therefore produces
   conditional expectation onto the complete remote fiber, not expectation
   onto constants.  At a least failed order this cost is precisely where the
   pure top-order defect lives.
3. If moving full-group maps have tight integer orbit cocycles and one
   remote conjugate tends strongly to the identity, then the maps tend to
   the identity in the uniform full-group metric.  Thus every nontrivial
   selective tower scheme must send positive cocycle mass to unbounded orbit
   jumps.
4. Cocycles escaping to infinity supply no contradiction: inside every
   atom of every finite partition, a power of the induced return map gives a
   full-group automorphism which preserves that atom and whose cocycle is
   everywhere larger than any prescribed bound.  Every finite interpolation
   can be modified to have this escape without changing its finite anchor or
   remote tables.
5. Uniformly coherent tower maps collapse to a fixed full-group
   homoclinic element and hence to the identity.  Strong probability-algebra
   coherence is exactly the already-needed coordinate invariance.  Mere
   weak graph-joining coherence is insufficient; an explicit Gaussian graph
   model below has anchor maps converging weakly to the constant Markov
   operator, remote conjugates converging strongly to the identity, and a
   nonproduct cluster of singular graph measures.

The new invariant is therefore an exact dichotomy:

```text
tight orbit jumps  => selective symmetry is trivial;
escaping jumps     => finite full-fiber matching is universal, and its
                      residual cost is exactly the top dependence.       (0.4)
```

No rank, entropy, symbolic, homoclinic-group, centralizer, or mixing-rate
hypothesis is used.

## 1. Strong passage through a singular moving graph

Strong convergence of probability-algebra maps means

```text
mu(R_m^(-1)A triangle R^(-1)A) -> 0                    (1.1)
```

for every measurable `A`.  It is equivalent to strong convergence of the
Koopman operators on `L^p`, `1<=p<infinity`.  It is much weaker than the
uniform full-group metric

```text
d_u(R,S)=mu({x:R x != S x}).                            (1.2)
```

All joining arguments below use only (1.1).

### Lemma 1.1 (marginal telescoping)

Let `rho_m` be probabilities on `X^(s+1)`, all with one-coordinate
marginals `mu`, and suppose `rho_m -> rho` on rectangles.  If `rho_m` is
invariant under

```text
R_(0,m) x ... x R_(s,m)                                (1.3)
```

and `R_(i,m)->R_i` strongly, then `rho` is invariant under
`R_0 x ... x R_s`.

Indeed, for bounded `f_i`, telescope the two products.  The term in which
coordinate `i` changes is at most

```text
product_(j!=i)||f_j||_infinity
    ||f_i o R_(i,m)-f_i o R_i||_(L1(mu)).               (1.4)
```

The estimate uses only the `i`th marginal, so no absolute continuity of
`rho_m` or `rho` is required.

There is a randomized form which is more relevant to amenability.  Let
`eta_m` be a probability on `Aut(X,mu)` and define its anchor Markov
operator

```text
A_m f(x)=integral f(Qx) d eta_m(Q).                     (1.5)
```

Suppose for every bounded `f`

```text
A_m f -> Kf in L1(mu),                                  (1.6)
integral ||f o C_(d_i(m))(Q)-f||_1 d eta_m(Q) -> 0       (1.7)
```

for every `i`.  Average (0.3), telescope all remote coordinates using
(1.7), and then use (1.6) in the anchor marginal.  Every rectangle cluster
`lambda` satisfies

```text
integral f_0 product_(i=1)^s f_i d lambda
 = integral (Kf_0) product_(i=1)^s f_i d lambda.         (1.8)
```

If the fixed space of `K^*` consists only of constants, (1.8) makes the
anchor independent of the remote block.  In particular this holds for

```text
K=Theta,        Theta f=integral f dmu.                  (1.9)
```

At a least failed order the remote marginal is already product, so (1.9)
would make `lambda=mu^(s+1)`.  This is a legitimate Markov-polymorphism
route.  The issue is construction of (1.6)--(1.7), not passage through the
possibly singular joining.

## 2. Exact finite randomized-interpolation duality

Let

```text
alpha={A_1,...,A_p},        beta={B_1,...,B_q}           (2.1)
```

be finite measurable partitions.  Put

```text
D(alpha,beta)
 =sum_(a,b)|mu(A_a intersect B_b)-mu(A_a)mu(B_b)|.       (2.2)
```

For a probability `eta` on `Aut(X,mu)`, set

```text
g_a(x)=integral 1_(A_a)(Qx)d eta(Q),                     (2.3)

E_anc(eta;alpha)=sum_a ||g_a-mu(A_a)||_1,                (2.4)

E_fix(eta;beta)=integral sum_b
        mu(Q^(-1)B_b triangle B_b)d eta(Q).              (2.5)
```

### Theorem 2.1 (exact cost identity)

On a standard nonatomic probability space,

```text
inf_eta [E_anc(eta;alpha)+E_fix(eta;beta)]
       =D(alpha,beta).                                   (2.6)
```

If `T` is ergodic, the infimum is unchanged when `eta` is required to be
supported on the orbit full group `[T]`.

#### Lower bound

For every `Q`, invariance of `mu` gives

```text
mu(A_a intersect B_b)
 =mu(Q^(-1)A_a intersect Q^(-1)B_b).                    (2.7)
```

Average this identity.  For fixed `b`, summing over `a` and using that the
sets `Q^(-1)A_a` partition `X` gives

```text
sum_a |mu(A_a intersect B_b)-integral_(B_b)g_a dmu|
 <= integral mu(Q^(-1)B_b triangle B_b)d eta(Q).         (2.8)
```

Moreover,

```text
sum_b |integral_(B_b)(g_a-mu(A_a))dmu|
 <=||g_a-mu(A_a)||_1.                                   (2.9)
```

The triangle inequality, followed by summation in (2.8)--(2.9), proves
`D<=E_anc+E_fix`.

#### Upper bound

Inside every positive-measure atom `B_b`, identify the normalized space
with a compact atomless probability group and average its translations.
Every sampled automorphism preserves `B_b`, and its barycenter sends
`1_(A_a)` to

```text
E(1_(A_a)|beta)
 =mu(A_a intersect B_b)/mu(B_b)   on B_b.               (2.10)
```

Thus `E_fix=0`, while

```text
E_anc
 =sum_(a,b)mu(B_b)
   |mu(A_a intersect B_b)/mu(B_b)-mu(A_a)|
 =D(alpha,beta).                                        (2.11)
```

This proves (2.6) in `Aut(X,mu)`.  For `[T]`, approximate the translation
average by finitely many transformations.  Inside each `B_b`, orbit
matching for the ergodic restricted orbit relation maps any finite source
partition to any target partition with the same atom masses.  Hence each
finite transformation can be reproduced on the sets `A_a intersect B_b`
by a map in `[T]` preserving every `B_b`.  This gives the reverse inequality
for the infimum over `[T]`.

### 2.1 Separate remote partitions

If `beta=join_(i=1)^s xi_i`, then

```text
sum_(B in beta)mu(Q^(-1)B triangle B)
 <=sum_i sum_(C in xi_i)mu(Q^(-1)C triangle C).          (2.12)
```

Indeed the left side is twice the probability that the joint atom label
changes, and a joint label can change only if at least one individual label
changes.  Combining (2.6) and (2.12) gives the sharper-looking but equal
cost formula

```text
inf_eta [E_anc(eta;alpha)
 +sum_i integral sum_(C in xi_i)
       mu(Q^(-1)C triangle C)d eta(Q)]
 =D(alpha,join_i xi_i).                                 (2.13)
```

The upper bound still uses maps preserving the entire joint partition.

### 2.2 Application to an off-diagonal row

Take fixed remote partitions `gamma_i` and put

```text
xi_(i,m)=T^(-d_i(m))gamma_i,
beta_m=join_i xi_(i,m).                                 (2.14)
```

Then

```text
sum_(C in xi_(i,m))mu(Q^(-1)C triangle C)
 =sum_(C in gamma_i)
   mu(C_(d_i(m))(Q)^(-1)C triangle C).                  (2.15)
```

The table defining `D(alpha,beta_m)` is exactly the table of the joining
`lambda_m` between the anchor partition and the joint remote partition.
Consequently, if `lambda_m->lambda`,

```text
D(alpha,beta_m) -> D_lambda(alpha;join_i gamma_i).       (2.16)
```

Theorem 2.1 says that a random full-group family which tends to `Theta` on
`alpha` and to `Id` on every remote `gamma_i` exists with vanishing error
**if and only if** the right side of (2.16) is zero.  Diagonalizing nested
generators gives:

```text
selective randomized Markov interpolation
 <=> anchor--remote independence of lambda.              (2.17)
```

At a least failed order the remote marginal is product, so (2.17) is the
full product assertion.  This is not a failure of tower accuracy: it is an
exact finite linear-programming identity.

## 3. What hyperfinite averaging actually returns

Let `R_beta` be the subrelation of the orbit relation obtained by allowing
orbit maps only inside the atoms of `beta`.  Its invariant sigma algebra is
exactly `sigma(beta)`: the restriction of an ergodic orbit relation to a
positive-measure set is ergodic.  Hyperfinite/Folner averages in the full
group of `R_beta` therefore converge, on fixed functions, to

```text
P_beta f=E(f|beta),                                      (3.1)
```

not to `Theta f`.  Formula (2.11) is the finite quantitative version:

```text
sum_a||P_beta 1_(A_a)-Theta 1_(A_a)||_1
        =D(alpha,beta).                                  (3.2)
```

For the moving full remote fiber `beta_m`, amenability hence retains the
moving top predictor `E(1_A|beta_m)`.  At a least failed order, conditioning
on every proper subjoin tends to the mean, while conditioning on the full
join may retain a norm bounded away from zero.  Amenability has not lowered
the arity; it has computed the pure top sector exactly.

An averaging law which is invariant under conjugation by `T` also cannot be
selective: its anchor and translated remote barycenters are the same.  To
make the remote barycenter tend to `Id` and the anchor barycenter tend to
`Theta`, the averaging law must be tailored to the tuple `d_i(m)`.  Once it
is tailored, (2.13) is its exact unavoidable cost.

## 4. Tight orbit cocycles force triviality

For `Q in [T]`, write its essentially unique integer cocycle as

```text
Qx=T^(c_Q(x))x.                                          (4.1)
```

Mixing implies that `T` is aperiodic, so `Qx=x` exactly when `c_Q(x)=0`,
modulo null sets.

### Theorem 4.1 (tight-cocycle selective no-go)

Let `Q_m in [T]`, let `d_m` be arbitrary integers, and suppose

```text
C_(d_m)(Q_m) -> Id strongly.                             (4.2)
```

If the cocycles are tight,

```text
lim_(J->infinity) sup_m mu(|c_(Q_m)|>J)=0,               (4.3)
```

then

```text
d_u(Q_m,Id)=mu(c_(Q_m)!=0) ->0.                          (4.4)
```

#### Proof

The cocycle of `R_m=C_(d_m)(Q_m)` is

```text
c_(R_m)(x)=c_(Q_m)(T^(-d_m)x),                           (4.5)
```

so it has the same distribution.  Choose nested finite generating
partitions `zeta_l`.  For fixed `j!=0`, put

```text
G_(j,l)={x:zeta_l(T^j x)!=zeta_l(x)}.                    (4.6)
```

The sets increase, after replacing `zeta_l` by their cumulative joins, and

```text
mu(G_(j,l)) ->1                                         (4.7)
```

because the generator separates `x` from `T^j x` and `T^j` has no fixed
points.  Strong convergence in (4.2) gives, for every fixed `l`,

```text
p_(m,l):=mu(zeta_l(R_m x)!=zeta_l(x)) ->0.               (4.8)
```

On `{c_(R_m)=j} intersect G_(j,l)` the label in (4.8) changes.  Hence

```text
mu(c_(R_m)=j) <= mu(G_(j,l)^c)+p_(m,l).                  (4.9)
```

Fix `J`; choose one `l` making the first term small for all
`0<|j|<=J`, then let `m` tend to infinity.  Summing (4.9) and finally using
(4.3) proves `mu(c_(R_m)!=0)->0`.  Equation (4.5) transfers this to `Q_m`,
which is (4.4).  QED.

The same proof works for probabilities `eta_m` on `[T]`.  If

```text
integral mu(|c_Q|>J)d eta_m(Q)
```

is uniformly tight and the mean label-change error of one remote conjugate
tends to zero on every fixed partition, then

```text
integral d_u(Q,Id)d eta_m(Q) ->0.                        (4.10)
```

Its anchor barycenter consequently tends strongly to `Id`, never to a
nontrivial ergodic Markov operator.

Thus every proposed selective symmetry with a nontrivial anchor effect must
have a positive amount of orbit-cocycle mass beyond every fixed bound.

## 5. Escape is universal inside finite fibers

The conclusion of Theorem 4.1 is sharp and does not by itself supply
rigidity.

### Lemma 5.1 (arbitrarily long fiber stabilizers)

Let `T` be ergodic and aperiodic, let `beta={B_1,...,B_q}` be finite, and
let `N>=1`.  There is `R in [T]` such that

```text
R B_b=B_b                    for every b,                (5.1)
c_R(x)>N                     for almost every x.         (5.2)
```

For a positive-measure atom `B_b`, let `T_(B_b)` be the first-return
induced automorphism.  It lies in the restricted full group and its positive
integer cocycle is at least one.  Define

```text
R|_(B_b)=(T_(B_b))^(N+1).                                (5.3)
```

The pieces combine to a global full-group map satisfying (5.1)--(5.2).

If `beta_l` are nested and generate `B`, applying Lemma 5.1 with `N=l`
gives

```text
R_l -> Id strongly,
c_(R_l)>l almost everywhere,
d_u(R_l,Id)=1.                                          (5.4)
```

Thus strong probability-algebra convergence can coexist with total escape
of the orbit cocycle and maximal uniform distance.

There is also no finite-table cost to adding escape.  Suppose `Q_0 in [T]`
preserves `beta` and has a desired action on a finite anchor partition
`alpha`.  Choose `K` so that `|c_(Q_0)|<=K` off a set of arbitrarily small
measure.  Apply Lemma 5.1 to `alpha join beta` with return power larger than
`K+N`, and put

```text
Q=R Q_0.                                                 (5.5)
```

Then `Q` still preserves `beta`, and

```text
Q^(-1)A=Q_0^(-1)A       for every A in alpha,            (5.6)
```

while `|c_Q|>N` off the chosen small exceptional set.  Consequently every
near-minimizer in Theorem 2.1 can be replaced by one whose cocycle escapes
arbitrarily far, without changing the finite anchor or remote errors.

This also shows why qualitative mixing cannot use the large cocycle values
uniformly.  The cocycle cells and the functions they select move with the
time.  A uniform estimate would amount to strong/alpha mixing in the
supremum over moving sets, and even for a mixing automorphism

```text
sup_(A,B)|mu(A intersect T^(-n)B)-mu(A)mu(B)|
```

does not tend to zero: take `B=T^n A`.  Long jumps are necessary for a
selective tower construction but are not a source of ordinary-mixing
uniformity.

## 6. Exact Rokhlin-tower ledger

Let

```text
U=disjoint_union_(t=0)^(H-1) T^t B,
mu(U)>=1-epsilon.                                       (6.1)
```

Allow a measurable permutation `pi_b in Sym({0,...,H-1})` in each column
and define

```text
Q(T^t b)=T^(pi_b(t))b,                                  (6.2)
```

extending `Q` by the identity outside `U`.  Its tower cocycle is
`pi_b(t)-t` and has absolute value below `H`.

Fix a signed integer `d`, `|d|<H`.  For

```text
I_d(b)={t in {0,...,H-1}:
        0<=t+d<H and 0<=pi_b(t)+d<H},                   (6.3)
```

at most `2|d|` levels are excluded, and on the remaining levels

```text
C_d(Q)(T^(t+d)b)=T^(pi_b(t)+d)b.                         (6.4)
```

Hence the common safe set has measure at least

```text
1-epsilon-2|d|/H.                                       (6.5)
```

For a finite partition `gamma`, let

```text
N_gamma(R)=mu({x:gamma(Rx)!=gamma(x)}).                 (6.6)
```

The exact name ledger is

```text
|N_gamma(C_d(Q))
 -integral_B sum_(t in I_d(b))
    1_{gamma(T^(pi_b(t)+d)b)!=gamma(T^(t+d)b)}dmu(b)|
 <=epsilon+2|d|/H.                                      (6.7)
```

For all remote times simultaneously the safe error is at most

```text
epsilon+(2/H)sum_i |d_i(m)|.                            (6.8)
```

A tower meant to compare all translated level permutations with vanishing
boundary error must therefore have

```text
H_m >> sum_i |d_i(m)|.                                  (6.9)
```

On that safe part, however, (6.7) says exactly that the shifted
permutation must preserve every remote name while the unshifted permutation
randomizes or transports the anchor name.  Summing over columns is the
finite partition problem of Theorem 2.1.  Making the tower taller removes
the term (6.8); it does not alter the irreducible table cost (2.13).

If the anchor effect remains nontrivial while the remote conjugate tends to
`Id`, Theorem 4.1 further says that a positive fraction of the permutations
`pi_b` must have displacements tending beyond every fixed bound.  Lemma 5.1
shows that such long displacements can always be inserted inside the name
fibers.  Thus the full tower ledger is

```text
boundary error     = epsilon+O(sum_i|d_i|/H),
bounded-jump mass  -> 0,
remaining error    = joint anchor--remote table defect. (6.10)
```

No collision, random tower offset, or height diagonalization changes the
last term.

## 7. Fixed maps, central sequences, and coherence

### 7.1 A fixed orbit map cannot work

For fixed `Q in [T]`, let `E_j={c_Q=j}`.  Twofold mixing gives the exact
weak-operator limit

```text
V_(C_n(Q)) -> P_Q:=sum_(j in Z)mu(E_j)V_(T^j)
        as |n|->infinity.                               (7.1)
```

For bounded `f,g`, decompose the matrix coefficient over `T^nE_j`; each
fixed term factors by mixing, and the cocycle tail is uniformly bounded by
`sum_(|j|>J)mu(E_j)`.  If the left side converged strongly to `I`, then
`P_Q=I`.  Strict convexity of Hilbert space forces every `T^j` of positive
weight to be the identity, hence `j=0` and `Q=Id`.  Therefore no fixed
nontrivial tower or orbit-full-group map can be the desired anchor symmetry.

### 7.2 Centrality on fixed and moving scales

A central sequence for the hyperfinite relation controls commutators with
each **fixed** full-group element.  This gives no estimate for the moving
powers `T^(d_i(m))`.  Conversely, if a sequence were uniformly central on
the required moving scales,

```text
d_u(C_(d_i(m))(Q_m),Q_m)->0,                             (7.2)
```

then remote strong convergence to `Id` would also force `Q_m->Id`
strongly, eliminating the anchor action.  Følner plateaux wider than the
whole tuple are therefore diagonal, not selective; plateaux narrower than
the tuple have no control at the prescribed endpoints.

Weakly central long-return maps such as (5.4) are abundant, but they
converge strongly to `Id` and carry no fixed anchor symmetry.  Almost
invariant sets similarly yield synchronous weak-homoclinic averages only;
they do not give individual convergence on an arbitrary sparse sequence.

### 7.3 Three notions of coherence

There are three genuinely different diagonalizations.

* **Uniform coherence.**  If `Q_m` is Cauchy in `d_u`, its limit `Q` belongs
  to `[T]`.  Moreover

  ```text
  d_u(C_(d_m)(Q_m),C_(d_m)(Q))=d_u(Q_m,Q).               (7.3)
  ```

  Thus remote strong convergence to `Id` makes `C_(d_m)(Q)->Id` strongly;
  (7.1) forces `Q=Id`.  A nontrivial coherently nested tower map cannot
  arise in this topology.

* **Strong probability-algebra coherence.**  If `Q_m->S` strongly, Lemma
  1.1 passes the exact graph symmetry and yields
  `(S x Id^s)_*lambda=lambda`.  Conversely, finite fiber matching and a
  diagonal sequence of generating partitions construct such `Q_m` exactly
  when this coordinate invariance already holds.  The forward passage also
  remains valid if the strong Koopman limit happens to be a fixed
  measure-preserving endomorphism; this observation supplies no automatic
  construction of such a limit.

* **Weak graph-joining coherence.**  Compactness always permits
  `V_(Q_m)` to converge weakly to a Markov operator.  This is not strong
  enough for the marginal estimate (1.4): the second test vector is the
  moving conditional function carried by `lambda_m`.  Convexifying across
  different indices also loses (0.3), because the time tuple changes with
  the index.  Convexification within one index is exactly the randomized
  problem already measured by (2.13).

The next section gives an exact graph countermodel to the third proposed
standardization.

## 8. Gaussian graph countermodel to weak standardization

Let `H=l^2(Z;R)` with basis `(e_k)`.  Define orthogonal involutions

```text
U_m e_k=e_(m-k).                                        (8.1)
```

For fixed `j,k`, `<U_m e_j,e_k>` is eventually zero, hence

```text
U_m ->0 weakly.                                         (8.2)
```

Its fixed space `F_m=ker(U_m-I)` is infinite-dimensional.  The vector

```text
v_m=(e_0+e_m)/sqrt(2) in F_m,
v_m -> e_0/sqrt(2) weakly.                              (8.3)
```

Let `E_m` be an increasing finite-dimensional subspace with dense union and
containing `e_0`.  Choose an orthogonal `W_m` such that

```text
W_m v_m=e_0,        E_m subset W_m F_m.                 (8.4)
```

This is possible because both `F_m` and its orthogonal complement are
infinite-dimensional.  Put

```text
R_m=W_m U_m W_m^(-1).                                   (8.5)
```

Then `R_m` fixes `E_m` pointwise, so

```text
R_m ->I strongly.                                       (8.6)
```

On the other hand,

```text
<W_m e_0,e_0>=<e_0,W_m^(-1)e_0>
              =<e_0,v_m>=1/sqrt(2).                    (8.7)
```

Pass to a weakly convergent subsequence of `W_m`; its limit is nonzero.

Let `(Omega,mu)` be the standard Gaussian probability space over `H` and
put hats over orthogonal maps for their Gaussian automorphisms:

```text
Q_m=hat(U_m),       S_m=hat(W_m),       P_m=hat(R_m).    (8.8)
```

Second quantization and (8.2) give

```text
V_(Q_m) ->Theta weakly on L2(Omega);                    (8.9)
```

on every positive Wiener chaos, matrix coefficients are finite sums of
products of matrix coefficients of `U_m`.  Equation (8.6) gives

```text
P_m ->Id strongly in Aut(Omega,mu).                     (8.10)
```

Consider the singular graph joinings

```text
rho_m=(Id,S_m)_*mu.                                     (8.11)
```

They have fixed marginals and the exact symmetry

```text
(Q_m,P_m)_*rho_m=rho_m,                                 (8.12)
```

because `P_m=S_m Q_m S_m^(-1)`.  Nevertheless every rectangle cluster is
nonproduct.  Indeed the joint characteristic function of the two standard
Gaussian coordinates associated with `e_0` has cross covariance
`1/sqrt(2)` by (8.7), whereas the product joining has cross covariance zero.
This is detected by bounded complex exponentials, so it survives rectangle
limits.

Thus even the conjunction

```text
finite-stage measures are graph measures,
exact conjugate invariance,
anchor maps ->Theta weakly,
remote maps ->Id strongly                              (8.13)
```

does not permit replacing the moving anchor maps by the fixed Markov
polymorphism `Theta`.  The missing hypothesis in the actual problem is the
specific common-power identity `S_m=T^(d_m)` together with one fixed source
system; generic compactness or Gaussian/Markov standardization cannot
supply it.  The countermodel is not claimed to be an off-diagonal cluster
of one mixing `Z`-automorphism.

## 9. Adversarial tests and quantifier audit

### 9.1 Pure top parity

For signs `(X_0,...,X_s)` with law

```text
2^(-(s+1))(1+rho product_(i=0)^s X_i),    |rho|<=1,      (9.1)
```

every proper marginal is product.  For the sign partition of `X_0` and
the complete remote partition,

```text
D(alpha,beta)=|rho|.                                    (9.2)
```

Hence every randomized selective family pays at least `|rho|` in
(2.13), although all proper remote subtables have zero cost.  Conditional
averaging inside the remote fibers attains equality.  Adding an atomless
coordinate realizes all the full-group matching statements exactly.  This
is a finite static stress model, not a `Z`-counterexample.

### 9.2 Bernoulli systems

In a Bernoulli shift, local transformations supported on an expanding
anchor window and shifted away from all remote windows give genuine
selective symmetries outside `[T]`; this is the familiar ergodic
homoclinic mechanism.  For full-group maps, once the fixed cylinder windows
are disjoint, `D(alpha,beta_m)=0` and Theorem 2.1 constructs moving
fiberwise interpolants.  Theorem 4.1 correctly says that their orbit
cocycles must escape.  Thus the new no-go does not falsely exclude the
standard Bernoulli proof.

### 9.3 Mixing rank one and homoclinically hostile systems

Known mixing rank-one systems may have trivial weakly homoclinic group.
Consequently a universal proof cannot demand a fixed or weakly homoclinic
anchor group even on a class where multiple mixing is known.  Moving
full-group maps exist at each finite level only because the required joint
tables are already asymptotically product; towers alone do not establish
that fact.

### 9.4 Arbitrarily slow mixing

For fixed finite `alpha,gamma_i` and fixed tolerance, ordinary mixing gives
thresholds only for fixed two-block tests.  The partition `beta_m` in
(2.14) moves and contains all remote roles.  Its number and geometry of
atoms may grow after any previously chosen threshold.  Taking `H_m` after
the tuple makes (6.8) small but leaves (2.16) unchanged.  No rate of mixing
has been inserted into the argument.

### 9.5 Slow component selectors

The almost-invariant selectors recovered in R-121 are moving functions of
the complete remote row.  Hyperfinite averaging inside their fibers keeps
their conditional expectation, exactly as (3.1).  Weak convergence of
anchor graph maps tests only fixed functions and can miss such moving
selectors; the moving fixed vectors `v_m` in the Gaussian construction are
the Hilbert-space analogue.  Nothing here exchanges a weak limit with a
moving decoder.

### 9.6 Signed times and the least-order induction

All conjugation and tower errors use `|d_i(m)|`; no positivity is assumed.
Alternatively, after a subsequence order the times, anchor the least one,
and all remaining differences are positive.  At a least failed order
`r=s+1`, every proper coordinate marginal of a cluster is product.  The
cost in (2.16) concerns the one remaining full anchor-versus-remote table,
not merely configurations in which every absolute time tends to infinity.

## 10. Surviving theorem and first unresolved step

The branch proves the following complete implication diagram:

```text
fixed nontrivial Q in [T]
   --remote conjugates cannot tend Id;                   (10.1)

moving Q_m with tight orbit cocycles
   + one remote strong-Id conjugate
   => Q_m ->Id uniformly;                               (10.2)

moving/random Q_m with escaping cocycles
   => arbitrary finite fiber matching remains possible; (10.3)

random anchor ->Theta strongly
   + all remote conjugates ->Id in mean strongly
   <=> anchor independent of the joint remote block;     (10.4)

weak anchor graph limit ->Theta
   + remote strong Id
   -/-> product cluster.                                 (10.5)
```

The exact first missing lemma would have to use more than hyperfiniteness,
amenability, tower boundary control, cocycle escape, or weak graph
compactness.  It must show that the **single-generator off-diagonal origin**
prevents the long-return fiber matchings of Section 5 from retaining the
nonzero limiting cost (2.16).  For one fixed cluster, vanishing of that cost
is exactly its anchor--remote independence; at a least failed order it is
equivalent to product of the cluster.  Thus it cannot be invoked as a
standard tower or full-group interpolation lemma.

A genuinely new continuation would need an identity coupling the orbit
cocycle cells at several tuple indices, while remaining weaker than simply
postulating (10.4).  Finite-stage orbit matching exhausts every constraint
visible on a single tuple, and uniform cross-stage coherence collapses by
Section 7.  Any viable coherence must therefore be neither finite-table
matching, nor uniform convergence, nor mere weak graph convergence.

**Status.**  Tight-cocycle, fixed-map, canonical amenable-average, ordinary
tower-permutation, randomized interpolation, and weak-polymorphism
standardization routes are resolved by the exact theorems above.  The
origin-sensitive cross-stage long-cocycle compatibility remains the only
possible reopening of this family.
