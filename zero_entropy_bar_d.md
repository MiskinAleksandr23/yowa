# R-106: zero-entropy process geometry, bar-d, and escaping copying radii

## 1. Scope and verdict

This round starts with the exact Pinsker reduction, and then works only with
finite orbit codings of the resulting zero-entropy system.  It does not assume
that the original transformation has finite entropy, a finite generator, the
K property, Bernoullicity, finite determination, rank one, or a quantitative
mixing rate.

There is a useful exact fact which is stronger than upper semicontinuity of
entropy.  If a zero-entropy process is copied to finitely many moving time
axes, then every weak limit of the multitrack graph processes still has zero
entropy.  For one finite partition `P`, its `L`-block entropy is bounded by
`r` times the base `L`-block entropy, uniformly in the translated tuple.  At a
least failed order the product proper marginals give the complementary lower
bound `(r-1)` times the base block entropy.

This does not yield bar-d compactness or finite determination.  For every
nontrivial finite coding of a mixing zero-entropy transformation, the exact
two-track graph processes

```text
Gamma_n = Law((Y_t,Y_(t+n))_(t in Z))
```

converge weakly to the independent product process and have exactly the same
entropy rate zero as that product, but their bar-d distance from the product
is bounded below by a fixed positive constant.  Graphs at widely separated
lags are likewise uniformly bar-d separated.  Thus even weak convergence
plus equality of entropy rates does not provide the copying compactness that
would be needed here.

The corresponding block-entropy array is an actual, rowwise subadditive
double-limit counterexample.  At fixed block length it tends to twice the
base block entropy, whereas at fixed lag and growing block length it tends to
one copy of the base entropy.  Either behavior can be forced on a prescribed
diagonal.  Hence no minimax argument based only on zero entropy,
subadditivity, and the translated-block bound can exchange the two limits.

## 2. Exact Pinsker reduction and legitimate finite coding

Let `(X,B,mu,T)` be an invertible probability-preserving transformation of a
standard probability space, and let `Pi(T)` denote its completed Pinsker
sigma-algebra.  The imported theorem is the following relative theorem; its
hypotheses and conclusion are recorded because no K hypothesis may be placed
on `T` itself.

> **Relative Pinsker--K theorem.**  The extension over `Pi(T)` is relatively
> K and is relatively mixing of every finite order.  Thus, for every finite
> `s`, bounded `f_0,...,f_(s-1)`, and integer tuples satisfying
> `min_(i!=j)|n_i-n_j| -> infinity`,
> ```text
> || E(product_i U^(n_i)f_i | Pi(T))
>       - product_i U^(n_i)E(f_i|Pi(T)) ||_2 -> 0.       (2.1)
> ```
> In particular, if the Pinsker factor is mixing of order `s`, then `T` is
> mixing of order `s`.

This is a relative theorem in the standard Lebesgue category; it does not
require finite entropy of the ambient system.

Suppose that `T` is mixing but not mixing of all orders, and let `r>=3` be
the least failed order.  Factors inherit mixing at every already established
order.  Equation (2.1) therefore implies that the Pinsker factor is mixing
through order `r-1` and fails order `r`.  By definition it has entropy zero.
It is nontrivial, since the trivial factor is mixing of every order.  Hence the
least-order obstruction may be studied in a nontrivial mixing zero-entropy
system, with no loss of the arbitrary pairwise-separation quantifier.

There are two legitimate ways to pass to a finite alphabet.

1. For fixed witnessing sets, use the finite symbol consisting of their
   indicator functions.  This always gives a finite orbit coding, without a
   generator theorem.
2. Only after passing to the nontrivial zero-entropy Pinsker factor, Krieger's
   prescribed-distribution generator theorem gives a fair binary generator:
   the factor is ergodic and aperiodic and `0<log 2`.  Witnessing sets can be
   approximated by fixed cylinders in this generator.

The second option does not say that all roles are witnessed by the same
one-coordinate atom.  In general the roles are different fixed functions of
one fixed finite cylinder partition.  This causes no problem below: all
entropy estimates have a role-dependent version.  Approximation is uniform
in the moving tuple because

```text
|mu(intersection_i T^(-n_i)A_i)
   -mu(intersection_i T^(-n_i)B_i)|
 <= sum_i mu(A_i triangle B_i).                         (2.2)
```

Thus no finite-generator assumption leaks back to the original system.

## 3. The uniform translated-block entropy theorem

Let `P` be a finite partition, write `Y_t(x)=P(T^t x)`, and put

```text
P^[0,L) = join_(t=0)^(L-1) T^(-t)P,
E_P(L)  = H_mu(P^[0,L)).                               (3.1)
```

For an integer `r`-tuple `n^m=(n_0^m,...,n_(r-1)^m)`, define the stationary
multitrack graph law

```text
gamma_m = Law((Y_(t+n_i^m))_(i<r,t in Z)).             (3.2)
```

Let `Q` be the time-zero partition on the alphabet `A^r` of the multitrack
process.

**Lemma 3.1 (uniform translated-block bound).**  For every `m` and `L`,

```text
H_(gamma_m)(Q^[0,L))
 = H_mu(join_(i<r) join_(t=0)^(L-1)
             T^(-(n_i^m+t))P)
 <= r E_P(L).                                          (3.3)
```

If `gamma_m -> gamma` weakly as stationary finite-alphabet process laws,
then

```text
H_gamma(Q^[0,L)) <= r E_P(L)       for every L,         (3.4)
h_gamma(shift,Q)=0                 if h_mu(T,P)=0.       (3.5)
```

**Proof.**  The equality in (3.3) is the graph parametrization.  Entropy of
a join is at most the sum of the entropies of its factors, and stationarity
makes the entropy of every translated length-`L` block equal to `E_P(L)`.
This proves (3.3).  At fixed `L`, Shannon entropy is continuous on the finite
simplex of `L`-block laws, so (3.4) follows.  Divide (3.4) by `L` and let `L`
tend to infinity.  There is no exchange of the `m` and `L` limits in this
argument.  QED.

The role-dependent version is

```text
H_(gamma_m)(join_(i<r) (P_i)^[0,L))
 <= sum_(i<r) H_mu((P_i)^[0,L)),                        (3.6)
```

so every finite coordinate coding of a graph limit of a zero-entropy system
has entropy zero.  In fact the same conclusion holds for every finite
self-joining of zero-entropy systems: finite joins of coordinate partitions
have entropy at most the sum of the coordinate entropies, and those
coordinate partitions generate the product sigma-algebra.  The graph origin
is useful for (3.3), but is not needed for this last qualitative statement.

At a least failed order, a separated cluster law has every proper process
marginal equal to the corresponding product law.  Indeed, fixed cylinders
inside `k<r` roles are fixed functions translated by `k` pairwise separated
times, and mixing of order `k` applies.  Consequently, for every
`I subset {0,...,r-1}` with `|I|=r-1`,

```text
H_gamma(Q^[0,L))
 >= H_(gamma^I)((Q^I)^[0,L))
 = (r-1)E_P(L).                                        (3.7)
```

Combining (3.4) and (3.7) gives the exact profile interval

```text
(r-1)E_P(L) <= H_gamma(Q^[0,L)) <= rE_P(L).            (3.8)
```

If `gamma` is nonproduct, its block total correlation

```text
D_gamma(L)=rE_P(L)-H_gamma(Q^[0,L))                    (3.9)
```

is positive for all sufficiently large `L` after choosing a coding that sees
the defect, and is nondecreasing under enlargement of the blocks.  But (3.8)
only says `0<D_gamma(L)<=E_P(L)`.  Both sides divided by `L` tend to zero.
There is no positive-rate contradiction.

## 4. A sharp bar-d separation theorem

Let `nu` be the law of the `P`-name `Y` on `A^Z`, and let

```text
p_a=mu(P=a),
c_P=1-sum_(a in A) p_a^2.                              (4.1)
```

The partition is nontrivial exactly when `c_P>0`.  For `n in Z`, let

```text
Gamma_n = Law((Y_t,Y_(t+n))_(t in Z))                 (4.2)
```

as a stationary process on the alphabet `A^2`.  For stationary laws `rho`
and `sigma` on a common finite alphabet, use Ornstein's metric

```text
bar-d(rho,sigma)
 = inf_xi xi{Z_0 != W_0},                              (4.3)
```

where the infimum is over stationary joinings `xi` of the two processes.

**Theorem 4.1 (weak and entropy convergence without bar-d convergence).**
If `T` is mixing and `h_mu(T,P)=0`, then, as `|n|->infinity`,

```text
Gamma_n -> nu tensor nu        weakly,                 (4.4)
h(Gamma_n)=h(nu tensor nu)=0,                           (4.5)
bar-d(Gamma_n,nu tensor nu) >= c_P/2.                  (4.6)
```

Moreover, for all `n,m`,

```text
bar-d(Gamma_n,Gamma_m)
 >= (1/2)mu{Y_n != Y_m},                               (4.7)
```

and the right side tends to `c_P/2` when `|n-m|->infinity`.

**Proof.**  A rectangle cylinder in the two tracks of `Gamma_n` is an
intersection `B intersect T^(-n)C` for two fixed cylinder events `B,C` in
the base process.  Mixing proves (4.4), first for rectangles and then for
all finite cylinders.  Equation (4.5) follows either from Lemma 3.1 or from
subadditivity of entropy over the two zero-entropy coordinate factors.

Take any stationary joining of a process `Z` with law `Gamma_n` and a
process `W` with law `nu tensor nu`, and set

```text
epsilon=P(Z_0 != W_0).
```

Under the product law, `W_n^1` and `W_0^2` are independent with common
one-symbol law `p`, so

```text
P(W_n^1 != W_0^2)=c_P.                                (4.8)
```

Under the graph law, `Z_n^1=Z_0^2` identically.  Therefore

```text
{W_n^1 != W_0^2}
 subset {W_n^1 != Z_n^1} union {Z_0^2 != W_0^2}.
```

Stationarity bounds both terms on the right by `epsilon`, proving
`c_P<=2epsilon`.  Taking the infimum proves (4.6).

For a joining of `Gamma_n` and `Gamma_m`, use
`Z_n^1=Z_0^2` and `W_0^2=W_m^1`.  The same union bound gives

```text
P(W_n^1 != W_m^1) <= 2epsilon,
```

which is (4.7).  Mixing makes the two symbols on the left asymptotically
independent as `|n-m|` tends to infinity, proving the last assertion.  QED.

The theorem has three immediate consequences.

1. The family of time-shift graph processes is not bar-d precompact.  A
   sequence of lags with pairwise differences tending to infinity is
   eventually uniformly separated by almost `c_P/2`.
2. Fixed-block weak convergence together with exact convergence of entropy
   rates does not imply bar-d convergence at entropy zero.  In the usual
   finite-determination criterion, `Gamma_n` has block laws approaching
   those of `nu tensor nu` and has exactly the same entropy rate, yet (4.6)
   stays positive.  Thus no finite-determination or copying conclusion is
   available from the present hypotheses.  No appeal to the classification
   of finitely determined processes is needed; (4.6) is a direct witness.
3. Projection from an `r`-track alphabet to any two roles does not increase
   bar-d.  Hence every separated multitrack graph family inherits the same
   obstruction from its two-role projections.

This is already an off-diagonal graph-origin example from one mixing
transformation, not merely an arbitrary invariant joining.  Thus retaining
the graph tag does not rescue bar-d precompactness.

## 5. The exact subadditive double array

The failure of a common block scale can be seen without any process metric.
For `n>=0`, put

```text
F_n(L)=H_mu(P^[0,L) join T^(-n)P^[0,L)).              (5.1)
```

For each fixed `n`, `L -> F_n(L)` is the block entropy of the stationary
two-track process `Gamma_n`, and is therefore subadditive.  It also satisfies

```text
E_P(L) <= F_n(L) <= 2E_P(L).                          (5.2)
```

There are two exact, incompatible iterated limits.

**Lemma 5.1 (hostile iterated limits).**  If `T` is mixing and
`h_mu(T,P)=0`, then

```text
for every fixed L:   F_n(L) -> 2E_P(L) as n->infinity, (5.3)
for every fixed n:   F_n(L)=E_P(L+n) for L>=n,         (5.4)
                     F_n(L)/E_P(L) -> 1 as L->infinity. (5.5)
```

**Proof.**  At fixed `L`, mixing makes the two finite partitions in (5.1)
asymptotically independent.  Entropy is continuous on their finite joint
simplex, proving (5.3).  When `L>=n`, the two integer intervals
`[0,L)` and `[n,n+L)` have union `[0,n+L)`, proving (5.4).

For completeness, let `e_L=E_P(L+1)-E_P(L)`.  Increasing conditioning makes
`e_L` decrease to `h_mu(T,P)=0`.  For fixed `n`,

```text
0 <= E_P(L+n)-E_P(L) <= n e_L ->0.
```

Since `E_P(L)>=H(P)>0`, division proves (5.5).  QED.

The obstruction survives every proposed choice of diagonal scale.

**Corollary 5.2 (both diagonals occur).**

1. Given arbitrary `L_j->infinity` and `epsilon_j downarrow 0`, one can
   choose increasing, pairwise increasingly separated `n_j` such that
   ```text
   F_(n_j)(L_j) >= (2-epsilon_j)E_P(L_j).              (5.6)
   ```
2. Given arbitrary increasing lags `n_j` and `epsilon_j downarrow 0`, one
   can choose increasing `L_j>=n_j` such that
   ```text
   F_(n_j)(L_j) <= (1+epsilon_j)E_P(L_j).              (5.7)
   ```

The first statement follows recursively from (5.3), and the second from
(5.5).  These are actual entropy arrays of graph processes from the same
zero-entropy mixing system; they are not merely numerical arrays.  Therefore
rowwise subadditivity, concavity of base block entropy, and ordinary mixing
do not supply a minimax exchange.  The product-like regime uses a block much
shorter than the moving gap, while the one-source regime in (5.4) begins
only after the block spans that gap.

The same phenomenon is the precise obstruction to turning (3.3) into a
uniform one-source bound.  A statement such as

```text
H_mu(join_i T^(-n_i)P^[0,L)) <= (1+o(1))E_P(L)
```

uniformly over separated moving tuples is already false for two tracks by
(5.3).

## 6. Bilateral determinism and escaping decoder radii

Zero entropy does give exact deterministic tails, but not a uniform finite
decoder.  Let `B_P` be the sigma-algebra generated by the whole `P`-name.
If `h_mu(T,P)=0`, then for every integer cutoff `N`,

```text
sigma(Y_t:t>=N)=sigma(Y_t:t<=-N)=B_P                 (6.1)
```

modulo null sets.  Indeed
`H(Y_0 | sigma(Y_t:t>=1))=h_mu(T,P)=0`; shifting and
finite downward induction recover every fixed coordinate from every remote
future.  The reflected argument gives the past.

At finite graph lag, the full track sigma-algebras in `Gamma_n` are equal,
since one track is a shift of the other.  By (6.1), their remote future and
remote past tail algebras are also equal to that whole graph algebra.  In the
weak limit `nu tensor nu`, each coordinate is still bilaterally deterministic,
but the two coordinate algebras are independent and have trivial
intersection.  Thus equality of complete track factors, equality of their
one-sided tails, and bilateral deterministic alignment are not closed under
the graph limit, even after entropy has been shown to remain zero.

The failure can be quantified at the level of finite copying windows.  Put
`p_max=max_a p_a`.

**Lemma 6.1 (copying radii must escape).**  Fix `epsilon<1-p_max`.  For each
`N`, zero entropy permits a finite `M_N>=N` and a decoder

```text
phi_N:A^[N,M_N] -> A
```

such that

```text
P(phi_N(Y_N,...,Y_(M_N)) != Y_0)<epsilon.              (6.2)
```

If `T` is mixing and `P` is nontrivial, the widths `M_N-N` cannot remain
bounded as `N->infinity`.

**Proof.**  Existence follows from (6.1) and martingale approximation by
finite subalgebras.  If `M_N-N<=R` along an infinite sequence, pad every
decoder to a map on `A^[0,R]`.  There are only finitely many such maps.  At
large translation `N`, mixing makes `(Y_0,(Y_N,...,Y_(N+R)))` approach the
product of its marginals, uniformly over that finite set of decoders.  Under
the product law no decoder predicts `Y_0` with success probability greater
than `p_max`.  Hence the error has liminf at least `1-p_max`, contradicting
(6.2).  QED.

Thus the deterministic-tail copying supplied by zero entropy necessarily
uses moving templates of unbounded length.  This is exactly the nonuniformity
that a least-order induction cannot absorb: ordinary mixing tests fixed
decoder events, not a new decoder whose window grows with the tuple.

## 7. A zero-entropy proper-independent stress model

The graph example above is the decisive test for bar-d because it is already
generated by one mixing transformation.  A separate compact model records
what zero entropy, proper-product marginals, and bilateral determinism alone
permit.  It is deliberately not offered as an off-diagonal limit or as a
mixing example.

Fix `s>=3`.  Let `q_1=s` and let `q_2,q_3,...` be pairwise coprime integers,
also coprime to `s`.  Put

```text
G=product_(k>=1) Z/q_k Z,
R(x)=x+(1,1,...),                                      (7.1)
```

with Haar measure `mu`.  The Chinese remainder theorem shows that the orbit
of `(1,1,...)` is dense; Haar rotation is ergodic, aperiodic, and has entropy
zero.  It is not mixing.

Define an `s`-fold invariant joining `eta` as follows.  In the first finite
coordinate choose `(x_0,...,x_(s-1))` uniformly subject to

```text
sum_(i<s)x_i=0 mod s,                                  (7.2)
```

and in every coordinate `k>=2` choose all roles independently with Haar law.
Adding one to every role changes the sum in (7.2) by `s`, so `eta` is
invariant under `R^(x s)`.  Every `s-1` roles are independent with law
`mu^(s-1)`, but `eta!=mu^s`.  Its density with respect to `mu^s` is
`s 1_(7.2)`, and hence

```text
D(eta || mu^s)=log s.                                  (7.3)
```

For any finite partition `P`, data processing gives for the role `L`-block
law

```text
0 < sE_P(L)-H_eta(Q^[0,L)) <= log s                    (7.4)
```

once the blocks see the nonproduct finite coordinate.  Choose a finite
generator, which is legitimate here by Krieger's theorem.  Since `G` is
nonatomic and the zero-entropy future of a generator is the whole
sigma-algebra, `E_P(L)->infinity`; otherwise the increasing generating
partitions would generate a nonatomic sigma-algebra with bounded Shannon
entropy.  Therefore the normalized top entropy defect in (7.4) tends to
zero despite exact nonproduct proper independence.

This model also has deterministic past and future for each role.  Proper
product marginals imply that the literal intersections of any two role
sigma-algebras are trivial: an event measurable in both is independent of
itself, so its probability is zero or one.  Thus pure top-order dependence
need not appear as a fixed factor shared by individual roles.  The model
rules out any proposed theorem using only stationarity, zero entropy,
bilateral determinism, entropy profiles, and proper independence.  Mixing
and the constant-source off-diagonal origin would have to enter through a
new property not present in this model.

## 8. Exact surviving content and remaining gap

The strongest rigorous statements from this family are:

1. every finite graph limit over the zero-entropy Pinsker factor has entropy
   zero, with the uniform finite-block inequality (3.3);
2. at a least failed order its block entropy lies in the exact interval
   (3.8), and its nonproduct information has zero rate;
3. graph measures are not bar-d precompact, even for two roles, by the fixed
   lower bounds (4.6)--(4.7);
4. weak finite-block convergence plus exact entropy-rate agreement does not
   imply finite determination or a copying theorem at zero entropy;
5. the subadditive array (5.1) realizes both incompatible orders of limits;
6. deterministic future/past reconstruction exists, but every sufficiently
   accurate remote finite decoder has an escaping window size.

The exact missing assertion would be a new origin-sensitive compactness or
alignment theorem: it would have to turn the singular equality of whole
track factors at every finite graph stage into a fixed finite-template
relation, a bar-d compact family, or a lower-arity factor in the weak limit.
The two-track sequence `Gamma_n -> nu tensor nu` proves that no such theorem
can follow from zero entropy, ordinary mixing, fixed-block convergence,
equality of entropy rates, bilateral determinism, or the bare graph origin.
For an `r`-fold nonproduct cluster, adding the top defect to those data is the
only new ingredient; proving that it forces the desired alignment would
eliminate exactly the least-order obstruction and is therefore theorem
strength unless an additional off-diagonal identity is first derived.

This branch supplies a closed zero-entropy theorem and sharp countertests,
but no induction from order `r-1` to order `r`.  It should be reopened only
if another mechanism yields a uniform copying radius, a bar-d tightness
estimate, or a fixed shared factor from an identity peculiar to the full
top-order off-diagonal defect.
