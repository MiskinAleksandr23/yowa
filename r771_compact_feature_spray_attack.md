# R-771B: compact-tight feature spraying modulo the common graph gauge

## 0. Verdict

The fixed finite feature catalogue in R-770 can be weakened substantially.
The natural sufficient condition is **weighted strong-`L2` compact
tightness after one common packet gauge**.

Write a positive adaptive spray as

```text
S_n=sum_(i in I_n)a_(n,i)U^[s_(n,i)]g_(n,i),
a_(n,i)>=0,                 sum_i a_(n,i)=1.       (0.1)
```

Weights at equal shifts must first be aggregated:

```text
A_n(t)=sum_(i:s_(n,i)=t)a_(n,i),
delta_n=max_t A_n(t).                              (0.2)
```

Assume `delta_n->0`.  A common gauge `tau_n` replaces

```text
(s_(n,i),g_(n,i))
 by (s_(n,i)+tau_n,U^[-tau_n]g_(n,i))             (0.3)
```

and leaves every summand in (0.1) unchanged.  Suppose one sequence
`tau_n` can be chosen so that, for every `epsilon>0`, there is a compact
`K_epsilon subset L2_0(mu)` with

```text
sum_i a_(n,i)
 dist(U^[-tau_n]g_(n,i),K_epsilon)^2<epsilon^2    (0.4)
```

for all sufficiently large `n`.  Then mixing implies

```text
||S_n||_2->0.                                      (0.5)
```

Consequently every uniformly `L2`-bounded moving response reader sees
`o(1)`.  This is the exact replacement

```text
G_PG-fixed-feature-spray
 -> G_PG-compact-tight-spray
 -> G_PG-synchronized-root.                        (0.6)
```

Condition (0.4) is weighted: a vanishing amount of feature mass may escape
every compact set.  It is strictly weaker than requiring all features to
belong to one finite or precompact catalogue.

Three qualifications are binding.

1. Tightness must be in the strong `L2` topology.  Bounded sets are weakly
   relatively compact, but weak compactness gives no uniform mixing.
2. Only one common gauge `tau_n` is allowed.  Branchwise orbit quotients
   make the condition vacuous and can collapse all effective shifts.
3. `delta_n` is the largest aggregate shift atom, not the largest displayed
   branch weight.

A fixed finite physical color dictionary plus transverse root-cycle
incidence does **not** supply (0.4).  In the Bernoulli shift, one fixed
coordinate color on an edge with endpoint gap `L_j` gives

```text
g_j=chi_( {0,L_j} ).                               (0.7)
```

For distinct `L_j` these are orthonormal.  Any common gauge is unitary and
preserves that orthonormality.  The uniform empirical laws on arbitrarily
large such packets are not strongly compact-tight.  These payloads occur
on one edge of the standard connected all-two root cycle and use a
dictionary of size one.

Thus the exact ledger is

```text
aggregate diffuse shifts + weighted strong-L2 compact tightness
modulo one common gauge
 -> adaptive spray vanishes in L2;                              PROVED

uniform total boundedness of every feature
 -> weighted compact tightness;                                PROVED,
                                                            stronger

weak compactness / uniform L2 boundedness
 -> adaptive spray decay;                                      FALSE

compactness modulo a separate gauge for every branch
 -> adaptive spray decay;                                      FALSE
                                              countertranslation packet

finite physical color dictionary + root-cycle incidence
 -> weighted compact tightness after one common gauge;          FALSE
                                              Bernoulli edge packet

literal graph origin + conditional root operator
 -> compact-tight image feature law;                            OPEN.
```

The last line is the possible origin-sensitive theorem.  The edge packet
shows that it is not a formal consequence of the color syntax; it does not
show that every conditional image is non-tight.  No nonproduct literal
graph cluster, counterexample, or proof of the universal multiple-mixing
implication is claimed.

---

## 1. The weighted compact-tight spray lemma

Let `U` be the Koopman unitary of a mixing transformation on
`H_0=L2_0(mu)`.

### Lemma 1.1 (compact-tight adaptive Blum--Hanson)

Let the finite sprays (0.1) satisfy (0.2), with `delta_n->0`.  Suppose
there is one common gauge sequence `tau_n` for which (0.4) holds.  Then
`S_n->0` in `L2`.

#### Proof

The gauge identity is exact:

```text
U^[s_(n,i)+tau_n]U^[-tau_n]g_(n,i)
 =U^[s_(n,i)]g_(n,i).                             (1.1)
```

It also translates the shift marginal, so its largest atom remains
`delta_n`.  Work in the gauged frame and suppress `tau_n`.

For a compact set `K subset H_0`, put

```text
omega_K(L)=sup_(u,v in K, |m|>L)|<u,U^m v>|.      (1.2)
```

Then

```text
omega_K(L)->0.                                     (1.3)
```

Indeed, take a finite norm net in `K`.  Mixing makes the correlations of
all pairs of net points small outside one finite interval.  Unitarity and
the boundedness of `K` transfer the estimate uniformly to all `u,v in K`.

Fix `epsilon>0`, choose `K=K_epsilon` from (0.4), and choose
`k_(n,i) in K` so that the weighted mean-square approximation error is at
most `2epsilon^2`.  Set

```text
S_n^K=sum_i a_(n,i)U^[s_(n,i)]k_(n,i).             (1.4)
```

By Cauchy--Schwarz in the probability weights,

```text
||S_n-S_n^K||_2
 <=sum_i a_(n,i)||g_(n,i)-k_(n,i)||_2
 <=sqrt(2)epsilon.                                 (1.5)
```

Let `B_K=sup_(k in K)||k||_2`.  For fixed `L`, the total weight of pairs
whose shift difference has size at most `L` is

```text
sum_t A_n(t)sum_(|u-t|<=L)A_n(u)
 <=(2L+1)delta_n.                                  (1.6)
```

Expanding the norm square in (1.4), using `B_K^2` on the near pairs and
`omega_K(L)` on the far pairs, gives

```text
||S_n^K||_2^2
 <=B_K^2(2L+1)delta_n+omega_K(L).                  (1.7)
```

First let `n->infinity`, then `L->infinity`.  Thus `S_n^K->0`.  Equation
(1.5) gives `limsup_n||S_n||_2<=sqrt(2)epsilon`; send `epsilon->0`.
QED.

### Corollary 1.2 (moving reader and synchronized root)

If `sup_n||R_n||_2<infinity`, then

```text
<R_n,S_n>->0.                                      (1.8)
```

In particular, if a conditional root tail has a finite sum of sprays of
the form (0.1), each satisfying the hypotheses above, plus an `L2`-small
remainder, then

```text
<x_n,P_0M_dV_kappa P_top h_n>->0                  (1.9)
```

for bounded `d` and bounded `x_n`.  Take
`R_n=M_(conjugate(d))x_n` in each spray component.  A fixed finite feature
catalogue is the special case where every `K_epsilon` is that finite set.

---

## 2. Why these are the correct tightness and atom clauses

### 2.1 Aggregate atoms, not displayed weights

Let `I_n={1,...,n}`, put `a_(n,i)=1/n`, `s_(n,i)=0`, and
`g_(n,i)=f` for one nonzero centered `f`.  Every displayed weight tends to
zero, but the aggregate shift atom is one and

```text
S_n=f.                                             (2.1)
```

Thus `max_i a_(n,i)->0` is insufficient unless terms at the same shift have
already been combined without losing their common feature typing.

### 2.2 Strong rather than weak tightness

If the features are uniformly bounded in `L2`, their laws are supported
in a weakly compact ball.  Nevertheless take the Bernoulli shift,
`f=chi_( {0} )`, separated shifts `s_i`, and

```text
g_i=U^[-s_i]f,            a_i=1/n.                 (2.2)
```

Then `delta_n=1/n`, but

```text
S_n=sum_i n^(-1)U^[s_i]g_i=f.                     (2.3)
```

The features in (2.2) are orthonormal, so their uniform laws are not tight
in the strong topology.  Weak compactness cannot replace (0.4).

### 2.3 One common gauge rather than orbit-space compactness

Every feature in (2.2) lies in the single orbit class of `f`.  Hence the
feature set is a singleton after choosing a **different** gauge for each
branch.  But those same gauges change every effective shift to zero, and
the aggregate atom becomes one.  This is exactly (2.3).

The common transformation (0.3) avoids that circularity: it preserves all
shift differences and `delta_n`.  The condition is therefore compactness
modulo the diagonal graph gauge, not compactness in the quotient by
independent orbit translations.

### 2.4 How weak the positive condition is

Uniform containment of all gauged features in one norm-precompact set
implies (0.4) with zero error.  More generally, if
`sup_(n,i)||g_(n,i)||_2<infinity`, then ordinary tightness of the weighted
empirical probability laws in the strong `L2` topology implies (0.4): keep
all but arbitrarily small weight in a compact set and bound the discarded
mean-square distance by the uniform norm bound.

Conversely, (0.4) permits rare arbitrarily complicated features.  It asks
only that their weighted mean-square distance from some compact catalogue
be small.  This is the weakest convenient topological hypothesis for the
uniform-mixing proof (1.2)--(1.7).  The tautological exact minimum would be
`||S_n||_2->0` itself; no claim of logical necessity among all possible
cancellation mechanisms is made.

---

## 3. Fixed physical colors do not give strong feature tightness

Let `T` again be the fair Bernoulli shift and let the entire physical color
dictionary consist of the one centered coordinate sign

```text
f=chi_( {0} ).                                     (3.1)
```

The centered payload of an edge whose endpoint times are `0` and `L` is

```text
f U^L f=chi_( {0,L} )=:g_L.                       (3.2)
```

For distinct positive `L`, the Walsh characters `g_L` are orthonormal.
Take `M` distinct gaps `L_(M,1),...,L_(M,M)` and the uniform feature law

```text
rho_M=M^(-1)sum_(j<=M)delta_(g_(L_(M,j))).         (3.3)
```

For any common gauge `tau_M`, the features
`U^[-tau_M]g_(L_(M,j))` remain orthonormal.

### Proposition 3.1 (uniform orthogonal laws are not compact-tight)

Let `(e_(M,j))_(j<=M)` be orthonormal in a Hilbert space.  For every compact
`K` and every `rho<sqrt(2)/4`, let `N_K(rho)` be the size of a finite
`rho`-net of `K`.  At most `N_K(rho)` of the vectors can have distance less
than `rho` from `K`.  Consequently

```text
M^(-1)sum_(j<=M)dist(e_(M,j),K)^2
 >=rho^2(1-N_K(rho)/M).                            (3.4)
```

#### Proof

If `dist(e,K)<rho`, then `e` lies within `2rho` of one point of the chosen
net.  Two such orthonormal vectors assigned to the same net point would be
at distance less than `4rho<sqrt(2)`, impossible.  Hence each net point
accounts for at most one vector.  The remaining terms have squared
distance at least `rho^2`, proving (3.4).  QED.

Equation (3.4) is invariant under the common unitary gauge.  Therefore the
laws (3.3) fail (0.4) for every gauge sequence.

This edge occurs in the exact transverse incidence used by R-767.  After
identifying one matching with the identity, take the connected all-two
cycle whose `P`-edge `i` joins `Q_i` to `Q_(i-1)`.  Normalize one endpoint
time to zero and let the adjacent endpoint gap be `L_(M,j)`.  The payload
on that edge is (3.2).  Completing the other `r-1` edges with widely
separated endpoint times does not remove it; in the remote tensor product,
different values of `L_(M,j)` already give orthogonal tensors in that edge
factor.

Thus all of the following may hold while compact tightness fails:

```text
one fixed physical color dictionary;
bounded centered edge payloads;
one connected transverse all-two root-cycle incidence;
arbitrarily separated active endpoint gaps;
one common diagonal gauge.                         (3.5)
```

This is a physical-feature no-go, not a joining counterexample.  A
particular conditional operator `V_kappa` could annihilate or compactify
the orthogonal tensors; the parity audit in R-769 is one example of
annihilation on the typed incidence.  What (3.2)--(3.5) prove is that such
compactification cannot come from the finite color dictionary or incidence
syntax alone.  It would have to be an additional theorem about the same
literal graph cluster and its conditional root operator.

---

## 4. The remaining origin-sensitive compactness target

The strongest honest weakening of the R-770 gate is:

### `G_literal-to-compact-tight-spray`

On the actual nested rows carrying a response-weighted root-cycle defect,
there is a positive scalar spray decomposition of the conditional root
tail such that

1. the aggregate shift atoms tend to zero;
2. after one common diagonal gauge, the weighted conditional feature laws
   satisfy (0.4); and
3. the decomposition error tends to zero in `L2` on the same retained
   response row.

Lemma 1.1 and Corollary 1.2 then prove the synchronized-root coefficient is
zero.  The condition is genuinely weaker than the fixed-feature spray of
R-770, but the registered literal graph machinery supplies neither the
scalar spray nor compact tightness of its feature laws.

One could instead impose norm precompactness directly on the conditional
tails `V_kappa h_n`.  Since `h_n->0` weakly and `V_kappa` is bounded, those
tails are weakly null; norm precompactness would force them to converge
strongly to zero.  That closes the coefficient even before spraying.  It
is also not implied by the fixed physical dictionary, as the raw
orthogonal packet shows, and asking it for every top tensor would amount to
compactness of the nonproduct conditional operator.

The remaining possible gain must therefore use more than the size of the
color dictionary: either an origin-specific compactification after
conditioning, or a response-weighted cancellation that does not require
feature tightness.  Neither is presently proved.

---

## 5. Scope

R-771B proves an exact analytic weakening of the fixed-feature hypothesis
and identifies its sharp gauge and atom bookkeeping.  It also proves that
the finite physical color catalogue and root-cycle incidence do not by
themselves give the new hypothesis.  It does not prove or disprove
`G_literal-to-compact-tight-spray` for a nonproduct literal graph cluster,
and it does not settle the universal multiple-mixing theorem.
