# R-540 — Exchangeable Hamming-grid limits, sparse line conditioning, and the top directing defect

## 0. Scope and exact outcome

Let `T` be an invertible mixing probability-preserving transformation and
let `r>=4` be a least failed order.  After normalizing one time to zero and
passing to an ordinary subsequence, write

```text
lambda=lim_m Law_mu((T^(p_i(m))x)_(i in [r])),
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity.                (0.1)
```

Then `lambda` is a nonproduct proper-product joining: every proper
coordinate marginal is the corresponding product marginal.  Let
`(eta_d)` be the literal ordered Hamming hierarchy obtained by repeatedly
using the same row `(p_i(m))`, and put

```text
W_d=[r]^d,                 N_d=r^d.                   (0.2)
```

This note determines exactly what finite and infinite exchangeability is
created by randomizing the addresses and directions of this hierarchy.
The outcome is as follows.

1. Every fixed finite-depth law `eta_d` retains literal one-`T` origin.
   It is an ordinary off-diagonal cluster along additive times

   ```text
   tau_w(k)=sum_(q=1)^d p_(w_q)(m_q(k)),              (0.3)
   ```

   and the `r^d` times in (0.3) can be chosen pairwise separated.  Global
   Hamming relabelings preserve this provenance.  A nontrivial uniform
   average of relabelings is a convex average of graph clusters, not in
   general one graph cluster.
2. Averaging over all axis and alphabet relabelings gives a coherent
   partially exchangeable projective family.  Its exact finite orbits are
   classified by the multiset of equality partitions of the sampled
   vertices in the coordinate directions.  This is exchangeability of
   Hamming incidence, not exchangeability of the `r^d` cells.
3. If the cells are uniformly relabeled as vertices, the resulting law is
   `N_d`-exchangeable and has product pair marginals.  A complete axis line
   has density

   ```text
   q_(d,r)=d r^(d-1) r!/(r^d)_r
           =d(r-1)!N_d/(N_d)_r ->0.                  (0.4)
   ```

   For centered payloads, the exact top coefficient of a uniform ordered
   `r`-tuple is `q_(d,r)` times the symmetrized line coefficient.  Passing
   to `T times T` removes every possible permutation cancellation by a
   sum of squares.  Nevertheless the coefficient still tends to zero.
4. The associated jointly exchangeable marked hypergraphs have edge
   density tending to zero.  Every dense Aldous--Hoover limit therefore
   forgets all line-conditioned information.  Renormalizing by
   `q_(d,r)^(-1)` produces kernels whose `L^2` norms grow like
   `q_(d,r)^(-1/2)`, so bounded U-statistic degeneracy cannot be applied.
5. There is an exact origin-sensitive selector identity.  Select one
   inner address in each of the `r` outer slabs using any pairwise-uniform
   selector coupling `kappa` on `W_d^r`.  The selected top coefficient is

   ```text
   c kappa{U_0=...=U_(r-1)},                          (0.5)
   ```

   where `c` is the marked line coefficient.  Pair independence alone
   bounds the multiplier by `1/N_d`; iid Bernoulli selectors give exactly
   `N_d^(1-r)`.  Thus every selector randomization obtainable from
   separated pair-independent labels loses the defect.  A common selector
   would retain it, but commonness already violates product pair
   marginals.
6. The **convex axis-order average**, rather than one literal ordered
   grid, gives an infinite de Finetti sequence of complete punctured arms.
   The new conclusion is that its directing
   measure `Theta` is almost surely itself a proper-product coupling on
   `r-1` roles.  This follows from the physical vanishing range through
   `2r-4`, not merely from pair independence.  If

   ```text
   g(b)=product_(j=1)^(r-1) f_j(b_j),                (0.6)
   ```

   then the original defect is exactly

   ```text
   c=E[f_0(X_o)Theta(g)].                             (0.7)
   ```

   Independent rematching of the `r-1` roles among `D` arms attenuates it
   by the exact factor `D^(2-r)`.  The aligned statistic instead converges
   to `Theta(g)` and can retain the defect.
7. The square `E Theta(g)^2` is precisely a centered correlation on the
   symmetric difference of two intersecting axis lines, the first
   cardinality allowed by the exact `2r-2` endpoint theorem.  A noisy
   tensor-parity hierarchy realizes it with

   ```text
   Theta(g)=H_o a^(r-1),       E Theta(g)^2=a^(2r-2)>0. (0.8)
   ```

   Its normalized line U-statistic converges in `L^2` to the nonzero line
   coefficient.  Thus infinite block extendibility, conditional
   dissociation, all proper directing marginals, and Hamming
   exchangeability do not force the top response to vanish.

The strongest new theorem is the almost-sure proper-productness of the
axis de Finetti directing measure, together with the exact aligned versus
rematched formulas.  The remaining step would have to annihilate its one
top Hoeffding coordinate by an additional identity peculiar to ordinary
off-diagonal limits.  No such identity is proved here, and no arbitrary
pairwise-independent joining is assumed extendible.

---

## 1. The physical hierarchy and a fixed witness

Let

```text
Gamma_m^(d)z=(S_d^(p_i(m))z)_(i in [r]),
S_d=T^(times W_d),
eta_(d+1)=lim_m (Gamma_m^(d))_*eta_d,
eta_0=mu.                                             (1.1)
```

All limits in (1.1) are ordinary weak limits on a fixed countable
determining algebra, after the one subsequence used to construct the
hierarchy.  The axes remember their chronological order.  We use the
following three certified cell-correlation facts.

### Physical cell facts

For bounded centered payloads on distinct persistent cells of `eta_d`:

```text
(P1) fewer than r cells have zero correlation;
(P2) exactly r cells can have nonzero correlation only if they form one
     complete coordinate-axis line;
(P3) r<k<=2r-4 cells have zero correlation.          (1.2)
```

Fact (P1) is the least-failure product law.  Fact (P2) is the exact
axis-line theorem.  Fact (P3) is the rerooting/low-load theorem; the
slightly stronger known endpoint `k<=2r-3` is not needed until Section 6.
At cardinality `2r-2`, the exact endpoint theorem says that a nonzero
support must be the symmetric difference of two intersecting axis lines.

Choose bounded real centered functions `f_0,...,f_(r-1)` such that

```text
c=int product_(i<r) f_i(x_i) dlambda !=0.            (1.3)
```

The arguments apply termwise to complex payloads after separating real
and imaginary parts.  Bounds may first be proved for `|f_i|<=1` and then
rescaled.

---

## 2. Literal one-`T` provenance at every finite depth

The recursive definition (1.1) uses graph joinings of the systems
`(X^W_d,eta_d,S_d)`.  It is useful to record that it can also be flattened
back to one orbit of the original `T` without changing the ordinary-limit
quantifiers.

### Lemma 2.1 (additive flattening with separation)

For every fixed `d>=1`, there are integer indices

```text
m_1(k),...,m_d(k),        k>=1,                      (2.1)
```

such that, with

```text
tau_w(k)=sum_(q=1)^d p_(w_q)(m_q(k)),   w in W_d,   (2.2)
```

one has

```text
Law_mu((T^(tau_w(k))x)_(w in W_d)) -> eta_d,         (2.3)
min_(u!=v)|tau_u(k)-tau_v(k)| -> infinity.           (2.4)
```

#### Proof

Fix a countable determining algebra of bounded cylinder functions at each
finite depth.  Expanding the recursion (1.1) `d` times shows that every
one of its cylinder integrals is an iterated ordinary limit of

```text
int product_(w in F)
 f_w(T^(sum_q p_(w_q)(n_q))x) dmu(x),                (2.5)
```

where `F subset W_d` is finite.  Successive diagonalization, first on the
first `k` determining functions and then in `k`, chooses (2.1) so that
(2.5) is within `1/k` of the corresponding iterated limit.  This proves
(2.3).

The same choices can be made scale-dominant.  Whenever a new index `n` is
chosen after finitely many older indices, impose in addition

```text
min_(i!=j)|p_i(n)-p_j(n)|
 > k+2 sum_(old q) max_i |p_i(m_q(k))|.              (2.6)
```

This is possible by (0.1).  If `u!=v`, take the last selected scale at
which their digits differ.  Its contribution in
`tau_u(k)-tau_v(k)` dominates the sum of all older contributions by (2.6).
It follows that the modulus of this difference is larger than `k`.
There are only finitely many pairs at fixed `d`, so the constraints can be
imposed simultaneously.  This proves (2.4).  QED.

### Corollary 2.2 (the exact provenance ledger)

Every deterministic permutation of the cells in (2.3), in particular
every Hamming relabeling, is again an ordinary pairwise-separated
off-diagonal cluster of the same `T`.  In contrast,

```text
|G|^(-1)sum_(g in G) g_*eta_d                         (2.7)
```

is only a convex average of such clusters.  A deterministic sequence
`g_k` in a fixed finite group has a constant subsequence, so varying
`g_k` cannot realize a nontrivial average as an ordinary limit.  Cesaro
averaging would realize (2.7), but would replace the required ordinary
limit by a Cesaro limit.

This distinction will be retained below.  Symmetrized laws are legitimate
probability couplings for testing exchangeability implications; they are
not silently promoted to graph joinings.

---

## 3. Exact finite Hamming exchangeability

Let

```text
G_d=(S_r)^d semidirect S_d                               (3.1)
```

act on `W_d`: each copy of `S_r` relabels the alphabet in one coordinate,
and `S_d` permutes the coordinate directions.  This is the automorphism
group of the finite Hamming incidence structure.

For an ordered `k`-tuple `v=(v_1,...,v_k)` of cells and a direction `q`,
let `P_q(v)` be the partition of `[k]` defined by

```text
i equivalent_(P_q(v)) j  iff  v_i(q)=v_j(q).         (3.2)
```

Each `P_q(v)` has at most `r` blocks.

### Proposition 3.1 (complete orbit invariant)

Two ordered `k`-tuples `v,w in W_d^k` lie in the same `G_d` orbit if and
only if

```text
multiset_(q<=d) P_q(v)=multiset_(q<=d) P_q(w).       (3.3)
```

#### Proof

Every alphabet permutation preserves the equality partition in its
coordinate, and an axis permutation only permutes the list of partitions.
Thus (3.3) is necessary.

Conversely, match the directions of `v` to those of `w` so that their
partitions agree.  In one matched direction, equal partition blocks are
labeled by distinct symbols on both sides.  The resulting bijection
between the used symbols extends to a permutation of `[r]`.  Doing this
independently in every direction and then applying the matched axis
permutation sends `v` to `w`.  QED.

For a finite axis set `I` and a total order `prec` on it, let
`eta_(I,prec)` be the corresponding relabeling of the ordered physical
law.  Define the fully Hamming-symmetrized law

```text
tilde_eta_I
 =1/(|I|!(r!)^|I|)
   sum_(prec, (pi_q)_(q in I)) (pi_q)_*eta_(I,prec). (3.4)
```

### Proposition 3.2 (projective partial exchangeability)

The laws `(tilde_eta_I)` are consistent under restriction to any fixed
coordinate face and invariant under `G_I`.  Hence they have a projective
limit over countably many directions.  Every two distinct cells have law
`mu^2`, and every unoriented complete line has law

```text
Sym(lambda)=1/r! sum_(sigma in S_r) sigma_*lambda.   (3.5)
```

#### Proof

Invariance is immediate from the group average.  Restrict (3.4) from `I`
to a face on `J subset I`.  Every total order of `J` has exactly
`|I|!/|J|!` extensions to `I`.  Every chosen alphabet permutation on `J`
has `(r!)^(|I|-|J|)` extensions.  On a deleted direction, the fixed face
symbol has a uniform preimage under its alphabet permutation, and every
one-slab marginal is the same lower physical law.  Ordered face
consistency therefore leaves exactly the average (3.4) on `J`.
Kolmogorov extension applies because the cell space is standard.

The pair law is product by (P1).  A line restriction is the line law
`lambda`, averaged over the `r!` possible digit orientations, proving
(3.5).  QED.

If `U_1,...,U_k` are iid uniform addresses in `W_d`, then the partitions
`P_q(U_1,...,U_k)` are iid over `q`, and for every fixed set partition
`P` of `[k]` with `b<=r` blocks,

```text
P(P_q=P)=(r)_b/r^k.                                  (3.6)
```

Thus the orbit signature of a generic tuple is a multinomial empirical
measure of equality partitions.  A complete line has the exceptional
signature

```text
d-1 copies of the one-block partition,
1 copy of the r-singleton partition.                 (3.7)
```

No permutation licensed by `G_d` can turn (3.7) into a generic signature.
This is the exact incidence obstruction to cell exchangeability.

---

## 4. Full vertex randomization and the sparse Aldous--Hoover limit

Put

```text
N=r^d,
L=d r^(d-1)=dN/r.                                   (4.1)
```

There are `L` complete coordinate-axis lines in `W_d`.  Uniformly
relabel all `N` cells and let `rho_d` be the resulting law on `X^N`.
Equivalently, choose a uniform random bijection from `[N]` to `W_d`
independently of an array with law `eta_d`.

### Theorem 4.1 (exact vertex dilution)

The law `rho_d` is `S_N`-exchangeable and every two distinct coordinates
have law `mu^2`.  For bounded centered `h_1,...,h_r`, set

```text
c_sigma=int product_(j=1)^r h_j(x_(sigma(j))) dlambda(x),
bar c=1/r! sum_sigma c_sigma.                        (4.2)
```

Then

```text
int product_(j=1)^r h_j(y_j) drho_d(y)
 =q_(d,r) bar c,                                     (4.3)

q_(d,r)=L r!/(N)_r=d(r-1)!N/(N)_r.                  (4.4)
```

In particular `q_(d,r)->0` exponentially in `d`.

#### Proof

Exchangeability is built into the uniform bijection, and the pair law is
product by (P1).  Average the left side of (4.3) over all `(N)_r` ordered
tuples of distinct cells.  By (P2), an all-centered summand is zero unless
its underlying set is one of the `L` axis lines.  Each line has `r!`
ordered listings.  Their total contribution is

```text
sum_(sigma in S_r)c_sigma=r! bar c.                  (4.5)
```

The same value holds for each oriented physical line.  Division by
`(N)_r` proves (4.3).  Since `N=r^d`, (4.4) tends to zero.  QED.

Permutation cancellation in `bar c` is inessential.  Apply the same row
to the mixing product transformation `T times T`.  Its line law is
`lambda tensor lambda`, its proper marginals are product, and its physical
hierarchy is `eta_d tensor eta_d`.  With

```text
H_j(x,y)=h_j(x)h_j(y),                               (4.6)
```

each `H_j` is centered under `mu tensor mu`, and the symmetrized line
coefficient becomes

```text
1/r! sum_(sigma in S_r) c_sigma^2 >=c_id^2/r!>0.    (4.7)
```

Thus (4.3) contains a strictly positive, origin-preserving squared
witness, but its multiplier is still `q_(d,r)`.

### Proposition 4.2 (finite extendibility forces the same loss)

Let `Y_1,...,Y_N` have an exchangeable law with common marginal `mu` and
product two-coordinate marginals.  If `k<=N` and centered
`|h_j|<=1`, then, writing

```text
a_(N,k)=(N)_k/N^k,
C_(N,k)=E product_(j=1)^k h_j(Y_j),                  (4.8)
```

one has

```text
a_(N,k)|C_(N,k)| <=1-a_(N,k)+1/N.                   (4.9)
```

Consequently every fixed finite marginal of `rho_d` converges to the
corresponding iid marginal.

#### Proof

Let `I_1,...,I_k` be iid uniform indices in `[N]`, independent of `Y`, and
put `M_N(h)=N^(-1)sum_i h(Y_i)`.  On the event that the indices are
distinct, exchangeability makes the selected coefficient equal to
`C_(N,k)`; the collision contribution has modulus at most
`1-a_(N,k)`.  Hence

```text
E product_j M_N(h_j)=a_(N,k)C_(N,k)+R,
|R|<=1-a_(N,k).                                      (4.10)
```

Centering and the product pair law give

```text
E M_N(h)^2=mu(h^2)/N<=1/N.                           (4.11)
```

Cauchy--Schwarz in two factors of (4.10), with the remaining factors
bounded by one, proves (4.9).  Tightness follows from the fixed marginal
`mu`.  Every subsequential projective limit is an infinite exchangeable
sequence with product pair law; de Finetti makes its directing measure
deterministic and hence the limit iid.  QED.

### 4.1 The dense exchangeable hypergraph sees no lines

Retain, in addition to the randomly relabeled cell marks, the relation

```text
E_d(i_1,...,i_r)=1
 iff the corresponding distinct cells form a complete line.            (4.12)
```

This is a jointly exchangeable marked `r`-uniform hypergraph and

```text
P(E_d(1,...,r)=1)=q_(d,r).                            (4.13)
```

For every fixed `K`, the union bound gives

```text
P(the first K vertices contain an E_d-edge)
 <=binom(K,r)q_(d,r)->0.                             (4.14)
```

Together with Proposition 4.2, every dense Aldous--Hoover limit is the
empty hypergraph with iid `mu` marks.  The conditional law of the marks
given the rare event `E_d=1` may remain `Sym(lambda)`; conditioning on an
event whose probability tends to zero is not continuous under weak
convergence.

The normalized line statistic can be written as the vertex U-statistic

```text
A_d=1/L sum_(line ell) product_(v in ell)h_v(X_v)
   =1/binom(N,r) sum_(S in binom(W_d,r))
       [1_(S is a line)/q_(d,r)] product_(v in S)h_v(X_v).              (4.15)
```

The normalized incidence kernel satisfies

```text
||1_line/q_(d,r)||_infinity=q_(d,r)^(-1),
||1_line/q_(d,r)||_2=q_(d,r)^(-1/2).                 (4.16)
```

Both diverge.  Therefore neither bounded-kernel U-statistic degeneracy nor
compactness of dense graphons applies to (4.15).  This is a precise
failure of uniform integrability, not a missing normalization constant.

---

## 5. Origin-sensitive address selectors

View `eta_(d+1)` as `r` outer slabs indexed by `a in [r]`, each with inner
address set `W_d`.  Let `U=(U_0,...,U_(r-1))` be an independent selector
vector with law `kappa` on `W_d^r`.  For centered payloads from (1.3), set

```text
C_d(kappa)=sum_(u in W_d^r) kappa(u)
 int product_(a<r) f_a(X_(a,u_a)) d eta_(d+1).       (5.1)
```

### Theorem 5.1 (exact selector diagonal)

If every two selector coordinates have the uniform product law on
`W_d^2`, then

```text
C_d(kappa)=c kappa(D_d),
D_d={u:u_0=...=u_(r-1)},                             (5.2)

0<=kappa(D_d)<=1/N_d.                               (5.3)
```

For iid uniform selectors,

```text
C_d(kappa)=N_d^(1-r)c.                               (5.4)
```

#### Proof

The selected cells have pairwise different outer digits.  By (P2), their
centered `r`-cell correlation can be nonzero only if they form a complete
axis line.  They cannot form a line in an inner direction, because an
inner line has a common outer digit.  They form the outer line precisely
when

```text
u_0=...=u_(r-1).                                     (5.5)
```

For each common word the marked line law is `lambda`, so its coefficient
is `c`.  This proves (5.2).  Moreover

```text
D_d subset {U_0=U_1},
kappa{U_0=U_1}=1/N_d,                                (5.6)
```

which proves (5.3).  Under the iid law there are `N_d` diagonal words,
each of mass `N_d^(-r)`, proving (5.4).  QED.

This identity has literal one-orbit implementations.  On a Bernoulli
extension, let a fixed observable at depth `d` use the selector symbol at
the present time to choose one of the finitely many frozen additive
addresses from Lemma 2.1.  At the separated outer times the Bernoulli
symbols are iid, and successive ordinary limits give exactly (5.4).  More
generally, any selector cluster with product pair marginals satisfies
(5.3), whether or not its higher law is iid.

A common uniform selector would have `kappa(D_d)=1` and retain `c`, but it
would also have

```text
P(U_0=U_1)=1                                         (5.7)
```

instead of `1/N_d`.  Hence it cannot be supplied by separated observations
of a twofold-mixing selector process.  Compensating (5.3) by multiplying
the selected observable by `N_d` makes its `L^infinity` norm grow with
depth and destroys every fixed-observable and uniform-approximation use of
mixing.

Global Hamming randomization and rolewise randomization are therefore
opposite operations.  One common `g in G_d` preserves every line but is
not visible independently at separated roles.  Independent rolewise
selectors are visible, but preserve a marked line only on the collision
event (5.5).

---

## 6. Axis de Finetti and the exact top directing coordinate

For this section form the convex average over all finite orders of the
axes, but do not average over digit labels, so every oriented line retains
the law `lambda`.  By Corollary 2.2 this average is not identified with
one literal ordered `eta_d` and is not called a graph cluster.  Its
projective limit is an infinite axis-exchangeable Hamming field.  Let `o`
be the all-zero cell.  For every direction `j`, define its
punctured arm

```text
B_j=(X_(o with coordinate j replaced by b))_(1<=b<=r-1)
    in X^(r-1).                                      (6.1)
```

The sequence `(B_j)_(j>=1)` is exchangeable jointly with the distinguished
root.  Disintegrate first over `X_o`; its conditional arm law is
exchangeable almost surely.  Conditional de Finetti gives a sigma-field
`G` containing `sigma(X_o)` and a `G`-measurable random probability
measure `Theta` on `X^(r-1)` such that, conditional on `G`, the blocks
`B_j` are iid with law `Theta`.

No induction makes the arms of one ordered physical grid conditionally
iid.  The following objects are distinct:

```text
(i)  one literal ordered eta_d with additive one-T provenance;
(ii) a triangular conditional-replica cloud formed by relative products;
(iii) the convex axis-order average used in this section.               (6.1a)
```

Only (iii) is used here.  Even when (ii) has a separate ordinary one-T
realization, it is not declared to be a root-star marginal of (i).

The older pair-cell argument shows only that the one-coordinate marginals
of `Theta` equal `mu`.  The physical vanishing range proves much more.

### Theorem 6.1 (the directing law is proper-product)

Almost surely, for every proper `S subsetneq {1,...,r-1}`,

```text
Theta^S=mu^S.                                        (6.2)
```

#### Proof

Fix two distinct axes and a proper role set `S`, of size `s<=r-2`.  The
cells of `(B_1^S,B_2^S)` lie on two different punctured arms through `o`.
We first prove

```text
Law(B_1^S,B_2^S)=mu^S tensor mu^S.                  (6.3)
```

Test (6.3) by a product of bounded one-cell functions and center every
factor.  A nonconstant term of its centered expansion is supported on at
most

```text
2s<=2r-4                                              (6.4)
```

distinct cells.  If its support has fewer than `r` cells, it vanishes by
(P1).  If it has between `r` and `2r-4` cells, (P2)--(P3) leave only the
possibility that exactly `r` of them form one complete axis line.

No subset of two punctured arms through the omitted center `o` is a
complete line.  A line in either of the two arm directions would have to
contain `o`.  A line in a third direction meets each arm in at most one
point and hence contains at most two of the selected cells, whereas
`r>=4`.  Thus every nonconstant centered term is zero, proving (6.3).

Conditional iid-ness given `G` now gives

```text
E[Theta^S tensor Theta^S]=mu^S tensor mu^S.          (6.5)
```

For every bounded real test `F` on `X^S`,

```text
E Theta^S(F)=mu^S(F),
E Theta^S(F)^2=mu^S(F)^2.                            (6.6)
```

Hence `Theta^S(F)=mu^S(F)` almost surely.  Apply this to a countable
determining algebra and intersect the resulting conull sets.  The standard
space hypothesis then gives (6.2) simultaneously for every proper `S`.
QED.

Thus `Theta-mu^(r-1)` has only its top Hoeffding component.  Let `g` be
as in (0.6).  Since every marked line `(X_o,B_j)` has law `lambda`, the
conditional law of large numbers gives

```text
c=E[f_0(X_o)g(B_1)]
 =E[f_0(X_o)Theta(g)].                               (6.7)
```

In particular `Theta(g)` is nonzero with positive probability whenever
`c!=0`.

### Theorem 6.2 (aligned and independently rematched statistics)

Let `D>=1`, let `I_1,...,I_(r-1)` be iid uniform on `[D]`, independent of
the field, and keep all `f_j` centered.  Then

```text
E[f_0(X_o) (1/D)sum_(a=1)^D
       product_(j=1)^(r-1)f_j(B_a^j)] =c,            (6.8)

E[f_0(X_o) product_(j=1)^(r-1)f_j(B_(I_j)^j)]
 =D^(2-r)c.                                          (6.9)
```

Conditional on `G`, the aligned average in (6.8) converges in `L^2` to
`Theta(g)`.

#### Proof

Every summand in (6.8) is the same marked line coefficient (6.7).
For (6.9), condition on `G` and on the selector indices.  The root
observable is then measurable.  Partition the
role set `{1,...,r-1}` according to equality of their block indices.  If
the partition has more than one block, every block is a proper role set,
so its conditional moment under `Theta` is zero by Theorem 6.1 and the
centering of the `f_j`.  The sole surviving partition has all indices
equal.  Its probability is

```text
D/D^(r-1)=D^(2-r),                                   (6.10)
```

and its conditional value is `Theta(g)`.  Multiply by `f_0(X_o)`, take
expectations, and use (6.7).  The last assertion is the conditional
`L^2` law of large numbers for the bounded iid blocks.  QED.

Equation (6.9) is the exact U-statistic boundary.  Infinite extendibility
and conditional dissociation apply to the **whole arms**.  The defect is
the full diagonal in their block labels.  Independent role rematching
turns the aligned block statistic into a canonical cross-block statistic
and kills that diagonal by `D^(2-r)`.

### Proposition 6.3 (the first permitted square)

For centered `f_1,...,f_(r-1)`,

```text
E Theta(g)^2=E[g(B_1)g(B_2)].                        (6.11)
```

The centered support on the right is exactly the symmetric difference of
the two axis lines through `o` in directions one and two.  It has
`2r-2` cells.  Hence it is exactly the first support allowed by the
two-axis endpoint theorem; none of (P1)--(P3) forces it to vanish.

#### Proof

Equation (6.11) is conditional iid-ness.  Each `B_j` is its complete line
with the common root removed, so the union of the two arms is
`L_1 triangle L_2`.  The lines meet at `o`, which is omitted twice.  The
cardinality and endpoint assertion follow.  QED.

If (6.11) vanished for a determining family of top tensors, Theorem 6.1
would give `Theta=mu^(r-1)` almost surely and (6.7) would contradict
`c!=0`.  Proving that vanishing from one-`T` origin is therefore a
sufficient theorem-strength endpoint, not a consequence of abstract
extendibility.

---

## 7. Parity and noisy-XOR stresses

### 7.1 A fixed noisy parity line at every Hamming depth

Use signs.  Let

```text
W={z in {+-1}^r: product_(i<r)z_i=1}                (7.1)
```

with Haar law, and take the tensor code `W^(tensor d)` on `W_d`.  Write
`H_v` for its hard cell signs.  Independently take iid signs `Z_v` with

```text
E Z_v=a,                  0<|a|<1,                  (7.2)
```

and observe

```text
X_v=H_v Z_v.                                         (7.3)
```

Every cell is a fair sign, every two cells are independent, the law is
`G_d`-invariant, and on every complete line

```text
Law((X_v)_(v in ell))(x)
 =2^(-r)(1+a^r product_(v in ell)x_v).               (7.4)
```

Thus the line is the noisy-XOR joining `lambda_theta` with
`theta=a^r!=0`, while every proper line marginal is product.

In the infinite axis-exchangeable projective limit, condition on the hard
root sign `H_o=h`.  The hard punctured arms in different directions are
iid, and within one arm their product is `h`.  Therefore the directing
law from Section 6 satisfies

```text
Theta_h^S=mu^S                  (S proper),
Theta_h(g)=h a^(r-1),
E[X_o|H_o=h]=h a.                                    (7.5)
```

Consequently

```text
E[X_o Theta(g)]=a^r,
E Theta(g)^2=a^(2r-2)>0.                             (7.6)
```

This realizes every conclusion of Theorems 6.1--6.2 while falsifying the
claim that a proper-product directing measure must itself be product.

### 7.2 The normalized line statistic is nondegenerate

Let

```text
A_d=1/L sum_(complete lines ell) product_(v in ell)X_v.             (7.7)
```

The hard signs cancel on each line, so the summand is
`product_(v in ell)Z_v`.  Two distinct lines are disjoint or meet in one
cell.  There are exactly

```text
N binom(d,2)                                          (7.8)
```

unordered intersecting pairs: choose their unique intersection and two
of the `d` directions through it.  Hence

```text
E A_d=a^r,

Var(A_d)
 =r(1-a^(2r))/(Nd)
  +r^2(d-1)a^(2r-2)(1-a^2)/(Nd).                    (7.9)
```

In particular `A_d->a^r` in `L^2`.  Thus the normalized sparse U-statistic
has a nonzero deterministic limit even though the fully vertex-randomized
finite marginals converge to iid.  The divergence in (4.16) is sharp in
this model.

### 7.3 Noisy XOR may be finitely, but not infinitely, extendible

For `N>=r` and a real `epsilon` satisfying

```text
|epsilon| binom(N,r)<=1,                              (7.10)
```

define an exchangeable law on `{+-1}^N` by

```text
rho_(N,epsilon)(x)
 =2^(-N)[1+epsilon sum_(S in binom([N],r))
                      product_(i in S)x_i].          (7.11)
```

The bracket is nonnegative by (7.10) and integrates to one.  Integrating
out all but any fixed `r` coordinates leaves exactly

```text
2^(-r)[1+epsilon product_(i=1)^r x_i],               (7.12)
```

while every smaller marginal is product.  Hence a nonzero noisy-XOR law
can have an exchangeable extension to any prescribed finite `N`, provided
its defect is correspondingly small.  A fixed nonzero defect cannot have
extensions for unbounded `N`, by Proposition 4.2 or de Finetti.

This distinguishes finite exchangeability, arbitrarily deep Hamming
partial exchangeability at fixed defect, and genuine infinite vertex
extendibility.

### 7.4 Origin audit of the stress

The tensor code is a valid all-depth Hamming, proper-slab, partial-
exchangeability, and U-statistic stress.  It is not asserted to satisfy
the recursive ordinary graph identity (1.1) for one mixing `T`.
A Bernoulli shift can realize each fixed finite-depth law as a one-time
joining, but separated complete arrays then become independent and do not
produce the next tensor-code depth.  The model therefore falsifies only
arguments that have discarded the one-`T` origin tag.

---

## 8. Extendibility ledger and exact remaining gap

The following implications are proved.

```text
infinite exchangeability of individual cells
+ product pair law
    => iid cells                                             (8.1)

axis exchangeability of complete punctured arms
+ physical vanishing through 2r-4
    => conditional iid arms directed by a random
       proper-product (r-1)-coupling Theta                    (8.2)

independent role rematching among D arms
    => exact top attenuation D^(2-r)                         (8.3)

uniform vertex randomization of W_d
    => exact line attenuation q_(d,r)                        (8.4)

pairwise-uniform one-orbit address selectors
    => exact diagonal attenuation at most r^(-d).            (8.5)
```

None of (8.2)--(8.5) implies that `Theta` is product.  The parity model
shows that (8.2), Hamming projectivity, conditional dissociation, and a
nonzero top coordinate coexist.  The full squared coordinate is supported
on the exact physical endpoint `L triangle L'`, so the support
classification alone does not eliminate it.

The missing statement can be written without any general joining
classification:

> **Origin-specific endpoint-square statement.**  In the literal
> same-row physical hierarchy of a least failed order, for every two
> distinct axes through a common cell and every bounded centered payload
> on their two punctured arms, the `2r-2`-cell correlation is zero.

By Proposition 6.3 and Theorem 6.1 this statement would force
`Theta=mu^(r-1)` and then (6.7) would annihilate the original defect.  It
is therefore sufficient to close the least-failure contradiction and is
theorem-strength.  It is not proved by exchangeability, infinite block
extendibility, dissociation, or the known physical support identities.

---

## 9. Quantifier and circularity audit

1. **Ordinary limits.**  Lemma 2.1 uses a diagonal sequence of ordinary
   iterated limits.  No Cesaro, density-one, IP, Ramsey, or ultralimit
   convergence replaces the required cluster limits.
2. **Pairwise separation.**  Scale dominance (2.6) proves separation of
   every pair of the `r^d` additive times, including negative times.
3. **Fixed observables.**  All witness functions are fixed at each stated
   depth.  The note does not apply mixing uniformly while `d` or an
   `L^infinity` normalization tends to infinity.
4. **Symmetrization provenance.**  Global relabelings preserve graph
   origin individually.  Their convex average is never called a graph
   cluster.  The product-square witness uses the genuine mixing product
   `T times T` along the same row.
5. **Exchangeability levels.**  Hamming-group invariance, axis
   exchangeability, block exchangeability, full vertex exchangeability,
   and separate role exchangeability are kept distinct.
6. **Aldous--Hoover.**  The dense limit loses a relation of density
   `q_(d,r)->0`.  No conditional law on this null limiting event is
   inferred.
7. **de Finetti.**  It is applied only to the exchangeable sequence of
   whole arms.  Theorem 6.1 proves, rather than assumes, the proper
   marginals of its directing measure.  It does not assert that a random
   proper-product measure is product.
8. **U-statistics.**  The aligned statistic and the independently
   rematched statistic are different.  Their exact factors are one and
   `D^(2-r)`, respectively.  The sparse vertex kernel is unbounded after
   normalization.
9. **Parity stress.**  It is not advertised as an off-diagonal limit of a
   mixing automorphism.  It tests only implications whose hypotheses it
   actually satisfies.
10. **Strength of the gap.**  The endpoint-square statement in Section 8
    would eliminate a least failed order, so it is not counted as a
    proved reduction of lower theorem strength.

---

## 10. Registry summary

- **Approach family:** origin-sensitive exchangeability and finite
  extendibility of randomized literal Hamming grids.
- **Strongest proved lemmas:** additive one-`T` flattening with full
  pairwise separation (Lemma 2.1); complete finite Hamming-orbit
  classification (Proposition 3.1); exact vertex line-density formula
  with a lossless product-square witness (Theorem 4.1); exact
  pairwise-selector diagonal formula (Theorem 5.1); almost-sure
  proper-productness of the axis de Finetti directing measure (Theorem
  6.1); and exact aligned/rematched U-statistic factors (Theorem 6.2).
- **Exact unresolved step:** prove that one-`T` ordinary off-diagonal
  provenance annihilates the top coordinate of `Theta`, equivalently the
  certified two-punctured-line square in Proposition 6.3.
- **Gap strength:** sufficient to eliminate a least failed order and
  therefore theorem-strength.  It is not obtained from abstract
  exchangeability or dissociation.
- **Concrete tests:** hard and noisy tensor parity at every Hamming depth;
  the exact noisy-XOR finite exchangeable extension (7.11); the empty
  dense Aldous--Hoover limit; iid and pairwise-uniform address selectors;
  and the literal additive one-T grids of Lemma 2.1.
- **Remaining adversarial objection:** all currently licensed
  randomizations either preserve Hamming incidence by using one common
  selector not available at separated orbit positions, or erase the
  incidence and attenuate the defect by an explicit vanishing factor.

Status: completed exact exchangeability/extendibility audit; no
unrestricted multiple-mixing conclusion is claimed.
