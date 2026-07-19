# R-398 — finite marked diagrams on cyclic words and towers, and the exact inverse-limit boundary

## 0. Outcome

This note gives four exact results about attempting to turn the rational
static table of R-394 into one-dimensional orbit names.

1.  A rational interval block law is realizable by a finite invertible
    system exactly when its de-Bruijn edge flow is balanced.  If the
    positive support is connected, one Euler circuit gives one cyclic
    word with no error.  Without connectedness, one cyclic word has total
    variation error at most

    ```text
    C L/(R N),                                         (0.1)
    ```

    where `L` is the interval span, `N` is a denominator, `C` is the
    number of support components, and every component circuit is repeated
    `R` times.  Coordinatewise factor maps are preserved exactly by
    projecting the top word.

2.  Embedding that word in a Rokhlin tower of height `H`, chosen to be a
    multiple of the word length, adds at most

    ```text
    kappa + L/H                                       (0.2)
    ```

    in total variation, where the tower complement has measure at most
    `kappa`.  The word and `H` necessarily depend on the diameter of the
    marked lags.  Signed and interlaced tuples cause no extra issue: shift
    all lags by their minimum and take `L=max F-min F`.  The `L/H` term is
    a nonperiodic tower-boundary term; it is absent on the cyclic model.

3.  There is a sharp mixing approximation for one arbitrary marked row.
    For

    ```text
    0=p_0<p_1<...<p_(r-1)=L,
    X_(n+L)=sum_(i<r-1) X_(n+p_i)+E_n  (mod 2),        (0.3)
    ```

    with iid `P(E_n=1)=delta in (0,1)`, the length-`L` state chain is
    irreducible and aperiodic, has the uniform stationary law, and is
    mixing of all orders.  Its marked row is exactly

    ```text
    (1-delta) Haar(W_r)+delta Haar(1+W_r),             (0.4)
    ```

    so its distance from the hard `W_r` line in R-394 is exactly `delta`,
    every proper row marginal is product, and the top Fourier coefficient
    is `1-2delta`.  The state space has size `2^L`; hence this construction
    is a finite-row approximant, not a uniform compiler.

4.  Exact factor-compatible inverse limits cannot preserve a bad row.  If
    increasing invariant factor sigma-algebras generate the whole space
    and every factor is mixing of order `r`, then the inverse limit is
    mixing of order `r`, with no rate assumption.  The proof has a
    time-uniform symmetric-difference estimate.  Periodic tower stages,
    rare-reset Markov approximants, and weak limits are normally not such
    factors.  Indeed the laws in (0.3) converge, even on growing finite
    windows if `window*delta->0`, to the nonmixing finite recurrence at
    `delta=0`.

There is also a concrete cross-depth obstruction peculiar to the hard
`K`-factor in the R-394 table.  At a physical row with parity polynomial

```text
P(u)=sum_i u^(p_i),                                   (0.5)
```

an exact hard line makes `P(S)K=0`.  This is a finite recurrence and hence
a finite shift factor; it is impossible for a mixing automorphism with a
uniform `K` marginal.  At two depths, coprime row polynomials give a finite
Bezout certificate which rules out even an arbitrary stationary uniform
bit process.  Approximate certificates give an explicit lower bound in
terms of the number of Bezout monomials.  Thus the exact rational table is
not an exact finite-stage mixing diagram.  Rare resets can approximate
each row separately, while the certificate size and the changing lag
diameter identify the nonsummable/coherence boundary.

None of these finite realizations supplies the missing recursion

```text
eta_(d+1)=lim_m(id,S_d^p1(m),...,S_d^p(r-1)(m))_*eta_d
```

for one fixed observable and one compatible family of automorphisms.

---

## 1. Normalization and the finite diagram datum

Let `A` be a finite alphabet and let `F subset Z` be finite.  Correlation
laws are unchanged by adding one integer to every time, so put

```text
F'=F-min F subset {0,...,L},   L=max F-min F.          (1.1)
```

This handles arbitrary negative and interlaced lags.  A law prescribed
only on `A^F` is not by itself a stationary finite diagram: overlapping
translates impose compatibility conditions.  The exact finite datum used
below is an interval law

```text
q in Prob(A^{0,...,L})                                (1.2)
```

whose desired `F`-law is a marginal.  Write, for `v in A^L`,

```text
q^-(v)=sum_(a in A) q(v,a),
q^+(v)=sum_(a in A) q(a,v).                           (1.3)
```

The flow or balance condition is

```text
q^-(v)=q^+(v) for every v in A^L.                    (1.4)
```

It is necessary for stationarity.  For interval blocks it is also the
complete finite cyclic realization condition, as follows.

## 2. Eulerian realization of a balanced rational block law

### Theorem 2.1 (exact finite permutation realization)

Suppose `q` is rational and satisfies (1.4).  Choose `N` so that every
`Nq(a_0,...,a_L)` is an integer.  Form the directed multigraph with vertex
set `A^L`; an occurrence of the word `(a_0,...,a_L)` is an edge from
`(a_0,...,a_(L-1))` to `(a_1,...,a_L)`, with multiplicity `Nq`.

Then the graph is balanced at every vertex and decomposes into directed
Euler circuits.  The disjoint union of those circuits, equipped with
uniform measure on its `N` edges and the successor permutation, is an
invertible finite probability-preserving system whose `(L+1)`-block law
is exactly `q`.

If all vertices incident to a positive edge lie in one connected
component of the underlying undirected support, the positive directed
support is Eulerian and one circuit gives a single cyclic word of length
`N` with empirical block law exactly `q`.

#### Proof

At the vertex `v`, outdegree is `Nq^-(v)` and indegree is `Nq^+(v)`.
Thus (1.4) is exactly equality of indegree and outdegree.  Every finite
balanced directed multigraph decomposes into directed circuits.  Reading
the last letter of successive edges around a circuit gives a cyclic word;
the de-Bruijn overlap at adjacent edges makes its consecutive
`(L+1)`-blocks precisely the traversed edges.  Counting edges gives `q`.
If the nonisolated support is connected, the standard Euler splicing
argument gives one circuit traversing every edge.  The successor on a
disjoint union of circuits is a permutation, hence invertible and
measure-preserving.  QED.

The connectedness statement above refers to the positive multigraph.
Balance implies that each of its weak components is strongly connected
after isolated zero-degree vertices are removed.

### Proposition 2.2 (one-cycle approximation with an exact bound)

Let the positive graph in Theorem 2.1 have `C` components.  Repeat every
component circuit `R` times.  Consecutive components can be joined in the
full de-Bruijn graph by a path of length at most `L`: from any context,
append the `L` letters of the desired target context.  Join the last
component back to the first in the same way.  The added paths form one
closed walk and use a total of `J<=CL` edges.  The resulting connected
balanced multigraph has an Euler circuit, hence a cyclic word of length

```text
N_R=RN+J.                                             (2.1)
```

If `q_R` is its empirical `(L+1)`-block law and total variation is
`TV(p,q)=(1/2)sum|p-q|`, then

```text
TV(q_R,q)<=J/(RN+J)<=CL/(RN).                         (2.2)
```

#### Proof

The old edges have count `RNq(e)` and let `c(e)` be the connector count,
so `sum_e c(e)=J`.  Therefore

```text
sum_e |(RNq(e)+c(e))/(RN+J)-q(e)|
 <=(sum_e c(e)+J sum_e q(e))/(RN+J)=2J/(RN+J).
```

Divide by two.  QED.

### Proposition 2.3 (finite factor diagrams project exactly)

Let `pi:A_D->A_d` be any alphabet map and apply it coordinatewise to a
cyclic word over `A_D`.  If its interval law is `q_D`, the projected word
has interval law `pi_*q_D` exactly.  Consequently a finite family of
factor-compatible target laws is realized at one stage by realizing its
top law once and projecting the same word.  No extra atom error is paid at
lower levels.

This proposition is useful only after an interval extension satisfying
(1.4) has been supplied at the top.  A collection of static laws on a
sparse marked set, including the table of R-394, does not automatically
supply that extension.  Declaring the missing coordinates independent
usually violates (1.4).  Thus the balanced-flow extension is a genuine
one-`T` compatibility condition, not notation.

## 3. From a cyclic word to a nonperiodic Rokhlin tower

### Theorem 3.1 (tower embedding and atom error)

Let `T` be an aperiodic invertible probability-preserving transformation.
Let `w` be a cyclic word of length `N` whose interval block law is `q_w`,
and let `H` be a multiple of `N`.  Choose a Rokhlin tower

```text
B,TB,...,T^(H-1)B
```

with complement of measure at most `kappa`.  Label level `T^jB` by
`w_(j mod N)` and label the complement arbitrarily.  If `P_F` is the law
of the resulting name at times `F` and `L` is the span in (1.1), then

```text
TV(P_F,(q_w)|_F)<=kappa+L/H.                          (3.1)
```

If `q_w` is the word from Proposition 2.2, then

```text
TV(P_F,q|_F)<=CL/(RN)+kappa+L/H.                      (3.2)
```

#### Proof

First replace `F` by `F'` in (1.1); invariance of `mu` makes this a common
rerooting, not a restriction on the tuple.  Put `beta=mu(B)`.  On every
tower level except the top `L` levels, the actual orbit name equals the
cyclicly wrapped word name.  Conditional on the whole tower, the wrapped
phase is uniform because `H` is a multiple of `N`, so its law is exactly
`q_w|_F`.  Couple an abstract `q_w|_F` sample to this wrapped name on the
tower and couple arbitrarily on the complement.  A mismatch can occur
only off the tower or on its top `L` levels.  Its probability is at most

```text
(1-H beta)+L beta<=kappa+L/H.
```

The coupling bound gives (3.1), and (3.2) follows from (2.2) and
contraction of total variation under taking a marginal.  QED.

There is no `L/H` loss on the finite cyclic system itself: wraparound is
part of that system.  The loss appears only because a Rokhlin tower does
not wrap at its top.  To make it at most `epsilon`, one must take
`H>=L/epsilon`, and `H` must also accommodate the denominator and
component-joining length of the chosen word.  Thus neither the tower
height nor the partition is uniform over moving marked rows.

If a top alphabet carries maps `pi_d`, label the tower once at the top and
project.  All factor maps are literal on every labelled point; only the
orbit block comparison has the common boundary error (3.1).

## 4. A mixing finite-state realization of one arbitrary marked parity row

The hard component of the R-394 cell alphabet is a bit.  The following
construction is more informative than a general Euler word because it is
already mixing and has an exact error.

### Theorem 4.1 (rare-reset recurrence)

Fix distinct integer lags.  After the normalization (1.1), write them as

```text
0=p_0<p_1<...<p_(r-1)=L.                             (4.1)
```

Let `(E_n)` be iid `F_2` bits with `P(E_n=1)=delta`, where
`0<delta<1`, and impose

```text
X_(n+L)=sum_(i=0)^(r-2) X_(n+p_i)+E_n.               (4.2)
```

There is a unique stationary order-`L` Markov law with uniform state
`(X_n,...,X_(n+L-1))`.  Its state chain on `F_2^L` is irreducible and
aperiodic.  For every `n`,

```text
Law(X_(n+p_0),...,X_(n+p_(r-1)))
 =(1-delta) Haar(W_r)+delta Haar(e_r+W_r),            (4.3)
```

where `W_r` is the even-parity hyperplane and `e_r+W_r` is the odd coset.
In particular:

```text
TV(Law(row),Haar(W_r))=delta,                         (4.4)
E(-1)^(sum_i X_(n+p_i))=1-2delta,                    (4.5)
```

and every proper subtuple in the row is independent uniform.

#### Proof

The state update shifts left and appends the right side of (4.2).  From
any state, either value of the appended bit has positive probability.
Hence any prescribed target state can be reached from any initial state
in exactly `L` updates by choosing the successive innovations which write
its `L` bits.  Thus the `L`-step transition matrix is strictly positive,
so the chain is irreducible.

The zero state has a self-loop when `E_n=0`, of probability `1-delta>0`,
so the chain is aperiodic.  To check stationarity, fix a target state.
It has two possible predecessor states, distinguished by the dropped
leftmost bit.  Because that bit occurs in (4.2) with coefficient one, one
predecessor requires innovation zero and the other innovation one.  The
sum of their incoming probabilities is `(1-delta)+delta=1`.  The
transition matrix is therefore doubly stochastic, so uniform measure is
stationary.  Strict positivity of the `L`-step matrix also gives
uniqueness.

The first `r-1` marked bits in (4.1) lie in the uniform state and hence
are independent uniform.  The last is their sum plus the independent
bit `E_n`.  This is exactly (4.3).  The two parity cosets are disjoint,
which gives (4.4), and the parity character is `(-1)^E`, which gives
(4.5).  Projection of either parity-coset Haar law to a proper coordinate
set is uniform, proving the final assertion.  QED.

The two-sided stationary Markov shift is invertible.  A finite primitive
Markov chain is exponentially mixing for cylinder sigma-algebras; split
any finite family of cylinders at its largest gaps and iterate the
finite-state transition estimate.  It is therefore mixing of every
finite order.  Approximation of general measurable sets by cylinders,
with the same symmetric-difference bound as in Section 7, extends this to
the full path sigma-algebra.

If independent signs `Z_n` of mean `a` are appended and the cell is
`(X_n,Z_n)`, the `Z` part of the R-394 depth-one law is exact, the total
variation error remains `delta`, and for

```text
f(X,Z)=(-1)^X Z
```

the marked top moment is

```text
(1-2delta)a^r.                                       (4.6)
```

The price is explicit: `2^L` states and an order-`L` transition rule.
Both change with the marked row.  Taking `delta` smaller does not turn
these separate chains into factors of one chain.

## 5. The hard recurrence and cross-depth Bezout obstruction

### Proposition 5.1 (an exact hard row is a finite factor)

Let `K:X->F_2` be measurable and put `K_n(x)=K(T^n x)`.  For a finite row
`F={p_0,...,p_(r-1)}` let

```text
P_F(u)=sum_i u^(p_i) in F_2[u,u^(-1)].                (5.1)
```

If

```text
sum_i K_(n+p_i)=0 mod 2                              (5.2)
```

almost surely for one `n`, then it holds for every `n` and the name map

```text
x |-> (K_n(x))_(n in Z)                              (5.3)
```

is a factor into a finite shift system.  If `T` is mixing, that factor is
trivial.  In particular it cannot have `K_0` uniform.

#### Proof

Stationarity translates the probability-one relation to every integer
`n`; intersect the countably many conull sets.  Normalize the smallest
and largest powers in `P_F` to `0` and `L`.  Both extreme coefficients
are one, so (5.2) recursively determines the rightmost bit from the
previous `L` bits and also the leftmost bit from the following `L` bits.
There are at most `2^L` bi-infinite solutions.  The name map is measurable
and intertwines `T` with the permutation shift on this finite set.

Every factor of a mixing transformation is mixing.  An invertible finite
probability system which is mixing is supported on one fixed point: on
any nontrivial cycle, the correlation of a singleton with its periodic
returns does not converge to the square of its measure.  Hence the factor
in (5.3) is trivial.  QED.

Thus the hard `K` line of R-394 cannot occur exactly at any finite marked
row of a mixing system.  It may occur as an ordinary weak limit of rows;
Theorem 4.1 shows why finite-stage errors can tend to zero when the model
itself is allowed to change.

### Proposition 5.2 (two-axis Bezout certificate)

Let `P,Q in F_2[u,u^(-1)]` be two row polynomials and let a stationary bit
process have residuals

```text
R^P_n=(P(S)K)_n,   R^Q_n=(Q(S)K)_n.                  (5.4)
```

If `gcd(P,Q)=1`, choose Laurent polynomials `A,B` with

```text
AP+BQ=1.                                             (5.5)
```

Writing `|A|_0,|B|_0` for their numbers of nonzero monomials, one has

```text
P(K_0=1)
 <=|A|_0 P(R^P_0=1)+|B|_0 P(R^Q_0=1).               (5.6)
```

In particular no stationary process with uniform `K_0` can satisfy both
hard recurrences exactly.  If a proposed two-axis grid law is within
`epsilon` in total variation of the R-394 hard table, then both residual
errors are at most `epsilon` and
`P(K_0=1)>=1/2-epsilon`; consequently

```text
epsilon >=1/(2(1+|A|_0+|B|_0)).                      (5.7)
```

#### Proof

Equation (5.5), applied to the name, expresses `K_0` as the xor of
`|A|_0` translates of `R^P` and `|B|_0` translates of `R^Q`.  If that xor
is one, at least one summand is one.  The union bound and stationarity give
(5.6).  Total variation controls the probabilities of the two line-parity
events and the one-coordinate marginal, yielding

```text
1/2-epsilon <=(|A|_0+|B|_0)epsilon,
```

which is (5.7).  QED.

After normalizing the smallest exponents to zero, let
`deg P=L_P` and `deg Q=L_Q`.  The extended Euclidean algorithm may be
chosen with `deg A<L_Q` and `deg B<L_P`.  Hence

```text
|A|_0+|B|_0<=L_P+L_Q,                                (5.7a)
```

and the weaker coefficient-free consequence is

```text
epsilon>=1/(2(1+L_P+L_Q)).                           (5.7b)
```

This makes the rate boundary explicit: a pair of coprime moving rows is
ruled out if its parity errors are `o(1/(L_P+L_Q))`, but ordinary
twofold mixing provides no such rate for the higher correlation error.

For arbitrary `P_1,...,P_d`, any Laurent identity

```text
G=sum_j A_j P_j                                     (5.8)
```

gives

```text
P((G(S)K)_0=1)<=sum_j |A_j|_0 P((P_j(S)K)_0=1).      (5.9)
```

If `G` is a Laurent unit (a monomial), this forces `K=0` when the right
side is zero and contradicts a uniform bit.  If `G` is a nonunit and the
right side is zero, it creates the finite recurrence factor of
Proposition 5.1 and is again incompatible with mixing and a nonconstant
bit.

### Application to the R-394 tensor table

At depth `d`, write the physical address as

```text
tau_w=sum_(j=1)^d p^(j)_(w_j),                       (5.10)
```

and put `P_j(u)=sum_i u^(p^(j)_i)`.  Membership of the hard array in
`W_r^(tensor d)` forces even parity on every line in axis `j`.  If a
stationary one-dimensional cell process realized this law exactly, then,
by translating the anchor,

```text
P_j(S)K=0 a.s. for every j.                          (5.11)
```

This assertion is stated for a collision-free physical grid.  If two
addresses in (5.10) coincide while the corresponding table cells are not
identified, exact realization already fails at that collision.  The
ordered separated-scale construction uses collision-free finite grids,
so (5.11) is the relevant alternative there.

Already one equation makes a finite factor.  Moreover, if two `P_j` are
coprime, (5.7) gives a positive finite-stage atom-error bound even without
assuming that the ambient system is mixing.  If their gcd is a nonunit,
the Euclidean algorithm gives a common finite recurrence and hence a
finite shift factor.

This is an obstruction to **exact finite-stage** realization of the hard
table.  It is not a contradiction to an off-diagonal limiting law:
there the row polynomial changes with `m`, its residual probability tends
to zero, and the Bezout supports can grow with the lag diameter.  Equation
(5.9) says exactly what would be needed for a summable-coherence attack:
one needs certificates whose monomial-weighted residual errors tend to
zero.  Twofold mixing supplies no quantitative relation between those
two quantities.

### Proposition 5.3 (a precise summable fixed-recurrence obstruction)

Suppose bits `K^(j)` on one probability space satisfy

```text
sum_j P(K^(j+1)_0 != K^(j)_0)<infinity               (5.12)
```

and are stationary under the same `T`.  They converge almost surely and
in measure to a stationary bit `K`.  If one fixed Laurent polynomial `G`
satisfies

```text
P((G(S)K^(j))_0=1)->0,                               (5.13)
```

then `G(S)K=0` almost surely.  If `G` is a nonunit this is a finite
recurrence factor; if `G` is a Laurent unit, then `K=0` after a shift.

More generally, (5.13) may be replaced by identities (5.8) whose right
side in (5.9), plus
`|G|_0 P(K^(j)_0!=K_0)`, tends to zero.

#### Proof

Borel--Cantelli gives pointwise stabilization at coordinate zero; by
stationarity and a countable intersection it gives convergence at every
fixed coordinate.  For a finite polynomial `G`, xor is continuous under
convergence of its finitely many coordinates.  Hence

```text
P((G(S)K)_0=1)
 <=|G|_0 P(K^(j)_0!=K_0)+P((G(S)K^(j))_0=1)->0.
```

Use stationarity for every translate and Proposition 5.1.  The final
claim follows by first applying (5.9).  QED.

The hypothesis that a fixed `G` or controlled identities survive is
essential.  Summability of tower-name changes alone does not turn a
sequence of changing polynomials `P_j` into such a certificate.

## 6. Exact inverse limits preserve every fixed mixing order

### Theorem 6.1 (inverse-limit lemma, with uniform tuple error)

Let `(X,B,mu,T)` be invertible and probability-preserving.  Let

```text
B_1 subset B_2 subset ...                            (6.1)
```

be `T`-invariant sigma-algebras whose union generates `B` modulo null
sets.  Fix `r>=2`.  If the factor on every `B_k` is mixing of order `r`,
then `T` is mixing of order `r`.  If every factor is mixing of all orders,
so is `T`.

#### Proof

Take `A_0,...,A_(r-1) in B` and `epsilon>0`.  Since the factors generate,
there is one `k` and sets `B_i in B_k` with

```text
sum_i mu(A_i triangle B_i)<epsilon.                  (6.2)
```

For every integer tuple `(n_0,...,n_(r-1))`, with no sign or ordering
restriction,

```text
|mu(intersection_i T^(-n_i)A_i)
 -mu(intersection_i T^(-n_i)B_i)|
 <=sum_i mu(T^(-n_i)(A_i triangle B_i))<epsilon.      (6.3)
```

The bound is uniform in the moving tuple because `T` preserves measure.
Also, by telescoping products of numbers in `[0,1]`,

```text
|product_i mu(A_i)-product_i mu(B_i)|
 <=sum_i |mu(A_i)-mu(B_i)|<epsilon.                  (6.4)
```

Now let the tuple depend on `m` and suppose every pairwise difference
tends to infinity.  Order-`r` mixing on the factor gives

```text
mu(intersection_i T^(-n_i^(m))B_i)->product_i mu(B_i).
```

Equations (6.3)--(6.4) give limsup error at most `2epsilon`.  Let
`epsilon` tend to zero.  This proves the fixed order, and applying it to
each finite `r` proves the all-orders statement.  QED.

No quantitative mixing rate and no uniform choice of the factor in the
time tuple is used: the factor is chosen once from the fixed measurable
sets before `m` tends to infinity.

### Corollary 6.2 (when summable tower names really do force descent)

Suppose a finite generating partition `alpha` of the final system has
approximants `alpha_k` measurable in the increasing invariant factors
`B_k`, with `d(alpha,alpha_k)->0`, and every `B_k` factor is mixing of all
orders.  Then `T` is mixing of all orders.

Indeed invariance of `B_k` makes every translate `T^n alpha_k`
`B_k`-measurable with the same approximation error.  Finite Boolean
combinations of translates of `alpha` are therefore approximated by the
union of the factors, so that union generates `B`; apply Theorem 6.1.
The conclusion also holds when the error is bounded by the tail of a
summable sequence of tower corrections.

The words **invariant factors of the final system** are indispensable in
this corollary.  Stage partitions for changing tower permutations do not
have that property.

## 7. Why the standard finite approximants evade Theorem 6.1

### 7.1 Rare resets converge to a nonmixing recurrence

Fix the row polynomial in Theorem 4.1 and denote its stationary path law
by `nu_delta`.  At `delta=0`, the process is supported on at most `2^L`
recurrence sequences, so the shift is a finite permutation and is not
mixing unless the law is trivial.

Nevertheless

```text
nu_delta -> nu_0 weakly as delta->0.                 (7.1)
```

For an interval of `M` forward updates, couple the two processes with the
same uniform initial `L`-block.  They agree throughout that interval if
all `M` innovations of the `delta` process are zero, so the finite-window
total variation distance is at most

```text
1-(1-delta)^M<=M delta.                              (7.2)
```

Starting at the left endpoint gives the same estimate for arbitrary
signed windows.  Thus one may choose a summable sequence `delta_j` and
growing windows `M_j` with `M_j delta_j->0`; every approximant is a
mixing finite-state Markov shift, while the weak limit is nonmixing.

These are invariant measures for the same topological shift, not
increasing factors of one probability-preserving system.  The identity
map does not push `nu_delta` to `nu_delta'` when the parameters differ.
If they formed a generating exact inverse-factor chain, Theorem 6.1 would
force the limit to be mixing, contradicting the explicit finite
recurrence.

### 7.2 Periodic and rank-one tower stages

An Euler word is a periodic permutation.  When it is inserted in a later
cutting-and-stacking stage, cutting, spacers, and top reconnections alter
the successor relation on a small set.  Even if these alteration measures
are summable, the old level partition is ordinarily not an invariant
factor sigma-algebra of the final `T`.  It is an accurate finite-window
name, which is a different statement.

For a mixing final transformation, no nontrivial periodic stage can be an
exact factor at all: factors of a mixing system are mixing, while a
nontrivial finite permutation is not.  Thus periodic rank-one
approximations necessarily approximate orbit segments rather than sit
inside the final system as factors.

### 7.3 Weak topology and diagonal choice

Theorems 2.1, 3.1, and 4.1 allow the word, tower height, state space,
partition, and reset probability to depend on a finite list of marked
lags.  A diagonal sequence can therefore pass any preassigned finite
window test while changing all of these objects at the next stage.  Weak
convergence preserves each fixed cylinder eventually; it does not provide
one fixed observable whose correlations are controlled at all moving
tuples.  Nor does it provide equivariant factor maps between stages.

This is the exact distinction:

```text
balanced finite diagrams + small boundaries
    => finite-window/weak realization;

increasing invariant factors of one final T
    => all-order mixing by Theorem 6.1.               (7.3)
```

The missing middle implication is not supplied by summable atom errors.

## 8. Registry of the R-398 mechanism

**Family.**  Finite Eulerian/tower realization and factor-compatible
inverse-limit obstruction.

**Strongest proved lemmas.**  Theorems 2.1, 3.1, 4.1, and 6.1;
Propositions 5.1--5.3 give the hard-factor and controlled-Bezout
obstructions.  All estimates are uniform over atom events at the fixed
finite diagram and allow arbitrary signed/interlaced marked tuples after
common rerooting.

**Exact unresolved step.**  Supply, for the moving R-394 marked sum grids,
balanced interval extensions and equivariant factor maps which remain one
fixed observable and one fixed automorphism as the lag diameter grows, or
derive controlled Bezout certificates whose monomial-weighted errors tend
to zero.  The first formulation includes the missing off-diagonal
recursion; the second would be a genuinely stronger quantitative
consequence than presently derived from twofold mixing.

**Strength classification.**  Exact inverse-factor compatibility is
stronger than finite weak realization and, when the factors are all-order
mixing and generating, already forces the desired conclusion.  Merely
asserting uniform realization over all separated rows would be
order-descent strength.  The fixed-polynomial and finite Bezout lemmas are
strict finite obstructions but do not provide the needed uniform
certificates for changing rows.

**Concrete tests.**  Connected and disconnected de-Bruijn flows;
arbitrary negative/interlaced rows; one-line hard/noisy parity; two
coprime row polynomials; common-gcd recurrences; rare-reset Markov chains;
cyclic words embedded in nonperiodic towers; exact projected factor
alphabets; weak limits with summable reset probabilities; periodic
rank-one stages.

**Adversarial objections still live.**

* A sparse marked law need not have a balanced interval extension.
* Tower height and Markov memory grow with lag diameter.
* Boundary or reset errors can be chosen after the finite row and carry no
  tuple-uniform rate.
* Summable changes of stage names do not make stage sigma-algebras
  invariant factors of the limiting transformation.
* Bezout supports can grow faster than the uncontrolled correlation
  errors shrink.
* A weakly convergent sequence of mixing Markov laws can have a periodic
  nonmixing limit.

Status: completed/registered as a finite realization theorem and an exact
coherence boundary; no unrestricted order descent claimed.
