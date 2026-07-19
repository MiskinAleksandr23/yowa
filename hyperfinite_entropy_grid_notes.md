# R-043: hyperfinite entropy grids and the rank-one collision barrier

This note asks whether the high-rank standard shadow of a bad off-diagonal
sequence can be amplified on a very large finite or hyperfinite grid.  The
answer obtained here is negative for the entropy mechanisms considered.
There is one genuine consequence: actual exchangeable replication has
entropy linear in the number of replicated rows.  In a zero-entropy factor
those rows must therefore have zero density in their one-dimensional orbit
span.  A rank-one collision lemma and explicit cyclic linear models show why
passing to an internal grid does not improve that density statement.

The word `entropy` below always means Shannon entropy of a finite partition;
logarithms are natural unless a base is displayed.  Labels of repeated grid
cells are never counted as new random variables.

## 1. Fixed-partition normalization

Suppose that `r>=3` is a least failed order and put `s=r-1`.  Refine the
finitely many witness events to one finite partition `P` with alphabet `A`.
Write

```text
xi_n=P o T^n,                 nu=Law(xi_0),
h_0=H(nu)>0.                                                   (1)
```

After normalizing one time to zero and taking a subsequence, the laws of

```text
(xi_0,xi_(n_1^m),...,xi_(n_s^m))
```

converge to a law `lambda` on `A^(s+1)` such that every proper marginal is
the corresponding product marginal and `lambda!=nu^(s+1)`.  Therefore

```text
I_* = D(lambda || nu^(s+1))
    = (s+1)h_0-H(lambda) >0.                            (2)
```

After the Pinsker localization one may do this in a factor for which

```text
H(P^[-D,D])/(2D+1) -> 0.                               (3)
```

The partition in (1)--(3) is fixed.  In particular, neither `P` nor its
alphabet is allowed to depend on `m`, on a grid side, or on the number of
replicated rows.

## 2. What Shearer actually says about many bad cells

Let `(Z_v)_(v in V)` be finite-alphabet variables with prescribed one-site
marginals `pi_v`, and let `E` be a finite hypergraph on `V`.  Put

```text
TC(V)=D(Law(Z_V) || tensor_(v in V) pi_v),
TC(e)=D(Law(Z_e) || tensor_(v in e) pi_v).              (4)
```

Assume that every vertex has degree at most `Delta`.  Add
`Delta-deg(v)` copies of the singleton `{v}` to the edge cover.  Shearer's
inequality for this exactly `Delta`-fold cover gives

```text
Delta H(Z_V)
 <= sum_(e in E) H(Z_e)
      +sum_(v in V)(Delta-deg(v))H(Z_v).
```

Rearranging proves the exact relative-entropy inequality

```text
sum_(e in E) TC(e) <= Delta TC(V).                      (5)
```

For distinct translated cells

```text
e_t={t,t+n_1,...,t+n_s},
```

each orbit site belongs to at most `s+1=r` cells: for each role `i` there
is at most the center `t=v-n_i`.  Hence

```text
sum_t TC(e_t) <= r TC(V).                              (6)
```

If every late cell has `TC(e_t)>=I_*/2`, (6) says that the *global entropy
deficit* is at least `I_* |E|/(2r)`.  This points in the wrong direction for
a zero-entropy contradiction: zero entropy makes the global deficit nearly
maximal.  It gives no lower bound proportional to the number of cells for
`H(Z_V)`.

If the same center is given multiplicity `w_t`, its contribution to both
the left side and the covering degree is multiplied by `w_t`.  Thus (5)
does not amplify information by counting the same translated cell many
times.

## 3. A real gain: exchangeable rows have linear entropy

The replicated-row construction of R-026 can be Ramsey refined to an
actual exchangeable array

```text
W_j=(Y_(j,1),...,Y_(j,s)),       j=1,2,...,             (7)
```

whose every anchored row has law `lambda`, and in which every selection of
at most `s` scalar coordinate algebras has product law.  Let `Theta` be its
de Finetti directing measure.  R-036 proves

```text
Theta_J=nu^J almost surely whenever 2|J|<=s.            (8)
```

Set `k=floor(s/2)`.  For any fixed `J` of size `k`, (8) and monotonicity of
entropy under projection give

```text
H(Theta) >= H(Theta_J)=k h_0        almost surely.      (9)
```

Here `H(Theta)` means entropy of one row conditionally distributed
according to the random finite-alphabet law `Theta`.  Conditional iid and
(9) now give the fully quantitative bound

```text
H(W_1,...,W_K)
 >= H(W_1,...,W_K | Theta)
 = K E H(Theta)
 >= kK h_0.                                            (10)
```

This is stronger than the logarithmic support bound supplied by mere
`s`-wise independence.

### 3.1 Consequence for a fixed zero-entropy coding

For every fixed `K`, entropy continuity on a finite alphabet transfers
(10) back to a sufficiently late finite-stage replicated batch.  Choose
one such stage with error at most one, and let `D_K` be the largest absolute
orbit time used by its remote coordinates.  Then

```text
H(P^[-D_K,D_K]) >= kK h_0-1.                           (11)
```

Combining (3) and (11) proves

```text
K/D_K -> 0.                                            (12)
```

Indeed, a subsequence with `K>=eta D_K` would give a positive lower bound
for the left side of (3).  Thus exchangeable replication supplies linear
information, but the fixed zero-entropy realization forces that
information onto a zero-density set of orbit sites.

This is an actual standard statement; no Loeb entropy is used in its proof.
It also identifies the missing quantity precisely: a contradiction would
follow from a positive lower bound on `K/D_K`, not from increasing `K`
alone.

### 3.2 The coefficient in (10) is sharp

Let `q>=s` be a prime power, let `k=floor(s/2)`, choose distinct
`t_1,...,t_s in F_q`, and let

```text
C={(p(t_1),...,p(t_s)): deg p<k} <= F_q^s.             (13)
```

This is an `[s,k]` MDS code.  The barycentric vector

```text
h_i=(product_(l!=i)(t_i-t_l))^(-1)                    (14)
```

has no zero coordinate and annihilates `C`.  Choose a coset `Theta` of
`C` uniformly from `F_q^s/C`; conditional on `Theta`, let the rows `W_j`
be iid uniform points of that coset.  Finally put

```text
H=h dot W_j,                                           (15)
```

which is well defined by the coset and does not depend on `j`.

Unconditionally one row is uniform on `F_q^s`.  The anchored tuple
`(H,W_j)` has all proper marginals product, because `h_i!=0` for every
`i`, whereas the full tuple satisfies the deterministic relation (15).
Moreover every selection of at most `s` scalar variables from `H` and all
rows is product.  To check the last claim, note that every projection of
`C` onto at most `k` coordinates is onto and hence independent of the
coset.  Since two row blocks of size greater than `k` already use more
than `s` coordinates, at most one selected block is large; its remaining
marginal is product after averaging over the uniform coset.  If `H` is
selected, that one large block has size at most `s-1`, and the full-support
linear form in (15) again makes it independent of `H`.

For this model

```text
H(W_1,...,W_K | Theta)=kK log q,                       (16)
```

so the slope in (10) cannot be improved using only the replicated proper-
product identities and exchangeability.  This is a finite, exact version
of the common-secret obstruction.

## 4. Rank-one grid geometry

Take `d` integer directions `a=(a_1,...,a_d)` and the coefficient box

```text
Q_L={0,...,L-1}^d,
phi(q)=q dot a,
M=sum_i |a_i|.                                        (17)
```

The image is contained in an interval of length at most
`2(L-1)M+1`; hence

```text
|phi(Q_L)| <= 2(L-1)M+1.                              (18)
```

In particular, if `phi` is injective on `Q_L`, then for `L>=2`

```text
L^(d-1) <= 3M.                                        (19)
```

Conversely, as soon as `L^d>2(L-1)M+1`, pigeonhole produces a nonzero
kernel vector `c=q-q'` with `|c_i|<L` and `c dot a=0`.  Thus a box large
enough to have genuinely high-dimensional volume necessarily sees the
one-generator kernel.

For a shape with directions `a_1,...,a_s`, the cell indexed by `q` is just
the one-dimensional translated cell centered at `phi(q)`.  Two coefficient
points with the same image label the identical measurable tuple.  After
deduplication there are at most `2LM+1` centers, and the degree bound in
(6) is still `r`; before deduplication, multiplicity increases the Shearer
covering degree by exactly the same factor.

The same calculation applies to `K` replicated direction tuples: take
`d=sK` and include all their directions in (17).  Algebraic dimension of
the coefficient box does not change the fact that the observable sites lie
in one integer interval.

### 4.1 Boundary entropy cannot outrun the orbit interval

A genuine `d`-dimensional linear constraint field often has box entropy of
boundary order `O(L^(d-1))`.  In the collision-free range (19), its ratio to
the containing one-dimensional interval of length `asymp LM` is at most

```text
O(L^(d-1)/(LM)) = O(L^(d-2)/M) = O(1/L).              (20)
```

Trying to make `L^(d-1)` much larger than `M` enters the collision regime,
where the purported distinct boundary variables and cells have already
identified under `phi`.  A volume-order lower bound would be stronger, but
it does not follow from local pure `r`-way information; Sections 5 and 6
give exact zero-volume-entropy models with the same local laws.

## 5. Exact finite cyclic one-generator tests

The following models retain much more than an abstract higher-rank field:
they are generated by one transitive finite cyclic transformation, their
bad shapes can be made pairwise separated, and every translated cell has
the same defect.

### 5.1 Deterministic parity with logarithmic total entropy

Let `F=F_(2^d)`, let `gamma` generate `F^*`, and put `N=2^d-1`.  On the
transitive `N`-cycle

```text
Omega=F^*,       Tz=gamma z,
X_t(z)=Tr_(F/F_2)(z gamma^t),                          (21)
```

choose `A` with `gamma^A!=1` and define `B` by

```text
gamma^B=1+gamma^A.                                    (22)
```

Then, for every `t`,

```text
X_t+X_(t+A)+X_(t+B)=0.                                (23)
```

Under uniform measure on all of `F`, any two distinct coordinates in one
period are exactly independent fair bits.  Removing zero to obtain the
transitive cycle changes every one- and two-coordinate atom probability by
`O(1/N)`.  The complete cyclic name is determined by `z`, and in fact is
injective, so

```text
H((X_t)_(t in Z_N))=log_2 N.                           (24)
```

There are `N` translated parity cells in (23), each with a one-bit limiting
defect, while the total source entropy is logarithmic.

The shape can be chosen separated.  For a cyclic arc `S_M` of size at most
`2M+1`, exclude values of `A` for which one of

```text
A, B, B-A
```

lies in `S_M`.  The maps

```text
alpha -> alpha,
alpha -> 1+alpha,
alpha -> (1+alpha)/alpha
```

are injective on their domains, so fewer than `3|S_M|` values are excluded.
Taking `M->infinity` with `M=o(N)` leaves an admissible `A`.  Integer
representatives of `0,A,B` then have all pairwise distances tending to
infinity.

This model also attains, up to the vanishing omission of zero, the sharp
logarithmic entropy bound for `N` pairwise-independent binary variables.

### 5.2 A full-support noisy parity version on one transitive cycle

Fix the polynomial

```text
p(u)=1+u^A+u^B.                                       (25)
```

Choose an integer `L` coprime to `N` such that `p` is invertible in
`F_2[u]/(u^L-1)`.  This is always possible: `p(1)=1`, its finitely many
nonzero roots have finitely many orders greater than one, and one may choose
a prime `L` avoiding those orders and the prime divisors of `N`.  Choose a
cyclic binary word `e` of length `L` with a prescribed non-half density of
ones and solve uniquely

```text
p(u)c=e            modulo u^L-1.                      (26)
```

On

```text
Omega=F^* times Z_L,
T(z,j)=(gamma z,j+1),                                  (27)
```

the coprimality makes `T` one transitive cycle of length `NL`.  Define

```text
X_t(z,j)=Tr(z gamma^t)+c_(j+t).                        (28)
```

Equations (23) and (26) give

```text
X_t+X_(t+A)+X_(t+B)=e_(j+t).                           (29)
```

As `N->infinity`, the proper pair marginals tend uniformly to product and
the triple law tends to the noisy-parity law whose syndrome has the
empirical bias of `e`.  If that bias tends to `p_0!=1/2`, its local defect
in bits tends to

```text
1-h_2(p_0)>0.                                         (30)
```

Nevertheless the complete name has entropy at most `log_2(NL)`, whereas
there are `NL` translated cells.  The error word in (29) is a single
periodic low-entropy source, so the local KL defects are maximally
redundant rather than additive.

These finite cycles are not offered as mixing counterexamples.  They prove
that finite-grid entropy, local KL, proper marginal independence, shape
separation, cyclic graph origin, transitivity, and even a full-support
noisy sector do not by themselves yield the required uniform lower bound.
Any successful use of mixing must use the same fixed standard coding across
unbounded scales, not just each finite diagram.

## 6. Further adversarial audits

### 6.1 Ledrappier/common-syndrome grids

On `F_2^(Z^2)`, let the Haar field satisfy

```text
X_(i,j)+X_(i+1,j)+X_(i,j+1)=0.                        (31)
```

Distinct sites are pairwise independent, every elementary triangle has an
exact pure three-way relation, and an `L by L` patch is determined by
`O(L)` boundary bits.  If `C` is one independent biased bit and `C` is
added to every site, then every triangle syndrome becomes the same bit
`C`; all proper pair marginals remain product, the one-cell law is
full-support noisy parity, and patch entropy is still `O(L)+H(C)` rather
than `Omega(L^2)`.  The higher-dimensional analogue has boundary entropy
`O(L^(d-1))`.

Thus neither full support nor conditional mixture language makes cell KL
additive.  The finite cyclic construction in Section 5 is the one-generator
counterpart of this module picture.

### 6.2 Sparse sequence entropy in a mixing zero-entropy system

Let `T` be any mixing transformation and `P` any finite partition.  For
every `K` and `epsilon>0`, times

```text
0=t_1<t_2<...<t_K
```

can be chosen recursively so that

```text
H(join_j T^(-t_j)P) >= K H(P)-epsilon.                 (32)
```

At the `j`th step the join already chosen is one fixed finite partition;
twofold mixing makes its joint atom law with `T^(-n)P` tend to product, so
entropy continuity permits the next choice.  No uniform mixing rate is
used.

If `h(T,P)=0` and `epsilon=o(K)`, (32) forces `K/t_K->0`, by exactly the
argument proving (12).  Hence an iid standard sequence can occur in a Loeb
or sequence-entropy shadow of a zero-entropy mixing orbit, but its embedding
in the integer orbit has zero density.  Positive sparse sequence entropy is
therefore compatible with (3).

### 6.3 Superlacunarity

Pairwise separation places no upper bound on the largest time in the first
`K` bad rows.  An admissible sequence may have successive scales larger
than any prescribed function of all earlier scales.  Qualitative mixing
thresholds for the growing row partitions may be superlacunary as well.
Consequently every recursive construction of approximately independent
rows can have

```text
K/D_K -> 0
```

faster than any preassigned rate.  Weighting grid labels does not help:
weights concentrated on collisions increase the covering degree in (5),
and weights on genuinely distinct sites are bounded by the number of
integers in the orbit interval.

## 7. Order of limits and the Loeb/overspill audit

There are three different assertions which must not be exchanged.

1. For each fixed standard `K,L`, first let the bad-sequence stage
   `m->infinity`.  This produces the finite high-rank diagram and, after a
   further diagonal extraction, the exchangeable standard row array.
2. Next let standard `K,L->infinity`.  The realizing stage and its orbit
   diameter `D_(K,L)` also change.  Bounds of size `cK` or
   `cL^(d-1)` imply a KS contradiction only after division by
   `D_(K,L)` and proof that the resulting standard ratio stays positive.
3. Alternatively choose internal `K=[K_m]`, `L=[L_m]`.  Transfer preserves
   the finite entropy and collision inequalities, but `K/D` and
   `L^(d-1)/M` may be infinitesimal.  Overspill produces an unlimited
   cutoff satisfying every fixed finite test; it does not turn either
   infinitesimal ratio into an appreciable one.

Moreover, fixed standard coefficient differences can all escape while a
growing coefficient box contains bounded differences or an exact internal
kernel vector.  Mixing controls the former one coefficient at a time.  It
does not give uniform product estimates over the latter box.  Choosing
`L_m` slowly can enforce all desired estimates on a growing finite list,
but supplies no comparison between `L_m`, the direction size `M_m`, and the
one-dimensional span.

Finally, the external permutation in finite symmetrization cannot be
charged as source entropy.  Sampling a deterministic multiset at random
can look iid while all entropy comes from the random labels.  Bound (10) is
legitimate only for the actual Ramsey/exchangeable limiting row law and is
transferred back one fixed `K` at a time; it still yields only the sparse
standard statement (12).

## 8. Exact surviving gap

The hyperfinite entropy-grid route would close the problem only with a new
uniformity statement of one of the following equivalent practical forms.

* **Positive-density replicated information:** construct finite-stage
  actual row families with `H(remote rows)>=cK` and `K>=c'D`, where `D` is
  their one-dimensional orbit span.
* **Translated conditional nonredundancy:** for a positive-density set of
  centers, prove that the local pure kernels contribute a fixed amount of
  new conditional information after all earlier cells, uniformly over the
  moving shapes.
* **An appreciable internal rank bound:** prove that a hyperfinite family of
  graph-origin cells has information rank comparable to the size of its
  image in the integer orbit, not merely to the number of coefficient-box
  labels.

None follows from ordinary mixing, zero entropy, proper-product cell laws,
conditional iid replication, or the internal rank-`s-1` kernel.  The MDS
array, common-syndrome Ledrappier field, finite transitive cyclic models,
and sparse-selection lemma respectively saturate those four inputs.  The
missing statement must control the moving redundancy or density using a
new identity specific to one fixed standard diagonal partition; phrased
without such an identity, it is the same theorem-strength compatibility
problem as the original conjecture.

