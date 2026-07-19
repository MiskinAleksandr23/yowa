# R-757: proper-face parity-selector capacity and the rare-defect boundary

## 0. Verdict

This memo develops the R-756 Section 2.2 selector, still **after** a
protected pair catalogue has been postulated.  It does not identify the
R-753 scalar with that catalogue and does not construct an off-diagonal
joining of powers of one transformation.

There is a sharp finite linear-code answer.  Let every one of `t` remote
roles contain `M` independent bits, and let a full-role query use one bit
from every role.  If an anchor reveals a fixed, or independently randomized
and itself revealed, family of such linear queries and is exactly
independent of every proper collection of remote roles, then its row code
projects injectively to every single role.  Hence

```text
effective query rank <= M,
number of full-role query characters learned by the anchor <= M.       (0.1)
```

The second inequality is stronger than the rank bound: listing dependent
queries does not evade it.  The associated conditional-expectation Gram
is exactly diagonal, its protected trace satisfies `A_0<=M`, and all
defined R-754 splitting factors are `kappa_j=1`.  Consequently

```text
M^(-t/2) A_0 <= M^(1-t/2).                         (0.2)
```

Thus an exact proper-face parity selector cannot simultaneously stress a
positive normalized pair entrance when `t>=3`.  At `t=2`, however, the
bound is critical and is attained: one can have `A_0=M`, an exact diagonal
Gram, and both `kappa` factors equal to one.  Moreover the relative
conditional square has exact product on every proper collection of its
full `2t` remote role blocks, not just between the anchor and a proper
collection of the original `t` roles.  This is a genuine simultaneous
**soft-hypothesis implication stress** to pair entrance plus pair
coherence.

The `t=2` stress survives both of the main finite combinatorial repairs.
Its learned `t`-edge tuple in each arm can be made pointwise internally
endpoint-disjoint with trace asymptotic to a positive constant times `M`;
and it can use derived edge
parities `x_{i,{u,v}}=z_{i,u}z_{i,v}`, including all triangle relations,
rather than fictitious independent edge bits.  A cyclic-translation code
learns `M` such edge tuples and only `O_t(N)` of its `M=binom(N,2)` rows
are internally colliding.  Deleting those rows retains `A_0/M -> 1` and
keeps every `kappa_j=1`.

There is an equally sharp warning for moving limits.  If every proper face
is only `epsilon_M`-close to product in total variation, the exact bound
weakens to

```text
A_0 <= M + 2t epsilon_M M^t.                       (0.3)
```

A rare branch of probability `delta_M asymp M^(-t/2)` which reveals all
parities in an arm-legal full-role ledger has

```text
proper-face TV <= delta_M -> 0,
A_0^legal=M^(t/2),
selected Gram diagonal,
kappa_j^legal=1 for every j.                       (0.4)
```

Therefore pairwise/proper-face convergence with no rate does not let one
apply the exact capacity theorem to the growing address catalogue.  It
would take a uniform rate `epsilon_M=o(M^(-t/2))`, a uniform-integrability
statement excluding the rare branch, or genuine same-`T` marked graph
provenance.

All constructions below are static conditional joinings (or finite
moving-row stresses).  Within-arm endpoint disjointness and vertex-edge
relations do not supply stationarity, one fixed chronology, an inherited
bounded mark, or origin as a weak limit of off-diagonal graphs of powers
of one `T`.  Nothing here is a counterexample to multiple mixing, and no
proof or counterexample for the Rokhlin multiple-mixing problem is
claimed.

---

## 1. The linear query model

Write `E={1,...,M}` and let

```text
X=(X_1,...,X_t),       X_i in F_2^E                 (1.1)
```

be uniform product bits.  For a tuple
`bold e=(e_1,...,e_t) in E^t`, write

```text
q_(bold e)=(delta_(e_1),...,delta_(e_t)) in F_2^(tM),
v_(bold e)(X)=(-1)^[<q_(bold e),X>].                (1.2)
```

Thus `q_(bold e)` has Hamming weight one in every role block.  Let `Q` be
a possibly redundant binary query matrix, independent of `X`, and reveal

```text
A=(Q,QX).                                           (1.3)
```

The matrix itself is included in the anchor; this is the most favourable
version for a moving random selector.  Let

```text
C_Q=rowspan(Q) <= direct_sum_(i=1)^t F_2^E          (1.4)
```

be its effective query code.  Repeating rows or listing many dependent
full-role queries changes neither `A` nor `C_Q` up to an invertible
re-encoding of the revealed bits.

For a set `I` of missing roles, let `pi_I` be coordinate projection of a
codeword to the blocks in `I`.  The complementary set `S=[t]\I` is the
proper face which is retained.

### Lemma 1.1 (proper-face product is projection injectivity)

For fixed `Q`, the following are equivalent.

1. `QX` is independent of `X_S`.
2. `pi_I:C_Q -> direct_sum_(i in I) F_2^E` is injective.
3. If `Q_I` denotes the columns in the missing roles, then
   `rank(Q_I)=rank(Q)`.

Consequently `(A,X_S)` is product for every proper `S` if and only if,
for almost every revealed `Q`, every single-block projection

```text
pi_i:C_Q -> F_2^E                                  (1.5)
```

is injective.

#### Proof

Take any character of `QX`.  After redundant output characters are
factored out, it has a unique incidence vector `c in C_Q`.  Its
conditional average after `X_S` is fixed vanishes exactly when
`pi_I(c)!=0`.  Hence independence of all characters is equivalent to
`ker(pi_I|C_Q)={0}`, proving the first two equivalences.  In matrix form,
a nonzero codeword killed by `pi_I` is exactly a nontrivial row
combination which is zero on `Q_I`, giving the rank statement.

If every single-block projection is injective, projection onto any
nonempty union of missing blocks is injective as well.  Conversely every
proper face includes the face missing only role `i`.  Since `Q` is
independent and is itself revealed, exact product cannot be recovered by
averaging bad values of `Q`.  QED.

This is full marginal product, not merely deletion of scalar products
which happen to use all roles.

### Lemma 1.2 (the full deleted square has all proper faces product)

Fix `Q` and form the relative conditional square of the `t` remote roles
over the anchor:

```text
rho_Q(dX^0,dX^1)
 =int Law(dX^0|A) Law(dX^1|A) Law(dA).              (1.6)
```

Regard its `2t` blocks `X_i^r`, `r in {0,1}`, as separate physical roles.
Then every proper collection of those `2t` blocks has product law if and
only if every `pi_i:C_Q -> F_2^E` is injective.  For random revealed `Q`,
the averaged deleted square has all proper faces product if and only if
this injectivity condition holds almost surely.

#### Proof

For fixed `Q`, the relative density of (1.6) with respect to two independent
uniform copies is the Fourier sum

```text
d rho_Q/d(mu tensor mu)(X^0,X^1)
 =sum_(c in C_Q)(-1)^[<c,X^0>+<c,X^1>].             (1.7)
```

Thus the relation code of the deleted square is the diagonal code

```text
Delta C_Q={(c,c):c in C_Q}.                         (1.8)
```

After any one block `X_i^r` is integrated out, every nonconstant term in
(1.7) vanishes exactly when `pi_i(c)!=0` for every nonzero `c in C_Q`.
That is precisely injectivity of `pi_i`.  Since a law has every proper
role marginal product if and only if this holds after every single-block
deletion, the fixed-`Q` equivalence follows.  If `Q` is random and revealed,
each fixed-`Q` proper marginal is the same uniform product law, so averaging
over `Q` preserves it.  Conversely, if bad `Q` have positive probability,
the finite character space contains some nonzero `c` and some role `i`
with `Pr[c in C_Q, pi_i(c)=0]>0`.  The corresponding duplicated Fourier
coefficient in (1.7) is nonnegative and survives deletion of `X_i^r`, so
averaging cannot cancel it.  QED.

Lemma 1.2 is the full R-425-style deleted-square statement.  It must not be
confused with internal word-endpoint legality: a Gram diagonal repeats the
same address tuple in the two arms even though the resulting `2t`-role
probability law has all proper role marginals product.

---

## 2. Exact capacity and the conditional-square Gram

Define the hyperedge section of a code by

```text
H(C)={bold e in E^t:q_(bold e) in C}.               (2.1)
```

### Theorem 2.1 (exact parity-selector capacity)

If every single-role projection of `C` is injective, then

```text
dim(C)<=M,                  |H(C)|<=M.              (2.2)
```

If `|H(C)|=M`, then the elements of `H(C)` form a basis of `C`, and after
using the first role as the index there are permutations
`sigma_2,...,sigma_t` of `E` such that

```text
H(C)={(e,sigma_2(e),...,sigma_t(e)):e in E},
C={(a,P_(sigma_2)a,...,P_(sigma_t)a):a in F_2^E}.  (2.3)
```

#### Proof

Injectivity of one projection gives `dim C<=M`.  Fix any role `i`.  The
map

```text
q_(bold e) in H(C) -> delta_(e_i)                  (2.4)
```

is injective: two codewords with the same `i`th label have a difference
annihilated by `pi_i`, and hence are equal.  There are only `M` unit
vectors, proving `|H(C)|<=M`.

At equality the first-role projections of the `M` hyperedges are all
standard basis vectors, so those hyperedges are linearly independent.
They form a basis because `dim C<=M`.  In every other role their
projections are again the `M` distinct standard basis vectors, giving a
permutation matrix.  This proves (2.3).  QED.

The equality classification also shows directly that no nontrivial sum
of its basis queries is another full-role query: its Hamming weight in
every block is the number of selected basis rows.

Let

```text
Kf=E[f(X)|A]                                        (2.5)
```

on the joint probability space of `(Q,X)`.  It is a positive unital
conditional Markov operator and `P=K^*K` is its genuine conditional
square.  Walsh projection gives exactly

```text
K v_(bold e)=1_(q_(bold e) in C_Q) v_(bold e),

G(bold e,bold f)
 =<K v_(bold e),K v_(bold f)>
 =1_(bold e=bold f) Pr[q_(bold e) in C_Q].          (2.6)
```

The second identity holds even for random `Q`, because distinct Walsh
characters of the full product `X` are orthogonal.  Thus the Gram is
exactly diagonal and

```text
A_0=sum_(bold e)||K v_(bold e)||^2
   =E_Q |H(C_Q)| <= M.                              (2.7)
```

At every R-754 release, expanding the corresponding partial sum produces
only diagonal terms.  Therefore, provided `A_0>0`,

```text
R_j=A_0,       kappa_j=R_(j+1)/R_j=1,   0<=j<t.    (2.8)
```

Here and below the R-754 sums are the collision-permitting Cartesian
ledger.  If a selected catalogue `D subset E^t` is imposed, set
`h_(bold e)=0` outside `D`; diagonality then gives instead

```text
R_j^D=sum_(bold e in D)||K v_(bold e)||^2,
kappa_j^D=1                                         (2.9)
```

at every defined release.  This zero-extension is what licenses later
uses of a non-Cartesian internally legal catalogue.  It does not make a
diagonal pair `(bold e,bold e)` legal at the final physical endpoint: the
two arms repeat all of their word endpoints there.

Combining (2.7) with the protected-pair normalization proves (0.2).
In particular exact proper-face product plus a positive lower bound for
`M^(-t/2)A_0` rules out this diagonal selector for `t>=3`.  It does not
rule it out at `t=2`.

### 2.1 The exact `t=2` simultaneous stress

Choose a uniform permutation `sigma` of `E` and let

```text
C_sigma=span{(delta_e,delta_(sigma(e))):e in E}.
                                                              (2.10)
```

Reveal `sigma` and a basis of the corresponding parity values.  Both
single-role projections are isomorphisms, so both proper role marginals
are exactly product.  A fixed tuple `(e,f)` belongs to `H(C_sigma)` with
probability `1/M`; hence

```text
G((e,f),(e',f'))
 =M^(-1) 1_((e,f)=(e',f')),
A_0=M,
M^(-1)A_0=1,
kappa_0=kappa_1=1.                                 (2.11)
```

By Lemma 1.2, the associated four-role deleted square has every proper
role marginal exactly product.  Its collision-permitting cumulative
pair-to-discrete ratio is nevertheless `M^(-1)`.  If instead the literal
full physical endpoint mask is applied, every surviving Gram entry would
need the two arm edge-tuples to have disjoint word endpoints; the diagonal
Gram then contributes zero.  Thus the selector simultaneously satisfies
the soft pair entrance and destroys normalized pair coherence.  The
missing hypothesis cannot be only exact full-deleted-square proper faces
and conditional-square positivity.

For general `t`, independent uniform permutations in (2.3) give

```text
G(bold e,bold f)=M^(-(t-1))1_(bold e=bold f),
A_0=M,
kappa_j=1.                                         (2.12)
```

This saturates the capacity theorem but its normalized entrance vanishes
for `t>=3`.

---

## 3. Within-arm endpoint disjointness is compatible with the `t=2` stress

Suppose now that `E` is the set of unordered word-edges on an `N`-vertex
address set, so `M=binom(N,2)`.  A tuple of `t` role edges is **arm-legal**
when its `2t` internal endpoints are distinct.  This is the R-519 pair-node
mask on one arm.  Full endpoint legality after the ket/bra release is
stronger: the two arm tuples together must have `4t` distinct endpoints.
No diagonal Gram entry is legal for that latter mask.

There are two useful collision repairs.

### 3.1 Independent edge-sign version

When `N` is divisible by `2t`, a one-factorization of `K_N` partitions its
edges into perfect matchings.  Split every perfect matching into groups
of `t` disjoint edges and cyclically permute each group.  This gives
bijections `sigma_1=id,sigma_2,...,sigma_t` of `E` such that

```text
(sigma_1(e),...,sigma_t(e))                         (3.1)
```

is internally disjoint for every `e`.  The equality code (2.3) therefore
has `M` arm-legal learned hyperedges, exact proper-face product both before
and after the full deleted square, a diagonal Gram, and all selected-ledger
`kappa_j=1`.  At `t=2` its normalized pair trace is exactly one.  Its
diagonal cross-arm entries still fail the final full endpoint mask, as
they should in a coherence stress.

This construction treats the signs indexed by distinct word-edges as
independent coordinates.  It solves the collision mask, but does not
reproduce the triangle relations of edge payloads derived from vertex
signs.

### 3.2 Vertex-derived edge parities

The stress also survives those relations.  Let the address vertices be
`V=Z/NZ`, with `N` odd, and let every role contain independent vertex
bits `Z_(i,u)`.  Put

```text
x_(i,{u,v})=(-1)^(Z_(i,u)+Z_(i,v)).                 (3.2)
```

If `a_e in F_2^V` is the incidence vector of an edge, these characters
obey all identities generated by cycles; their span is the even-weight
space

```text
W={a in F_2^V:sum_u a_u=0},       dim W=N-1.        (3.3)
```

Choose distinct shifts `c_1,...,c_t` and define

```text
C_shift={(P_(c_1)a,...,P_(c_t)a):a in W}.          (3.4)
```

Every role projection is an isomorphism, so the anchor which reveals a
basis of (3.4) is exactly independent of every proper role face.  Although
only `N-1` independent parity bits are needed, the edge analogue of the
hyperedge section learns exactly the `M` dependent full-role edge
characters

```text
H_edge(C_shift)=
 { (e+c_1,...,e+c_t):e in E }.                     (3.5)
```

Indeed an element of (3.4) has edge weight two in one role if and only if
its source `a` has weight two, in which case all role edges are the stated
translates.

For fixed `i!=j`, the translated edges `e+c_i` and `e+c_j` intersect only
when the unoriented difference of the endpoints of `e` is
`+/- (c_i-c_j)`.  For odd `N` there are `N` edges of any such difference.
Consequently the number `L_N` of arm-legal learned rows obeys

```text
M-N binom(t,2) <= L_N <= M,
L_N/M >= 1-t(t-1)/(N-1) -> 1.                     (3.6)
```

Delete the internally colliding rows from the protected ledger by the
zero-extension convention in (2.9).  The remaining selected Gram is still
diagonal, so exactly

```text
A_0^legal=L_N,              kappa_j^legal=1.        (3.7)
```

For `t=2`, `M^(-1)A_0^legal -> 1`.  This is a
triangle-compatible, asymptotically arm-collision-free version of the
exact simultaneous stress.  It does not remove the intentional equality
of the ket and bra tuples on the Gram diagonal.

If literal pointwise disjointness before deletion is preferred, partition
`V` into `t` disjoint blocks of size `s=floor(N/t)` and identify their
even-weight spaces.  The graph code over the first block learns
`binom(s,2)` full-role edge tuples, every one arm-legal.  It has exact
proper-face product, including in the full deleted square, and a diagonal
Gram.  At `t=2`,

```text
binom(floor(N/2),2)/binom(N,2) -> 1/4,             (3.8)
```

which is still a positive normalized pair entrance.

---

## 4. Approximate proper faces: exact total-variation accounting

The exact capacity theorem is not stable at the rate furnished merely by
weak pairwise mixing.

For a fixed query matrix `Q`, let

```text
d=rank Q,       d_I=rank Q_I.                      (4.1)
```

The unconditional law of `QX` is uniform on a `2^d`-point subspace.  Once
the retained face `X_S` is fixed, it is uniform on a coset of the
`2^(d_I)`-point missing-role image.  Therefore

```text
TV( Law(QX,X_S), Law(QX) tensor Law(X_S) )
 =1-2^(d_I-d).                                     (4.2)
```

For random revealed `Q`, the total variation is the expectation of the
right side.  In particular, if every single-missing-role face has total
variation at most `epsilon`, then

```text
Pr[pi_i:C_Q -> F_2^E is not injective] <=2 epsilon. (4.3)
```

Indeed every positive rank defect contributes at least `1/2` in (4.2).
A union bound, Theorem 2.1 on the good event, and the trivial
`|H(C)|<=M^t` on the bad event give

```text
A_0=E|H(C_Q)| <= M+2t epsilon M^t.                 (4.4)
```

Hence a critical diagonal trace `A_0>=cM^(t/2)` for `t>=3` forces

```text
epsilon >= [cM^(t/2)-M]/[2tM^t]
        =(c/(2t)+o(1))M^(-t/2).                    (4.5)
```

The scale in (4.5) is attained.

### Proposition 4.1 (rare-defect critical selector)

Let `D_M subset E^t` be any arm-legal catalogue with
`|D_M| asymp M^t`.  Independently of `X`, choose a flag `F` with

```text
Pr(F=1)=delta_M=M^(t/2)/|D_M|.                     (4.6)
```

For large `M` this is at most one.  If `F=0`, reveal only the flag.  If
`F=1`, reveal the flag and all parity values `v_(bold e)`,
`bold e in D_M`.  Let `A` denote that anchor and `Kf=E(f|A)`.  Then

```text
K v_(bold e)=F v_(bold e),             bold e in D_M,
G(bold e,bold f)=delta_M 1_(bold e=bold f),
A_0^D=delta_M |D_M|=M^(t/2),
kappa_j^D=1.                                        (4.7)
```

Here `G` and `A_0^D` are restricted to the selected ledger `D_M` and
zero-extended outside it as in (2.9).  The row span of the listed queries
may incidentally reveal additional full-role characters outside `D_M`, so
the unrestricted trace `E|H(C_Q)|` need not equal `A_0^D`; no such equality
is used.  Moreover every anchor/remote proper-face marginal, and every
proper marginal of the resulting full `2t`-role deleted square, has total
variation at most `delta_M=O(M^(-t/2))` from product.

#### Proof

On the rare branch every listed parity is anchor-measurable; on the common
branch its conditional mean is zero.  This proves the first identity.
Walsh orthogonality gives the diagonal selected Gram, its trace, and (by
the zero-extended identity (2.9)) all selected-ledger `kappa` identities.

The flag separates the two anchor components.  The `F=0` component is
exactly product.  The total-variation defect of the `F=1` component is at
most one, so convexity -- in fact direct decomposition over the revealed
flag -- bounds every anchor/remote proper-face defect by `delta_M`.  The
relative square is the same mixture: on `F=0` it is product, while the
entire `F=1` square has mixture weight `delta_M`.  Hence each of its proper
`2t`-role marginals is also within `delta_M` of product.  QED.

For internally disjoint word-edges one may take

```text
|D_M|=product_(r=0)^(t-1) binom(N-2r,2)
     =(1+o(1))M^t,                                 (4.8)
```

so the selected pair ledger uses no within-arm collision rows.  It is
stronger than weak
proper-face convergence on the growing finite sigma-fields: the entire
finite marginal is close in total variation, yet the normalized moving
selected trace stays one.

This does not contradict Theorem 2.1.  On the rare branch at least one
single-role projection has a large kernel; exact proper-face product fails
there.  The branch disappears in every unweighted marginal limit but is
amplified by the `M^t`-sized moving catalogue.

---

## 5. Origin firewalls

The capacity theorem and stresses separate three logically different
inputs.

1. **Proper-face law.**  Lemma 1.1 is exact for the finite linear selector.
   Proposition 4.1 shows that convergence of the finite law without a
   catalogue-dependent rate is insufficient.
2. **Collision and edge relations.**  Section 3 supplies either literal
   within-arm endpoint disjointness or an `o(M)` within-arm collision
   deletion, and it can retain the vertex-derived triangle relations.
   The cross-arm Gram diagonal intentionally remains illegal at the final
   physical endpoint.  These repairs do not create dynamical provenance.
3. **One-`T` graph origin.**  The anchor here is a static parity statistic
   of independent remote roles.  No integers `n_(d,i)` are supplied for
   which the whole joining is an off-diagonal graph row
   `(x,T^(n_(d,1))x,...,T^(n_(d,t))x)`.  No one infinite R-730 chronology,
   fixed nonproduct response, R-519 arm cut, or inherited reader is
   transported.  In Proposition 4.1 both the flag scale and the revealed
   catalogue move with `M`.

A cyclic shift of the **finite address labels** in (3.4) is only a code
symmetry.  It must not be confused with powers of the measure-preserving
transformation in the Rokhlin problem.  Likewise, realizing this finite
probability law somewhere inside a Bernoulli space would not identify it
as an off-diagonal joining of powers of that Bernoulli shift.

Thus the exact `t=2` construction -- including full `2t`-role
deleted-square proper faces -- proves a real limitation of a proposed
soft Markov/proper-face proof of `G_pair-coherence`, but it is an
implication stress, not a dynamical counterexample.  For `t>=3`, the exact
linear parity selector is eliminated by capacity; the remaining loopholes
are rare moving face defects and structures not representable as linear
query codes.

---

## 6. Handoff to the pair-coherence gate

Within the parity-query class the ledger is now exact:

```text
exact all-proper-face product
 -> single-role projection injectivity;                       PROVED

projection injectivity
 -> learned full-role characters / diagonal trace <=M;       PROVED

exact diagonal parity selector + positive normalized
pair entrance for t>=3;                                      IMPOSSIBLE

same hypotheses for t=2
 -> pair coherence;                                          FALSE as a soft
                                                               implication

proper faces tend to product with no M-dependent rate
 -> exact capacity at the moving trace scale;                 FALSE

completed marked nonproduct one-T graph provenance
 -> exclusion of the t=2 selector or the rare-defect
moving selector;                                             OPEN
```

Accordingly this route narrows P1 in two different ways.  For `t>=3`, a
critical exact selector must leave the linear-code/proper-face class.  For
`t=2`, even the exact class contains an arm-collision-safe critical
diagonal stress whose cross-arm endpoint is zero, so the missing proof must
use genuine graph chronology or an inherited-reader identity.  At every
`t`, weak proper-face convergence alone must be supplemented by a
quantitative tail principle before the exact rank bound can be used on a
growing catalogue.
