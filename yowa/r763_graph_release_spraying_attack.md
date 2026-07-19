# R-763: graph release, fixed-pair descent, and the rank-one spraying boundary

## 0. Verdict

There is a clean conditional route from a **scalar convex translate
decomposition** to vanishing response.  It is the exact Blum--Hanson
spraying mechanism suggested by rank-one proofs of Kalikow's theorem.
However, the registered general R-519/R-760F graph origin does not supply
that decomposition.

The proposed shortcut

```text
failure of a cumulative lambda/kappa release
 -> one nonzero fixed pair-correlation witness
```

is false as a formal Hilbert-space implication.  A bad `lambda` factor is
only failure of positive trace mass to spread to new address labels; it has
no off-diagonal pairing in its definition.  A bad `kappa` factor is already
compatible with an exactly orthogonal family, where `kappa=1` and every
distinct pair correlation is zero.  Literal same-`T` Bernoulli edge
characters with one fixed pair payload realize the latter firewall.

What rank one adds is not hidden in positivity, conditional expectation, or
the graph tag.  A Rokhlin tower decomposes a joining into scalar column
offsets with nonnegative weights.  The small-return/spraying step makes the
largest column weight tend to zero.  Then mixing and the Blum--Hanson
estimate kill the diffuse convex sum.  Without rank one, protected endpoint
vectors and source spaces move with the completed row, and the available
Gram operator need not be a convex combination of powers on one fixed
Hilbert space.

The exact ledger is

```text
fixed centered f + convex translate weights a_(n,z)
+ max_z a_(n,z)->0 + vanishing remainder
 -> norm and every fixed-reader response vanish;               PROVED

rank-one tower column decomposition + small-return lemma
 -> the preceding spraying package;                             AVAILABLE
                                                        in rank-one route

general actual R-519/JOINT graph chronology
 -> scalar convex translate decomposition;                     NO SOFT ARROW

bad cumulative lambda/kappa product
 -> fixed nonzero pair witness;                                 FALSE

actual graph chronology
 -> release-to-spraying identification or G_row-release;       OPEN.
```

This note neither proves the Rokhlin multiple-mixing theorem nor constructs
a dynamical counterexample.

---

## 1. What failure of the release ratios actually says

At a diagonal release, write

```text
A_k=sum_(e_1,...,e_k,e)||h_(e_1,...,e_k,e,...,e)||^2,
lambda_k=A_(k+1)/A_k.                              (1.1)
```

The old terms form one positive slice of the new trace, so

```text
A_(k+1)=A_k+B_k,       B_k>=0,
lambda_k=1+B_k/A_k.                                 (1.2)
```

There is no bilinear cross term in (1.2).  Thus
`lambda_k/sqrt(M)->0` can hold with `B_k=0`, without producing any pair of
vectors whose correlation is nonzero.

At a pair split, put

```text
A=sum_alpha,e||z_(alpha,e)||^2,
C=sum_alpha||sum_e z_(alpha,e)||^2,
kappa=C/A.                                          (1.3)
```

Expansion gives the exact identity

```text
C-A=sum_alpha sum_(e!=f)
       Re<z_(alpha,e),z_(alpha,f)>,
kappa=1+(C-A)/A.                                    (1.4)
```

The desired critical scale is `kappa` comparable to `sqrt(M)`.  Its failure
does not mean that the right side of (1.4) is negative or large.  If the
vectors with a common tail are mutually orthogonal, then

```text
C=A,       kappa=1,       every e!=f pairing=0.     (1.5)
```

Hence the normalized release is `1/sqrt(M)->0` with no candidate pair
witness at all.

There are only `(t-1)+t=2t-1` release factors.  If their cumulative product
tends to zero along a subsequence, the minimum normalized factor tends to
zero along a further subsequence.  Equations (1.2) and (1.5) show why this
finite dichotomy still does not descend to a fixed physical pair.

---

## 2. Conditional spraying lemma

Let `U` be the Koopman unitary of a mixing transformation on the centered
space `H_0=L2_0(X)`.  For one fixed `f in H_0`, let

```text
P_nf=sum_z a_(n,z)U^z f+r_n,
a_(n,z)>=0,       sum_z a_(n,z)=1,                 (2.1)
delta_n=max_z a_(n,z)->0,       ||r_n||_2->0,       (2.2)
```

where every coefficient family has finite support.

### Proposition 2.1 (Blum--Hanson spraying)

Under (2.1)--(2.2),

```text
||P_nf||_2->0.                                      (2.3)
```

Consequently, for every fixed `y in L2` and fixed
`m in L_infinity`,

```text
<y,P_nf>->0,
int m|P_nf|^2 dmu->0.                               (2.4)
```

#### Proof

First ignore `r_n`.  Given `eta>0`, mixing supplies `K` such that

```text
|<U^qf,f>|<=eta       whenever |q|>K.               (2.5)
```

The total coefficient mass of pairs with `|z-w|<=K` is at most

```text
sum_w a_(n,w) sum_(|z-w|<=K)a_(n,z)
 <=(2K+1)delta_n.                                   (2.6)
```

Therefore

```text
||sum_z a_(n,z)U^zf||_2^2
 <=(2K+1)delta_n||f||_2^2+eta.                      (2.7)
```

First send `n` to infinity and then `eta` to zero.  The remainder in (2.1)
gives (2.3).  Cauchy--Schwarz proves the first statement in (2.4), and
`|int m|P_nf|^2|<=||m||_infinity||P_nf||_2^2` proves the second.  QED.

The same proof handles a fixed finite catalogue `(f_q)`: bounded linear
combinations of finitely many sprayed orbit averages vanish.  It does not
handle a base vector, catalogue, reader, or Hilbert realization chosen
anew from the completed row.

The coefficient dichotomy is now transparent.  Either `delta_n->0` and
Proposition 2.1 kills the response, or a subsequence carries a heavy column
weight.  In a rank-one tower proof, the latter heavy column is precisely
what the small-return lemma excludes.  The release ratios (1.1)--(1.4) do
not manufacture these column weights.

---

## 3. The rank-one input and the missing spraying axiom

On a Rokhlin tower with base `E_n`, height `h_n`, and error tending to zero,
a joining can be cut into pairs of tower columns.  Their relative level
offset is a scalar integer `z`.  Positivity of the joining makes the column
masses nonnegative, and after normalization they give an approximate
formula on tower-approximable fixed tests of the form

```text
P_n f=sum_z a_(n,z)U^z f+r_n(f),
a_(n,z)>=0,       sum_z a_(n,z)=1+o(1).             (3.1)
```

The rank-one small-return argument supplies

```text
max_z a_(n,z)->0                                   (spraying)   (3.2)
```

in the diffuse case.  After harmless renormalization, Proposition 2.1 is
exactly the terminal analytic estimate.  This is the mechanism appearing
in the rank-one proof context discussed in V. V. Ryzhikov,
*Around Kalikow's theorem on multiple mixing*, arXiv:2607.11852.

For the present route, the faithful analogue would be:

> **`G_spray-R519`.**  On the same actual stagewise rows carrying the
> positive JOINT marked entrance, the relevant centered protected endpoint
> is, up to a vanishing `L2` remainder, a bounded combination of convex
> translate averages of one fixed finite catalogue; every scalar shift
> measure has maximal atom tending to zero, and the response reader is
> inherited and fixed before the active row limit.

`G_spray-R519` would kill the positive response by Proposition 2.1 and
close the release route.  It is stronger than `G_row-release`: instead of
proving that the energy spreads coherently to the Cartesian endpoint, it
shows that any diffuse nonproduct endpoint would already vanish.

No registered general-rank R-519 theorem gives (3.1).  A general graph
compiler has no single tower whose levels approximate all measurable sets,
so there is no canonical scalar column-offset measure and no small-return
maximum-atom lemma.  Rank one is exactly the geometry that supplies those
objects.

---

## 4. Why Markov/Gram/graph typing is not a convex translate formula

At depth `n`, the protected construction gives vectors

```text
h_(n,bold e)=Q_n v_(n,bold e)                       (4.1)
```

and the positive Gram matrix
`<h_(n,bold e),h_(n,bold f)>`.  The source space, the map `Q_n`, the
complete-arm flat, and the reader may all move with the completed depth.
Nothing in a Gram representation identifies all these vectors with
`U^z f` for one fixed `f`.  Positivity of the Gram gives positive norm
squares, not nonnegative scalar coefficients in a power expansion.

Even a conditional expectation need not be orbit-convex.  On a three-point
cyclic system, conditional expectation onto the partition
`{0},{1,2}` is a positive self-adjoint Markov projection, but it does not
commute with the cyclic Koopman shift.  Every convex combination of powers
does commute with that shift, so the projection has no representation
`sum_z a_zU^z`.

Commutation alone is also insufficient in general.  If `S=T times T`, the
coordinate-swap Markov unitary commutes with `S`.  Applied to a nonconstant
function of the first coordinate it produces a function of the second
coordinate, whereas every convex combination of powers of `S` still
depends only on the first coordinate.  Thus the Markov centralizer may be
strictly larger than the convex power closure.

The actual R519 origin is stronger than an arbitrary Markov operator, but
the missing upgrade is exactly a rank-one-style weak-closure/column theorem.
Calling each finite entry a product of powers of one `T` does not provide a
common scalar convex decomposition after conditional-source projection and
the moving address sum.

---

## 5. Exact orthogonality and moving-vector firewalls

### 5.1 Release failure with literal same-`T` powers

The R-755 Bernoulli edge family uses fixed pair payload
`xi(x,y)=xy` at word times of one shift.  Its complete coloured edge
characters satisfy

```text
<H_(bold a),H_(bold b)>=1_(bold a=bold b).           (5.1)
```

Consequently every diagonal release has `lambda_k=M`, but every pair split
has

```text
A_j=C_j=M^t,       kappa_j=1.                       (5.2)
```

For each fixed tail, distinct split-edge vectors have disjoint Walsh
support and zero correlation.  Thus the `kappa/sqrt(M)` failure occurs in
literal same-`T` syntax with a fixed payload and produces no pair witness.
The positive mark in that finite-stage stress moves with the completed
address table, so it is not the actual inherited JOINT mark.

The matching-parity selector of R-758 gives the complementary firewall.
Only `L asymp sqrt(M)` all-equal matching tuples survive, in mutually
orthogonal source directions.  Then every `lambda_k=1` and every distinct
source pairing is zero.  Its finite entries again have a same-`T`
vertex-edge realization, but the revealed source/label moves with the
address table and is not an actual completed graph compiler.

R-762 supplies one fixed bounded mark and payload in a nested conditional
source model while retaining `lambda=kappa=1`; what it deliberately lacks
is the off-diagonal graph provenance.  These examples leave one possible
positive theorem: exploit the conjunction of the actual inherited mark and
the actual recursive graph chronology.  Neither component separately gives
spraying or release.

### 5.2 Diffuse weights do not control a moving base vector

There is also an exact Blum--Hanson quantifier firewall inside one Bernoulli
shift.  Let `(e_j)_(j in Z)` be its orthonormal coordinate signs,
`Ue_j=e_(j+1)`, and put

```text
f_J=J^(-1/2)sum_(k=1)^J e_(-k),
A_J=J^(-1)sum_(z=1)^J U^z.                          (5.3)
```

The weights of `A_J` have maximal atom `1/J`, but

```text
||A_Jf_J||_2^2
 =[J^2+2sum_(q=1)^(J-1)q^2]/J^3 ->2/3.             (5.4)
```

Every fixed coordinate coefficient tends to zero, so `A_Jf_J` is weakly
null, while the moving reader
`A_Jf_J/||A_Jf_J||` detects order-one response.  The fixed quadratic mark
`m=1` also detects the nonvanishing norm square.  For one fixed base vector
`e_0`, in contrast, `||A_Je_0||_2^2=1/J`, exactly as Proposition 2.1 says.

The actual normalized complete-arm flat changes with depth and address
size.  Therefore even proving scalar diffuse weights would not suffice
until the endpoint is reduced to a fixed finite catalogue with a vanishing
remainder.

---

## 6. Narrow remaining statement

The rank-one analogy isolates four independent clauses that a general proof
would have to establish on the actual selected rows:

1. **common feature:** reduce the moving protected endpoint to one fixed
   finite centred catalogue;
2. **scalar positivity:** represent it by nonnegative scalar weights on
   Koopman shifts, not operator-valued or signed coefficients;
3. **spraying:** prove the maximal shift weight tends to zero; and
4. **fixed response typing:** keep the JOINT mark/reader fixed before the
   active graph limit and control the representation remainder in `L2`.

These clauses are `G_spray-R519`.  Rank-one towers provide their geometric
prototype.  The present general one-`T` compiler provides none of them as a
registered theorem.  Alternatively one may still prove the weaker direct
`G_row-release` lower bound using an origin-specific coherent reader.  The
release ratios alone cannot choose between these routes.

