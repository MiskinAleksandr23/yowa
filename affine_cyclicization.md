# R-110: affine cyclicization of the tensor-code action

## 0. Scope and verdict

Fix an integer `r>=3`.  R-104 constructed a stationary field for

```text
Gamma=direct_sum_J C_r
```

whose restriction to every distinguished `r`-point coordinate line has a
nonzero soft parity coefficient, and whose `Gamma`-action is mixing through
order `r-1`.  A natural cyclicization attempt is to choose

```text
A(g)=R g+b                                                   (0.1)
```

on `Gamma`, where `R` permutes the coordinate cyclic subgroups, and then
restrict the field to the single coordinate-permutation automorphism

```text
(S_A x)_g=x_(A g).                                           (0.2)
```

There is a complete no-go theorem for this attempt.

1. A Haar-preserving affine automorphism of a compact abelian group is
   mixing exactly when its dual linear part has no nonzero periodic
   character.
2. If the dual group has bounded exponent, this condition already implies
   mixing of every finite order.  The proof is an elementary sparse Laurent
   polynomial argument; no entropy, rank, or rate of mixing is used.
3. A full-column-rank memoryless observation channel preserves and reflects
   every finite mixing order for coordinate-permutation systems.  Thus the
   full-support noise used to soften the tensor parity code cannot conceal a
   failure of mixing and cannot create a higher-order failure over a mixing
   affine compact base.
4. More geometrically, if `R` is monomial on the distinguished axes and an
   orbit of (0.1) has no finite period, two points of that orbit whose time
   gap is at least two never lie on one distinguished coordinate line.
   Hence the original bad `r`-line cannot occur at pairwise-separated powers
   of `A`.

An explicit affine restriction is nevertheless mixing: on bilateral axes,
take `R e_j=e_(j+1)` and `b=e_0`.  Its compact tensor-code system is mixing,
hence mixing of all orders, and the full-support noisy field is also mixing
of all orders.  Its orbit is made of growing interval vectors
`e_0+...+e_(n-1)`, rather than coordinate lines.  Thus cyclicization succeeds
as a `Z`-action only by losing the top defect.

The missing hypothesis for applying this no-go theorem to an arbitrary
off-diagonal limit is exact: one would have to prove that its top channel is
carried by a nontrivial compact abelian factor of bounded exponent (or by a
full-column-rank finite observation of such a factor).  Proper-product
marginals and the recursive grids do not provide that factor.

All time exponents below are arbitrary integers.  No ordering or positivity
of a separated tuple is assumed.

---

## 1. Fourier ledger for a compact affine automorphism

Let `K` be a compact metrizable abelian group, let `m_K` be Haar measure,
let `R` be a continuous group automorphism, and let

```text
A x=R x+b.                                                 (1.1)
```

Write the discrete dual group additively as `M=K^`.  Define `L:M->M` by

```text
chi_m(Rx)=chi_(Lm)(x).                                     (1.2)
```

For every `n in Z`, put `b_n=A^n0`.  Then

```text
b_0=0,
b_n=sum_(k=0)^(n-1) R^k b                    (n>0),
b_(-n)=-sum_(k=1)^n R^(-k)b                  (n>0),       (1.3)
b_(n+d)=b_n+R^n b_d.                                      (1.4)
```

Consequently

```text
chi_m(A^n x)=chi_m(b_n) chi_(L^n m)(x).                   (1.5)
```

### Proposition 1.1 (exact affine mixing criterion)

The following are equivalent.

1. `A` is twofold mixing on `(K,m_K)`.
2. For every `m!=0` and every integer `d!=0`, `L^d m!=m`.
3. Every nonzero `L`-orbit in `M` is infinite.

The translation `b` changes only phases in correlations and does not change
the criterion.

#### Proof

If `L^d m=m` for `m!=0`, then for every integer `k`,

```text
| int chi_m(A^(kd)x) conjugate(chi_m(x)) dm_K(x) |=1.      (1.6)
```

The mean of `chi_m` is zero, so mixing fails.

Conversely, for fixed nonzero `m,l`, character orthogonality and (1.5) give

```text
int chi_m(x) chi_l(A^n x) dm_K(x)
 =chi_l(b_n) 1_{m+L^n l=0}.                              (1.7)
```

If the indicator in (1.7) were nonzero for two distinct integers `n,n'`,
then `L^(n-n')l=l`.  Under condition 2 this cannot happen.  Thus every
two-character correlation is zero for all but at most one `n`.  Finite
linear combinations of characters are dense in `L^2(K)`, which extends the
conclusion to all bounded measurable functions.  Conditions 2 and 3 are
equivalent because `L` is invertible.  QED.

### 1.1 Invariant affine cosets and homogenization

The criterion does not assume that the affine map has a fixed point.  More
generally, let `H` be a closed subgroup of a compact abelian group and let
`C=x_0+H` carry its translated Haar probability.  The affine map (1.1)
preserves `C` exactly when

```text
R H=H,       R x_0+b-x_0 in H.                          (1.7a)
```

Translation by `-x_0` conjugates the system on `C` to

```text
y |-> (R|H)y+c,       c=R x_0+b-x_0 in H.               (1.7b)
```

Proposition 1.1 applies verbatim with dual `H^`.  Thus an invariant affine
coset introduces no unrecorded ergodicity assumption.  If instead an affine
map cyclically permutes finitely many distinct cosets and one averages their
Haar measures, the coset label is a nontrivial finite periodic factor, so
the averaged system is not mixing.

There is a related homogenization trap.  When the groups permit it, one can
represent `x|->Rx+b` by a linear triangular map on a larger group with an
extra coordinate fixed at `1`.  The full Haar system of the larger group
has a fixed character coming from that extra coordinate and is not mixing.
The intended affine system lives on the invariant slice where the extra
coordinate equals `1`, not on full Haar measure.  Formula (1.5) proves the
criterion directly on that slice and never imports mixing from the false
homogenized ambient system.

For later use, (1.5) gives the complete higher-character formula

```text
int product_(i=1)^s chi_(m_i)(A^(n_i)x) dm_K(x)
 =product_i chi_(m_i)(b_(n_i))
    1_{sum_i L^(n_i)m_i=0}.                              (1.8)
```

Thus affine cocycle sums can alter a phase, but they cannot remove or create
the dual linear relation which supports a higher correlation.

---

## 2. The bounded-exponent sparse-relation theorem

The relevant tensor-code compact group has exponent two.  It is useful to
record the result for every bounded exponent.

### Lemma 2.1 (separated Laurent translates)

Let `M` be a discrete abelian group of finite exponent `Q`, let `L` be an
automorphism, and suppose

```text
L^d m=m, d!=0  implies  m=0.                             (2.1)
```

For every finite tuple `m_1,...,m_s in M`, not all zero, there is a finite
constant `D=D(m_1,...,m_s)` such that

```text
min_(i!=j)|n_i-n_j|>D
  implies sum_(i=1)^s L^(n_i)m_i !=0                     (2.2)
```

for all integer tuples `(n_1,...,n_s)`.

#### Proof

Decompose the bounded torsion group into its primary components.  Choose a
prime `p|Q` for which the `p`-primary projection of at least one `m_i` is
nonzero.  If the largest order of these projected elements is `p^a`, apply
the primary projection and then multiply the alleged relation by
`p^(a-1)`.  We obtain vectors

```text
v_i in M[p],       not all zero,                         (2.3)
```

and any relation in (2.2) would imply

```text
sum_i L^(n_i)v_i=0.                                     (2.4)
```

Concretely, the primary projection is multiplication by an integer which is
`1` modulo the `p`-part of `Q` and `0` modulo every other prime-power part;
it exists by the Chinese remainder theorem and commutes with `L`.  An
element of maximal order `p^a` remains nonzero after multiplication by
`p^(a-1)`, so the qualification “not all zero” in (2.3) is justified.

Regard the `F_p`-vector space `M[p]` as a module over the Laurent PID

```text
R_p=F_p[u,u^(-1)],       u v=L v.                       (2.5)
```

This module is torsion-free.  Indeed, after multiplication by a Laurent
monomial, every nonzero `f in R_p` has nonzero constant term.  Such an `f`
divides `u^N-1` for some `N`: each nonzero root of each irreducible factor
has finite multiplicative order in a finite field, and replacing `N` by
`Np^k` supplies every required repeated factor.  Hence

```text
f(L)v=0  implies  (L^N-I)v=0  implies  v=0               (2.6)
```

by (2.1).

Let `N_0` be the `R_p`-submodule generated by the finitely many `v_i`.
It is finitely generated and torsion-free over a PID, so it is free.  In a
fixed free basis write

```text
v_i=sum_j f_(ij)(u)e_j,       f_(ij) in R_p.             (2.7)
```

Let `S_i` be the finite union of the Laurent supports of the `f_(ij)`.
Choose `D` so large that the finite sets `n_i+S_i` and `n_j+S_j` are
disjoint whenever `|n_i-n_j|>D`.  In each free coordinate, (2.4) becomes

```text
sum_i u^(n_i) f_(ij)(u)=0.                               (2.8)
```

The nonzero summands in (2.8) have disjoint Laurent supports, so they cannot
cancel.  At least one summand is nonzero.  This contradicts (2.4) and proves
the lemma.  QED.

Only `N_0`, the module generated by the fixed finite character tuple, is
asserted to be finitely generated.  The full dual `M`, and even `M[p]`, may
be infinitely generated and non-Noetherian as a module.  The finite-exponent
hypothesis is used exactly twice: first to pass a nonzero fixed relation to
one nonzero `p`-torsion relation, and then to work over the Laurent PID over
the finite field `F_p`.  No global finite generation of the algebraic
system is present or needed.

The dependence of `D` on the fixed characters is harmless: the definition
of multiple mixing first fixes the measurable sets or observables and then
lets the time tuple separate.

### Theorem 2.2 (bounded-exponent affine systems mix at all orders)

Let `K` be a compact metrizable abelian group whose dual has finite
exponent.  If the Haar-preserving affine automorphism `A x=R x+b` is
twofold mixing, then it is mixing of order `s` for every finite `s>=2`, for
arbitrary integer tuples with all pairwise differences tending to infinity.

#### Proof

By Proposition 1.1, the dual `L` satisfies (2.1).  Fix characters
`m_1,...,m_s`.  If they are all zero, both sides of the desired correlation
identity are one.  Otherwise, Lemma 2.1 and (1.8) show that the joint
character integral is **exactly zero** as soon as the pairwise gaps exceed
the character-dependent constant `D`.  Its product prediction is also zero.

Finite character polynomials now give the result for bounded observables.
For completeness, if `f_i` is bounded and `P_i` is a character polynomial,
a telescoping replacement gives a bound of the form

```text
|int product_i f_i(A^(n_i)x)-int product_i P_i(A^(n_i)x)|
 <=sum_i ||f_i-P_i||_2
       product_(j<i)||P_j||_infinity
       product_(j>i)||f_j||_infinity.                  (2.9)
```

The right side is independent of all `n_i`.  Choose the finitely many
approximations successively so that it is arbitrarily small.  The same
argument controls the product of the means.  Applying this to indicator
functions proves the measurable-set formulation.  Negative times cause no
change because `R_p` is a Laurent, rather than an ordinary polynomial,
ring.  QED.

### 2.1 Why bounded-weight multiples are not enough

One must not replace Lemma 2.1 by the false assertion that every nonzero
cocycle sum has growing support.  On an infinite shift orbit over `F_p`,

```text
(1+u+...+u^(p^k-1))(1-u)=1-u^(p^k),                    (2.10)
```

so gaps can grow while the Hamming weight remains two.  This is the exact
telescoping/Frobenius phenomenon suggested by affine cyclicization.

What saves Theorem 2.2 is not support growth.  It is that an actual fixed
higher correlation would give a zero relation among separated translates
of fixed elements.  In a mixing bounded-exponent dual module there is no
polynomial torsion at all.  Conversely, if `f(u)v=0` were used to turn a
bounded-weight multiple into a fixed constraint, then `f|(u^N-1)` for some
`N`, and `v` would be periodic.  Thus the proposed constraint would already
destroy twofold mixing.

---

## 3. Full-column-rank observation noise

Here is the precise sense in which the soft, full-support channel cannot
hide the preceding obstruction.

Let `I` be countable, let `P:I->I` be a permutation, and let a stationary
hidden field `H=(H_i)_(i in I)` take values in a finite alphabet `E`.  Let
`Q(y|x)` be a channel from `E` to a finite alphabet `F`.  Conditional on
`H`, independently at every site, sample

```text
P(Y_i=y|H)=Q(y|H_i).                                    (3.1)
```

Assume that the field law is invariant under `P` and that the channel is
equivariant (the same `Q` at every site).

### Proposition 3.1 (preservation and reflection)

Suppose every `P`-orbit in `I` is infinite and the matrix

```text
(Q(y|x))_(y in F,x in E)                                (3.2)
```

has full column rank.  Then, for every finite `s>=2`, the hidden
coordinate-permutation system is mixing of order `s` if and only if the
observed system is mixing of order `s`.

#### Proof

For preservation, realize the channel using an iid auxiliary field of
uniform random variables.  A permutation Bernoulli field whose site orbits
are all infinite is mixing of all orders: translated finite coordinate
sets are disjoint once the time gaps exceed a finite set of orbit offsets.
The product of an order-`s` mixing system with this Bernoulli system is
order-`s` mixing, and the observed field is a factor.

For reflection, full column rank says that the conditional-expectation map

```text
Q^*: C^F -> C^E,
(Q^*h)(x)=sum_y Q(y|x)h(y)                              (3.3)
```

is onto.  Its tensor power is onto on every finite site set.  Hence every
hidden cylinder function `f_i` supported on a finite `D_i subset I` has an
output cylinder lift `h_i` on the same set satisfying

```text
E(h_i(Y_(D_i))|H)=f_i(H_(D_i)).                         (3.4)
```

For a pairwise-separated tuple `(n_1,...,n_s)`, the sets
`P^(n_i)D_i` are pairwise disjoint for all sufficiently large tuples.  On
those tuples, conditional channel independence and (3.4) give the exact
identity

```text
E product_i h_i(P^(n_i)Y)
 =E product_i f_i(P^(n_i)H).                            (3.5)
```

The one-function means also agree.  Therefore order-`s` mixing of the
observed field implies it for hidden cylinder functions, and cylinder
approximation completes the proof.  QED.

If a site has a finite `P`-orbit and its observed one-site law is
nondegenerate, the observed system is not even twofold mixing: along a
multiple of the period the same random variable recurs.  Thus the
infinite-orbit hypothesis is automatic when the observed tensor-code field
is assumed mixing.

For the binary multiplicative noise used in R-104,

```text
Y=B H,       E B=theta,       0<|theta|<1,              (3.6)
```

the channel matrix is strictly positive and has determinant proportional to
`theta`.  It is full column rank exactly when `theta!=0`.  At `theta=0` the
top defect is erased completely, so that exceptional channel is irrelevant
to a nonzero soft coefficient.

---

## 4. Application to the tensor parity field

Let `J` be countable and let

```text
Gamma=direct_sum_(j in J) C_r
```

with distinguished generators `e_j`.  Over `F_2`, put

```text
V=F_2^(C_r),
W={w in V: sum_(a in C_r) w(a)=0}.                      (4.1)
```

For each finite set of axes `D subset J`, the homogeneous tensor code is

```text
K_D=W^(tensor D) subset F_2^((C_r)^D).                  (4.2)
```

Restriction to the slice with a newly added coordinate equal to zero sends
Haar measure on `K_(D union {j})` onto Haar measure on `K_D`.  The resulting
projective field is Haar measure on the compact exponent-two group

```text
K={h in F_2^Gamma:
       sum_(a in C_r)h(g+a e_j)=0 for every g,j}.        (4.3)
```

To see that no hidden infinite-axis constraint shrinks a finite marginal,
choose `w in W` with `w(0)=1`.  Every `h_D in K_D` extends to (4.3) by

```text
h(g)=h_D(g_D) product_(j notin D) w(g_j),                (4.3a)
```

where the product is finite because `g` has finite support.  Line summation
in an old axis uses `h_D in K_D`, and in a new axis uses
`sum_a w(a)=0`.  Thus the restriction homomorphism `K->K_D` is onto, and
Haar pushes forward to Haar.  Its finite-axis marginal on `(C_r)^D` is
exactly Haar on (4.2).  In sign notation every distinguished coordinate
line has parity `+1`, while every proper subset of a line is iid fair.

Let `R` be a monomial automorphism of `Gamma`, meaning

```text
R e_j=u_j e_(sigma(j)),      u_j in (Z/rZ)^*,           (4.4)
```

and let `A(g)=Rg+b`.  It permutes the family of distinguished coordinate
lines, so (0.2) is a continuous Haar-preserving group automorphism of `K`.

### Corollary 4.1 (compact affine cyclicization no-go)

If `S_A` on `(K,Haar)` is twofold mixing, it is mixing of all orders.

If, independently, `B_g` are iid signs of nonzero mean `theta` with
`|theta|<1`, and

```text
X_g=B_g(-1)^(H_g),                                     (4.5)
```

then the `Z`-system generated by `(X_g)` under `S_A` is twofold mixing if
and only if the Haar code system is twofold mixing; in that case both are
mixing of all orders.

#### Proof

The dual of `K` has exponent two, so the first assertion is Theorem 2.2.
Every cell of the Haar code is nondegenerate.  Hence mixing forces every
site orbit of `A` to be infinite.  The channel (4.5) has full column rank,
and Proposition 3.1 applies at every order.  QED.

For `theta>0`, every coordinate `r`-line in the full `Gamma` field still has
the canonical soft parity law with coefficient

```text
rho=theta^r !=0.                                       (4.6)
```

Indeed, for a nonempty subset `D` of one line,

```text
E product_(a in D) X_a
 =theta^|D| E product_(a in D)(-1)^(H_a),               (4.6a)
```

and Haar measure on `W` makes the last expectation zero for every proper
`D` and one for the full line.  Thus the statement concerns the entire
noisy-parity line law, not only one accidentally nonzero moment.

Thus Corollary 4.1 does not erase the `Gamma`-action counterexample.  It
says that no pairwise-separated family of powers of one mixing affine
restriction can keep (4.6) as a fixed top correlation.

The use of `theta>0` only avoids notation.  A prescribed negative line
parity is Haar measure on an affine coset of the homogeneous code.  If
`S_A` preserves that coset, Section 1.1 translates it to an affine map of
`K`, to which Theorem 2.2 applies.  If `S_A` merely cycles finitely many
distinct parity cosets, their label is a finite periodic factor and
twofold mixing already fails.  Thus signed affine completion supplies no
homogenization loophole.

### 4.1 The orbit-line obstruction

There is also a direct geometric reason that the original bad lines cannot
be sampled by one affine orbit.

### Lemma 4.2 (a remote affine chord is not one axis)

Let `A(g)=Rg+b` on `Gamma`, with `R` monomial as in (4.4).  Fix `g in
Gamma`.  If for some `d>=2`

```text
A^d g-g=a e_j,          a e_j!=0,                      (4.7)
```

then the `A`-orbit of `g` is finite.

Consequently, if the orbit of `g` is infinite, no two points `A^n g` and
`A^m g` with `|n-m|>=2` lie on one distinguished coordinate line.

#### Proof

Put

```text
c=A g-g=Rg+b-g.
```

The affine cocycle telescopes to

```text
A^d g-g=(I+R+...+R^(d-1))c.                            (4.8)
```

Decompose `c` over the cycles of the axis permutation `sigma`.  On an
infinite cycle, rescale the generators by units so that `R` becomes the
bilateral shift.  The component of (4.8) is then multiplication of a finite
Laurent polynomial by

```text
1+u+...+u^(d-1).                                       (4.9)
```

Over `Z/rZ`, the lowest and highest nonzero coefficients of this product
are respectively the lowest and highest coefficients of `c`; they cannot
cancel because they occur uniquely.  Hence (4.9) is zero only when that
component of `c` is zero, and for `d>=2` it cannot be one nonzero monomial.

It follows from (4.7) that `j` belongs to a finite `R`-cycle and that all
components of `c` on infinite cycles vanish.  Since `c` has finite support,
it lies in a finite `R`-invariant subgroup `E`.  Formula (4.8), for every
iterate, shows that `A^n g` lies in the finite invariant coset `g+E`.
Because `A` is bijective, the orbit is periodic.  The final assertion
follows after applying `A^(-min(n,m))` and, if necessary, exchanging the two
times.  QED.

In particular, an `r`-tuple of orbit points which forms

```text
h, h+e_j, ..., h+(r-1)e_j                               (4.10)
```

cannot have pairwise-separated time parameters in a mixing cyclic
restriction.  Lemma 4.2 treats the single-cell witness.  Corollary 4.1 is
stronger: it also rules out every fixed finite-cylinder character or
full-rank soft observation which might try to combine several bounded
affine chords.

---

## 5. A complete bilateral-shift test

The following example shows exactly what a successful affine cyclicization
does to the tensor defect.  Take `J=Z` and

```text
R e_j=e_(j+1),       b=e_0,       A(g)=Rg+e_0.          (5.1)
```

Then, for `n>0`,

```text
A^n0=e_0+e_1+...+e_(n-1).                              (5.2)
```

The map has no finite site orbit.  Indeed, if `A^d g=g`, then (4.8) on the
single infinite shift cycle and the extreme-coefficient argument force
`Ag-g=0`.  But the coordinate-sum homomorphism `Gamma->C_r` sends
`(R-I)g+e_0` to `1`, so `Ag=g` is impossible.

### Proposition 5.1

The automorphism `S_A` of the Haar tensor code `K` is mixing, and hence is
mixing of all orders.  The noisy field (4.5), for every
`0<|theta|<1`, is also mixing of all orders.

#### Proof

It remains only to verify twofold mixing of the Haar system.  The finite-axis
dual of (4.2) is a tensor power of

```text
E=W^*.
```

Let `phi_a in E` be evaluation at label `a`.  The only relation among the
`phi_a` is `sum_a phi_a=0`, so for `r>=3`

```text
alpha=phi_0,       gamma=phi_1                         (5.3)
```

are linearly independent.  The full dual `M=K^` is the algebraic restricted
tensor product

```text
M=tensor'_(j in Z)(E,alpha),                           (5.4)

```

meaning that all but finitely many tensor factors equal `alpha`.  A point
character at `g` is `tensor_j phi_(g_j)`.

Let `L` be dual to `S_A`.  On point characters,

```text
L^n delta_g=delta_(A^n g).                             (5.5)
```

Take a nonzero `x in M` supported on tensor axes `[-N,N]`.  Expand it as a
finite linear combination of point characters supported in that block.  If
`n>2N+2`, choose an axis `j_n` with

```text
N<j_n<n-N.                                             (5.6)
```

Every point character occurring in `L^n x` has label `1` at `j_n`, by
(5.2), while every point character occurring in `x` has label `0` there.
Thus

```text
x=alpha_(j_n) tensor x',
L^n x=gamma_(j_n) tensor y',       y'!=0.               (5.7)
```

Choose a linear functional on `E` which kills `alpha` and takes value one
on `gamma`, and contract the `j_n` factor.  It kills `x` but not `L^n x`.
Hence `L^n x!=x` for every sufficiently large `n`.

If `L^d x=x` for one `d!=0`, then `L^(k|d|)x=x` for arbitrarily large `k`,
contradicting (5.7).  The dual has no nonzero periodic character, so
Proposition 1.1 gives mixing.  Theorem 2.2 and Corollary 4.1 give the two
all-orders conclusions.  QED.

The test is sharp in the intended sense.  The full `Gamma` field retains
the nonzero line coefficient (4.6), but the affine orbit (5.2) consists of
growing interval vectors.  Lemma 4.2 says that no two remotely separated
members of this orbit even lie on the same distinguished line.  The affine
restriction has not converted the non-`Z` counterexample into a `Z`
counterexample; it has selected configurations on which the defect is never
seen.

---

## 6. Adversarial variants and the exact frontier

### 6.1 A telescoping affine translation

If on one shift cycle

```text
b=(I-R)h,                                               (6.1)
```

then

```text
A^n0=(I-R^n)h.                                         (6.2)
```

This has uniformly bounded support when `h` has finite support, even for
remote `n`; (2.10) is its polynomial form.  But `h` is a fixed point of
`A`, so the coordinate-permutation field is not mixing.  Thus the most
economical bounded-weight cyclicization fails at order two, not at a hidden
higher-order compatibility step.

### 6.2 State-affine translations

One may instead start with a compact group `K` and use an affine state map
`x->Rx+b`.  Formula (1.8) shows that the cocycle phases can make a surviving
correlation oscillate, but its absolute value is still one on the supporting
dual relation.  They therefore cannot turn a periodic-character obstruction
into mixing.  In bounded exponent, absence of that obstruction gives all
orders by Theorem 2.2.

### 6.3 What full-support noise can and cannot do

When `theta!=0`, the binary noise in (4.5) is invertible as a linear channel,
although its samplewise map is not invertible.  It can attenuate a line
coefficient from `1` to `theta^r`, but Proposition 3.1 reconstructs every
fixed hidden cylinder correlation using a bounded output test.  Only the
rank-zero value `theta=0` destroys the hidden top character, and then the
claimed nonzero soft defect is gone as well.

### 6.4 Exact missing hypothesis

The no-go theorem closes the following approach family:

```text
R-104 tensor code
 -> monomial affine permutation of its axes
 -> one Z-generator
 -> any fixed full-column-rank memoryless observation. (6.3)
```

It also closes every proposed compact affine model whose dual has any fixed
finite exponent, whether or not it is presented as a tensor code.

It does **not** prove that an arbitrary top-only off-diagonal limit of a
mixing transformation produces such a compact factor.  To use Theorem 2.2
in the original problem one needs a nonzero factor map or fixed conditional
expectation from the off-diagonal top sector into a bounded-exponent compact
abelian system, and the map must intertwine all the marked powers of the
single original transformation.  The recursive tensor grids have exact
finite parity analogues while every projection of the pure top sector to a
fixed proper coalition may vanish.  No such descent has been established.

Accordingly, the obstruction found here is strictly weaker than the full
multiple-mixing assertion: it excludes an explicit algebraic
cyclicization, but it does not assert that every possible defect is
algebraic, compact, or observable through a full-rank finite channel.

---

## 7. Quantifier audit

* Proposition 1.1 and Theorem 2.2 allow arbitrary positive and negative
  integer times.
* Lemma 2.1 uses only the minimum of all pairwise gaps; it is not restricted
  to arithmetic progressions or ordered tuples.
* Character correlations become exactly zero beyond a fixed threshold
  depending only on the fixed characters, not on the moving tuple.
* The `L^2` approximation estimate (2.9) is uniform in all time parameters.
* Proposition 3.1 uses ordinary deterministic convergence.  No Cesaro,
  density-one, ultrafilter, or subsequential conclusion is substituted.
* Corollary 4.1 works at every finite order, not merely at order three.
* Lemma 4.2 is only the single-cell geometric audit; the all-cylinder and
  soft-channel conclusion rests on the independent dual proof, not on an
  unjustified extension of that lemma.
