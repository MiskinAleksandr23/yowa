# R-351: ultrapower cyclic provenance and the standard-copy boundary

## 0. Scope and verdict

This note isolates exactly what remains of the phrase "all coordinates are
powers of one fixed transformation" after passing to an off-diagonal
ultralimit.

Let `T` be mixing and let `U` be a nonprincipal ultrafilter.  In the metric
ultrapower of the probability algebra, every hyperinteger `a` defines an
automorphism `S_a`.  The image of the diagonal copy of the original
probability algebra under `S_a` depends only on

```text
h=a+Z in H=(*Z)/Z.
```

The group `H` is divisible and torsion-free.  Distinct algebras in this
`H`-indexed family are independent by twofold mixing.  Failure of multiple
mixing is precisely failure of joint independence for a finite family of
these algebras.

There are two sharp negative conclusions.

1. Divisibility, torsion-freeness, translation covariance, the presence of a
   commuting mixing automorphism on every coordinate algebra, and pairwise
   independence do not imply joint independence.  An explicit stationary
   block-XOR field on `H`, upgraded coordinatewise to Bernoulli systems,
   satisfies all of those properties and has a nonproduct triple.
2. Every finite marginal of every stationary process on a finitely generated
   subgroup of `H` is approximable by observations at powers of one cyclic
   transformation.  More strongly, the approximation can be made inside any
   fixed aperiodic probability-preserving transformation by allowing the
   finite observable to depend on the approximation stage.  The proof uses a
   mixed-radix Følner box, concatenation of sampled boxes, and a Rokhlin tower.

Thus no finite identity involving only cyclic powers, commutation, pairwise
independence, and finitely many graph clusters can distinguish a genuine
off-diagonal limit.  The residual tag is infinitary: the observable (or
finite partition) is fixed while the integer shapes escape through
infinitely many stages.  Replacing it by stage-dependent observables erases
the problem.

This is not a proof of multiple mixing.  It is a quantified restriction on
what a continuation must use.

---

## 1. Probability-algebra ultrapower

Let `A` be the complete probability algebra of `(X,B,mu)`, with metric

```text
d(E,F)=mu(E symmetric_difference F).
```

Its metric ultrapower `A^U` consists of classes `[E_m]`, with

```text
d_U([E_m],[F_m])=lim_U mu(E_m symmetric_difference F_m).
```

Write

```text
iota(E)=[E,E,...]
```

for the diagonal embedding.  If `a=[a_m]` is a hyperinteger, define

```text
S_a[E_m]=[T^(a_m)E_m].                              (1.1)
```

This is a well-defined probability-algebra automorphism, and

```text
S_(a+b)=S_a S_b,             S_0=Id.                (1.2)
```

Let

```text
A_a=S_a iota(A).                                    (1.3)
```

If `k in Z`, then

```text
A_(a+k)=S_a iota(T^k A)=A_a.                        (1.4)
```

Thus the algebra depends only on the coset

```text
h=a+Z in H=(*Z)/Z;
```

we denote it by `A_h`.

### Proposition 1.1 (the quotient index group)

`H` is a torsion-free divisible abelian group.

#### Proof

Fix a positive integer `q` and `a=[a_m]`.  For every `m`, write

```text
a_m=q b_m+r_m,             r_m in {0,...,q-1}.
```

The ultrafilter chooses one residue `r` for which `{m:r_m=r}` belongs to
`U`.  Modifying representatives off that set gives

```text
a=q b+r,
```

and hence `a+Z=q(b+Z)`.  Therefore multiplication by `q` on `H` is
surjective.

If `q(a+Z)=0`, then `q a=k` for some standard integer `k`.  On a
`U`-large set, `q a_m=k`, so `a_m` is constant there.  Hence `a` is a
standard integer and `a+Z=0`.  Thus `H` has no torsion.  QED.

Call `a-b` infinite if, for every standard `K`,

```text
{m:|a_m-b_m|>K} belongs to U.                       (1.5)
```

For hyperintegers this is equivalent to `a-b` not being represented by a
bounded integer sequence, and every bounded integer sequence is constant
on a `U`-large set.  Consequently

```text
a+Z != b+Z  iff  a-b is infinite.                   (1.6)
```

### Proposition 1.2 (pairwise independence of distinct standard copies)

If `h!=g` in `H`, the probability algebras `A_h` and `A_g` are independent
inside `A^U`.

#### Proof

Take `E,F in A` and representatives `a,b` of `h,g`.  By invariance,

```text
mu_U(S_a iota(E) intersection S_b iota(F))
 =lim_U mu(E intersection T^(b_m-a_m)F).             (1.7)
```

The difference escapes every bounded interval by (1.6).  Twofold mixing
makes (1.7) equal to `mu(E)mu(F)`.  A monotone-class argument, or directly
the fact that every element of `A_h` and `A_g` has the displayed form,
gives independence of the two complete algebras.  QED.

### Proposition 1.3 (the exact ultralimit formulation)

Let `n_i(m)` be integer sequences such that every pairwise difference
escapes to infinity.  Put `h_i=[n_i(m)]+Z`.  Then the `h_i` are distinct,
and for fixed measurable sets `E_i`,

```text
lim_U mu(intersection_i T^(-n_i(m))E_i)
 =mu_U(intersection_i S_(-[n_i]) iota(E_i)).         (1.8)
```

Thus mixing of order `r` is equivalent to joint independence of every
`r` distinct standard-copy algebras arising this way, for every
ultrafilter and every choice of hyperintegers.  Twofold mixing gives only
their pairwise independence.

The adjective `standard-copy` in this statement is essential: arbitrary
elements `[E_m]` of the ultrapower are moving observables and are not
controlled by ordinary mixing.

---

## 2. An abstract stress with the entire commuting mixing system retained

We first construct a stationary pairwise-independent, non-three-independent
process on `Z`.

Choose a random phase `R`, uniform on `{0,1,2}`.  Conditional on `R`, split
`Z` into consecutive blocks

```text
{R+3k,R+3k+1,R+3k+2},       k in Z.                 (2.1)
```

For every block choose independent fair bits `U_k,V_k`, independently over
`k`, and put the three block coordinates equal to

```text
(U_k,V_k,U_k xor V_k).                              (2.2)
```

Denote the resulting process by `(Y_j)_(j in Z)`.

### Lemma 2.1

The law of `Y` is shift invariant; every two distinct coordinates are
independent fair bits; and `(Y_0,Y_1,Y_2)` is not product.

#### Proof

Translation by one cycles the phase and relabels the iid block variables,
so the law is invariant.  Conditional on the phase, two coordinates either
belong to different independent blocks or are two coordinates of (2.2).
Every pair in (2.2) is independent and fair, and this pair law does not
depend on the phase.  Hence the unconditional pair law is product.

With probability `1/3`, the sites `0,1,2` form one block, and then their XOR
is zero.  In the other two phases they do not form one complete block.  In
particular

```text
P(Y_0 xor Y_1 xor Y_2=0)=1/3+2/3*1/2=2/3,
```

whereas the product value is `1/2`.  QED.

Fix a nonzero `a in H`.  On each coset of the cyclic subgroup `Za`, take an
independent copy of the process in Lemma 2.1, with the integer coordinate
`j` identified with translation by `j a`.  The product law on

```text
(Y_h)_(h in H)                                      (2.3)
```

is well defined on cylinder sets.  Translation by an element of `H`
permutes the cosets and shifts the process within a coset, so (2.3) is
`H`-stationary.  Every two distinct coordinates are independent, while the
triple at `0,a,2a` is nonproduct.

To retain complete coordinate probability algebras and a commuting mixing
automorphism, take iid copies of (2.3), indexed by `k in Z`, and set

```text
X_h=(Y_(h,k))_(k in Z).                              (2.4)
```

Let `R` shift the `k` coordinate.  Then:

```text
* each sigma(X_h) with R is a fair Bernoulli Z-system;
* sigma(X_h) and sigma(X_g) are independent for h!=g;
* the H-translation action commutes with R;
* sigma(X_0), sigma(X_a), sigma(X_(2a)) are not jointly independent.
```

Therefore the full abstract structure supplied by Propositions 1.1 and 1.2,
even with a mixing automorphism on every coordinate algebra, does not force
the conclusion.  What is absent is representation of the `H` translations
as internal powers on the diagonal copy of one fixed standard system.

---

## 3. Finite stationary patterns are locally cyclic

The next theorem shows that the internal-power tag has no finite algebraic
axiomatization of the kind used by a fixed graph diagram.

### Theorem 3.1 (mixed-radix cyclic approximation)

Let `Gamma=Z^d`, let `nu` be a shift-invariant probability measure on
`K^Gamma` for a finite alphabet `K`, and let `F` be a finite subset of
`Gamma`.  Given `epsilon>0`, there are integers

```text
q(g),       g in F,
```

a positive integer `N`, and a word `w in K^(Z/NZ)` such that, for a uniform
`J in Z/NZ`,

```text
d_TV(Law_nu((Y_g)_(g in F)),
     Law((w_(J+q(g)))_(g in F))) < epsilon.          (3.1)
```

The same assertion holds simultaneously for any prescribed finite list of
finite patterns.

#### Proof

Enlarge `F` to include every site in the finite list and translate it so
that all coordinates lie in `[-L_0,L_0]^d`.  Choose an integer base `B`
much larger than `L_0/epsilon`, and use the mixed-radix map

```text
phi(x_1,...,x_d)=sum_(j=1)^d x_j B^(j-1).           (3.2)
```

on the digit box `Q={0,...,B-1}^d`.  Set

```text
q(g)=sum_j g_j B^(j-1).                             (3.3)
```

Except when a digit of `x in Q` lies within `L_0` of a boundary, addition
of every `q(g)` agrees with `phi(x+g)`.  The exceptional proportion is at
most `2d L_0/B`.

Take `M` independent samples from the `Q+[-L_0,L_0]^d` marginal of `nu`.
Encode the restriction of the `s`-th sample to `Q` as a word of length
`B^d` using (3.2), and concatenate the `M` words.  For origins whose finite
translated pattern stays inside one digit box, the observed pattern is the
corresponding translate in that sample.  Shift invariance of `nu` makes its
expectation exactly the target cylinder probability.  Since only finitely
many cylinder atoms are being tested, the law of large numbers permits a
deterministic choice of the `M` samples for which every empirical frequency
is within `epsilon/3` of its expectation.  Choosing `B` and then `M` large
also makes digit-boundary and concatenation-boundary frequencies smaller
than `epsilon/3`.  Make the concatenated word cyclic.  Summing the finitely
many atom errors yields (3.1), after tightening the intermediate error by
the number of atoms.  The same construction treats a finite list.  QED.

Every finitely generated subgroup of the torsion-free group `H` is free
abelian.  Hence Theorem 3.1 applies to the restriction of any `H`-stationary
finite-alphabet process to every finite set of indices.

### Corollary 3.2 (finite cyclic provenance is not distinguishing)

Every finite marginal of the stress in Section 2 is a weak limit of laws
of the form

```text
Law(P, P o C^(q_1), ..., P o C^(q_s)),               (3.4)
```

where `C` is one finite cyclic permutation and `P` is one observable on
that finite cyclic probability space.  Pairwise product marginals and the
nonproduct triple can be approximated simultaneously.

Thus any proposed contradiction involving finitely many law identities
which is stable under weak approximation cannot follow merely from the
fact that all maps in that finite diagram are powers of one map.

---

## 4. Realization inside any fixed aperiodic transformation with a moving
## observable

### Theorem 4.1 (Rokhlin-tower realization)

Let `T` be an aperiodic probability-preserving automorphism, let `w` and
the offsets `q_1,...,q_s` be as in Theorem 3.1, and let `delta>0`.  There is
a finite observable `P_delta:X->K` such that

```text
d_TV(Law(P_delta o T^(q_i):0<=i<=s),
     Law(w_(J+q_i):0<=i<=s)) < delta,                (4.1)
```

where `q_0=0` and `J` is uniform on the cyclic word, after replacing the
word by sufficiently many identical concatenated copies if necessary.

#### Proof

Repeat `w` many times to obtain a long word `w'` of length `L` while
keeping all cyclic pattern frequencies unchanged up to the proportion of
copy boundaries.  Choose `L` so large that

```text
max_i |q_i|/L < delta/(10(s+1)).                     (4.2)
```

By the Rokhlin lemma, choose a tower

```text
B,TB,...,T^(L-1)B
```

whose union has measure greater than `1-delta/10`.  Label the level
`T^jB` by `w'_j` and define `P_delta` arbitrarily off the tower.  For a
point in a level whose translates by all `q_i` stay inside the tower, the
observed tuple is the corresponding word tuple.  The total measure of
levels lost at the top and bottom is at most

```text
(2 sum_i |q_i|)/L,
```

and the tower complement costs less than `delta/10`.  The discrepancy
between linear and cyclic word statistics has the same boundary bound.
Choosing the preliminary tolerances smaller than `delta` proves (4.1).
QED.

### Corollary 4.2 (the fixed-observable tag is indispensable)

Let `T` be mixing and nontrivial.  For every finite piece of the
pairwise-independent nonproduct `H`-field of Section 2 and every
`delta>0`, there are integer powers of this one fixed `T` and a
stage-dependent finite observable whose joint law is within `delta` of
that piece.

Therefore no finite graph, tower, joining, operator, positivity, or
commutation calculation can close the multiple-mixing implication if it
remains valid for stage-dependent observables.  A valid argument must use
quantitatively the order of quantifiers

```text
first fix P (or fixed measurable sets),
then let all pairwise time gaps tend to infinity.   (4.3)
```

Theorem 4.1 reverses that order and is exactly why it can realize the
stress.

---

## 5. The surviving target

In the ultrapower language, the missing assertion is not

```text
pairwise-independent H-translates are jointly independent,
```

which Section 2 disproves abstractly.  Nor is it a finite cyclic-origin
identity, which Sections 3 and 4 disprove as a distinguishing principle.
It is the following standard-copy statement:

```text
For a mixing standard automorphism T, the H-orbit of the diagonal
probability algebra inside its metric ultrapower is an independent
family.                                                     (5.1)
```

Statement (5.1) is equivalent to mixing of all orders, so it is not an
imported lemma.  A continuation must find a strictly weaker consequence of
standard-copy coherence across infinitely many scales and then show that
this consequence excludes a proper full-product off-diagonal joining.

One concrete place to search is an energy-increment statement with all
quantifiers exposed.  If a single fixed finite partition has a defect at
infinitely many shapes, one would need to produce either

```text
(a) a fixed finite family of tests whose conditional-information energy
    increases by a uniform amount at infinitely many stages, or
(b) a tail circuit whose complexity is chosen before the mixing threshold.
```

Allowing the test family or circuit to be selected after the new shape is
seen returns to the moving-observable models of Theorem 4.1 and is invalid.

## 6. Quantifier audit

* Negative times are harmless: hyperintegers and tower offsets are signed.
* Distinct cosets in `H` mean escape of the full absolute pairwise
  difference, not merely that each representative tends to `+infinity`.
* Proposition 1.3 uses ordinary fixed measurable sets; moving elements of
  the ultrapower are explicitly separated from the diagonal copy.
* Theorems 3.1 and 4.1 are finite-approximation stress tests only.  They are
  never substituted for an ordinary correlation limit.
* No counterexample to the original conjecture is claimed.  The observable
  in Theorem 4.1 changes with the stage, precisely the forbidden quantifier
  reversal.

