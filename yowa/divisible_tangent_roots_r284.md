# R-284 — Divisible hyperpower roots and a rational Ledrappier stress action

## 0. Scope and outcome

Let a separated bad row of one mixing `Z`-automorphism be represented in a
metric ultrapower by hyperintegers `H_0=0,H_1,...,H_s`, where `s=r-1`.
This note tests a genuinely one-generator, cross-scale arithmetic property
which is invisible in any one fixed finite tangent diagram.  For every
standard positive integer `q`, Euclidean division in `*Z` gives

```text
H=q K+r,                    r in {0,...,q-1}.          (0.1)
```

Thus the hyperpower `T^H` has a `q`th root modulo one fixed standard power
`T^r`.  The identities for different denominators are not merely separate
finite facts.  They assemble into one countable abelian group action.

The exact conclusion is as follows.

1. `*Z/Z` is a torsion-free divisible abelian group, hence a `Q`-vector
   space.  If `V` is the finite-dimensional rational span of the classes of
   the bad offsets and `E` is its inverse image in `*Z`, then

   ```text
   0 -> Z -> E -> V -> 0                                  (0.2)
   ```

   acts genuinely on a separable rational enlargement of the tangent
   probability algebra.  A section of (0.2) gives a coherent projective
   `V`-action whose multiplier consists of standard powers of `T`.
2. The extension need not split.  Its failure to split is exactly a
   standard-integer two-cocycle, or equivalently a compatible system of
   profinite residue data.  Nevertheless split extensions occur for fully
   separated rows: the hyperintegers `[(m!)^j]`, `1<=j<=s`, together with
   the standard integers, contain a copy of `Q^s direct_sum Z`.
3. Even the stronger split root structure does **not** force a pure-top
   joining to be product.  For every `s>=2` there is an explicit compact
   algebraic action of

   ```text
   G=Q^s direct_sum Z                                      (0.3)
   ```

   which is mixing as a `G`-action, whose central `Z`-subaction is
   Bernoulli, and for which one fixed fair sign `F` satisfies

   ```text
   product_(i=0)^s F o S^(2^n e_i)=1       for every n>=0, (0.4)
   e_0=0.
   ```

   Every proper collection of the complete central-`Z` process-lines in
   (0.4) is jointly independent.  The full line joining is the iid-in-time
   uniform parity joining, is symmetric under every permutation of its
   roles, and every rational root identity holds literally.

Consequently coherent all-denominator roots, pairwise or proper-face
independence, all parastrophes, mixing in every nonzero rational direction,
and retention of the same observable across all scales still do not force
the top coefficient to vanish.  What the stress action is not claimed to
have is realization as the fixed-observable tangent of one fixed standard
mixing `Z`-automorphism.  The surviving datum is again the common prelimit
one-generator provenance, not the abstract rational tangent action.

---

## 1. The quotient `*Z/Z` is a rational vector space

Fix a nonprincipal ultrafilter `omega` on `N` and write

```text
*Z=Z^N/omega.                                           (1.1)
```

The copy of the standard integers consists of the constant sequences.

### Lemma 1.1 (divisibility and absence of torsion)

The abelian group

```text
A=*Z/Z                                                   (1.2)
```

is torsion-free and divisible.  In particular, it has a unique structure
of a vector space over `Q`.

#### Proof

Let `H=[h_m]` and let `q>=1` be standard.  Write

```text
h_m=q k_m+r_m,              0<=r_m<q.                  (1.3)
```

The finite partition of `N` according to the value of `r_m` has exactly one
cell in `omega`.  Hence there is a standard `r in {0,...,q-1}` such that

```text
H=qK+r                         in *Z                  (1.4)
```

for `K=[k_m]`.  Modulo `Z`, this says `[H]=q[K]`, proving divisibility.

If `q[H]=0` in `A`, then `qH=n` for a standard integer `n`.  Equality in
the ultrapower implies `q h_m=n` on an `omega`-large set.  It follows that
`q` divides `n` and `H=n/q` is standard.  Thus `[H]=0`, proving
torsion-freeness.  A torsion-free divisible abelian group is canonically a
`Q`-vector space.  QED.

For later reference, (1.4) gives on every ultrapower probability algebra

```text
(T^K)^q=T^H T^(-r).                                    (1.5)
```

The residue `r` can depend on `H` and `q`; separate choices of Euclidean
quotients are nevertheless shadows of the single group extension below.

---

## 2. The coherent rational tangent extension

Let `(X,B,mu,T)` be any invertible probability-preserving system.  Its
metric probability-algebra ultrapower will be denoted by `M_omega`.  For a
hyperinteger `H=[h_m]`, define

```text
tau_H([A_m])=[T^(-h_m)A_m].                            (2.1)
```

The sign convention is immaterial.  Measure preservation makes (2.1)
well-defined, and

```text
tau_(H+K)=tau_H tau_K.                                 (2.2)
```

Suppose a normalized separated row gives hyperintegers

```text
H_0=0,H_1,...,H_s in *Z.                              (2.3)
```

Let `bar H_i` denote their classes in `A=*Z/Z`, put

```text
V=span_Q{bar H_1,...,bar H_s},
E={H in *Z:bar H in V}.                               (2.4)
```

Then `V` is a finite-dimensional, hence countable, `Q`-vector space, and
there is an exact sequence

```text
0 -> Z -> E --pi--> V -> 0.                           (2.5)
```

The group `E` is countable because each fiber of `pi` is a coset of `Z`.

### Proposition 2.1 (standard rational tangent enlargement)

Let `A_0` be a countable measure-dense Boolean subalgebra of the original
probability algebra.  The subalgebra of `M_omega` generated by

```text
{tau_H(a):H in E, a in A_0}                            (2.6)
```

is separable and invariant under `E`.  After completion it is the measure
algebra of a standard probability space on which `E` acts by
measure-preserving automorphisms.  This action retains:

* the internal standard action `tau_n=T^n`, `n in Z`;
* every original row coordinate `tau_(H_i)`;
* every ultralimit correlation of fixed original observables at those row
  coordinates;
* all rational hyperpower roots and all identities among them.

#### Proof

Both `E` and `A_0` are countable, so (2.6) generates a separable probability
algebra.  Equation (2.2) shows invariance.  The standard representation
theorem for separable probability algebras gives a standard probability
space realization, modulo null sets.  Constant hyperintegers give the
diagonal copy of the original action.  Since each `H_i` lies in `E`, every
fixed row moment is the corresponding ultrapower moment and is unchanged
on the generated subalgebra.  All remaining assertions follow from the
genuine group law (2.2).  QED.

Choose an arbitrary section `sigma:V->E` with `sigma(0)=0`, and write

```text
D=tau_1,
S_v=tau_(sigma(v)),
c(v,w)=sigma(v)+sigma(w)-sigma(v+w) in Z.              (2.7)
```

Then

```text
S_v S_w=D^(c(v,w)) S_(v+w),                            (2.8)
c(v,w)+c(v+w,z)=c(w,z)+c(v,w+z).                       (2.9)
```

The cocycle is symmetric because `E` is abelian.  For every `q>=1`, put

```text
d_q(v)=q sigma(v/q)-sigma(v) in Z.                     (2.10)
```

One has the exact compatible root identity

```text
S_(v/q)^q=D^(d_q(v))S_v.                               (2.11)
```

Equations (2.8)--(2.11), all their iterates, and all compatibility
relations between different denominators are consequences of one genuine
`E`-action.  Thus there is no illegitimate choice of unrelated roots.

### Remark 2.2 (the extension need not split)

A homomorphic section would require a representative of each rational
direction which is exactly divisible by every standard denominator in
`*Z`.  For a one-dimensional direction represented by `H`, this is possible
after adding a standard integer precisely when the compatible residues of
`H` in `Z/qZ` arise from one ordinary integer.  A general hyperinteger has
a profinite residue not lying in the diagonal copy of `Z`; the cocycle in
(2.7) records this failure.  No splitting is used below, because the
stronger split case already admits a pure-top stress model.

For an explicit nonsplit direction, choose
`alpha in hat Z setminus Z`.  Let `L_m=lcm(1,...,m)` and choose the unique
representative `0<=h_m<L_m` of `alpha mod L_m`.  Then `h_m->infinity` (a
bounded subsequence would force `alpha` to equal one ordinary integer), and
`H=[h_m]` has standard residue `alpha mod q` for every `q`.  No standard
translate of `H` is divisible by every standard `q`, so the inverse image
of `Q[H]` in `*Z` has no homomorphic section.

---

## 3. Split rational directions occur in genuine separated rows

The split case is not an artificial enlargement unavailable to cyclic
rows.

### Proposition 3.1 (a copy of `Q^s direct_sum Z` inside `*Z`)

Put `M_m=m!` and

```text
H_j=[M_m^j] in *Z,                  1<=j<=s.           (3.1)
```

For `a=(a_1,...,a_s) in Q^s` and `n in Z`, define

```text
iota(a,n)=n+sum_(j=1)^s a_j H_j.                       (3.2)
```

Every term in (3.2) has an integer representative for all sufficiently
large `m`.  The map `iota` is an injective group homomorphism

```text
Q^s direct_sum Z -> *Z,                                (3.3)
```

and `iota(0,n)=n`.  Moreover the standard rows

```text
p_0(m)=0,       p_j(m)=(m!)^j                         (3.4)
```

are pairwise separated.

#### Proof

For a fixed finite family of rational coefficients, every denominator
divides `m!` for all sufficiently large `m`, so (3.2) is represented by
integers and addition is exact in the ultrapower.  If (3.2) is zero, the
rational polynomial

```text
n+sum_j a_j t^j                                       (3.5)
```

vanishes at `t=m!` on an `omega`-large, hence infinite, set.  It is the zero
polynomial, so all `a_j` and `n` vanish.  This proves injectivity.  Finally,
`(m!)^j` and every difference `(m!)^j-(m!)^k`, `j!=k`, tend to infinity in
modulus.  QED.

In particular, for these rows all roots can be chosen with zero cocycle:

```text
iota(a/q,0)^q=iota(a,0).                              (3.6)
```

Any rigidity theorem based only on the existence and compatibility of the
roots must therefore handle this strongest split case.

---

## 4. The rational simplex algebraic action

Fix `s>=2` and put

```text
G=Q^s direct_sum Z c.                                  (4.1)
```

Write `e_1,...,e_s` for the standard rational basis.  Over `F_2`, let

```text
R=F_2[G],
f=1+u_1+...+u_s,             u_i=z^(e_i).             (4.2)
```

The compact metrizable abelian group `X_f` is defined by Pontryagin duality
through

```text
X_f^hat=R/(f).                                         (4.3)
```

Equivalently, in additive `{0,1}` coordinates it is the closed subgroup

```text
X_f={x in F_2^G:
     x_g+x_(g+e_1)+...+x_(g+e_s)=0
     for every g in G}.                               (4.4)
```

Let `mu_f` be Haar measure and let `S^h` be the coordinate shift by
`h in G`.  Define the fixed coordinate sign

```text
F(x)=(-1)^(x_0).                                       (4.5)
```

Then `F o S^h(x)=(-1)^(x_h)` with the chosen shift convention.

We next prove, rather than assume, the required mixing and marginal facts.

---

## 5. Two group-ring lemmas

For a positive integer `N`, set

```text
R_N=F_2[u_1^(+-1/N),...,u_s^(+-1/N),w^(+-1)],
w=z^c.                                                 (5.1)
```

Then `R` is the directed union of the `R_N`, ordered by divisibility.

### Lemma 5.1 (faithfully flat contraction)

If `N|M`, then `R_M` is finite free, hence faithfully flat, over `R_N`.
Consequently, for every ideal `I` of `R_N`,

```text
I R intersect R_N=I.                                  (5.2)
```

#### Proof

Representatives of the finite quotient

```text
((1/M)Z^s)/((1/N)Z^s)                                 (5.3)
```

give a monomial basis of `R_M` over `R_N`.  Thus each transition is finite
free.  Extension followed by contraction is the identity for a faithfully
flat extension, and the same remains true in the directed union.  QED.

For a nonzero Laurent polynomial `P`, denote by `Newt(P)` the convex hull
of its exponent support.

### Lemma 5.2 (the simplex polynomial is coprime to every binomial)

Let

```text
f_N=1+U_1^N+...+U_s^N                                (5.4)
```

in a Laurent polynomial ring over a field, where `s>=2`.  For every
nonconstant monomial `Z^a`,

```text
gcd(f_N,Z^a-1)=1.                                     (5.5)
```

#### Proof

For nonzero Laurent polynomials over a field,

```text
Newt(PQ)=Newt(P)+Newt(Q)                               (5.6)
```

as a Minkowski sum.  This follows by taking the initial form in every
linear direction; the product of two nonzero initial forms is nonzero.

Every factor of a binomial has Newton polytope equal to a point or a
segment parallel to the binomial segment.  On the other hand,
`Newt(f_N)` is an `s`-dimensional simplex.  A simplex of dimension at least
two has no nondegenerate segment as a Minkowski summand: a nontrivial
segment summand would create a pair of opposite parallel supporting facets,
whereas the facets of a simplex have no parallel pair.  Hence a common
factor of `f_N` and `Z^a-1` has point Newton polytope and is a Laurent
monomial times a scalar, therefore a unit.  QED.

The proof is unaffected by the characteristic-two factorization of
`f_N`; it uses the full Newton simplex and therefore also controls all
nilpotent factors after adjoining rational roots.

---

## 6. Mixing of the full divisible action

### Proposition 6.1 (`G`-mixing)

The action `(X_f,mu_f,S)` is mixing as an action of the countable discrete
group `G`: for all measurable `A,B`,

```text
mu_f(A intersect S^(-g)B)->mu_f(A)mu_f(B)              (6.1)
```

whenever `g` leaves every finite subset of `G`.  In particular every
nonzero cyclic direction `n -> S^(nh)` is mixing.

#### Proof

The characters of `X_f` are the classes `[P] in R/(f)`.  We first show
that the stabilizer in `G` of every nonzero character is trivial.  Suppose
for some `h!=0` that

```text
z^h[P]=[P].                                            (6.2)
```

Choose `N` such that `h` and `P` belong to `R_N`.  Equation (6.2) says

```text
(z^h-1)P in (f)R.                                     (6.3)
```

By Lemma 5.1, (6.3) already holds in `R_N`.  In the ordinary Laurent UFD
`R_N`, Lemma 5.2 says that `z^h-1` is coprime to `f`; hence `f` divides
`P`.  Another use of Lemma 5.1 gives `[P]=0`, a contradiction.

For two fixed nonzero characters `[P],[Q]`, the equality

```text
z^g[P]=[Q]                                             (6.4)
```

can therefore hold for at most one `g`: two solutions would give a
nontrivial stabilizer of `[P]`.  Haar orthogonality now gives zero
correlation for the two characters outside at most one group element.
Finite linear combinations of characters are dense in `L2(mu_f)`, so an
`L2` approximation proves (6.1) for arbitrary bounded observables and then
for measurable sets.  QED.

The central action `S^c` has a stronger description.  Since the defining
relation (4.4) never mixes different `c`-levels,

```text
(X_f,mu_f,S^c)=product_(k in Z)(Y,nu),                 (6.5)
```

where `Y` is the one-layer rational simplex group.  Thus `S^c` is a
Bernoulli shift.

---

## 7. Exact pure-top process-line law

Let

```text
d=2^n,
a_0=0,                 a_i=d e_i, 1<=i<=s.            (7.1)
```

For each vertex define its complete internal process-line

```text
L_i=(F o S^(a_i+kc))_(k in Z).                         (7.2)
```

### Proposition 7.1 (only the full parity relations occur)

The joint law of `(L_0,...,L_s)` is the product over `k in Z` of the
uniform law on

```text
{(epsilon_0,...,epsilon_s) in {+-1}^(s+1):
  product_(i=0)^s epsilon_i=1}.                        (7.3)
```

Equivalently:

1. every proper collection of the whole process-lines is jointly
   independent and each line is an iid fair-sign process;
2. pointwise in `k`,

   ```text
   product_(i=0)^s F o S^(a_i+kc)=1;                  (7.4)
   ```

3. the full line joining is invariant under every permutation of its
   `s+1` roles, and any one line is the pointwise product of all the others.

#### Proof

A finite character relation supported on the union of the `s+1` lines has
the form

```text
P_0(w)+sum_(i=1)^s u_i^d P_i(w) in (f)R,              (7.5)
```

where the `P_i` are Laurent polynomials over `F_2`.  All terms lie in
`R_1`, so Lemma 5.1 contracts membership to `(f)R_1`.

In the quotient by `f`, eliminate `u_s`:

```text
u_s=1+u_1+...+u_(s-1).                                (7.6)
```

Because every `u_i` is invertible, this identifies the quotient with the
localization of

```text
F_2[u_1^(+-1),...,u_(s-1)^(+-1),w^(+-1)]              (7.7)
```

obtained by inverting `1+u_1+...+u_(s-1)`.  The base domain injects into
that localization.  Since `d=2^n`, Frobenius gives

```text
u_s^d=1+u_1^d+...+u_(s-1)^d.                          (7.8)
```

Thus (7.5) becomes

```text
(P_0+P_s)+sum_(i=1)^(s-1)u_i^d(P_i+P_s)=0.            (7.9)
```

The distinct Laurent monomials `1,u_1^d,...,u_(s-1)^d` are linearly
independent over `F_2[w^(+-1)]`.  Hence

```text
P_0=P_1=...=P_s.                                      (7.10)
```

Conversely, equality (7.10) gives exactly the translate-polynomial
multiple

```text
P_0(w)(1+u_1^d+...+u_s^d)=P_0(w)f^d in (f),           (7.11)
```

where the second equality again uses Frobenius.  Therefore the complete
annihilator of the projected line law is generated by the one parity
relation at each `k` and has no relation on a proper subcollection.
Pontryagin duality gives precisely (7.3), independently at the different
`k`-levels.  The three listed consequences are immediate.  QED.

Taking `k=0` in (7.4) yields

```text
product_(i=0)^s F o S^(2^n e_i)=1                    (7.12)
```

for every `n`.  All one-site means vanish.  The points
`0,2^n e_1,...,2^n e_s` have pairwise differences leaving every finite
subset of `G`, while their `(s+1)`-fold correlation is identically one.
Thus the mixing `G`-action is not mixing of order `r=s+1`.

This is a group-action stress test only; it is not a counterexample for a
`Z`-action.

---

## 8. Exact root and fixed-observable audit

The rational shifts in the stress action obey, for every `a in Q^s` and
every standard `q>=1`,

```text
(S^(a/q))^q=S^a,                                      (8.1)
S^a S^(kc)=S^(kc)S^a.                                 (8.2)
```

These are the zero-cocycle versions of (2.8)--(2.11), hence stronger than
the hyperinteger identities with standard-power corrections.  The same
single observable `F` from (4.5) occurs at every scale `2^n`; there is no
moving-observable substitution.  Proposition 7.1 also supplies every
anchor disintegration or parastrophe: conditionally on any `s` roles, the
remaining role is their deterministic product, while every proper family
has product law as a family of complete internal processes.

The stress action therefore satisfies all of the following simultaneously:

```text
one countable coherent action containing every rational root;
literal compatibility for all denominators, not only finite q-families;
mixing of the full divisible group action;
a Bernoulli internal standard-Z line;
proper-face independence of complete process-lines;
one fixed observable at every rational and dilated scale;
all role permutations and deterministic parastrophes;
an exact nonzero pure-top coefficient along an escaping family. (8.3)
```

No theorem asserting that the package (8.3) forces product can be true.

---

## 9. Relation to cyclic provenance and exact remaining step

Proposition 2.1 proves that a genuine bad row from one standard
`Z`-automorphism has a rational tangent enlargement.  Sections 4--8 prove
that the abstract structure of that enlargement, even strengthened to a
split action and full group mixing, does not remove a pure-top joining.

The algebraic action is **not** asserted to be the tangent of one fixed
mixing `Z`-automorphism along one fixed observable.  R-266 shows that every
finite part of it can be approximated at arbitrarily separated integer
powers in primitive mixing finite-state chains, and an exhaustion can be
put into one all-orders-mixing product transformation only by moving the
factor observable.  The fixed-observable prelimit compatibility is exactly
what is lost in that construction.

Accordingly, the strongest surviving lemma of this branch is the rational
tangent extension, Proposition 2.1.  The proposed rigidity step

```text
coherent divisible tangent + proper independence + all parastrophes
    => product                                               (9.1)
```

is false by Proposition 7.1, even with full group mixing and exact roots.
Any reopening of the root route must derive an additional identity which
compares the **same standard observable before the ultrapower limit at
unboundedly many denominators or scales**.  An identity stated entirely
inside the limiting `E`-action is already shared by the stress model.

The unresolved step is therefore not weaker than the original
fixed-observable compatibility problem.  This branch supplies no induction
from order `r-1` to order `r`; it rigorously rules out coherent rational
divisibility, by itself, as that induction mechanism.

---

## 10. Quantifier and adversarial checklist

* The ultrapower construction retains signed hyperintegers and the full
  internal standard `Z`; no positivity or ordering of times is used.
* Root compatibility is simultaneous for all standard denominators because
  it comes from one group `E`, not from a diagonal list of unrelated roots.
* The stress action uses a countable group, so its compact configuration
  space is metrizable and its Haar probability space is standard.
* Mixing in Proposition 6.1 is ordinary, non-Cesaro convergence along every
  group sequence escaping finite sets.
* Proposition 7.1 proves independence of every proper collection of entire
  process-lines, not merely pairwise independence of one-time coordinates.
* The bad configurations are the full simplices
  `0,2^n e_1,...,2^n e_s`; all their pairwise differences escape.
* The example is explicitly a `Q^s direct_sum Z` action and is used only to
  falsify an intermediate tangent rigidity lemma.  It is not transferred
  to the target `Z`-automorphism statement.
* The fixed observable is literally (4.5) at every scale; the remaining
  distinction is the absence of one-fixed-`T` prelimit provenance.
