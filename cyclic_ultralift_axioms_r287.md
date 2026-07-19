# R-287 — Cyclic ultralifts, central-line microstates, and the diagonal-root boundary

## 0. Scope and conclusion

This note isolates the strongest meaning of “one cyclic generator” that can
be read from the limiting tangent action itself.  Let

```text
G = Q^s direct_sum Z c,                 s >= 1,
```

and distinguish the central element `c`.  A tangent extracted from powers of
one fixed automorphism has two visibly different pieces of provenance.

1. Its countable `G`-action is implemented by hyperinteger powers of one
   automorphism, with the central line implemented by the standard powers:

   ```text
   iota(c)=1 in *Z.
   ```

2. The site-zero observables are represented by **constant sequences** in
   the ultrapower.  They belong to the diagonal copy of the original
   probability algebra.

The first property is much weaker than the second.  The main theorem below
proves a sharp universality statement.

> Every probability-preserving action of `Q^s direct_sum Z c` on a standard
> probability space embeds as an invariant separable subalgebra of the metric
> ultrapower of one fixed transformation which is mixing of all orders.  The
> `G`-action is implemented by an injective homomorphism into `*Z`, the
> central element is sent to the standard integer `1`, every noncentral
> element is sent to an unlimited hyperinteger, and any prescribed finite
> order on the rational directions is respected.

The proof is constructive.  First, every finite partition diagram is
approximated by a primitive finite-state Markov `Z`-shift.  The integer
sampling map is a homomorphism on a finite-denominator lattice, sends `c` to
`1`, makes distinct rational process-lines arbitrarily far apart, and keeps
all finite rational-root identities exact.  A diagonal exhaustion and a
countable product then give one fixed all-orders-mixing ambient
transformation.

Consequently the rational simplex-parity action of R-284 is not excluded by
local monotheticity, finite-pattern liftability, positivity, coherent roots,
or any universal continuous-logic sentence which does not name the
diagonal copy.  It has a full cyclic ultralift of the kind just described.
In that lift its coordinate sign is represented by a moving sequence of
observables.  It stays a fixed positive distance from every diagonal
observable.  Thus the only remaining distinction is the **diagonal-root
condition**.  This is exactly the character-preserving standardization
missing in R-254 and the fixed-observable boundary of R-266; it is not a
finite observable identity inside the rational tangent action.

The result neither constructs nor assumes a counterexample to multiple
mixing.  It proves that a proposed non-liftability attack on the R-284
stress action fails at every finite and pure-ultraproduct level short of the
diagonal-root condition.

---

## 1. Probability-algebra and ultralift conventions

Write `M(Y)` for the complete probability algebra of a standard probability
space `(Y,C,nu)`, with metric

```text
d(A,B)=nu(A triangle B).                              (1.1)
```

For an invertible probability-preserving transformation `T`, write
`theta_T(A)=T^(-1)A`.  If `omega` is a nonprincipal ultrafilter, the metric
ultrapower is denoted by `M(X)^omega`.  Every hyperinteger

```text
H=[h_m]_omega in *Z                                  (1.2)
```

acts on it by

```text
tau_H([A_m])=[theta_T^(h_m) A_m].                    (1.3)
```

This is well-defined and `tau_(H+K)=tau_H tau_K`.

### Definition 1.1 (weak cyclic ultralift)

Let `S=(S^g)_(g in G)` be a probability-preserving action of a countable
group `G` with distinguished `c in G`.  A weak cyclic ultralift consists of

* one standard probability-preserving `Z`-system `(X,mu,T)`;
* a homomorphism `iota:G -> *Z` with `iota(c)=1`;
* an isometric measure-algebra embedding

  ```text
  Phi:M(Y) -> M(X)^omega                              (1.4)
  ```

such that, for every `g in G`,

```text
Phi(theta_(S^g) A)=tau_(iota(g)) Phi(A).             (1.5)
```

The image is then an invariant separable probability subalgebra, hence a
standard factor of the separable subalgebra that it generates.

### Definition 1.2 (diagonal-root cyclic ultralift)

Suppose a countable subalgebra `A_0 subset M(Y)` is designated as the
site-zero algebra.  A weak cyclic ultralift is diagonal-rooted if there is
an isometric embedding `j:A_0 -> M(X)` such that

```text
Phi(A)=[j(A),j(A),...]_omega             (A in A_0). (1.6)
```

An actual off-diagonal tangent of one fixed `T`, with the original
site-zero observables retained, has this stronger property.  Diagonality
is not a relation among the automorphisms `tau_H`; it refers to the external
distinguished copy

```text
Delta M(X) = { [A,A,...]_omega : A in M(X) }.         (1.7)
```

The rest of the note proves that Definition 1.1 is universal for the group
`Q^s direct_sum Zc`, even with an all-orders-mixing ambient `T`.

---

## 2. A central-line-preserving cyclic microstate theorem

Let

```text
G=Q^s direct_sum Zc,
pi:G->Q^s
```

be the quotient map.  If a translation-invariant total order on `Q^s` is
specified, write `v>0` for its positive cone.

### Theorem 2.1 (primitive cyclic microstates with an exact central line)

Let `(Y,C,nu,(S^g)_(g in G))` be any probability-preserving `G`-action.
Let `P:Y->A` be a finite measurable partition label, let `F subset G` and
`E subset Q^s\{0}` be finite, and let `R<infinity` and `epsilon>0`.
Assume that every element of `E` has been assigned its sign from one
translation-invariant total order on `Q^s`.

There exist

* a positive integer `D` for which

  ```text
  F subset H_D:=D^(-1)Z^s direct_sum Zc;
  ```

* a homomorphism `q:H_D->Z`;
* an invertible primitive finite-state stationary Markov shift
  `(Omega,P_T,T)`;
* an `A`-valued observable `Z` on `Omega`;

such that

```text
q(c)=1,                                               (2.1)

|q(g)-q(h)|>R
  whenever g,h in F and pi(g)!=pi(h),                 (2.2)

sign q(v)=sign_order(v)       (v in E),               (2.3)
```

and

```text
d_TV(
  Law_nu((P o S^g)_(g in F)),
  Law_P_T((Z o T^(q(g)))_(g in F))
) < epsilon.                                         (2.4)
```

Here `v in E` is identified with `(v,0)`.  In particular, every additive
relation in `H_D`, including all rational-root relations whose denominators
divide `D`, is represented by an exact equality of integer powers.

#### Proof

Choose `D` clearing all denominators occurring in `F union E`, and identify

```text
H_D = Z^s direct_sum Z
```

by `(v,kc) |-> (Dv,k)`.  We first choose integer coordinates on the
spatial lattice.  If `E` is nonempty, the rational cone generated by its
positively oriented representatives is pointed.  Indeed, a nontrivial
nonnegative rational relation summing to zero would make a sum of positive
elements equal zero in an ordered group.  Rational strict separation gives
a primitive covector

```text
b:Z^s->Z,
b(Dv)>0 for every positively oriented v in E.         (2.5)
```

A primitive covector extends to an integral coordinate system; choose
`psi in GL_s(Z)` whose first coordinate is `b`.  If `E` is empty, take
`psi` to be the identity.

For an integer base `B>=2`, put

```text
q_B(v,kc)
 = k + B^s psi_1(Dv)
     + B^(s-1) psi_2(Dv)+...+B psi_s(Dv),             (2.6)

N=B^(s+1).                                           (2.7)
```

This is a homomorphism on all of `H_D`, and `q_B(c)=1`.  For each fixed
nonzero spatial vector, (2.6) is a nonconstant integer polynomial in `B`.
The highest nonzero transformed coordinate determines its eventual sign
and makes its modulus tend to infinity.  The leading coordinate in (2.6)
and (2.5) also give the prescribed signs on `E`.  Hence, for all sufficiently
large `B`, (2.2)--(2.3) hold.

Every `t in Z_N` has unique digits

```text
t=d_0+d_1B+...+d_sB^s,       0<=d_i<B.               (2.8)
```

Define a section `sigma:Z_N->H_D` by

```text
central coordinate of sigma(t) = d_0,
psi_s(D pi(sigma(t)))        = d_1,
...
psi_1(D pi(sigma(t)))        = d_s.                  (2.9)
```

Then

```text
q_B(sigma(t))=t mod N.                               (2.10)
```

Put `F_0=F union {0}`.  Call `t` good if adding every transformed
coordinate of every `g in F_0` to the corresponding digit in (2.8) stays
in `{0,...,B-1}`.  On a good `t` there is no carry, and therefore

```text
sigma(t+q_B(g))=sigma(t)+g           (g in F_0).      (2.11)
```

If `rho_i(g)` denotes the `i`th transformed coordinate used in (2.9), a
union bound gives

```text
|{bad t}|/N
 <= B^(-1) sum_(i=0)^s
      (max_(g in F_0) rho_i(g)-min_(g in F_0)rho_i(g))
 =: beta_B.                                          (2.12)
```

Thus `beta_B->0`.  Increase `B`, still retaining (2.2)--(2.3), until
`beta_B<epsilon/3`.

For `y in Y`, form the cyclic word

```text
w_y(t)=P(S^(sigma(t)) y),            t in Z_N.        (2.13)
```

Choose `y` with law `nu` and an independent uniform cyclic phase `J`, and
let `V(t)=w_y(t+J)`.  Denote the law of `V` on the finite set `A^(Z_N)` by
`Pi`.  It is invariant under cyclic shift.  On the good-phase event,
(2.11), followed by the invariance of `nu`, gives

```text
(V(q_B(g)))_(g in F)
 = (P(S^g y'))_(g in F)                              (2.14)
```

in law, where `y'=S^(sigma(J))y` again has law `nu`.  Hence the two laws in
(2.14) have total-variation distance at most `beta_B`.

Let `D_0` denote cyclic shift on `A^(Z_N)`, restricted to the finite support
of `Pi`.  For `0<eta<1`, define

```text
K(v,v')=(1-eta) 1_(v'=D_0v)+eta Pi(v').              (2.15)
```

The measure `Pi` is stationary for `K`, and

```text
K(v,v')>=eta Pi(v')>0                                (2.16)
```

on its support.  Thus `K` is primitive.  Let `(Omega,P_T,T)` be its
two-sided stationary Markov shift and let

```text
Z(omega)=omega_0(0).                                 (2.17)
```

Translate all sampled times by their minimum, using stationarity.  Couple
the Markov chain to deterministic cyclic motion until its first reset.  If

```text
L=max_(g in F)q_B(g)-min_(g in F)q_B(g),              (2.18)
```

then the two sampled diagrams disagree with probability at most

```text
1-(1-eta)^L <= eta L.                                (2.19)
```

Choose `eta L<epsilon/3`.  Combining (2.12), (2.14), and (2.19) proves
(2.4).  The two-sided Markov shift is invertible and mixing because `K` is
primitive.  QED.

### Remark 2.2 (what is exact and what is approximate)

Only the probability law in (2.4) is approximate.  The central identity
`q(c)=1`, additivity of `q`, signed directions, and all denominator-`D`
root identities are exact.  Distinct spatial process-lines, rather than
points separated only by a fixed central displacement, are the pairs made
arbitrarily far apart in (2.2).  This is the correct geometry of the
rational tangent with its retained internal `Z`-process.

---

## 3. Exhaustion into one fixed all-orders-mixing transformation

The finite theorem can be diagonalized without losing the exact central
line.

### Theorem 3.1 (constant-ambient cyclic ultralift universality)

Let `G=Q^s direct_sum Zc` act probability-preservingly on a standard
probability space `(Y,C,nu)`.  There exist

1. one standard invertible transformation `(X,B,mu,T)` which is mixing of
   every finite order;
2. an injective homomorphism

   ```text
   iota:G->*Z,
   iota(kc)=k,                                        (3.1)
   ```

   such that `iota(g)` is unlimited modulo `Z` whenever `pi(g)!=0`;
3. an isometric probability-algebra embedding

   ```text
   Phi:M(Y)->M(X)^omega                               (3.2)
   ```

which intertwines the action as in (1.5).

If a translation-invariant total order on `Q^s` is prescribed, the
representatives of `iota` may be chosen so that every positive rational
direction is eventually represented by positive integers.

#### Proof

Choose a countable measure-dense Boolean algebra `A_0 subset M(Y)` which is
invariant under `G`.  Such an algebra is obtained by starting with any
countable dense algebra and closing it under the countable action and
finite Boolean operations.  Enumerate both `A_0` and `G`.

For each `m`, choose

* a finite Boolean algebra `C_m subset A_0` containing the first `m`
  named events and all translates needed for the first `m` named
  event/group pairs;
* a finite set `F_m subset G`, increasing to `G`, containing zero and the
  first `m` group elements;
* an integer `D_m`, divisible by all denominators in `F_m`, with
  `D_m|D_(m+1)`;
* an error `epsilon_m->0` and a separation demand `R_m->infinity`.

Let `P_m` be the atom label of `C_m`.  Apply Theorem 2.1 to `P_m,F_m`, and,
when an order is prescribed, to an increasing finite exhaustion of its
positive cone.  We obtain a primitive finite-state Markov shift
`(X_m,mu_m,T_m)`, an atom-label observable `Z_m`, and a homomorphism

```text
q_m:H_(D_m)->Z,
q_m(c)=1.                                            (3.3)
```

For `g` outside `H_(D_m)` assign `q_m(g)=0`; this arbitrary early value is
irrelevant, since every fixed `g` belongs to `H_(D_m)` eventually.  At
later stages Theorem 2.1 is chosen so that

```text
|q_m(g)-q_m(h)|>R_m
 whenever g,h in F_m and pi(g)!=pi(h).                (3.4)
```

Now take the countable product

```text
(X,mu,T)=product_(m>=1)(X_m,mu_m,T_m).                (3.5)
```

Each primitive finite-state Markov shift is mixing of all orders: for
cylinder functions this follows by inserting the transition matrices
between the chronologically ordered blocks and using
`K_m^n -> 1 tensor mu_m`; bounded functions follow by cylinder
approximation.  A finite product therefore has the same property.  Any
bounded function on (3.5) is approximable in `L1` by a function on finitely
many factors, and

```text
| integral product_i f_i - integral product_i f'_i |
 <= sum_i ||f_i-f'_i||_1                             (3.6)
```

uniformly in all time tuples.  Thus `T` is mixing of every finite order.

Regard the stage-`m` atom label `Z_m` as an observable on the `m`th factor
of `X`.  For `A in A_0` and all sufficiently large `m`, let
`phi_m(A)` be the union of the `P_m` atoms corresponding to `A`, read from
`Z_m` at time zero.  At the finitely many earlier stages put
`phi_m(A)=emptyset`.  The one-time part of (2.4) gives

```text
mu(phi_m(A) triangle phi_m(B))
  -> nu(A triangle B),                               (3.7)
```

and Boolean operations are respected exactly whenever their arguments lie
in `C_m`.  Therefore

```text
Phi_0(A)=[phi_m(A)]_omega                            (3.8)
```

is an isometric Boolean homomorphism on `A_0`, and it extends uniquely to
the completion `M(Y)`.

For fixed `g,h in G`, eventual membership in one `H_(D_m)` gives

```text
q_m(g+h)=q_m(g)+q_m(h)                               (3.9)
```

for all sufficiently large `m`.  Hence

```text
iota(g)=[q_m(g)]_omega                               (3.10)
```

is a homomorphism.  Equation (3.3) gives `iota(kc)=k`.  If
`pi(g-h)!=0`, (3.4) makes `|q_m(g)-q_m(h)|->infinity`; if
`pi(g-h)=0`, their difference is the nonzero standard central integer.
Thus `iota` is injective and every noncentral class is unlimited modulo
`Z`.  The optional order conclusion follows from the exhaustion in
Theorem 2.1.

Finally, fix `A in A_0` and `g in G`.  For all sufficiently large `m`, the
finite partition diagram used in (2.4) includes `A`, its translate
`theta_(S^g)A`, and the sites `0,g`.  In the target diagram the two
corresponding indicators agree identically.  Total-variation convergence
therefore gives

```text
mu(
 theta_T^(q_m(g)) phi_m(A)
 triangle phi_m(theta_(S^g)A)
) ->0.                                               (3.11)
```

Taking the ultralimit proves (1.5) on `A_0`, and continuity proves it on
all of `M(Y)`.  QED.

### Corollary 3.2 (finite-pattern and universal-logic boundary)

In the language of probability algebras with symbols for the `G`-action,
Theorem 3.1 preserves every atomic and quantifier-free formula exactly.
The image action is an invariant substructure of a hyperpower action of one
fixed all-orders-mixing `T`.  Consequently it satisfies every universal
continuous-logic sentence inherited by invariant substructures of such
hyperpower actions.

In particular, no obstruction expressible solely through a finite family
of

```text
measures of Boolean combinations,
mixed moments of finitely many bounded observables,
positive-semidefinite Gram matrices,
adjoint or group-word identities,
finite rational-root compatibilities,
or finite local-monothetic lifting conditions                         (3.12)
```

can distinguish an arbitrary `G`-action from weak cyclic ultraliftability.

#### Logical audit

General formulas with alternating quantifiers are not automatically
preserved when passing to an invariant substructure.  Thus (3.12) is the
exact universal/finite-diagram conclusion, not a claim of elementary
equivalence.  Conversely, any proposed “first-order obstruction” meant to
hold in the tangent factor must specify a valid preservation theorem.
Atomic identities and universal sentences are the strongest constraints
that follow merely from being an invariant substructure; Theorem 3.1
exhausts those constraints for the present purpose.

---

## 4. Application to the rational simplex-parity action

Let `s>=2`, let

```text
G=Q^s direct_sum Zc,
R=F_2[G],
f=1+u_1+...+u_s,
X_f^hat=R/(f),                                       (4.1)
```

and let `S` be the Haar algebraic action from R-284.  Let

```text
F(x)=(-1)^(x_0).                                     (4.2)
```

R-284 proves that this is a mixing `G`-action, its central `Z`-line is
Bernoulli, and, for every `n>=0`,

```text
product_(i=0)^s F o S^(2^n e_i)=1,
e_0=0,                                               (4.3)
```

while every proper family of the complete central process-lines is
independent.

### Corollary 4.1 (explicit finite cyclic microstates for all parity scales)

Fix a finite measurable partition `P` of `X_f`, integers `M,L,R>=1`, and
`epsilon>0`.  There is a primitive finite-state mixing Markov `Z`-shift,
an observable with the same finite alphabet as `P`, and an integer
homomorphism on a finite-denominator subgroup containing

```text
{ 2^n e_i+kc : 0<=n<=M, 0<=i<=s, |k|<=L }            (4.4)
```

which sends `c` to `1`, makes different rational process-lines more than
`R` apart, and approximates the full joint `P`-diagram on (4.4) within
`epsilon` in total variation.

For the two-atom partition generated by `F`, this implies simultaneously
for `0<=n<=M`

```text
| E product_(i=0)^s F_micro o T^(q(2^n e_i)) -1 |
 <= 2 epsilon,                                      (4.5)
```

and every proper family of the sampled central-line windows is within
`epsilon` of its product law.  All rational-root and additive identities
visible in (4.4) hold exactly at the integer-power level.

#### Proof

Apply Theorem 2.1 to the finite set (4.4).  Total-variation distance
controls the expectation of a sign product by at most twice that distance.
The remaining assertions are marginals of the same finite joint law.  QED.

This is stronger than testing isolated triangles.  Any prescribed finite
number of Frobenius scales, all their central windows, all finite
parastrophes, and any finite refinement of the coordinate partition occur
in one primitive mixing cyclic model.

### Corollary 4.2 (a full weak cyclic ultralift of the R-284 action)

There are one fixed all-orders-mixing `Z`-automorphism `T`, an injective

```text
iota:Q^s direct_sum Zc -> *Z,
iota(c)=1,                                           (4.6)
```

and an invariant embedding of the **entire** probability algebra of
`X_f` into `M(X)^omega`.  If

```text
bold F=Phi(F)=[F_m]_omega,                            (4.7)
```

then all identities (4.3), proper-line independence, parastrophes, and
coherent rational roots hold exactly in the embedded factor.

Thus the R-284 stress is not merely finitely approximable by cyclic
systems.  It is a separable factor of a hyperpower action of one fixed
all-orders-mixing transformation.  Its failure to be an actual bad tangent
is located entirely in (4.7): `bold F` is not a diagonal observable.

---

## 5. Quantified failure of diagonality

For a fixed centered unit sign in the target, the construction in Theorem
3.1 represents it at stage `m` by a sign `F_m` on the `m`th product factor
with

```text
E F_m ->0,                 ||F_m||_2=1.               (5.0)
```

This applies directly to (4.2): (5.0) is the one-site marginal part of the
total-variation approximation.  Exact centering at every finite stage is
neither asserted nor needed.

### Proposition 5.1 (the parity generator is uniformly non-diagonal)

Let `T=product_m T_m` be the ambient system in Theorem 3.1 and suppose
`F_m` are signs depending only on the `m`th factor and satisfying (5.0).
Then,
for every fixed `H in L2(mu)`,

```text
<F_m,H> ->0,
||F_m-H||_2^2 -> 1+||H||_2^2.                        (5.1)
```

In particular `[F_m]_omega` has distance at least `1` from the diagonal
copy of the `L2` unit ball.  In event language, if

```text
A_m={F_m=-1},
```

then for every fixed event `B in M(X)`,

```text
mu(A_m triangle B)->1/2.                             (5.2)
```

Hence `[A_m]_omega` is at metric distance exactly `1/2` from every
diagonal event.

#### Proof

Approximate `H` in `L2` by a function `H_M` depending on the first `M`
product factors.  For `m>M`, independence gives

```text
<F_m,H_M>=(E F_m)(E H_M)->0.
```

Letting the approximation error tend to zero gives the first part of
(5.1); the second follows by expanding the square.

Similarly approximate `1_B` in `L2` by a finite-factor function.  Since
`mu(A_m)->1/2`, for `m>M` independence gives

```text
mu(A_m intersect B)->(1/2)mu(B).
```

Substitution into

```text
mu(A_m triangle B)
 =1/2+mu(B)-2mu(A_m intersect B)
```

proves (5.2).  QED.

This calculation is the exact compactness obstruction hidden by the phrase
“one fixed observable.”  The ultrapower element (4.7) is one element and
passes every internal finite identity, but no representative sequence for
it is asymptotic to a constant standard observable.

### Proposition 5.2 (why a diagonal lift is theorem-strength)

Let `T` be any twofold-mixing transformation, let `f` be one fixed centered
bounded observable, and suppose that a diagonal-root weak cyclic ultralift
of the R-284 coordinate factor maps `F` to `[f,f,...]`.  If the
representatives of `iota(2^n e_i)` give pairwise-separated integer rows for
one fixed `n` (or for any chosen escaping family of rational simplex
vertices), then (4.3) yields a nonzero fixed-observable higher correlation
along that separated row.  Proper-line independence yields the proper-face
limits.

Thus, at the relevant least failed order, such a diagonal-root lift is
precisely a multiple-mixing obstruction for one fixed mixing
`Z`-automorphism.  The weak lift of Theorem 3.1 cannot be upgraded by a
finite compactness argument: Proposition 5.1 shows that its root generator
is uniformly separated from the diagonal copy.

#### Proof

Apply the intertwining identity (1.5) to the fixed diagonal representative
`f` and take the ultrapower expectation of (4.3).  This expectation is the
ultralimit of the corresponding separated integer correlation of the same
fixed `f`.  Proper subfamilies are handled identically.  QED.

The proposition is a scope statement, not a circular use of the desired
theorem: it identifies exactly what extra conclusion a diagonalization
lemma would have to supply.

---

## 6. First-order, positivity, and liftability ledger

For an actual tangent of one fixed standard mixing `T`, the following
constraints are legitimate.

### 6.1 Algebraic/local-monothetic constraints

For every finite `K subset G`, representatives `h_g(m) in Z` may be chosen
so that, eventually in `m`,

```text
h_(g+h)(m)=h_g(m)+h_h(m),
h_(kc)(m)=k,                                         (6.1)
```

for all relations named in `K`.  Noncentral differences escape and their
signs may be stabilized.  Rational Euclidean roots and their cocycles are
included.  Theorem 3.1 realizes all of (6.1), with zero cocycle on each
finite-denominator subgroup, for every abstract `G`-action.

### 6.2 Probability and positivity constraints

Every finite Boolean table is a probability distribution; every matrix

```text
( integral conjugate(F_i o S^(g_i))
                 (F_j o S^(g_j)) dnu )_(i,j)         (6.2)
```

is positive semidefinite; group words, adjoints, conditional-expectation
contractions, and all finite cylinder inequalities hold.  Theorem 2.1
approximates the entire finite distribution, not merely its pairwise Gram
matrix.  Hence the R-284 action passes all these tests.

### 6.3 Continuous-logic constraints

The weak tangent factor is an invariant substructure of a metric
ultraproduct.  Los's theorem gives exact satisfaction of its atomic
ultralimits.  Universal formulas are inherited by invariant
substructures.  Theorem 3.1 embeds every `G`-action in precisely such a
constant-ambient hyperpower structure, so no universal formula in the pure
probability-algebra/action language separates the rational parity stress.

The predicate

```text
dist(x,Delta M(X))                                   (6.3)
```

is additional external structure.  Without naming `Delta M(X)`, an
internal formula sees `[F_m]` only as one element.  With (6.3) named,
Proposition 5.1 gives the sharp value `1/2` for the parity event, whereas an
actual site-zero event has value zero.  The problem is to derive or retain
that zero while closing the higher-order argument; it is not an identity
inside the limiting `G`-action.

### 6.4 Liftability hierarchy

The implications now proved are

```text
diagonal-root tangent
   => weak cyclic ultralift
   => all finite central-preserving cyclic microstates
   => local monotheticity and finite positivity.      (6.4)
```

For `G=Q^s direct_sum Zc`, Theorems 2.1 and 3.1 show that the last three
properties hold for **every** probability-preserving `G`-action.  R-284
shows that they coexist with an exact pure-top defect.  Therefore any
positive proof must use the first arrow, specifically the diagonal root,
before the information is discarded by the ultrapower factor extraction.

---

## 7. Comparison with R-254, R-266, and R-284

### 7.1 R-254

R-254 distinguished standard finite Loeb factorization from a hyperfinite
cycle-tight lifting and exhibited a hidden parity holonomy.  Theorem 3.1
shows a complementary limitation: even a complete separable rational
tangent action, not merely a finite Loeb cylinder family, may have a weak
cyclic ultralift inside one all-orders-mixing ambient system.  The missing
item 4 in R-254's cycle-tight package — character-preserving
standardization to one fixed standard observable — is exactly the
diagonal-root condition (1.6).  Local graph sets, positivity, and rational
roots do not imply it.

### 7.2 R-266

R-266 proved finite ordered cyclic local universality and placed an
exhaustion in one product transformation using moving observables.  The
present result strengthens that statement in three ways:

1. the central standard `Z`-line is retained exactly through `q(c)=1`;
2. arbitrary finite partitions and a dense invariant probability algebra,
   rather than one finite-alphabet field alone, are embedded coherently;
3. the entire target action becomes one invariant separable factor of the
   metric ultrapower of one fixed all-orders-mixing transformation.

Proposition 5.1 then quantifies the same boundary identified qualitatively
in R-266: the resulting root observable is moving and uniformly
non-diagonal.

### 7.3 R-284

R-284 proved that coherent divisible roots, full group mixing, a Bernoulli
central line, proper-line independence, and a fixed observable inside the
abstract rational action do not force the product joining.  The possible
remaining hope was that the rational action failed an additional cyclic
ultralift identity.  Corollaries 4.1--4.2 rule out that hope at both finite
and full separable-factor levels.  The algebraic parity action has finite
cyclic microstates respecting the central line and a full weak cyclic
ultralift from one fixed all-orders-mixing `T`.

What it does not have in this construction is a **diagonal** root.  Turning
`[F_m]` into `[F,F,...]` without losing the pure-top coefficient is the
same fixed-observable descent that all three predecessor routes leave
unproved.

---

## 8. Registry ledger and exact remaining gap

### Proposed mechanism tested

Characterize rational tangent actions arising from hyperpowers of one
cyclic transformation by continuous-logic, local-monothetic,
finite-pattern, positivity, and microstate liftability constraints, then
exclude the R-284 parity action by one such constraint.

### Strongest proved theorem

Every pmp `Q^s direct_sum Zc`-action has a central-preserving weak cyclic
ultralift into the metric ultrapower of one fixed all-orders-mixing
`Z`-automorphism.  The implementing map is an injective homomorphism to
`*Z`, fixes the central integers, sends noncentral elements to unlimited
classes, respects a prescribed order, and embeds the complete probability
algebra equivariantly.  Before the exhaustion, every finite partition
diagram has an explicit primitive finite-state Markov cyclic microstate
with exact additive and root relations.

### Exact failed step and theorem strength

Weak cyclic ultraliftability does not imply diagonal-root liftability.  In
the universal construction a fair root event remains at metric distance
`1/2` from every diagonal event.  A theorem forcing the R-284 generator
into the diagonal copy would turn its parity identity into a
fixed-observable separated higher correlation of one mixing
`Z`-automorphism.  No finite identity, universal action-language sentence,
or compactness principle proved here supplies that theorem.

### Concrete tests

* arbitrary finite partitions and arbitrary finite subsets of
  `Q^s direct_sum Zc`;
* exact central windows and arbitrarily separated rational process-lines;
* signed/order-compatible directions;
* every finite family of rational root and additive identities;
* simultaneous Frobenius parity simplices at finitely many scales;
* all proper central-process-line marginals and parastrophes;
* the full rational simplex algebraic action as a separable invariant
  ultrapower factor;
* one fixed all-orders-mixing ambient product transformation;
* a quantitative distance computation from the diagonal copy.

### Adversarial objections answered

* The microstate systems are primitive mixing Markov shifts, not periodic
  cycles with a hidden eigenfactor.
* The central `Z` is represented by literal consecutive powers, not by a
  large multiple or a moving rescaling.
* Negative times and finite prescribed signs are retained.
* The full probability algebra, not only the coordinate sign moments, is
  embedded.
* The ambient transformation is fixed after the product construction and
  is mixing of all orders.
* No elementary-equivalence claim is inferred from a substructure
  embedding; the precise logical conclusion is atomic/quantifier-free and
  universal.
* The parity action is not claimed to have a diagonal-root lift and is not
  claimed to be a counterexample for a `Z`-action.

**Status:** completed/registered.  Reopen this family only with a mechanism
that detects or preserves the diagonal site algebra before passing to the
weak ultralift.  Another finite cyclic microstate, rational-root identity,
positive matrix, or pure action-language compactness condition is ruled out
by Theorems 2.1 and 3.1.
