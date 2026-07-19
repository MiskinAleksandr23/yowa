# R-154: no internal dyadic two-point detector and failure of quotient reflection

## 0. Question and verdict

R-153 shows that persistent Frobenius-simplex synchronization for a
correlated `Z^s`-valued cocycle forces a fixed non-Rajchman character in a
finite dyadic cocycle extension of the base.  This note asks whether that
character can be realized by fixed bounded observables inside the R-140 or
R-146 fiber, so that twofold mixing of the original one-generator skew
would give an immediate contradiction.

The answer for every two-point construction is exactly negative.

* In any mixing `Gamma`-action, every centered two-point coefficient is a
  `c_0(Gamma)` function.  It cannot distinguish an infinite finite-index
  subgroup from its other cosets at infinity.
* The conclusion remains true on every fixed finite tensor power and for
  every finite family of bounded fiber observables.
* In the algebraic dual of R-140/R-146 there is no finite-orbit character.
  A finite periodic **quotient of the dual module**, when it exists, is
  dual to an invariant subgroup of the compact field, not to a factor and
  not to a measurable observable.
* Finite characters do occur as Følner approximate eigenvectors, hence in
  a Hilbert ultrapower, but their subgroup-detecting range moves to
  infinity with the vector.  This is precisely the forbidden
  moving-observable diagonal.
* Mixing of a skew through a mixing fiber does not reflect to finite
  cocycle quotients.  A constant nonzero cocycle gives an explicit
  counterexample even with the R-140 fiber and its delta orbit vector.

Thus R-153's compact obstruction is genuinely external unless the
alignment-specific higher relation supplies an actual relative factor;
neither the Frobenius code dual nor finite tensor powers do so formally.

---

## 1. The universal `c_0` obstruction

Let `Gamma` be a countable group and let `S=(S^g)_(g in Gamma)` be a
mixing probability-preserving action on `(Y,nu)`.  Thus, for bounded
`F,H`,

```text
C_(F,H)(g):=integral F (H o S^g)dnu
 ->(integral Fdnu)(integral Hdnu)       as g->infinity. (1.1)
```

### Proposition 1.1 (no congruence detector)

Let `Lambda<=Gamma` be any infinite subgroup, in particular a finite-index
subgroup such as `2^L Z^s`.  There do not exist fixed bounded `F,H` and
`delta>0` for which

```text
|C_(F,H)(g)-int F int H|>=delta                       (1.2)
```

for all sufficiently large `g in Lambda`.  More generally, no finite
collection of two-point laws of fixed finite-valued fiber observables can
distinguish the cosets of `Lambda` with a uniform positive advantage at
infinity.

#### Proof

Every sequence in `Lambda` escaping finite subsets also escapes in
`Gamma`, so (1.1) contradicts (1.2).  For a finite collection, apply (1.1)
to the finitely many products of atoms of the corresponding finite
partitions.  QED.

The following averaging form is the one relevant to a skew product.

### Proposition 1.2 (`c_0` averaging against an escaping cocycle law)

Let `D_m` be arbitrary `Gamma`-valued random variables such that

```text
P(D_m=a)->0                         for every fixed a. (1.3)
```

Then, for every fixed bounded `F,H`,

```text
E C_(F,H)(D_m)->int F int H.                          (1.4)
```

This remains true even if

```text
liminf P(D_m in Lambda)>0                            (1.5)
```

for every subgroup in a decreasing family such as
`Lambda=2^L Z^s`.

#### Proof

After subtracting the limiting constant, (1.1) says that the coefficient
is in `c_0(Gamma)`.  Given `epsilon`, it is bounded by `epsilon` outside a
finite set `K`.  Condition (1.3) makes `P(D_m in K)->0`; boundedness treats
`K`.  QED.

For the skew

```text
A(omega,y)=(B omega,S^(c(omega))y),                  (1.6)
```

fiber-only correlations are exactly the left side of (1.4), with
`D_m=Q_(n_m)`.  Lemma 1.1 of R-153 proves (1.3) from mixing of `A` whenever
the fiber contains the delta orbit vector.  Therefore no fixed pair of
fiber observables can turn the dyadic return mass in R-153 into a
two-point failure of the original skew.

---

## 2. Tensor powers and nonlinear finite fiber tests

### Proposition 2.1 (finite tensor powers do not help)

For every fixed `q`, the diagonal action

```text
S_q^g=(S^g)^(times q)                                (2.1)
```

on `(Y^q,nu^q)` is mixing.  Hence Propositions 1.1--1.2 hold with arbitrary
fixed bounded observables on `Y^q`.

#### Proof

For elementary tensors the correlation is the product of the `q`
one-coordinate correlations and therefore has the product limit by
(1.1).  Elementary tensors are dense in `L^2(Y^q)`.  QED.

The same proof applies to

```text
g |-> S^(A_1g) times ... times S^(A_qg)              (2.2)
```

whenever every `A_i` sends escaping sequences to escaping sequences.  In
particular, fixed nonzero scalar dilations and sign changes on `Z^s` do not
create a finite character.  If some `A_i` has an infinite kernel, this
qualification is essential and no mixing claim is made along that kernel.

On one copy of `Y`, an expression of the form

```text
integral F(y) H(S^g y)dnu                            (2.3)
```

is still an ordinary two-point coefficient no matter how nonlinear or
nonlocal the fixed functions `F,H` are.  Frobenius products can make (2.3)
nonzero at finitely many prescribed displacements, but mixing forbids a
nonvanishing tail on the whole coset `2^L Z^s`.

---

## 3. Exact algebraic audit for the R-140/R-146 fibers

For the hard R-140 simplex field,

```text
R=F_2[u_1^(+-1),...,u_s^(+-1)],
M=R/(1+u_1+...+u_s)                                  (3.1)
```

is the Pontryagin dual module.  It is a domain, and for every nonzero
`h in Z^s`,

```text
u^h-1 ne 0 in M.                                     (3.2)
```

These are exactly the algebraic facts used in R-140 to prove mixing.

### Proposition 3.1 (no periodic character submodule)

No nonzero `m in M` has a finite `Z^s`-orbit.  In particular, `M` contains
no nonzero submodule on which `2^L Z^s` acts trivially.

#### Proof

If `2^L Z^s` fixed a nonzero `m`, then for each coordinate, and already for
one coordinate,

```text
(u_i^(2^L)-1)m=0.                                    (3.3)
```

The first factor is nonzero by (3.2), and `M` is a domain, contradicting
`m ne 0`.  Every finite orbit has a finite-index stabilizer and gives the
same contradiction.  QED.

The infinite-row R-146 module is likewise a localization domain.  The
same multiplication argument rules out a finite orbit under any
nontrivial row-translation subgroup.

There is a variance issue which is easy to reverse accidentally.  For a
compact algebraic action `X` with dual `M`:

```text
algebraic factor of X     <-> invariant submodule of M;
invariant subgroup of X   <-> quotient module of M.  (3.4)
```

Thus a quotient such as

```text
M/(u_i^(2^L)-1:i=1,...,s)M                           (3.5)

describes a periodic invariant subgroup of the compact field when it is
nonzero.  It does **not** give a finite factor of Haar `X`, and its quotient
classes are not new `L^2(X)` characters.  In fact, any measurable finite
factor of a mixing `Gamma`-action would itself be mixing; a nontrivial
finite `Gamma`-action cannot be mixing because an escaping sequence in
the kernel acts identically.  Hence no hidden nonalgebraic finite factor
can supply the desired detector either.

Adding the independent full-support binary channel in R-140 or R-146 does
not change this conclusion: the product action is mixing, its observed
process is a mixing factor, and Proposition 1.1 applies to all bounded
observables of the full observed process.

---

## 4. Where the finite character does occur: the moving Følner diagonal

Let `xi` be the delta orbit vector of R-140,

```text
<S^g xi,S^h xi>=1_(g=h).                              (4.1)
```

Its cyclic subspace is the regular representation `ell^2(Gamma)`.  Fix a
finite character `chi:Gamma->unit circle`, take a Følner sequence `F_N`,
and put

```text
v_N=|F_N|^(-1/2) sum_(a in F_N) chi(a) S^a xi.        (4.2)
```

Then, for every fixed `g`,

```text
||S^g v_N-chi(-g)v_N||_2 ->0,                         (4.3)
```

and the exact correlation kernel is

```text
<v_N,S^g v_N>
 =chi(-g) |F_N intersect (F_N-g)|/|F_N|              (4.4)
```

up to the harmless convention for the sign of `chi`.

Thus the desired finite character exists as an exact eigenvector in a
Hilbert ultrapower.  It does not exist as a fixed standard-space vector.
For every fixed finite `N`, (4.4) vanishes once `g` is outside the finite
difference set `F_N-F_N`; for every fixed `L^2` vector, its regular
coefficient is in `c_0(Gamma)`.  Detecting cocycle values whose size moves
with the tested time therefore requires `N=N(m)->infinity`, i.e. a moving
observable.  Ordinary mixing has no uniform estimate for this diagonal.

This also explains why weak containment is insufficient.  Since `Gamma`
is amenable, finite characters are weakly contained in the regular
representation, but the `c_0` property is not inherited by weakly
contained representations: the regular representation of `Z` is mixing
and weakly contains the trivial representation.

---

## 5. Mixing does not reflect to finite cocycle quotients

The failure is not merely a missing proof; it has an explicit
counterexample within the present fiber class.

### Proposition 5.1 (constant-cocycle counterexample to reflection)

Let `S` be any mixing `Z^s`-action, including the R-140 soft simplex
action, let `g in Z^s` be nonzero, and let `B` be any mixing automorphism.
Take the constant cocycle

```text
c(omega)=g.                                           (5.1)
```

Then

```text
A=B times S^g                                        (5.2)
```

is mixing, whereas for every `L` the finite cocycle extension is

```text
C_L=B times R_(g mod 2^L Z^s)                        (5.3)
```

and is not mixing.

#### Proof

Since `ng->infinity`, mixing of the `Z^s`-action says that the single
automorphism `S^g` is mixing.  Products of two mixing automorphisms are
mixing, proving the first claim.  The rotation in (5.3) is periodic on a
nontrivial finite group.  A nontrivial character of that group has
zero mean and a correlation of modulus one along all iterates, so (5.3)
is not mixing.  QED.

This example also has fixed-atom escape `Q_n=ng` and may use exactly the
delta orbit vector of R-140.  Proposition 4.2 of R-153 separately proves
that its rank-one drift cannot align a full `s`-dimensional simplex.
Accordingly, nonmixing of the dyadic extension is a necessary consequence
of synchronization in R-153 but is not sufficient for synchronization.

No theorem of the form

```text
mixing of B times_c S  => mixing of every finite quotient of c           (5.4)
```

can hold for mixing fibers in general.

---

## 6. Exact relative-factor criterion

Let `H` be a finite quotient of `Gamma`.  The compact cocycle extension

```text
C_H(omega,z)=(B omega,z+c(omega) mod H)               (6.1)
```

is a factor of the original skew over the base only if there is a
measurable map

```text
Phi:Omega times Y -> H                                (6.2)
```

with uniform conditional pushforward and

```text
Phi(B omega,S^(c(omega))y)
 =Phi(omega,y)+c(omega) mod H                         (6.3)
```

almost everywhere.  Conversely, (6.2)--(6.3) define such a factor map.
In character language, (6.3) requires compatible unit-modulus functions
`Z_chi=chi o Phi` satisfying

```text
Z_chi o A=chi(c) Z_chi,
Z_(chi psi)=Z_chi Z_psi.                              (6.4)
```

If (6.3) existed and `C_H` were nonmixing, mixing of `A` would be
contradicted by factor inheritance.  Proposition 5.1 shows that (6.3) is
not a formal consequence of a mixing fiber, a delta vector, or the
cocycle itself.  R-153 supplies a nondecaying coefficient for the twisted
operator

```text
V_chi f=chi(c) f o B,                                 (6.5)
```

but not a solution of the stronger multiplicative transfer equation
(6.4).

Thus an internalization theorem would have to use the simultaneous
Frobenius alignment identities to construct (6.2), or some other fixed
standard-space observable, from their off-diagonal origin.  Replacing that
construction by a module quotient, a weakly contained character, or a
Følner approximate eigenvector would reintroduce the moving-observable
gap.

---

## 7. Audit

1. Every no-detector statement concerns fixed observables.  Moving Følner
   vectors are displayed explicitly and are not passed through mixing.
2. Tensor powers are finite and fixed before the orbit limit.
3. The module factor/subgroup variance in (3.4) is in the correct
   Pontryagin-dual direction.
4. Proposition 5.1 is a counterexample only to quotient reflection, not to
   multiple mixing: R-153's rank lemma makes its simplex capacity zero.
5. The relative-factor equation (6.3) is stronger than the fixed character
   correlation extracted in R-153; no equivalence is asserted.
