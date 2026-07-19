# R-588: relative ES replicas and cancellation of the wrong cocycle

## 0. Proposed mechanism and exact verdict

The nonunit end-charge route leaves a random finite charge channel but no
absolute covariant frame.  A natural attempt is to sample two spin
configurations over the same Edwards--Sokal current.  Any environmental
translation cocycle should cancel in their ratio, apparently leaving a
deterministic finite phase.

The cancellation is exact, but it occurs in a relative self-joining which
need not be ergodic even when the original spin extension is Bernoulli.
Moreover, conditional Haar idempotence says that the ratio has exactly the
same random annihilator fiber as one conditional spin; it does not select a
point or a finite quotient of the end-charge bundle.  Thus no hard-root
contradiction transfers to the original mixing system.

---

## 1. Exact finite ES fiber law

Let `V` and `E` be finite, let `a_e in F_2^V`, and consider the usual
ferromagnetic parity interaction.  Conditional on an open configuration
`eta`, put

```text
W(eta)=span_F2{a_e:eta_e=1},
H(eta)=W(eta)^perp subset F_2^V.                              (1.1)
```

### Proposition 1.1 (conditional Haar law)

In the Edwards--Sokal coupling, the conditional spin law given `eta` is
the uniform measure `m_H` on `H(eta)`.  Hence

```text
E((-1)^(f dot X)|eta)=1_(f in W(eta)).                       (1.2)
```

#### Proof

Every open edge imposes the linear equation `a_e dot X=0`.  All solutions
have the same conditional weight, and their solution set is precisely the
linear group `H(eta)`.  Character orthogonality on this finite group gives
(1.2).  QED.

### Proposition 1.2 (relative-replica idempotence)

Let `X,X'` be conditionally independent with law `m_H`, and put

```text
Z=X+X'.                                                       (1.3)
```

Then, conditional on `eta`,

```text
(X,Z) has law m_H tensor m_H.                                (1.4)
```

In particular `Z` is another conditional ES spin, independent of `X`, and
its character law is again (1.2).

#### Proof

The map `(x,x')->(x,x+x')` is a group automorphism of `H times H`, so it
preserves Haar measure.  QED.

The same statement holds for compact annihilator groups in an infinite
volume disintegration: convolution of Haar measure with itself is Haar,
and the displayed triangular map preserves product Haar.

This identity is stronger than cancellation of an affine frame.  It also
shows why the cancellation gives no hardening: the entire random subgroup
fiber survives unchanged.

---

## 2. What a tail gcd does and does not supply

For a tail with row ideal contained in `(g)`, every tail-only open span
satisfies

```text
W_fin^M(eta) subset (g).                                     (2.1)
```

Consequently its annihilator contains the deterministic finite periodic
group

```text
K_g=(g)^perp.                                                (2.2)
```

Conditional tail-spin Haar measure is invariant under every translation
by `K_g`.  This is only a symmetry.  Bernoulli Haar measure is invariant
under a far larger translation group and is still mixing.

The actual full conditional group is

```text
H(eta)=W_fin(eta)^perp,                                      (2.3)
```

and prefix types need not be divisible by `g`.  Their infinitely many
translates can destroy (2.2) at every distance.  Even in a tail-only
coupling, a canonical quotient map

```text
H(eta) -> K_g                                                (2.4)
```

does not follow from the subgroup inclusion `K_g subset H(eta)`; a finite
subgroup of a compact binary group need not have a measurable equivariant
complement compatible across `eta`.  Such a map is exactly another form of
the missing charge frame.

Relative replication does not create (2.4): Proposition 1.2 replaces one
Haar point of `H(eta)` by another.

---

## 3. A Bernoulli skew-product stress

The more serious obstruction is that a deterministic relative phase is
fully compatible with a mixing marginal.

Let `Y=(Y_n)_(n in Z)` be iid fair signs and let `S` be an independent fair
sign.  Define

```text
R(Y,S)=(sigma Y, S Y_0).                                     (3.1)
```

### Proposition 3.1 (the skew product is Bernoulli)

`R` is measurably conjugate to the fair Bernoulli shift.

#### Proof

Define a two-sided sign process `Z` by

```text
Z_0=S,
Z_(n+1)=Z_nY_n             for every n in Z.                 (3.2)
```

The inverse formula is `Y_n=Z_nZ_(n+1)`.  Haar measure on `(Y,S)` maps to
Haar measure on `Z`: every finite `Z` word is obtained bijectively from one
initial sign and the corresponding increment word.  Equation (3.1) becomes
the shift of `Z`.  QED.

Now take two conditionally independent fiber signs `S_1,S_2` over the same
increment process `Y`.  In their relative product,

```text
C=S_1S_2,
C o (R times_Y R)=C.                                        (3.3)
```

Thus the relative joining has a nonconstant invariant two-point factor,
although each marginal extension is Bernoulli and mixing.  This is exactly
the proposed cocycle cancellation, realized in its strongest possible
form.

The finite-group version is equally explicit.  If

```text
s' = A s + c(Y)                                              (3.4)
```

on a finite vector group, two replicas over the same `Y` have difference

```text
d'=A d.                                                      (3.5)
```

The random cocycle cancels, leaving a deterministic finite periodic factor
in the relative joining.  A sufficiently generating iid cocycle can make
the marginal skew product mixing or Bernoulli.  Therefore deterministic
linear motion of a relative end charge is not a contradiction to marginal
mixing.

---

## 4. Why standard product closure does not repair the problem

If the two spin copies were independent without sharing `eta`, their joint
system would be the Cartesian product of the original mixing system and
would remain mixing.  But then their current frames are independent and no
cocycle cancels.

Sharing `eta` uses the relatively independent joining

```text
int m_(H(eta)) tensor m_(H(eta)) dP(eta),                    (4.1)
```

not the Cartesian product

```text
int m_(H(eta))dP(eta) tensor int m_(H(zeta))dP(zeta).        (4.2)
```

Mixing of a transformation does not imply that every invariant
self-joining is mixing.  The convex mixture of its diagonal and product
joinings is already a general elementary counterexample; Proposition 3.1
gives the precise relative-cocycle version needed here.

Nor is (4.1) known to be an off-diagonal cluster of the one original
transformation along a separated row.  Importing the R-099/R-105 hard-root
exclusion would therefore be circular: those theorems require the missing
one-generator graph provenance, not merely a self-joining with the correct
marginals.

---

## 5. Exact surviving target

Relative ES replication proves the lawful identities

```text
conditional ratio law = conditional spin law,
environmental affine cocycle cancels in a shared-base relative joining.
                                                                    (5.1)
```

To turn them into order descent one would still have to prove at least one
of the following additional assertions:

1. the shared-current relative product (4.1) is an ordinary separated
   off-diagonal cluster of a Cartesian power of the original `T`;
2. a nontrivial relative charge has a fixed measurable image in the
   original spin factor, rather than only in the relative joining;
3. the random annihilator bundle admits a canonical equivariant complement
   (2.4) compatible with all tail deletions.

The Bernoulli skew product refutes assertions 2--3 for general mixing
extensions, and Proposition 1.2 shows that conditional Haar algebra alone
does not imply assertion 1.  Each remaining assertion therefore needs new
off-diagonal/current compatibility and is not supplied by cocycle
cancellation itself.

## 6. Verification artifact

`verify_r588_relative_es_replica.py` checks exact finite annihilator Haar
laws, the triangular Haar automorphism, the Bernoulli increment conjugacy,
the invariant relative sign, and finite-vector affine cocycle cancellation.

**Status:** the shared-current relative-replica mechanism is blocked at
provenance transfer; no order descent is claimed.
