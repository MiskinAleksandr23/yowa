# R-407: adversarial audit of averaged-face direct limits and positive deconditioning

> **R-435 scope correction.**  This note correctly audits the algebraic
> R-405 model under its assumption
> `J_(d,a)^*J_(d,b)=delta_(ab)I` on the full centered spaces.  That
> assumption is not proved for the literal newest-outer faces of the
> one-`T` hierarchy: R-394's cross operators may be nonzero on new-layer
> vectors.  The Hilbert identities have physical restrictions on persistent
> base-word sectors; the full-space direct-limit and Markov constructions
> remain abstract.  The hard and Latin models below remain valid stresses,
> but they do not restore the missing full-space provenance.

## 0. Verdict and exact correction

This note independently checks R-405 after the addition of its canonical
centered partial isometry `V_d` and positive unital extension `V_d^(+)`.
Put

```text
s=r-1>=2.
```

All of the following R-405 formulas are correct under its abstract
full-space orthogonality hypothesis.

```text
K_D canonically isomorphic to H_A^(tensor s),

alpha=r^((1-s)/2)=r^((2-r)/2),
B_[d:1]^*D_[d:1]=alpha^d I,

V_dB_d=D_d,                 ||V_d||=1,

V_d^(+)|_(pure top)=r^(-(s+1)/2)V_d=r^(-r/2)V_d.     (0.1)
```

The hard tensor/noise field is also a valid stress for these finite-level
and direct-limit identities.  It is not a realization of all marked depths
by powers of one fixed mixing transformation, exactly as R-405 states.

Within that abstract model, the necessary correction is interpretive, not
algebraic.  There is no
universal Kadison, Petz, Hellinger, positivity, or unitality theorem forcing
the factor `r^(-r/2)` on one selected response vector.

* The factor is exact for the **selector-free face-generated Markov cone**:
  maps assembled from the abstract model's face conditional expectations, face
  pullbacks, and stochastic mixing of their branches.  At word depth `d`
  this factor is

  ```text
  r^(-d(s+1)/2)=r^(-dr/2).                            (0.2)
  ```

* For an arbitrary state-preserving Markov map, exact norm retention is
  equivalent to a joint deterministic decoder for the selected observable.
  It does not force a decoder in any proper role.
* Such a joint decoder exists in a positive unital multiplicative and
  prefix-coherent form.  On `G=Z/rZ`, the correct diagonal retraction is

  ```text
  phi(b_1,...,b_s)=-sum_i b_i.                        (0.3)
  ```

  The minus sign is essential: since `s=r-1`,
  `phi(a,...,a)=-(r-1)a=a`.  A nontrivial character is sent to a pure
  `s`-role tensor with norm one and zero projection to every proper role
  coalition.

Thus a positive/Petz comparison can retain the top sector, even equivariantly
inside one Bernoulli `T`, if it has access to a joint Latin secret.  What is
not supplied is a measurable selector identifying that secret with the
deterministic address of the physical face ranges in the original bad
off-diagonal hierarchy.  R-409 proves the general forgetful theorem and a
one-`T` alignment stress; R-411 proves the complementary role-local rigidity.
The present note audits R-405 and isolates the Kadison/Petz equality boundary
rather than duplicating those mechanisms.

---

## 1. Direct-limit and angle audit

Let `H_d` be Hilbert spaces with isometries

```text
J_(d,a):H_(d-1)->H_d,       a in [r],
J_(d,a)^*J_(d,b)=1_(a=b)I                                  (1.1)
```

on the centered spaces.  Put `K_d=H_d^(tensor s)` and

```text
A_d=r^(-1/2)sum_aJ_(d,a),
B_d=r^(-1/2)sum_aJ_(d,a)^(tensor s),
D_d=A_d^(tensor s).                                    (1.2)
```

Orthogonality makes all three maps isometries.

### Proposition 1.1 (`K_D` is the tensor direct limit)

If

```text
H_A=indlim(H_d,A_(d+1)),
K_D=indlim(K_d,D_(d+1)),                               (1.3)
```

then the compatible maps

```text
h_1 tensor ... tensor h_s
 |-> i_dh_1 tensor ... tensor i_dh_s                  (1.4)
```

induce a canonical unitary

```text
K_D -> H_A^(tensor s).                                (1.5)
```

#### Proof

Compatibility follows from `D_(d+1)=A_(d+1)^(tensor s)`.  The induced map
is isometric on the algebraic direct-limit union.  A simple tensor in
`H_A^(tensor s)` may have its factors represented at different finite
levels.  Move every factor isometrically to the largest of those levels;
it then lies in the image of one `K_d`.  Such simple tensors are dense, so
the isometry is onto.  QED.

There is no choice of bases or noncanonical separable-Hilbert unitary in this
argument.

### Proposition 1.2 (all angle constants)

At one level,

```text
B_d^*D_d=D_d^*B_d=alpha I,
alpha=r^((1-s)/2).                                    (1.6)
```

At depth `d`, writing `N=r^d`,

```text
B_[d:1]^*D_[d:1]
 =alpha^dI
 =N^((1-s)/2)I
 =r^(-d(r-2)/2)I.                                    (1.7)
```

#### Proof

Expand `D_d` into `r^s` tensor words.  In `B_d^*D_d`, a term survives only
when all `s` labels in the product word equal the one common label.  There
are `r` surviving terms and their common coefficient is
`r^(-(s+1)/2)`.  This gives `r*r^(-(s+1)/2)=alpha`.  The depth formula
follows by inserting the scalar one-level composition successively.  QED.

Equivalently, at word depth `d`,

```text
B_[d]y=N^(-1/2)sum_(u in [r]^d)L_uy,
D_[d]y=N^(-s/2)sum_(v in ([r]^d)^s)M_vy,              (1.8)
```

and only the `N` words `v=(u,...,u)` contribute to their overlap.

---

## 2. The centered partial isometry and its Markov normalization

Suppress the level index and write

```text
L_a=J_a^(tensor s),
M_a=J_a tensor A^(tensor(s-1)),
V=sum_a M_aL_a^*.                                    (2.1)
```

### Proposition 2.1 (the R-405 partial isometry is exact)

The families `(L_a)` and `(M_a)` have mutually orthogonal isometric ranges.
Consequently `V` is a norm-one partial isometry and

```text
VB=D.                                                 (2.2)
```

#### Proof

Orthogonality of the `L_a` is the tensor power of (1.1).  The first tensor
coordinate makes the ranges of distinct `M_a` orthogonal, and `A` is an
isometry.  Hence

```text
V^*V=sum_aL_aL_a^*,        VV^*=sum_aM_aM_a^*.       (2.3)
```

Finally,

```text
VB=r^(-1/2)sum_aM_a
  =(r^(-1/2)sum_aJ_a) tensor A^(tensor(s-1))=D.       (2.4)
```

QED.

This proves that bounded Hilbert comparison alone does not attenuate the
response.

Now use the full uncentered probability `L2` spaces.  Every `J_a` is a
unital pullback and `J_a^*` is its conditional expectation.  Thus

```text
A1=sqrt(r)1.                                         (2.5)
```

The same formal expression (2.1) is positive but sends

```text
1 |-> r*r^((s-1)/2)1=r^((s+1)/2)1.                  (2.6)
```

Put

```text
P=r^(-1)sum_bJ_b=r^(-1/2)A                           (2.7)
```

on the uncentered spaces and define

```text
V^(+)=r^(-1)sum_a
 [J_a tensor P^(tensor(s-1))](J_a^*)^(tensor s).     (2.8)
```

### Proposition 2.2 (positivity, unitality, and the exact top factor)

`V^(+)` is positive, unital, integral preserving, and contractive on every
`L^p`, `1<=p<=infinity`.  On the pure centered tensor sector,

```text
V^(+)=r^(-(s+1)/2)V=r^(-r/2)V,                       (2.9)
```

and therefore

```text
V^(+)B=r^(-(s+1)/2)D.                                (2.10)
```

#### Proof

Each summand in (2.8) is a conditional expectation followed by probability
pullbacks and hence is a state-preserving Markov map.  Their average is
again Markov.  On centered inputs `P=r^(-1/2)A`; substituting this into
(2.8) gives

```text
r^(-1)r^(-(s-1)/2)V=r^(-(s+1)/2)V.                  (2.11)
```

Use Proposition 2.1 for (2.10).  QED.

At depth `d`, these four coefficients must be kept distinct:

| comparison | exact coefficient, `N=r^d` |
|---|---:|
| literal common/product overlap | `N^(-(s-1)/2)` |
| centered partial isometry | `1` |
| selector-free abstract Markov lift | `N^(-(s+1)/2)` |
| external Latin multiplicative lift | `1` |

The first and third differ by the factor `N^(-1)`.  R-411's role-local
matrix coefficient is the first number; R-405's `V^(+)` and R-409's
forgetful channel give the third.  There is no normalization discrepancy.

---

## 3. Exact selector-free Markov-cone theorem

The one-level calculation has an all-depth form.  Let

```text
W_d=[r]^d,             N=|W_d|=r^d,
L_u=J_u^(tensor s),
M_v=J_(v_1) tensor ... tensor J_(v_s).               (3.1)
```

Let `kappa(u|v)` be any stochastic kernel from `W_d^s` to `W_d`, and put

```text
K_(d,kappa)
 =N^(-s)sum_(v in W_d^s)sum_(u in W_d)
    kappa(u|v)M_vL_u^*.                              (3.2)
```

### Theorem 3.1 (selector-free attenuation)

`K_(d,kappa)` is a state-preserving positive unital contraction and, for
every pure centered payload `y`,

```text
K_(d,kappa)B_[d]y
 =N^(-(s+1)/2)D_[d]y
 =r^(-dr/2)D_[d]y.                                  (3.3)
```

The result is independent of `kappa`.

#### Proof

Each `M_vL_u^*` is a Markov map.  The weights in (3.2) sum to one because
`sum_u kappa(u|v)=1` for each of the `N^s` output words.  On the pure top
sector, word orthogonality gives

```text
L_u^*L_w=1_(u=w)I.                                   (3.4)
```

Therefore

```text
K_(d,kappa)B_[d]y
 =N^(-s-1/2)sum_vsum_u kappa(u|v)M_vy
 =N^(-s-1/2)sum_vM_vy
 =N^(-(s+1)/2)D_[d]y.                               (3.5)
```

QED.

For `d=1`, R-405's map (2.8) is exactly Theorem 3.1 with

```text
kappa(a|v_1,...,v_s)=1_(a=v_1).                      (3.6)
```

Indeed, expanding the `s-1` copies of `P` in (2.8) gives coefficient
`r^(-s)` on every such word.  Iterating the one-level factor gives
`r^(-d(s+1)/2)`, exactly (3.3).  Taking instead
`kappa(u|v)=1_(u=phi_d(v))` for the Latin map of Section 5 gives the same
loss **after the external label has been forgotten**.

This is the strongest exact no-go licensed by the abstract model's face operations.
It is not a theorem about every positive map on the ambient probability
algebra.  Such a theorem would be false.

---

## 4. Kadison/Petz equality for one selected response

The correct general replacement for a universal attenuation claim is an
exact decoder theorem.

### Theorem 4.1 (Markov norm retention equals joint decoding)

Let `(X,mu)` and `(Y,nu)` be standard probability spaces and let

```text
S:L^infinity(X)->L^infinity(Y)                        (4.1)
```

be positive, unital, and state preserving.  Let `K_y(dx)` be its Markov
kernel, so `Sf(y)=int f(x)K_y(dx)`.  For every real `f in L^2(mu)`,

```text
||f||_2^2-||Sf||_2^2
 =int_Y Var_(K_y)(f)dnu(y).                           (4.2)
```

Consequently, `||Sf||_2=||f||_2` iff `f` is `K_y`-almost surely constant
for `nu`-almost every `y`.  Equivalently, in the coupling

```text
lambda(dy,dx)=nu(dy)K_y(dx),                          (4.3)
```

there is a measurable `g(y)` such that

```text
f(x)=g(y)       lambda-a.s.                           (4.4)
```

#### Proof

State preservation and the kernel formula give

```text
||f||_2^2-||Sf||_2^2
 =int_Y [S(f^2)-(Sf)^2]dnu
 =int_Y Var_(K_y)(f)dnu.                             (4.5)
```

The integrand is nonnegative; it vanishes exactly when `f` is constant on
the corresponding conditional kernel.  Standardness makes the constant a
measurable function of `y`.  QED.

This is Kadison equality in the commutative probability setting.  It uses
neither an abstract Hilbert unitary nor a uniform-integrability assumption.
For a sign `f in {+-1}` with `||f||_2=1`, put `m=Sf` and decode by
`g=sign(m)`.  If

```text
delta=1-||Sf||_2^2,                                  (4.6)
```

then the exact Bayes error is

```text
P_lambda(f!=g)=(1/2)int(1-|m|)dnu<=delta/2.           (4.7)
```

In particular, `||Sf||_2>=1-epsilon` gives decoding error at most
`epsilon`.  Thus even approximate norm retention creates a quantitative
**joint** decoder.

Theorem 4.1 does not put `g` in a proper-role algebra.  If `Y=Y_1 times
... times Y_s`, it is consistent with

```text
E(g|Y_I)=0                 for every proper I.        (4.8)
```

Such a decoder is an exact pure-top secret.  Hence Kadison equality alone
does not lower arity.

For a state-preserving factor map, its Koopman pullback and conditional
expectation form the commutative Bayes/Petz adjoint pair.  Theorem 4.1 says
that a selected observable is retained precisely when it lies in the
corresponding sufficient/multiplicative domain.  This statement concerns
the selected observable; it does not assert recovery of the whole diagonal
law relative to the product law.

---

## 5. External Latin counterstress and the sign audit

Let `G=Z/rZ`, `s=r-1`, and define

```text
phi:G^s->G,          phi(b_1,...,b_s)=-sum_i b_i.     (5.1)
```

### Proposition 5.1 (nonattenuating positive top decoder)

The map `phi` is Haar preserving, every one-role section is a bijection,
and

```text
phi(a,...,a)=a.                                      (5.2)
```

Its Koopman pullback

```text
U_phi f=f o phi                                      (5.3)
```

is positive, unital, multiplicative, state preserving, and isometric on
every `L^p`.  For a nontrivial character `chi` of `G`,

```text
U_phi chi(b_1,...,b_s)
 =product_(i=1)^s conjugate(chi(b_i)).                (5.4)
```

This vector has norm one and conditional expectation zero on every proper
role coalition.

#### Proof

The sum of independent Haar variables is Haar and negation preserves Haar.
Fixing all but one coordinate leaves the coefficient `-1`, a unit in
`Z/rZ`, so every section is bijective.  On the diagonal,

```text
phi(a,...,a)=-(r-1)a=a mod r,                         (5.5)
```

which is why the minus sign in (5.1) cannot be omitted.  Pullback by a
measure-preserving map has all the asserted Markov and multiplicative
properties.  Equation (5.4) is the character identity.  If any role is
unobserved, its centered Haar character averages to zero.  QED.

Apply `phi` coordinatewise to `G^d`.  The maps are prefix coherent, retain
the selected character at every depth, and satisfy the diagonal retraction
identity word by word.

There is also a literal one-`T` version.  On the Bernoulli shift

```text
(G^s)^Z,       T=left shift,                          (5.6)
```

put `A_n=phi(B_(1,n),...,B_(s,n))`.  The factor map `B |-> A` commutes with
this one `T`; the system is mixing of all orders.  The selected character
of `A_0` pulls back to the pure top product in (5.4), while every proper
role coalition is independent of it.  Thus positivity, Petz sufficiency,
`T`-equivariance, prefix coherence, and absence of proper leakage can all
coexist with exact top norm retention.

This is not a counterexample to multiple mixing.  The Bernoulli system has
no bad separated row, and its secret `A` is not the deterministic address
of a certified physical face range.  It is the exact adversarial stress
showing what a proposed one-`T` positivity theorem must additionally use.
The full external-label and physical-forgetting calculations are R-409;
the role-local versus joint distinction is R-411.

---

## 6. Hellinger and literal Petz comparisons

At word depth `d`, with `N=r^d`, the diagonal and product label laws obey

```text
q=p(.|E),
p(E)=N^(-(s-1)),
dq/dp=N^(s-1)1_E.                                    (6.1)
```

Their Hellinger affinity is

```text
Aff(q,p)=N^(-(s-1)/2)=alpha^d.                       (6.2)
```

The density-based Hellinger embedding

```text
f |-> sqrt(dq/dp)f                                   (6.3)
```

is isometric from `L^2(q)` to `L^2(p)`, but it sends `1` to the unbounded
spike `N^((s-1)/2)1_E`; it is not unital, and its `L^infinity` norm diverges
with depth.  The unrenormalized identity comparison has coefficient (6.2).
This is exactly the singularity audited in R-405.

The Latin map does not contradict (6.2).  It changes the comparison by
retracting an independent word tuple through `phi`; a Markov channel may
increase Hellinger affinity.  Its Bayes/Petz adjoint pair is relative to the
Haar factor `phi`, not a recovery of the two-state experiment `(q,p)` on the
same word space.  In fact `phi_*q=phi_*p=Haar`, so that channel discards the
diagonal-versus-product likelihood ratio entirely while preserving the
selected secret character.

Therefore literal density/Petz deconditioning of (6.1) has the R-405
Hellinger loss or an unbounded density, but a different sufficient statistic
can retain one top observable.  No uniform-integrability premise is needed
for either conclusion.

---

## 7. Hard-stress audit

The finite Hilbert stress can be written without any probability-limit
ambiguity.  Let `E=l2([r])`, let `H_0` be nonzero, and put

```text
H_d=E^(tensor d) tensor H_0,
J_(d,a)h=e_a tensor h.                               (7.1)
```

Choose any nonzero contraction `C_0:H_0->H_0^(tensor s)` and define on
word basis vectors

```text
C_d(e_w tensor h)=e_w^(tensor s) tensor C_0h,         (7.2)
```

with the natural tensor reordering.  Then `C_d` is a contraction and both
forward and adjoint face identities hold.  All calculations in Sections
1--3 are literal finite-matrix calculations in this model, and
`||C_0h||>0` survives the `B`-direct limit.

R-394's hard tensor/noise field upgrades this matrix model to actual finite
probability laws: it has orthogonal centered complete faces, nonzero pure-top
response, projective laws, and both forward and adjoint face channels on
full `L^2`.  Hence the direct-limit, partial-isometry, and positive-extension
ledgers pass a genuine probability stress.  What R-394 does not provide is
a sequence of marked face arrows that are all powers of one fixed mixing
`Z`-automorphism.  The stress therefore validates the algebra and blocks an
abstract positivity argument; it is not a one-`T` counterexample.

R-409's Bernoulli construction supplies one fixed all-orders-mixing `T` for
its positive-alignment stress, but deliberately has no persistent bad row.
Together the two stresses separate the missing datum precisely: it is the
off-diagonal fixed-row provenance, not positivity, standardness, finite
probability realization, or `T`-equivariance in isolation.

---

## 8. Exact frontier after the audit

The following conclusions are now audited independently.

1. `K_D=H_A^(tensor s)`, the `alpha^d` angle, `V_dB_d=D_d`, and the
   `r^(-r/2)` action of `V_d^(+)` are correct.
2. The canonical positive extension is the `d=1` instance of the exact
   selector-free Markov-cone theorem.  Its all-depth coefficient is
   `r^(-dr/2)`.
3. No general Kadison or Petz argument improves this to a universal no-go.
   Norm retention forces a joint decoder, with the quantitative sign error
   bound (4.7), but joint pure-top decoding need not leak to a proper role.
4. The correctly signed Latin map `phi=-sum` is a positive multiplicative,
   prefix-coherent, one-`T`-equivariant counterstress retaining the top
   sector.  External labels or an abstract joint secret are not physical
   face selectors.
5. Literal Hellinger/density comparison of diagonal and product laws loses
   `alpha^d` or pays an unbounded density.  The Latin map evades this only by
   changing the sufficient statistic, not by making those laws contiguous.

Accordingly the missing one-`T` statement is narrower than “find a positive
comparison.”  It must prove that every comparison actually generated by the
bad off-diagonal face arrows belongs to the selector-free or role-local
class, or else construct a coherent measurable joint selector which
identifies physical face ranges and then use that selector for arity descent.
R-409 and R-411 prove the two exact comparison theorems on either side of
this boundary.  The face identities, hard stress, abstract direct limits,
Kadison equality, and Hellinger singularity do not decide which side the
original one-`T` hierarchy occupies.

**Corrected status.**  Completed adversarial audit of the abstract R-405
orthogonal-face model.  Its positivity, decoder, Hellinger, and Latin
boundaries survive; full-space realization by the original one-`T` outer
faces is not established.  No unrestricted order descent and no
fixed-mixing counterexample are claimed.
