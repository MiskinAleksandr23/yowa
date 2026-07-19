# R-107: almost-everywhere medial quasigroup rectification

**Completion note (R-128).**  The normalizer and commutator gaps recorded in
this historical draft are closed in
`parastrophe_commutator_rectification.md`.  The completion proves
parastrophe--parastrophe interchange by inverse probability-algebra shears
and uses a rowwise product Latin change to obtain genuine independence of
the outer section parameter from the remote rectangle.  The conditional
affine conclusion below is therefore unconditional under Claim 0.1's exact
hypotheses; the detailed no-diagonal audit is in R-128.

## 0. Result and scope

This note investigates the mod-zero qualification left in R-099.  The word
`Latin` below includes genuine measurable divisions; product marginals by
themselves are not enough.

### Claim 0.1 (measured Evans--Toyoda rectification; not proved here)

Let `s>=2`, let `(X,B,mu)` be a standard probability space, and let

```text
F:X^s -> X
```

be measurable.  Assume the following exact mod-zero hypotheses.

1. If `X_1,...,X_s` are iid with law `mu`, then every proper subfamily of
   `(X_1,...,X_s,F(X_1,...,X_s))` has product law.  Equivalently for what is
   used below, every coordinate section of `F` preserves `mu` for almost
   every choice of the other coordinates.
2. For every `i` there is a measurable division map

   ```text
   D_i:X^s -> X,       D_i((x_j)_(j!=i),y),
   ```

   such that

   ```text
   D_i(x_hat_i,F(x_1,...,x_s))=x_i                  (0.1)
   F(x_1,...,D_i(x_hat_i,y),...,x_s)=y              (0.2)
   ```

   for `mu^s`-almost every input in the respective formula.  Thus almost
   every coordinate section is an invertible measure-preserving map modulo
   null sets, not merely a measure-preserving endomorphism.
3. On an iid `s by s` matrix one has the entropic identity

   ```text
   F(F(each row))=F(F(each column))                 (0.3)
   ```

   for `mu^(s^2)`-almost every matrix.

Then there are

* a compact metrizable abelian group `G` with Haar probability `m_G`;
* a mod-zero isomorphism `theta:(X,mu)->(G,m_G)`;
* pairwise commuting continuous automorphisms
  `alpha_1,...,alpha_s` of `G`; and
* a point `c in G`

such that

```text
theta F(x_1,...,x_s)
 =alpha_1 theta(x_1)+...+alpha_s theta(x_s)+c       (0.4)
```

for `mu^s`-almost every input.  In particular, replacing `F` on a null set
by the right side of (0.4) gives a strict continuous medial `s`-quasigroup,
with strict continuous divisions

```text
y, (x_j)_(j!=i) |->
alpha_i^(-1)(y-c-sum_(j!=i) alpha_j x_j).           (0.5)
```

The conclusion includes finite spaces: their atoms necessarily have equal
mass and `G` is finite.  It also shows that arbitrary null-set changes of a
strict affine operation produce no new mod-zero examples.

The proof never substitutes one random variable into two slots of (0.3),
and never inserts a constant into a null section.  It works with coordinate
sections as elements of the Polish group `Aut(X,mu)` and uses only changes
of variables supplied by the division maps.  Those changes preserve the
relevant product measures, so pullback of a conull identity is legitimate.

**Audit status.**  The section-law calculation through compactness of the
common displacement group is valid.  The present argument does not prove
that every coordinate section normalizes that group.  The displayed
four-cell Latin switch plausibly preserves the row and column outputs, but
in (2.4) it preserves the two outer sections while both inner arms generally
change; it does not leave three section factors fixed and does not yield the
claimed arbitrary conjugation identity (2.9).  The all-arity commutator
calculation (2.14) has a
second dependence on the same missing normalizer statement and is only
sketched.  Consequently Claim 0.1, and the asserted closure of the
full-Latin sector, remain unverified in this note.  Sections 2--3 explicitly
separate the proved compact-displacement lemma from the conditional
completion.

## 1. Why the usual pointed proof is not legitimate

For a strict binary medial quasigroup the standard proof chooses a point,
takes a principal isotope with a two-sided identity `e`, and substitutes
`a=d=e` in

```text
(a*b)*(c*d)=(a*c)*(b*d).
```

This proves commutativity and associativity of the isotope.  On an atomless
probability space, however, `(a,b,c,d)=(e,b,c,e)` is carried by a
`mu^4`-null set.  Fubini gives no information there.  The same defect occurs
if one fixes a generic point first and then uses that point twice in a later
identity.  This is the precise diagonal-substitution gap in the previous
R-099 ledger.

The replacement below uses random coordinate sections.  A division change
is a measure-preserving automorphism of a product probability space; unlike
a diagonal map, it is nonsingular and therefore preserves a.e. identities.

## 2. Coordinate sections in the measure algebra

Write `A=Aut(X,mu)` for the group of invertible measure-algebra
automorphisms, with its usual weak Polish topology.  Completion of `B`
causes no problem.  For `1<=i<=s` and
`a=(a_j)_(j!=i) in X^(s-1)` put

```text
L_i(a)x=F(a_1,...,a_(i-1),x,a_(i+1),...,a_s).       (2.1)
```

The marginal hypothesis and (0.1)--(0.2) imply

```text
L_i(a) in A                                            (2.2)
```

for `mu^(s-1)`-almost every `a`.  The map `a |-> L_i(a)` is measurable
modulo null sets as an `A`-valued map.  To see this without selecting point
representatives, take a countable generating algebra `(C_n)` of `B`; all
numbers

```text
mu(L_i(a)^(-1) C_n intersection C_k)
```

are measurable in `a`, and they generate the Borel structure of the weak
topology on `A`.  Let

```text
kappa_i=Law(L_i(A_i)),      A_i~mu^(s-1).             (2.3)
```

These are Borel probabilities on the Polish group `A`.

The next claim is the intended point-free form of the Evans--Toyoda
argument.  The calculation up to the compact group `K` below is rigorous;
the normalizer and commutator conclusions are conditional on the explicitly
identified missing step.

### Claim 2.1 (translation-coset lemma)

Under (0.1)--(0.3), there is a compact metrizable abelian subgroup
`K<=A` with the following properties.

1. The Boolean action of `K` on `(X,mu)` is ergodic.
2. For every `i`, almost every `L_i(a)` normalizes `K`, and all such
   normalizers induce one fixed automorphism `alpha_i` on the homogeneous
   `K`-space.  Two sections with the same `i` differ by an element of `K`.
3. The induced maps are continuous group automorphisms.  Their pairwise
   commutation will then follow directly from (0.3).

#### Proof

Let `(x_pq)_(1<=p,q<=s)` be an iid matrix, put

```text
r_p=F(x_p1,...,x_ps),       c_q=F(x_1q,...,x_sq).
```

Fix two indices `i,j`.  Regard (0.3) as an identity in the single entry
`x_ij`, leaving all other entries random.  The two sides are compositions
of coordinate sections.  Hence, in `A`,

```text
L_i(r_hat_i) L_j(x_i,hat_j)
   =L_j(c_hat_j) L_i(x_hat_i,j)                       (2.4)
```

for `mu^(s^2-1)`-almost every choice of the other entries.  No variable has
been repeated in (2.4).

Condition on the row arm
`b=x_i,hat_j` and the column arm `d=x_hat_i,j`.  The remaining
`(s-1) by (s-1)` block is still product.  Each coordinate of `r_hat_i` is
the image of one independent row under an a.e. measure-preserving section;
the coordinates therefore have product law `mu^(s-1)`.  The same is true
of `c_hat_j`.  Taking the laws of the two sides of (2.4) gives the exact
measure identity

```text
kappa_i delta_(L_j(b))=kappa_j delta_(L_i(d))         (2.5)
```

for almost every `b,d`.  This also applies when `i=j`: after an arm has
been fixed, at least one other coordinate in each affected row or column
is still iid, and its Latin section makes the output have law `mu`.
In particular, varying `b` and then `d` gives

```text
kappa_i=
 kappa_i delta_(L_j(b')L_j(b)^(-1))       (all i,j),  (2.6)
```

and the symmetric formula with `i,j` interchanged.  Integrating (2.4)
before conditioning also gives

```text
kappa_i*kappa_j=kappa_j*kappa_i.                       (2.7)
```

Here convolution and right translation are operations on the genuine
Polish group `A`, so all cancellations in (2.5)--(2.7) are legitimate.

For completeness, the support calculation used next is as follows.  For
each `i`, let `H_i` be generated by the essential support of

```text
L_i(a)L_i(a')^(-1).                                   (2.8)
```

Equation (2.6), including the case `i=j`, says that every `kappa_i` is
right `H_j`-invariant for every `i,j`.  Hence every `kappa_i` is invariant
under

```text
H=<H_1,...,H_s>.                                      (2.11)
```

In (2.4), replace one free entry by
the appropriate division `D_q`.  Here is the exact finite change of
variables.  In a rectangle with distinct rows `p,p'` and columns `q,q'`,
replace `x_pq` by a fresh seed; use division at `(p,q')` to keep row output
`r_p` fixed, division at `(p',q')` to keep column output `c_q'` fixed, and
division at `(p',q)` to keep `r_p'` fixed.  Every other row and column
output is untouched.  The last column output `c_q` is then also unchanged:
the two sides of (0.3) have the same row-output vector and column-output
vectors differing in at most coordinate `q`, so outer Latin cancellation
in coordinate `q` applies.  Keeping the old seed as an auxiliary coordinate
makes this four-cell switch invertible; each step is a coordinate division,
so the switch preserves the augmented product measure.  Thus it is a legal
a.e. substitution, not a diagonal specialization.

The switch itself is a legitimate product-measure change and is useful.
It does **not**, however, prove the next displayed identity.  In (2.4) it
keeps the two outer section parameters fixed, while the row arm and the
column arm generally both change.  Comparing the two equations gives only
an equality between two conjugated inner-section quotients; there are not
three unchanged factors to cancel.  In particular, no argument is given
which places an arbitrary conjugate of every generator (2.8) back in the
same `H_i`.  The required assertion is

```text
L_k(u) H_i L_k(u)^(-1)=H_i.                           (2.9)
```

and remains a theorem-strength missing lemma.  Applying the inverse switch
does not repair the problem: it reverses the change of variables but still
only supplies the same relation between two conjugates.

There is also a short tightness check which forces compactness.  Fix one
`kappa_i`; by (2.6), `kappa_i h=kappa_i` for every `h in H`.  Choose a
compact `C subset A` with `kappa_i(C)>1/2`.  Then `C` and `Ch` meet for
every `h in H`,
so

```text
H subset C^(-1)C.                                    (2.12)
```

The closure `K=closure(H)` is therefore compact.  It is metrizable because
`A` is Polish.  Translation continuity also makes every `kappa_i` right
`K`-invariant.  Thus the common compact displacement group, the
same-coordinate quotient statement, and right invariance of all section
laws are proved without (2.9).

**Conditional continuation.**  If (2.9) is supplied, equations
(2.8)--(2.12) show that each `kappa_i` is Haar measure on one normalizer
coset `K g_i`; equivalently

```text
L_i(a)=k_i(a)g_i,       k_i(a) in K,                 (2.13)
```

and `k_i(a)` has Haar law.  Pairwise quotients of the essential support of
`kappa_i` lie in `K`, so that support lies in one left coset `K g_i`;
right `K`-invariance makes the measure translated Haar.  Formula (2.9),
applied also after an inverse division, says that `g_i` normalizes `K`
(not merely that it conjugates `K` into itself).

Still assuming (2.9), the intended next step is to show that `K` is abelian
rather than merely compact.  Fix two
coordinate positions, keep all other entries as independent random frames,
and vary one coordinate in one section.  Division in that coordinate makes
the varying entry recoverable from the section.  Changes one coordinate at
a time, implemented by the four-cell switch above, generate the same group
`H` as all quotients (2.8).  Use two switches with independent seeds and
apply (2.4) in the two possible orders.  The row and column outputs outside
the selected rectangle agree in both calculations, so the common section
factors cancel.  After (2.13), the remaining identity has the form

```text
A q=q B                                                  (2.14)
```

where `q` has Haar law on `K` and is independent of the two reference
values.  The essential support of the resulting `B`'s generates `H`, and
is therefore dense in `K`.  Thus `qBq^(-1)` is independent of `q`.  Taking
two independent values of `q` shows that every such `B` is central;
density and continuity give

```text
[k,l]=1        for every k,l in K.                    (2.15)
```

For `s=2`, (2.14) can be read more explicitly, conditional on the
normalizer conclusion which makes `phi` below an automorphism.  Without
that conclusion, `q=phi(k_u)` need not have Haar law on all of `K`.
Writing `R_yx=F(x,y)`, (0.3) gives

```text
R_(F(u,v)) R_y=R_(F(y,v)) R_u.                        (2.16)
```

For fixed `u,y`, both `F(u,V)` and `F(y,V)` have law `mu`; hence, with
`kappa=Law(R_Y)`,

```text
kappa=kappa delta_(R_uR_y^(-1)).                      (2.17)
```

Its essential differences generate the same compact `K`.  Comparing
(2.16) with two reference values gives (2.14) as follows.  The map
`y |-> R_y` is essentially injective: if `Y,Y'` are conditionally iid over
`R_Y` and `Z` is independent, then
`F(Z,Y)=F(Z,Y')`, and division in the second coordinate gives `Y=Y'`.
Choose `g` in the support coset and write

```text
R_x=k_x g,             x |-> k_x in K.               (2.18)
```

This is a mod-zero isomorphism from `(X,mu)` to Haar `K`.  Put
`phi=Ad(g)|K`.  Equation (2.16) becomes

```text
k_(F(u,v)) phi(k_y)=k_(F(y,v)) phi(k_u).             (2.19)
```

Writing (2.19) once with reference `y` and once with an independent
reference `z` gives

```text
A q=q B,
A=k_(F(z,v))^(-1)k_(F(y,v)),
q=phi(k_u),
B=phi(k_z^(-1)k_y).                                  (2.20)
```

Under (2.9), `q` is Haar and independent of `(A,B)`, while `B` is Haar.
Therefore
`B` is central almost surely and `K` is abelian.  For `s>2`, freeze no
constants: keep the other `s-2` entries in each relevant row as independent
random frames.  Equation (2.4) is (2.19) with those frames included in the
labels.  Two independent reference values give (2.20); changes of a single
coordinate have differences whose supports generate (2.11).  The draft
then declares every generator central.  It does not give the actual section
labels, the product-space transformation, or the independence calculation
producing `Aq=qB`; this is not yet a proof of (2.15) for `s>2`.

Finally the `K`-action is ergodic.  If `h` is `K`-invariant, take
independent `x,y` and an independent parameter vector `a`.  Choose
`j!=i`, put `z=L_i(a)^(-1)x`, and let `a'` agree with `a` outside coordinate
`j`, with its `j`th coordinate obtained from `D_j` so that
`L_i(a')z=y`.  Conditional on `(a_hat_j,z)`, both the old `j`th parameter
and the output `y` have law `mu`, and the relevant section and division are
inverse measure-preserving maps.  Thus this triangular change is
nonsingular and the division identities give

```text
y=L_i(a')L_i(a)^(-1)x,       L_i(a')L_i(a)^(-1) in K.
```

Therefore `h(x)=h(y)` for `mu^2`-almost every `(x,y)`, and `h` is constant.
This proves ergodicity of the compact displacement action.  It does not
prove (2.9): the assertion that one can conjugate the generators in (2.4)
is precisely the missing step identified above.  Thus the rigorously
established conclusions of this section are compactness, right invariance
of all section laws, same-coordinate displacement, and ergodicity.
Normalization, abelianness, and fixed affine linear parts remain
conditional.

No repeated-variable substitution was used in the proved part.  A complete
rectification proof must still supply (2.9) and the fully quantified
all-arity version of (2.14), rather than treating either as a routine
cancellation in `Aut(X,mu)`.

## 3. Conditional passage from the compact Boolean action to a group coordinate

Assume in this section the unproved normalizer and abelianness conclusions
of Claim 2.1.  The compact metrizable group `K` is locally compact and
second countable.
Mackey's point-realization theorem therefore supplies a Borel spatial model
of its Boolean action.  (The known failure of point realization for some
large non-locally-compact Polish groups is irrelevant: compactness was
proved in (2.12) before point realization was invoked.)

An invariant ergodic probability for a compact group action is supported
on one orbit.  Hence the action is mod-zero isomorphic to

```text
(K/H,m_(K/H))                                           (3.1)
```

for a closed stabilizer `H`.  By (2.15), `K` is abelian, so `H` is normal
and

```text
G=K/H                                                   (3.2)
```

is a compact metrizable abelian group with Haar probability.  This gives a
mod-zero isomorphism `theta:X->G`.

Every `L_i(a)` normalizes the translation action of `G`.  A normalizer of
the translation group is affine: if its conjugation action on translations
is `alpha_i`, then

```text
theta L_i(a) theta^(-1)(x)=alpha_i x+c_i(a).           (3.3)
```

The automorphism `alpha_i` is independent of `a`, is Borel and hence
continuous, and is invertible because `L_i(a)` is.  Pairwise commutation is
not a consequence merely of the abelianness of the translation group; it
is obtained from (0.3) after the affine formula has been derived.

Putting (2.1) into (3.3), for every coordinate `i` we have

```text
theta F(x_1,...,x_s)=alpha_i theta(x_i)+c_i(x_hat_i)  (3.4)
```

almost everywhere.  Comparing (3.4) for `i=1` and `i=2`, conditional
independence of `x_1,x_2` shows that

```text
c_1(x_2,z)-alpha_2 x_2
 =c_2(x_1,z)-alpha_1 x_1=d_12(z)                     (3.5)
```

almost everywhere, where `z=(x_3,...,x_s)`.  Iterating this elementary
Pexider separation gives

```text
theta F(x_1,...,x_s)=sum_i alpha_i theta(x_i)+c       (3.6)
```

for a constant `c in G`.  No constant was inserted into (0.3); `c` appears
only after equality of two functions of conditionally independent random
variables.

Conversely, expanding (0.3) using (3.6), the coefficient of `x_ij` on the
row side is `alpha_i alpha_j` and on the column side is
`alpha_j alpha_i`.  Equality on product Haar measure forces those
continuous homomorphisms to coincide.  This independently audits the
commutation conclusion and completes the *conditional* derivation of Claim
0.1.  It does not fill the gaps in Section 2.

## 4. Adversarial examples and exact necessity of the hypotheses

### 4.1 Noninvertible Latin failure: the doubling map

On the circle with Haar measure,

```text
F(x,y)=x+2y mod 1                                      (4.1)
```

is measurable, preserves Haar in each coordinate, has all proper graph
marginals product, and is exactly medial because the endomorphisms `1` and
`2` commute.  It is not a quasigroup: `y |-> x+2y` is two-to-one and has no
mod-zero two-sided measurable division.  Indeed a conull injectivity set
would meet its translate by `1/2` in a conull set.  Thus (4.1) disproves the
rectification statement if “Latin” is weakened to product marginals only.

More generally, a surjective noninjective endomorphism in any coordinate
gives the same obstruction.  This is why (0.1)--(0.2), rather than only
stochastic invertibility or uniform output, is stated explicitly.

### 4.2 A nonassociative example which is correctly retained

On `Z/3Z`,

```text
F(x,y)=x+2y                                              (4.2)
```

is Latin and medial but not associative.  Here multiplication by `2` is an
automorphism, so (4.2) is exactly of the form (0.4).  The claimed theorem asserts
affineness, not associativity of the original operation.

### 4.3 Null-set modifications

Changing `F` on any `mu^s`-null set, including every repeated-variable
diagonal and all sections through a prescribed atomless point, leaves the
hypotheses and conclusion unchanged.  The proof uses only the `A`-valued
section maps on conull parameter sets.  The strict affine representative is
chosen after the compact group coordinate has been built.

### 4.4 Near-actions and point realization

An arbitrary Boolean action of a non-locally-compact Polish group need not
have a spatial model.  That fact cannot produce a counterexample here:
(2.5)--(2.12) force the displacement group to be compact metrizable.  Only
then is Mackey point realization used.  Ramsay-style “almost homomorphism”
strictification is therefore optional, not an extra hypothesis.

### 4.5 Atoms

If `mu` has an atom, the essentially transitive compact displacement action
makes all atoms have the same mass.  There can consequently be only
finitely many, and there is no nonatomic remainder.  Unconditionally this
gives a finite homogeneous `K`-set.  Identifying it with a finite abelian
group uses the unproved abelianness/normalizer completion.  A nonuniform
finite probability vector or a mixture of atomic and nonatomic parts is
already excluded by the proved transitivity statement.

## 5. Conditional consequence for the R-099 full-Latin sector

The sum-grid theorem of R-099 gives (0.3) for every deterministic graph
cluster, and the full-Latin hypothesis gives (0.1)--(0.2) together with the
proper-product marginals.  If Claim 0.1 is completed, it replaces that cluster
operation mod zero by a strict compact affine medial quasigroup.  The
one-generator compact-algebraic mixing theorem invoked in R-099 then
excludes it as a bad cluster.  At present this remains conditional: the
nonatomic measurable boundary in the exact full-Latin sector is not closed
by this note.

This says nothing about a soft noisy graph/channel, a deterministic graph
without divisions, or a joining which is not a graph.  In particular the
circle doubling example shows that proper product marginals alone do not
promote such a channel to the Latin sector.
