# R-565: simultaneous all-cut Fredholm corners and the controlled-cycle wall

## 0. Question and verdict

Let `r>=3` be the least failed mixing order, and pass to an ordered bad row

```text
t_0(m)<t_1(m)<...<t_(r-1)(m),
min_(i!=j)|t_i(m)-t_j(m)|->infinity.                           (0.1)
```

R-561 extracts one almost biorthogonal prefix/suffix pair whose multiplier
compression is `rho I+S_1`.  This report performs the extraction on one
common thinning for **every** linear prefix/suffix cut and asks whether the
nested cuts compose to a Fredholm cycle, compact commutator, determinant,
or exterior-power contradiction.

The simultaneous extraction is valid and stronger than a finite collection
of unrelated R-561 applications.  Choose one interior temporal role `a`,
normalize `t_a(m)=0`, and use centered real signs.  For every cut
`c=0,...,r-2`, let `L_(c,m)` and `R_(c,m)` be the full prefix and suffix
products.  Both are weakly null, including the two endpoint cuts, because
the fixed anchor side still contains a moving centered role.

On the cut-coordinate space `C^(r-1)`, let `E_a` exchange the adjacent cut
labels `a-1,a` and vanish on the others.  One common gliding-hump thinning
and Gram normalization gives isometries

```text
V,W: K=ell2(N) tensor C^(r-1) -> L2(mu)                         (0.2)
```

such that, modulo trace class, every fixed multiplier `M_f` in a prescribed
separable algebra has the exact finite cut matrices

```text
V^*M_fV =W^*M_fW
 =tau(f)I+tau(fF_a)E_a,                                       (0.3)

W^*M_fV
 =lambda(f)I+lambda(fF_a)E_a.                                 (0.4)
```

Each displayed finite matrix is tensored with `I_(ell2)`.  Here

```text
tau(f)=integral f dmu,
lambda(f)=integral f p dmu,
product_i U^(t_i(m))F_i ->p weak-star.                         (0.5)
```

If the bad correlation tends to `rho!=0`, then

```text
lambda(1)=rho,                 lambda(F_a)=0.                  (0.6)
```

Thus the identity cross-corner is `rho I+S_1` simultaneously on all cuts,
and has Fredholm index zero.  The anchor multiplier gives one legitimate
local edge, `rho E_a+S_1`.  This is the strongest valid all-cut theorem.

There is no type-correct global cycle.  Adjacent columns obey

```text
L_(c+1,m)=Z_(c+1,m)L_(c,m),
R_(c,m)=Z_(c+1,m)R_(c+1,m),                                  (0.7)
```

where `Z_(j,m)=U^(t_j(m)-t_a(m))F_j`.  Only the edge `j=a` is multiplication
by one fixed function.  Every other edge is the controlled multiplier

```text
M_(Z_(j,m))
 =U^(t_j(m)-t_a(m)) M_(F_j) U^(-t_j(m)+t_a(m)),                (0.8)
```

whose exponent depends on the row label `m`.  It is not one operator on
`L2(mu)` which can be inserted between the synthesis maps.  The natural
fixed-ambient bridge between different cuts is trace class; the unitary
row-label identification is external and has no Koopman provenance.

Even granting the controlled direct-sum multipliers does not repair the
cycle.  Ambient coordinate multipliers commute, but their compression to
the path of prefix cuts has adjacent edge flips `E_j` with

```text
[E_j,E_(j+1)]
 =|j-1><j+1|-|j+1><j-1|.                                    (0.9)
```

After tensoring with `I_(ell2)`, this commutator is noncompact with essential
norm one.  The missing Boolean-square vertices are exactly the leakage.

Passing to the full Boolean cube restores commutativity only on a tagged
enlargement which includes the empty and full coalitions.  Those two
coalitions are not weak-null Riesz sequences in the original `L2(mu)`.
On the tagged cube the cross-corner is merely `rho I`; its supertrace is
`rho(1-1)^(r-1)=0`, its even/odd superdeterminant is one, and every square
has trivial holonomy.  The XOR model realizes this exactly.

Consequently:

* simultaneous all-cut Fredholm extraction: **proved**;
* one genuine fixed local anchor edge: **proved**;
* compact commutator, nonzero Fredholm index, determinant sign, or exterior
  contradiction: **refuted from the available identities**;
* first invalid step: replacing the controlled row-dependent multiplier in
  (0.8), or an external label bridge, by one fixed ambient Koopman/multiplier
  operator.

No order descent or unrestricted multiple-mixing conclusion is claimed.

---

## 1. Sign reduction and the interior-anchor chart

Put `s=r-1`.  Exact conditional sign lifting on a Bernoulli extension lets
us assume centered real signs

```text
F_0,...,F_s in {-1,1}                                        (1.1)
```

without changing any row moment.  The product extension preserves every
already known mixing order.  Thus a contradiction on the extension would
also contradict the assumed least-order failure.

Choose an interior index

```text
1<=a<=s-1                                                     (1.2)
```

and translate every row by `-t_a(m)`.  Write

```text
n_i(m)=t_i(m)-t_a(m),
Z_(i,m)=U^(n_i(m))F_i,
n_a(m)=0,                 Z_(a,m)=F_a.                         (1.3)
```

The translated times remain pairwise separated except for the fixed anchor.
The bad top word is

```text
Q_m=product_(i=0)^s Z_(i,m),
integral Q_m dmu ->rho!=0.                                   (1.4)
```

After a subsequence, compact metrizability of the bounded weak-star ball on
a standard probability space gives

```text
Q_m ->p                       weak-star in L-infinity.          (1.5)
```

Define `tau` and `lambda` by (0.5).  Then `lambda(1)=rho`.
Moreover

```text
lambda(F_a)
 =lim_m integral product_(i!=a)Z_(i,m)dmu=0,                  (1.6)
```

because this is a separated correlation of `s=r-1` centered functions, an
already known mixing order.

For every linear cut `c=0,...,s-1`, set

```text
L_(c,m)=product_(i<=c)Z_(i,m),
R_(c,m)=product_(i>c)Z_(i,m).                                 (1.7)
```

Each side contains at least one moving role.  At the endpoint cut `c=0`,
the prefix is the moving role `0`; at `c=s-1`, the suffix is the moving role
`s`.  If a side contains the fixed anchor, it also contains a moving role
because the anchor is interior.

### Lemma 1.1 (all cut blocks are weakly null)

For every cut `c`, both sequences `(L_(c,m))_m` and `(R_(c,m))_m` converge
weakly to zero in `L2` and weak-star to zero in `L-infinity`.

#### Proof

Pair one block with a fixed `L1` test and approximate that test by a bounded
function.  Cluster the fixed anchor into the test when it occurs.  The
remaining block contains between one and `s-1` separated moving centered
roles.  Including the fixed test gives a correlation of order at most
`s=r-1`, so lower-order mixing factors it.  One moving centered factor has
mean zero.  Uniform boundedness extends from bounded to `L1` tests.  QED.

The interior anchor is not cosmetic.  Anchoring at an endpoint makes one
endpoint prefix or suffix a fixed function repeated at every row label, so
it cannot be a Riesz sequence.  One may omit that cut, or use the interior
chart above.

## 2. Exact finite cut matrices before thinning

Let `d=s=r-1` and identify the cut label set with `{0,...,d-1}`.  Define

```text
E_a=|a-1><a|+|a><a-1|               on C^d.                    (2.1)
```

It exchanges the two cuts immediately before and after the fixed anchor and
is zero on the orthogonal complement.  It is a local flip, not the identity
on all cut labels.

For a fixed bounded multiplier `f`, sign cancellation and lower-order
mixing give the same-row limits

```text
lim_m <L_(c,m),M_f L_(e,m)>
 =tau(f)1_(c=e)+tau(fF_a)1_({c,e}={a-1,a}),                    (2.2)

lim_m <R_(c,m),M_f R_(e,m)>
 =tau(f)1_(c=e)+tau(fF_a)1_({c,e}={a-1,a}),                    (2.3)

lim_m <R_(e,m),M_f L_(c,m)>
 =lambda(f)1_(c=e)+lambda(fF_a)1_({c,e}={a-1,a}).              (2.4)
```

For example, two adjacent prefixes normally differ by the one moving role
`Z_(c+1,m)` and their coefficient vanishes.  The exceptional pair
`c=a-1,e=a` differs only by `F_a`, which is fixed, giving `tau(fF_a)`.

For the cross term at equal cuts, `L_(c,m)R_(c,m)=Q_m`, giving
`lambda(f)`.  At the exceptional anchor pair the product is `F_aQ_m`,
giving `lambda(fF_a)`.  Every other symmetric difference leaves a nonempty
proper set of moving roles; after adjoining `f`, lower-order mixing gives
zero.

These computations are why one cannot simply declare all cut families
orthogonal for every multiplier.  They are orthonormal for `f=1`, since
`tau(F_a)=0`, but the fixed anchor multiplier records one horizontal edge.

## 3. Common-thinning all-cut theorem

### Theorem 3.1 (simultaneous trace-class normal form)

Let `A` be a prescribed countable unital star algebra of bounded fixed
multipliers containing `1,F_a`.  For every `epsilon>0`, there is one common
subsequence of the bad rows and synthesis maps

```text
X,Y:ell2(N) tensor C^d ->L2(mu),
X(e_m tensor e_c)=L_(c,m),
Y(e_m tensor e_c)=R_(c,m),                                  (3.1)
```

such that

```text
||X^*X-I||_(S1)+||Y^*Y-I||_(S1)<epsilon,                     (3.2)
```

and, for every `f in A`,

```text
X^*M_fX-[tau(f)I_d+tau(fF_a)E_a] tensor I_(ell2) in S_1,
Y^*M_fY-[tau(f)I_d+tau(fF_a)E_a] tensor I_(ell2) in S_1,
Y^*M_fX-[lambda(f)I_d+lambda(fF_a)E_a] tensor I_(ell2) in S_1. (3.3)
```

The trace norms for any prescribed finite part of `A` can be made below
`epsilon` simultaneously.

#### Proof

Lemma 1.1 makes all `2d` column sequences weakly null.  For a new row and
each previously selected row, every Gram or multiplier coefficient against
a fixed old vector tends to zero.  Equations (2.2)--(2.4) give all
synchronized diagonal targets.

Enumerate `A`.  Recursively select row `m_j` so every new off-diagonal
entry involving the first `j` multipliers and an earlier selected row is
bounded by a summable tolerance, and every new diagonal differs from its
target by a summable tolerance.  There are only finitely many cut pairs at
each step.  The resulting error matrices have absolutely summable entries,
hence are trace class.  Choose the total tolerance below `epsilon`.  QED.

Gram normalization gives isometries

```text
V=X(X^*X)^(-1/2),             W=Y(Y^*Y)^(-1/2),               (3.4)
```

with the same formulas modulo `S_1`.  In the Calkin algebra of
`K=ell2 tensor C^d`,

```text
[V^*M_fV]=[W^*M_fW]
 =[tau(f)I_d+tau(fF_a)E_a] tensor 1,                           (3.5)

[W^*M_fV]
 =[lambda(f)I_d+lambda(fF_a)E_a] tensor 1.                    (3.6)
```

At the identity multiplier,

```text
W^*V=rho I_K+S_1.                                             (3.7)
```

For `rho!=0`, this is Fredholm of index zero.  All cuts have amplified the
same scalar Fredholm corner; no label successor or winding number has
appeared.

At the anchor multiplier,

```text
[V^*M_(F_a)V]=[W^*M_(F_a)W]=E_a tensor1,
[W^*M_(F_a)V]=rho E_a tensor1.                                (3.8)
```

The second formula uses (0.6) and `F_a^2=1`.  On the two-dimensional cut
subspace spanned by `a-1,a`, this is a legitimate local Fredholm flip.  On
all cut labels `E_a` has a kernel, so it is not a global Fredholm cycle.

## 4. Exact nested relations and the first type error

For `j=c+1`, multiplication by the role sign gives the pointwise identities

```text
M_(Z_(j,m))L_(c,m)=L_(c+1,m),
M_(Z_(j,m))R_(c+1,m)=R_(c,m).                                (4.1)
```

At `j=a`, `Z_(a,m)=F_a` is fixed.  Equation (4.1) then produces exactly the
fixed edge (3.8).  At every other edge,

```text
M_(Z_(j,m))
 =U^(n_j(m))M_(F_j)U^(-n_j(m))                                (4.2)
```

depends on `m`.

The tempting notation

```text
X_(c+1)=M_(Z_j)X_c                                           (4.3)
```

is therefore undefined: the `m`th column in (4.3) asks for a different
ambient operator.  One may define a matrix column by column, but its adjoint
and product are not compressions of one operator on `L2(mu)`.  In
particular, Koopman covariance in (4.2) does not permit moving `n_j(m)`
outside the synthesis map.

The types expose the failed cyclic composition.  A matching Fredholm corner

```text
A_c=W_c^*V_c: K_c^L ->K_c^R                                 (4.4)
```

cannot feed `A_(c+1)` without a bridge

```text
B_c:K_c^R ->K_(c+1)^L.                                      (4.5)
```

The natural fixed-ambient bridge `V_(c+1)^*W_c` is trace class by (3.6) at
offmatching cuts.  A product containing it is compact, not Fredholm.  The
row-label map `e_m->e_m` is a unitary bridge, but it is external to
`L2(mu)` and is realized physically only by an `m`-dependent word such as
(4.2).  Using it produces a scalar product `rho^k I+S_1` of index zero, but
that product has no fixed-Koopman interpretation.

### 4.1 Fixed crossed-product bridges vanish

The common thinning can be strengthened for a prescribed separable algebra
generated by fixed multipliers and fixed Koopman powers.  If `c!=e`, the
pair is not the exceptional anchor edge `{c,e}={a-1,a}`, and `B` is a
finite sum of terms `M_fU^q` with fixed `q`, then

```text
V_e^*BV_c in K(ell2),              W_e^*BW_c in K(ell2).       (4.6)
```

For the synchronized diagonal coefficient, equal roles at times separated
by the fixed `q` form fixed local clusters.  The interval between distinct
cuts leaves at least one unpaired moving centered role, so lower-order
mixing makes the coefficient tend to zero.  Gliding-hump thinning makes the
whole matrix trace class.  Norm closure extends compactness to the chosen
separable crossed-product algebra.

At the exceptional anchor edge, fixed multiplication by `F_a` gives the
noncompact flip (3.8); this is the one legitimate fixed transition already
retained in the theorem.  Formula (4.6) concerns every other edge needed
to close the ordered cycle.

Thus no fixed operator in that algebra implements the unitary cut successor
modulo compacts.  The actual controlled multiplier evades (4.6) precisely
because its Koopman exponent moves with `m`.

## 5. Controlled direct sums and noncompact compression leakage

There is a legitimate space on which all moving multipliers coexist.  Put

```text
H_hat=direct_sum_(m>=1)L2(mu),
G_j=direct_sum_m M_(Z_(j,m)).                                  (5.1)
```

Every `G_j` is a selfadjoint unitary, and the `G_j` commute because they are
fiberwise multiplication operators.  The column maps

```text
L_hat_c e_m=e_m tensor L_(c,m),
R_hat_c e_m=e_m tensor R_(c,m)                                (5.2)
```

are isometries and satisfy the nested relations exactly.  This tagged
bundle is not the original Koopman representation: `G_j` is not one power
of `I tensor U`, and the map which forgets the tag and sums the fibers is
not a bounded intertwiner on all of `H_hat`.

Even on `H_hat`, compression destroys the hoped-for commutativity.  On the
finite cut space, define the path-edge compression

```text
E_j=|j-1><j|+|j><j-1|.                                       (5.3)
```

For adjacent edges,

```text
E_jE_(j+1)=|j-1><j+1|,
E_(j+1)E_j=|j+1><j-1|,                                      (5.4)

[E_j,E_(j+1)]
 =|j-1><j+1|-|j+1><j-1|.                                    (5.5)
```

The two rank-one arrows in (5.5) have orthogonal source and range.  After
tensoring with the infinite row identity, the commutator has essential norm
one and is not compact.

If `P` projects a full Boolean subset space onto the prefix path, the exact
leakage identity for commuting multipliers `M,N` is

```text
[PMP,PNP]
 =PN(I-P)MP-PM(I-P)NP.                                      (5.6)
```

The omitted square vertices carry (5.5).  Commutativity before compression
therefore gives a noncompact leakage operator, not a compact commutator.

## 6. Full Boolean cube, grading, and why the repair is empty

Let `J={0,...,s} setminus {a}` be the `s=r-1` moving roles and let the full
cut-label space be

```text
C_cube=ell2(P(J)).                                             (6.1)
```

Coordinate toggles

```text
T_j e_A=e_(A symmetric_difference {j})                         (6.2)
```

are commuting selfadjoint unitaries.  On the tagged bundle, every coalition
has an isometric row-label copy, including `A=empty` and `A=J`, so the
controlled multipliers implement (6.2) exactly.  The path leakage vanishes.

In the original `L2(mu)`, however, the empty-coalition columns are all the
same constant `1`, and the full-coalition columns are the complete moving
word with a nontrivial weak limit.  Neither family supplies the weak-null
Riesz sequence required by Theorem 3.1.  Projecting to nonempty proper
coalitions removes these invalid vertices, but coordinate toggles again
leave the subspace and (5.6) returns.

The full cube also carries no hidden graded invariant.  In the XOR stress
of Section 8, put

```text
L_(A,m)=product_(j in A)X_(j,m),
R_(A,m)=product_(j in J setminus A)X_(j,m).
```

Then the anchor-multiplier cross-corner is exactly

```text
E[R_(B,m)F_aL_(A,m)]=rho 1_(A=B),
rho I_(C_cube) tensor I_(ell2).                               (6.3)
```

Grade by coalition parity.  Since the even and odd subspaces both have
dimension `2^(s-1)`,

```text
Str(rho I)=rho sum_(A subset J)(-1)^|A|
          =rho(1-1)^s=0,                                     (6.4)

Sdet(rho I)=rho^(2^(s-1))/rho^(2^(s-1))=1                    (6.5)
```

when `rho!=0`.  Around every Boolean square,

```text
T_iT_jT_iT_j=I.                                               (6.6)
```

Thus the full cube eliminates leakage by making the connection flat and
contractible; it does not leave `rho` on a top cohomology class.  Finite
exterior determinants are only powers of `rho`.

The fixed-versus-controlled problem also remains.  Only the anchor role has
a fixed multiplier on the original system.  The `T_j` for moving roles are
the direct sums (5.1), not fixed Koopman-covariant operators.

## 7. Index, determinant, and exterior-power audits

### 7.1 Fredholm index

Every matching cut corner has the form

```text
A_c=rho I+K_c,                    K_c in S_1.                   (7.1)
```

For `rho!=0` it is Fredholm of index zero.  A finite product using external
label identifications remains a nonzero scalar plus trace class and has
index zero.  A product using natural fixed-ambient off-cut bridges contains
a compact factor and is not Fredholm.  No Toeplitz successor, unilateral
shift, or winding parameter occurs on the row label, so there is no source
of nonzero index.

### 7.2 Fredholm determinant

The normalized operator `rho^(-1)A_c=I+rho^(-1)K_c` has a Fredholm
determinant.  Its value depends on the noncanonical trace-class errors and
can be made arbitrarily close to one by choosing the thinning tolerance
small.  Multiplicativity of the Fredholm determinant merely multiplies
these unconstrained near-one values.  In the exact XOR model every
`K_c=0`; a `k`-corner artificial cycle has determinant `rho^(kN)` on an
`N`-row truncation and normalized determinant one.

A determinant over the finite cut labels applies to (3.6) and yields a
power of `rho`.  It is still a synchronized product of full `r`-role
responses, not a lower-order orbit coefficient.

### 7.3 Exterior powers do not descend to the Calkin algebra

Exterior powers are especially treacherous here.  Let

```text
A=diag(alpha,1,1,...)             on ell2,       alpha!=1.     (7.2)
```

Then `A-I` has rank one and is trace class.  But on `wedge^2 ell2`,

```text
(wedge^2 A-I)(e_1 wedge e_j)
 =(alpha-1)e_1 wedge e_j                  for every j>=2.      (7.3)
```

The difference has the nonzero eigenvalue `alpha-1` with infinite
multiplicity and is not compact.  Hence there is no exterior-power functor
on the Calkin class `[A]=1` which would turn (7.1) into a compact
perturbation of `rho^k I`.

Exteriorizing only the finite cut-label matrix is legitimate, but produces
ordinary minors of (3.6), hence powers of `rho` and the local anchor flip.
R-368 already shows that such determinants preserve full physical arity.

## 8. Exact noisy-XOR all-cut stress

Take a fixed fair sign `H`, independent fair signs for all moving roles
except one terminal role, and independent signs `eta_m` with

```text
E eta_m=rho,                       0<|rho|<=1.                  (8.1)
```

Put `H` at the interior anchor role and define the terminal moving role so
that

```text
H product_(i!=a)X_(i,m)=eta_m.                                (8.2)
```

Every proper same-row marginal of `(H,(X_(i,m))_(i!=a))` is product.  If a
proper family omits the terminal role this is immediate.  If it includes
that role but omits `H` or one fair moving role, the omitted fair sign
uniformizes the terminal sign.

Define all prefix and suffix products as in (1.7).  Direct Walsh
calculation gives, with zero trace-class error and for every function
`f=f(H)` on the two-point anchor algebra,

```text
C_f^L=C_f^R=tau(f)I+tau(fH)E_a,
A_f=rho[tau(f)I+tau(fH)E_a].                                  (8.3)
```

In particular,

```text
A_1=rho I,          C_H^L=C_H^R=E_a,          A_H=rho E_a.    (8.4)
```

Thus the strongest simultaneous theorem and its one fixed local square are
exactly realizable.  At `|rho|<1`, composing a cross corner with its adjoint
leaves the noncompact scalar leakage `(1-rho^2)I`; at `rho=1`, the hard XOR
square closes consistently.  Neither endpoint yields an index or
determinant contradiction.

The direct row-index shift leaves `H` invariant and is not mixing.  If one
instead gives `H` its own Bernoulli time index, the diagonal tensor process
is mixing of all orders and realizes the same finite algebra at equal row
labels, but the role times are then matched rather than pairwise separated.

## 9. Fixed versus moving bridges in one Bernoulli orbit

The bridge failure itself has a literal one-mixing-`Z` realization.  Let
`U` be the bilateral Bernoulli shift with coordinate sign `xi`, and choose
superlacunary separated times.  Put

```text
A_(c,m)={t_0(m),...,t_c(m)},
L_(c,m)=chi_(A_(c,m)).                                        (9.1)
```

The moving coordinate multiplier maps adjacent prefixes exactly:

```text
M_(U^(t_(c+1)(m))xi)L_(c,m)=L_(c+1,m).                        (9.2)
```

For every fixed finite Walsh multiplier `chi_F` and fixed integer `q`,

```text
<L_(c+1,m),M_(chi_F)U^q L_(c,m)>=0                            (9.3)
```

eventually.  Indeed a Bernoulli Walsh coefficient is nonzero only when the
symmetric difference of its supports is empty.  If `q=0`, the required
support is the moving singleton `{t_(c+1)(m)}` and cannot equal fixed `F`.
If `q!=0`, the old prefix and its `q`-translate leave a growing collection
of moving endpoints which no fixed `F` can cancel.

Finite Walsh sums and norm approximation extend (9.3) to the relevant
separable crossed-product algebra.  Thus one actual mixing orbit realizes
an exact controlled unitary bridge while every fixed bridge compression
vanishes.  Its top separated correlation is zero, as all-orders mixing
requires; it is a provenance stress, not a counterexample.

## 10. Re-anchoring and the ordinary time cycle

One may make a different cut edge fixed by normalizing at another role `b`.
The two charts are related by a common row-dependent translation:

```text
B_S^(b,m)=U^(t_a(m)-t_b(m))B_S^(a,m).                         (10.1)
```

On the tagged bundle this is the unitary

```text
U_(ab)=direct_sum_m U^(t_a(m)-t_b(m)).                         (10.2)
```

These controlled unitaries satisfy exact cocycle identities and telescope
around the ordered time cycle.  They are not powers of `I tensor U` with a
fixed exponent.  Pairwise separation forces every transition between
distinct anchor charts to have an escaping, row-dependent exponent.

Equivalently, write the successive gaps

```text
g_j(m)=t_(j+1)(m)-t_j(m),
g_s(m)=t_0(m)-t_s(m),            sum_j g_j(m)=0.               (10.3)
```

At each fixed `m`,

```text
product_j U^(g_j(m))=I.                                       (10.4)
```

Each individual sequence of nonzero gap powers converges weakly to the
constant projection under mixing, but multiplication of these same-index
weak limits is not continuous.  Replacing (10.4) by a product of the weak
limits is precisely the forbidden same-index/WOT interchange.  The
controlled direct sum preserves (10.4) and yields only the tautological
identity.

## 11. Exact frontier

The all-cut analysis leaves no unexamined finite operator cycle.

1. Common thinning preserves every prefix/suffix Fredholm corner and the
   one fixed anchor edge with trace-class accuracy.
2. A type-correct composition needs bridges.  Fixed ambient bridges are
   compact off cut; unitary label bridges and controlled role multipliers
   are not fixed Koopman/multiplier operators.
3. Granting controlled multipliers produces noncompact path-compression
   commutators.  Enlarging to the full cube removes the leakage together
   with every graded obstruction and also introduces invalid endpoint
   synthesis sectors.
4. Index, Fredholm determinant, and finite cut exterior minors see only
   scalar powers of the original response.  Infinite exterior powers do
   not preserve compact perturbations.
5. Noisy XOR realizes the full simultaneous Calkin algebra exactly.  A
   Bernoulli orbit realizes the variable-versus-fixed bridge distinction
   with genuine one-`T` provenance.

A successful continuation would need a new origin theorem turning the
controlled chart changes (10.1) into one fixed ambient operator while also
controlling the compression leakage (5.6).  Either conclusion is stronger
than the present all-cut Fredholm data and is not supplied by least-order
mixing.
