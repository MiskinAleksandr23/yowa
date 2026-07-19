# R-291 — Hamming directing tails, syndrome circuits, and the missing cubic face axiom

## 0. Scope and exact outcome

Let `r=s+1>=3` be a least failed mixing order, pass to the Pinsker factor,
and form the ordered same-row Hamming hierarchy `(eta_d)` from one
normalized bad row.  This note tests whether its inverse-limit face tails
are a cubic coupling and whether a persistent defect must become a
product-a.e. medial quasigroup, hence an abelian compact factor.

There are six exact conclusions.

1. The conditional-replica tails can be constructed canonically.  If
   `kappa_z^[d]` is the remote-slab kernel at depth `d`, the tail of
   countably many fresh arms is exactly

   ```text
   R_d=sigma(z |-> kappa_z^[d]).                      (0.1)
   ```

   The dynamic forward and adjoint face identities make the literal
   zero-face copies of these response algebras nested.  Their inverse
   limit is `T`-equivariant, has entropy zero, and contains every
   propagated base response `I_d q`.
2. Every ordinary binary subcube of the `r`-ary ordered hierarchy is iid
   product.  It therefore defines only the trivial cubic coupling.  The
   bad `r`-fold line is invisible to ordinary binary Host--Kra or nilspace
   classification.
3. The natural `r`-ary adjacent-face conditional-independence axiom is not
   among the identities forced by proper slabs, all cell stars, face
   projectivity, or symmetry.  In the strictly positive R-260 law on
   `[3]^3`, let the adjacent faces be `{x=0}` and `{y=0}`, with intersection
   the `z`-line `H=(H_0,H_1,H_2)`.  There are face observables `A,B` for
   which

   ```text
   E(AB|H)-E(A|H)E(B|H)
     =-rho^3 H_0/(1+rho H_0H_1H_2) !=0.              (0.2)
   ```

   This law is strictly positive for all sufficiently small nonzero
   `rho` and satisfies every finite star/slab/face identity actually used
   in the ordered hierarchy.
4. Every coordinate plane has the exact syndrome circuit

   ```text
   product_(rows) R_a=product_(columns) C_b.          (0.3)
   ```

   Consequently one distinguished line parity is decoded exactly by the
   other `2r-1` line parities in each of infinitely many fresh planes.
   This produces a hard tail variable, but not a product-input operation:
   the `2r-1` syndrome inputs need not be jointly independent.  Nor does
   fresh-plane conditional independence make their law convolution
   idempotent.  A soft syndrome law has one-coordinate mean `rho`, whereas
   its convolution square has mean `rho^2`.
5. The measurability needed for an entropy contradiction is not supplied
   by the circuit decoder.  For the soft parity line law, the line parity
   `H=product_iX_i` is independent of the anchor `X_0`, while the bad
   response is `q(X_0)=rho X_0`.  Thus recovering `H` does not even make
   `q` measurable.  By contrast, `q` is genuinely measurable from the
   full-arm directing law `kappa_X`; what is missing is an abelian group
   operation on the range of that directing law.
6. There is a complete conditional endpoint theorem.  If the full-arm
   directing factor admits either an idempotent compact-group convolution
   or a product-a.e. Latin medial operation compatible with `T`, and if
   the nonconstant response is measurable from that factor, then
   Kawada--Ito or measured Toyoda--Bruck gives an ergodic compact abelian
   group automorphism carrying the response.  Ergodic compact abelian
   automorphisms have completely positive entropy, contradicting the
   zero-entropy response factor.

Hence the proposed dichotomy is not obtained from the presently forced
Hamming-tail identities.  The first missing cubic axiom is adjacent-face
conditional independence; the first missing group step is idempotent
convolution/product input; and the first missing entropy step is
measurability of the original response in the syndrome-group tail.  Each
gap is distinct.

An exact all-depth standard probability stress is also recorded.  The hard
tensor-code field with an independent exposed noise coordinate has a fixed
positive line defect, every proper slab product, every cell-star law, all
face maps, all axis symmetries, and an explicit hard XOR directing tail.
It lies on the compact-group side of the proposed dichotomy, but its iid
time lift fails the same-row graph recursion.  The first unavailable
physical identity is the exchange of two nested weak limits needed to
identify adjacent face innovations.

---

## 1. Ordered hierarchy and full-arm directing algebras

Normalize the bad row as

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)|->infinity.                  (1.1)
```

Let

```text
Omega_d=X^([r]^d),
S_d=T^(times [r]^d),
```

and let `eta_d` be the ordered R-109 hierarchy.  Viewed in its distinguished
innermost direction, `eta_(d+1)` is a proper-product joining of `r` copies
of `(Omega_d,eta_d,S_d)`.  Disintegrate it at role zero:

```text
eta_(d+1)(dz_0,...,dz_s)
 =eta_d(dz_0) kappa_(z_0)^[d](dz_1...dz_s).           (1.2)
```

Put

```text
R_d=sigma(z |-> kappa_z^[d]) subset B(Omega_d).       (1.3)
```

The map in (1.3) is understood on the standard Borel space of probability
measures on `Omega_d^s`, after selecting one regular conditional kernel.
Different versions generate the same completed sigma-algebra.

### Lemma 1.1 (conditional-replica tail)

On the star extension

```text
P_d(dz,dy^1,dy^2,...)
 =eta_d(dz) product_(j>=1)kappa_z^[d](dy^j),          (1.4)
```

let

```text
D_d=intersection_(N>=1)sigma(y^j:j>=N).              (1.5)
```

Then, modulo completion,

```text
D_d=sigma(kappa_Z^[d]).                               (1.6)
```

In particular, for every bounded remote test `g`,

```text
N^(-1)sum_(j=1)^N g(Y^j)
 ->int g d kappa_Z^[d]       almost surely and in L2. (1.7)
```

#### Proof

Choose a countable bounded determining algebra for probability measures on
the standard space `Omega_d^s`.  Conditional on `Z`, the variables `Y^j`
are iid with law `kappa_Z^[d]`; the conditional strong law gives (1.7)
simultaneously on the determining algebra.  Hence the empirical measures
converge weakly to `kappa_Z^[d]`, so the latter is tail-measurable.

Conversely, conditional on the random measure `kappa_Z^[d]`, the sequence
is iid.  The conditional Kolmogorov zero-one law makes every tail event
have conditional probability zero or one and identifies its indicator
with a measurable function of the directing measure.  This proves (1.6).
QED.

Thus an infinite replica tail recovers the conditional law, not
automatically the whole center.  If the presentation is response-minimal,
the map `z->kappa_z^[d]` generates the center; in general it recovers
exactly `R_d`.

### Proposition 1.2 (zero-face inverse limit)

Let

```text
J_d:L2(eta_(d-1))->L2(eta_d)                         (1.8)
```

be pullback from the literal newest outer zero face.  Then

```text
J_d R_(d-1) subset R_d.                              (1.9)
```

Consequently the response algebras have a well-defined increasing
inverse-limit realization

```text
R_infinity=join_(d>=0) I_d R_d,                      (1.10)
```

where `I_d` denotes the compatible zero-face embedding into the limit.
The action induced by the diagonal maps `S_d` preserves
`R_infinity`, and

```text
h(S_infinity,R_infinity)=0.                          (1.11)
```

If `q=A_0(g_1 tensor ... tensor g_s)` is a base response, then

```text
I_d q in R_d                 for every d.             (1.12)
```

#### Proof

The dynamic adjoint face identity is

```text
A_d J_d^(tensor s)=J_d A_(d-1).                      (1.13)
```

The response algebra is generated by the functions
`A_d(h_1 tensor ... tensor h_s)` with centered bounded `h_i`; proper remote
marginals remove every lower-coordinate term.  Equation (1.13) sends each
generator at depth `d-1` to its zero-face copy at depth `d`, proving
(1.9).  Iteration gives (1.12).

Equivariance follows from

```text
kappa_(S_d z)^[d]=(S_d^(times s))_*kappa_z^[d].      (1.14)
```

Every `(Omega_d,eta_d,S_d)` is a joining of finitely many copies of the
zero-entropy Pinsker factor, so its entropy is at most the sum of their
entropies and is zero.  Entropy of the increasing inverse limit is the
supremum of the finite-factor entropies, proving (1.11).  QED.

The construction (1.10) is the canonical hard **directing** tail.  It may
contain nonconstant variables even when no finite channel has a
multiplicative-domain vector.  A tail variable is not yet a quasigroup law
on independent inputs.

---

## 2. Face-parity directing fields

Let `G` be a sign observable of one cell, and for a `k`-face put

```text
F_k=product_(u in [r]^k) G(X_u).                     (2.1)
```

Write

```text
b_k=E F_k.                                           (2.2)
```

Fix a central `k`-face state `Z`.  Adjoin countably many fresh axes and let
`H_j` be the parity of the resulting `(k+1)`-face in fresh direction `j`.
The genuine conditional-replica construction gives the iid mixture

```text
(H_j)_(j>=1) iid conditional on Z,
Q_k(Z)=E(H_j|Z).                                     (2.3)
```

### Proposition 2.1 (exact scalar tail alternative)

Assume `|b_k|<1`.  Then

```text
E F_k=b_k,
E H_j=b_(k+1),
E(F_kH_j)=b_k^(r-1),                                 (2.4)
tail(H_1,H_2,...)=sigma(Q_k),                        (2.5)
```

and

```text
E(Q_k|F_k)
 =b_(k+1)
  +[b_k^(r-1)-b_kb_(k+1)](F_k-b_k)/(1-b_k^2).        (2.6)
```

In particular,

```text
Var(Q_k)>=
 [b_k^(r-1)-b_kb_(k+1)]^2/(1-b_k^2).                (2.7)
```

If `Q_k` is constant and `b_k!=0`, then

```text
b_(k+1)=b_k^(r-2).                                   (2.8)
```

#### Proof

The `r-1` parallel faces outside the central face form a proper family of
complete slabs.  Their parities are independent with mean `b_k`, so
`E(F_kH_j)=b_k^(r-1)`.  Lemma 1.1 applied to the sign output identifies
the tail with `sigma(Q_k)`.  The two linear equations

```text
E Q_k=b_(k+1),
E(F_kQ_k)=b_k^(r-1)                                  (2.9)
```

give (2.6).  Conditional expectation is an `L2` contraction, and the
variance of the right side of (2.6) is the right side of (2.7).  A
constant `Q_k` makes the numerator in (2.7) zero, which gives (2.8).
QED.

This alternative is weaker than

```text
defect tends to zero, or |Q_k|=1.                    (2.10)
```

A nonconstant `Q_k` may have overlapping conditional laws given `F_k`.
Even equality in (2.7) only makes `Q_k` an affine two-valued function of
`F_k`; it does not construct a product-input operation.  In the constant
branch, (2.8) allows a fixed nonzero small scalar at every formal ternary
level.  For `r=3`, the finite meta-slab law is strictly positive for
`|b_k|<1/3` with `b_(k+1)=b_k`.

Thus the face-tail calculation supplies a directing factor, but not the
hard/soft dichotomy required by the proposed proof.

---

## 3. Ordinary cubic-coupling axioms see only product

Choose two labels in each of `d` Hamming axes and restrict `eta_d` to the
resulting `2^d` cells.

### Proposition 3.1 (every binary restriction is iid)

Every such binary subcube has law

```text
mu^(tensor 2^d).                                     (3.1)
```

#### Proof

Induct on `d` in the ordered direction.  At the distinguished innermost
axis, the selected two slabs form a proper family because `r>=3`; hence
they are independent copies of the selected `(d-1)`-cube.  The induction
hypothesis makes each copy product, proving (3.1).  Coordinate-face
restriction handles arbitrary fixed labels.  QED.

Consequently the ordinary binary-cube measures satisfy:

1. consistency under every cube morphism;
2. the one-cube ergodicity/product axiom;
3. adjacent-face conditional independence;
4. every Host--Kra and cubic-coupling positivity axiom.

They satisfy these axioms because they are the trivial product coupling.
Their classification gives the one-point nilspace structure and contains
no trace of the nonproduct complete `r`-ary line.

The full ordered `r`-ary laws have a different audit.

* Ordered coordinate-face consistency holds.
* Proper complete slabs hold only in the licensed recursive orientation
  (and in orientations separately reconstructed with their own nested
  orders).
* Permuting axes permutes the order of weak limits; it does not prove that
  one ordered law is axis-exchangeable.
* Conditional independence of all incident one-dimensional arms over a
  cell holds in the conditional-replica star.
* Conditional independence of two complete adjacent codimension-one faces
  over their intersection is not supplied.

The last distinction is witnessed numerically in the next section.

---

## 4. Explicit failure of adjacent-face conditional independence

Take `r=3`, depth `3`, and the R-260 strictly positive Walsh law with
parameter `rho`.  It has all of the following exact properties:

```text
every line has density 2^(-3)(1+rho x_0x_1x_2),
every proper family of complete slabs is product,
all coordinate faces have the preceding law,
all incident complete arms are iid conditional on their cell,
all axis and label permutations are symmetries.       (4.1)
```

For sufficiently small `0<|rho|`, its complete `3^3`-cell density is
strictly positive.

Use coordinates `X_(a,b,c)`, `a,b,c in {0,1,2}`.  Let

```text
F=sigma(X_(0,b,c):b,c in [3]),
G=sigma(X_(a,0,c):a,c in [3]),
H=sigma(H_0,H_1,H_2),
H_c=X_(0,0,c).                                       (4.2)
```

Thus `F` and `G` are adjacent coordinate faces and `H=F intersection G`
as coordinate sigma-algebras.  Strict positivity of the full finite law
also makes this the completed probabilistic intersection: a function of
the first face which equals a function of the second face must depend only
on their common coordinates.  Put

```text
A=X_(0,1,1)X_(0,2,1) in F,
B=X_(1,0,2)X_(2,0,2) in G.                           (4.3)
```

### Theorem 4.1 (exact cubic-CI defect)

For `h=(h_0,h_1,h_2) in {+-1}^3`,

```text
P(H=h)=2^(-3)(1+rho h_0h_1h_2),                      (4.4)
E(A|H=h)=rho h_1,
E(B|H=h)=rho h_2,                                    (4.5)
E(AB|H=h)=rho^2 h_1h_2/(1+rho h_0h_1h_2).           (4.6)
```

Therefore

```text
E(AB|H)-E(A|H)E(B|H)
 =-rho^3 H_0/(1+rho H_0H_1H_2),                      (4.7)
```

which is nonzero almost surely for `rho!=0`.

#### Proof

The intersection is one axis line, so (4.4) is the line law in (4.1).
The R-260 moment recursion gives the following complete list of nonzero
moments needed after expanding `1_(H=h)`:

```text
E(AH_1)=rho,
E(AH_0H_2)=rho^2,
E(BH_2)=rho,
E(BH_0H_1)=rho^2,
E(ABH_1H_2)=rho^2.                                   (4.8)
```

Every other moment `E(AH_S)`, `E(BH_S)`, or `E(ABH_S)` occurring in the
three-bit indicator expansion vanishes.  These statements follow directly
from the missing-coordinate peeling rule: the first four supports peel to
one or two primitive incident crosses; the fifth peels to two primitive
lines; every remaining support leaves a fully spanning nonprimitive
support and is assigned moment zero.

Now

```text
1_(H=h)=2^(-3)product_(c=0)^2(1+h_cH_c).             (4.9)
```

Equations (4.8)--(4.9) give

```text
E[A1_(H=h)]
 =2^(-3)(rho h_1+rho^2h_0h_2)
 =2^(-3)rho h_1(1+rho h_0h_1h_2),                   (4.10)
```

and the analogous formula for `B`.  They give

```text
E[AB1_(H=h)]=2^(-3)rho^2h_1h_2.                     (4.11)
```

Divide by (4.4) to obtain (4.5)--(4.6), then subtract
the product in (4.5).  QED.

Thus cell-star conditional independence cannot be promoted to complete
adjacent-face conditional independence.  Conditioning on the rest of the
intersection line creates precisely the nonlocal coupling in (4.7).
Strict positivity shows that the failure is not caused by a null support
or a hard endpoint.

---

## 5. Exact plane circuits and what their hard decoder recovers

For an arbitrary sign field on an `r by r` coordinate plane define row and
column parities

```text
R_a=product_(b in [r])X_(a,b),
C_b=product_(a in [r])X_(a,b).                       (5.1)
```

There is the pointwise circuit

```text
product_(a in [r])R_a
 =product_(a,b in [r])X_(a,b)
 =product_(b in [r])C_b.                             (5.2)
```

Hence

```text
R_0=product_(a=1)^s R_a product_(b=0)^s C_b.         (5.3)
```

No probability or limiting assertion is used in (5.2)--(5.3).

Fix a central line `L` in the infinite Hamming hierarchy.  For every fresh
axis `j`, let

```text
Y_j=((R_a^[j])_(a=1)^s,(C_b^[j])_(b=0)^s)            (5.4)
```

be the other `2r-1` syndrome variables in the fresh plane through `L`.
The fresh-plane conditional-replica construction makes the `Y_j`
conditionally iid given the complete state `Z_L` of the central line.
By (5.3),

```text
R_0=D(Y_j):=product of all coordinates of Y_j        (5.5)
```

for every `j`.  Thus `R_0` is measurable from one fresh-plane output and
from the tail of all of them.  The empirical directing law

```text
Theta_L=Law(Y_j|Z_L)                                  (5.6)
```

is also tail-measurable.

This is a genuine finite hard decoder.  It still does not give a
product-a.e. operation.

### Proposition 5.1 (circuit inputs need not be product)

Assume every line syndrome has the same mean `rho`, with `0<|rho|<1`.
Then the `2r-1` inputs in (5.3) cannot be independent copies of that line
syndrome.

#### Proof

If they were independent, (5.3) would give

```text
E R_0=rho^(2r-1),                                    (5.7)
```

whereas homogeneity gives `E R_0=rho`.  The two are unequal for
`0<|rho|<1`.  QED.

The proper-slab and star axioms force many proper subfamilies and every
pair of distinct line syndromes to be independent.  Proposition 5.1 shows
that their full circuit family retains exactly the top dependence needed
to decode `R_0`.

### Proposition 5.2 (no forced idempotent convolution)

Let `nu` be the law of any syndrome vector whose coordinates all have
mean `rho`.  Under coordinatewise sign multiplication, the convolution
square `nu*nu` has every one-coordinate mean `rho^2`.  Therefore

```text
nu*nu=nu  =>  rho in {0,1}.                           (5.8)
```

The strictly positive R-260 plane laws satisfy all local star/slab/circuit
identities for small `0<|rho|<1`; hence those identities do not imply
convolution idempotence.

#### Proof

For independent vectors `Y,Y'` of law `nu`, each coordinate of `YY'` has
mean `(E Y_i)(E Y'_i)=rho^2`.  Equality of the two laws gives
`rho=rho^2`.  The last assertion follows from the existence theorem and
the exact circuit (5.2).  QED.

Thus conditional iid across the **fresh-plane label** is not the same as
idempotence under multiplication of two plane outputs.  The former says

```text
Law(Y_1,Y_2|Z_L)=Theta_L tensor Theta_L;              (5.9)
```

the latter would additionally require the product `Y_1Y_2` to be a third
output with the same conditional law.  No Hamming face map or graph
identity currently supplies that assertion.

---

## 6. The decisive measurability distinction

Consider the homogeneous soft parity joining

```text
P_rho(x_0,...,x_s)
 =2^(-r)(1+rho product_(i=0)^s x_i),
0<|rho|<1.                                            (6.1)
```

Let

```text
H=product_(i=0)^sX_i.                                (6.2)
```

### Proposition 6.1 (line parity does not recover the anchor response)

Under (6.1), `H` and `X_0` are independent, whereas

```text
q(X_0):=E(product_(i=1)^sX_i|X_0)=rho X_0.           (6.3)
```

In particular, the nonconstant response `q(X_0)` is not measurable with
respect to `sigma(H)`.

#### Proof

For each fixed `x_0` and `h`, exactly half of the remote sign vectors have
full product `h`; summing (6.1) over them gives

```text
P(H=h|X_0=x_0)=(1+rho h)/2,                          (6.4)
```

which does not depend on `x_0`.  Summing the remote product directly gives
(6.3).  Since `X_0` is fair and nonconstant, `rho X_0` cannot be a
function of the independent variable `H`.  QED.

The circuit decoder in Section 5 recovers a central **line parity** like
`H`.  It does not recover the anchor response in (6.3).  This blocks the
following invalid entropy argument:

```text
line syndrome lies in a compact circuit tail
 => anchor response lies in that compact tail.        (6.5)
```

By contrast, the full-arm directing law really does recover the response:

```text
q(X_0)=int product_(i=1)^s x_i d kappa_(X_0)(x).     (6.6)
```

Thus `q` is a measurable functional of the random measure
`kappa_(X_0)`.  The required bridge is not tail measurability as such; it
is a compact abelian operation on the range of this **full conditional-law
map**, compatible with independent product inputs.  Plane circuits have
not supplied that operation.

R-272/R-279 do not change this distinction.  They make `q` measurable
from each complete nondegenerate noisy output process, but do not identify
that output factor with the syndrome circuit tail in Section 5.

---

## 7. Conditional compact-group closure

This section records the exact theorem which would finish the route if the
missing product/medial structure were derived.

### Theorem 7.1 (idempotent directing-law endpoint)

Let `K` be a compact metrizable abelian group, let `nu` be a probability
on `K`, and suppose

```text
nu*nu=nu.                                             (7.1)
```

Then `nu` is Haar probability on a compact subgroup `H<=K`.

If an invertible transformation `S` acts on `(H,nu)` by a continuous group
automorphism, is ergodic, and a nonconstant zero-entropy process `q` is a
factor of `(H,nu,S)`, then a contradiction follows.

#### Proof

The first statement is the Kawada--Ito idempotent-measure theorem.  For
the second, an ergodic automorphism of a nontrivial compact abelian group
has completely positive entropy.  Therefore every nontrivial factor has
positive entropy.  A nonconstant zero-entropy factor `q` is impossible.
QED.

The completely-positive conclusion is important.  It is enough that the
response process be a factor of the tail group system; the whole tail group
need not itself be a factor of the original base coordinate.

### Theorem 7.2 (measured medial-Latin endpoint)

Let `(Y,nu)` be a standard probability space and suppose there is an
`s`-ary operation

```text
F:Y^s->Y                                               (7.2)
```

with the following properties modulo null sets.

1. For iid `Y_1,...,Y_s` of law `nu`, the output `F(Y_1,...,Y_s)` has law
   `nu`, and any `s` variables among inputs and output are independent.
2. Every coordinate section of `F` has a measurable inverse almost
   everywhere; thus `F` is a full Latin operation on product measure.
3. Independent `s by s` input matrices satisfy the row-first/column-first
   interchange identity almost surely.
4. A transformation `S` preserves `nu` and commutes with `F`.

Then the measured Toyoda--Bruck rectification theorem realizes `(Y,nu,F)`
as an affine medial quasigroup over a compact metrizable abelian group with
Haar measure.  The action of `S` becomes an affine continuous group
automorphism.  If the action is mixing and a nonconstant zero-entropy
response is a factor, this is impossible.

#### Proof

The product-a.e. divisions and interchange identity are exactly the
hypotheses of measured medial rectification.  After modifying null sets,
one obtains

```text
F(y_1,...,y_s)=c+alpha_1y_1+...+alpha_sy_s,          (7.3)
```

where the `alpha_i` are commuting continuous automorphisms of a compact
abelian group and `nu` is Haar.  Equivariance makes `S` affine in this
model.  Its linear part is ergodic because the affine action is mixing,
and affine translation does not change entropy.  The compact group
automorphism is therefore completely positive entropy.  Its nonconstant
response factor cannot have entropy zero.  QED.

Theorems 7.1--7.2 are not invoked conditionally on a mere expectation.
They require the nonconstant response to be a measurable factor of the
group system.  Proposition 6.1 is the explicit audit of this hypothesis.

---

## 8. An exact all-depth standard-law endpoint stress

Let

```text
W={u in F_2^[r]:sum_i u_i=0},
V_d=W^(tensor d) subset F_2^([r]^d).                  (8.1)
```

Choose `K^[d]` Haar-uniform on `V_d`, consistently under zero-face
restriction, and choose iid signs `(Z_v)` with

```text
E Z_v=a,                 0<|a|<1.                    (8.2)
```

Use the full cell state

```text
X_v=(K_v,Z_v)                                           (8.3)
```

and the fixed centered sign test

```text
f(K_v,Z_v)=(-1)^(K_v)Z_v.                            (8.4)
```

### Proposition 8.1 (hard-tail all-depth package)

The projective standard law on the countable eventually-zero Hamming cube
has all of the following properties.

1. Every proper family of complete slabs is a product family in every
   direction.
2. Every coordinate face has the lower-dimensional law, and all finite
   axis and label permutations are symmetries.
3. At every cell, the complete arms in distinct fresh directions are iid
   conditional on the hard root bit.
4. Every axis line has the hard parity relation in its `K` coordinate and
   independent exposed noises.
5. The fixed line coefficient is

   ```text
   E product_(v in line)f(X_v)=a^r !=0               (8.5)
   ```

   at every depth.
6. The fresh-arm directing tail recovers the hard bit `K_v`; its operation
   is XOR and is medial over the compact group `F_2`.

#### Proof

Restriction of `W` to every proper role set is onto, so Haar measure on
`W^(tensor d)` projects to independent Haar copies on every proper slab
family.  Zero-face evaluation on `W` is onto, giving projective face
consistency.  Tensor symmetry gives all axis and label symmetries.

Conditioned on the root bit, distinct fresh-axis hard arms use independent
open-core coordinates and have the uniform parity-fiber law.  The exposed
noises are iid independently of the hard field.  The hard signs multiply
to one on each line, while the `r` noise means multiply to `a^r`, proving
(8.5).  The empirical parity of remote arms has conditional mean
`(-1)^(K_v)a^(r-1)`, so the strong law recovers `K_v`.  The line equation is
the XOR operation.  QED.

This is one exact all-depth standard probability law with a fixed positive
defect and every origin-free static identity used above.  It confirms the
hard compact-group endpoint rather than refuting it.  Give the finite
depth array iid copies in ordinary time.  The resulting time shift is
Bernoulli and mixing of all orders, but its separated graph cluster is the
product of complete arrays, not the next tensor level.  Hence it fails

```text
eta_(d+1)=lim_m
 (Id,S_d^(p_1(m)),...,S_d^(p_s(m)))_*eta_d.           (8.6)
```

It is not a counterexample to the conjecture.

The strictly positive soft R-260 law of Section 4 and the all-depth hard
law in this section give the two sharp endpoint tests:

```text
soft at every prescribed finite depth: cubic face CI can fail;
fixed defect at all depths: a hard medial tail can persist.             (8.7)
```

The missing theorem would have to show that the genuine same-row recursion
rules out the first behavior uniformly in depth and forces the second
behavior inside the full-arm response factor.

---

## 9. The first missing physical limit interchange

At a fixed finite sum grid, integer powers commute.  In the ordered cluster
construction, two fresh axes are created by nested weak limits.  Schematically,

```text
eta_(d+2)=lim_n [lim_m graph_(p(m)) graph_(p(n)) eta_d]. (9.1)
```

One adjacent face innovation is frozen before the outer limit; the other
is represented by a test which moves with that outer scale.  Complete-face
conditional independence would require either

```text
lim_n lim_m =lim_m lim_n,                             (9.2)
```

or equality with a common-scale/diagonal limit in which both innovations
move simultaneously.  Qualitative mixing gives convergence only for fixed
tests and supplies neither identity.

The dynamic R-151 theorem avoids this exchange for one literal face: a
zero-face martingale difference pulls back weakly to zero, so the forward
and adjoint cross blocks vanish.  With two adjacent complete faces, each
martingale difference becomes part of the moving test for the other
limit.  The tensor weak-null argument no longer has one fixed factor.
Equation (4.7) shows that no origin-free conditional-independence theorem
can fill this gap.

Axis symmetrization has the same boundary.  Permuting axes together with
their finite scale parameters is legitimate, but after limiting it sends
one nested-order law to another.  Identifying the two laws is exactly
(9.2), not a consequence of commutativity of the finite powers.

Therefore the first unavailable physical statement is:

```text
two adjacent complete-face innovations are conditionally independent
over their intersection in one fixed ordered limit law.                (9.3)
```

Once (9.3) is absent, cubic-coupling classification, convolution
idempotence, and medial rectification cannot be started.

---

## 10. Comparison with the preceding branches

* **R-240:** all rerooted kernels satisfy the Bayesian chain rule, but two
  adjacent stars determine only their shared line.  Formula (4.7) here is
  an explicit strictly positive depth-three realization of the missing
  complete-face Markov law.
* **R-255:** the punctured full-arm bouquet recovers `kappa_X` on a carrier
  singular to the independent role product.  Section 6 identifies why the
  syndrome hard factor does not productize that carrier.
* **R-260:** its finite soft tower supplies Theorem 4.1.  The computation
  uses a high-face conditional independence not previously tested by the
  cell-star statement.
* **R-261/R-270:** their face Gram variables are precisely the directing
  fields `Q_k` in Section 2.  Nonconstant directing variance is retained,
  but no modulus-one or finite-attainment conclusion is added.
* **R-273:** the all-orientation zero/unitary endpoint theorem locates a
  possible hard sector in joint overlap-kernel signatures.  It does not
  identify the soft directing law with an idempotent convolution measure.
* **R-281:** its axis-exchangeable hard tensor stress is Proposition 8.1.
  The same branch shows why symmetrizing ordered axes loses the graph
  recursion before it can add cubic face independence.

---

## 11. Audit of R-289 Theorems 5.1 and 6.1

The requested independent audit found no logical failure, with one
definition requiring the cutoff to remain explicit.

### 11.1 Bounded-sparse remote decorrelation

R-289 Theorem 5.1 is valid.  Given supports of cardinality at most `K`, a
subsequence makes every pairwise difference either one fixed integer or
divergent.  Fixed-difference classes form at most `K` cluster partitions;
their representatives and the fixed target are pairwise separated.
Mixing of order at most `K+1` gives joint product convergence.  Finite
alphabets upgrade atomwise convergence to total variation, and the
sequential criterion gives the claimed uniform supremum.

The active complexity must be written

```text
a_(P,N)(D)=min{|F|:F subset [N,infinity),
                    D is P_F-measurable}.            (11.1)
```

It must not be the minimum over all time sets: a variable can have a
one-site representation near zero and only long representations in a
remote deterministic tail.  R-289 was patched to use (11.1) throughout.

### 11.2 Fixed-system moving-share stress

R-289 Theorem 6.1 is also valid.  A non-atomic all-orders-mixing
zero-entropy Gaussian automorphism exists from a singular Rajchman spectral
measure, and the finite-generator theorem supplies one fixed finite
generator.  Zero entropy makes every clean remote future generate the
whole factor.  Theorem 5.1 lets each cutoff be placed beyond the threshold
for every support of size at most `K_m`; martingale approximation then
gives a successful finite interval decoder, necessarily of larger remote
active complexity.

The intervals can have their gaps equal the prescribed `G_m`: after the
next cutoff is selected, pad the preceding declared interval by unused
coordinates until its right endpoint is exactly `G_m` before that cutoff.
Padding changes neither the decoder nor (11.1).  Coupling with the exact
fixed parity shares gives the total-variation and top-correlation bounds,
and common translation preserves them.

The construction does not use fixed role observables as `m` changes and
is therefore not an off-diagonal counterexample.  Its stated role is only
to rule out a gap-independent decoder budget derived from entropy and
all-noise recovery.

---

## 12. Exact frontier

The inverse-limit response tail is real, nontrivial, equivariant, and
zero-entropy.  The plane syndrome circuit is also real and gives a finite
hard decoder.  They are different tails.  The former contains the bad
response but has no proved product-medial operation; the latter has an
explicit group equation but need not contain the response.

A successful continuation must prove, from the same-row graph identity
and without exchanging nested limits, at least one of the following:

```text
(a) adjacent complete-face conditional independence (9.3);
(b) an idempotent convolution law on the full-arm directing factor;
(c) a product-a.e. Latin medial operation on that factor; or
(d) an equivariant measurable embedding of the nonconstant response
    into an ergodic compact-group syndrome tail.       (12.1)
```

Any one of (b)--(d), with the exact measurability recorded in Section 7,
would give the compact-group entropy contradiction.  Proper slabs,
cell-star replicas, plane circuits, all role orientations, face
projectivity, and qualitative mixing do not presently prove any of them.
