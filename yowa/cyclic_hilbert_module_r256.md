# R-256 — Cyclic spatialization, the Hilbert pure-top layer, and the
# non-adjointable graph boundary

## 0. Verdict

The common-`T` axiom does give a canonical Hilbert representation, but only
after the first directional limit.  It does not give an adjointable operator
for the first graph-to-boundary passage.

Let `r>=3` be a least possibly failed order, let

```text
G=Z^r/Z(1,...,1),
```

let `X_gr` be the complete graphical WAP hull from R-250, and suppose that a
root-proper net `v_i` has Ellis limit `p` and

```text
lambda=p Delta !=Pi,       p lambda=p* lambda=Pi.       (0.1)
```

The following statements are exact.

1. The whole directional image

   ```text
   Y=pX_gr subset P_r
   ```

   is Hilbert-representable.  A concrete embedding is supplied by the
   columns of the conditional Markov operators

   ```text
   K_eta*:L^2(mu)->L^2(mu^(r-1)),       eta in P_r.     (0.2)
   ```

2. This representation cannot be glued equivariantly to the graph layer
   while separating `lambda` from `Pi`.  In fact, if `i:X_gr->H_weak` were
   any equivariant Hilbert map with `i(Pi)=0`, then

   ```text
   U_(v_i)i(Delta)->i(lambda),
   U_(-v_i)i(lambda)->0
   ```

   would imply

   ```text
   ||i(lambda)||^2
     =lim_i <U_(v_i)i(Delta),i(lambda)>
     =lim_i <i(Delta),U_(-v_i)i(lambda)>=0.             (0.3)
   ```

   Thus every Hilbert factor identifies `lambda` and `Pi`.  Equation (0.3)
   is the exact adjoint obstruction, not a missing estimate.

3. The natural continuous field with fibers `L^2(eta_remote)` does not
   repair this.  The field of conditional maps is weakly continuous but not
   norm continuous.  For a fixed centered one-coordinate function `f`,

   ```text
   ||K_(Delta_v) f||_2=||f||_2,
   K_lambda f=0.                                       (0.4)
   ```

   Therefore it is not an adjointable Hilbert-module morphism.  Connes
   fusion or posterior squaring instead produces the genuine positive
   square `K_lambda* K_lambda`, which is nonzero when the defect is nonzero;
   it is not the Ellis product `p* p=c_Pi`.

4. Finite partitions have the same discontinuity.  If `Q` is conditional
   expectation onto a finite partition and `f` is centered in its range,
   mixing gives

   ```text
   Q U^n f->0,
   Q U^(-n) Q U^n Qf->0,
   Q U^(-n)U^n Qf=f.                                  (0.5)
   ```

   Hence compression loses inverse cancellation by norm `||f||`.  Moving
   partitions restore the finite identity only by changing the Hilbert
   space.  On an equal `N`-atom partition the density representing the
   diagonal in `L^2(mu^r)` has norm `N^((r-1)/2)`.

5. There are two distinct harmonic-algebra thresholds.  A single detecting
   graph correlation in `B(G)` would suffice, because its cyclic
   compactification is Hilbert-representable.  Membership merely in
   `E(G)=closure_(||.||_infinity) B(G)` does not suffice.  A symmetric
   dissociated marker has a nonzero self-adjoint square-zero Ellis map and
   nevertheless its detecting function lies in `E(G)`.  Conversely an
   explicit Rudin--Shapiro block marker below gives the same nilpotent
   geometry with a detecting function in `WAP(Z)\E(Z)`.

In particular, R-230's Bernoulli function in `c_0(G)\B(G)` is not an
obstruction to `E`-membership, since `c_0(G) subset E(G)`.  It is an exact
obstruction to a single bounded coefficient or to uniformly bounded finite
Hilbert factorizations.  The correct metrizable Hilbert criterion is

```text
A(X)=closure_(||.||_infinity)(A(X) intersection B(G)), (0.6)
```

not merely `A(X) subset E(G)`.

Thus the new positive result is the Hilbert representability of the
pure-top image.  The missing datum is an adjointable lift across the singular
graph boundary, or equivalently a Hilbert factor of the full graph hull that
separates `lambda` from `Pi`.  Such a lift would immediately prove the
order-`r` step; none is supplied by common cyclic spatialization, standard
form, Hellinger geometry, finite partitions, continuous `L^2` fields, or
Connes fusion.

---

## 1. Setup and the two layers

Normalize representatives of `G` by putting `g_0=0`.  For a diagonally
`T`-invariant joining `eta`, write

```text
B_g eta=(Id,T^(g_1),...,T^(g_(r-1)))_*eta.             (1.1)
```

Let `Delta` be the diagonal joining and `Pi=mu^r`.  At a least failed order,
every root-proper cluster `lambda` of `B_(v_i)Delta` belongs to

```text
P_r={eta: every proper marginal of eta is product}.    (1.2)
```

R-250 proves on the complete WAP hull that

```text
pX_gr subset P_r,
p|_(P_r)=c_Pi,
p*p=p^2=c_Pi                                           (1.3)
```

as literal equalities of continuous maps.  In particular (0.1) holds.

The issue is not whether (1.3) is a semigroup zero: it is.  The issue is
whether the involution `p*`, which negates the root configuration, can be
represented by the Hilbert adjoint of an operator which still sees the
first passage `Delta ->lambda`.  Sections 2--8 give exact answers for the
natural constructions.

---

## 2. The pure-top stratum is Hilbert-representable

Put

```text
H_0=L^2(mu),       H_R=L^2(mu^(r-1)),
W_g=U^(g_1) tensor ... tensor U^(g_(r-1)) on H_R.       (2.1)
```

For `eta in P_r`, its anchor marginal is `mu` and its remote marginal is
`mu^(r-1)`.  Define

```text
K_eta:H_R->H_0,
K_eta F=E_eta(F(x_1,...,x_(r-1))|x_0).                 (2.2)
```

This is a contraction.  The joining is recovered from it through

```text
int conjugate(f(x_0))F(x_1,...,x_(r-1)) deta
   =<f,K_eta F>=<K_eta* f,F>.                          (2.3)
```

### Theorem 2.1 (a concrete Hilbert embedding of `P_r`)

On every compact metrizable `G`-invariant subset `C subset P_r`, the
restricted `G`-action is Hilbert-representable.  The same holds for the finite labelled product
which records every anchor and every parastrophe.

#### Proof

Choose a countable norm-dense family `(f_n)` in the unit ball of `H_0` and
positive `a_n` with `sum_n a_n^2<infinity`.  Define

```text
iota(eta)=direct_sum_n a_n K_eta* f_n
       in H=direct_sum_n H_R.                          (2.4)
```

The map is weakly continuous.  Indeed, for bounded `F in H_R`, every scalar
coordinate is the rectangle moment (2.3), hence is continuous in the
joining topology.  Approximation extends this to every `F in H_R`; the
uniform contraction bound controls the error.

The transformation rule is exact:

```text
K_(B_g eta)=K_eta W_g,
K_(B_g eta)*=W_g* K_eta*.                              (2.5)
```

Thus (2.4) is equivariant for the direct sum of the unitary representations
`W_g*`.  If `iota(eta)=iota(eta')`, density of `(f_n)` gives
`K_eta=K_eta'`, and (2.3) gives `eta=eta'`.  A continuous injection from a
compact space into a Hausdorff weak Hilbert ball is an embedding.  Taking a
finite direct sum proves the labelled assertion.  QED.

### Corollary 2.2 (the first directional image is Hilbert)

For every directional Ellis remainder `p`,

```text
Y=pX_gr
```

is a compact invariant subset of `P_r`, hence Theorem 2.1 applies.  On this
Hilbert layer, `p` and `p*` both act as the constant product map.

The representation can be read directly from a bad joining.  If centered
`f_0,...,f_(r-1)` witness

```text
a=<conjugate(f_0),K_lambda(f_1 tensor ... tensor f_(r-1))> !=0, (2.6)
```

then `K_lambda* f_0` is a nonzero vector in the complete remote Hoeffding
sector.  Along the original root-proper net,

```text
W_(v_i)* K_lambda* f_0 ->0 weakly,                     (2.7)
```

which is just `B_(v_i)lambda->Pi` in the embedding (2.4).

The point is that (2.4) embeds `lambda`, but supplies no vector for `Delta`
whose `v_i`-orbit converges weakly to that vector.

---

## 3. Exact no-gluing theorem

The following argument is independent of the particular construction in
Section 2.

### Theorem 3.1 (a Hilbert factor cannot see the transient defect)

Let `G` be an abelian topological group, let `X` be a compact continuous `G`-flow,
let `z` be fixed, and let `x,y in X` and an arbitrary directed net
`v_i in G` satisfy

```text
v_i x->y,             -v_i y->z.                       (3.1)
```

If `q:X->H_weak` is weakly continuous and equivariant for a strongly
continuous unitary representation `V` of `G`, then

```text
q(y)=q(z).                                              (3.2)
```

#### Proof

Replace `q(t)` by `q(t)-q(z)`; the vector `q(z)` is invariant, so the new
map is still equivariant and sends `z` to zero.  Weak continuity and (3.1)
give

```text
V_(v_i)q(x)->q(y),        V_(-v_i)q(y)->0.              (3.3)
```

Unitarity now gives exactly

```text
||q(y)||^2
 =lim_i <V_(v_i)q(x),q(y)>
 =lim_i <q(x),V_(-v_i)q(y)>=0.                         (3.4)
```

QED.

Apply this with `x=Delta`, `y=lambda`, and `z=Pi`.  The first limit is the
definition of `lambda`; the second is R-250 Lemma 2.2.  Therefore no
equivariant Hilbert factor of `X_gr` separates `lambda` from `Pi`.

This answers the proposed two-layer gluing directly.  The graph layer may
be represented regularly and the pure-top layer by Theorem 2.1, but no
unitary direct sum, extension, continuous field, or upper-triangular
construction can make their boundary vectors agree.  If it did, (3.4)
would make the nonzero boundary vector zero.

### 3.1 The correct harmonic-algebra criterion

For a metrizable `G`-compactification `alpha:G->X`, let `A(X)` be its
closed translation-invariant algebra of orbit functions.  The standard
criterion is

```text
X is Hilbert-representable
 iff A(X)=closure_(||.||_infinity)(A(X) intersection B(G)). (3.5)
```

For completeness, if `X` embeds in `H_weak`, Hilbert coordinate functions
belong to `A(X) intersection B(G)` and their algebra separates points, so
Stone--Weierstrass proves density.  Conversely choose a countable dense
family in `A(X) intersection B(G)`.  The cyclic compactification of each
matrix coefficient is a weak orbit closure in a Hilbert space.  The
weighted Hilbert direct sum of these cyclic representations separates the
points of `X` and yields an equivariant weak embedding.

Consequently a single graph orbit function `c in B(G)` with

```text
c^(p) != c^(c_Pi)                                      (3.6)
```

would suffice: its cyclic compactification is Hilbert-representable and
Theorem 3.1 gives a contradiction.  More generally it suffices that the
cyclic factor generated by `c` satisfy (3.5).

It is not enough that `c` merely belong to

```text
E(G)=closure_(||.||_infinity)B(G).                     (3.7)
```

Then `c` factors through the universal Hilbert compactification, but its
own cyclic compactification is only a factor of that compactification.
The approximating coefficients need not descend to the factor and their
`B`-norms need not be bounded.  Sections 4 and 5 make both sides of this
distinction explicit.

---

## 4. A square-zero WAP marker whose detector lies in `E(Z)`

Let

```text
S={+/-3^k:k>=1},             a=1_S in {0,1}^Z.          (4.1)
```

The set is translation-finite: for every nonzero `d`, the equation
`s-t=d`, `s,t in S`, has only finitely many solutions.  The cyclic shift
hull consists of translates of `a`, singleton markers, and zero.  Along
`n_k=3^k`, both positive and negative shifts converge to the singleton
`e_0`.  Hence the Ellis limit `P` satisfies

```text
P(R_h a)=R_h e_0,       P(R_h e_0)=0,       P(0)=0,
P*=P,                   P^2=c_0,            P!=c_0.    (4.2)
```

Nevertheless `a in E(Z)`.  Fix `0<t<1/2` and take the Riesz product on the
circle

```text
dnu_t=product_(k>=1)(1+2t cos(3^k theta)) dm(theta).   (4.3)
```

Balanced ternary uniqueness gives

```text
nu_t^(+/-3^k)=t,
|nu_t^(n)|<=t^2       for n notin S union {0},
nu_t^(0)=1.                                             (4.4)
```

Here a coefficient is zero if `n` has no signed-distinct ternary
representation.  Since the Kronecker function `delta_0` is the Fourier
transform of Haar measure, the Fourier--Stieltjes function

```text
b_t=t^(-1)(nu_t^-delta_0)                              (4.5)
```

satisfies

```text
b_t|_S=1,       b_t(0)=0,       ||b_t-a||_infinity<=t. (4.6)
```

Thus `a in E(Z)`.  Equations (4.2) show explicitly that a detecting
generator in the uniform closure of `B` does not make its cyclic factor
Hilbert-representable.  In particular, a quotient of the reduced universal
operator compactification may have a nonzero `*`-nilpotent.

The same construction embeds in any root lattice `Z^(r-1)` along a cyclic
subgroup.  Weyl symmetrization can be made by a finite labelled product; it
does not change the distinction in (4.6).

---

## 5. An explicit square-zero marker in `WAP(Z)\E(Z)`

For comparison, one can force the detecting function to lie outside the
Eberlein algebra while retaining exactly the same three-layer geometry.
This gives a self-contained version of the translation-finite mechanism
behind the classical Rudin example.

### 5.1 Rudin--Shapiro blocks

Let `N_m=2^m`.  The Rudin--Shapiro recursion gives signs
`epsilon_(m,j) in {+1,-1}`, `0<=j<N_m`, for which

```text
P_m(z)=sum_(j<N_m)epsilon_(m,j)z^j,
epsilon_(m,0)=1,
sup_(|z|=1)|P_m(z)|<=sqrt(2N_m).                        (5.1)
```

For example use

```text
P_(m+1)=P_m+z^(2^m)Q_m,
Q_(m+1)=P_m-z^(2^m)Q_m,
P_0=Q_0=1;
```

then `|P_m|^2+|Q_m|^2=2N_m` on the circle.

Choose integers `d_m->infinity` and positive centers `c_m` so rapidly
increasing that the signed intervals containing

```text
B_m={c_m+d_m j:0<=j<N_m}                               (5.2)
```

have pairwise gaps tending to infinity.  Put

```text
S=union_m(B_m union -B_m),
f(c_m+d_mj)=f(-c_m-d_mj)=epsilon_(m,j),
f=0 off S.                                             (5.3)
```

The set `S` is translation-finite.  Indeed, a fixed difference can occur
inside `B_m` only if `d_m` is no larger than its magnitude, hence for
finitely many `m`; the growing inter-block gaps exclude all but finitely
many cross-block occurrences.

Every bounded function supported by a translation-finite set is WAP.  One
way to see this is Grothendieck's double-limit test: unequal iterated limits
above a fixed threshold produce two infinite translates of the threshold
support with infinite intersection, contradicting translation finiteness.
Thus

```text
f in WAP(Z).                                           (5.4)
```

### 5.2 Failure of uniform Fourier--Stieltjes approximation

Define finite signed `l^1(Z)` measures

```text
sigma_m=N_m^(-1)sum_(j<N_m)epsilon_(m,j)
                   delta_(c_m+d_mj).                   (5.5)
```

Then

```text
||sigma_m||_1=1,
||sigma_m^||_infinity<=sqrt(2/N_m)->0,
<f,sigma_m>=1.                                         (5.6)
```

If `b=nu^` is a Fourier--Stieltjes transform, Fubini gives

```text
|<b,sigma_m>|<=||nu|| ||sigma_m^||_infinity->0.        (5.7)
```

If `f` were a uniform limit of such `b`, the uniform `l^1` bound in (5.6)
would pass (5.7) to `f`, contradicting `<f,sigma_m>=1`.  Therefore

```text
f notin E(Z).                                          (5.8)
```

### 5.3 The nilpotent hull

Center the shifts at `s_m=c_m`, where `f(s_m)=1`.  Translation finiteness
gives pointwise

```text
R_(s_m)f->e_0,          R_(-s_m)f->e_0.                (5.9)
```

Every non-orbit boundary point of the cyclic hull has support of size at
most one.  Thus the corresponding Ellis map satisfies exactly (4.2), with
`a` replaced by `f`.  The coordinate detector `y|->y(0)` now has orbit
function `f in WAP\E`.

This example is abstract.  It is not a graphical joining hull and has no
common mixing automorphism `T`.  Its purpose is to locate the harmonic
threshold exactly: WAP admits nilpotents both inside factors of `E` and
outside `E`; only an internal Hilbert representation satisfying (3.5)
excludes them.

---

## 6. Standard form and Hellinger geometry lose the graph limit

Choose a separable unital `T`-invariant C-star subalgebra of `L^infinity`
which generates the relevant probability algebra, and use its compact
metric spectrum.  The `r`-fold graph joinings are states on the resulting
tensor C-star algebra.  Pass to its bidual in standard form.

Mixing implies essential freeness: for every nonzero `n`,

```text
mu{x:T^n x=x}=0.                                      (6.1)
```

Consequently distinct graph joinings are mutually singular.  After
normalizing `g_0=h_0=0`, an intersection of the two graph supports would
force

```text
T^(g_j-h_j)x=x
```

for some nonzero root difference.  Equivalently, disintegration over the
anchor gives two distinct conditional point masses almost everywhere.

Let `xi_eta` denote the natural-cone vector of the normal extension of a
state `eta` to the bidual.  Mutual singularity gives

```text
<xi_(Delta_g),xi_(Delta_h)>=0       for g!=h.           (6.2)
```

The coordinate automorphisms have standard-form unitary implementers and
send `xi_Delta` to these vectors.  Hence for every escaping injective net,

```text
U_(v_i)xi_Delta->0 weakly.                             (6.3)
```

At the same time the vector states may converge weak-star to the nonzero
state `lambda`:

```text
<a U_(v_i)xi_Delta,U_(v_i)xi_Delta>->lambda(a).        (6.4)
```

There is no contradiction: the quadratic vector-state map is not weakly
continuous.  The canonical vector `xi_lambda` is not the weak limit in
(6.3).  Thus standard form produces a legitimate unitary representation,
but its WOT cluster kills the graph vector and loses the bad state.

The same calculation disposes of Hellinger embeddings.  Mutually singular
probability measures have orthogonal square-root vectors.  A graph sequence
which converges weakly as measures therefore remains an orthonormal
sequence in Hellinger geometry.  Any faithful Hellinger realization is
discontinuous at the graph-to-`lambda` boundary.

Passing to Hilbert--Schmidt rank-one operators does not help:
`|xi_(Delta_g)><xi_(Delta_g)|` are again orthogonal in Hilbert--Schmidt
space.  Recovering (6.4) pairs them with a bounded multiplication operator,
which is not generally Hilbert--Schmidt.  This is the same singular-diagonal
loss in another notation.

---

## 7. The continuous `L^2` field is not an adjointable module

There is a perfectly good continuous field over a compact family of
probability measures.  Its fiber at `eta` is

```text
H_eta=L^2(eta),                                        (7.1)
```

and a bounded continuous cylinder `F` gives the fundamental section
`eta|->[F]_eta`, since

```text
||[F]_eta||^2=int |F|^2 deta                           (7.2)
```

is continuous.  Coordinate powers give unitary maps between the moving
fibers.  On the associated Hilbert `C(X_gr)`-module they are semilinear,
covering the base homeomorphisms `B_g`, rather than `C(X_gr)`-linear.

Disintegrate a joining over the anchor and consider

```text
K_eta:L^2(eta_remote)->L^2(mu).                        (7.3)
```

Matrix coefficients of `K_eta` against bounded cylinders are continuous,
so this is a weak operator field.  It is not a continuous bundle morphism.

Take a fixed centered bounded `f` and the fundamental remote section

```text
F(y_1,...,y_(r-1))=f(y_j).                             (7.4)
```

Its norm is `||f||_2` in every remote fiber because the `j`th marginal is
always `mu`.  At a graph point,

```text
K_(Delta_g)F=U^(g_j)f,
||K_(Delta_g)F||_2=||f||_2.                            (7.5)
```

At a root-proper pure-top limit, the `(0,j)` marginal is product, hence

```text
K_lambda F=0.                                         (7.6)
```

Equations (7.5)--(7.6) prove norm discontinuity on one fixed fundamental
section.  An adjointable Hilbert-module map sends continuous sections to
continuous sections, so no such map realizes the family `(K_eta)`.

This failure already occurs for ordinary twofold mixing:

```text
(Id,T^n)_*mu->mu^2,
K_n f=U^n f,
K_(mu^2)f=0.                                           (7.7)
```

For a literal example take the two-sided fair Bernoulli shift and the
centered zero-coordinate sign `f`.  Then the first equality in (7.7) is a
graph joining, `K_n f=f o T^n` has norm one for every `n`, and the product
limit sends it to zero.  It is therefore not caused by the hypothetical
higher-order defect.

On `P_r` the remote measure class has stabilized to `mu^(r-1)`, which is
why the weak column embedding of Section 2 works.  It cannot be continued
backward through the singular graph measures.

---

## 8. Finite partitions and the exact projection error

Let `Q` be conditional expectation onto a nontrivial finite measurable
partition of `X`, and take centered `f in ran Q`.  Ordinary mixing gives

```text
||Q U^n f||_2->0.                                     (8.1)
```

Therefore

```text
||Q U^(-n) Q U^n Qf||_2->0,                           (8.2)
```

whereas exact inverse cancellation before the middle compression gives

```text
Q U^(-n)U^n Qf=f.                                     (8.3)
```

Thus a finite partition does not give an approximate representation of the
group uniformly in escaping times.  The error in (8.2)--(8.3) tends to
`||f||_2`, not to zero.  Tensoring gives the same statement on every root
lattice and for every `r`.

One can refine the partition to contain `T^n Q`, but then the finite space
depends on `n`.  There is no fixed operator net and no common adjoint.  A
direct sum over all refinements must assign vanishing weights to the moving
fine levels to remain bounded; retaining a fixed defect would require a
uniform rate not supplied by mixing.

The singular diagonal gives the quantitative norm blowup.  Let
`A_1,...,A_N` be equal atoms of mass `1/N`.  Relative to `mu^r`, the coarse
diagonal law has density

```text
d_N=N^(r-1) sum_(j=1)^N 1_(A_j^r).                    (8.4)
```

Hence

```text
||d_N||_1=1,
||d_N||_2^2=N^(r-1),
||d_N||_2=N^((r-1)/2).                                (8.5)
```

The Hellinger vector `sqrt(d_N)` has norm one, but state evaluation is then
quadratic.  Linearizing it uses `d_N` and incurs (8.5).  This is the exact
finite-partition version of Sections 6--7.

---

## 9. Correspondences and Connes fusion select the wrong product

At every finite stage the graph map is deterministic and its transpose is
the inverse graph.  This suggests retaining the same index when passing to
the limit.  That construction is legitimate, but it is not the Ellis
product.

Along an ultrafilter selecting `v_i`, take a weak limit of the deterministic
couplings

```text
(id,B_(v_i))_*Delta.                                  (9.1)
```

It gives a correspondence from the diagonal source to the boundary
`lambda`.  Its categorical transpose is a correspondence from `lambda`
back to the diagonal.  Composing the two is a positive relative square.
For the anchor/remote corner of `lambda` it is precisely

```text
K_lambda* K_lambda>=0.                                (9.2)
```

If (2.6) is nonzero and `psi=f_1 tensor ... tensor f_(r-1)`, then

```text
||K_lambda psi||_2>=|a|/||f_0||_2,
<psi,K_lambda* K_lambda psi>
   >=|a|^2/||f_0||_2^2>0.                             (9.3)
```

The actual negative-direction action on the already formed boundary is

```text
p*lambda
 =lim_i B_(-v_i)(lim_j B_(v_j)Delta)
 =lim_i lim_j B_(v_j-v_i)Delta
 =Pi.                                                  (9.4)
```

The two indices in (9.4) are independent.  The categorical transpose uses
the synchronized identity

```text
B_(-v_i)B_(v_i)Delta=Delta.                            (9.5)
```

Thus fusion and the Ellis product disagree before any analytic estimate:

```text
transpose/fusion: same-index coupling, positive nonzero square;
Ellis p*p:          iterated independent indices, product joining.      (9.6)
```

There is also an endpoint/type obstruction.  The dagger of a morphism
`Delta ->lambda` must have type `lambda ->Delta`, while the action of `p*`
at `lambda` has type `lambda ->Pi`.  Hence group inversion in the limiting
Ellis semigroup cannot be the categorical transpose of the graph-boundary
correspondence.

Any proposed Hilbert C-star-module functor which is multiplicative for the
Ellis product and sends `p*` to the adjoint would turn (1.3) into
`A*A=0`.  Any functor retaining (9.3) gives `A*A!=0`.  The discrepancy is
exactly (9.4)--(9.5), so changing module language cannot remove it.

---

## 10. Bernoulli `c_0\B`, signed roots, and all orders

R-230 constructs an actual Bernoulli triple correlation

```text
c in c_0(Z^2)\B(Z^2).                                  (10.1)
```

Every finitely supported function on a discrete group is a regular
coefficient, and finite truncations converge uniformly to a `c_0`
function.  Therefore

```text
c_0(G) subset E(G).                                   (10.2)
```

So (10.1) refutes a claim that every multiple correlation is one bounded
Hilbert coefficient, and it forces the `B`-norms of finite coefficient
approximants to diverge.  It does not refute membership in `E`, and it does
not by itself decide the internal density condition (3.5) for the full
graph compactification.

The standard-form, continuous-field, and partition failures above already
occur in Bernoulli systems, despite their mixing of all orders.  They are
therefore genuine failures of the proposed constructions, not evidence for
a bad dynamical joining.

All arguments are insensitive to a root cone.  Replacing `v_i` by `-v_i`
interchanges the two limits in (3.1), and finite coordinate permutations
are handled by the labelled direct sums in Theorem 2.1.  Negative times and
common-shift normalization cause no change.  The remote Hilbert space is
`L^2(mu^(r-1))`, so Sections 2, 7, 8, and 9 apply verbatim for every fixed
`r>=3`; no unjustified induction from `r=3` is used.

---

## 11. Exact reopen condition

The strongest surviving theorem in this branch is:

```text
the first directional image pX_gr is Hilbert-representable,
but every Hilbert factor of X_gr identifies pDelta with Pi.              (11.1)
```

To close the least-order induction by this route one would need one of the
following genuinely new origin-sensitive statements.

1. An internal `B(G)` graph correlation, or a family satisfying (3.5),
   which separates `lambda` from `Pi`.
2. A norm-continuous, adjointable extension of the pure-top conditional
   columns across the singular graph boundary.
3. A continuity theorem identifying the independent-index Ellis product
   (9.4) with the same-index categorical fusion (9.5) on the nonzero top
   sector.
4. A uniformly bounded finite-partition spatialization which retains both
   the diagonal state and the exact group law for unbounded root-proper
   configurations.

Each assertion would combine with (0.1) and Theorem 3.1 or positivity to
force `lambda=Pi`.  None follows from common cyclic spatialization alone.
The R-250 joining-shaped marker already shows that positivity, graphness at
isolated points, parastrophes, and literal semigroup nilpotence are
insufficient without the common `T`; the present branch shows exactly why
the common `T` still fails to produce the desired Hilbert adjoint by every
standard spatialization.

Status: completed origin-sensitive Hilbert/module audit.  Reopen only with
an explicit construction satisfying one of items 1--4, not with a
relabeling of group inversion as categorical transpose.
