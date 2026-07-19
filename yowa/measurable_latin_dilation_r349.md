# R-349 — Exact measurable Latin dilations: the countable-output theorem, the relative-refinement gap, and the process audit

## 0. Outcome

Let `lambda` be a pairwise-independent joining of three standard probability
spaces.  The desired dilation consists of atomless standard probability spaces

```text
(Y_i,nu_i),                 pi_i:Y_i->X_i,             i=0,1,2,
```

and a jointly measurable full Latin operation

```text
Q:Y_0 times Y_1 -> Y_2                                   (0.1)
```

such that the graph law of `Q` projects under `pi_0 times pi_1 times pi_2`
to `lambda`.  Full Latin means that almost every row and almost every column
of `Q` is a measure-preserving mod-zero isomorphism.  Equivalently, there are
jointly measurable divisions and each two fine coordinates determine the
third.

This note gives four conclusions.

1. **There is an exact positive theorem when one coarse marginal is
   countable.**  The other two coarse spaces may be arbitrary standard
   spaces.  In particular every finite pairwise-independent table, with
   arbitrary real rather than rational weights, has an exact atomless full
   measured Latin dilation.  The only imported result is Sudakov's measurable
   disjoint-graph decomposition of a bounded doubly stochastic density.
2. **The construction gives a hard one-sided purification for every standard
   joining, but not divisions.**  For a diffuse third marginal, its singleton
   colour classes have product measure zero.  The countable-output proof does
   not simultaneously factor these null fibres into a measurable Latin
   coordinate.
3. **Independent finite dilations do not prove the general theorem.**  An
   inverse limit works if a precise Latin refinement square commutes at every
   level.  Neither Hilton's theorem nor the measurable doubly stochastic
   decomposition supplies this relative refinement.  Adding an independent
   atomless coordinate merely rewrites the missing assertion as existence of
   a measurable field of skew Latin squares.  Cellwise conditioning is
   invalid because conditional refinement tables need not be pairwise
   independent.
4. **Static dilation, diagonal equivariance, and ordinary off-diagonal origin
   are three different assertions.**  At the process level, pairwise
   independence is required for the entire role processes.  A stationary XOR
   example is exactly Latin and pairwise independent at each time, and is
   exactly shift-equivariant, while two of its whole role processes are not
   independent.  Thus a per-time Hilton lift can leak the third coarse path.

No counterexample to the completely general static standard-space statement
is obtained here.  The honest boundary is an exact relative measurable
one-factorization/refinement theorem.  Finite approximation, Latinon
compactness, and a Loeb ultralimit do not establish that theorem.  The
dynamical and off-diagonal strengthenings remain strictly farther away.

No Laurent-module assertion is used in this note.

---

## 1. Exact formulation

Let `(X_i,mu_i)`, `i=0,1,2`, be standard probability spaces and let
`lambda` be a probability measure on their product satisfying

```text
(pr_i,pr_j)_*lambda = mu_i times mu_j       for i != j.   (1.1)
```

An **atomless full measured Latin dilation** of `lambda` is the following
data.

* Each `(Y_i,nu_i)` is an atomless standard probability space and
  `pi_i:(Y_i,nu_i)->(X_i,mu_i)` is measure preserving.
* The map `Q:Y_0 times Y_1->Y_2` is jointly measurable.
* For `nu_0`-almost every `y_0`, the map

  ```text
  y_1 |-> Q(y_0,y_1)
  ```

  is a measure-preserving mod-zero isomorphism from `Y_1` to `Y_2`; for
  `nu_1`-almost every `y_1`, the analogous column map from `Y_0` to `Y_2`
  is a measure-preserving mod-zero isomorphism.
* If

  ```text
  eta(dy_0,dy_1,dy_2)
    =nu_0(dy_0)nu_1(dy_1)delta_(Q(y_0,y_1))(dy_2),       (1.2)
  ```

  then

  ```text
  (pi_0 times pi_1 times pi_2)_*eta=lambda.              (1.3)
  ```

The row and column inverses give jointly measurable divisions

```text
D_1:Y_0 times Y_2->Y_1,       D_0:Y_1 times Y_2->Y_0,  (1.4)
```

with the usual four inverse identities almost everywhere.  Conversely,
jointly measurable measure-preserving divisions give the section-isomorphism
formulation above.

In probability-algebra language, (1.2) is a standard probability algebra
`H` with three atomless subalgebras `A_i` such that

```text
A_i independent A_j,           A_i join A_j=H           (i!=j),  (1.5)
```

and the three coarse role algebras embed in the respective `A_i` with joint
law `lambda`.  The generation clauses in (1.5), not pairwise independence,
are what are lost most easily under a limit.

---

## 2. The one imported measurable one-factorization theorem

The exact form needed below is the following bounded-density consequence of
Sudakov's theorem.

### Theorem 2.1 (Sudakov, disjoint-graph form)

Let `(R,rho)` and `(S,sigma)` be atomless standard probability spaces.  Let

```text
kappa(dr,ds)=f(r,s)rho(dr)sigma(ds)                     (2.1)
```

be a probability measure whose two marginals are `rho` and `sigma`, where
`f` is nonnegative, measurable, and essentially bounded.  Then there are a
standard probability space `(W,omega)` and a jointly measurable family

```text
Phi:W times R->S,             Phi_w(r)=Phi(w,r),         (2.2)
```

with these properties.

1. For `omega`-almost every `w`, `Phi_w` is a
   measure-preserving mod-zero isomorphism from `(R,rho)` to `(S,sigma)`.
2. The graph measures have barycentre `kappa`:

   ```text
   integral_W (id,Phi_w)_*rho domega(w)=kappa.           (2.3)
   ```

3. Representatives may be chosen so that these graphs are pairwise disjoint
   and arise from a measurable partition.  Equivalently, after discarding
   null sets,

   ```text
   J:W times R->R times S,       J(w,r)=(r,Phi_w(r)),    (2.4)
   ```

   is a measure-space isomorphism from
   `(W times R,omega times rho)` onto `(R times S,kappa)`.

The inverse description using `(w,s)|->(Phi_w^(-1)(s),s)` holds as well.
The theorem is transported between arbitrary atomless standard spaces by
mod-zero identifications with the unit interval.

The barycentric statement and the stronger disjoint-graph/measurable-
partition clause are recorded in A. Iwanik, *A property of doubly stochastic
densities*, Acta Univ. Carolinae Math. Phys. 30 (1989), 65--67, as a
reformulation and consequence of V. N. Sudakov's Proposition 42 and Theorem 8.
The present argument uses only the bounded special case `f=1_E/delta`.

The parameter space can be taken atomless in that special case.  Indeed, for
almost every `r`, the conditional measure

```text
f(r,s)sigma(ds)                                             (2.5)
```

is nonatomic.  Disjointness makes `w|->Phi_w(r)` injective modulo null sets.
An atom of `omega` would therefore create an atom in (2.5), a contradiction.

The measurable-partition clause is essential.  A convex barycentric
representation by graph measures without disjointness would not define the
unique output label used below.

---

## 3. Exact dilation when the third marginal is countable

### Theorem 3.1 (countable-output exact Latin dilation)

Assume (1.1) and assume that `X_2=C` is countable modulo null sets.  Write

```text
gamma_c=mu_2({c}),              C_+={c:gamma_c>0}.       (3.1)
```

Then `lambda` has an atomless full measured Latin dilation.  The conclusion
is exact and uses no rationality assumption.

#### Proof

Because `X_0` and `X_1` are independent, disintegrate `lambda` as

```text
lambda(dx,dy,{c})
  =mu_0(dx)mu_1(dy) k_c(x,y),                           (3.2)
```

where, measurably in `(x,y)`,

```text
k_c(x,y)>=0,                   sum_c k_c(x,y)=1.        (3.3)
```

The other two pair-product identities are exactly

```text
integral k_c(x,y)dmu_1(y)=gamma_c     for a.e. x,
integral k_c(x,y)dmu_0(x)=gamma_c     for a.e. y.       (3.4)
```

Let `T=R/Z` with Haar probability `m`, and put

```text
R=X_0 times T,       rho=mu_0 times m,
S=X_1 times T,       sigma=mu_1 times m.                (3.5)
```

Fix an enumeration of `C_+`.  For each `(x,y)`, partition the circle, modulo
endpoints, into half-open intervals `I_c(x,y)` having lengths `k_c(x,y)`.
The cumulative endpoints are measurable in `(x,y)`.  Define

```text
E_c={((x,u),(y,v)):u+v mod 1 belongs to I_c(x,y)}.       (3.6)
```

For `r=(x,u)` fixed, Haar translation and (3.4) give

```text
sigma({s:(r,s) in E_c})
 =integral k_c(x,y)dmu_1(y)=gamma_c.                    (3.7)
```

For `s=(y,v)` fixed, the column degree is likewise `gamma_c`.  Hence

```text
kappa_c=(1/gamma_c)1_(E_c)(rho times sigma)             (3.8)
```

is a doubly stochastic probability measure with density bounded by
`1/gamma_c`.

Apply Theorem 2.1 to `kappa_c`.  Obtain an atomless standard parameter space
`(W_c,omega_c)` and a measurable disjoint family of measure-preserving
isomorphisms

```text
Phi_(c,w):R->S,                 w in W_c,                (3.9)
```

whose graphs partition `E_c` modulo `rho times sigma`.  Set

```text
L=disjoint_union_(c in C_+) ({c} times W_c),
tau restricted to {c} times W_c =gamma_c omega_c.       (3.10)
```

For `(r,s) in E_c`, let `w_c(r,s)` be the unique graph label from the
measurable partition and define

```text
Q(r,s)=(c,w_c(r,s)).                                    (3.11)
```

This is jointly measurable modulo a product-null set.

For almost every fixed `r`, the set of `s` with colour `c` has measure
`gamma_c`; conditional on that set, the isomorphism (2.4) says that
`s|->w_c(r,s)` has law `omega_c` and is one-to-one modulo null sets.  Thus

```text
Q(r,.)_*(sigma)=sum_c gamma_c omega_c=tau,              (3.12)
```

and `Q(r,.)` is a mod-zero isomorphism from `S` to `L`.  Using the inverse
maps in Theorem 2.1 gives the same assertion for almost every column
`Q(.,s):R->L`.  Therefore `Q` is full measured Latin and has jointly
measurable divisions.  Explicitly, after the same conull choices as in
Theorem 2.1,

```text
D_1(r,(c,w))=Phi_(c,w)(r),
D_0(s,(c,w))=Phi_(c,w)^(-1)(s).                         (3.12a)
```

Finally set

```text
pi_0(x,u)=x,       pi_1(y,v)=y,       pi_2(c,w)=c.      (3.13)
```

By (3.6), Haar translation, and (3.2),

```text
(rho times sigma)
 {pi_0 in A, pi_1 in B, pi_2(Q(r,s))=c}
   =integral_(A times B) k_c(x,y)dmu_0(x)dmu_1(y)
   =lambda(A times B times {c}).                        (3.14)
```

This proves the exact projection identity.  The two input spaces are
atomless because of their circle factors, and `L` is atomless by the last
paragraph of Section 2.  QED.

### Corollary 3.2 (arbitrary real finite tables)

Let `A,B,C` be finite and let `p_(abc)` be nonnegative real numbers.  Put

```text
alpha_a=sum_(b,c)p_(abc),
beta_b =sum_(a,c)p_(abc),
gamma_c=sum_(a,b)p_(abc).                               (3.15)
```

After deleting zero-mass atoms, assume

```text
sum_c p_(abc)=alpha_a beta_b,
sum_b p_(abc)=alpha_a gamma_c,
sum_a p_(abc)=beta_b gamma_c.                           (3.16)
```

Then there are atomless standard spaces `R,S,L`, finite factor maps to
`A,B,C`, and a full measured Latin `Q:R times S->L` whose projected graph
cell masses are exactly `p_(abc)`.

For completeness, the balancing step in this case is completely explicit.
Take

```text
R=disjoint_union_a ({a} times T),       mass alpha_a m,
S=disjoint_union_b ({b} times T),       mass beta_b m,  (3.17)
q_(abc)=p_(abc)/(alpha_a beta_b).                       (3.18)
```

For each `(a,b)`, partition `T` into intervals `I_(abc)` of lengths
`q_(abc)`, and colour `((a,u),(b,v))` by `c` when
`u+v belongs to I_(abc)`.  The row and column degrees of colour `c` are

```text
sum_b beta_b q_(abc)=gamma_c,
sum_a alpha_a q_(abc)=gamma_c,                          (3.19)
```

and its `(a,b)` cell has mass

```text
alpha_a beta_b q_(abc)=p_(abc).                         (3.20)
```

Normalize each colour set and apply Theorem 2.1 exactly as in Theorem 3.1.
Thus R-346's rational Hilton dilation upgrades to an exact arbitrary-real
atomless dilation for every finite table.

---

## 4. What works for a diffuse output: exact one-sided purification

Now let all three coarse spaces be arbitrary standard spaces.  Disintegrate

```text
lambda(dx,dy,dz)
 =mu_0(dx)mu_1(dy)K_(x,y)(dz).                          (4.1)
```

There is a jointly measurable sampler

```text
G:X_0 times X_1 times T->X_2,
G(x,y,.)_*m=K_(x,y).                                   (4.2)
```

On `R=X_0 times T` and `S=X_1 times T`, define

```text
F((x,u),(y,v))=G(x,y,u+v mod 1).                        (4.3)
```

Then the projected triple `(x,y,F)` has law `lambda`.  Moreover, for fixed
`(x,u)`, integration first over `v` and then over `y` gives

```text
Law(F((x,u),(Y,V)))
 =integral K_(x,y)dmu_1(y)=mu_2,                        (4.4)
```

using independence of `X_0` and `X_2`.  The analogous column identity uses
independence of `X_1` and `X_2`.  Hence `(R,S,X_2)` is still pairwise
independent and `X_2` is exactly a measurable function of the first two fine
roles.

This is not a full Latin dilation.  A typical row of (4.3) is many-to-one,
and neither input can in general be recovered from the other input and the
output.  When `X_2` is countable, the positive-measure fibres

```text
E_c={F=c}                                                (4.5)
```

are exactly the biregular sets split by Theorem 2.1.  When `mu_2` is
nonatomic, each singleton fibre in (4.5) has product measure zero.  Theorem
2.1 does not provide a simultaneous measurable disjoint-graph factorization
of this uncountable null-fibre family.

Every finite partition of `X_2` turns (4.3) into the countable-output case,
so every finite observable has an exact dilation.  The issue is compatibility
of those exact dilations as the partitions refine, not their existence one at
a time.

---

## 5. The exact projective system that would solve the standard case

Choose increasing finite partitions `P_i^n` which generate the completed
sigma-algebra of `X_i`, and let `p^n` be the corresponding finite table of
`lambda`.  A sufficient projective construction consists, for every `n`, of

```text
(Y_i^n,nu_i^n),                 i=0,1,2,
Q_n:Y_0^n times Y_1^n->Y_2^n,
ell_i^n:Y_i^n->P_i^n,                                  (5.1)
```

where `Q_n` is full measured Latin and its labelled graph law is `p^n`, and
measure-preserving bonding maps

```text
theta_i^(n+1,n):Y_i^(n+1)->Y_i^n.                       (5.2)
```

They must satisfy label compatibility and the Latin homomorphism square

```text
coarsen(ell_i^(n+1))
   =ell_i^n theta_i^(n+1,n),                            (5.3)

Y_0^(n+1) times Y_1^(n+1)  -- Q_(n+1) -->  Y_2^(n+1)
          | theta_0 times theta_1                | theta_2
          v                                      v
Y_0^n     times Y_1^n        -- Q_n     -->  Y_2^n,     (5.4)

theta_2 Q_(n+1)
 =Q_n(theta_0,theta_1)                    a.e.          (5.5)
```

The division squares must commute as well:

```text
theta_1 D_1^(n+1)
 =D_1^n(theta_0,theta_2),
theta_0 D_0^(n+1)
 =D_0^n(theta_1,theta_2)                    a.e.        (5.6)
```

For honest full Latin maps, (5.6) follows from (5.5) after transporting the
appropriate pair-product measures, but it is useful to record it because it
is exactly what must survive the inverse limit.

### Proposition 5.1 (sufficiency of compatible refinements)

Data (5.1)--(5.6) give an exact standard atomless full Latin dilation of
`lambda`, provided the inverse-limit spaces are standard and at least one
atomless factor is retained in each marginal tower.

#### Proof

Take the countable inverse limits `(Y_i,nu_i)`.  Define `Q` and the divisions
coordinatewise.  Equations (5.5) and (5.6) make these definitions consistent;
countability makes them jointly measurable.  At every level the graph law
has all pair marginals equal to products, so the inverse-limit graph law does
as well.  The coordinatewise divisions show that every pair generates the
third inverse-limit coordinate.

The compatible partition names in (5.3) define factor maps `pi_i:Y_i->X_i`
modulo null sets.  Their graph law agrees with `lambda` on every product of
atoms from the generating partitions.  A monotone-class argument gives the
full projection identity.  A retained atomless factor makes each `Y_i`
atomless.  QED.

Thus the missing positive assertion can be stated cleanly:

> **Relative measurable outline-Latin refinement problem.**  Given one
> stage (5.1), and a finer pairwise-independent table consistent with its
> labels, construct a new full measured Latin stage and bonding maps for
> which (5.3)--(5.6) commute.

Theorem 3.1 constructs each horizontal row of this proposed tower.  It does
not construct a vertical arrow.

---

## 6. Adding atomless noise does not automatically give the vertical arrow

It is tempting to replace each `Y_i^n` by `Y_i^n times T` and apply the finite
theorem in the new circle coordinates.  Write the old operation as

```text
Q:Y_0 times Y_1->Y_2.                                  (6.1)
```

In this product-noise setup, after identifying the three fresh fibres with
an atomless standard `U`, every operation for which the bonding maps are the
coordinate projections has the skew form

```text
Q'((r,u),(s,v))
   =(Q(r,s), q_(r,s)(u,v)).                             (6.2)
```

For (6.2) to be full Latin, `q_(r,s)` must be a measurable field of full
Latin operations: for almost every fixed `r,s,u`, the map
`v|->q_(r,s)(u,v)` is measure preserving and invertible, and for almost every
fixed `r,s,v`, the analogous map in `u` has the same property.  A fixed
circle addition gives the harmless product extension, but it does not impose
the desired finer coarse law.

If refined factor labels are

```text
a'=A'(r,u),        b'=B'(s,v),        c'=C'(Q(r,s),w),
w=q_(r,s)(u,v),                                           (6.3)
```

then the target finer table requires the simultaneous equations

```text
integral 1_(A'=a')1_(B'=b')1_(C'=c')
 dnu_0(r)dnu_1(s)dm(u)dm(v)
   =p^(n+1)_(a'b'c')                                    (6.4)
```

together with (5.3).  Existence of the field `q_(r,s)` and of local label
maps satisfying all equations (6.4) is precisely a relative splitting
theorem.  The independent atomless coordinate supplies room; it does not
solve the equations.

### A finite warning against cellwise splitting

Let `R,S` be independent uniform variables in `Z/4Z` and put

```text
L=R+S mod 4.                                             (6.5)
```

This is already a finite full Latin graph law.  Coarsen all three roles by

```text
A=1_(R>=2),       B=1_(S>=2),       C=1_(L>=2).         (6.6)
```

The coarse triple is pairwise independent, because it is a coordinatewise
factor of a pairwise-independent triple.  But conditioned on the coarse cell

```text
(A,B,C)=(0,0,0),                                         (6.7)
```

the possible `(R,S)` pairs are

```text
(0,0), (0,1), (1,0),                                    (6.8)
```

each with conditional probability `1/3`.  Hence

```text
P(R=0|6.7)=P(S=0|6.7)=2/3,
P(R=0,S=0|6.7)=1/3 !=4/9.                               (6.9)
```

The conditional refinement table inside the old cell is not pairwise
independent and therefore is not an outline-Latin table to which Hilton or
Theorem 3.1 can be applied.  This does not obstruct a global refinement--the
original `Z/4Z` square is one.  It proves that conditioning on old colour
triples and independently splitting each cell is the wrong relative step.

If the new labels in (6.3) use only fresh noise with distributions depending
on the old coarse labels, then the conditional pair laws are forced to be
products and (6.9) is impossible.  A successful construction must exploit
the entire old fine points and route mass across the old cells while keeping
the square (5.4) commutative.  No such general relative theorem is supplied
by the static disjoint-graph decomposition.

---

## 7. Why compactness and ultraproducts do not fill the gap

After atomless standardization, a pairwise-independent joining is a measure
representation of a Latinon: it has all two-coordinate marginals equal to
products.  Latinon compactness and the theorem that every Latinon is
approximable by finite Latin squares therefore recover the finite-observable
statement.  A Latinon is distribution-valued; it need not be a deterministic
full measured operation with divisions.

The failure of a naive ultraproduct has a concrete model.  Let `G_n` be
finite cyclic groups with `|G_n|->infinity`, and let

```text
Q_n(x,y)=x+y.                                            (7.1)
```

Choose subsets `C_n subset G_n` of asymptotic density `1/2` whose nontrivial
normalized Fourier coefficients tend uniformly to zero.  Random balanced
sets have this property.  Put

```text
E_n={(x,y):Q_n(x,y) in C_n}.                            (7.2)
```

Fourier expansion and Cauchy--Schwarz give, uniformly over all
`A_n,B_n subset G_n`,

```text
| |E_n intersect (A_n times B_n)|/|G_n|^2
  -(1/2)|A_n|/|G_n| |B_n|/|G_n| | ->0.                 (7.3)
```

In a nonprincipal Loeb ultraproduct, let `E=[E_n]`.  Equation (7.3) says that
`E` is independent of every internal coordinate rectangle, hence by a
monotone-class argument of the sigma-algebra generated by the two coordinate
Loeb algebras.  Since `Loeb(E)=1/2`, `E` cannot itself belong to that product
sigma-algebra: otherwise independence from itself would give

```text
1/2=Loeb(E)=Loeb(E intersect E)=Loeb(E)^2=1/4.          (7.4)
```

Yet at every finite level `E_n=Q_n^(-1)(C_n)` is an exact output event of an
exact Latin square.  In the full Loeb algebra the internal operation still
exists, but its inverse image of the moving output event is not measurable
in the ordinary product of the two coordinate Loeb algebras.  Thus joint
measurability and pair-generation can escape through unbounded rectangle
complexity.

This is not a counterexample to the desired standard theorem.  A deliberately
compatible construction could keep the countably many target events under
control.  It is a counterexample to the inference

```text
exact finite pair-generation + compactness
       => standard measurable pair-generation.         (7.5)
```

The required additional input is exactly the compatible refinement square
of Section 5.

---

## 8. Static status after the audit

The following arrows are proved:

```text
countable coarse output
   => exact atomless full Latin dilation,                (8.1)

arbitrary standard output
   => exact hard output function with pairwise marginals,
      but no divisions,                                  (8.2)

compatible relative Latin refinements at all levels
   => exact standard atomless full Latin dilation.       (8.3)
```

The arrow from (8.2) to a compatible system in (8.3) is not proved.  Neither
the positive-measure disjoint-graph theorem, independent atomless fibres,
finite Hilton amalgamation, Latinon approximation, nor an ultraproduct gives
it automatically.

No measurable or information-theoretic obstruction to (8.3) is identified,
and the finite theorem rules out every finite-table obstruction.  Therefore
the general statement should not be labelled false on the basis of this
audit.  Its precise unresolved core is a simultaneous measurable
one-factorization of the diffuse colour kernel, equivalently the relative
outline-Latin refinement theorem in Section 5.

Set-theoretic amalgamation results for infinite Latin squares do not settle
this point: they do not provide the required standard Borel measurability,
measure preservation of sections, or compatibility with a prescribed
countable factor tower.

---

## 9. Exact diagonal equivariance is a process-level factorization

Suppose now that `lambda` is invariant under

```text
T_0 times T_1 times T_2.                                (9.1)
```

An equivariant dilation would require pmp automorphisms `S_i` of the fine
spaces, factor identities

```text
pi_i S_i=T_i pi_i,                                      (9.2)
```

and the exact covariance equation

```text
Q(S_0y_0,S_1y_1)=S_2 Q(y_0,y_1)             a.e.       (9.3)
```

Because `Q` has divisions, (9.3) is much stronger than invariance of one
three-coordinate law.  The maps

```text
(y_0,y_1)|->(y_0,Q(y_0,y_1)),
(y_0,y_1)|->(y_1,Q(y_0,y_1))                           (9.4)
```

are measure-space conjugacies

```text
(Y_0 times Y_1,S_0 times S_1)
   congruent (Y_0 times Y_2,S_0 times S_2)
   congruent (Y_1 times Y_2,S_1 times S_2).             (9.5)
```

Thus the problem is a distributed deterministic factorization of the whole
stationary law, not a one-time hardening.

For a finite-window approach, at window `[-N,N]` one must dilate the joint
law of the three entire role blocks

```text
(T_i^n x_i)_(|n|<=N),             i=0,1,2,              (9.6)
```

with pairwise product laws for the blocks.  The window dilations must have
restriction maps commuting with the Latin operation and divisions, and the
overlapping windows must induce one shift `S_i`.  Applying a finite theorem
separately at each time supplies none of this compatibility.

### Proposition 9.1 (stationary XOR leakage)

There is a stationary, exactly shift-equivariant, pointwise full-Latin
triple for which every same-time pair is independent but two whole role
processes are not independent.

#### Construction and calculation

Let `H=(H_n)_(n in Z)` be the stationary fair two-state Markov chain with

```text
P(H_(n+1)=H_n)=p,              0<p<1, p!=1/2.           (9.7)
```

It is mixing and is not the iid fair process.  Let `A=(A_n)` be an iid fair
bit process independent of the entire path `H`, and set

```text
R=A,             S=A xor H,             U=H.            (9.8)
```

For every `n`,

```text
U_n=R_n xor S_n.                                         (9.9)
```

Since `A_n` and `H_n` are independent fair bits, each pair among
`R_n,S_n,U_n` is independent.  The XOR operation is a full Latin square and
commutes exactly with the shift.

At the path level, `R` is iid fair.  Conditional on any fixed path `H=h`,
translation `A|->A xor h` preserves Haar measure on `{0,1}^Z`; consequently
`S` is iid fair and the pair `(S,H)` has product law.  The pair `(R,H)` also
has product law by construction.  But

```text
R xor S=H                                                 (9.10)
```

as whole paths.  If `R` and `S` were independent iid fair paths, their XOR
would be iid fair.  More explicitly,

```text
P((R_0 xor S_0)=(R_1 xor S_1))
 =P(H_0=H_1)=p,                                          (9.11)
```

whereas under the product of the `R`- and `S`-path laws the probability is
`1/2`.  Hence

```text
Law(R,S) != Law(R) times Law(S).                         (9.12)
```

All three marginal systems in this example are mixing.  The failure is not
a lack of stationarity, one-time balance, pointwise divisions, or covariance;
it is precisely leakage of the third path `H` into the pair `(R,S)`.

Therefore a per-time Hilton construction may satisfy every one-time outline
equation and still fail the pair-product requirement for the lifted role
processes.  Fresh coordinate-local process noise would preserve process
independence, but R-346's conditional-variance argument shows that such local
noise cannot harden a genuinely soft conditional kernel.  The correlated
fine labels needed for hardening must be built with the full window and
restriction constraints from the start.

No exact equivariant refinement theorem is proved here.  R-346's odd-tower
operations give approximate equivariance on a preassigned finite time set,
with an operation moving with the tower.  They do not provide a single fixed
`Q,S_0,S_1,S_2` satisfying (9.3).

---

## 10. Diagonal invariance does not preserve ordinary off-diagonal origin

Assume for this section that the three coarse roles are copies or factors of
one system `(X,mu,T)` and that `lambda` is an ordinary off-diagonal cluster,
for example

```text
(T^(n_0(k)),T^(n_1(k)),T^(n_2(k)))_*mu ->lambda.         (10.1)
```

An abstract static dilation of `lambda` forgets (10.1).  Even an exact
equivariant operation only proves diagonal invariance of its graph law.
Ordinary off-diagonal origin would require substantially more: one fixed
extension `(Y,nu,S)` of the source system, fixed role factor maps, and a
single sequence of power rows of `S` whose graph joinings converge to the
fine Latin graph law.  Pushing such a fine origin forward would recover
(10.1), but a coarse origin does not lift to it automatically.

Three existing mechanisms remain incompatible.

* A relatively independent or Bernoulli extension preserves the visible
  graph origin, but remote fibre labels become coordinate-local product
  noise.  Its limit is the soft joining with independent noise and cannot
  create divisions unless the coarse conditional kernel was already hard.
* The static Hilton/Sudakov dilations correlate the fine labels exactly as
  needed, but provide no representation of those labels by powers of one
  fixed extension automorphism.
* Odd Rokhlin towers give operations adapted to a chosen physical row and
  preserve that row approximately, but the operation moves with the row.
  Weak convergence cannot be tested on those moving graph sets.

Thus the implications are only

```text
fine ordinary off-diagonal origin
   => diagonal invariance and coarse ordinary origin,                  (10.2)
```

not conversely.  Any positive continuation must construct a correlated
extension carrying one fixed equivariant Latin operation and must retain the
same-source power-row tag through the construction.  Static measurable
dilation alone, even if the unresolved diffuse theorem is eventually proved,
will not supply that tag.

---

## 11. Quantifier ledger

The exact positive order in Theorem 3.1 is

```text
fix lambda with a countable output;
form one circle-balanced measurable colouring;
for each positive-mass colour apply the bounded-density disjoint-graph theorem;
assemble the graph labels into one atomless output space;
then verify all rows, columns, divisions, and the exact projected law.   (11.1)
```

For a general standard output, the presently justified order is only

```text
fix a finite output partition;
construct an exact dilation for that partition;
repeat for finer partitions.                                           (11.2)
```

One may not insert `choose compatible bonding maps` into (11.2) without a
relative theorem.  One may not replace those maps by an ultralimit, because
pair-generation is not closed under unbounded rectangle complexity.  In the
dynamical version, one must choose compatible whole-window dilations and a
single shift before asserting process pairwise independence or (9.3).  And
ordinary off-diagonal origin requires a single source extension and its
physical power rows in addition to all of the preceding data.
