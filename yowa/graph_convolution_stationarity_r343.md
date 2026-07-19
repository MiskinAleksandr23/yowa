# R-343 — Graph-grid convolution stationarity and the typed shared-middle boundary

## 0. Scope and outcome

Work at the least possibly failed order `r=3`.  Let the hard compressed
line law be a proper-product full-division joining on

```text
Z_0 times Z_1 times Z_2,
z_2=F(z_0,z_1),                                      (0.1)
```

and write

```text
S_a:Z_0->Z_2,             S_a(x)=F(x,a),             (0.2)
```

for its row sections.  The section law is `kappa=Law(S_A)` for
`A~mu_1`, and

```text
nu=check(kappa)*kappa=Law(S_B^(-1)S_C)               (0.3)
```

for independent `B,C~mu_1`.

This note translates the sufficient identity from R-337,

```text
kappa*nu=kappa,                                      (0.4)
```

into one exact finite evaluation diagram and then locates that diagram in
the ordered same-marked-row graph hierarchy.

The translation is exact.  If `A,B,C` are independent section parameters,

```text
Psi=S_A S_B^(-1) S_C,                                (0.5)
```

`U,V` are independent inputs, and `D` is the unique row section through
the first evaluation pair `(U,Psi(U))`, then

```text
Law(D)=kappa,
kappa*nu=kappa
  iff D(V)=Psi(V) almost surely.                      (0.6)
```

Thus independent stationarity is not an infinite or topological slogan:
it is the assertion that a row selected by one random evaluation of the
ternary composite agrees at one second independent evaluation.

The graph audit gives two separate failures.

1. A two-scale southeast corner realizes one evaluation of
   `S_B^(-1)S_C`, but the two section variables occur in a shared-output
   coupling.  Their independence is not supplied by the iid open core.
2. A three-scale staircase realizes one evaluation of (0.5), at the exact
   cells

   ```text
   020--120--220,
   200--210--220,
   200--201--202.                                    (0.7)
   ```

   It neither puts the three section parameters in the iid open core nor
   supplies a second evaluation with those same three row maps.  In a
   `3 by 3 by 3` grid, the type patterns `120,210,201` uniquely determine
   the three axis lines, so reusing any one of those parameter cells repeats
   the same line and hence the same input.  The selector `D` joins the
   diagonal endpoints `020` and `202`; they are not an axis line.

Consequently the hierarchy supplies only shared-middle evaluations.  It
does not supply (0.4), even after granting every hard division.  Repeating
the graph construction at another ordered depth gives another coupled
staircase, not an independent convolution step on the fixed section law.

There is a useful approximate endpoint.  If section laws `kappa_j` converge
weakly and their independent stationarity defects tend to zero, then the
limit is a compact Haar torsor.  For one fixed law it is enough that the
Cesaro independent-convolution orbit have a subsequence returning weakly
to `kappa`.  Neither condition follows from the graph hierarchy because
the hierarchy contains no independent-convolution orbit.

The order-six nonmedial Latin table of R-306 is an exact stress.  It
satisfies every hard line, division, shared-cell, and iid-root identity
used in the finite evaluation diagram, but

```text
||kappa*nu-kappa||_TV=4/9.                            (0.8)
```

Under the canonical two-evaluation coupling in (0.6), the missing eighth
line fails with probability

```text
P{D(V)!=Psi(V)}=16/81.                               (0.9)
```

All convolution powers are tight in this finite example.  The displacement
support generates a group of order `24`, and

```text
kappa*nu^(*n) -> uniform measure on a 24-point coset,
||uniform_coset-kappa||_TV=3/4.                      (0.10)
```

Thus convolution tightness by itself does not replace stationarity or
mean return.

---

## 1. Sharp section notation

Let `(Z_i,A_i,mu_i)` be standard probability spaces.  Assume that the law

```text
lambda(dx,da,dz)
 =mu_0(dx)mu_1(da)delta_(F(x,a))(dz)                 (1.1)
```

has product two-coordinate marginals and that every two coordinates
determine the third.  After the usual strictification, there are jointly
measurable divisions and a jointly measurable section family

```text
S_a(x)=F(x,a),
S_a^(-1)(z)=D_0(a,z).                                (1.2)
```

Every `S_a` is a measure-preserving mod-zero isomorphism from `Z_0` to
`Z_2`.

Let

```text
I=Iso((Z_0,mu_0),(Z_2,mu_2))                         (1.3)
```

with its weak Polish torsor structure, and let

```text
Phi(a)=S_a,               kappa=Phi_*mu_1.           (1.4)
```

Sharpness says that for `mu_0`-almost every `x`, evaluation

```text
ev_x:(I,kappa)->(Z_2,mu_2),       phi |->phi(x),      (1.5)
```

is a mod-zero isomorphism.  Equivalently, there is a jointly measurable
inverse selector

```text
H:Z_0 times Z_2->I,
H(x,z)(x)=z,
H(x,S_a(x))=S_a                                    (1.6)
```

for `mu_0 times mu_2`-almost every pair and for the corresponding section
law.  As in R-327, evaluation always means the fixed jointly measurable
representatives; no point evaluation of an arbitrary equivalence class is
being chosen.

For `phi in I`, let

```text
V_phi:L2(mu_2)->L2(mu_0),       V_phi f=f o phi.      (1.7)
```

The product `(x,z)` marginal of (1.1) is exactly

```text
int_I V_phi dkappa(phi)=Pi_(0<-2),                   (1.8)
```

the constants operator between the two role spaces.

Choose a torsor origin only when writing convolutions.  All composite maps
below are origin-independent because the expression

```text
A B^(-1) C:Z_0->Z_2                                (1.9)
```

is intrinsically typed.

---

## 2. A finite evaluation criterion for independent stationarity

Let `A,B,C` be independent `I`-valued variables with law `kappa` and put

```text
Psi=A B^(-1) C.                                     (2.1)
```

Let `U,V` be independent with law `mu_0`, independently of `A,B,C`, and
define

```text
D=H(U,Psi(U)).                                      (2.2)
```

### Theorem 2.1 (two-evaluation stationarity test)

With the notation above,

```text
Law(Psi)=kappa*check(kappa)*kappa=kappa*nu,           (2.3)
Law(U,Psi(U))=mu_0 times mu_2,                       (2.4)
Law(D)=kappa.                                        (2.5)
```

Moreover, the following are equivalent:

```text
(i)   kappa*nu=kappa;
(ii)  D=Psi as mod-zero maps almost surely;
(iii) D(V)=Psi(V) almost surely.                     (2.6)
```

#### Proof

Equation (2.3) is the definition of convolution after a torsor origin is
chosen.  For (2.4), the pullback of (2.1) is

```text
V_Psi=V_C V_B^* V_A.                                (2.7)
```

Independence and (1.8) give

```text
E V_Psi
 =(E V_C)(E V_B^*)(E V_A)
 =Pi_(0<-2)Pi_(2<-0)Pi_(0<-2)
 =Pi_(0<-2).                                        (2.8)
```

Testing (2.8) on indicator functions is exactly (2.4).  Since `H` sends
`mu_0 times mu_2` to `kappa`, (2.5) follows.

Assume (i).  For `kappa`-almost every section `psi` and `mu_0`-almost every
`u`, sharpness gives

```text
H(u,psi(u))=psi.                                    (2.9)
```

Apply this to the law of `Psi`; then `D=Psi`, proving (ii).  The implication
(ii)=>(iii) is immediate.

Finally assume (iii).  Conditional on `(A,B,C,U)`, the independent variable
`V` has law `mu_0`.  Hence (iii) and Fubini give

```text
mu_0{v:D(v)!=Psi(v)}=0                               (2.10)
```

almost surely.  Thus `D=Psi` as mod-zero maps.  Equations (2.3) and (2.5)
then give (i).  QED.

The point of Theorem 2.1 is that agreement at `U` is tautological by the
definition of `D`; agreement at one *independent* probe `V` is the whole
stationarity assertion.

### 2.1 Intrinsic approximate defect

Choose a countable probability-algebra generator `(E_n)` of `Z_2` and put

```text
d_I(phi,psi)
 =sum_(n>=1)2^(-n)
   mu_0(phi^(-1)E_n triangle psi^(-1)E_n).           (2.11)
```

After deleting repetitions, this is a bounded separating metric on
mod-zero measure-preserving maps and generates their strong/weak Koopman
topology on a fixed isomorphism torsor.  Under the canonical coupling
(2.1)--(2.2),

```text
W_(d_I)(kappa*nu,kappa)
 <=E d_I(Psi,D).                                    (2.12)
```

In particular, a graph argument which made the right side zero would prove
(0.4).  Controlling only the first evaluation gives no term in (2.12),
because `D(U)=Psi(U)` holds identically for every section law.

---

## 3. The two-scale shared-output corner

Let `X_ij` denote the full source bundle at cell `(i,j)` of the ordered
two-scale graph limit, and write

```text
X_(ij,k)=pi_k(X_ij).                                  (3.1)
```

Every row and every column has the external line law (0.1), with the factor
type tied to the corresponding coordinate position.  At the southeast
corner set

```text
u=X_(02,0),       c=X_(12,1),
v=X_(20,0),       b=X_(21,1),
z=X_(22,2).                                           (3.2)
```

The last column and last row give, respectively,

```text
z=S_c(u),
z=S_b(v).                                             (3.3)
```

Therefore

```text
v=S_b^(-1)S_c(u).                                     (3.4)
```

This is an exact evaluation of a row displacement.  It is not an equality
of random maps, and it is not an independent convolution sample.

Indeed, the iid ordered open core is the family of full bundles

```text
(X_ij)_(i,j in {0,1}).                               (3.5)
```

Every variable in (3.2) lies on a terminal edge or at the far corner.
The open-core theorem therefore does not say that `b,c,u` have law
`mu_1 times mu_1 times mu_0`.  Individual proper line marginals give the
correct pair laws `(c,u)` and `(b,v)`, but there is no licensed inference
from those pair laws to joint independence across the shared output.

Algebraically, (3.3) is the shared-middle identity

```text
S_b(S_b^(-1)S_c(u))=S_c(u).                           (3.6)
```

It is the evaluation form of the cancellation

```text
B(B^(-1)C)=C,                                        (3.7)
```

not the independent law `kappa*check(kappa)*kappa=kappa`.

### 3.1 Complete two-scale section ledger

For comparison with the iid core, write

```text
A=X_00, B=X_01, C=X_10, D=X_11,
E=X_02, F=X_12, G=X_20, Hh=X_21, Q=X_22.             (3.8)
```

Then the four boundary outputs determined by the iid full core are

```text
E_2=S_(B_1)(A_0),       F_2=S_(D_1)(C_0),
G_2=S_(C_1)(A_0),       Hh_2=S_(D_1)(B_0).           (3.9)
```

Thus one map, `S_(D_1)`, is evaluated at two core inputs.  This does not
compose it with another row map: the resulting values are type-`2`
components of the edge bundles, while the last row and column require the
unexposed type-`0` and type-`1` components

```text
G_0,Hh_1,E_0,F_1.                                    (3.10)
```

Their only common equation is

```text
S_(Hh_1)(G_0)=Q_2=S_(F_1)(E_0),                      (3.11)
```

which is again the shared-output coupling (3.3).  This is the section-map
form of the typed closure obstruction in R-321.

---

## 4. The three-scale staircase

Use coordinates `(i,j,k) in {0,1,2}^3`.  The following three axis lines
meet in a staircase:

```text
axis 1: 020--120--220,
axis 2: 200--210--220,
axis 3: 200--201--202.                               (4.1)
```

Define the typed evaluations

```text
u=pi_0(X_020),       c=pi_1(X_120),
z=pi_2(X_220),
v=pi_0(X_200),       b=pi_1(X_210),
a=pi_1(X_201),       w=pi_2(X_202).                  (4.2)
```

The three line relations are exactly

```text
z=S_c(u),
z=S_b(v),
w=S_a(v).                                             (4.3)
```

Consequently

```text
w=S_a S_b^(-1)S_c(u).                                (4.4)
```

This is the strongest literal ternary-section identity in a three-scale
grid: one evaluation of the desired independent convolution composite.

### Proposition 4.1 (the staircase is not a stationarity diagram)

The ordered same-row hierarchy does not turn (4.4) into Theorem 2.1.
More precisely:

1. the hierarchy does not identify the joint law of `(a,b,c,u)` in (4.2)
   with `mu_1^3 times mu_0`;
2. no two- or three-scale axis-line diagram reuses the same three parameter
   cells `a,b,c` for a second input while retaining their section types;
3. the selector row through `(u,w)` is not an axis-line parameter in (4.1).

#### Proof

The depth-three iid open core consists of cells in `{0,1}^3`.  The cells
carrying `u,c,b,a` are `020,120,210,201`; each has a coordinate `2`.
Thus open-core productness does not apply.  Proper line or slab statements
give only the corresponding proper marginals, not the fourfold product
required in (2.1).

For the second assertion, observe first that one composite evaluation
requires three distinct axes.  The `C`- and `B`-lines share their
type-`2` output, so their axes are distinct.  The `B`- and `A`-lines share
their type-`0` input, so their axes are distinct.  If the `C`- and
`A`-axes were the same, the shared output and shared input would have to
have the same coordinate on that common axis because they lie on one
`B`-line; the former coordinate is `2` and the latter is `0`, a
contradiction.  Thus all three axes are distinct.  If the axes are ordered as
`(C,B,A)`, meaning evaluation by `S_c`, inversion by `S_b`, and evaluation
by `S_a`, their parameter cells have coordinate patterns

```text
c: (1,2,0) in (C,B,A)-order,
b: (2,1,0) in (C,B,A)-order,
a: (2,0,1) in (C,B,A)-order.                         (4.5)
```

Each pattern contains `0,1,2` exactly once.  In three dimensions it
therefore determines the ordered axes uniquely.  A second line using the
same parameter cell in the same role must use the same axis.  A parameter
cell together with its axis determines the entire axis line, so its input
cell is also the same.  Hence no second independent probe is present in a
`3 by 3 by 3` grid.  Replacing a parameter cell by a different cell which
happens to carry the same type-`1` value would require an equality of
factor values at distinct graph cells; no axis-line, division, returned-
source, or open-core identity supplies such an equality.

Finally, the start and end cells in (4.4) are `020` and `202`.  They differ
in all three coordinates, whereas an external graph line varies only one
coordinate.  Sharp division defines abstractly the row

```text
d=H(u,w),                                              (4.6)
```

but no cell of (4.1) carries `d` as the type-`1` parameter of a line with
endpoints `u,w`.  Thus even the first selector row in Theorem 2.1 is not a
returned graph line.  QED.

### 4.1 Ordered-limit audit

At physical scales `m_1,m_2,m_3`, the full cell `ijk` is observed at

```text
p_i(m_1)+p_j(m_2)+p_k(m_3).                          (4.7)
```

The hierarchy takes one scale limit at a time, with every test at the
already constructed level fixed.  Equations (4.3) are legitimate because
they are fixed axis-line support statements.  They do not identify the
iterated limit with a diagonal choice of the scales, and they do not make
the diagonal endpoints `020,202` into one occurrence of the original
marked row.

Repeating the construction at depth four gives another outer axis and
another coupled staircase.  It does not apply the probability kernel
`nu` independently to the fixed law `kappa`.  Accordingly neither
`kappa*nu^(*2)` nor the Cesaro orbit from Section 5 is represented by the
same-row recursion without an additional rematching theorem.

---

## 5. Approximate stationarity criteria which would suffice

The failure above is not caused by demanding exact equality too early.
There are weak approximate forms which would already imply the Haar
conclusion.

Fix a bounded compatible metric `d_G` on `G` and use the bounded-Lipschitz
metric

```text
d_BL(alpha,beta)
 =sup{|int f dalpha-int f dbeta|:
      ||f||_infinity<=1, Lip_(d_G)(f)<=1}.            (5.0)
```

Thus every defect below is uniform over the entire unit bounded-Lipschitz
class.  It is not convergence for one test chosen before the graph tuple.

### Theorem 5.1 (tight approximate stationarity)

Let `G` be a Polish group and let `kappa_j` be Borel probabilities such that

```text
kappa_j => kappa,
nu_j=check(kappa_j)*kappa_j,
d_BL(kappa_j*nu_j,kappa_j)->0.                        (5.1)
```

Then there are a compact subgroup `K<G` and `a in G` such that

```text
kappa=m_K*delta_a.                                   (5.2)
```

It is enough to assume uniform tightness of `(kappa_j)` and then make the
conclusion (5.2) for every weak cluster point.

#### Proof

Inversion, product measure, and multiplication are continuous for weak
convergence on a Polish group.  Hence

```text
nu_j=>check(kappa)*kappa=:nu,
kappa_j*nu_j=>kappa*nu.                              (5.3)
```

The last clause of (5.1) also makes `kappa_j*nu_j=>kappa`; therefore

```text
kappa*check(kappa)*kappa=kappa.                      (5.4)
```

Put `q=kappa*check(kappa)`.  Equation (5.4) gives

```text
q*q=q.                                               (5.5)
```

The idempotent-probability theorem for Polish groups makes `q=m_K` for a
compact subgroup `K`.  Equation (5.4) says `m_K*kappa=kappa`, while

```text
supp q=closure((supp kappa)(supp kappa)^(-1)).        (5.6)
```

Choosing `a` in `supp kappa` shows that this support is the single compact
coset `Ka`; left invariance then gives (5.2).  The cluster-point version is
the same proof after Prokhorov extraction.  QED.

### Theorem 5.2 (Cesaro return suffices)

For one probability `kappa` on `G`, put

```text
nu=check(kappa)*kappa,
sigma_N=(1/N)sum_(j=0)^(N-1) kappa*nu^(*j).          (5.7)
```

If some unbounded sequence `N_l` satisfies

```text
sigma_(N_l)=>kappa,                                  (5.8)
```

then `kappa=m_K*delta_a` as in (5.2).

#### Proof

For every bounded continuous `f`, telescoping gives

```text
|int f d(sigma_N*nu)-int f d sigma_N|
 <=2||f||_infinity/N.                               (5.9)
```

Convolution on the right by the fixed probability `nu` preserves weak
convergence.  Pass to the limit in (5.9) along (5.8) to obtain

```text
kappa*nu=kappa.                                      (5.10)
```

The proof of Theorem 5.1 now applies.  QED.

Theorem 5.2 needs only a tight Cesaro subsequence which returns to the
original section law; it does not demand one-step equality in advance.
The same-row hierarchy supplies neither (5.1) nor (5.8): its repeated
increments share graph cells, and there is no licensed replacement of
those couplings by the independent products in (5.7).

For a graph-hierarchy application, the index `j` in Theorem 5.1 would have
to run along the entire chosen bad tuple sequence (or a subsequence already
fixed to define the same limiting joining), and the supremum in (5.0) would
have to tend to zero with no test-dependent exceptional graph stage.  The
present cell identities give no such uniform defect estimate.

Theorem 5.2 is only a rigidity criterion for the hard section law.  Cesaro
return is not ordinary correlation convergence and is not substituted for
the ordinary multiple-mixing limit anywhere in this note.  Even if it were
proved, one would still have to use the resulting Haar structure to close
the hard endpoint and then return to the original arbitrary separated
tuple.  The theorem by itself proves no multiple-mixing limit.

Uniform tightness of the convolution powers alone is insufficient, as the
finite stress in Section 6 shows.

---

## 6. Exact order-six stress

Let `Q={0,1,2,3,4,5}`.  Let `S_a(x)` be the entry in displayed row `a` and
column `x` of the Latin table

```text
0 4 5 3 1 2
1 2 3 4 5 0
2 0 1 5 3 4
3 1 2 0 4 5
4 5 0 1 2 3
5 3 4 2 0 1.                                       (6.1)
```

Define the typed graph operation used above by

```text
F(x,a)=S_a(x).                                       (6.1a)
```

Thus the six displayed rows are literally the six section permutations in
(0.2); no convention change is made in the convolution count.  Write
`kappa` for their uniform law and

```text
nu=check(kappa)*kappa.                               (6.2)
```

Every row and column is a permutation.  Thus the uniform graph law has
all pair marginals product, every sharp division, and the selector `H`.
It is nonmedial: direct enumeration for the operation `F` in (6.1a) gives

```text
P_{a,b,c,d in Q}{
 F(F(a,b),F(c,d))!=F(F(a,c),F(b,d))
}=320/6^4=20/81.                                    (6.3)
```

For example the two sides at `(a,b,c,d)=(0,1,2,0)` are `3` and `0`.

### Proposition 6.1 (exact convolution and evaluation defects)

For the law in (6.2),

```text
|supp nu|=14,
|supp(kappa*nu)|=24,                                 (6.4)
```

and among the `6^3=216` ordered composites

```text
Psi=S_a S_b^(-1)S_c,                                (6.5)
```

the multiplicities are

```text
each of the six original rows: 20;
six outside permutations:       8;
twelve outside permutations:    4.                  (6.6)
```

Consequently

```text
(kappa*nu){original rows}=120/216=5/9,
||kappa*nu-kappa||_TV=4/9.                           (6.7)
```

For independent uniform `U,V`, let `D=H(U,Psi(U))` as in Theorem 2.1.
Every outside permutation in (6.6) disagrees with its selected row on
exactly `16` of the `36` ordered probe pairs `(U,V)`.  Therefore

```text
P{D(V)!=Psi(V)}
 =(96/216)(16/36)=16/81.                             (6.8)
```

#### Proof

Invert the six row permutations and enumerate the `36` differences
`S_b^(-1)S_c`.  Two permutations have multiplicity `6` and twelve have
multiplicity `2`, proving the first count in (6.4).  Multiplying on the
left by the six rows gives (6.6) and the second count in (6.4).

Each original row consequently has mass

```text
20/216=5/54                                           (6.9)
```

under `kappa*nu`, instead of `1/6=9/54`; the remaining mass `4/9` lies
outside the six-row support.  Hence

```text
(1/2)[6(4/54)+4/9]=4/9,                              (6.10)
```

which is (6.7).  For (6.8), for each `psi` outside the row set and each
`u`, choose the unique row through `(u,psi(u))`; inspection of the six
columns gives `20` agreements and `16` disagreements over all `(u,v)`.
All outside composite multiplicities total `96`, giving (6.8).  QED.

### 6.1 The seven-line circuit

The stress satisfies not merely isolated divisions but every identity used
in Theorem 2.1 before the missing second evaluation.  Take independent
uniform

```text
a,b,c,x,u in Q.                                      (6.11)
```

For `t in {x,u}`, define

```text
z_t=S_c(t),
v_t=S_b^(-1)(z_t),
w_t=S_a(v_t),                                        (6.12)
```

and let `d` be the unique row parameter satisfying

```text
S_d(x)=w_x.                                          (6.13)
```

The seven graph lines

```text
(c,x,z_x), (b,v_x,z_x), (a,v_x,w_x),
(c,u,z_u), (b,v_u,z_u), (a,v_u,w_u),
(d,x,w_x)                                             (6.14)
```

all have the same uniform proper-product hard Latin line law.  Every
shared variable in (6.14) is literal, all divisions hold pointwise, and
the root variables in (6.11) are iid.  The proposed eighth line

```text
(d,u,w_u)                                             (6.15)
```

fails with the probability (6.8).

Indeed, for each `t`, the pair `(c,t)` is product and `z_t=S_c(t)`;
`z_t` is uniform and independent of `b`, so `(b,v_t,z_t)` is the same
uniform graph law; and `a` is independent of `v_t`, giving the third line.
Equation (2.4) makes `(x,w_x)` product, and sharp selection then makes
`(d,x,w_x)` the uniform graph law as well.  No joint independence of all
seven displayed lines is asserted or needed.

Thus a finite proof using only the individual graph lines, their shared
cells, sharp divisions, and independence of the named root variables
cannot derive stationarity.  The typed square of R-321 uses the same
external table, an iid full-state open core, all eighteen external
parastrophes, and all internal cell divisions; its section law is precisely
the law whose defect is (6.7).

### 6.2 Tight powers do not repair the defect

The support of `nu` generates a permutation group `K` of order `24`.
All six row permutations lie in one right coset of `K`.  Since

```text
nu(e)=1/6>0                                           (6.16)
```

and the support generates `K`, the finite random walk is irreducible and
aperiodic.  Hence

```text
nu^(*n)->m_K,
kappa*nu^(*n)->uniform measure on the 24-point row coset.  (6.17)
```

The six original rows belong to that coset, so

```text
||kappa*nu^(*n)-kappa||_TV->1-6/24=3/4.              (6.18)
```

Every convolution power is supported on the same finite compact group;
uniform tightness is maximal.  Nevertheless neither one-step stationarity
nor the Cesaro return in Theorem 5.2 holds.

---

## 7. Quantifier and circularity audit

1. The independent variables in Theorem 2.1 live on an auxiliary product
   probability space.  They are not inferred from pairwise independence in
   a graph joining.
2. Equation (2.4) uses the exact sharp-section barycenter, not an assumption
   that pairwise independent joinings are product.
3. The selector `H` is the jointly measurable Latin division from R-327.
   It is not point evaluation on arbitrary `Aut` equivalence classes.
4. The graph hierarchy provides the axis-line equalities in Sections 3--4
   after the declared ordered limits.  No two limits are exchanged and no
   common-scale diagonal is inserted.
5. The depth-three open core is iid, but none of the four variables needed
   in (4.4) lies wholly in that core.  No unproved extension of open-core
   independence is made.
6. Agreement at the selector input `U` is tautological.  The second probe
   `V` in Theorem 2.1 is indispensable and is not replaced by a moving
   graph cell.
7. Theorems 5.1--5.2 use independent convolution in the Polish group.
   Same-row depth recursion is not silently identified with that operation.
8. The finite table is a stress for the finite identities, not a mixing
   zero-entropy off-diagonal counterexample.
9. The total-variation, evaluation, and limiting-walk defects are distinct:
   respectively `4/9`, `16/81`, and `3/4`.
10. The Cesaro criterion in Theorem 5.2 is not a replacement for ordinary
    convergence along the original separated tuple.
11. Nothing here promotes the hard typed endpoint to the unrestricted
    multiple-mixing theorem; the soft-to-hard step remains separate.

---

## 8. Registry ledger

### Proposed mechanism

Use the same-marked-row hierarchy to show that the sharp section law is
stationary under an independent section displacement, then apply the
R-337 idempotent-probability theorem to obtain a compact Haar torsor.

### Strongest rigorous lemmas

Theorem 2.1 gives an exact finite two-evaluation characterization of
`kappa*(check(kappa)*kappa)=kappa`.  Sections 3--4 locate the maximal
two- and three-scale graph identities cell by cell.  Theorems 5.1--5.2
show that either vanishing approximate stationarity defects under tight
weak convergence or one Cesaro independent-walk return already suffices
for the compact Haar conclusion.

### Exact unresolved step

Produce, from the ordered one-source graph hierarchy, a second independent
evaluation of the same ternary section composite, or an origin-preserving
rematching theorem which replaces the shared-output staircase law by the
independent convolution law.  Equivalently, prove one of (5.1) or (5.8)
for the actual limiting section law.

### Strength classification

This is narrower than the full conjecture because it begins after a hard
sharp typed Latin endpoint has already been obtained.  Within that endpoint
the missing rematching statement is genuinely additional: the finite
order-six model satisfies every graph/evaluation identity used here and
has a fixed positive defect.

### Concrete tests

The R-321 typed two-scale square; the depth-three staircase
`020-120-220`, `200-210-220`, `200-201-202`; the seven-line sharp Latin
circuit; and the order-six permutation random walk.

### Adversarial objections remaining

Higher depth might contain an origin-specific non-finite rematching not
visible in a three-scale grid.  No finite Latin stress has one-automorphism
off-diagonal provenance.  Uniform convolution tightness alone is refuted,
but an additional dynamic return identity could still force Theorem 5.2.

**Status:** completed/registered as the graph-convolution stationarity and
typed shared-middle audit; not a proof of the unrestricted induction step.
