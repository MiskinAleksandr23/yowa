# R-500: hard perfect secrets, the typed two-axis grid, and the missing iid interchange

## 0. Verdict

Let `r=s+1>=3`.  Let `(X,mu,T)` be mixing with zero entropy, let
`(Z,nu,S)` be a factor system, and suppose

```text
F:X^s->Z,
F(Tx_0,...,Tx_(s-1))=S F(x_0,...,x_(s-1))            (0.1)
```

is a nontrivial perfect secret.  Suppose more specifically that it is the
hard factor carried by a proper-product off-diagonal cluster `lambda` of
one separated row of powers of `T`.  Thus there is a factor map

```text
d:X->Z,       dT=Sd,                                  (0.2)
```

such that, after orienting role `s` as the target,

```text
d(x_s)=F(x_0,...,x_(s-1))                 lambda-a.s. (0.3)
```

The exact conclusion of the genuine two-axis sum grid is a **lifted typed
interchange**, not an iid medial law for `F`.

Disintegrate the line joining as

```text
lambda(d x_0...d x_s)
 =mu^s(d x_0...d x_(s-1)) kappa_(x_0,...,x_(s-1))(d x_s).
                                                               (0.4)
```

Then

```text
kappa_x(d^(-1){F(x)})=1.                              (0.5)
```

In the forward ordered two-axis grid, let `A=(A_ij)_(i,j<s)` be
the iid open corner, let `C_j` be the completion below column `j`, and let
`R_i` be the completion to the right of row `i`.  Conditional on `A`,

```text
Law(C|A)=tensor_(j<s) kappa_(A_0j,...,A_(s-1)j),       (0.6)
Law(R|A)=rho_A,                                       (0.7)
```

where `rho_A` is a same-stage coupling supported on the prescribed row
secret fibers.  Its marginal becomes the row kernel only after the other
corner rows are averaged out; conditioning on the whole corner can retain
more dependence.  In particular `rho_A` is not licensed to be the product
of the row kernels.  The common bottom-right cell gives

```text
F(C_0,...,C_(s-1))=F(R_0,...,R_(s-1))                 (0.8)
```

almost surely.  Equivalently, for every bounded `phi` on `Z`,

```text
int phi(F(c)) product_j kappa_(A_(.,j))(d c_j)
 =int phi(F(r)) rho_A(d r)                            (0.9)
```

for `mu^(s^2)`-almost every `A`.

The reverse ordered grid interchanges the roles: its row completions are
conditionally independent and its column completions retain another
same-stage coupling.  There is no licensed identification of the two
ordered limits.  Replacing `rho_A` in (0.9) by the product of its row
marginals is exactly the missing independent-resampling step.

Consequently the currently certified identities do **not** prove

```text
(calC^(tensor s)) calC D
 =tau (calC^(tensor s)) calC D,                       (0.10)
```

where `calC:L2(X)->L2(X^s)` is the line cochannel, `Dg=g o d`, and
`tau` transposes the `s by s` leaf matrix.  Equation (0.10) is the iid
kernel interchange law.  If `d` is a mod-zero isomorphism, the completion
kernels in (0.4) are Dirac and (0.8) collapses to the usual iid medial
identity.  In the general factor case it does not.

The full forward and adjoint R-151 identities do not repair this gap.
They transport a medial defect from one face to the next; they do not
annihilate it or turn a synchronized boundary coupling into a relative
product.  An explicit all-depth hard counter-hierarchy below uses ordered
multiplication in `S_3`.  It is full Latin, stationary, mixing, positive,
proper-product, and satisfies every forward and adjoint face-cochannel
identity in every target orientation.  Its iid medial defect is nonzero at
every depth.  It is not a counterexample to the original dynamical
problem: its graph joining is not an off-diagonal cluster of powers of its
marked shift.

The first missing origin identity is the finite same-source transpose law

```text
Gamma_m^(times r) Gamma_l
 =tau Gamma_l^(times r) Gamma_m,                      (0.11)
```

whose cells are literally

```text
T^(p_i(m)+p_j(l))x.                                   (0.12)
```

At the hierarchy level the missing assertion is

```text
eta_(d+1)=lim_m (Gamma_m^(d))_*eta_d,                 (0.13)
Gamma_m^(d)z=(S_d^(p_i(m))z)_(i in [r]).
```

The counter-hierarchy has face naturality but not (0.13).  For the genuine
one-`T` hierarchy, (0.11) holds before taking limits, but using it to prove
(0.10) would identify a same-index/synchronized coupling with an
independently resampled Fubini coupling.  No such conditional-kernel or
axis-exchange theorem is presently available.

Balanced slices also do not give Latin sections.  Thus R-128 applies only
after a common-space full-Latin operation and (0.10), or its deterministic
medial specialization, have been proved separately.  Under those extra
hypotheses measured Toyoda--Bruck rectification and the compact-affine
entropy theorem do give the desired contradiction.  They cannot be used
backwards to manufacture divisions or iid interchange.

The exact status is therefore:

```text
same-state Dirac graph output:       iid mediality forced (R-099);
typed hard factor output:            only lifted identity (0.8)--(0.9);
R-151 forward/adjoint identities:    medial defect transported, not killed;
balanced perfect-secret sections:    measure preserving, not necessarily Latin;
full one-T typed hard endpoint:       unresolved at independent resampling (0.10).
                                                               (0.14)
```

No mixing zero-entropy counterexample is claimed.

---

## 1. Setup and the hard factor cochannel

Normalize a separated row by

```text
p(m)=(p_0(m),...,p_s(m)),       p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)|->infinity.                  (1.1)
```

After passage to one ordinary joining subsequence,

```text
lambda_m
 =Law_mu((T^(p_i(m))x)_(i=0)^s) ->lambda.             (1.2)
```

Every proper marginal of `lambda` is product.  Orienting the last role as
target gives (0.4).  The cochannel and its Bayes adjoint are

```text
(calC f)(x_0,...,x_(s-1))
 =int f(y) kappa_(x_0,...,x_(s-1))(d y),              (1.3)

<calC f,h>_(mu^s)=<f,calC^*h>_mu.                    (1.4)
```

Let

```text
D:L2(Z,nu)->L2(X,mu),       Dg=g o d,                 (1.5)
C_F:L2(Z,nu)->L2(X^s,mu^s), C_Fg=g o F.              (1.6)
```

The hard relation (0.3) is exactly

```text
calC D=C_F.                                           (1.7)
```

In particular `C_F` is a unital multiplicative isometry.  Perfect privacy
gives

```text
C_F L2_0(Z) subset L2_0(X)^(tensor s).                (1.8)
```

This is the hard norm-one statement on the secret algebra.  It must not be
strengthened to either of the following:

```text
calC^*calC=I on all of L2(X);                         (1.9)
every section x_i |->F(x_0,...,x_(s-1)) is invertible. (1.10)
```

Neither follows from (1.7).  Even `C_F^*C_F=I` says only that the complete
deterministic map `F:X^s->Z` preserves its output law.  Its adjoint averages
over the fibers of `F`; it is not a coordinate division map.

The invariant factor identities are

```text
calC U_T=(U_T^(tensor s))calC,
D U_S=U_T D,
C_F U_S=(U_T^(tensor s))C_F.                          (1.11)
```

They likewise act diagonally on all input roles.  They supply no unequal
power identity and no section inverse.

---

## 2. The literal two-axis law

For two row indices `m,l`, put

```text
Z_ij^(m,l)=T^(p_i(m)+p_j(l))x,       0<=i,j<=s.       (2.1)
```

First let `l` tend to the row cluster while `m` is fixed.  The limiting
array is sampled as

```text
(Y_0,...,Y_s)~lambda,
Z_ij=T^(p_i(m))Y_j.                                   (2.2)
```

Then let `m` tend along a cluster.  Denote the resulting law by `eta`.
Every row and every column has law `lambda`, and

```text
A=(Z_ij)_(i,j<s)~mu^(s^2).                            (2.3)
```

Write

```text
C_j=Z_(s,j),             j<s,                         (2.4)
R_i=Z_(i,s),             i<s,                         (2.5)
B=Z_(s,s).                                             (2.6)
```

The letters `C,R` refer to column and row completions, respectively; `B`
is the bottom-right state.

### 2.1 The independent axis

At the intermediate law (2.2), the base variables

```text
Y_0,...,Y_(s-1)                                       (2.7)
```

are iid `mu`, because they are a proper marginal of `lambda`.  The first
`s` complete columns are therefore independent, each having the finite
graph-row law `lambda_m`.  Passing to the second limit gives the exact
joint marginal

```text
((A_(.,j),C_j))_(j<s)~lambda^(tensor s).              (2.8)
```

Disintegrating (2.8) over the iid corner proves (0.6):

```text
Law(C_0,...,C_(s-1)|A)
 =product_(j<s) kappa_(A_0j,...,A_(s-1)j).            (2.9)
```

This is genuine conditional independent resampling.  It is available on
only the axis whose base variables were made independent at the inner
limit.

### 2.2 The synchronized axis

Let

```text
rho_A=Law(R_0,...,R_(s-1)|A).                         (2.10)
```

Since row `i` has law `lambda`, averaging the `i`-th marginal of `rho_A`
over all corner rows other than row `i` gives

```text
int (pr_i)_*rho_(A_(i,.),A_-i) mu^(s(s-1))(d A_-i)
 =kappa_(A_(i,.)).                                    (2.11)
```

There is no pointwise conditional-marginal assertion before the integral
in (2.11): the other corner rows can carry information about the common
hidden source.  The hard row relations do give the pointwise support

```text
rho_A{r:d(r_i)=F(A_(i,.)) for every i}=1.             (2.12)
```

Before the outer limit, all `R_i` have the form

```text
R_i=T^(p_i(m))Y_s                                    (2.13)
```

with the same `Y_s` and the same stage `m`.  The conditional law `rho_A`
is the limiting same-index coupling left by (2.13).  Replacing it by

```text
product_(i<s) kappa_(A_(i,.))                         (2.14)
```

would discard precisely that common hidden row and resample the row
completions independently.

### 2.3 The bottom-right equality

Apply the hard line relation (0.3) to the `2s+1` relevant rows and columns.
For every `i,j<s`,

```text
d(R_i)=F(A_(i,.)),                                    (2.15)
d(C_j)=F(A_(.,j)).                                    (2.16)
```

The bottom row and right column give

```text
d(B)=F(C_0,...,C_(s-1)),                              (2.17)
d(B)=F(R_0,...,R_(s-1)).                              (2.18)
```

Hence (0.8) holds on the actual grid coupling.  Conditional expectation
of `phi(d(B))` given `A`, followed by (2.9)--(2.10), proves (0.9).

This is the strongest literal formula obtained from this ordered grid.
It retains all state variables in `X`.  The labels in (2.15)--(2.16) live
in `Z` and cannot be inserted into the `X`-slots of `F`.

### 2.4 The reverse ordered limit

If `m` is sent to the cluster first and `l` second, the same calculation
with the matrix transposed gives another grid law `eta^rev`.  Under that
law,

```text
Law(R|A)=product_i kappa_(A_(i,.)),                   (2.19)
Law(C|A)=rho^rev_A,                                   (2.20)
F(R)=F(C).                                            (2.21)
```

Finite-time commutativity says that the `(m,l)` grid is the transpose of
the `(l,m)` grid.  It does not say

```text
eta=eta^rev                                           (2.22)
```

and it does not place the independent laws (2.9) and (2.19) in one common
conditional coupling.  Equality (2.22), or merely equality of the
`F`-pushforwards of the two product kernels, is the missing axis-exchange
statement.

---

## 3. The iid interchange operator and the exact gap

For a function `h` on `X^s`, apply the Markov cochannel separately to its
`s` coordinates.  With the leaf coordinates grouped by columns,

```text
(calC^(tensor s)h)(A)
 =int h(c_0,...,c_(s-1))
       product_j kappa_(A_(.,j))(d c_j).              (3.1)
```

Taking `h=calC Dg=g o F` gives

```text
mathfrakB_col g
 :=(calC^(tensor s))calC Dg,

(mathfrakB_col g)(A)
 =int g(F(c)) product_j kappa_(A_(.,j))(d c_j).       (3.2)
```

Let `tau` transpose the leaf matrix.  Then

```text
mathfrakB_row:=tau mathfrakB_col                      (3.3)
```

uses the independent row kernels (2.14).  The iid stochastic
medial/interchange law is

```text
mathfrakB_col=mathfrakB_row.                          (3.4)
```

The actual forward grid proves instead

```text
(mathfrakB_col g)(A)
 =int g(F(r))rho_A(d r).                              (3.5)
```

The right side of (3.5) is not `(mathfrakB_row g)(A)` unless one proves

```text
F_*rho_A
 =F_* product_i kappa_(A_(i,.))                      (3.6)
```

for almost every `A`.  Equality of `rho_A` with that product is stronger
than needed; it would also strengthen the averaged marginal statement
(2.11) to a pointwise conditional one.  Even the quotient identity (3.6)
is not a stated face-cochannel consequence.

The Bayes adjoint does not change this.  Composing `calC^*` creates a
relative product: conditional draws are fresh and independent at each
vertex.  The physical grid keeps the single hidden state `Y_s` in (2.13).
These are different probability couplings.  Ordinary weak convergence of
the singular finite graph laws does not make their conditional kernels or
relative products converge.

This is the same-index versus independent-resampling discontinuity in its
minimal formula.

### 3.1 The same-state graph specialization

Suppose `d:X->Z` is a mod-zero isomorphism.  Transport the input measure to
`Z` and define

```text
Q(z_0,...,z_(s-1))
 =F(d^(-1)z_0,...,d^(-1)z_(s-1)).                    (3.7)
```

Equation (0.5) makes every completion kernel Dirac:

```text
kappa_x=delta_(d^(-1)F(x)).                           (3.8)
```

Thus `C` and `R` in Section 2 are deterministic functions of `A`, and
(0.8) becomes

```text
Q(Q(each row))=Q(Q(each column))                      (3.9)
```

for `nu^(s^2)`-almost every matrix.  This is exactly the R-099 iid medial
law.

Even (3.9) does not alone give Toyoda--Bruck.  One must also know that every
coordinate section of `Q` is invertible with jointly measurable divisions.
Under those full-Latin hypotheses, R-128 gives a compact abelian affine
model, and R-487's compact-affine entropy argument excludes mixing zero
entropy.

### 3.2 A sufficient weaker promotion

It would also suffice to prove that `calC Dg=g o F` factors through
`d` in every input coordinate at the next application.  Concretely, if
there were a measurable `Q:Z^s->Z` with

```text
F(x_0,...,x_(s-1))=Q(d(x_0),...,d(x_(s-1)))           (3.10)
```

and if the relevant completion quotient were Dirac at the level of `d`,
then (0.8) would give the medial law for `Q`.  Neither privacy nor the hard
norm-one identity (1.7) proves the coordinatewise factorization (3.10).

---

## 4. Balanced sections are not divisions

Perfect secrecy says that, for every coordinate `i` and almost every fixed
tuple of the other inputs,

```text
(x_i |->F(x_0,...,x_(s-1)))_*mu=nu.                  (4.1)
```

This is a measure-preserving section, not an invertible section.

For a finite literal example, let `X=Z/4Z` with uniform measure, let
`Z=Z/2Z`, and put

```text
F(x_0,...,x_(s-1))
 =x_0+...+x_(s-1) mod 2.                              (4.2)
```

Every section has two preimages of each output and (4.1) holds.  The output
is independent of every proper input coalition, but no section is a
bijection `X->Z`.

Even on equal atomless standard spaces, a measure-preserving section can
be many-to-one; circle doubling after addition is the standard example.
The hard pullback `C_F` is still an isometry in both examples.  Therefore
norm one, multiplicativity of the complete pullback, balanced slices, and
Bayes adjoints do not supply division maps.

A static Latin dilation adds auxiliary coordinates and changes the
marginal spaces.  It does not automatically commute with `T`, preserve the
finite power-row provenance, or form a compatible inverse system over
depth.  In the diffuse case a simultaneous equivariant full-Latin
refinement is itself an additional theorem.  It cannot be inserted before
R-128.

---

## 5. What the full face-cochannel identities actually propagate

Write the R-151 package abstractly as

```text
C_d:H_d->H_d^(tensor s),
J_d:H_(d-1)->H_d,                                     (5.1)

C_dJ_d=J_d^(tensor s)C_(d-1),                         (5.2)
C_d^*J_d^(tensor s)=J_dC_(d-1)^*.                     (5.3)
```

The same formulas hold for every licensed face and every target
orientation.  Define the parallel two-level branching operator

```text
B_d=(C_d^(tensor s))C_d:
       H_d->H_d^(tensor s^2),                         (5.4)
```

and let `tau` transpose the `s by s` tensor coordinates.  The medial
defect is

```text
Delta_d=B_d-tau B_d.                                  (5.5)
```

Iterating (5.2) gives

```text
B_dJ_d=J_d^(tensor s^2)B_(d-1),                       (5.6)
Delta_dJ_d=J_d^(tensor s^2)Delta_(d-1).               (5.7)
```

Using (5.3) gives the reverse identity

```text
Delta_d^*J_d^(tensor s^2)=J_dDelta_(d-1)^*.           (5.8)
```

Thus a nonzero old-face medial defect is an isometric subdefect at every
later depth.  The full forward and adjoint package preserves it in both
directions.  Nothing in (5.2)--(5.3) says

```text
Delta_0=0.                                            (5.9)
```

Nor do the positive-channel identities help.  If `P_d=C_d^*C_d`, then

```text
P_dJ_d=J_dP_(d-1).                                    (5.10)
```

At a fully hard graph endpoint one can have `P_d=I` and simultaneously
`Delta_d!=0`.  Isometry is a norm statement; mediality is an equality
between two different tensor wirings.

---

## 6. Explicit nonmedial hard all-depth cochannel hierarchy

This section gives the promised sharp stress for (5.2)--(5.3).  It is a
hierarchy of stationary private graph channels with all coordinate-face
naturality.  It is deliberately not called an R-109 graph-origin cube.

### 6.1 The nonmedial quasigroup

Let

```text
G=S_3                                                     (6.1)
```

with uniform measure, and define the ordered `s`-ary product

```text
q(g_1,...,g_s)=g_1g_2...g_s.                          (6.2)
```

Every coordinate section is a bijection: after fixing all other inputs and
the output, the missing input is recovered using left and right inverses.
Consequently the graph law

```text
Y_1,...,Y_s iid Haar(G),       Y_0=q(Y_1,...,Y_s)     (6.3)
```

has product law on every proper family of the `s+1` roles.  It is a hard
full-Latin perfect secret.

It is not medial.  Choose noncommuting `b,c in S_3`, for example

```text
b=(12),       c=(23).                                 (6.4)
```

In an `s by s` matrix put `b` in cell `(1,2)`, `c` in cell `(2,1)`, and
the identity in every other cell (for `s=2`, use the evident `2 by 2`
matrix).  Row-first evaluation gives

```text
bc,                                                     (6.5)
```

while column-first evaluation gives

```text
cb.                                                     (6.6)
```

They are distinct.  Since the uniform iid matrix has full support, the
medial identity fails on a set of positive probability.

### 6.2 Marginal systems and faces

For `d>=0`, let

```text
V_d=[r]^d,
Omega_d=G^(Z times V_d),
mu_d=Haar product,                                    (6.7)
S_d=the shift in the Z coordinate.                    (6.8)
```

For every outer face `a in [r]`, let

```text
pi_(d,a):Omega_d->Omega_(d-1),
(pi_(d,a)x)_(n,v)=x_(n,(a,v)),                        (6.9)
```

and let `J_(d,a)f=f o pi_(d,a)`.  The `r` face systems are iid under
`mu_d`, so on centered spaces

```text
J_(d,a)^*J_(d,b)=0                  (a!=b).            (6.10)
```

All iterated face restrictions have their literal product laws.

Define coordinatewise ordered multiplication

```text
q_d:Omega_d^s->Omega_d,
[q_d(x^1,...,x^s)]_(n,v)
 =q(x^1_(n,v),...,x^s_(n,v)).                         (6.11)
```

It is shift equivariant and commutes with every face:

```text
pi_(d,a)q_d
 =q_(d-1)(pi_(d,a)x^1,...,pi_(d,a)x^s).              (6.12)
```

Let `Lambda_d` be the graph joining on `Omega_d^(s+1)` obtained by taking
`X^1,...,X^s` iid `mu_d` and setting `X^0=q_d(X^1,...,X^s)`.  Every proper
role family is product, every face of `Lambda_d` is `Lambda_(d-1)`, and
the joining is invariant and mixing under the diagonal shift.

### 6.3 Forward, adjoint, and rerooted identities

The target-zero cochannel is

```text
(C_df)(x^1,...,x^s)=f(q_d(x^1,...,x^s)).              (6.13)
```

It is a positive unital multiplicative isometry.  Privacy puts centered
functions in the pure top tensor space.  Formula (6.12) gives, pointwise,

```text
C_dJ_(d,a)
 =J_(d,a)^(tensor s)C_(d-1)                           (6.14)
```

for every face `a`.

The adjoint identity is equally literal.  Conditional on the complete
output `q_d(X^1,...,X^s)=y`, the inputs on different coordinate faces are
independent, and the conditional law on face `a` depends only on
`pi_(d,a)y`.  Therefore

```text
C_d^*J_(d,a)^(tensor s)
 =J_(d,a)C_(d-1)^*.                                   (6.15)
```

Equivalently, test both sides against a bounded function of `y`, split the
product Haar integral over the independent faces, and use (6.12).

Solving (6.2) for any input role gives a coordinatewise parastrophe.  Each
parastrophe also commutes with (6.9), so (6.14)--(6.15) hold in every
target-role orientation.  Equation (6.10) makes every cross-face R-179
intertwining identity `0=0`.  Since `C_d` is an isometry,

```text
C_d^*C_d=I.                                           (6.16)
```

Thus this is the literal hard endpoint of every positive-channel and
forward/adjoint face equation under discussion.

### 6.4 The defect survives every depth

Let

```text
Delta_d=(C_d^(tensor s))C_d
        -tau(C_d^(tensor s))C_d.                      (6.17)
```

At one time coordinate and one cell of `V_d`, the matrix in
(6.4)--(6.6) shows `Delta_d!=0`.  More structurally, every face contains
the preceding defect and

```text
Delta_dJ_(d,a)
 =J_(d,a)^(tensor s^2)Delta_(d-1),                    (6.18)
Delta_d^*J_(d,a)^(tensor s^2)
 =J_(d,a)Delta_(d-1)^*.                               (6.19)
```

The hierarchy is therefore nonmedial at every depth while satisfying all
the hard cochannel identities.

### 6.5 Why it is not a dynamical counterexample

Each `S_d` is a Bernoulli shift and has positive entropy

```text
h(S_d)=|V_d| log|G|=r^d log 6.                        (6.20)
```

More importantly, separated powers of `S_d` mix to the product joining:

```text
Law_mu_d((S_d^(p_i(m))x)_(i=0)^s)
 ->mu_d^(tensor r),                                   (6.21)
```

whereas `Lambda_d` is the nonproduct graph joining (6.13).  Hence there is
no separated power row for which

```text
Lambda_d=lim_m (Id,S_d^(p_1(m)),...,S_d^(p_s(m)))_*mu_d. (6.22)
```

This is precisely the missing R-109 dynamic origin equation.  Stationary
mixing equivariance, even together with the entire hard face package, is
strictly weaker than (6.22).

---

## 7. The exact one-`T` identity absent from the stress

For a genuine row define

```text
Gamma_m x=(T^(p_i(m))x)_(i in [r]).                   (7.1)
```

Applying two rows in opposite orders gives the exact map equality

```text
Gamma_m^(times r)Gamma_l x
 =(T^(p_i(m)+p_j(l))x)_(i,j),                         (7.2)

Gamma_m^(times r)Gamma_l
 =tau Gamma_l^(times r)Gamma_m.                       (7.3)
```

No probability limit or conditional expectation is used in (7.3).  It is
the finite same-source law peculiar to powers of one generator.

If a same-state deterministic graph operation `q` filled every row and
column of a limit of (7.2), the common bottom-right cell would give

```text
q(q(rows))=q(q(columns)).                             (7.4)
```

The `S_3` operation violates (7.4), so the hierarchy of Section 6 cannot
possess (7.3) together with graph convergence to its `Lambda_d`.

At arbitrary depth the absent identity is the recursive cluster equation

```text
eta_(d+1)
 =lim_m (Gamma_m^(d))_*eta_d,
Gamma_m^(d)z=(S_d^(p_i(m))z)_(i in [r]),              (7.5)
```

or, in scalar test form,

```text
int product_i H_i(z_i)d eta_(d+1)
 =lim_m int product_i H_i(S_d^(p_i(m))z)d eta_d(z).   (7.6)
```

Face naturality (6.14)--(6.15) is a consequence one can impose without
(7.5); it is not equivalent to (7.5).

There is also a cross-stage same-role form of the missing cyclic tag.  At
finite stages,

```text
F_(m,i)F_(l,i)^(-1)
 =T^(p_i(m)-p_i(l))                                   (7.7)
```

inside one marked cyclic group.  All reroot edges at one stage satisfy
the pair-groupoid cycle identities with the **same** stage index.  Passing
to limiting conditional kernels and composing them independently resamples
the hidden row, so those cycles become product kernels.  The hierarchy in
Section 6 has no power-row maps `F_(m,i)` satisfying (7.7) at all.

For the actual typed factor, (7.3) survives only as the coupled formula
(0.8).  Deriving (3.4) would require passing (7.3) through disintegration
while changing the synchronized boundary law `rho_A` into the product law
(2.14).  That is a conditional-kernel continuity or diagonal/Fubini
identity, not one of the forward/adjoint face equations.

---

## 8. Hard, soft, entropy, and provenance audit

1. **Hard versus full-state Dirac.**  The hard factor relation says only
   that `kappa_x` is supported on one `d`-fiber.  It need not be a Dirac
   mass on `X`.  Full-state determinism is exactly the additional step
   that collapses (0.9) to mediality.
2. **Soft channels.**  If the secret response has norm strictly below one,
   there is no deterministic `F` on the retained output algebra.  Shared
   grid noise and fresh Markov noise are already different in R-104/R-109.
   R-201 shows that independent site noise fails the first full R-151
   identity away from the endpoints.  None of those soft facts licenses a
   hard division.
3. **Adjoints.**  A Bayes adjoint is conditional averaging.  It creates a
   relative product when iterated; it is not the inverse of a typical
   section and does not retain the same finite graph index.
4. **Full faces.**  The abstract full-face relative square uses two
   independent samples from one `kappa_x` and preserves only equality of
   the factor label.  R-477 shows that realizing that square by two
   distinct physical one-`T` outputs would itself be a theorem-strength
   contradiction.  It cannot be inserted into (0.9) for free.
5. **Limit order.**  The forward and reverse two-axis grids are both
   legitimate ordered limits.  They are transposes of opposite Fubini
   orders, not one exchangeable conditional law.  No diagonal `m=l` or
   exchange of `m,l` is used.
6. **Same index.**  Equations (2.13), (7.3), and (7.7) keep one source and
   one graph index.  Products of limiting kernels use independent hidden
   samples.  These operations are not interchangeable.
7. **Latin threshold.**  Balanced sections become Latin automatically
   only in special finite equal-cardinality full-support situations.  In
   the diffuse setting jointly measurable divisions are extra data.
8. **Entropy.**  The face-cochannel identities contain no entropy-rate
   information.  The explicit nonmedial hierarchy has positive entropy.
   It refutes an implication from the abstract identities, not the full
   mixing zero-entropy hypothesis.
9. **One-generator status.**  R-375's same-index cycles, R-151's face
   reductions, and the typed equality (0.8) are all retained.  What is not
   proved is the independent-resampling quotient identity (3.6).  Proving
   it from the complete one-`T` recursion would be a new origin-sensitive
   theorem and would close this hard sector after the additional Latin
   step.
10. **No circular rectification.**  R-128 is invoked only after a common
    full-Latin operation and iid mediality exist.  Compact-affine positive
    entropy is a terminal contradiction, not a source of the missing
    algebraic hypotheses.

---

## 9. Dependency and status ledger

* **R-099:** supplies the honest iterated sum grid and proves mediality only
  when the complete target state is the graph output.
* **R-128:** supplies measured affine rectification after full Latin
  divisions and iid mediality have independently been established.
* **R-151:** supplies forward and adjoint old-face naturality; equations
  (5.7)--(5.8) show that it propagates rather than kills a medial defect.
* **R-201:** supplies the sharp hard/soft audit: the hard affine tensor code
  passes all face identities, while independent soft noise leaks at the
  first cochannel square.
* **R-375:** supplies the same-index versus resampled-kernel distinction and
  the cross-stage cyclic identity (7.7).
* **R-440:** supplies the synchronized/Fubini cochannel type ledger and the
  observation that R-151 transports branching defects.  The present note
  specializes that boundary to a hard typed factor, derives the literal
  conditional laws (0.6)--(0.9), and gives a full-Latin nonmedial
  all-depth stress.
* **R-477:** prevents the abstract full-face relative square from being
  silently declared a physical pair of distinct one-`T` outputs.
* **R-487:** supplies balanced-section, entropy, Latin, and compact-affine
  endpoint audits for the perfect-secret factor itself.

**R-500 status.**  Completed exact typed two-axis disintegration,
same-index/independent-resampling ledger, operator formulation of the
missing iid interchange, full-Latin warning, and an explicit nonmedial
all-depth hard cochannel hierarchy.  The hierarchy identifies the first
missing origin law as the same-source finite transpose/dynamic recursion
(7.3)--(7.6).  It is not a mixing zero-entropy one-`T` counterexample.  The
genuine typed hard endpoint remains open precisely at (3.6), followed by
the separate measurable full-Latin promotion.
