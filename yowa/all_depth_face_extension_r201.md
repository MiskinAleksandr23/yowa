# R-201: uniform-depth tensor-code audit, the first soft channel leakage, and the hard endpoint

## 0. Scope and verdict

R-186 and R-187 already settle every prescribed finite package: after
shrinking `rho` with the requested depth, one can keep proper slabs,
orthogonal complete faces, all full R-151 cochannel and adjoint reductions,
and all zero R-179 cross operators.  The remaining question is genuinely
uniform:

```text
can one fixed 0<|rho|<1 survive at every depth?        (0.1)
```

R-104 is the mandatory first candidate.  Its tensor-code law

```text
X_v=Z_v K_v                                           (0.2)
```

has one fixed `rho` at every depth, is positive and projective, has product
law on every proper family of complete coordinate slabs, and has mutually
orthogonal complete face spaces.  This note computes the first dynamic
identity it misses.

For `0<rho<1`, put

```text
theta=rho^(1/3),       s=sqrt(1-rho^2).               (0.3)
```

In the first `3 by 3` square, let `e_a(x)=x_a` on one column and

```text
u_a(x)={x_bx_c-rho x_a over s}
      ={x_a(C-rho) over s},       {a,b,c}={0,1,2}.    (0.4)
```

Then the exact tensor-code cochannel on the cell copy is

```text
C_1^TC J_a e
 =rho(e_a+delta u_a) tensor (e_a+delta u_a),
delta={theta-rho over s}.                             (0.5)
```

R-151 requires instead

```text
C_1J_ae=rho e_a tensor e_a.                          (0.6)
```

Thus the first failure is already a cell-to-noncell leakage in the forward
R-151 identity.  Its first off-diagonal matrix coefficient is

```text
<C_1^TCJ_ae,u_a tensor e_a>
 ={rho^(4/3)-rho^2 over sqrt(1-rho^2)} !=0.           (0.7)
```

The adjoint identity fails by the same coefficient.  Equivalently,

```text
E_TC(R_aC_j)=rho^(4/3),
E_R-151(R_aC_j)=rho^2.                               (0.8)
```

This is earlier than the interlevel test.  In fact the R-104 complete
faces are pairwise independent at every depth, so every cross operator is
zero and the R-179 identities hold trivially as `0=0`.

The endpoint audit is equally sharp.  At `rho=1`, `Z` is deterministic and
the law becomes Haar measure on

```text
K_d=W^(tensor d),
W={x in F_2^3:x_0+x_1+x_2=0}.                        (0.9)
```

That hard tower satisfies every proper-slab law, every full R-151
cochannel and adjoint reduction, and every R-179 cross identity at every
depth.  Hence no obstruction based only on the abstract face equations can
exclude all nonzero coefficients.  Any closing theorem must use genuine
softness/full support `0<|rho|<1`, or additional graph provenance.

The exact status after the audit is:

```text
arbitrary fixed finite depth, soft rho depending on the depth: YES (R-187);
one fixed soft rho, static all-depth tensor code:               YES (R-104);
one fixed soft rho, full R-151 reductions in that code:         NO (this note);
hard |rho|=1, all full face reductions at every depth:          YES;
one fixed full-support soft rho in some other construction:     OPEN. (0.10)
```

No static tower below is called a graph-origin tower.

---

## 1. The dynamic package being tested

Let

```text
Omega_d={-1,1}^([3]^d),       H_d=L2_0(eta_d).        (1.1)
```

Indices are ordered from newest outermost to oldest innermost.  View
`eta_(d+1)` as a joining of its three oldest innermost slabs, each with law
`eta_d`.  If every proper slab family is product, write

```text
{d eta_(d+1) over d eta_d^3}=1+k_d,
k_d in H_d tensor H_d tensor H_d.                    (1.2)
```

Let `C_d` be the cochannel obtained by taking slab zero as target, and
`A_d=C_d^*`.  For a newest complete outer face `a`, write

```text
J_(d,a):H_(d-1)->H_d.                                (1.3)
```

The full R-151 package is

```text
C_dJ_(d,a)=J_(d,a)^(tensor2)C_(d-1),                 (1.4)
A_dJ_(d,a)^(tensor2)=J_(d,a)A_(d-1),                 (1.5)
```

for every face, every target-role orientation, and all of
`H_(d-1)`.  The second equation is not inferred merely by taking the
adjoint of the compression in the first.

For distinct newest faces `a,b`, put

```text
R_(ab)^[d]=J_(d,a)^*J_(d,b).                         (1.6)
```

The R-179 interlevel identity tested in R-184 is

```text
R_(ab)^[d]J_(d-1,c)
 =J_(d-1,c)R_(ab)^[d-1].                             (1.7)
```

Pairwise independence of complete faces makes every operator in (1.6)
zero and therefore proves (1.7).  It does not prove (1.4)--(1.5), which
concern the conditional response between the innermost slabs.  R-104
separates these two packages exactly.

---

## 2. The R-104 fixed-coefficient tensor code

Work first with `0<rho<1`.  In additive notation put

```text
V=F_2^3,
epsilon(x)=x_0+x_1+x_2,
W=ker epsilon,
K_d=W^(tensor d) subset F_2^([3]^d).                 (2.1)
```

Let `K^(d)` be Haar on the sign version of `K_d`.  Independently let the
`Z_v` be iid signs of mean `theta=rho^(1/3)`, and set

```text
X_v=Z_vK_v.                                          (2.2)
```

Denote the law by `eta_d^TC`.

### Proposition 2.1 (the exact static package)

For every `d>=1`, the family `eta_d^TC` has all of the following.

1. Every coordinate-axis line has law `P_rho`.
2. Every proper family of the three complete slabs perpendicular to any
   coordinate direction is the product of copies of `eta_(d-1)^TC`.
3. Restriction to every complete face has law `eta_(d-1)^TC`.
4. Every pair of complete parallel faces is independent; hence their full
   centered spaces are orthogonal.
5. The laws are projectively consistent in `d` and have full support.

#### Proof

The parity of `K` on every axis line is `+1`, while the product of the
three independent `Z` signs on that line has mean `theta^3=rho`.  A Haar
even-parity line multiplied by the fixed `Z` vector is uniform in the
parity coset selected by its `Z` product.  Averaging gives `P_rho`.

For a coordinate direction, restriction of `W` to either one or two of
its three labels is onto the corresponding `F_2` coordinate space.  Thus
restriction of

```text
W^(tensor d)=W^(tensor(d-1)) tensor W                (2.3)
```

to one slab is Haar `K_(d-1)`, and restriction to two slabs is the product
of two independent Haar copies.  The iid field `Z` has the same product
restriction.  This proves items 2--4.  The fixed-face restriction map is
onto and sends Haar to Haar, proving projectivity.  Since the `Z` law is
full support, convolution with `K` is full support.  QED.

In particular, this is stronger than merely having the correct line
marginals.  It passes exactly the complete-slab and orthogonal-face inputs
used by R-186/R-187, at one `rho` and at every depth.

---

## 3. Fourier law of the first square

Write the depth-two array as `(X_(a,j))`, with `a` the outer row label and
`j` the innermost column label.  Put

```text
R_a=product_(j=0)^2X_(a,j),
C_j=product_(a=0)^2X_(a,j).                          (3.1)
```

The code `K_2=W tensor W` is the space of matrices with even parity on
every row and every column.  For a cell subset `S`, convolution by Haar
`K_2` kills its character unless

```text
S in K_2^perp.                                       (3.2)
```

Independent site noise multiplies a surviving character by

```text
theta^|S|.                                           (3.3)
```

The dual code is spanned by the row and column characters, with the one
relation

```text
R_0R_1R_2=C_0C_1C_2.                                (3.4)
```

Consequently the exact Fourier rule is

```text
E_TC chi_S=
  theta^|S|,       S in K_2^perp,
  0,               S notin K_2^perp.                (3.5)
```

The two remote columns are independent `P_rho` columns.  Their density
relative to uniform measure is

```text
M(C_1,C_2)=(1+rho C_1)(1+rho C_2).                  (3.6)
```

Fix the target cell `(a,0)`.  A dual-code character has precisely this
singleton as its target-column support exactly when it has the canonical
form

```text
R_a C_J,              J subset {1,2}.                (3.7)
```

Its total Hamming support has size `3+|J|`.  Therefore multiplying by the
target cell and integrating the target column gives the exact numerator

```text
N_a
=X_(a,1)X_(a,2)
 [theta^3+theta^4(C_1+C_2)+theta^5C_1C_2]
=rho X_(a,1)X_(a,2)(1+theta C_1)(1+theta C_2).       (3.8)
```

Dividing (3.8) by (3.6) proves the conditional formula

```text
E_TC[X_(a,0)|column 1,column 2]
 =rho X_(a,1)X_(a,2)
   product_(j=1)^2 {1+theta C_j over 1+rho C_j}.     (3.9)
```

Every denominator is positive in the soft range.  Formula (3.9), rather
than a numerical enumeration, is the first exact dynamic audit.

---

## 4. The first R-151 operator failure

Let `H_0=span{e}`, `e(x)=x`, and in one `P_rho` column use the R-184 basis
vectors

```text
e_a(x)=x_a,
u_a(x)={x_bx_c-rho x_a over s}
      ={x_a(C-rho) over s},
s=sqrt(1-rho^2).                                     (4.1)
```

They are centered orthonormal vectors.  For a sign `C`, the elementary
identity

```text
{1+theta C over 1+rho C}
=1+{theta-rho over 1-rho^2}(C-rho)                  (4.2)
```

gives

```text
x_a {1+theta C over 1+rho C}
=e_a+delta u_a,
delta={theta-rho over s}.                            (4.3)
```

Substitution into (3.9) proves the promised full vector formula.

### Theorem 4.1 (first soft leakage)

For every `0<rho<1`, the tensor-code square satisfies

```text
C_1^TCJ_ae
 =rho(e_a+delta u_a) tensor (e_a+delta u_a),         (4.4)
```

whereas the R-151 reduction requires

```text
(J_a tensor J_a)C_0e=rho e_a tensor e_a.             (4.5)
```

Hence

```text
||(C_1^TCJ_a-(J_a tensor J_a)C_0)e||_2^2
 =rho^2 delta^2(2+delta^2)>0.                        (4.6)
```

The first leakage coefficient is

```text
<C_1^TCJ_ae,u_a tensor e_a>
 =rho delta
 ={rho theta-rho^2 over sqrt(1-rho^2)}
 ={rho^(4/3)-rho^2 over sqrt(1-rho^2)}.              (4.7)
```

Thus R-104 fails the forward R-151 identity already on the one-dimensional
base cell space, before one tests any arbitrary non-cell input.

There is an equivalent raw-moment certificate.  The character `R_aC_1`
has support four, so (3.5) gives

```text
E_TC(R_aC_1)=theta^4=rho^(4/3).                      (4.8)
```

If (4.5) held, then (3.9) would have no parity-dependent multiplier and

```text
E(R_aC_1)=rho E C_1=rho^2.                           (4.9)
```

Equations (4.8)--(4.9) are unequal throughout the open soft interval.

### 4.1 The adjoint fails at the same coefficient

The R-151 reverse identity would give

```text
A_1(e_a tensor e_a)=J_aA_0(e tensor e)=rho e_a.      (4.10)
```

Testing its left side against `u_a` gives

```text
<A_1(e_a tensor e_a),u_a>
 =<e_a tensor e_a,C_1u_a>
 ={E(R_aC_0)-rho E R_a over s}
 ={theta^4-rho^2 over s}
 =rho delta !=0.                                     (4.11)
```

The right side of (4.10) is orthogonal to `u_a`.  Thus both directions of
the reducing identity fail, with the same literal Walsh coefficient.

### 4.2 Negative coefficients

R-104 handles `rho<0` by a deterministic affine sign representative.
Conjugating the relevant cell and line coordinates removes those fixed
signs.  The leakage magnitude is

```text
{|rho|^(4/3)-|rho|^2 over sqrt(1-rho^2)}>0           (4.12)
```

for every `0<|rho|<1`.  No positive-sign shortcut is being used.

---

## 5. R-179 is not the failing clause

By Proposition 2.1, for all `d` and `a!=b`, the two complete newest faces
are independent.  Therefore

```text
R_(ab)^[d]=J_(d,a)^*J_(d,b)=0                        (5.1)
```

on the whole centered space.  Every available interlevel equation is

```text
R_(ab)^[d]J_(d-1,c)
 =0
 =J_(d-1,c)R_(ab)^[d-1].                             (5.2)
```

Thus the tensor code passes the zero-cross-operator R-179 package at every
depth.  The first missing dynamic datum is specifically the R-151
conditional response (4.4), not projectivity, face orthogonality, or
interlevel transport of cross operators.

This ordering matters.  Appending (5.2) to a static all-depth argument does
not repair (4.4); R-104 already has (5.2).

---

## 6. The hard tensor code satisfies the full dynamic package

Set `rho=1`.  Then `theta=1`, the noise field in (2.2) is deterministic,
and `eta_d^hard` is Haar measure on `K_d=W^(tensor d)`.

### Theorem 6.1 (hard all-depth face reduction)

For every depth, the hard tower has product proper slabs, the correct law
on every face, pairwise independent complete faces, all full R-151
cochannel and adjoint identities, and all R-179 identities.

#### Proof

Decompose along the innermost coordinate.  Since

```text
K_d=K_(d-1) tensor W,
W={(z_0,z_1,z_2):z_0+z_1+z_2=0},                    (6.1)
```

Haar `K_d` is sampled by independent Haar
`z_1,z_2 in K_(d-1)` and

```text
z_0=z_1+z_2.                                         (6.2)
```

Any pair of slabs is therefore independent Haar, proving the proper-slab
law.  The same tensor argument in the outermost coordinate proves the face
laws and pairwise independence of complete outer faces.

For a character `chi_gamma` of the compact finite group `K_(d-1)`, the
cochannel and adjoint are

```text
C_(d-1)chi_gamma=chi_gamma tensor chi_gamma,         (6.3)
A_(d-1)(chi_alpha tensor chi_beta)
 =1_(alpha=beta)chi_alpha.                           (6.4)
```

Every outer-face restriction `pi_a:K_d->K_(d-1)` is a surjective group
homomorphism.  Hence its pullback `J_a` sends characters to characters and

```text
C_dJ_a=(J_a tensor J_a)C_(d-1),                     (6.5)
A_d(J_a tensor J_a)=J_aA_(d-1)                      (6.6)
```

on the character basis, and therefore on all of `L2_0`.  All target roles
are symmetric in (6.2).  Finally, pairwise face independence gives (5.1),
so every R-179 equation is `0=0`.  QED.

For `rho=-1`, translate by the compatible affine coset in which every
three-cell line has odd parity.  The same proof holds with the fixed affine
signs carried through the face maps.

The hard law is supported on a proper code and is not full support.  It
nevertheless proves that positivity in the weak sense, projectivity,
proper faces, and all operator reductions do not force a coefficient to be
zero.  Any universal obstruction must distinguish the open soft interval
from its hard boundary.

---

## 7. The other two natural uniformizations

The R-104 leakage is independent of two simpler failures.

### 7.1 Pure addition of face kernels becomes negative

Starting from

```text
k_0(x_0,x_1,x_2)=rho x_0x_1x_2,                     (7.1)
```

iterate only the R-181 additive prescription

```text
k_(d+1)^add=sum_(a=0)^2(J_a tensor3)k_d^add.         (7.2)
```

The three outer raw face blocks can be chosen independently at a point.
If `m_d=min k_d^add`, then

```text
m_0=-|rho|,
m_(d+1)=3m_d.                                        (7.3)
```

Thus the candidate density has minimum

```text
1-3^(d+1)|rho|                                       (7.4)
```

and is negative at finite depth for every fixed nonzero `rho`.

### 7.2 The raw product resummation violates the top-slab condition

Replacing the sum by `product_a(1+k_a)` is pointwise positive, but it
creates forbidden contractions.  In the first square, relative to the
three-column reference law `P_rho^3`, put `k_a=rho R_a`.  Since

```text
E(R_0R_1R_2)=E(C_0C_1C_2)=rho^3,                    (7.5)
```

one gets exactly

```text
E_(P_rho^3) product_a(1+rho R_a)=1+rho^6.            (7.6)
```

It is not even normalized, and integrating one column leaves a nonzero
all-row subset term.  The product therefore does not have product proper
innermost slabs.

R-186/R-187 residualize these subset terms in directions orthogonal to
every single face.  That works at every prescribed finite depth.  Their
right-inverse and pointwise positivity constants are depth-dependent, so
they do not supply a fourth uniformization.

---

## 8. Why independent site noise fails and what a new model must change

The support-four versus support-six comparison isolates the mechanism.
Independent site noise attenuates a Walsh character by

```text
theta^(Hamming support).                              (8.1)
```

The line coefficient is `rho=theta^3`.  R-151 transports two lower line
responses and therefore requires the crossed moment

```text
rho^2=theta^6.                                       (8.2)
```

But the pointwise cancellation in `R_aC_j` leaves only four cells, so the
actual tensor-code value is

```text
theta^4.                                             (8.3)
```

At the hard endpoint `theta=1`, support size is irrelevant and
(8.2)--(8.3) agree.  At the Haar endpoint `theta=0`, both vanish.  They
disagree at every genuinely soft parameter.

Therefore a successful fixed-soft tower cannot be obtained by applying
independent sitewise BSC noise to the hard tensor code.  Its compatible
noise must be correlated across the overlapping row/column completion
routes so that crossed characters are weighted by their **line history**,
not merely by their final Hamming support.  At the same time those
correlations must stay invisible to every proper complete slab and to both
R-151 contractions at every depth.

This is exactly the uniform positive resummation missing from R-187.

---

## 9. Sanity enumeration

Enumeration of the `2^9` square atoms is not used in the proof.  It checks
the two exact moments, for example:

```text
rho       theta^4=E_TC(R_aC_j)       rho^2
0.125          0.0625                0.015625
0.216          0.1296                0.046656
0.512          0.4096                0.262144          (9.1)
```

Here the corresponding site means are `theta=0.5,0.6,0.8`.  Direct Fourier
enumeration also gives the squared leakage norm in (4.6).  The analytic
dual-code calculation (3.5)--(4.7) proves the result for the whole soft
interval.

---

## 10. Sharp boundary and reopen criterion

This audit does not prove that every fixed-soft all-depth tower is
impossible.  It proves the exact failure of the only existing
fixed-coefficient full-support all-depth tensor-code candidate, and it
shows that the hard code cannot support an obstruction which ignores
softness.

Reopen the constructive branch only with a family whose noise field
satisfies, already in the first square,

```text
E(R_aC_j)=rho^2                                      (10.1)
```

and all its full-operator analogues, while retaining a depth-uniform
positive density.  R-181 supplies (10.1) locally and R-187 supplies every
finite package, but neither supplies the uniform lower bound.

Reopen the obstruction branch only with an invariant which:

```text
(A) vanishes or becomes singular at the hard code but is quantitative on
    every 0<|rho|<1 full-support law;

(B) is preserved by the full R-151 and R-179 identities at all depths;

(C) cannot be changed by the face-invisible correction spaces used in
    R-186/R-187.                                      (10.2)
```

A theorem using only proper slabs, complete-face orthogonality, or zero
cross operators cannot work: R-104 has all three.  A theorem using only
the abstract full face reductions cannot exclude the hard endpoint:
Theorem 6.1 has them all.  The remaining gap is the conjunction of
softness, full support, all-depth positivity, and the dynamic response
identities--or an additional same-row graph-origin identity.
