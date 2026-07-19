# R-716: the finite matrix-coalgebra bridge, the physical cyclic square, and the diffuse abelian branch

## 0. Verdict

The proposed two-way dichotomy is not derivable from the displayed
joining/operator identities.  Algebraically it is false without an
additional one-`T` origin-exposure input; this is not a dynamical
counterexample with the required off-diagonal provenance.

```text
all-target near-isometry
+ the licensed depth-two same-source row/column identities

does not force

(A) one near-unit rank-one/group-like response line
or
(B) one fixed positive medial/cocommutator defect.             (0.1)
```

There are two independent reasons.

1. Near-isometry says that each target coefficient is almost measurable
   from its complete remote block.  It does not align the different
   predictors into one matrix multiplication law.  R-099/R-500/R-654 give
   a synchronized physical boundary on one axis and an independent
   Markov tree on the other; they do not replace the synchronized boundary
   by independent conditional samples.

2. Even after an exact finite coalgebra has been exposed and the physical
   square has killed every noncommutative matrix block, the surviving
   one-dimensional character sector may be diffuse.  On
   `G=C_2^(2N)`, the fair homogeneous quadratic

   ```text
   f_N=N^(-1/2) sum_(k=1)^N u_k v_k                         (0.2)
   ```

   has exact all-target isometric group-graph response, exact medial
   square, and best rank-one remote overlap `N^(-1/2)`.  No fixed line
   carries macroscopic response as `N->infinity`.

The correct exact statement is a **three-way** alternative:

```text
(A1) a dominant one-dimensional group-like line (possibly complex);
(A2) a diffuse sum of one-dimensional group-like lines;
(B)  positive mass in matrix blocks of dimension at least two,
     hence a quantitative independent medial-square defect.            (0.3)
```

At the finite-group matrix-coalgebra endpoint, the square defect of a unit
normalized coefficient in an irreducible block of dimension `d` is

```text
2(1-d^(-2)).                                           (0.4)
```

For the standard two-dimensional `D_8` block this is exactly

```text
2(1-1/4)=3/2.                                         (0.5)
```

There is also a positive physical bridge.  If the exposed coefficients
already obey one coherent approximate matrix multiplication law on every
literal line, then the genuine R-099 square compares the two nested
matrix products without any independent-resampling substitution.  At
`r=3`, if the aggregate line error is `epsilon`, the full matrix
medial defect is at most

```text
6 epsilon.                                            (0.6)
```

Consequently a physical approximate `D_8` block must have aggregate line
error at least `1/sqrt(6)`.  For fixed `r=s+1`, the same argument gives
`2r epsilon`; no uniform-in-`r` assertion is made.

Thus the bridge is not blocked by the cyclic square itself.  The first
missing input is **coherent coalgebra closure** of the exposed moving
responses.  After that, a second missing input--a projective/`ell^1`
concentration bound--is needed to select one group-like line rather than
the diffuse branch (A2).  Turning that line into the real quadratic hard
terminal of R-708/R-709 additionally requires a real physical factor and
inheritance of the homogeneous-quadratic support/face typing.  The sharp
complex-character firewall is `1/sqrt(2)` and is proved in Section 5.

No dynamical counterexample is claimed.  The finite stresses below show
what cannot follow from the licensed identities alone; they are not
separated off-diagonal clusters of one mixing transformation.

---

## 1. The identity which the one-`T` hierarchy actually licenses

Write `r=s+1` and let `lambda` be one proper-product off-diagonal
cluster.  At `r=3`, write a physical R-099 sum grid as

```text
A_11  A_12  R_1
A_21  A_22  R_2
C_1   C_2   B.                                      (1.1)
```

The open corner `A=(A_ij)` is iid `mu^4`, every row and every column
has law `lambda`, and `B` is one literal common state.  In one ordered
limit, conditional on `A`,

```text
Law(C_1,C_2|A)
 =kappa_(A_11,A_21) tensor kappa_(A_12,A_22),         (1.2)
```

whereas

```text
Law(R_1,R_2|A)=rho_A                                 (1.3)
```

is the same-index synchronized coupling.  Its individual row-kernel
marginals appear only after the other corner row is averaged out.

For a hard typed factor `F`, R-500 proves on this actual coupling

```text
F(C_1,C_2)=F(R_1,R_2)                                (1.4)
```

and hence

```text
int phi(F(c)) product_j kappa_(A_.j)(dc_j)
 =int phi(F(r)) rho_A(dr).                           (1.5)
```

It does not prove that the right side of (1.5) is obtained by replacing
`rho_A` with the product of the row kernels.

In operator notation, R-654 proves the two ordered Markov trees

```text
D=(calC tensor calC)calC,
tau D,                                                (1.6)
```

and the finite scalar identity gives only transpose covariance of the two
oppositely ordered limits.  It does not give

```text
D=tau D.                                              (1.7)
```

The independently matched depth-two projection is product, but it is a
different projection and does not identify the two full trees.

At finite graph stages the exact same-source identity is

```text
Gamma_m^(times r) Gamma_l
 =tau Gamma_l^(times r) Gamma_m,                     (1.8)
```

with cells `T^(p_i(m)+p_j(l))x`.  Passing to opposite Fubini orders
produces (1.6), not (1.7).  A synchronized common-index completion, an
independent relative product, and either Fubini tree are three different
couplings.

This is the complete R-099/R-500/R-654 firewall used below.  In
particular, “physical row/column square” means (1.1)--(1.5), not an
independently resampled square silently placed on both axes.

---

## 2. Near-isometry is not matrix-coalgebra closure

Let `calC:L2(mu)->L2(mu^s)` be the marked cochannel.  For a unit
coefficient `q`,

```text
||q(X_0)-calC q(X_1,...,X_s)||_2^2
 =1-||calC q||_2^2.                                  (2.1)
```

Thus near-isometry controls the conditional-variance residual.  It does
not prescribe the remote predictor `calC q`.

For a `d by d` normalized matrix coefficient field
`Q=(q_ab)`, the missing coherent law at `r=3` is

```text
(calC q_ab)(x,y)
 approximately d^(-1/2) sum_k q_ak(x)q_kb(y).        (2.2)
```

The right side uses

* one fixed coefficient basis;
* one fixed multiplication wiring;
* the same basis in both remote roles;
* compatible transpose/inverse wirings after rerooting; and
* the literal physical states of the R-099 square.

All-target near-isometry supplies none of these alignments.  The predictors
may be unrelated entangled vectors, exactly as in R-710.  Orthogonal
changes of a large abelian character basis give exact all-target
isometries whose displayed scalar predictors are diffuse diagonal tensors,
not one selected matrix-product line.

Define the aggregate Kadison residual and coalgebra-closure error by

```text
eta^2
 =sum_(a,b)(1-||calC q_ab||_2^2),

kappa
 =||calC Q-d^(-1/2)Q tensor_mat Q||_(L2,F).           (2.3)
```

Then the literal line error from the target matrix to the proposed matrix
product is at most `eta+kappa`.  Near-isometry controls `eta`, while the
unproved exposure/closure theorem must control `kappa`.

An alternative minimal axiom is to assume directly the response-weighted
axis exchange

```text
||(calC tensor calC)calC Q
  -tau(calC tensor calC)calC Q||_(L2,F)=o(1).         (2.4)
```

R-654 does not prove (2.4).  Coherent line law (2.2), however, lets the
literal common-bottom square prove it quantitatively, as follows.

---

## 3. Positive theorem: coherent line multiplication makes the square bite

Let `Q:X->M_d(C)` obey

```text
||Q(x)||_op<=sqrt(d)                                  (3.1)
```

almost surely, and define

```text
m(U,V)=d^(-1/2)UV.                                    (3.2)
```

The exact normalized unitary coefficient field `Q(g)=sqrt(d)pi(g)`
satisfies (3.1), and `m(Q(g),Q(h))=Q(gh)`.

### Proposition 3.1 (literal `3 by 3` square estimate)

Suppose a physical grid (1.1) has iid open corner and the same oriented
line law on every row and column.  Put

```text
epsilon
 =||Q(Z)-m(Q(X),Q(Y))||_(L2(lambda),F),               (3.3)
```

where `Z` is the target of one line.  Then, for iid
`A_11,A_12,A_21,A_22`,

```text
Phi_row
 =m(m(Q(A_11),Q(A_12)),m(Q(A_21),Q(A_22))),

Phi_col
 =m(m(Q(A_11),Q(A_21)),m(Q(A_12),Q(A_22)))           (3.4)
```

satisfy

```text
||Phi_row-Phi_col||_(L2(mu^4),F)<=6 epsilon.          (3.5)
```

#### Proof

On matrices of operator norm at most `sqrt(d)`,

```text
||m(U,V)-m(U',V')||_F
 <=||U-U'||_F+||V-V'||_F.                            (3.6)
```

Indeed split the difference into `(U-U')V+U'(V-V')`,
use the Frobenius/operator inequality, and divide by `sqrt(d)`.
Products under `m` retain the bound (3.1).

The two inner row completions each have line error `epsilon`, and the
rightmost column completion of `B` has the same error.  Minkowski and
(3.6) therefore give

```text
||Phi_row-Q(B)||_(L2,F)<=3 epsilon.                   (3.7)
```

The two column completions and the bottom row similarly give
`||Phi_col-Q(B)||<=3 epsilon`.  Both comparisons occur in the one
literal grid and use its one common `B`; no conditional kernel is
resampled.  The triangle inequality proves (3.5).  QED.

### 3.1 Fixed arity

For `r=s+1`, replace (3.2) by

```text
m_s(U_1,...,U_s)
 =d^(-(s-1)/2)U_1...U_s.                             (3.8)
```

It is one-Lipschitz in each slot under (3.1).  Each nested evaluation uses
`s` inner line completions and one outer completion.  Hence

```text
||Phi_row-Phi_col||_(L2,F)<=2(s+1)epsilon=2r epsilon. (3.9)
```

This is a fixed-`r` statement.  No lower bound uniform in growing arity
is asserted.

### 3.2 What the theorem does and does not assume

Proposition 3.1 uses only the genuinely licensed features: iid open
corner, every literal row and column carrying the line law, and one common
bottom-right state.  It does not assume (1.7), full-grid relative
independence, or equality of synchronized and Fubini completions.

Its extra premise is (3.3), which is much stronger than near-isometry.
It says the nearly recovered target coefficients are recovered by one
specific coordinatewise matrix multiplication law.  This is precisely
the finite matrix-coalgebra exposure still absent from R-710/R-711.

---

## 4. Exact matrix-block square spectrum

Let `G` be a finite group with uniform Haar measure; the same proof works
for compact groups.  Let `A,B,C,D` be iid Haar and put

```text
R=ABCD,                    S=ACBD.                    (4.1)
```

For `f in L2(G)`, define the independent medial-square defect

```text
delta_square(f)^2
 =E|f(R)-f(S)|^2.                                    (4.2)
```

Let `P_pi` be the Peter--Weyl projection to the coefficient space of an
irreducible representation `pi` of dimension `d_pi`.

### Theorem 4.1 (exact block formula)

```text
delta_square(f)^2
 =2 sum_pi (1-d_pi^(-2)) ||P_pi f||_2^2.             (4.3)
```

#### Proof

The cross operator defined by

```text
<f,K h>=E f(ABCD) overline(h(ACBD))                  (4.4)
```

commutes with simultaneous left and right translations.  It is therefore
scalar on every irreducible `G times G` Peter--Weyl block.

For one normalized coefficient

```text
q_ab(g)=sqrt(d) pi_ab(g),                            (4.5)
```

average first over `A,D`.  Schur orthogonality gives

```text
E_(A,D) q_ab(ABCD) overline(q_ab(ACBD))
 =d^(-1) chi_pi(BCB^(-1)C^(-1)).                    (4.6)
```

Average over `B` and then `C`.  The conjugation twirl and character
orthogonality give

```text
E_(B,C) chi_pi(BCB^(-1)C^(-1))=d^(-1).              (4.7)
```

Thus `K` has eigenvalue `d^(-2)` on the block.  Both `R` and `S`
are Haar, so expanding (4.2) proves (4.3).  QED.

### Corollary 4.2 (the valid block-level dichotomy)

For unit `f`, let

```text
w_nonab=sum_(d_pi>=2)||P_pi f||_2^2.                 (4.8)
```

Then

```text
delta_square(f)^2 >=(3/2) w_nonab.                   (4.9)
```

Equivalently, for every `alpha>0`, either

```text
dist(f, span{one-dimensional characters})^2<=alpha,  (4.10)
```

or

```text
delta_square(f)^2>=3 alpha/2.                        (4.11)
```

This is the strongest general two-way statement.  Its first branch is a
whole commutative group-like subspace, not one line.

### 4.1 The `D_8` coefficient defect

On four fair signs, the R-715 matrix is

```text
Q=2^(-1/2) [[x_1x_2+x_2x_3, -x_1x_4+x_3x_4],
            [x_1x_2-x_2x_3,  x_1x_4+x_3x_4]].       (4.12a)
```

It equals `sqrt(2)rho` for the standard signed-permutation
representation of the order-eight dihedral group.

For the standard real two-dimensional representation of the order-eight
dihedral group, `d=2`.  Every normalized coefficient
`Q_ab=sqrt(2)rho_ab` therefore satisfies

```text
E|Q_ab(ABCD)-Q_ab(ACBD)|^2=3/2.                      (4.12)
```

The extra central `C_2` factor in R-715 changes nothing.  Summing over
the four entries gives the Frobenius defect

```text
E||Q(ABCD)-Q(ACBD)||_F^2=6.                          (4.13)
```

Combining (3.5) and (4.13) shows that a physically coherent approximate
`D_8` coefficient law must satisfy

```text
epsilon>=sqrt(6)/6=1/sqrt(6).                        (4.14)
```

If the error is reported as RMS per coefficient, the lower bound is
`1/sqrt(24)`.

Using (2.3), a candidate near-isometric `D_8` block must therefore obey

```text
eta+kappa>=1/sqrt(6).                                (4.15)
```

Thus near-isometry `eta=o(1)` forces a fixed coherent-coalgebra failure
`kappa`; it cannot by itself turn the local R-715 MPS into a physical
cyclic block.

---

## 5. Why a group-like subspace is not yet a real physical hard line

Throughout this section let `f` be a **unit centered** vector.  For the
real-character endpoint assume in addition that `f` is **real**.  Write
its one-dimensional part as

```text
P_1 f=sum_chi c_chi chi,
w=sum_chi |c_chi|^2,
L=sum_chi |c_chi|,
M=max_chi |c_chi|.                                  (5.1)
```

Equation (4.9) bounds its missing mass, but says nothing by itself about
`M`.  If an additional projective/spectral concentration bound gives

```text
L<=1+zeta,                                           (5.2)
```

then the elementary inequality `w<=ML` and (4.9) give

```text
M>=w/L
 >=[1-(2/3)delta_square(f)^2]/(1+zeta).              (5.3)
```

This selects a possibly complex character line.  There is a further
firewall before the real quadratic terminal.  Use the Fourier convention
`c_chi=<chi,f>=integral conjugate(chi)f`.  If the physical factor `f` is
real, then

```text
c_(conjugate chi)=conjugate(c_chi).                  (5.4)
```

Indeed this is immediate by conjugating the integral.  If a maximizing
`chi` is not self-conjugate, the two distinct orthogonal characters
`chi,conjugate(chi)` both have coefficient modulus `M`; hence

```text
1=||f||_2^2>=w>=2M^2.                               (5.5)
```

Consequently the strict threshold

```text
M>1/sqrt(2)                                          (5.6)
```

forces a self-conjugate maximizer.  A self-conjugate unitary character
has values in `{+1,-1}` and order at most two.  Since `f` is centered,
the trivial character has coefficient zero, so the selected character is
nontrivial.  Its coefficient is real; with
`sigma=sign(c_chi)` one has the exact hard-line estimate

```text
||f-sigma chi||_2^2=2-2M
 <=2[zeta+(2/3)delta_square(f)^2]/(1+zeta).          (5.7)
```

Thus vanishing square defect and `zeta`, with the ratio in (5.3) strictly
above `1/sqrt(2)`, select an `L2`-close nontrivial sign character.

The threshold is sharp.  For a non-real one-dimensional character,

```text
f_pair=(chi+conjugate(chi))/sqrt(2)                  (5.8)
```

is real, centered and unit, with zero matrix-square defect and

```text
w=1,       L=sqrt(2),       M=1/sqrt(2),             (5.9)
```

but neither selected character is self-conjugate.  This conjugate-pair
example forbids replacing the strict threshold in (5.6) by a weak one.
Without (5.2), branch (A2) below is exact.

Even (5.7) does **not** automatically feed R-708/R-709.  That use is
conditional on the original physical factor being real and on the
selected character inheriting an honestly typed normalized homogeneous
quadratic on the same fair occurrence cube, with complete-injective
support and literal oldest-face provenance.  An abstract order-two
character in an unrelated factor algebra has no such typing.  The
character-concentration endpoint is therefore proved here, while the
physical exposure/inheritance arrow remains open (and is isolated in
R-720).

---

## 6. Exact fair-quadratic stresses

### 6.1 Diffuse abelian group-like sector

Let

```text
G_N=C_2^(2N)={+-1}^(2N)                              (6.1)
```

with fair Haar measure.  Write its coordinates as
`u_1,v_1,...,u_N,v_N` and set

```text
q_k(g)=u_k(g)v_k(g).                                 (6.2)
```

These are orthonormal centered homogeneous quadratics.  For
`r=s+1`, take iid Haar `g_1,...,g_s` and put

```text
g_0=g_1...g_s.                                       (6.3)
```

Every proper role marginal is Haar product, every target is recovered by
the same product because every element has order two, and

```text
calC q_k=q_k^(tensor s).                             (6.4)
```

For `f_N` in (0.2),

```text
calC f_N=N^(-1/2)sum_k q_k^(tensor s),
||calC f_N||_2=1.                                    (6.5)
```

Hölder gives the exact injective norm and the displayed diagonal expansion
gives the matching projective norm:

```text
||calC f_N||_epsilon=N^(-1/2),
||calC f_N||_pi=N^(1/2).                             (6.6)
```

The finite R-099-shaped square is completely literal: start with an iid
`s by s` open corner in `G_N`, complete each row and column by group
product, and complete the last corner by the product of all open entries.
Commutativity makes the two completions identical.  Hence

```text
delta_square(f_N)=0.                                 (6.7)
```

The R-654 matched projection is also product: after retaining one leaf
from each branch, at least one independent hidden Haar leaf remains in
every nontrivial character coefficient.

Thus (6.1)--(6.7) satisfy more than the licensed local square identities
and have exact all-target isometry, but

```text
sup_(unit role products)|<calC f_N, product_j h_j>|
 =N^(-1/2)->0.                                       (6.8)
```

This proves that (A2) cannot be omitted.  The construction is an abstract
Haar graph joining, not a one-`T` off-diagonal cluster.
All values of `N` may be embedded in one countable fair cube, with the
quadratic response `f_N` moving through larger finite coordinate blocks.
Thus the example also defeats a compactness argument which has no
response-tightness hypothesis.

### 6.2 Growing nonabelian matrix rank

Take `N` independent copies of the R-715 `D_8 x C_2` block and put

```text
h_N=N^(-1/2)sum_(j=1)^N Q_11^(j).                    (6.9)
```

At `r=3`, its remote tensor has `2N` orthogonal product paths of equal
coefficient.  Therefore

```text
||calC h_N||_2=1,
||calC h_N||_epsilon=(2N)^(-1/2),
||calC h_N||_pi=(2N)^(1/2),                          (6.10)
```

while orthogonality between group factors and (4.12) give

```text
delta_square(h_N)^2=3/2.                             (6.11)
```

Growing matrix rank does not dilute a purely nonabelian square defect.

It can, however, be diluted by the abelian branch.  On a direct product of
the two models put

```text
F_N=sqrt(1-1/N) f_N+sqrt(1/N)h_N.                    (6.12)
```

Then

```text
delta_square(F_N)^2=3/(2N)->0,

||calC F_N||_epsilon^2
 =max{(N-1)/N^2,1/(2N^2)}
 =(N-1)/N^2->0.                                      (6.13)
```

So no uniform “dominant line or fixed defect” theorem is possible in
growing rank.  Formula (4.9) diagnoses the sequence correctly: its
nonabelian mass is only `1/N`, while almost all mass lies diffusely in the
one-dimensional sector.

Unlike Section 6.1, the nonabelian and mixed examples are pre-square
matrix-coalgebra stresses.  Their `D_8` component is exactly what the
coherent physical square excludes through (4.14); they are not cyclic
one-`T` models.

---

## 7. The minimal missing axioms

The proposed bridge separates into three arrows.

### M1. Coherent matrix-coalgebra exposure

From the all-target moving responses, produce one fixed finite coefficient
field `Q` and one common basis such that

```text
calC Q approximately d^(-(s-1)/2) Q...Q             (7.1)
```

in every required physical target orientation, with the same support and
literal face provenance.  Individual near-isometries and SVD targets do
not imply (7.1).

Equivalently, one may prove only the weaker response-weighted axis estimate
(2.4).  R-099/R-500/R-654 do not currently provide it without (7.1) or a
new synchronized-to-Fubini theorem.

### M2. Physical cyclic-square inheritance

The exposed block must live on the actual states in the literal R-099
grid.  An internal address face of a coordinatewise local construction is
not enough.  R-715's `D_8` lift fails precisely here: its oldest external
face is fair product rather than the preceding nonproduct graph law.

Once M1 and M2 hold, Proposition 3.1 supplies the quantitative square
comparison.  No independent completion is inserted.

### M3. Concentration inside the commutative sector

After (4.9) puts most mass in one-dimensional characters, prove a
projective/`ell^1` bound such as (5.2), or another inverse theorem with
the same consequence.  Without it, the fair quadratic sequence (6.1)
retains exact response one while every single group-like line has
vanishing weight.

If the factor is real and the resulting ratio `w/L` is strictly larger
than `1/sqrt(2)`, Section 5 sharpens the selected line to a nontrivial
order-two sign character.  To invoke R-708/R-709 one must still prove
that this abstract character inherits the original homogeneous-quadratic
support and literal physical-face typing; neither M1 nor the projective
bound alone supplies that inheritance.

M1 is the matrix-coalgebra closure missing after R-710.  M2 is the
oldest-face provenance firewall of R-500/R-715.  M3 is the barycentric
concentration gap of R-708/R-711.  None follows from all-target
near-isometry alone.

---

## 8. Final status

The central finite calculation is now closed:

```text
exact irreducible matrix block of dimension d
   -> coefficient square defect 2(1-d^(-2));

physical coherent r=3 line law with error epsilon
   -> square defect at most 6 epsilon;

D8 physical coherent block
   -> epsilon>=1/sqrt(6).                             (8.1)
```

What remains open is not the `D_8` arithmetic.  It is the origin-sensitive
exposure of one coherent coefficient coalgebra from the moving entangled
responses, followed by concentration of the surviving one-dimensional
mass and inheritance of the real homogeneous-quadratic physical typing.

Accordingly:

```text
the requested two-way dichotomy:                    REJECT;
matrix-block versus group-like-subspace dichotomy:  PROVED exactly;
dominant complex group-like line after projective control: PROVED conditionally;
real order-two line above the sharp 1/sqrt(2) ratio: PROVED conditionally;
physical quadratic/support inheritance for R-708/709: OPEN;
derivation of that control from the one-T hierarchy: OPEN.             (8.2)
```

The companion checker `verify_r716_matrix_coalgebra_bridge.py`
reconstructs the `D_8` group and (4.12) from exact integer enumeration,
exhausts the finite abelian `N=2` graph/grid/matched-square model, and
checks the growing-rank and concentration ledgers with rational
arithmetic.
