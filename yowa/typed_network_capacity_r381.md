# R-381 — typed network capacity, the first graph-grid loop, and the finite-decoder ledger

## 0. Scope and outcome

Put `r=s+1` and consider the conditional-iid star forced by the genuine
R-235 hierarchy of a least-order bad joining,

```text
P_N(dx,d y^1,...,d y^N)
 =mu(dx) product_(q=1)^N kappa_x(dy^q),
        y^q in X^s.                                      (0.1)
```

There are two sharply different capacities in this picture.

1. A cut which contains a complete remote row in each of `N` arms is a
   repeated-observation channel.  Every finite quantization of the response
   factor is decoded with error tending to zero.  In the binary noisy-XOR
   model the one-arm SDPI constant is `rho^2`, the `N`-arm maximal
   correlation tends to one, and the Bayes error has an exponential bound.
2. A cut which omits even one remote role-colour in every arm has exactly
   zero information, for every finite `N` and for the infinite bouquet.
   Thus the response channel is an all-role hyperedge, not a collection of
   one-role wires.

The finite typed Hamming grid does **not** decide which of these two cases
describes transmission from the binary open core to a cell with at least
two terminal coordinates.  The reason can be located exactly.

For `r=3`, on `E=F_2^2` use the three nontrivial characters

```text
a(x)=(-1)^x_1,   b(x)=(-1)^x_2,   c(x)=a(x)b(x).       (0.2)
```

At depth two there is a strictly positive product-of-line-factor law with
every line equal to

```text
d eta_rho/d mu^3=1+rho a(x_0)b(x_1)c(x_2),             (0.3)
```

all proper complete slabs product, and the two crossing arms conditionally
independent given their full common cell.  Nevertheless, if

```text
O={0,1}^2,             S=c(X_(2,2)),                   (0.4)
```

then exactly

```text
E(S | sigma(X_u:u in O))=0,
I(S;sigma(X_u:u in O))=0.                              (0.5)
```

The proof is a stochastic gauge symmetry, not merely the deterministic
Latin closure.  It remains true at the hard endpoint.  Four boundary
type-`2` messages each carry positive information, but the next two lines
need types `0` and `1`; an explicit gauge word fixes the entire accessible
boundary packet and flips `S`.

There are two first-overlap audits.

* Adding independent site noise to the hard typed code already fails the
  R-235 crossing-star identity at depth two:

  ```text
  E(Z_1Z_2|X_center)=rho^(4/3),
  ```

  instead of `rho^2`.  The normalized defect is exactly the R-201
  coefficient

  ```text
  [rho^(4/3)-rho^2]/sqrt(1-rho^2).                    (0.6)
  ```

* The honest product of local likelihood factors passes every depth-two
  star.  At depth three its first global obstruction is one 18-line
  relation.  If the 18 factors have weight `w`, a line in that relation
  has coefficient

  ```text
  R=(w+w^17)/(1+w^18),
  ```

  while two such incident lines have coefficient

  ```text
  P=(w^2+w^16)/(1+w^18),
  P-R^2=w^16(1-w^2)^2/(1+w^18)^2.                    (0.7)
  ```

  Hence a local SDPI-flow calculation first encounters an actual typed
  graph loop at depth three.

The hard homogeneous tensor/Frobenius wiring gives the opposite cut
answer: its far bit is the parity of all `s^d` open bits and has one full
bit of information.  With iid site noise of mean `b`, its visible
open-to-far correlation is instead

```text
theta_d=b^(s^d+1),                                    (0.8)
```

so it tends to zero at every strict soft endpoint.  The hard tensor uses
one untyped character at every role and therefore bypasses the typed
address/type incidence lock.

Finally, a full-row finite decoder can be transported to honest orbit
powers with exactly `sN+1` pairwise-separated times and `N` independently
chosen graph scales.  A complete grouping audit below shows why it does
not give a fixed lower-order coefficient.  Freezing the decoder and
translating it moves its center and decodes the corresponding translate of
the response.  Sending the last graph scale to infinity leaves one fixed
old-block observable plus `s` new sites, which is again an `r`-fold
correlation.  Grouping the new row around one site makes the grouped
observable depend on the escaping internal differences.  In the exact
star law every term correlating with the response must touch all `s`
role-colours, so no Hoeffding term of lower order exists.

Thus this route produces neither a universal zero-capacity cut nor a
licensed positive reconstruction across the typed open-core cut.  It does
give exact finite models on both sides of the proposed inference, the
first global loop and its coefficient, and a complete proof that R-235
finite hardening alone does not perform order descent.

---

## 1. Capacity conventions

Let `S` be a fair sign and `G` a sigma-algebra.  Define

```text
Cap_2(S;G)=||E(S|G)||_2^2.                             (1.1)
```

Because `L^2_0(S)` is one-dimensional, this is the square of the maximal
correlation between `S` and `G`.  It equals zero exactly when `S` and `G`
are independent, and equals one exactly when `S` is `G`-measurable.  If

```text
m=E(S|G),
``` 

then, in natural logarithms,

```text
I(S;G)=log 2-E h((1+m)/2),                            (1.2)
h(p)=-p log p-(1-p)log(1-p).
```

For a binary symmetric channel with correlation `t`, put

```text
c(t)=log2-h((1+t)/2)
    =[(1+t)log(1+t)+(1-t)log(1-t)]/2.                 (1.3)
```

Then `Cap_2=t^2` and `I=c(t)`.  For a general finite response secret
`S`, the two quantities used below are ordinary mutual information and
Bayes error.  No claim depends on choosing a binary quantization.

In the typed `F_2^2` cell define

```text
A_(u,k)=sigma(pi_k(X_u)),
pi_0=a, pi_1=b, pi_2=c,
A_u=A_(u,0) join A_(u,1) join A_(u,2).                (1.4)
```

On an axis line with address labels `0,1,2`, only

```text
A_(u_0,0), A_(u_1,1), A_(u_2,2)                      (1.5)
```

are the designated external ports.  A Bayesian message such as
`E(c(X_u)|G)` is a `G`-measurable likelihood statistic; it is not access
to the actual algebra `A_(u,2)`.  This distinction is essential at the
forbidden cut.

---

## 2. The exact capacity of a genuine R-235 star

Disintegrate a rerooted least-order joining as in (0.1).  Every proper
role marginal is product:

```text
(projection_J)_*kappa_x=mu^J
          for every J proper subset [s], a.e. x.      (2.1)
```

Let `R=sigma(x |-> kappa_x)` be the response factor and let `S` be any
finite-valued `R`-measurable function.

### Proposition 2.1 (full-row and missing-colour dichotomy)

Under (0.1):

```text
I(S;Y^1,...,Y^N) increases to H(S),                   (2.2)
P(D_N(Y^1,...,Y^N)!=S) ->0                           (2.3)
```

for suitable measurable decoders `D_N`.  On the other hand, for every
proper `J subsetneq [s]`, even with countably many arms,

```text
I(S;(Y_j^q)_(j in J,q>=1))=0.                         (2.4)
```

#### Proof

Conditionally on `X=x`, the empirical arm measure converges almost surely,
on a countable determining class, to `kappa_x`.  Hence the infinite full
bouquet determines `R` and therefore `S`.  Martingale convergence gives
`H(S|Y^1,...,Y^N)->0`; maximum-posterior decoding gives (2.3).

For proper `J`, (2.1) and conditional independence give

```text
Law(X,(Y_j^q)_(j in J,q>=1))
 =mu tensor product_(j in J,q>=1)mu.                  (2.5)
```

Every function of `X`, including `S`, is independent of that sigma-algebra.
This proves (2.4).  QED.

### 2.1 Exact binary formulas

For (0.3), anchor role zero and put

```text
S=a(X_0),              Z_q=b(Y_1^q)c(Y_2^q).          (2.6)
```

Then conditionally on `S`, the `Z_q` are iid and

```text
P(Z_q=z|S=s)=(1+rho s z)/2.                           (2.7)
```

Writing `A=atanh(rho)`, the posterior mean is

```text
m_N(z_1,...,z_N)
 =tanh(A sum_(q=1)^N z_q).                            (2.8)
```

Consequently

```text
q_N^2=Cap_2(S;sigma(Z_1,...,Z_N))=E m_N^2,
I_N=log2-E h((1+m_N)/2),                              (2.9)
e_N=(1/2)E(1-|m_N|).                                  (2.10)
```

For `rho!=0`, `q_N->1`, `I_N->log2`, and `e_N->0`.  For `rho>0`, the
exact maximum-likelihood error is

```text
e_N=sum_(k<N/2) binom(N,k)p^k(1-p)^(N-k)
    +(1/2)1_(N even)binom(N,N/2)[p(1-p)]^(N/2),
p=(1+rho)/2,                                          (2.11)
```

and the Bhattacharyya bound gives

```text
e_N <=(1/2)(1-rho^2)^(N/2).                           (2.12)
```

Every finite posterior is soft.  For example,

```text
e_N >=[1+((1+|rho|)/(1-|rho|))^N]^-1.                (2.13)
```

The one-arm SDPI/maximal-correlation coefficient is `rho^2`; the shared
secret is what makes the repeated channel coefficient `q_N^2` tend to one.

For comparison, a visible erasure of `S` with retention `p` has

```text
e_N=(1/2)(1-p)^N,
I_N=[1-(1-p)^N]log2,
q_N^2=1-(1-p)^N.                                     (2.14)
```

If `M_d` conditionally independent BSC observations each have correlation
`theta_d`, then

```text
M_d theta_d^2 ->infinity  implies e_d->0,             (2.15)
M_d theta_d^2 ->0         implies e_d->1/2.           (2.16)
```

The first follows from (2.12), and the second from the product relative
entropy/total-variation bound.  Thus a formal `B^d`-arm tree with path
correlation `rho^d` has the familiar threshold `B rho^2=1`.  Equations
(2.15)--(2.16) require conditional independence of the complete path
outputs given the same secret.  R-235 supplies this for arms of one star,
not for overlapping paths across a typed Hamming grid.

---

## 3. The first forbidden typed cut is the `3 by 3` square

Use coordinates `(i,j) in {0,1,2}^2`.  The binary open core and boundary
are

```text
O={00,01,10,11},
B={20,21,02,12},       v=22.                           (3.1)
```

The horizontal and vertical line characters are

```text
L_j=a(X_(0,j))b(X_(1,j))c(X_(2,j)),
M_i=a(X_(i,0))b(X_(i,1))c(X_(i,2)).                   (3.2)
```

At the isolated-line level, the open core sends the four likelihood
messages

```text
E(c(X_20)|O)=rho a(X_00)b(X_10),
E(c(X_21)|O)=rho a(X_01)b(X_11),
E(c(X_02)|O)=rho a(X_00)b(X_01),
E(c(X_12)|O)=rho a(X_10)b(X_11).                     (3.3)
```

Each has maximal-correlation square `rho^2` and mutual information
`c(rho)` about its own boundary type-`2` secret.  The line into `22`
along the first coordinate, however, needs `a(X_02)` and `b(X_12)`; the
other orientation needs `a(X_20)` and `b(X_21)`.  The available type is
`2` and the required types are `0,1`.  This is the address/type lock in
its first nontrivial cell.

### 3.1 A positive soft law with exactly zero cut capacity

Let `mu` be uniform on `E` and define on the nine cells

```text
d nu_(2,rho)/d mu^9
 =product_(j=0)^2(1+rho L_j)
  product_(i=0)^2(1+rho M_i),       |rho|<1.          (3.4)
```

### Proposition 3.1 (the exact depth-two local network)

The density (3.4) is normalized and strictly positive.  It satisfies:

1. every row and column has law `eta_rho` from (0.3);
2. every proper family of complete parallel rows, and likewise columns,
   is a product family;
3. through every cell, its row and column arms are conditionally
   independent given the full cell, with the appropriate rerooted kernels;
4. the complete open core is iid uniform;
5. with `S=c(X_22)`, (0.5) holds, even after conditioning on all four
   boundary type-`2` variables/messages.

#### Proof

Write `e_0,e_1,e_2` for the three nonzero vectors in the two-dimensional
character group, so `e_0+e_1+e_2=0`.  If selected row indicators are
`alpha_j` and selected column indicators are `beta_i`, their product is
the trivial Walsh character exactly when, at every cell `(i,j)`,

```text
alpha_j e_i+beta_i e_j=0.                             (3.5)
```

For `i!=j`, the two characters are linearly independent, so (3.5) forces
`alpha_j=beta_i=0`.  Varying `i,j` kills all six indicators.  Hence the
six line characters are linearly independent, and expansion of (3.4)
proves normalization.

The same cell equation after integrating a proper collection of slabs
shows that the only surviving characters are products of the line factors
lying wholly in each retained slab.  This proves items 1--2.  If one
integrates outside the union of one row and one column, (3.5) says that
the only surviving factors are their two incident line factors.  Their
remote cells are disjoint after the common full cell is fixed, proving
item 3.  Restricting two product rows to two proper coordinate marginals
gives item 4.

For item 5, use additive notation on `F_2^2` and define `h` by

```text
h_02=h_20=(1,1),       h_12=h_21=(0,0),
h_22=(1,0),            h_u=0 for u in O.              (3.6)
```

On every row and column,

```text
pi_0(h_0)+pi_1(h_1)+pi_2(h_2)=0.                     (3.7)
```

Thus translation `X |->X+h` fixes each of the six line characters and
preserves (3.4).  It fixes every open cell, fixes the type-`2` character
at all four boundary cells, and flips `c(X_22)`.  Pairing by this
measure-preserving involution gives

```text
E(S|A_O join A_(20,2) join A_(21,2)
             join A_(02,2) join A_(12,2))=0.          (3.8)
```

This proves the stronger form of item 5.  QED.

At `rho=1`, (3.4) degenerates to Haar measure on the corresponding hard
line equations, and the same gauge word proves one full bit of conditional
entropy at the far corner.  Thus perfect local Latin divisions do not
change this typed cut.

The gauge proof is stochastic: it identifies an actual measure-preserving
fiber involution.  It is stronger than saying merely that a finite circuit
did not derive the far symbol.

---

## 4. The first two failures of naive local Markov composition

### 4.1 Latent site noise: failure already at depth two

Start with the hard typed line/grid and add iid cell noise `N_u in F_2^2`
whose three nontrivial character means are all

```text
t in (0,1),             rho=t^3.                     (4.1)
```

The visible field is `Y_u=X_u+N_u`; every visible line has law (0.3).
At a crossing center whose role is `2` in both axes, let `H=c(X_center)`
be the hidden hard sign and let `Z_1,Z_2` be the products of the two remote
visible designated characters.  Given `H`, the two arms are independent
and

```text
E(Z_q|H)=t^2 H,
E(H|c(Y_center))=t c(Y_center).                       (4.2)
```

Therefore

```text
E(Z_q|Y_center)=rho c(Y_center),
E(Z_1Z_2|Y_center)=t^4=rho^(4/3).                     (4.3)
```

The R-235 star identity would give `rho^2`.  Resolving the excess against
the normalized noncell mode gives exactly (0.6).  The same hard gauge word
(3.6) still makes the visible far type-`2` sign independent of the visible
open core.  Thus the excess in (4.3) is a certificate that this noisy
model is not a genuine conditional-iid star; it is not evidence for
transmission across the forbidden cut.

### 4.2 Pure line factors: the first global loop is at depth three

At depth two the six line checks are independent, which is why (3.4) is
an exact local Markov factorization.  At depth three there are 27 typed
axis-line characters.  Let `D` consist of the following 18 lines:

```text
an axis-q line belongs to D iff its other two fixed labels are unequal.
                                                               (4.4)
```

### Lemma 4.1 (unique depth-three line relation)

The only nonzero linear relation among the 27 line-check characters is

```text
product_(ell in D) chi_ell=1.                         (4.5)
```

#### Proof

Let `A_jk,B_ik,C_ij` be the `F_2` indicators of selected lines in the
three directions.  Triviality of the resulting character says, at every
cell `(i,j,k)`,

```text
A_jk e_i+B_ik e_j+C_ij e_k=0.                         (4.6)
```

When `i=j!=k`, independence of `e_i,e_k` gives a zero diagonal entry and
identifies the two corresponding off-diagonal entries.  The two other
placements of the repeated label give the analogous statements.  When
`i,j,k` are all distinct, the kernel of
`(u,v,w)|->u e_i+v e_j+w e_k` is the span of `(1,1,1)`.
It follows that all diagonal entries vanish and all 18 off-diagonal
entries have one common value.  This gives either the empty relation or
(4.5).  Conversely, at a cell with all labels equal no selected line is
incident; with exactly two equal, two equal characters occur; and with all
labels distinct, `e_0+e_1+e_2=0`.  Hence (4.5) holds.  QED.

If every factor in `D` has weight `w`, the partition function contributed
by this relation is `1+w^18`.  A line in `D` can be produced either by
itself or by the other 17 factors, so its coefficient is `R` in (0.7).
At a center with exactly two equal address labels, two incident lines lie
in `D` and use the same center character.  Their joint coefficient is
`P` in (0.7), because the complementary realization uses the other 16
factors.  Direct subtraction gives

```text
P-R^2
 =[(w^2+w^16)(1+w^18)-(w+w^17)^2]/(1+w^18)^2
 =w^16(1-w^2)^2/(1+w^18)^2.                          (4.7)
```

It is positive for `0<w<1`.  Therefore the product-of-line construction
cannot simultaneously retain the tuned one-line coefficient and the
conditional-iid crossing-star law at depth three.  This is the first exact
typed graph-grid loop.  Treating the 18 local likelihood factors as
independent wires double-counts the complementary realization in (4.5).

The gauge group of hard codewords still preserves every line-factor
density and still kills the chosen old far response.  What fails is the
full R-235/slab package, not the gauge calculation.  Conversely, the
genuine ordered hierarchy supplies the star package but has no proved
global Gibbs factorization.  Hence (4.7) prevents an SDPI proof from
silently inserting such a factorization.

---

## 5. Opposite hard and soft benchmark capacities

### 5.1 Typed hard horn code: zero

Impose every typed equation (3.7) on `{0,1,2}^d` and take Haar measure on
the resulting linear code `C_d`.  The open core is iid, proper complete
slabs are product, and the compatible extension of (3.6) fixes the entire
open core and flips

```text
c(X_(2,2,0,...,0)).                                   (5.1)
```

Thus its capacity from every finite or countable binary open core is
exactly zero.

For completeness, this hard code also has the exact local R-235 star law.
Here is an induction which does not assume an illicit recolouring.  View
`C_d` as three slabs `z_0,z_1,z_2 in C_(d-1)` in the last axis, with

```text
pi_0(z_0)+pi_1(z_1)+pi_2(z_2)=0 pointwise.            (5.2)
```

Suppose a star centered in slab `k` is prescribed and its incident line
equations hold.  By induction, extend the part of the star inside the
central slab to `z_k in C_(d-1)`.  Choose a second slab `z_i` taking its
prescribed value at the central address; evaluation is onto because every
constant cell state is a codeword.  For the remaining label `j`, the
required field

```text
pi_j(z_j)=pi_k(z_k)+pi_i(z_i)
```

belongs to the common scalar projection image
`pi_j(C_(d-1))`.  Choose such a `z_j`.  At the central address its
`pi_j`-value is the prescribed one by the last incident line equation.
Adding, if necessary, a constant nonzero state in `ker pi_j` matches the
other bit without changing (5.2).  This extends the entire star.  Hence
the projection of `C_d` to any star is precisely the fiber product of its
`d` line codes over the center.  Haar measure on this image makes the arms
conditionally iid.

This strengthens the static stress: all local hard stars coexist with the
zero open-to-far capacity.  Its iid-time Bernoulli lift is not the
same-marked-row graph recursion of a failed automorphism.

### 5.2 Untyped hard tensor/Frobenius code: one bit

Let

```text
W={z in F_2^[r]:sum_i z_i=0},
K^[d] Haar on W^(tensor d).                            (5.3)
```

Writing signs `H_u=(-1)^(K_u)`, every terminal coordinate can be eliminated
using the same character in every role.  In particular

```text
H_((r-1)^d)=product_(u in {0,...,r-2}^d) H_u.         (5.4)
```

The `s^d` open signs are iid, so the far sign is measurable from the open
core and carries exactly one bit:

```text
Cap_2=1,       I=log2.                                (5.5)
```

The same code has product proper slabs and conditional-iid stars.  Its
positive capacity comes from homogenizing all role types.  Formula (5.4)
is unavailable in the typed network, where a terminal output from one
line is the wrong input type for the next.

Attach iid signs `Z_u` with mean `b`, and reveal only

```text
X_u=H_u Z_u.                                          (5.6)
```

The open hard signs remain conditionally independent given the visible
open signs and

```text
E(H_u|X_u)=bX_u.
```

Using (5.4) and independence of the far noise gives the exact posterior

```text
E(X_far|X_O)=b^(s^d+1) product_(u in O)X_u.           (5.7)
```

Therefore

```text
Cap_2=b^(2(s^d+1)),
I(X_far;X_O)=c(b^(s^d+1)).                            (5.8)
```

At every `|b|<1` this tends to zero superexponentially in `d`.  The line
coefficient is `rho=b^r`, so (5.7) can also be written
`theta_d=rho^((s^d+1)/r)` when the real root is fixed.  This field fails
the genuine soft crossing-star identity by (4.3), although its hard
endpoint passes.

### 5.3 A soft homogeneous square with positive leakage

For `0<|rho|<1/3`, the positive binary square of R-232 provides a useful
untyped comparison.
Every row and column has the noisy-parity law `P_rho`, two parallel slabs
are independent, and a crossing row and column are conditionally
independent over their common cell.  Let `R_i,C_j` be row and column
parities.  Its `2 by 2` open core `O` is iid and independent of `(R,C)`.
The parity constraints give pointwise

```text
X_22=R_2 C_0 C_1 product_(u in O)X_u.                 (5.9)
```

The row and column syndrome triples are independent conditional on their
common total product `Q`; each single syndrome is independent of `Q` and
has mean `rho`.  Hence

```text
E(R_2C_0C_1)=rho^3,
E(X_22|X_O)=rho^3 product_(u in O)X_u.                (5.10)
```

Thus

```text
Cap_2=rho^6,       I(X_22;X_O)=c(rho^3)>0.            (5.11)
```

This is a genuine depth-two conditional-iid crossing square with positive
soft leakage.  It is homogeneous/untyped and has no typed address lock.
Together, (0.5) and (5.11) show that a local-star slogan alone does not
classify the global cut.

### 5.4 Independent rectangular channels are not shared-secret arms

For

```text
Q_N=P_rho^(tensor N),                                 (5.12)
```

the `N` target bits are independent secrets.  Exactly

```text
D(Q_N||uniform)=Nc(rho),
chi^2(Q_N||uniform)=(1+rho^2)^N-1,                   (5.13)
```

but the largest nontrivial singular value across the target/remote cut
remains `|rho|` by tensorization.  No one fixed target bit hardens.  In
(0.1) all arms instead observe the same secret, which is why `q_N->1`.
Confusing these two products is precisely the false inference that a large
chi-square or total information forces a finite common factor.

---

## 6. Honest physical decoder: arity, scales, and signed gaps

Normalize the bad row by

```text
p_0(m)=0,
min_(i!=j)|p_i(m)-p_j(m)|->infinity.                  (6.1)
```

Choose a bounded full-coalition tensor

```text
psi(y)=product_(i=1)^s f_i(y_i),
g(x)=int psi d kappa_x !=0.                           (6.2)
```

Under the exact star law,

```text
A_N=N^-1 sum_(q=1)^N psi(Y^q),
||A_N-g(X)||_2^2
 =N^-1[||psi||_2^2-||g||_2^2].                       (6.3)
```

For each fixed `N`, choose one scale list

```text
m_(N,1),...,m_(N,N)                                   (6.4)
```

successively in the licensed nested order, after the decoder/error test
has been fixed.  The honest orbit observable is

```text
B_N(x)=N^-1 sum_(q=1)^N
 product_(i=1)^s f_i(T^(p_i(m_(N,q)))x).              (6.5)
```

It uses exactly

```text
N graph scales,       sN remote sites,
sN+1 sites including the center.                     (6.6)
```

At the `q`th choice only finitely many old times have been fixed.  Every
`p_i(m)` escapes every finite set and the within-row differences escape,
so the new scale can also be required to satisfy

```text
min{|p_i(m_(N,q))-p_j(m_(N,l))|:
       (q,i)!=(l,j), including the center time 0}>R_N. (6.7)
```

Choose `R_N->infinity`.  The nested weak-limit test and (6.3) give

```text
||B_N-g||_2->0.                                       (6.8)
```

No positivity or rate of mixing is used.  Negative and interlaced times
cause no change because (6.7) uses absolute differences only.

For a depth-`d` sum-grid cell `v`, its physical time is

```text
tau_v=sum_(a=1)^d p_(v_a)(m_a).                       (6.9)
```

A bouquet centered at `v` replaces every time in (6.5) by
`tau_v+p_i(m_(N,q))`.  Thus moving the decoder to another cell translates
its center and every arm together.  It does not leave a decoder of the old
center behind.

---

## 7. Why the finite decoder yields no fixed lower-order coefficient

The obstruction is not just the phrase "growing arity".  It has four
exact forms.

### 7.1 The last-scale correlation is still order `r`

Freeze the first `N-1` scale values and send the last scale `m` outward.
Every error or cross-moment expansion contains a term of the form

```text
int F(x) product_(i=1)^s f_i(T^(p_i(m))x)dmu(x),      (7.1)
```

where `F` is now one fixed bounded observable made from the old arms.
There are `1+s=r` factors in (7.1).  Mixing of every lower order controls
all its proper subproducts and does not control (7.1); (7.1) is exactly a
new instance of the least failed order.

### 7.2 Grouping one row produces a moving observable

For any chosen role `j`,

```text
product_i f_i o T^(p_i(m))
 =U^(p_j(m))[f_j product_(i!=j)U^(p_i(m)-p_j(m))f_i]. (7.2)
```

The bracket in (7.2) depends on `m`, and all of its internal offsets
escape.  Twofold mixing applies to `U^n H` only when `H` is fixed; it gives
no conclusion for (7.2).

### 7.3 Translating a frozen decoder moves the secret

After all scales in (6.4) are fixed, put
`B_N^0=B_N-int B_N dmu`.  This is one honest fixed centered observable,
and it still approaches the centered function `g`.  Consequently twofold
mixing legitimately gives

```text
<B_N^0,U^h B_N^0> ->0         as |h|->infinity.       (7.3)
```

But `U^hB_N^0` is the same centered mask with center `h`, and by (6.8) it approximates
`U^h g`, not `g`.  Equation (7.3) therefore agrees with mixing of the
response factor:

```text
<g,U^h g>->0.                                          (7.4)
```

Two independently chosen bouquets with the same center both contain time
zero and are not nonzero translates of one fixed mask.  Mixing supplies
no comparison between them.

### 7.4 Every contributing Hoeffding term uses all colours

By (2.4), if a remote test omits one role-colour then it is independent of
every response secret.  Therefore, in any rectangular/Hoeffding expansion
of a finite decoder, every term with nonzero response coefficient touches
all `s` remote role blocks.  With the center it has at least `s+1=r`
sites.  No projection to a lower-order term exists.

The binary empirical decoder makes the coefficient spreading explicit:

```text
(1/(N rho))sum_(q=1)^N Z_q ->S in L2,
<S,Z_q/(N rho)>=1/N.                                  (7.5)
```

The unit correlation is distributed over `N` full-role rows.  Selecting
one weighted row gives a coefficient tending to zero; removing a colour
gives coefficient exactly zero; removing the weight returns the original
order-`r` coefficient `rho`.  These are all possibilities.

Thus transporting the finite decoder through honest graph scales succeeds
as the strong approximation (6.8), but it cannot produce a fixed
lower-order coefficient along arbitrary separated signed times.  Any
argument claiming otherwise must add a new address-rematching identity or
a fixed collision among different role colours.  Pairwise separation in
(6.7) explicitly excludes such a collision.

---

## 8. Limit-order and circularity audit

1. `N` is fixed first; the finite decoder and its error event are fixed
   next; the `N` graph scales are then selected successively; only after
   that construction is complete is `N` sent to infinity.  No two weak
   limits and no weak limit with `N->infinity` are exchanged.
2. Every finite physical chart has `sN+1` pairwise-separated times.  The
   decoder nevertheless changes with `N`; it is not inserted as a fixed
   observable into a mixing limit.
3. The zero-capacity statement (0.5) is proved by an invariant probability
   involution.  It does not infer probabilistic independence from failure
   of a deterministic derivation.
4. The depth-two soft law (3.4) has the exact conditional-iid crossing
   star.  The latent-noise stress is kept separate and its failure is
   quantified by (4.3).
5. The 18-line relation (4.5) is a global dependency of local likelihood
   factors.  It is not present at depth two and is not assumed to occur in
   the genuine hierarchy with the same Gibbs weights.
6. The hard tensor and soft binary square are untyped benchmarks.  They
   are not used to recolour a typed port or to identify different role
   factors.
7. The static typed laws and their iid-time lifts do not satisfy the
   same-marked-row off-diagonal recursion.  No counterexample to multiple
   mixing is claimed.
8. Conversely, the genuine R-235 recursion gives local conditional-iid
   stars but no global Markov factorization over all overlapping line
   factors.  Assuming such a factorization would be an additional theorem,
   contradicted as a formal local inference by (4.7).
9. A fixed lower-order coefficient is not hidden in the finite decoder:
   (7.1)--(7.5) exhaust the available groupings and retain the full
   pairwise-separation quantifiers.

---

## 9. Registry ledger

### Proposed mechanism

Treat the conditional-iid R-235 star hierarchy as a stochastic information
network.  Use SDPI/maximal-correlation flow to decide whether infinitely
many soft local channels transmit a fixed response secret across the typed
open-core/far-cell cut, and transport any finite decoder back to one-orbit
times to lower the mixing order.

### Strongest rigorous results

* Full-row arms decode every finite response secret, while any missing
  role-colour has exactly zero information, equations (2.2)--(2.4).
* The positive depth-two typed line-factor law has exact R-235 local stars
  but zero open-to-far capacity by the gauge involution (3.6).
* The first global typed line-factor loop is the unique 18-line relation at
  depth three, with exact conditional-independence defect (4.7).
* Hard typed horn codes have zero cut capacity and exact conditional-iid
  stars at every static depth; hard untyped tensor codes have capacity one.
* Every finite full-row decoder is realized by `sN+1` arbitrarily separated
  signed orbit times, but equations (7.1)--(7.5) prove that its available
  coefficients are either lower-colour zero, vanishing after weighting, or
  the original order `r`.

### Exact unresolved step

Derive from the same-marked-row graph recursion a global constraint which
either kills the typed gauge horn class or produces conditionally
independent **complete, correctly typed paths** from the open core to a far
response.  Local stars do not supply that path factorization, and the first
attempted likelihood-factor extension acquires the loop (4.5).

### Strength classification

Such a graph-origin cut theorem at a hard typed endpoint would be weaker
than the full conjecture because it assumes a deterministic response.  A
soft theorem strong enough to produce a fixed lower-order coefficient from
(6.8) is order-reduction strength: (7.1) is exactly the least failed
`r`-fold correlation.

### Concrete tests

The exact `F_2^2` noisy-XOR line; the positive `3 by 3` line-factor law;
the 18-line depth-three cycle; R-201 iid-site noise; the hard typed horn
code; hard and noisy tensor/Frobenius codes; the R-232 positive soft square;
shared-secret BSC and erasure bouquets; and rectangular product channels.

### Adversarial objections remaining

The zero-capacity typed stresses lack genuine off-diagonal recursion.  The
positive homogeneous stresses bypass type incidence.  The genuine graph
hierarchy could impose a non-Gibbs global compatibility not represented by
either family.  No uniform decoder-to-fixed-mask rematching identity has
been proved, and without it finite reconstruction remains an order-`r`
statement rather than a contradiction to lower-order mixing.

**Status.** Completed exact capacity/overlap/physical-transport audit; no
unrestricted order descent is claimed.
