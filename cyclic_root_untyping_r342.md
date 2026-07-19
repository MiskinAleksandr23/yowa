# R-342 — Cyclic coordinate roots do not erase a hard Latin type: exact nine-coordinate wiring, invariant-factor saturation, and a nonmedial finite stress

## 0. Scope and outcome

Let `(X,B,mu,T)` be an invertible probability system.  Suppose that, along
one separated three-time row,

```text
lambda_m=(x |-> (T^(p_0(m))x,T^(p_1(m))x,T^(p_2(m))x))_*mu
          -> lambda,                                           (0.1)
```

and let `B_i` be three `T`-invariant role factors, realized by

```text
pi_i:(X,mu,T)->(Z_i,beta_i,S_i).                       (0.2)
```

The intended hard typed endpoint says that

```text
eta=(pi_0 times pi_1 times pi_2)_*lambda               (0.3)
```

has product two-coordinate marginals and is the graph of a measured full
Latin map `f:Z_0 times Z_1->Z_2`, with its two measurable parastrophes.
Put

```text
A=B_0 join B_1 join B_2.                               (0.4)
```

This note tests the proposed finite cyclic-root removal of the three role
types.  On `Y=X^3` put

```text
R(y_0,y_1,y_2)=(y_1,y_2,T y_0),                        (0.5)
q_i(m)=3p_i(m)+i.                                      (0.6)
```

There are four exact conclusions.

1. `R` is mixing whenever `T` is mixing, and `R^3=T times T times T`.
   After one explicit permutation of the nine coordinates, the
   off-diagonal joining of `R` along `(q_0,q_1,q_2)` is exactly the tensor
   product of three fixed coordinate-shifts of `lambda`.  This statement
   uses no graph or Latin hypothesis.
2. The hard typed law can be recovered without loss from that tensor
   product by three **different phase maps**.  After fixed carry
   corrections their joint limit is `eta^(tensor 3)`.  The maps have
   different factor algebras; merely identifying their codomains does not
   make them one factor map of `R`.
3. If one `R`-factor losslessly contains one interface copy of each of the
   three role factors, then its invariant hull contains every `B_i` on
   every track.  Its exact factor algebra is at least `A^(tensor 3)`.
   Thus, after replacing the base by `A`, the putative common factor is the
   whole product state.  If the resulting root cluster is a full Latin
   graph, tensor independence implies that `lambda|A^3` was already a full
   untyped Latin graph.  The cyclic root has not built the missing bridge;
   it has assumed enough information to make the original joining
   homogeneous.
4. An explicit order-six nonmedial Latin law gives a realizable finite
   wiring in which the three phase maps do give a coordinatewise Latin
   graph, while every single phase-local map leaves at least two uniform
   output coordinates, and the common invariant hull leaves conditional
   entropy `3 log 6`.  This is a finite probability stress, not a
   `Z`-action counterexample.

Accordingly the cyclic coordinate root cannot turn the typed hard endpoint
into the homogeneous hypothesis of R-336 by a lossless common factor.  A
role-dependent factor works; a common invariant factor saturates all
phases and restores precisely the unresolved full-state randomness.

---

## 1. Exact powers of the cyclic root and mixing

Write `[a]_3` for the representative of `a mod 3` in `{0,1,2}`.  For every
`n in Z` and `a in {0,1,2}` one has

```text
(R^n y)_a=T^(floor((a+n)/3)) y_[a+n]_3.                (1.1)
```

The formula is valid for negative `n`; for example
`R^(-1)y=(T^(-1)y_2,y_0,y_1)`.  In particular,

```text
(R^(3p+i)y)_a
 =T^(p+floor((a+i)/3))y_[a+i]_3,       i=0,1,2.        (1.2)
```

### Proposition 1.1 (root and mixing)

One has

```text
R^3=T times T times T.                                  (1.3)
```

If `T` is mixing, then `R` is mixing.  Moreover, if the `p_i(m)` are
pairwise separated, then so are the `q_i(m)`:

```text
|q_i(m)-q_j(m)| >= 3|p_i(m)-p_j(m)|-2 -> infinity.      (1.4)
```

#### Proof

Equation (1.3) follows directly from (0.5), and (1.4) is immediate.  For
`n=3l+s`, `s in {0,1,2}`, formula (1.1) says that `R^n` permutes the three
source coordinates and applies to each of them either `T^l` or `T^(l+1)`.
For two product-rectangle functions on `X^3`, the matrix coefficient of
`R^n` is therefore a product of three two-point coefficients of `T`, each
at a lag whose absolute value tends to infinity with `|n|`.  Mixing of `T`
gives the product of the means.  Finite sums of product functions are dense
in `L2(mu^3)`, which proves mixing of `R`.  QED.

The notation `R^3=T^3` is therefore harmless only if `T^3` means the
diagonal Cartesian action `T times T times T`; it is not the scalar power
`T` acting on one copy of `X`.

---

## 2. The exact permutation of the nine coordinates

Let

```text
Gamma_m=(y |->(R^(q_0(m))y,R^(q_1(m))y,
                         R^(q_2(m))y))_*(mu^3).          (2.1)
```

Denote the coordinate in role `i` and current track `a` by `x_(i,a)`.
For a source track `k`, set

```text
z_i^k=x_(i,[k-i]_3),
c_i(k)=1_{k<i}.                                         (2.2)
```

The nine-coordinate permutation is, explicitly,

```text
k=0: (z_0^0,z_1^0,z_2^0)=(x_(0,0),x_(1,2),x_(2,1)),
k=1: (z_0^1,z_1^1,z_2^1)=(x_(0,1),x_(1,0),x_(2,2)),
k=2: (z_0^2,z_1^2,z_2^2)=(x_(0,2),x_(1,1),x_(2,0)).    (2.3)
```

### Theorem 2.1 (three-track tensorization)

Under `Gamma_m`, the three triples in (2.3) are independent and

```text
(z_0^k,z_1^k,z_2^k)
 =(T^(p_0(m)+c_0(k))y_k,
   T^(p_1(m)+c_1(k))y_k,
   T^(p_2(m)+c_2(k))y_k).                               (2.4)
```

Consequently, if (0.1) holds and

```text
lambda^k=(T^(c_0(k)) times T^(c_1(k))
                         times T^(c_2(k)))_*lambda,      (2.5)
```

then, after the permutation (2.3),

```text
Gamma_m -> lambda^0 tensor lambda^1 tensor lambda^2.    (2.6)
```

In table form the three finite-stage laws are

```text
k=0: (T^p_0 y_0, T^(p_1+1)y_0,T^(p_2+1)y_0),
k=1: (T^p_0 y_1, T^p_1 y_1,    T^(p_2+1)y_1),
k=2: (T^p_0 y_2, T^p_1 y_2,    T^p_2 y_2).              (2.7)
```

#### Proof

At role `i`, source track `k` occurs at current coordinate `[k-i]_3`.
Substitute `a=[k-i]_3` in (1.2).  Since

```text
[k-i]_3+i=k+3 1_{k<i},                                  (2.8)
```

formula (2.4) follows.  Different `k` use different independent source
coordinates `y_k`, proving independence.  Fixed coordinate pushforwards
preserve weak convergence, and a finite tensor product of convergent
probability measures converges.  This proves (2.6).  QED.

No graphness of `lambda`, no hard relation, and no factor assumption has
been used in Theorem 2.1.

### Fixed offset audit

More generally, write a fixed correction as

```text
q_i(m)=3p_i(m)+s_i,
s_i=3d_i+rho_i,       rho_i in {0,1,2}.                 (2.9)
```

Then source track `k` is at current coordinate `[k-rho_i]_3`, and its
role-`i` exponent is

```text
p_i(m)+d_i+1_{k<rho_i}.                                (2.10)
```

Thus the exact tensorization persists for every fixed correction.  If the
three residues are distinct, relabelling the roles reduces their track
permutation to (2.3).  Multiples of three merely add fixed coordinate
shifts to the three copies of `lambda`.

---

## 3. What works: three different phase maps

Return to `rho_i=i` and define, for `i,k in {0,1,2}`,

```text
(J_i y)_k=S_i^(-c_i(k)) pi_i(y_[k-i]_3).                (3.1)
```

These maps have different domains of information even when the three
standard probability spaces `Z_i^3` are identified abstractly.

### Proposition 3.1 (exact typed recovery)

For every `m`, every role `i`, and every source track `k`,

```text
(J_i(R^(q_i(m))y))_k=S_i^(p_i(m))pi_i(y_k).             (3.2)
```

Hence

```text
(J_0 times J_1 times J_2)_*Gamma_m
   -> eta tensor eta tensor eta,                        (3.3)
```

where the tensor factors are indexed by `k`.  If `eta` is the graph of
`f`, the right side is the typed graph of

```text
f^(times 3):Z_0^3 times Z_1^3 -> Z_2^3,
(f^(times 3)(u,v))_k=f(u_k,v_k).                        (3.4)
```

#### Proof

Apply (1.2) at coordinate `[k-i]_3` and use (2.8):

```text
pi_i((R^(q_i)y)_[k-i]_3)
 =S_i^(p_i+c_i(k))pi_i(y_k).                            (3.5)
```

The correction in (3.1) gives (3.2).  The three source tracks are iid, and
their projected role triples converge to (0.3), proving (3.3).  QED.

The factor algebra of `J_i` is

```text
C_i=join_(k=0)^2 B_i^[k],                               (3.6)
```

where `B_i^[k]` denotes the copy of `B_i` on source coordinate `k` of
`X^3`.  Each `C_i` is `R`-invariant, but in general

```text
C_0 != C_1 != C_2.                                     (3.7)
```

Thus (3.3) is exactly the attractive construction and exactly its defect:
the three roles use `J_0,J_1,J_2`, not one common factor map.

### Lemma 3.2 (integer carry winding)

There are no integers `b_i`, coordinate corrections `e_a`, and track
corrections `D_k` satisfying

```text
b_i+1_{k<i}+e_[k-i]_3=D_k
             for every i,k in {0,1,2}.                 (3.8)
```

More generally, with pairwise distinct residues `rho_i`, the analogous
system

```text
b_i+1_{k<rho_i}+e_[k-rho_i]_3=D_k                       (3.9)
```

has no integer solution.

#### Proof

Sum (3.9) over `k`.  The coordinate-correction sum is independent of `i`,
whereas

```text
sum_k 1_{k<rho_i}=rho_i.                                (3.10)
```

Thus `3b_i+rho_i` must be independent of `i`.  Reducing modulo three says
that all `rho_i` are equal, contrary to pairwise distinctness.  QED.

The carry is therefore not a cosmetic choice of fixed shifts.  It has one
unit of winding around the three coordinate phases.  Role-dependent
corrections such as (3.1) remove it; a single separable phase correction
cannot remove it on all tracks.

---

## 4. The minimal common invariant factor

For an invariant factor `D` of `T`, write `D^[a]` for its copy on current
coordinate `a` of `Y`.  The action on factor algebras is

```text
R^(-1)(D^[a])=D^[[a+1]_3].                              (4.1)
```

At the wrap, `T` appears, but `D` is `T`-invariant, so it does not change
the algebra.

### Theorem 4.1 (exact invariant-hull saturation)

Choose arbitrary positions `a_0,a_1,a_2 in {0,1,2}` and put

```text
C= B_0^[a_0] join B_1^[a_1] join B_2^[a_2].            (4.2)
```

Then its minimal `R`-invariant hull is exactly

```text
Hull_R(C)
 =join_(n in Z)R^(-n)C
 =join_(i=0)^2 join_(k=0)^2 B_i^[k]
 = A^[0] join A^[1] join A^[2].                        (4.3)
```

Equivalently, the last algebra is the Cartesian tensor factor `A^3` of
`X^3`.  In particular, if the base has first been replaced by the factor
`A`, then

```text
Hull_R(C)=B(Y).                                         (4.4)
```

#### Proof

By (4.1), the orbit of `B_i^[a_i]` consists of its three coordinate copies
`B_i^[k]`; the extra powers only repeat them.  Joining first over the orbit
and then over `i` gives the middle member of (4.3).  Regrouping by the
source coordinate gives the last member.  QED.

Theorem 4.1 is a statement solely about the coordinate root and invariant
factor algebras.  It does **not** use `lambda`, graphness, pairwise
independence, the Latin divisions, mixing, or even convergence (0.1).

### Lossless common-factor consequence

Let `phi:Y->W` be a factor map of `R`, and let

```text
G=phi^(-1)(D_W).                                        (4.5)
```

Call `phi` lossless for one typed track if, for each `i`, the role-`i`
interface `pi_i` on the corresponding current coordinate can be recovered
by a fixed measurable decoder from `phi`.  Algebraically this means that
for some positions `a_i`,

```text
B_i^[a_i] subset G,        i=0,1,2.                     (4.6)
```

Since `G` is `R`-invariant, Theorem 4.1 gives

```text
A^[0] join A^[1] join A^[2] subset G.                  (4.7)
```

Thus on the base factor `A` a lossless common factor is generating and is
a mod-zero isomorphism by standardness.  Requiring recovery of all three
maps `J_i` gives the same conclusion immediately from
`C_0 join C_1 join C_2=A^3`.

This is the precise sense in which the phase cannot be hidden.  A factor
that does not retain these response interfaces may of course be trivial or
lossy, but then it has discarded the hard typed law and cannot be used to
deduce the original correlation.  When the `B_i` are the minimal response
factors, exact retention of their complete conditional kernels entails
(4.6) by their defining minimal-sufficiency property.

---

## 5. A root graph descends to an original full graph

The next lemma is the elementary tensor fact needed to audit the proposed
application of R-336.

### Lemma 5.1 (determinism descends through independent tracks)

For `k=0,1,2`, let `(A_k,B_k,C_k)` have law `theta_k`, and assume the three
triples are independent.  If

```text
(C_0,C_1,C_2) is measurable with respect to
sigma((A_k,B_k)_(k=0)^2),                               (5.1)
```

then, for every `k`, `C_k` is measurable with respect to
`sigma(A_k,B_k)`.  If in addition the analogous statements hold after
cyclically choosing any of `A,B,C` as output, then every `theta_k` is a
full measured Latin graph whenever all its two-coordinate marginals are
product.

#### Proof

Let `H_k=sigma(A_k,B_k,C_k)` and `H_(-k)=join_(j!=k)H_j`.  These algebras
are independent.  For every bounded `h(C_k)`, independence gives

```text
E(h(C_k) | sigma(A_k,B_k) join H_(-k))
 =E(h(C_k)|sigma(A_k,B_k)).                             (5.2)
```

If (5.1) holds, the left side equals `h(C_k)`.  Hence every bounded
function of `C_k` is `sigma(A_k,B_k)`-measurable.  Apply the same argument
to the two division statements.  Product two-coordinate marginals then
say that almost every row and column is measure preserving; the recovered
division maps make them mod-zero isomorphisms.  QED.

### Theorem 5.2 (no typed-to-untyped gain from the root)

Work on the factor `(X,A,mu,T)` so that (0.4) is the complete base algebra.
Assume only that `lambda` in (0.1) has product two-coordinate marginals; do
not assume that `lambda` is a graph.  Let `Gamma` be the root cluster in
(2.6).

Suppose there is a lossless common `R`-factor `phi:Y->W` in the sense of
(4.6), and suppose the pushed-forward joining `phi^3_*Gamma` is the graph
law of one measured full Latin operation on `W`.  Then `phi` is a mod-zero
isomorphism and `lambda` itself is the graph law of one measured full Latin
operation on `X`.

#### Proof

By Theorem 4.1, the factor algebra of `phi` is all of `B(Y)`, so `phi` is a
mod-zero isomorphism.  Transport the asserted graph operation back to `Y`.
Under the explicit permutation (2.3), `Gamma` is the law of three
independent triples with laws `lambda^k` from (2.5).  Graph determinism and
both Latin divisions on `Y` descend, by Lemma 5.1, to graph determinism and
both divisions for each `lambda^k`.  Each `lambda^k` has product pair
marginals because fixed coordinate powers preserve that property.  Hence
each `lambda^k` is a measured full Latin graph.

Finally, fixed coordinate shifts can be conjugated out.  For example, if

```text
T^(c_2(k))x_2
 =g_k(T^(c_0(k))x_0,T^(c_1(k))x_1)       lambda-a.s.,   (5.3)
```

then

```text
x_2=T^(-c_2(k))g_k(T^(c_0(k))x_0,
                         T^(c_1(k))x_1)                 (5.4)
```

is the required graph map for `lambda`, and the two divisions conjugate in
the same way.  QED.

Thus graphness of `lambda` was not used to prove the root formula or the
invariant saturation; it is a **conclusion** forced by the proposed common
full-Latin root graph.  Since `lambda` is already an ordinary off-diagonal
cluster of `T`, R-336 can then be applied directly to this original graph.
The root has supplied no intermediate case between the typed hard law and
the homogeneous full graph law.

---

## 6. A realizable nonmedial finite wiring stress

Let `Q={0,1,2,3,4,5}` with uniform measure and use the Latin table

```text
0  4  5  3  1  2
1  2  3  4  5  0
2  0  1  5  3  4
3  1  2  0  4  5
4  5  0  1  2  3
5  3  4  2  0  1.                                      (6.1)
```

Denote the operation by `f`.  It is nonmedial, since at
`(a,b,c,d)=(0,0,1,1)` one has

```text
f(f(a,b),f(c,d))=5,
f(f(a,c),f(b,d))=2.                                    (6.2)
```

Put

```text
X=Q^2,       mu=uniform,
pi_0(u,v)=u,       pi_1(u,v)=v,
pi_2(u,v)=f(u,v).                                      (6.3)
```

The internal same-point law of `(pi_0,pi_1,pi_2)` is the full Latin graph
of `f`, and every two of the three factors join the whole algebra of `X`.

### Construction of the external full-state law

Take independent uniform

```text
U_0,V_0,U_1,V_1,U_2 in Q.                              (6.4)
```

Let `D_1(u,c)` be the unique `v` satisfying `f(u,v)=c`, and set

```text
X_0=(U_0,V_0),
X_1=(U_1,V_1),
C=f(U_0,V_1),
X_2=(U_2,D_1(U_2,C)).                                  (6.5)
```

Let `lambda_Q=Law(X_0,X_1,X_2)`.

### Proposition 6.1 (hard typed law with one full-state secret)

Every `X_i` has law `mu`, every pair `(X_i,X_j)` has law `mu times mu`, and

```text
pi_2(X_2)=f(pi_0(X_0),pi_1(X_1))                       (6.6)
```

exactly.  Conditional on `(X_0,X_1)`, the state `X_2` is uniform on six
points, so

```text
H(X_2|X_0,X_1)=log 6.                                  (6.7)
```

#### Proof

Equation (6.6) is the definition.  Given `X_0`, the variable `V_1` is
uniform, so the row-permutation property makes `C` uniform and independent
of `X_0`; adjoining independent `U_2` makes `X_2` uniform and independent
of `X_0`.  Given `X_1`, the variable `U_0` is uniform, so the column
property gives the same conclusion for `(X_1,X_2)`.  The pair
`(X_0,X_1)` is independent by construction.  Given `X_0,X_1`, `C` is
fixed, `U_2` is uniform, and `u |->(u,D_1(u,C))` is a bijection onto the
six solutions of `f(u,v)=C`.  This proves (6.7).  QED.

There is also a sharp type-pattern statement.  For `t_i in {0,1,2}`, the
output `pi_(t_2)(X_2)` is determined by
`(pi_(t_0)(X_0),pi_(t_1)(X_1))` only for the aligned pattern

```text
(t_0,t_1,t_2)=(0,1,2).                                 (6.8)
```

For every other pattern the conditional law of the output is uniform on
`Q`.  Indeed, `U_2` is independent, and for fixed `C` the map
`U_2 |-> D_1(U_2,C)` is a permutation, so output types `0` and `1` are
uniform even given the full input states.  For output type `2`, either the
input reveals `(U_0,V_1)` exactly, which is (6.8), or at least one of
`U_0,V_1` remains conditionally uniform by the Latin row/column property;
then `f(U_0,V_1)` is uniform.

### The actual nine-variable cyclic wiring

Take three independent copies

```text
(X_0^k,X_1^k,X_2^k),       k=0,1,2,                   (6.9)
```

of `lambda_Q` and define three product states `Y_i in X^3` by

```text
(Y_i)_a=X_i^[a+i]_3.                                   (6.10)
```

This is exactly the inverse of the permutation (2.3).  Define three
role-dependent maps into the same set `Q^3` by

```text
(Phi_i(y))_k=pi_i(y_[k-i]_3).                           (6.11)
```

Then

```text
(Phi_i(Y_i))_k=pi_i(X_i^k),                             (6.12)
```

and therefore

```text
Phi_2(Y_2)=f^(times 3)(Phi_0(Y_0),Phi_1(Y_1))           (6.13)
```

with both divisions.  This is a fully realizable finite hard Latin wiring.
The operation `f^(times 3)` is nonmedial by (6.2).  What fails is exactly

```text
Phi_0=Phi_1=Phi_2.                                      (6.14)
```

Their factor algebras join to the whole algebra of `X^3`, and from (6.7)

```text
H(Y_2|Y_0,Y_1)=3 log 6.                                (6.15)
```

Thus their common lossless refinement is not a graph.

For an even more literal single-phase audit, choose any coloring
`tau:{0,1,2}->{0,1,2}` and use one common coordinate-local map

```text
Phi_tau(y)=(pi_(tau(a))(y_a))_(a=0)^2.                 (6.16)
```

For source track `k`, the three selected types are

```text
(tau(k),tau(k-1),tau(k-2)).                             (6.17)
```

The aligned pattern `(0,1,2)` can occur for at most one `k`: alignment at
`k` fixes all three colors, and alignment at either other track assigns a
different color to position `k`.  Proposition 6.1 and independence of the
tracks therefore give

```text
H(Phi_tau(Y_2) | Phi_tau(Y_0),Phi_tau(Y_1))
 >=2 log 6.                                             (6.18)
```

So a single phase leaves at least two uncancelled tracks.  Taking the
`R`-invariant hull of a phase which contains all three types restores the
whole algebra by Theorem 4.1 and raises the exact residual entropy to
(6.15).

This model is intentionally only a finite probability wiring.  It is not
claimed to be an off-diagonal cluster of a mixing `Z`-automorphism.  Its
purpose is to falsify any proposed finite wiring identity which silently
replaces the three maps in (6.11) by one common map or treats invariant
phase saturation as graph preserving.

---

## 7. Comparison with the earlier root and clock audits

The derivation above was independent of the following earlier results; the
comparison fixes the exact increment.

1. **R-074.**  Dividing times by a fixed power preserves a bad correlation
   after fixed residue shifts, but the shifted role observables remain
   role dependent.  Equations (2.9)--(2.10) give the finite-coordinate
   analogue.  Lemma 3.2 identifies the new obstruction as an integral
   phase winding, not a failure of time separation.
2. **R-292.**  The earlier exponent-table audit observed uncancelled factors
   for phase monomials and ruled out arbitrary superlacunary alignment by a
   fixed finite product.  Theorems 2.1 and 4.1 strengthen the hard-Latin
   part in a different direction: they give the exact nine-coordinate
   tensor law and the exact minimal invariant factor algebra, with no
   monomial or superlacunarity assumption.
3. **R-322.**  A visible finite clock is nonmixing, whereas the coordinate
   root is mixing.  Here the phase is invisible precisely because a common
   invariant factor must contain its entire orbit.  The role-dependent
   interfaces retain the graph; the orbit-saturated common interface
   retains the full-state secret quantified in (6.15).

---

## 8. Quantifier and circularity audit

1. Formula (1.1), including the floor, is valid for all positive and
   negative integers.  No ordering or positivity of the `p_i(m)` is used.
2. Pairwise separation is preserved by (0.6) with an explicit fixed error
   in (1.4).
3. The nine-coordinate permutation (2.3) is fixed once and for all; it
   does not depend on `m` or on the signs of the times.
4. The tensorization theorem and invariant-hull theorem do not assume that
   `lambda` is a graph.  Theorem 5.2 derives graphness of `lambda` only from
   the additional proposed full-Latin root graph.
5. Fixed carry corrections are role dependent.  Lemma 3.2 proves that they
   cannot be replaced by one common integer phase correction when the
   three residues are distinct.
6. A trivial or lossy common factor is not excluded.  It does not retain
   the response factors and cannot transfer the original hard defect.  The
   no-go theorem is exactly for the lossless reduction required to apply
   homogeneous graph-origin mediality to the typed endpoint.
7. Tensor graph descent uses ordinary conditional expectation and finite
   independence only; no continuity of a measurable operation under weak
   convergence is invoked.
8. The order-six stress realizes a finite probability law and all displayed
   phase maps exactly.  It is not promoted to an off-diagonal cluster or a
   counterexample to multiple mixing.

Status: completed for the stated cyclic-root wiring theorem.  The root does
not provide a typed-to-untyped bridge beyond the already homogeneous
full-graph case.
