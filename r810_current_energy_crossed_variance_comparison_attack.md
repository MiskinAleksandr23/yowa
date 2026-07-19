# R-810: current physical energy differs from R-799 by a diagonal transfer and a fiber covariance

## 0. Verdict

The complete finite-subcube quantities can be compared exactly, with the
same normalization and polarization.  For one elementary payload write

```text
A_x=W^xF,                    B_x=W^(C-x)G,
a_x=J A_x,                  b_x=J B_x,
r_x=J(A_xB_x).                                      (0.1)
```

Let

```text
S_X=1/(2N)sum_(x in X)(a_x tensor b_x+b_x tensor a_x),
S_X^0=S_X-E_(mu tensor mu)S_X,                      (0.2)

c_X=1/N sum_(x in X)[r_x-a_xb_x].                  (0.3)
```

On the fixed bounded catalogue let `Diag S(z)=S(z,z)` denote literal
source-diagonal evaluation.  The current physical packet barycenter and
the R-799 crossed variance are exactly

```text
B_X=P_0[Diag S_X^0+c_X],                            (0.4)
R_X^fac=||S_X^0||_(L2(mu tensor mu))^2.             (0.5)
```

Consequently

```text
||B_X||_2^2-R_X^fac
 =[||P_0 Diag S_X^0||_2^2-||S_X^0||_2^2]
  +2 Re<P_0 Diag S_X^0,P_0c_X>
  +||P_0c_X||_2^2.                                 (0.6)
```

This is the missing comparison.  It has two independent obstructions.

1. `Diag:L2(mu tensor mu)->L2(mu)` is not a bounded operator.  Its defect
   in the first bracket of (0.6) has no sign and can have arbitrarily large
   positive amplification or a strictly negative value.
2. `c_X` is the same-endpoint conditional covariance
   `J(A_xB_x)-(JA_x)(JB_x)`.  It can be nonzero even when every source/role
   and role/role pair marginal is product.  A parity secret gives
   `S_X^0=0` but `||B_X||_2=1`.

Thus `R_X^fac=o(1)` does not imply `||B_X||_2=o(1)`, even on the complete
finite sum and even with positivity of both final energies.  The
difference (0.6) itself is signed; there is no missing nonnegative error
which R-799 could simply discard.

R-803 does not control (0.6).  Its centered cofinal Cesaro gate, if proved,
identifies the **future-spacer Cesaro invariant** with the post-interchange
quantity (0.5), up to `o(1)`.  It neither bounds current diagonal evaluation
nor kills the current fiber covariance.  Applying R-803 to the current
constituent would reverse the frozen packet chronology and would still
need a bounded diagonal transfer.

The exact sufficient repair is now two-part:

```text
||P_0 Diag S_X^0||_2=o(1),
||P_0 c_X||_2=o(1)                                 (0.7)
```

on the same phase-persistent literal subcubes.  R-799 proves only
`||S_X^0||_2=o(1)` after centered interchange.  Neither implication in
(0.7) is frozen.  They may be combined into the weaker direct gate

```text
G_current-diagonal-covariance-release:
||P_0[Diag S_X^0+c_X]||_2=o(1).                    (0.8)
```

This sharpens R-804's `G_block-subcube-current-energy-release`; it does not
prove it.  No universal multiple-mixing theorem and no graph-origin
counterexample is obtained.

---

## 1. Identical finite catalogue and normalization

Fix one literal inherited or selected subcube:

```text
X subset Z,                    |X|=N,
one terminal total C,
one fixed finite polarized payload,
the fixed P/Q readers, response weights, tails and mark.       (1.1)
```

For an elementary tensor `F tensor G`, use (0.1).  The current physical
leaf and barycenter are

```text
Y_x=P_0r_x=P_0J(A_xB_x),
B_X=1/N sum_xY_x=P_0 r_X,
r_X=1/N sum_xr_x.                                  (1.2)
```

For a finite-projective payload `sum_alpha gamma_alpha F_alpha tensor
G_alpha`, all quantities below are first summed linearly in `alpha`.
Only then is the final squared norm expanded.  Equivalently, absorb
`gamma_alpha` into the `K` side of the complete R-794/R-799 polarization.
This retains every cross-polarization and forbids a termwise signed
substitution.

R-799 indexes the two multiplication orientations by

```text
i=(x,tau),             tau in {0,1},
(K_(x,0),H_(x,0))=(A_x,B_x),
(K_(x,1),H_(x,1))=(B_x,A_x).                      (1.3)
```

Because endpoint multiplication is commutative, both orientations in
(1.3) give the same physical leaf `A_xB_x`; their factor `2` cancels the
`2N` normalization.  After applying `J` to the two factors separately,
the R-799 source tensor is exactly

```text
S_X=1/(2N)sum_(x in X)
       (a_x tensor b_x+b_x tensor a_x).            (1.4)
```

Thus (1.2) and (1.4) use the same `x`, terminal `C`, payload coefficients,
and normalization.  The comparison below is not between one signed
polarization term and a complete Gram sum.

---

## 2. Direct eta-minus-m expansion of the current energy

Disintegrate the endpoint joining over the source:

```text
rho(dz,dA)=mu(dz)rho_z(dA),
(Jf)(z)=int f(A)rho_z(dA),                          (2.1)
```

and let

```text
eta(dA,dA')=int rho_z(dA)rho_z(dA')mu(dz),
m=rho_A tensor rho_A.                              (2.2)
```

For every bounded endpoint function `f`,

```text
||P_0Jf||_2^2
 =int f(A)conjugate(f(A'))deta
  -int f(A)conjugate(f(A'))dm.                    (2.3)
```

Apply this to

```text
f_X=1/N sum_(x in X)A_xB_x.                        (2.4)
```

The exact current energy is

```text
||B_X||_2^2
 =1/N^2 sum_(x,y in X)
  [int A_x(A)B_x(A)
       conjugate(A_y(A')B_y(A'))deta
   -int A_x(A)B_x(A)
       conjugate(A_y(A')B_y(A'))dm].               (2.5)
```

Every term in (2.5) keeps the two factors of one leaf on the **same**
endpoint replica before conditional expectation.  This is the physical
diagonal order.

By contrast, R-799 first takes the separate conditional expectations
`a_x=JA_x` and `b_x=JB_x`.  After the centered graph/Cesaro interchange,
its complete `eta-minus-m` constant becomes

```text
R_X^fac=||S_X-E S_X||_(L2(mu tensor mu))^2.         (2.6)
```

Formula (2.6) is the complete symmetrized Gram variance, including the
four `(A/B)` orientation cross terms from (1.3).  Formula (2.5) is not
obtained by applying a bounded map to (2.6): it multiplies endpoint factors
before `J` and then evaluates the two source replicas on their diagonal.

---

## 3. Exact conditional-covariance decomposition

Define the fiber covariance of one leaf by

```text
c_x=r_x-a_xb_x
   =J(A_xB_x)-(JA_x)(JB_x),                        (3.1)
```

and average it as in (0.3).  On the literal bounded catalogue, diagonal
evaluation of (1.4) is well defined and obeys

```text
(Diag S_X)(z)=S_X(z,z)
 =1/N sum_xa_x(z)b_x(z).                           (3.2)
```

Therefore

```text
r_X=Diag S_X+c_X.                                  (3.3)
```

Put

```text
S_X^0=S_X-E_(mu tensor mu)S_X.                     (3.4)
```

The subtracted term is a scalar constant.  Since `P_0` kills every source
constant,

```text
P_0 Diag S_X=P_0 Diag S_X^0.                      (3.5)
```

Combining (1.2), (3.3), and (3.5) proves (0.4).  Expanding its squared norm
and subtracting (0.5) proves (0.6), with no limit or interchange.

The two operations exposed here are different:

```text
endpoint fiber multiplication before J
 -> conditional covariance c_X;

separate J on both factors, then source replicas z=w
 -> Diag S_X^0.                                    (3.6)
```

R-799 deliberately stops before both operations.  Its source-tensor
estimate is powerful precisely because `J tensor J` is bounded and no
source diagonal is applied.

---

## 4. The diagonal-transfer defect has no sign

There is no bounded inequality

```text
||P_0 Diag S||_2 <=C||S||_(L2(mu tensor mu))       (4.1)
```

on finite bounded symmetric tensors with a universal `C`.

### Positive amplification stress

Let the source be uniform on `Z/nZ`, choose a centered sign or phase
`h` with `|h|=1`, and put

```text
S_n(z,w)=1_(z=w)h(z).                              (4.2)
```

This is a bounded symmetric finite-rank tensor with `E S_n=0`.  Directly,

```text
||S_n||_(L2(mu tensor mu))^2=1/n,
P_0 Diag S_n=h,
||P_0 Diag S_n||_2^2=1.                            (4.3)
```

The first bracket in (0.6) equals `1-1/n>0`, and the amplification ratio
in squared norm is `n`.  Every finite symmetric matrix admits a finite
polarized tensor decomposition, so this stress respects the complete
finite-sum algebra.  It is not claimed to come from literal graph rows.

### Negative defect stress

On the uniform three-point source take the symmetric mean-zero matrix

```text
S_-(z,w)=
 [[0, 1,-1],
  [1, 0, 0],
  [-1,0, 0]].                                      (4.4)
```

Its diagonal is zero and

```text
||S_-||_2^2=4/9.                                   (4.5)
```

Thus the first bracket of (0.6) is `-4/9<0`.  Positivity of
`R_X^fac=||S_X^0||^2` and of `||B_X||^2` does not impose a sign on their
difference.

These stresses are finite-dimensional implication firewalls.  Their point
is that source tensor convergence in `L2(mu tensor mu)` cannot be passed to
the source diagonal by continuity, even for symmetric finite tensors.
Graph origin would have to provide a new uniform trace/diagonal estimate
on the reached catalogue.

---

## 5. The fiber covariance can be a pure full-top secret

There is also an exact positive probability stress with no diagonal tensor
at all.  Let the source sign `Z` and one endpoint sign `A` be independent
and fair, and set

```text
B=ZA.                                               (5.1)
```

Then every pair among `Z,A,B` is independent.  Conditional on the source,

```text
E(A|Z)=E(B|Z)=0,
E(AB|Z)=Z.                                         (5.2)
```

For the one-leaf catalogue `A_x=A`, `B_x=B`, equations (0.1)--(0.3) give

```text
a_x=b_x=0,
S_X^0=0,                   R_X^fac=0,
c_X=Z,                     B_X=Z,
||B_X||_2^2=1.                                     (5.3)
```

Thus separate conditional expectations lose the complete parity secret,
while multiplication before `J` recovers it exactly.  Every proper pair
face is product, so proper-face productness does not force `c_X=0`.

The static three-sign model can be placed independently at every time over
a Bernoulli mixing source to give the same local conditional algebra.  It
is still not asserted to be a separated same-sequence graph cluster; it is
a firewall against deleting (0.3) by pairwise independence or positivity.

The term `||P_0c_X||^2` in (0.6) is nonnegative, but the mixed term

```text
2 Re<P_0 Diag S_X^0,P_0c_X>                       (5.4)
```

is signed.  Neither component may be removed termwise from the complete
energy.  R-795/R-803's pure-full-top compact-secret stresses have exactly
this conditional-covariance typing.

---

## 6. What R-803 would and would not release

R-803 isolates the cofinal gate

```text
G_centered-four-row-cofinal-Fejer-fusion.           (6.1)
```

If supplied, the centered same-row part of the **next-spacer Cesaro
invariant** may be interchanged with the nested graph limit.  R-799 then
turns the remaining complete crossed constant into (0.5), and source
tensor mixing yields

```text
R_X^fac=||S_X^0||_2^2=o(1)                         (6.2)
```

on every large distinct reached packet.

Equation (6.2) does not give the first estimate in (0.7), because (4.2)--
(4.3) disprove continuity of `Diag`.  It does not give the second estimate,
because `c_X` was removed before the R-799 source tensor was formed and
the parity stress (5.1)--(5.3) makes that loss exact.

There is also a quantifier mismatch.  R-803/R-799 identify the Cesaro limit
of energies after appending a future ordinary spacer.  The current
phase-persistent subcube is one fixed constituent selected upstream.
Even a proved (6.1) supplies a good adaptive future spacer, not (0.7) for
that already selected current packet.  Applying its conclusion to the
current leaf would assume the R-793/R-804 continuation bridge.

Accordingly

```text
R-803 centered cofinal fusion
 + R-799 source-tensor decay
 -/-> current ||B_X||_2 decay.                     (6.3)
```

A stronger graph theorem could still control the complete sum
`P_0[Diag S_X^0+c_X]` by cancellation without controlling its two pieces
separately.  That is why (0.8) is the weakest direct gate, while the two
estimates in (0.7) are a clean sufficient interface.

---

## 7. Consequences for the block-subcube route

R-804 proves, for a random literal subcube `Z`,

```text
E_Z B_Z=B_full                                    (7.1)
```

and hence a positive-probability phase-persistent subcube.  R-807 proves
that arbitrary two-parameter block pairs do not add another Riesz
contraction and retain a nonnegative self diagonal.

The present comparison explains both facts at the physical/source-tensor
interface.  R-799 can make `S_Z^0` small for every distinct induced packet
after centered interchange.  The phase can nevertheless reside in

```text
P_0 Diag S_Z^0,             P_0c_Z,
or their complete sum.                                    (7.2)
```

The first possibility is concentration on the source diagonal; the second
is a conditional full-top secret.  Neither changes the fixed readers or
weights, and neither is registered as a proper role face merely by
partitioning time digits into blocks.

Therefore finite nonnested phase-persistent subcubes would indeed suffice
**if** (0.8) were proved uniformly on them.  The finite-subcube expectation
identity alone cannot prove it: Jensen gives

```text
E_Z||B_Z||_2^2>=||B_full||_2^2.                    (7.3)
```

This is the desired contradiction boundary, not an available upper bound.

---

## 8. Final ledger

```text
current complete physical packet
 -> eta-minus-m formula (2.5) with multiplication before J;      PROVED

R-799 complete crossed constant
 -> source-tensor variance ||S_X^0||^2;                          PROVED R-799

identical X/C/polarization/normalization
 -> exact comparison (0.4)--(0.6);                               PROVED

missing current term
 -> only one nonnegative residual;                               FALSE

source diagonal on finite symmetric tensors
 -> bounded L2(mu tensor mu)-to-L2(mu) map;                       FALSE

diagonal-transfer defect
 -> fixed sign;                                                   FALSE
                                      stresses (4.2)--(4.5)

proper source/role and role/role pair faces
 -> fiber covariance c_X vanishes;                               FALSE
                                      parity stress (5.1)--(5.3)

S_X^0=0
 -> current B_X=0;                                               FALSE

R_X^fac=o(1)
 -> P_0 Diag S_X^0=o(1);                                        OPEN / FALSE GENERICALLY

R_X^fac=o(1)
 -> P_0c_X=o(1);                                                 NO ARROW

R-803 centered cofinal fusion + R-799
 -> future-spacer invariant / crossed residual decay;            CONDITIONAL

the preceding conditional decay
 -> current phase-persistent subcube energy decay;                OPEN

two estimates (0.7)
 -> current B_X=o(1);                                            PROVED

G_current-diagonal-covariance-release;                            OPEN
G_centered-four-row-cofinal-Fejer-fusion;                         OPEN R-803
G_block-subcube-current-energy-release;                           OPEN R-804

global theorem;                                                   OPEN.
```

## Frozen inputs

```text
r794_direct_adaptive_physical_diagonal_attack.md
r795_literal_graph_invariant_release_attack.md
r799_crossed_partition_gram_variance_attack.md
r803_centered_four_row_cesaro_interchange_attack.md
r804_positive_block_subcube_packet_bridge_attack.md
r807_two_parameter_arbitrary_block_append_attack.md
```
