# R-925: hostile audit of the R-920 moving-cycle obstruction

## 0. Verdict

**PASS, WITH ONE QUANTIFIER MADE EXPLICIT / THE FIXED-WINDOW COMPILER
HAS EXACTLY THE SCOPE CLAIMED / THE REINDEXING IN (3.5), THE FIBREWISE
TV CONSTANT, THE FROZEN-RATIO MIXING LIMIT, AND THE ENDPOINT-COLLISION
LOWER BOUND ARE CORRECT / THE HIDDEN-PHASE MODEL IS STATIONARY, HAS ALL
THREE PROPER FACES PRODUCT, AND IS CORRECTLY LABELLED POSITIVE-ENTROPY
AND NONERGODIC / `G_R920` IS SUFFICIENT FOR THE SAME-READER SIGN GATE
ONLY WHEN THE FROZEN PAIR IS AVAILABLE ARBITRARILY FAR DOWN THE STRICT
TAIL / FOR DISTINCT READERS THE CONDITIONAL PRODUCT MUST HOLD OVER THE
SAME ENLARGED ROOT WHICH CONTAINS THE DEFECT / NO CIRCULAR MOVING-WINDOW
USE OF R-883 AND NO PROOF OF `G_2` OCCURS.**

No repair of the frozen R-920 primary is required.  Its prose already
says to send the frozen rows down the strict tail, and it already presents
the distinct-reader requirement as an addition to a fibrewise
approximation over one fixed root.  The two qualifications above merely
make those readings formal; weakening either one would make the proposed
gate insufficient.

The audit was performed independently of the primary checker.  In
particular, the endpoint collision was checked after disintegration over
the graph root, and the hidden-phase claims were checked on complete
finite process cylinders rather than only at one time.

---

## 1. Integrity and scope of the fixed-window compiler

The authoritative R-920 manifest
`approx_moving_cycle_attack_r920.sha256` has SHA-256

```text
3df7c865e70eb178fd3cacac286c493824423e56e67092768470db3b4a50a367.
```

It freezes the report and checker and pins the repaired/audited R-883 and
audited R-915 inputs.  The primary checker and every entry of its manifest
pass.  R-925 also pins the audited R-919 bundle when checking the
distinct-reader warning.

R-883 gives weak convergence of one fixed row reader at a time and then
uses a triangular iteration.  If `E` is a finite set of integers selected
first, a cylinder

```text
F(y)=F_0((phi(T^t y_1),psi(T^t y_2))_(t in E))
```

is one fixed bounded reader on the remote point.  It may therefore be
inserted in the finite determining catalogue before any late rows are
chosen.  The same argument works for finitely many such readers and for
any one fixed, possibly large or negative, gap `d`, by inserting
`{0,d}` into `E`.

There is no hidden uniformity here.  If the offset is changed to
`a_i-a_j` after row `j` starts moving, the reader itself changes with the
weak-limit index.  Weak convergence cannot test such a moving reader.
Moreover the exact equality

```text
a_j+(a_i-a_j)=a_i
```

shows that this is not merely a missing rate: the moving cylinder reuses
an old physical endpoint.  Adding a fixed finite offset to all endpoints
preserves full separation eventually; adding the row-dependent completion
offset does not.  Thus Lemma 2.1 has precisely the claimed fixed-window
scope.

---

## 2. Rectangle algebra and the one-replica typing

Put

```text
A=a_i+u,  B=A+d_i,  C=A+d_j,  D=A+d_i+d_j.
```

The four packet edges in (3.1)--(3.2) are

```text
[phi_A psi_B] [phi_C psi_D]
[phi_A psi_C] [phi_B psi_D].
```

Their product is

```text
(phi_B psi_B)(phi_C psi_C)=q_B q_C,
```

which is exactly (3.3).  With `u=0` and
`y=(T^(a_i)x,T^(b_i)x)`, the two grouped sides become

```text
A_j(y)=phi(y_1)psi(y_2)
       phi(T^(d_j)y_1)psi(T^(d_j)y_2),

C_j(y)=phi(y_1)phi(y_2)
       psi(T^(d_j)y_1)psi(T^(d_j)y_2),
```

and their product is

```text
D_j(y)=q(T^(d_j)y_1)q(y_2).
```

This verifies every coordinate in (3.5), including signed gaps.  For a
general anchor `u`, replace `y` by its diagonal shift `T^u y`; stationarity
then gives the same formula.

The typing conclusion is unavoidable: after `j` is frozen, `A_j` and
`C_j` are functions of the same late point `Y_i`.  R-883 makes different
points `Y_i,Y_r,...` conditionally independent; it never makes two
functions of one `Y_i` independent.  When `phi=psi`, the two functions
are pointwise equal.  When the readers differ, their product `D_j(Y_i)`
is, from the accepted premises alone, measurable on the replica
coordinate, not on the root.

---

## 3. The fibrewise TV constant and the circularity test

On a fixed root fibre let a sign `A` have

```text
P[A=1]=p,                 m=E[A]=2p-1.
```

The diagonal law of `(A,A)` has masses `p,1-p` on `(1,1),(-1,-1)`.
The product of its marginals has the four masses
`p^2,p(1-p),p(1-p),(1-p)^2`.  Hence

```text
TV(Law(A,A),Law(A) tensor Law(A))
 =2p(1-p)=(1-m^2)/2.                                  (3.1)
```

The constant in R-920 (4.3) is therefore exact, not just an upper bound.
It is one half of the conditional variance of the sign increment.
Consequently a fibrewise product error tending to zero is equivalent to
`|E[A|root]| -> 1`.  That is the increment determinism which the proposed
R-915 stability step is supposed to obtain.  Importing it as an
unexplained consequence of R-883 would be circular.  R-920 does not make
that import.

An integrated weak-cylinder approximation would in any case be weaker
than pointwise fibrewise TV.  The primary correctly asks for the latter
only inside the new open gate; it does not claim R-883 supplies it.

---

## 4. Frozen ratios and literal endpoint collision

After actual rows `i,r` have been frozen,

```text
Z(t)=h_i(t)h_r(t)=Z(0) o T^t
```

is one fixed sign reader on the original system.  Full separation implies
`|d_j| -> infinity`, so invertible mixing gives

```text
E[Z(0)Z(d_j)] -> (E Z(0))^2,
P[Z(0)!=Z(d_j)] -> (1-(E Z(0))^2)/2.                   (4.1)
```

For late `i,r`, the strict tail Gram makes `E Z(0)` as close to
`theta` as desired.  If

```text
|E Z(0)| <= alpha=(1+theta)/2<1,
```

then the limit in (4.1) is at least `(1-alpha^2)/2`; after a finite
threshold it is at least

```text
(1-alpha^2)/4>0,
```

exactly the conservative constant used in R-920 (5.4).  No mixing rate or
uniformity in the reader is used: the reader is frozen before `d_j` moves.

The collision lower bound is also literal.  In the completion window
`t=a_i-a_j`, the `phi` endpoint of row `j` equals the `phi` endpoint of
row `i`.  The actual two-coordinate projection is `(U,U)`.  The
one-coordinate proper-face identity gives marginal `mu` on each remote
role even after disintegration over the graph root; since `phi` is a fair
sign, the conditional-product target has two independent fair copies.
The diagonal law and the independent law have TV exactly `1/2` by (3.1).
Data processing makes the TV of any proposed full product target at least
`1/2`.  Thus no appeal to a finer catalogue can remove the obstruction.

For distinct readers some of the other shared vertices carry different
readers, so no identical-sign lower bound is asserted there.  One exact
same-reader endpoint collision already proves the stated failure of the
fresh-copy target.

---

## 5. Hidden-phase firewall

Let `S,A` be independent iid fair-sign processes and let `C` be an
independent, time-constant sign with `E C=rho`, `0<rho<1`.  Define

```text
Y_1=A,                   Y_2=C S A.
```

The construction is stationary under the shift of `S,A` with `C` fixed.
It is not ergodic because `C` is a nonconstant invariant.  On every finite
time cylinder:

* `(S,Y_1)` is visibly a product of two Bernoulli laws;
* conditional on `(S,C)`, multiplication by the fresh fair pad `A`
  makes `Y_2` fair and independent of `S`, so `(S,Y_2)` is product;
* `R=C S` is itself an iid fair process independent of `A`, and the Haar
  change of variables `(A,R)->(A,AR)` makes `(Y_1,Y_2)` product.

Thus all three proper process faces, not merely their time-zero
marginals, are product.  The packet and its root response are

```text
v_t=C S_t,             E[v_t|S]=rho S_t,
theta=rho^2 in (0,1).
```

In the relative-iid power over `S`, independent copies `C_l,A_l` give

```text
v_l(t)v_l(t+d)=S_tS_(t+d),
v_l(t)v_k(t)=C_lC_k.
```

The first quantity is root-determined for every fixed gap, while the
second is a nonconstant invariant whenever `l!=k`.  Hence the relative
extension is not ergodic and cannot be substituted for the original
weakly mixing system in the R-915 ratio step.

The entropy warning in R-920 is correct.  An `N`-block of the whole
triple determines `S_[0,N)`, `A_[0,N)`, and the single bit `C`; its entropy
is `2N+H(C)`, so the entropy rate is two bits per time.  This is a
positive-entropy abstract channel firewall, not a zero-entropy graph
counterexample.

---

## 6. Exact quantifiers for the sufficient gate

For the same-reader sign specialization, the sufficient statement must be
read in the following cofinal form:

> For every sufficiently late tail cutoff `L`, one can choose distinct
> frozen rows `i,r>=L` and a cofinal sequence of later rows `j` for which
> the collision-respecting fibrewise cycle estimate implies
> `P[Z_(i,r)(0)!=Z_(i,r)(d_j)] ->0`.

For each fixed selected pair, (4.1) then forces

```text
|E Z_(i,r)(0)|=1.                                      (6.1)
```

Taking `L -> infinity` and using the strict tail Gram gives
`theta=1`, contradicting `0<theta<1`.  Equivalently, choose `L` so late
that `|E Z-theta|<(1-theta)/2`; then (6.1) is already impossible.  A
statement about only one uncontrolled early frozen pair would not imply
anything about `theta`.  The phrases "strict ... tail" and "sending the
frozen rows down the strict tail" in R-920 encode the cofinal reading, so
the primary needs no repair, but the quantifier must not be weakened in a
later registry entry.

For distinct readers, the defect is

```text
J_(b_i+u)J_(a_i+u+d_j),             J=phi psi.
```

Adjoining the complete `J` process to the root makes the defect
root-measurable, but conditional independence is not monotone under root
enlargement.  Therefore the needed approximation must be a conditional
product over that same enlarged root (or provide an equivalent signed
factorization).  Root-measurability of the defect alone is insufficient.
This is exactly the caveat proved in R-919 and is compatible with R-920's
wording that the defect condition is additional to a fibrewise product
over one fixed root.

Finally, fair-sign density only guarantees a nonzero exposed tensor
`phi tensor psi`; it does not guarantee `phi=psi`.  Thus the cofinal gate
above would close only the same-reader sign `G_2` branch.  The general
distinct-reader signed-defect step, `G_2`, triple mixing, and every
higher-order gate remain open.

---

## 7. Audit ledger

```text
fixed finite-window R-883 compiler                              PASS
uniform row-dependent moving-window compiler                    NOT PROVED
R-920 equation (3.5), including signed gaps                     PASS
same-reader fibrewise TV = conditional variance / 2             PASS
frozen-ratio mixing limit and constant c_theta                  PASS
literal endpoint-collision TV lower bound 1/2                   PASS
hidden-phase stationarity and all complete proper faces         PASS
hidden-phase strict Gram and invariant replica ratio            PASS
hidden-phase zero entropy / graph origin                        FALSE / NOT CLAIMED
G_R920 sufficiency with cofinal frozen-pair quantifier           PASS
G_R920 sufficiency for one uncontrolled frozen pair             FALSE / NOT CLAIMED
distinct-reader root-measurability without enlarged-root iid     INSUFFICIENT
moving-cycle closure / G_2 / triple mixing                      OPEN.
```

