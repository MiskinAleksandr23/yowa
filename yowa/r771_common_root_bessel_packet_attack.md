# R-771C: common-root Bessel packets and the exact release obstruction

## 0. Verdict

The transverse-cycle mate observation is correct and useful, but it does
not by itself create the required packet.

If the inserted side occurrence is `00`, its mate in the `P` matching is
necessarily `10`.  Hence both root occurrences carry the same active
`P`-row shift.  After normalizing that graph coordinate, the side
coboundary `d` and the root orbit test `U^[q_w(n)]f_y` are independent of
the finite `P`-graph approximation row.  For a `11` insertion the identical
statement holds with `P,Q` exchanged.

This yields one exact common-root formula.  For fixed active inner row `n`,
let

```text
Z_(m,n)=product_(a!=a_*)
 U^[p_a(m)-p_(a_*)(m)]g_(a,n)^0.                  (0.1)
```

Along a graph subsequence converging to `kappa`,

```text
Z_(m_j,n) -> V_kappa h_n       weakly in L2(mu).  (0.2)
```

Therefore varying the graph-approximation scale cannot make these tails
asymptotically orthogonal while retaining a nonzero coefficient.  If
`v_n=V_kappa h_n!=0`, their iterated far-off Gram limit is

```text
lim_i lim_j <Z_(m_i,n),Z_(m_j,n)>=||v_n||_2^2.    (0.3)
```

Only the residuals `Z_(m_j,n)-v_n` can be made almost orthogonal; the
retained response is carried by their common weak component `v_n`.

There is a genuine conditional positive route using **different outer
histories**, rather than different approximants to the same history.  If a
legal surrounding level shifts the two root occurrences equally, but
varies at least one remote edge through pairwise separated relative times,
then lower-order mixing constructs arbitrarily large remote Bessel packets
with the same `d` and root reader.  A positive-density
response-retaining subfamily would then contain a branch whose corner
defect is `O(M^(-1/2))`.

The exact obstruction is that the `00 -> 10` fact controls only the two
digits of the current adjacent swap.  It says nothing about the digits of
the inserted occurrence and its mate at another hierarchy level.  At each
candidate level there is the dichotomy

```text
root-neutral legal free level:
  root-pair shifts agree modulo one common gauge,
  while a remote relative address varies cofinally;

root-address lock:
  every cofinal remote variation also changes the root datum,
  or the nominal root-neutral variation is trapped in a finite
  R-730 legality band.                              (0.4)
```

Even in the first branch, the completed response mark may concentrate on
one history.  In the locked branch, a protected collision follows only if
a fixed root fiber carries nonvanishing response mass.  Neither conclusion
follows from the incidence cycle.  The missing statement is precisely a
root-fiber version of `G_row-release`, not a new automatic collision.

The exact ledger is

```text
00 side occurrence
 -> its P-mate is 10 and the P-graph row has a common root reader; PROVED

11 side occurrence
 -> its Q-mate is 10 after exchanging axes;                       PROVED

many graph approximants of one fixed history
 -> asymptotically orthogonal remote pullbacks with retained response; FALSE
                                                   common weak component

one legal root-neutral, remote-active free level
 -> a common-root remote Bessel packet;                            PROVED
                                                   conditionally on freedom

positive-density response retention on that packet
 -> one response-retaining O(M^(-1/2)) corner defect;             PROVED

transverse cycle incidence
 -> existence of the legal free level;                            NO ARROW

root-address lock
 -> protected collision of positive response mass;               NO ARROW

G_root-fiber-release
 -> either the Bessel branch or a protected collision branch;     SUFFICIENT,
                                                                  OPEN.
```

No nonproduct literal graph cluster, graph counterexample, or proof of
universal multiple mixing is constructed.

---

## 1. Exact side-mate lemma and the common root reader

Let `P=ker A` and `Q=ker theta` be the two transverse perfect matchings in
the all-two sector.  A `00` occurrence `x_*` satisfies

```text
A(x_*)=a_*!=0,             theta(x_*)=0.           (1.1)
```

Let `y` be its other occurrence in the `P` block `a_*`.  If
`theta(y)=0`, then the two-element blocks `P_(a_*)` and `Q_0` coincide,
contrary to transversality.  Hence

```text
A(y)=a_*!=0,               theta(y)=w!=0,          (1.2)
```

so `y` is `10`.  Similarly, the mate in `Q` of a `11` occurrence must have
both labels nonroot and is `10`.

For the `00` orientation, cluster the `P` graph row

```text
lambda_m=(T^[p_0(m)],...,T^[p_(r-1)(m)])_*mu.     (1.3)
```

first.  The two occurrences `x_*,y` lie in coordinate `a_*`, so both carry
the common outer shift `p_(a_*)(m)`.  Their remaining `Q` labels are
`0,w`.  Normalize the inner row at label zero and absorb the fixed frozen
offsets into the colors.  The root block is

```text
U^[p_(a_*)(m)] [d U^[q_w(n)]f_y].                 (1.4)
```

Shifting the whole source integral by `-p_(a_*)(m)` removes the displayed
outer factor.  Put

```text
psi_n=conjugate(U^[q_w(n)]f_y)d                    (1.5)
```

with the harmless conjugations changed according to the inherited arm.
Then the finite graph coefficient is

```text
D_(m,n)=<psi_n,Z_(m,n)>,                           (1.6)
```

where `Z_(m,n)` is (0.1).  The reader `psi_n` is independent of `m`.
This is the exact gain from the mate lemma.

For

```text
h_n=tensor_(a!=a_*)g_(a,n)^0,                     (1.7)
```

graph convergence gives, for every fixed `phi in L2(mu)`,

```text
<phi,Z_(m_j,n)>
 -><phi,V_kappa h_n>.                              (1.8)
```

Bounded occurrence colors make the sequence uniformly bounded in `L2`,
so bounded-test convergence extends to all `L2` readers.  This proves
(0.2).  Equation (1.6) converges to the synchronized-root coefficient

```text
D_n=<U^[q_w(n)]f_y,P_0M_dV_kappa h_n>.            (1.9)
```

The `11` orientation gives the same formulas after transposing the two
matching axes.

---

## 2. Why the graph-approximation row cannot be the free scale

### Lemma 2.1 (weak-limit Gram floor)

Let `z_j->v` weakly in a Hilbert space.  Then

```text
lim_i lim_j <z_i,z_j>=||v||^2.                    (2.1)
```

Here the inner limit is taken with `i` fixed, and the outer limit then lets
`i` escape.

#### Proof

For fixed `i`, weak convergence gives

```text
lim_j<z_i,z_j>=<z_i,v>.
```

Letting `i` tend to infinity and using weak convergence once more gives
`<v,v>`.  QED.

Apply the lemma to `z_j=Z_(m_j,n)` and `v=V_kappa h_n`.  If a cofinal
subsequence were asymptotically orthogonal in the sense that its far-off
Gram entries tend uniformly to zero, (2.1) would force `v=0`.  In
particular, a retained nonzero response

```text
<psi_n,v>!=0                                      (2.2)
```

rules out such an orthogonal packet.

One can select a subsequence on which the residuals

```text
e_j=Z_(m_j,n)-v                                   (2.3)
```

are almost orthogonal, because `e_j->0` weakly.  But

```text
<psi_n,Z_(m_j,n)>
 =<psi_n,v>+<psi_n,e_j>,                           (2.4)
```

and the second term already tends to zero.  Bessel applied to the
residuals leaves the common response untouched.  Thus choosing many late
approximants to one cluster moment cannot be the desired release.

This is stronger than saying that a higher-order correlation estimate is
missing.  It is an exact incompatibility between orthogonality and
retention on the same graph-convergent tail.

---

## 3. Conditional Bessel gain from a genuinely free outer level

Different completed outer histories can have different remote tensors,
so Lemma 2.1 does not exclude a packet of that kind.  The following is the
exact positive statement.

### Definition 3.1 (root-neutral remote-active level)

Freeze one side insertion and all earlier typed data.  A surrounding
parameter `t` is root-neutral if its time contributions to `x_*` and `y`
differ by a constant independent of `t`.  Equivalently, one common source
shift removes its `t`-dependence from the root block (1.4).

It is remote-active if, after that common shift, at least one remote
`P`-edge has a nonconstant endpoint-time difference.  It is legally free
if arbitrarily many values `t_1,...,t_M` may be chosen so that

1. every completed history is pointwise R-730 legal;
2. the varying remote edge times are cross-history pairwise separated; and
3. the frozen occurrence colors, side coboundary, root reader, and response
   chart remain the same.

The third clause is physical typing, not merely equality of the raw role
labels.

### Lemma 3.2 (free-level remote Bessel packet)

At a least unresolved order `r>=5`, assume mixing through every order below
`r`.  A legally free root-neutral remote-active level produces, for every
`M` and `eta>0`, histories with one common `psi` and remote top tensors
`h_1,...,h_M` whose Gram matrix satisfies

```text
||Gram(h_1,...,h_M)||_op<=C+eta,                  (3.1)
```

where `C` depends only on the frozen finite color catalogue and not on
`M`.

#### Proof

The remote tensor inner product factorizes over the `r-1` product
coordinates.  On the declared varying edge, an off-diagonal inner product
is a correlation of at most four fixed bounded occurrence colors.  The
cross-history separation and mixing through order four make it arbitrarily
small.  This use is licensed because `r>=5`.

Choose `t_j` recursively so that every off-diagonal varying-edge inner
product is at most

```text
eta/[M B^(2r-4)],                                  (3.2)
```

where `B` bounds all occurrence colors.  The remaining tensor factors are
bounded by the corresponding powers of `B`.  Hence every off-diagonal
entry of the full Gram matrix is at most `eta/M`, while its diagonal is at
most one fixed constant `C`.  Gershgorin's bound gives (3.1).  The finite
legality and chart requirements are imposed at each recursive choice by
the legally-free hypothesis.  QED.

### Proposition 3.3 (response-retaining Bessel selection)

Let

```text
D_j=<x,K_d h_j>,            K_d=P_0M_dV_kappa P_top, (3.3)
```

with the same `x,d,K_d` for all `j`.  If (3.1) holds, then

```text
sum_(j<=M)|D_j|^2
 <=(C+eta)||K_d^*x||_2^2.                          (3.4)
```

If a fixed response-retaining set `J_good` has
`|J_good|>=rho M`, one member satisfies

```text
|D_j|<=sqrt[(C+eta)/(rho M)] ||K_d^*x||_2.         (3.5)
```

#### Proof

The analysis map `v ->(<v,h_j>)_j` has squared norm equal to the Gram
operator norm.  Apply it to `v=K_d^*x`, restrict to `J_good`, and take the
minimum.  QED.

After one common finite thinning on which the response and defect scalars
of all candidates converge, (3.5) gives one fixed response-retaining branch
with arbitrarily small limiting corner defect.  This is the orthogonal-tail
counterpart of R-768C's common-tail Blum--Hanson lemma.

---

## 4. The exact address/chronology dichotomy

At a candidate hierarchy level `ell`, let `c_x(t)` denote the time digit
added to occurrence `x` when its parameter is `t`.  The algebraic
dichotomy is

```text
c_(x_*)(t)-c_y(t) is constant,
and some remote c_u(t)-c_z(t) is nonconstant;       (free candidate)

or every nonconstant remote relative digit forces
c_(x_*)(t)-c_y(t) to change.                       (address lock) (4.1)
```

This is exhaustive level by level.  The `00 -> 10` mate lemma proves the
first equality for the current **matching graph row**.  Section 2 shows why
that row cannot be reused as the orthogonal release scale.  At any other
level, the two occurrences carry new address digits, and their current
corner types impose no relation on those new digits.  Thus transversality
does not select the free branch of (4.1).

There are two further chronology losses even when the first line of (4.1)
holds algebraically.

1. If `ell` precedes an already frozen later level, R-730 dominance may
   confine `t` to a finite legality band.  Ordinary convergence gives a
   cofinal tail, not arbitrarily many accurate values inside that band.
2. If `ell` is appended after the marked flat is completed, varying it
   changes the evaluated word table and the response mark.  R-767 permits
   one common quantizer for a prescribed finite family of laws, but does
   not say that a positive response survives on a fixed-density family of
   the resulting histories.

Accordingly the genuinely useful first branch is not merely an unused raw
digit.  It is the **legally free and response-previsible** level of
Definition 3.1.  No frozen theorem supplies one.

It is useful to state the same dichotomy without choosing a level.  Let
`mathcal H_d` be the finite outer-history set at a completed depth.  Define

```text
Root(H)=the full typed datum (d,root color,root orbit,
                             arm,atom and frozen offsets),
Tail(H)=the remote relative address/payload datum. (4.2)
```

Either some `Root` fiber contains arbitrarily large legally separable
`Tail` packets, or the tail capacity of every root fiber stays bounded or
address-locked.  Cardinality alone is not response retention: the positive
mark may select one history from each large fiber, or one exceptional
history in the whole table.

---

## 5. Why the locked branch is not yet a protected collision

Suppose `Tail` is constant on every `Root` fiber.  Distinct histories in
one root fiber then collide in the selected occurrence projection.  To use
that fact, however, the response-weighted law must put nonvanishing mass in
such a fiber.

The finite probability model is exact.  Let

```text
mathcal H_M={1,...,M},       Root(j)=j, Tail(j)=j,
rho_M(j)=1/M.                                      (5.1)
```

The tail is completely determined by the root, so the model is maximally
address-locked.  Nevertheless every combined fiber is a singleton and its
collision mass is

```text
sum_j rho_M(j)^2=1/M->0.                           (5.2)
```

Total mass one therefore gives no protected collision.

There is an equally sharp response-concentration stress for the free
branch.  Let `h_1,...,h_M` be orthonormal, let `v=h_1`, and put

```text
D_j=<v,h_j>=1_(j=1),
R_j=1_(j=1).                                       (5.3)
```

The total nonnegative response is one and the remote family is ideally
Bessel, but the only response-retaining branch is exactly the branch with
the order-one defect.  Thus orthogonality plus a global positive response
does not imply Proposition 3.3's fixed-density retention.

The missing statement can be named precisely.

### `G_root-fiber-release`

On the same marked legal row, either

1. a root fiber contains a growing remote Bessel packet and a fixed
   positive-density response-retaining subfamily; or
2. a root-locked physical collision fiber carries a nonvanishing fraction
   of the protected response mass.

The first alternative closes the corner defect by Proposition 3.3.  The
second is the input needed by the registered collision/rematching endpoint.
Neither follows from (5.1)--(5.3), positivity, or the transverse cycle.

`G_root-fiber-release` is a localized formulation of the existing
`G_row-release`: it asks the response mass to spread into many usable
remote branches or remain in a detectable collision.  The address-lock
dichotomy locates that gate at the root fiber, but does not prove it and
therefore does not yet merge the synchronized-root and release stages.

---

## 6. Scope

R-771C proves the mate/common-reader identity, rules out the tempting use
of many graph approximants by an exact weak-limit argument, and gives a
complete conditional Bessel route for a truly free outer level.  It also
identifies why the complementary address-locked branch still needs a
response-mass release estimate.  It does not construct the required
response-retaining packet or collision, and it does not settle
`G_PG-synchronized-root` or the full theorem.
