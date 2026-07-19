# R-775: same-order origin repair -- marked self-transpose audit

## 0. Verdict

Literal one-`T` provenance does **not** turn the negative R-774 two-order
calculation into a same-order identity.

There are two different transposes, and the distinction is decisive.

1. The completed-replica involution `J` used by the two grouped orders acts
   on one adjacent square by simultaneous bit complement

   ```text
   C: 00<->11,                    10<->01.           (0.1)
   ```

   In a transverse surjective all-two top term, if
   `t=|P_0 intersect Q_0|`, then

   ```text
   n_01=t,       n_00=n_11=2-t,       n_10=2r-4+t. (0.2)
   ```

   Transversality gives `t<=1`.  Hence at every relevant `r>=5`, and in
   fact for every `r>=3`, `n_10!=n_01`.  The marked occurrence multiset is
   not complement invariant.  Therefore a nonzero unresolved raw top term
   cannot satisfy a literal marked identity

   ```text
   Jq=lambda q,                   |lambda|=1,        (0.3)
   ```

   merely by relabelling its occurrences.  The global replica partner is a
   different local active/frozen chart.
2. R-766's active-axis transpose `hatsigma` has the better corner action

   ```text
   hatsigma: 00<->11,             10->10, 01->01,   (0.4)
   ```

   but it is fully marked.  Every side occurrence is transported by its
   frozen offset `Delta_x`.  On the canonical root cycle one may choose the
   `00/11` pair so that

   ```text
   (Delta_00,Delta_11)=(L_i-R_i,R_i-L_i),           (0.5)
   ```

   with zero offsets on the mixed corners.  If `L_i!=R_i`, this is not one
   common diagonal translation.  One-`T` stationarity permits the latter,
   not the occurrencewise transport (0.5).  Moreover `hatsigma` exchanges
   the `P`-reader chart with the `Q`-reader chart and changes the normalized
   inverse-shifted remote tail.

The exact one-insertion root formula makes the loss visible.  A `00`
insertion has the `P`-row reader

```text
D_n^P
 =<U^[q_w(n)]f_y,
    P_0 M_(d(L,R)) V_(kappa_P) P_top h_n^Q>,        (0.6)

d(L,R)=U^[p_i(L)]f-U^[p_i(R)]f.                    (0.7)
```

The active transpose instead has a `Q`-row cluster, transported occurrence
marks, a different normalized `P`-tail, and the transposed side insertion.
Literal graph origin says that both rows come from powers of the same `T`;
it supplies no identity between `kappa_P` and `kappa_Q`, their conditional
operators, or their nested ordered values.  Global replica exchange is
worse: it carries the fixed color (0.7) to

```text
d(b,a)=U^[p_i(b)]f-U^[p_i(a)]f,                    (0.8)
```

which is moving in the original active chart.

A literal Bernoulli/Walsh one-`T` calculation below realizes one centered
one-insertion canonical cycle with

```text
G(10,100)=1,                    G(100,10)=0.        (0.9)
```

The nine ordinary occurrence colors and the distinguished base color
`f_*` are translates of one fixed centered bounded payload; the inserted
color `d` is the difference of its two translates exactly as in (0.7).
The two incidence maps are transverse all-two matchings.  This rules out a universal
finite-row scalar self-transpose or signed marked cancellation.  Its frozen
offsets are prepared for one finite row; it is not a fixed cofinal bad
graph sequence and is not a counterexample to multiple mixing.

Finite `J`-closure also does not help.  It creates the orbit
`{q,Jq}` and hence `J`-even/odd combinations, but reverse-order reader-last
decay gives

```text
Lambda_BA(q)=Lambda_AB(Jq)=0,                      (0.10)
```

leaving `Lambda_AB(q)` unchanged in either orbit combination.  One-`T`
origin adds common-translation invariance to this algebra; (0.5)--(0.8)
show that the missing identification is not a common translation.

Thus the only possible repair is a genuinely new same-order origin lemma,
not a hidden symmetry:

### `G_same-order-origin-transfer`

For every actual previsible R-767 post-reader full-top term, either its
matching-row/future-row table has equal existing ordered limits while the
insertion, root reader, inverse-shifted tail and marked chart stay fixed, or
the complete pair of physically retelescoped sorting paths has an exact
same-order cancellation with all those marks carried.

This is sufficient and remains open.  No universal multiple-mixing theorem
is claimed.

---

## 1. Exact transformations of one local graph term

At two adjacent hierarchy levels write

```text
L=a_j,          b=b_j,          a=a_(j+1),          R=b_(j+1). (1.1)
```

For a local occurrence `c=(epsilon,i;eta,k)`, its time is

```text
t_c(a,b)
 =(1-epsilon)p_i(L)+epsilon p_i(b)
 +(1-eta)p_k(a)+eta p_k(R).                         (1.2)
```

The active incidence labels are

```text
A(c)=k if eta=0 and 0 if eta=1,
theta(c)=i if epsilon=1 and 0 if epsilon=0.          (1.3)
```

Thus `10` is active on both axes, `00` only on the `a` axis, `11`
only on the `b` axis, and `01` on neither.

### 1.1 Completed replica exchange

Exchange the completed replicas at both physical levels.  The row ledger is

```text
(L,b;a,R)->(b,L;R,a).                               (1.4)
```

Direct substitution gives

```text
t_(epsilon,eta;i,k)(B,A)
 =t_(1-epsilon,1-eta;i,k)(A,B),                     (1.5)
```

so the bit map is (0.1).  In particular, the active `10` mate of a `00`
insertion becomes `01`, while the old active rows become the new frozen
rows.  The special fixed color (0.7) becomes (0.8).  Therefore the image is
not the same one-fixed-insertion coefficient in the same adjacent chart.

At the complete-source level the exchange is still a legitimate
antilinear involution:

```text
(Jq)(A,B)=conjugate(q(B,A)),                        (1.6)

Lambda_AB(Jq)=conjugate(Lambda_BA(q)).              (1.7)
```

Equation (1.7) is an opposite-order identity.  The local typing loss in
(1.4)--(1.5) explains why it cannot be strengthened termwise to a
same-chart, same-order identity.

### 1.2 Active-axis transpose

R-766 instead interchanges only the two active parameters `a,b`, keeps the
outer rows in their declared roles, reverses the two local bit positions,
and transports the frozen marks.  Its corner map is (0.4), and

```text
t_c(b,a)=t_(sigma c)(a,b)+Delta_c,                  (1.8)

Delta_10=Delta_01=0,
Delta_(00(i,k))=L_i-R_i,
Delta_(11(i,k))=R_k-L_k.                            (1.9)
```

The fully marked involution `hatsigma` adds `Delta_c` to the occurrence
offset, giving the exact identity

```text
F_(hatsigma q)(a,b)=F_q(b,a).                       (1.10)
```

The natural flat catalogue contains the address-transposed occurrence with
its natural frozen offset.  It need not contain the additionally shifted
mark with the same coefficient.  Hence (1.10) identifies a different
marked term, and even that identification relates the two parameter orders.

The three involutions must remain distinct:

```text
completed replicas J:     complement, 10<->01, active/frozen exchange;
active axes hatsigma:     10 and 01 fixed, side-offset transport;
Hermitian response arms:  ket/bra exchange and conjugation, no axis swap.
                                                               (1.11)
```

## 2. A corner-count obstruction to marked `J` self-transpose

Let `P=ker A` and `Q=ker theta` be the two transverse perfect matchings of
a surjective all-two top term.  Their root blocks have size two.  Put

```text
t=|P_0 intersect Q_0|.                              (2.1)
```

The root-root occurrences are precisely the `01` corners, so `n_01=t`.
The two members of `P_0` which are not in `Q_0` are `11`, and the two
members of `Q_0` which are not in `P_0` are `00`.  Therefore

```text
n_01=t,              n_00=n_11=2-t.                (2.2)
```

There are `2r` occurrences, hence

```text
n_10=2r-n_01-n_00-n_11=2r-4+t.                     (2.3)
```

Transversality excludes `P_0=Q_0`, so `t<=1`.  More importantly,

```text
n_10-n_01=2r-4>0                   (r>=3).          (2.4)
```

The completed-replica map `C` exchanges `10` and `01`.  Any marked
self-identification of a raw occurrence term, even after an arbitrary
occurrence permutation, must preserve corner multiplicities.  Equation
(2.4) forbids this.  A phase `lambda` changes the scalar coefficient, not
the occurrence multiplicities, and cannot repair the obstruction.

This proves:

### Proposition 2.1 (no generic marked `J` fixed point in the top sector)

At the least unresolved arity `r>=5`, a nonzero transverse surjective
all-two top raw datum is not a literal marked fixed point of the completed
replica involution `J`.  Its global partner lies in a different local
active/frozen chart.  Accidental scalar equality after integrating special
colors is not excluded, but it is not an address or origin theorem and
cannot be assumed uniformly over the raw catalogue.

For the canonical connected cycle

```text
(P_i,Q_i),             (P_i,Q_(i-1)),       i mod r, (2.5)
```

with roots `P_0,Q_0`, one has

```text
(n_00,n_01,n_10,n_11)=(1,1,2r-3,1).                (2.6)
```

At `r=5` this is `(1,1,7,1)`, while its complement has
`(1,7,1,1)`.  The inserted edge

```text
x_*=(P_1,Q_0)   is 00,
y  =(P_1,Q_1)   is its 10 P-mate.                  (2.7)
```

Under `C` these become `11` and `01`, not the `11` insertion together with
its `10` `Q`-mate required by the transposed common-reader formula.  This is
an exact literal occurrence counterledger, before any limit is taken.

## 3. Why the fully marked active transpose is not a repair

The count obstruction does not apply to `hatsigma`, because (0.4) preserves
the `10/01` counts.  The canonical cycle even has an abstract graph
automorphism exchanging its `P` and `Q` vertices.  The physical marks and
chronology still prevent a same-order identification.

### 3.1 The side-offset vector is not a source gauge

Choose the same nonroot role on the canonical `00` and `11` side edges.
Equations (1.9) give the offset vector

```text
Delta_(00)=L_i-R_i,
Delta_(11)=R_i-L_i,
Delta_x=0 on every mixed corner.                    (3.1)
```

For `L_i!=R_i` it is nonconstant.  Diagonal invariance of a one-`T` source
allows

```text
tau_x ->tau_x+c            for every occurrence x, (3.2)
```

because one may translate the source point once.  It does not allow
`tau_x->tau_x+Delta_x` separately.  Thus genuine one-`T` stationarity
does not turn the natural partner into the fully transported partner.

This is exactly R-766's offset/color support defect.  The fact that all
occurrence functions are translates of one fixed payload does not help:
different translates are different marked colors, and the response
coefficient measure need not be invariant under (3.1).

### 3.2 The matching reader changes from `P` to `Q`

For the `00` orientation, take the `P` graph row first and let
`kappa_P` be its literal cluster.  With `x_*` and `y` as in (2.7), normalize
the remaining `Q` row at `Q_0`:

```text
q_j(n)=p_j(n)-p_0(n).                               (3.3)
```

The root block is

```text
U^[p_(P_1)(m)] [d(L,R) U^[q_1(n)]f_y].             (3.4)
```

One common source shift removes `p_(P_1)(m)`, and the resulting conditional
coefficient is (0.6).  The root reader is common only because `x_*` and `y`
are in the same `P` block.

After active transposition, the side insertion is `11`; its common mate is
the `10` member of a `Q` block.  The first cluster is now a `Q`-row cluster
`kappa_Q`, the inner row is normalized at a `P` root, and the remote top
tensor is grouped over the other `Q` blocks.  Schematically,

```text
D_m^Q
 =<U^[q'_(w')(m)]f'_(y'),
    P_0 M_(d^sigma) V_(kappa_Q)P_top h_m^P>.        (3.5)
```

Both `kappa_P` and `kappa_Q` have literal graph origin, but they are limits
of different rows selected at different places in the nested chronology.
No registered theorem gives

```text
V_(kappa_Q)=R V_(kappa_P)R^(-1)                    (3.6)
```

with the transported multipliers and readers, nor equality of the ordered
values (0.6) and (3.5).  Product proper marginals type the remote Hilbert
spaces; they do not identify these full-top conditional operators.

### 3.3 The inverse-shifted full-arm reader also changes

One may normalize a complete one-`T` source product only once.  If a
released edge starts at time `a_e` and the other factors are collected in
`H`, then the exact identity is

```text
(U^[a_e]F_g)H
 =U^[a_e](F_g U^[-a_e]H).                           (3.7)
```

The base reader is `F_g U^[-a_e]H`, not merely `F_g`.  Under either the
active transpose or the mirror retelescope, the distinguished start is
changed to `a'_e`, giving

```text
F_(g') U^[-a'_e]H'.                                 (3.8)
```

The canonical cycle already has distinct relative changes: in the simple
linear row `p_i(t)=it`, swapping `a=10,b=100` changes the occurrence starts
by

```text
0 on (P_i,Q_i),
90 on (P_i,Q_(i-1)), 1<=i<r,
-90(r-1) on (P_0,Q_(r-1)).                         (3.9)
```

These are not one common shift.  Therefore (3.7) cannot identify all
inverse-shifted tail readers with one source translation.  Discarding the
factor `U^[-a_e]H` is precisely the illegal rolewise-normalization move.

## 4. Finite signed closure still leaves the same component

Let `mathcal C` be any finite raw catalogue closed under the completed
replica involution `J`.  Its non-fixed orbits have two elements.  For one
orbit write

```text
L=Lambda_AB(q),               Lambda_BA(q)=0.       (4.1)
```

The strongest useful reader-last conclusion and the exact source exchange
give

```text
Lambda_AB(Jq)=0,
Lambda_BA(Jq)=conjugate(L).                         (4.2)
```

Consequently, for every scalar coefficient `c`,

```text
Lambda_AB(cq+conjugate(c)Jq)=cL,
Lambda_AB(cq-conjugate(c)Jq)=cL.                   (4.3)
```

Making the orbit `J`-even or `J`-odd changes the opposite-order value, not
the uncontrolled target component.  A larger finite catalogue is the
direct sum of these one- and two-element orbit calculations.  Finite
closure gives no relation among the remaining numbers
`Lambda_AB(q)` from distinct two-element orbits.

The top-sector count in Section 2 says more about the actual catalogue:
global `J` does not preserve the local root-reader chart of an unresolved
term.  To restore a canonical one-insertion form, one must retelescope the
mirror adjacent swap.  That operation introduces a different signed list,
changes which rows are active, and changes the fixed insertion and
inverse-shifted tail.  Equality of the two complete finite telescopes at a
fixed row does not identify corresponding raw components, and passing it
through the required nested limits is the same missing order-exchange
problem.

The active-axis orbit has the same algebra.  Equation (1.10) gives

```text
Lambda_AB(F_(hatsigma q))=Lambda_BA(F_q)            (4.4)
```

when all marks and the two orders are licensed.  Thus only an exceptional
fully marked eigenrelation `hatsigma q=lambda q` would transfer the zero.
Sections 3.1--3.3 show that neither flat coefficient symmetry nor one-`T`
origin provides that eigenrelation.

Conditional-square positivity is a statement about the completed grouped
self-square.  The R-767 product and Hoeffding telescopes are signed, so it
does not impose a sign or a cancellation on each orbit in (4.3).

## 5. A literal one-`T` one-insertion Walsh stress

This section rules out a universal finite-stage scalar identity, while
keeping the exact raw one-insertion syntax.

Let `T` be the fair two-sided Bernoulli shift and write

```text
chi_c(x)=x_c,                 U^[t]chi_c=chi_(c+t). (5.1)
```

Every `chi_c` is bounded and centered.  A product of such characters has
integral one exactly when every coordinate occurs an even number of times;
otherwise its integral is zero.

Take `r=5` and the ten canonical cycle occurrences

```text
e_i=(P_i,Q_i),
o_i=(P_i,Q_(i-1)),                         i mod 5. (5.2)
```

Use the active row

```text
p_j(t)=jt,                a=10, b=100,              (5.3)
tau_(P_i,Q_j)(a,b)=10i+100j.                        (5.4)
```

For the two occurrences in the `Q_j` block choose a target coordinate

```text
S_j=10000j.                                         (5.5)
```

Except at the inserted edge

```text
x_*=o_1=(P_1,Q_0),                                  (5.6)
```

give occurrence `x=(P_i,Q_j)` the fixed color

```text
f_x=chi_(S_j-tau_x(10,100)).                        (5.7)
```

Thus at the row `(10,100)` both occurrences of every untouched `Q_j`
block become the same character `chi_(S_j)`.  In contrast, the two
occurrences of each `P_i` block carry the distinct characters
`chi_(S_i)` and `chi_(S_(i-1))`.  Its quadratic matching payload is
therefore centered.  The product over the five centered `P`-block
payloads is one because every `S_j` occurs exactly twice.  This is the
full-top matching-block Hoeffding sector, not its product-of-means face.

At `x_*`, put

```text
L=1000,                 R=1777,
f_*=chi_(S_0-tau_(x_*)(10,100)-L),
d=U^[L]f_*-U^[R]f_*.                                (5.8)
```

This is exactly one R-767 side insertion.  Its two branches at `(10,100)`
are `chi_(S_0)` and `chi_(S_0+777)`.  Therefore the full ten-occurrence
moment

```text
G(a,b)
 =int U^[tau_(x_*)(a,b)]d
       product_(x!=x_*)U^[tau_x(a,b)]f_x dmu        (5.9)
```

satisfies

```text
G(10,100)=1-0=1.                                    (5.10)
```

After swapping the active rows, an occurrence changes its final character
coordinate by

```text
delta_(P_i,Q_j)=90(i-j).                            (5.11)
```

On each diagonal edge `e_i` this is zero.  On `o_i` it is `90` for
`1<=i<5`, and on `o_0` it is `-360`.  With the spacing (5.5), all ten final
coordinates are distinct in each branch of the inserted difference; the
extra `777` also creates no collision.  Hence

```text
G(100,10)=0-0=0.                                    (5.12)
```

This stress has the following exact provenance.

- Both incidence maps are surjective transverse perfect matchings.
- Every ordinary occurrence color and the distinguished base color `f_*`
  is a translate of the one fixed payload `chi_0`.
- The inserted color `d` is the difference of two centered translates and
  is the literal special coboundary (0.7).
- Every `P`-block payload is centered in each displayed branch/order, so
  the term has full-top Hoeffding syntax.
- The scalar is one ordinary graph moment of powers of one transformation.

It is deliberately only a frozen finite-row stress.  Its occurrence
offsets were chosen after naming this row, and the Bernoulli shift mixes of
all orders.  Thus it neither constructs a nonproduct graph cluster nor
refutes a possible theorem using the exact previsibility and cofinal
chronology of the inherited R-749 response.  It proves the narrower point
needed here: one-`T` syntax, centered top typing, a special coboundary, and
the canonical root cycle do not impose a pointwise scalar self-transpose or
a universal finite signed identity.

## 6. The reader chronology is not reversed by origin

Suppose the matching reader row of the `00/P` term occurs at hierarchy
level `k`, and its first external root-neutral remote-active coordinate is
`a_ell` with `ell>k`.  The two grouped orders are

```text
AB: a_1,...,a_k,...,a_ell,...,a_d | b_1,...,b_d,
BA: b_1,...,b_d | a_1,...,a_k,...,a_ell,...,a_d.    (6.1)
```

The reader precedes the free coordinate in both.  Completed replica
exchange gives the `11/Q` ledger with `b_k` and `b_ell`; it preserves
`k<ell` in both block orders.  Active-axis transposition includes an
adjacent-level interchange and mark transport, so it belongs to a
different retelescoped chart rather than reversing the entire internal
order `1<...<d`.

Literal graph convergence does give, for every remote test fixed before
the matching row,

```text
<phi,Z_m(h)> -> <phi,V_kappa h>.                    (6.2)
```

The post-reader term uses `h=h_t` selected after `m`.  Neither the common
source shift, the corner count, nor the special-coboundary formula upgrades
(6.2) to uniform convergence on that moving family.  Selecting the graph
row after `t` would restore the R-773 reader-last proof, but is the opposite
nested order.  Selecting the transpose row invokes (3.5), not the original
coefficient (0.6).

Consequently an origin repair has to be a restricted same-order Fubini/WAP
theorem for the actual inherited table, or an exact cancellation of the two
fully typed retelescopes.  It is not supplied by the fact that every finite
entry is a correlation of powers of the same `T`.

## 7. Minimal remaining lemma

The sharp sufficient statement is the following.

### `G_same-order-origin-transfer`

Fix one actual bounded post-Hoeffding one-insertion full-top term of the
R-767 telescope after the R-749 mark, grid, polynomial, arm, phase,
collision partition and occurrence colors have been frozen previsibility-
correctly.  Suppose a root-neutral remote-active coordinate lies after its
matching reader row.  Then at least one of the following holds.

1. **Same-table interchange.**  The matching-row/future-coordinate table
   has equal existing ordered limits through a reflexive/WAP factorization
   or another literal one-`T` estimate, while keeping fixed the side
   insertion, common root reader, conditional operator, inverse-shifted
   full-arm tail and response chart.
2. **Fully typed path cancellation.**  In the finite sum of the two mirror
   physical sorting-path telescopes, the term cancels with a reader-last
   partner in the target order after carrying the `00/11` sign, every
   `Delta_x`, the `P/Q` reader row, all inverse shifts, arm conjugations and
   the inherited response coefficient.

Either alternative would let R-773 kill the late-free term.  A statement
only that the natural address catalogue is transpose closed, only that the
complete source is replica exchangeable, or only that both `P` and `Q`
rows have graph origin is strictly weaker.

The lemma remains open.  Even if proved, it would eliminate the late-free
same-order sector; the genuine no-free critical thin-gap sector and the
matching-row/protected-coordinate release still require their own closure
unless the proof also covers them.

## 8. Final ledger

```text
transverse surjective all-two top incidence
 -> corner counts (0.2);                                      PROVED

completed replica J
 -> bit complement 10<->01;                                  PROVED

the preceding two facts at r>=5
 -> literal marked fixed point Jq=lambda q;                    FALSE
                                                    count obstruction

R766 fully marked active transpose
 -> exact opposite-parameter identity (1.10);                  PROVED

one-T stationarity
 -> removal of its nonconstant side-offset vector;             FALSE
                                                    only common gauge

00/P insertion
 -> common P-row reader formula (0.6);                          PROVED

active transpose of that term
 -> same P-row cluster, reader and inverse-shifted tail;        FALSE
                                                    becomes Q chart

finite J-closed signed catalogue
+ reverse-order reader-last zeros
 -> target value of the same component vanishes;               FALSE
                                                    orbit algebra (4.3)

literal one-T centered canonical-cycle syntax
 -> pointwise scalar self-transpose;                            FALSE
                                                    Walsh stress (5.10)-(5.12)

replica or active-axis exchange
 -> reversal of the internal reader/free inequality k<ell;     FALSE

G_same-order-origin-transfer
 -> elimination of the post-reader late-free sector;           SUFFICIENT,
                                                                 OPEN.
```

No nonproduct graph cluster, counterexample to multiple mixing, or proof of
the universal theorem is obtained.
