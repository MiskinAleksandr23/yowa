# R-800: joint six-sector block/Gram completion attack

## 0. Verdict

R-796 leaves six nonlocked sectors: the `00/P` and `11/Q` orientations of

```text
matching-row, protected/chart-changing, post-reader.          (0.1)
```

They can be retained jointly, before the two readers are replaced by
separate WOT limits, and written **exactly as one matrix coefficient of one
finite block commutator**.  They also admit an exact four-square Hilbert
polarization.  Both facts are purely algebraic.

The calculation does not close the six sectors.  The exact commutator is
the commutator with the formal `P/Q` chart grading.  Its block operator
anticommutes with that grading, so its norm is exactly twice the norm of
the block operator; no smallness is gained.  The four polarized norm
squares contain the original bra, reader output, inverse-shifted tail and
response weight in one coupled-law vector.  They are not the completed
fixed-reader conditional squares of R-788.

A useful reduction would instead require an actual same-physical-row
factorization of the two sorting orders.  Conditional on that new typing,
the six sectors reduce to finitely many completed `P`/`Q` blocks plus one
physical path commutator and an `o(1)` release.  The exact quantitative
bound is recorded in Section 6.  Neither the factorization nor decay of
the physical commutator follows from the frozen inputs.  Matching-row,
protected/chart-changing and post-reader terms fail at three different
parts of that interface.

Thus the joint attack gives a sharper single gate and rules out an
abstract-Gram shortcut.  It proves neither the universal theorem nor a
dynamical counterexample.

---

## 1. Frozen input and the six-sector scalar

The repaired and independently re-audited R-796 compiler has exactly one
unordered mirror-reader orbit

```text
{00/P,11/Q}.                                             (1.1)
```

Its pre-reader members are killed by the R-773 reader-last/Bessel release,
while its locked members first enter the R-772 locked-address analysis.
This note concerns only the six remaining nonlocked members in (0.1).  Put

```text
S={mr,pc,pr}
  ={matching-row,protected/chart-changing,post-reader}. (1.2)
```

Fix the hard mark, finite surrogate, grid, polynomial, atom, equality
partition, occurrence colors, arms, phases, conjugations, response
coefficients, normalized tails and target nested chronology.  At one
finite physical row let `E_d` be the finite retained occurrence catalogue,
with `tau:E_d->S`.  The fully weighted residual has the form

```text
R_d^(6)=sum_(e in E_d)
 [omega^Q_e <u^Q_e,K^Q_e h^P_e>
  -omega^P_e <u^P_e,K^P_e h^Q_e>].                 (1.3)
```

Here `K^Q_e` and `K^P_e` denote the complete ordered insertion/reader
operators at that finite row.  In the R-779 notation they include objects
of the form

```text
P_0 M_(D_e) V_(kappa_Q) P_top,
P_0 M_(D'_e)V_(kappa_P) P_top,                     (1.4)
```

but (1.3) does not assume `D_e=D'_e`, `K^P_e=K^Q_e`, or equality of the two
tails.  Every atom weight, polarization phase, multiplicity and side sign
is inside `omega^P_e,omega^Q_e`.  The vectors `h^P_e,h^Q_e` retain their
inverse shifts and their pre/post-reader chronology.  No factor in (1.3)
is commuted past another one.

We use scalar products conjugate-linear in the first variable and linear
in the second variable.  A zero weight or missing mirror member may be
retained by inserting the corresponding zero vector, so the block formula
below does not silently discard a sector.

---

## 2. Exact one-commutator block packaging

The reader operators need not be endomorphisms of one Hilbert space.  Keep
their domains and codomains visible:

```text
K^Q_e:D^P_e->O^Q_e,       K^P_e:D^Q_e->O^P_e.       (2.1)
```

Here `u^Q_e,u^P_e` live in the two typed output copies and
`h^Q_e,h^P_e` in the two typed tail domains.  The output copies may both
be source `L2` spaces, but no identification with either remote-tail
domain is assumed.  On

```text
mathcal H_e=O^Q_e direct-sum O^P_e
             direct-sum D^Q_e direct-sum D^P_e
```

set

```text
Gamma_e=diag(I_(OQ),I_(OP),-I_(DQ),-I_(DP)),

          [0 0 0 K^Q_e]
K_e =    [0 0 K^P_e 0]
          [0 0 0     0]
          [0 0 0     0],                             (2.2)

U_e=(conjugate(omega^Q_e)u^Q_e,
     -conjugate(omega^P_e)u^P_e,0,0),
H_e^tail=(0,0,h^Q_e,h^P_e).                         (2.3)
```

Direct calculation gives

```text
(1/2)[Gamma_e,K_e]H_e^tail
       =(K^Q_e h^P_e,K^P_e h^Q_e,0,0),              (2.4)
```

and hence exactly

```text
omega^Q_e<u^Q_e,K^Q_eh^P_e>
-omega^P_e<u^P_e,K^P_eh^Q_e>
 =(1/2)<U_e,[Gamma_e,K_e]H_e^tail>.                 (2.5)
```

Now take the direct sum over all `e` and all three sector types:

```text
mathcal H_d=direct-sum_(e in E_d)mathcal H_e,
Gamma_d=direct-sum_e Gamma_e,
K_d=direct-sum_e K_e,
U_d=direct-sum_e U_e,
H_d^tail=direct-sum_e H_e^tail.                     (2.6)
```

Then all six sectors satisfy the single exact identity

```text
R_d^(6)=(1/2)<U_d,[Gamma_d,K_d]H_d^tail>.           (2.7)
```

This packaging preserves all weights, tails and finite-row chronology.  It
does not identify the two readers or their domains: `K^P_e` and `K^Q_e`
remain separate rectangular blocks.

The fatal limitation is also exact.  Since `K_e` maps only the negative
tail grading to the positive output grading,

```text
Gamma_e K_e=-K_e Gamma_e,
[Gamma_e,K_e]=2Gamma_eK_e=2K_e,
||[Gamma_e,K_e]||=2||K_e||.                         (2.8)
```

The same identities hold for the direct sum.  Thus (2.7) is one typed
finite-row **grading commutator**, but it is a relabelling of the entire
residual, not a small reader-order commutator.  Calling it a commutator
cannot supply an `o(1)` estimate.

---

## 3. Exact Gram completion and its typing failure

Put

```text
X_d=U_d,
Y_d=(1/2)[Gamma_d,K_d]H_d^tail.                    (3.1)
```

Equation (2.7) is `R_d^(6)=<X_d,Y_d>`.  Complex polarization gives the
exact finite completion

```text
R_d^(6)=(1/4)sum_(k=0)^3(-i)^k
               ||X_d+i^kY_d||^2.                  (3.2)
```

In particular,

```text
Re R_d^(6)
 =(1/4)(||X_d+Y_d||^2-||X_d-Y_d||^2).              (3.3)
```

There is no sign or phase problem in (3.2).  The problem is the physical
type of the squares.  A nonzero output component of `X_d+i^kY_d` is

```text
conjugate(omega^Q_e)u^Q_e+i^kK^Q_eh^P_e

or

-conjugate(omega^P_e)u^P_e+i^kK^P_eh^Q_e.          (3.4)
```

These are norm squares in the original coupled finite-row law.  They mix a
marked bra with a selected reader output and its opposite-arm normalized
tail.  By contrast, an R-788 completed block is the centered leaf average

```text
b_(sharp,d)=N_d^(-1)sum_x
 (|Q_sharp A_(d,x)^xi|^2
   -int|Q_sharp A_(d,x)^xi|^2dmu),                 (3.5)
```

where one fixed reader, one fixed finite-projective input and all square
cross terms have first been compiled on one licensed graph packet.

Nothing in (3.2) constructs (3.5).  Expanding (3.4) produces two baseline
self-energies and the desired cross coefficient.  After the full-role and
proper-face projection, the signed surviving cross pieces are no longer
positive.  This is exactly the R-756 PSD-identification firewall.

Consequently

```text
abstract four-square completion
  -/-> finite sum of completed R-788 P/Q squares.             (3.6)
```

Taking the direct sum over all six sectors does not improve the arrow:
direct sums create no cross-sector cancellation, while putting the sectors
in one ordinary sum would create artificial cross terms absent from
(1.3).

---

## 4. Sector-by-sector test inside the joint block

The joint block localizes, rather than removes, the three failures.

| paired sectors | what is common before WOT splitting | why completed squares plus a useful path commutator do not yet follow |
|---|---|---|
| `00/P` + `11/Q` matching-row | the active physical row itself | the coordinate is the reader row, so the selected weak reader coefficient has not been compiled into a complete conditional square; the two tails and response weights remain different |
| `00/P` + `11/Q` protected/chart-changing | one finite response ledger | the free coordinate changes root reader, side color, atom, arm, phase or chart; no licensed common chart transport identifies two legal order-path maps |
| `00/P` + `11/Q` post-reader | the full finite sorting zero-loop | its intermediate vertices use different reader/tail chronologies; selecting the post-reader corner before transporting the entire loop leaves exactly the R-774/R-775 same-order origin gap |

For post-reader terms, the elementary two-factor identity

```text
n_0n_1-t_0t_1
 =(n_0-t_0)t_1+n_0(n_1-t_1)
 =t_0(n_1-t_1)+(n_0-t_0)n_1                     (4.1)
```

says that two complete finite paths agree.  Their common value can be
nonzero.  It does not say that the selected `00/P` corner cancels the
selected `11/Q` corner.  Moving all intermediate vertices through the
target nested order is the missing physical path transfer.

The three sector classes are disjoint priority buckets and the frozen
inputs impose no coefficient identity across them.  Hence a cancellation
which merely sums the three buckets has no licensed basis.  In particular,
the exact block identity must still work if a frozen finite response has
zero coefficient in two buckets; joint notation cannot rely on those
buckets to cancel the third one.

---

## 5. Two finite stresses

### 5.1 Even equal readers do not cancel unequal tails

Take one scalar Hilbert space and put

```text
K^P=K^Q=I,       u^P=u^Q=1,
omega^P=omega^Q=1,       h^P=1, h^Q=-1.           (5.1)
```

Then

```text
R=<1,1>-<1,-1>=2.                                  (5.2)
```

For the four-space block construction,

```text
U=(1,-1,0,0),       H^tail=(0,0,-1,1),
(1/2)[Gamma,K]H^tail=(1,-1,0,0).                   (5.3)
```

Thus `||U+Y||^2=8`, `||U-Y||^2=0`, and (3.3) returns `2` exactly.  Equal
reader operators do not remove a response carried by different tails,
weights or chronology.  The large plus square is just a coupled-law
self-energy, not an R-788 completed block.  This is an algebraic stress,
not a realization of the full Rokhlin compiler.

### 5.2 Conditional projections can have an order-one commutator

Even if a future typing represents the two physical orders by orthogonal
conditional-expectation projections, projection structure alone does not
give smallness.  On the uniform three-point space take the fields generated
by the partitions

```text
A={{1,2},{3}},       B={{1},{2,3}}.                 (5.4)
```

Their genuine conditional-expectation projections are

```text
P_A=[1/2 1/2 0],        P_B=[1   0   0],
    [1/2 1/2 0]             [0 1/2 1/2]
    [0   0   1]             [0 1/2 1/2].           (5.5)
```

With the constant field as common past,

```text
[P_A,P_B]=(1/4)[ 0 -1  1],
                  [ 1  0 -1]
                  [-1  1  0],

rho(A,B|R)=1/2,       ||[P_A,P_B]||=sqrt(3)/4,
<e_1,[P_A,P_B]e_2>_(L2(unif))=-1/12,
<sqrt(3)e_1,[P_A,P_B]sqrt(3)e_2>_(L2(unif))=-1/4.  (5.6)
```

R-751 supplies a conditional maximal-correlation bound only after the
actual defect has been typed as this kind of common-past commutator.  The
frozen proper-face and twofold-mixing inputs supply neither that typing nor
decay of the required maximal correlation.

---

## 6. The useful conditional reduction and the exact `o(1)` ledger

The algebra above distinguishes the useless grading commutator from the
following useful, but open, interface.

### `G_six-sector-common-row-block-commutator`

For every frozen six-sector residual (1.3), before separate `P/Q` WOT
reader limits are taken, there are:

1. a fixed finite list of completed R-788 blocks `b_(a,d)`, each with a
   fixed `P`- or `Q`-reader, fixed mark `m_a` and coefficient `c_a`;
2. one common finite-row Hilbert direct sum, uniformly bounded vectors
   `Xi_d,Psi_d`, and two uniformly bounded actual path operators `A_d,B_d`;
3. a remainder `e_d` already assigned to registered proper/collision,
   Cartesian/null, root-lock/many-root or legal target-order releases;

such that, with every response weight, inverse shift, tail, intermediate
path vertex and target chronology retained,

```text
R_d^(6)=sum_(a=1)^A c_a<m_a,b_(a,d)>
        +<Xi_d,[A_d,B_d]Psi_d>+e_d.                (6.1)
```

The maps `A_d,B_d` must be the two legal physical operations on the same
finite row and common past.  A formal chart grading and an off-diagonal
matrix as in Section 2 do not satisfy the intended analytic part of this
condition.  The required terminal estimates are only

```text
||b_(a,d)||_2=o(1)              for every fixed a,
<Xi_d,[A_d,B_d]Psi_d>=o(1),
e_d=o(1)                                                   (6.2)
```

in the original target order.  Operator-norm commutator decay is a
sufficient but stronger substitute for the middle line.

Indeed (6.1) gives the exact quantitative bound

```text
|R_d^(6)|
 <=sum_a |c_a| ||m_a||_2 ||b_(a,d)||_2
   +||Xi_d||_2 ||[A_d,B_d]||_op ||Psi_d||_2
   +|e_d|.                                           (6.3)
```

Thus, for fixed `A`, bounded marks/vectors and

```text
max_a||b_(a,d)||_2<=beta_d,
||[A_d,B_d]||_op<=gamma_d,
|e_d|<=epsilon_d,                                   (6.4)
```

one has

```text
|R_d^(6)|
 <=(sum_a |c_a| ||m_a||_2)beta_d
   +(sup_d||Xi_d||_2||Psi_d||_2)gamma_d+epsilon_d. (6.5)
```

If `beta_d,gamma_d,epsilon_d->0`, then `R_d^(6)->0`.  For the logically
minimal scalar version replace the middle term in (6.3) by the absolute
matrix coefficient in (6.2); no operator-norm claim is needed.

The still-open minimal R-788 gate would supply the first line of (6.2)
**after** the blocks in (6.1) have been completed.  It does not construct
them and its decay is not currently proved.  R-751 supplies a bound for
the second line **after** a common-past conditional-projection
factorization and a response-specific maximal-correlation estimate have
been proved.  It supplies neither premise here.  Therefore (6.1)--(6.2) is
a sufficient sharpened gate, not a proved decomposition and not claimed
to be absolutely minimal.

---

## 7. Exact logical ledger

```text
R796 nonlocked residual
 -> exactly six orientation/coordinate sectors;                  PROVED

all six finite-row sectors
 -> one direct-sum chart-grading commutator (2.7);                PROVED

chart-grading commutator
 -> norm smallness or cancellation;                              CLOSED NO

all six finite-row sectors
 -> exact two-/four-square Hilbert Gram completion;               PROVED

abstract Gram squares
 -> completed fixed-reader R788 P/Q blocks;                       CLOSED NO

matching-row pair
 -> common physical row, but completed-square typing;             OPEN

protected/chart-changing pair
 -> common response ledger, but licensed chart/path transport;    OPEN

post-reader pair
 -> exact full finite zero-loop, but target-order path transfer;   OPEN

G_six-sector-common-row-block-commutator
+ R788 block decay
+ scalar physical commutator decay
+ registered o(1) releases
 -> R_d^(6)->0 by (6.3);                                         PROVED

premises of that gate from current frozen origin data;            OPEN

universal multiple-mixing theorem;                                OPEN
dynamical counterexample;                                         NONE CLAIMED.
```

The narrow point is now explicit: one must construct, on the original
same-`T` finite rows and before WOT reader splitting, either completed
fixed-reader blocks or an actual two-order common-past factorization whose
single retained commutator matrix coefficient is `o(1)`.  Merely placing
the six raw terms in one larger Gram matrix does not perform either task.

---

## 8. Frozen provenance

The following inputs were used exactly at these hashes:

```text
a3ed7be913319cced4763879f840ea62a37ff0041f971b5ef7f8361b8f8cb1e2  r796_fixed_reader_compiler_exhaustiveness_audit.md
d3d5ac46481f332bcd1f58e1acc6334d054b3f2f4d565871e5b84b5552749027  audit_r796_fixed_reader_compiler_exhaustiveness_hostile.md
a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061  r788_strict_cofinal_two_leaf_product_gate.md
b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119  r779_midpoint_mirror_tail_transfer_attack.md
bf4820cc13dbb081dc6d06495bf949d704d97d5fa0a1c9b8aa81dbaa3da25385  r775_same_order_origin_self_transpose_attack.md
04e16e675db8e7ce1dc5731edddeb50cb613d3d2bc2a1b9e810562475ecebe28  r774_reader_last_exhaustion_attack.md
5c6de954a9fbe9213a346071050508adb3b6d68dee2705ec8dc4afd2a50a0133  r756_psd_identification.md
e2cec21831f5ed1b10681a9be3a6eb84b09ba27ce53cb50dd29c0d2de8e82052  r751_physical_kernel_soft_no_go.md
```
