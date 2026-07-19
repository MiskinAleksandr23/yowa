# Hostile audit of R-821: the original functional is common, releases are bucketed

## 0. Audit verdict

**PASS; no mathematical correction is required.**

The frozen primary bundle passes its checker and manifest:

```text
r821_original_vs_release_chronology_transport_audit.md
  d6d151a00c20eeb3615e2003343eec045ef552304fd53134ea2dd80dd322f317

verify_r821_original_vs_release_chronology_transport_audit.py
  adcd8346e870a30126ab4af0be4cde717b1ceed3e495af44af0b3acd09b717c6

original_vs_release_chronology_r821.sha256
  manifest check: PASS
```

The main provenance claim is supported by the frozen R-767 source.  In the
finite product telescope, the equality/collision partition, response arm,
conjugation flags, atom weight and Moebius/polarization coefficient are
unchanged across all one-insertion summands.  After the other occurrence
colors are included in the displayed vertex, integration against the
remaining frozen outer data is one common linear functional `Phi_d`.
Therefore the two local sorting paths have zero original transport defect
at each finite row:

```text
Phi_d(v_1+v_2-v_3-v_4)=0,
D_transport^original=0.                              (0.1)
```

This says only that the two original path values agree.  The exact
original-versus-release ledger is

```text
A_d
 =Psi_(3,d)(v_3)+Psi_(4,d)(v_4)
  +(Phi_d-Psi_(3,d))(v_3)
  +(Phi_d-Psi_(4,d))(v_4).                          (0.2)
```

The signs are correct.  Releasing an omitted vertex under a favorable new
chronology creates precisely the last two transport terms; no estimate for
them follows from the raw identity.

The square-face calculation also passes:

```text
v_3-v_2=-Delta_0Delta_1,
v_4-v_1=+Delta_0Delta_1.                            (0.3)
```

For `Delta_0=-D`, `Delta_1=D`, these are `+D^2` and `-D^2`.  They cancel
under the common functional.  A vertex-dependent reader, chart, tail or
weight separates them.  The square is a recolored multiplier, not a
deleted incidence edge, so no proper-face release follows.

The ten-sector audit agrees exactly with the R-796 priority table.  For
each of the two orientations `00/P` and `11/Q` there is one pre-reader,
matching-row, protected/chart-changing, post-reader and locked bucket.
Only the two **same-term, same-chart post-reader** buckets reduce exactly
to

```text
L_post-L_pre=G_post-reader-raw-WAP.                 (0.4)
```

Matching-row terms have no external coordinate to move across the reader;
protected terms change the marked function/chart; locked terms have no
free coordinate.  None is the same WAP problem.  A post-reader move which
also transposes the active chart splits into a WAP defect plus a protected
transport defect.

The audit therefore accepts the bucketed conditional gate and rejects any
global WAP reading.  It certifies no post-reader WAP theorem, matching-row
`rho` release, protected chart transport, locked critical release,
matching-row closure, universal multiple-mixing theorem, or graph-origin
counterexample.

---

## 1. The R-767 finite-row functional really is common

For one fixed R-767 monomial/cycle datum, order the side occurrences and
write their natural and transported colors as `g_j,h_j`.  In the
commutative source algebra,

```text
product_j g_j-product_j h_j
 =sum_t (product_(j<t)g_j)(g_t-h_t)
          (product_(j>t)h_j).                      (1.1)
```

Frozen R-767 Section 2 states, immediately after this identity, that every
other occurrence carries its natural or transported frozen mark and that
the following data are unchanged through the finite sum:

```text
equality/collision partition,
response arm,
conjugation flags,
atom weight,
canonical Moebius/polarization coefficient.         (1.2)
```

Thus no insertion-dependent response coefficient is silently introduced.
Fix all occurrence colors outside a local two-slot square.  Put those outer
colors which change between telescope summands inside the local vertex
itself, and let `Phi_d` be the finite integration/response functional
formed from the common data (1.2) and the remaining common outer factors.
Then `Phi_d` is linear and is the same on all four local vertices.

For the two slots,

```text
n_0n_1-t_0t_1
 =(n_0-t_0)t_1+n_0(n_1-t_1)
 =t_0(n_1-t_1)+(n_0-t_0)n_1.                      (1.3)
```

Applying the common `Phi_d` gives (0.1).  Fixed complex outer coefficients
and finite summation preserve it by linearity.

This conclusion is intentionally pre-disintegration.  If one later reads
one vertex through a P matching row and another through a Q matching row,
changes an active offset, or changes its chart/tail, one has introduced a
new representation or release map.  Those later maps do not retroactively
make the raw finite source functionals different.

R-783's warning is respected: path B is a second decomposition of the same
endpoint, not an independently present response with a cancelling sign.
The equality of paths creates no smallness.

---

## 2. Exact original-versus-release ledger

Set

```text
Delta_0=n_0-t_0,               Delta_1=n_1-t_1,

v_1=Delta_0t_1,                v_2=n_0Delta_1,
v_3=t_0Delta_1,                v_4=Delta_0n_1.     (2.1)
```

Define

```text
A_d=Phi_d(v_1)+Phi_d(v_2),
B_d=Phi_d(v_3)+Phi_d(v_4).                          (2.2)
```

The common-functional identity says `A_d=B_d`.  For any typed linear
release maps `Psi_3,Psi_4`, add and subtract their two values:

```text
A_d
 =Psi_3(v_3)+Psi_4(v_4)
  +(Phi_d-Psi_3)(v_3)+(Phi_d-Psi_4)(v_4).          (2.3)
```

This is exactly primary equation (0.5).  There is no missing minus sign:
both vertices form path B with positive path signs.  In the signed R-820
full loop they appear with minus signs only because the loop is
`path A - path B`.

Two endpoint choices expose the no-free-lunch statement.

1. With `Psi_3=Psi_4=Phi_d`, transport is zero and the proposed release
   value is `B_d=A_d`, potentially nonzero.
2. If `Psi_i(v_i)=0`, the release value is zero and the transport error is
   `Phi_d(v_3)+Phi_d(v_4)=A_d`.

For `(v_1,v_2,v_3,v_4)=(10,-6,-2,6)`, both original paths equal `4`;
annihilating the path-B evaluations leaves chronology error `4` exactly.

If a release map initially lives in a different chart or Hilbert space,
typing it on the common vertex space is an additional embedding/transport
operation.  Equation (2.3) does not license that operation; it only records
its cost after common typing exists.

---

## 3. Square-face signs and incidence scope

Direct subtraction gives

```text
v_3-v_2
 =(t_0-n_0)Delta_1
 =-Delta_0Delta_1,                                 (3.1)

v_4-v_1
 =Delta_0(n_1-t_1)
 =+Delta_0Delta_1.                                 (3.2)
```

Their sum is zero under one common evaluation.  At the midpoint,

```text
Delta_0=-D,             Delta_1=D,                 (3.3)
```

so

```text
v_3-v_2=+D^2,
v_4-v_1=-D^2.                                      (3.4)
```

The signs in the primary are correct.  With

```text
n_0=H_Q,       t_0=H_Q+D,
t_1=H_P,       n_1=H_P+D,                          (3.5)
```

the path formulas become

```text
path A=-DH_P+H_QD,
path B=(H_Q+D)D-D(H_P+D).                          (3.6)
```

The two `D^2` terms cancel in the commutative source algebra.

They are not incidence deletions.  R-767's singleton audit treats
occurrences as edges of the P--Q incidence graph; recoloring one side edge
leaves its two incident roles present.  Replacing its color by `D^2`
therefore leaves the active occurrence edge and all surrounding reader
tails.  It does not create an R-507 proper singleton face.

The R-814 Bernoulli stress reaches `D^2=1` while its selected response is
still `2` after the P/Q arm evaluations are separated.  A constant square
is therefore not a formal release either.

---

## 4. Exhaustive ten-bucket reproduction

R-796 assigns a term to the first applicable row of the priority

```text
pre-reader > matching-row > protected > post-reader > locked. (4.1)
```

Applying this to both legitimate insertion/reader orientations yields the
following ten disjoint raw sectors:

| orientation | bucket | exact route/status |
|---|---|---|
| `00/P` | pre-reader | R-773/R-774 termwise zero when chart-stable |
| `11/Q` | pre-reader | R-773/R-774 termwise zero when chart-stable |
| `00/P` | matching-row | R-816/R-820 common-reader/covariance/path boundary |
| `11/Q` | matching-row | R-816/R-820 common-reader/covariance/path boundary |
| `00/P` | protected | mark/arm/root-reader/offset/chart transport |
| `11/Q` | protected | mark/arm/root-reader/offset/chart transport |
| `00/P` | post-reader | same-chart `G_post-reader-raw-WAP` only |
| `11/Q` | post-reader | same-chart `G_post-reader-raw-WAP` only |
| `00/P` | locked | R-772 licensed null/root-lock/critical handoff |
| `11/Q` | locked | R-772 licensed null/root-lock/critical handoff |

The priority is essential.  Coordinate types may coexist, but one
chart-stable pre-reader coordinate already kills the raw term.  If an
omitted vertex changes the insertion, mark, arm, phase or chart, it must be
retyped; it cannot inherit the favorable pre-reader label of a different
vertex.

There are no additional `01/10` insertion-reader buckets.  Frozen R-796
records one mirror-reader orbit `{00/P,11/Q}`; `10/01` may appear as tail
occurrences but do not supply new one-`D` insertions.

The locked label is only the no-free address condition.  It does not put
the entire raw bucket directly into the critical atomic child.  The exact
R-772 route first branches through Cartesian/null, root-lock/many-root, or
the protected critical trichotomy; heavy/thin/complement arguments are
licensed only on their displayed descendant.

---

## 5. Why exactly two buckets reduce to WAP

For one fixed same-chart post-reader marked term, write its raw table as
`F_q(m,t)`, with matching reader row `m` and later free coordinate `t`.
The physical and reader-last ordered values are

```text
L_post=lim_m lim_t F_q(m,t),
L_pre =lim_t lim_m F_q(m,t).                       (5.1)
```

Under the R-773 reader-last hypotheses, `L_pre=0`.  Moving the same omitted
vertex from physical to reader-last chronology therefore creates exactly

```text
L_post-L_pre.                                      (5.2)
```

This is the existing `G_post-reader-raw-WAP` gate.  Nothing else remains
provided all of the following are unchanged:

```text
q and marked occurrence,
insertion and side offset,
root reader,
response arm and normalized tail chart.             (5.3)
```

The cutoff table

```text
F(m,t)=1_(m<t)                                     (5.4)
```

has `L_post=1`, `L_pre=0`, so existence of both iterated limits does not
prove WAP equality.

There are exactly two post-reader buckets because there are exactly two
orientations.  No other priority class has the comparison (5.1).

### 5.1 Matching-row nonreduction

The only free coordinate is the matching row itself.  There is no external
`t` which can be selected before `m`; choosing a matching row after a branch
test generated by that same row is circular.  Its boundary remains the
R-816/R-820 reader/covariance/path gate, not (5.2).

### 5.2 Protected nonreduction

An active transpose or protected move changes the marked function, side
offset, reader or chart.  Its finite covariance is

```text
Lambda_O(q)=Lambda_(pi O)(pi q),                   (5.5)
```

not equality of `Lambda_post(q)` and `Lambda_pre(q)` for fixed `q`.  To
compare a transported post-reader endpoint with the original endpoint, one
must telescope

```text
Lambda_post(q)-Lambda_pre(pi q)
 =[Lambda_post(q)-Lambda_pre(q)]
  +[Lambda_pre(q)-Lambda_pre(pi q)].               (5.6)
```

The first bracket is WAP; the second is protected chart/mark transport.
Calling their sum WAP deletes a real term.

### 5.3 Locked nonreduction

A locked address has no root-neutral remote-active free coordinate, hence
no two-variable table (5.1).  Only descendants already proved null through
the R-772 handoff may serve as small release values.  The protected thin
terminal branch remains a coupled P/Q mirror-tail problem and is disjoint
from the late-free support.

---

## 6. Conditional gate and quantifier scope

The primary bucketed gate is a valid sufficient statement.  It requires
one to retain the common raw functional through the entire square, then for
each omitted vertex either:

1. keep the original chronology and supply an exact catalogue-wide
   cancellation; or
2. move to a typed release, prove the release value small by its actual
   bucket endpoint, and pay `Phi_d-Psi_(i,d)` by the corresponding
   bucket-specific transport theorem.

The required endpoints remain:

```text
same-chart post-reader:        G_post-reader-raw-WAP,
matching row:                  R-816/R-820 rho/path completion,
protected mark/chart:          response-preserving chart transport,
locked descendant:             R-772 licensed handoff.         (6.1)
```

All estimates must be uniform over the later tails in the original target
order.  R-767C's common boundary-null grid gives common finite typing for a
prescribed list of marks and orders; it does not identify their ordered
limits.

The original equality (0.1) supplies no one of the four open endpoint
estimates.  It only proves that transport is introduced by the proposed
release rather than being present in the raw source telescope.

---

## 7. Hostile conclusion

```text
primary manifest and checker;                                  PASS

R-767 common finite response functional;                       PASS

original four-vertex transport defect;                         ZERO EXACTLY

common original path value
 -> either path small;                                         FALSE

original-versus-release identity and signs;                    PASS

square faces +D^2 and -D^2 at midpoint;                        PASS

D^2 recoloring
 -> proper occurrence-face release;                            FALSE

ten R-796 oriented priority buckets;                           EXHAUSTIVE

two same-chart post-reader buckets
 -> exact old WAP gate;                                        PASS

matching/protected/locked buckets
 -> same WAP gate;                                             FALSE

global ten-bucket WAP reduction;                               FALSE

G_bucketed-four-vertex-release
 -> selected response small;                                  PASS CONDITIONALLY

all bucket-specific analytic releases;                         OPEN

matching-row compiler / universal theorem;                     OPEN

graph-origin counterexample;                                   NONE.
```

R-821 is accepted as an exact provenance and classification result.  It
does not shrink the open estimates, but it prevents the original common
functional from being confused with the favorable release chronologies
which still have to be justified.

