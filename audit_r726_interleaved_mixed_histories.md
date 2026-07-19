# Independent hostile audit of R-726

Frozen primary artifacts:

```text
interleaved_mixed_histories_r726.md
SHA-256 7dd7d521ae6877320b4347d91d97c42e11f259c7fab74b2b39bd4dafc87b1bcf

verify_r726_interleaved_mixed_histories.py
SHA-256 277d993b9b4b3b8592041ef7219c385f4c470e1eff6b6b7873318ba0d605d969

interleaved_mixed_histories_r726.sha256
SHA-256 a07ae813c6ea584a9d85484277d5d624827828fc92aeec9436da5792cb74f1b9
```

The frozen manifest and primary checker passed before this audit was
written.

## Verdict: ACCEPT, with one local PSD-domain qualification

R-726 correctly identifies the first two missing histories of the grouped
R-725 tower.  At physical depth two the literal amplified row contains
all four replica words `00,01,10,11`, whereas the grouped square contains
only `00,11`.

At finite indices, commutativity of the two time summands gives

```text
Theta_01(M,N)=transpose_* Theta_10(N,M).             (0.1)
```

Taking `N` first and then `M` therefore identifies the `01` limit only
with the transposed **reverse-order** `10` limit.  It gives no identity
with the physical same-order `10` limit.  The independent checker includes
the scalar triangular-array stress

```text
x_(M,N)=1_{N>=M},        y_(M,N)=x_(N,M),            (0.2)
```

for which the two same-order iterated limits are one and zero, while the
finite transpose identity and the opposite-order identity hold exactly.
This is only a limit-logic stress, not a dynamical example.

The R-724 application is also typed correctly.  For an anchor with replica
bits `(0,1)`, the deleted cross has history multiplicities

```text
00:s,       01:2(s-1),       10:0,       11:s.       (0.3)
```

The transposed anchor replaces `01` by `10`.  These are composite
characters supported on proper pieces of three history blocks.  Gram
symmetry equates the two scalar composite coefficients; it supplies no
Walsh coefficient of either complete block `B_01` or `B_10`, and hence no
grouped/interleaved parity identity.

The exact `4 by 4` finite stress is valid.  For the two rational probes

```text
beta=1/100,       a=1/5,       theta=+-1/4,          (0.4)
```

its Walsh density is strictly positive at all `2^16` sign grids.  Every
line marginal has only its top coefficient `beta`; every deleted cross
has only its top coefficient `beta^2`; the standard open `3 by 3` corner
is fair; and all sixteen R-724 scalar crossings equal `beta^2`.  The two
extra supports meet all four rows and all four columns, so they disappear
from each of those marginals.  Their coefficients independently set

```text
E[chi_(B_00)chi_(B_11)]=a,
E[chi_(B_01)chi_(B_10)]=theta.                       (0.5)
```

The displayed Gram matrix, its invariant splitting, its flat energy, and
its determinant calculation are exact.

There is one narrow qualification to the wording “the PSD boundary” in
R-726 (3.8).  For `a>-1` the determinant gives the active lower bound

```text
theta_min=4b^2/(1+a)-1,       b=beta^2,              (0.6)
```

but full PSD also requires

```text
a<=1,       theta<=1,       theta_min<=1             (0.7)
```

for a nonempty feasible interval.  The lower endpoint automatically has
`theta_min>=-1`.  Under (0.7), the PSD-only minimum in R-726 (3.9) is
correct.  The strictly positive small-parameter regime and both exact
probes (0.4) lie well inside this domain, so this qualification does not
alter the stress or the report's main conclusion.

No substantive falsification was found.  The construction is a finite
static implication stress.  It does not realize the four blocks as powers
of one transformation, justify an exchange of moving limits, or solve the
multiple-mixing problem.  Those restrictions are stated in the frozen
primary.

---

## 1. Literal histories and the order of limits

After one R-510 lift, a role is `(epsilon,i)`, and a depth-two address is

```text
p_i(a_M if epsilon=0 else b_M)
+p_j(a_N if delta=0 else b_N).                       (1.1)
```

An ordinary separated diagonal may make all `(2s)^2` sums distinct.  The
four replica blocks are then disjoint and each contains exactly `s^2`
addresses.  Swapping the two axes sends

```text
(0,i;1,j;M,N)  ->  (1,j;0,i;N,M),                   (1.2)
```

without changing the integer sum.  This proves the finite identity (0.1).

Write `I_N` for the inner limit and `O_M` for the outer limit.  Applying
them to (0.1) gives

```text
O_M I_N Theta_01(M,N)
 =transpose_* O_M I_N Theta_10(N,M)
 =transpose_* I_N O_M Theta_10(M,N).                 (1.3)
```

The last expression is the reverse nesting.  Replacing it by
`O_M I_N Theta_10(M,N)` is precisely the unlicensed exchange.  The
triangular array (0.2) shows that finite symmetry alone cannot perform
that exchange.

Signed or unordered old times do not affect this ledger.  They matter
only through equality of integer sums and the ability to choose absolute
gaps on the ordinary diagonal.

## 2. The R-724 cross is not an isolated history block

Let `alpha=(0,i)` and `gamma=(1,j)`.  The deleted row/column cross is

```text
{(zeta,k),gamma : (zeta,k)!=alpha}
 union
{alpha,(eta,l) : (eta,l)!=gamma}.                   (2.1)
```

The two sets are disjoint because the intersection cell has been deleted.
In the first set there are `s-1` words of type `01` and `s` of type `11`.
In the second there are `s` words of type `00` and `s-1` of type `01`.
This proves (0.3).  Swapping the anchor roles proves the transposed count.

In particular, even for the first physical case `s=2`, the cross contains
only two of the four cells in each participating `2 by 2` block.  Its
Walsh character is neither `chi_(B_01)` nor a product which permits that
complete-block character to be divided out inside an expectation.  R-724
therefore gives exactly the claimed composite Gram symmetry and nothing
stronger.

## 3. Independent Fourier audit of the finite stress

Represent a Walsh character by its `16`-bit cell support.  The coefficient
dictionary in R-726 contains:

```text
* every nonempty proper union of rows, coefficient beta^k;
* every nonempty proper union of columns, coefficient beta^k;
* every deleted row/column cross, coefficient beta^2;
* E=B_00 xor B_11, coefficient a;
* D=B_01 xor B_10, coefficient theta.                (3.1)
```

All these nonzero masks are distinct.  Fourier marginalization retains a
coefficient exactly when its mask is contained in the retained cell set.
Exhausting all masks in (3.1) gives:

```text
line S:          {empty, S};
deleted cross S: {empty, S};
open 3x3 S:      {empty}.                            (3.2)
```

Neither `E` nor `D` is contained in a proper union of rows or a proper
union of columns.  Thus changing `a` and `theta` leaves every local datum
listed in R-726 (0.6) unchanged.

The triangle estimate for the density is

```text
2[(1+|beta|)^4-1-|beta|^4]+16 beta^2+|a|+|theta|.   (3.3)
```

It is less than one at both probes (0.4), proving full support before any
enumeration.  The audit checker additionally evaluates the exact density
at all `65536` grid states and verifies a positive minimum independently.

The block characters have correlation matrix

```text
K=[[1,b,b,a],
   [b,1,theta,b],
   [b,theta,1,b],
   [a,b,b,1]].                                       (3.4)
```

The antisymmetric vectors on the pairs `(00,11)` and `(01,10)` have
eigenvalues `1-a` and `1-theta`.  On the pairwise-constant subspace, `K`
is represented by

```text
[[1+a,2b],[2b,1+theta]].                             (3.5)
```

Hence, for `a>-1`, full PSD is equivalent to the conditions in
(0.6)--(0.7), with `theta` chosen in `[theta_min,1]`.  At the lower
endpoint the flat energy is exactly

```text
(1+a)/2+2b+2b^2/(1+a).                              (3.6)
```

This supplies the missing admissibility qualifier and confirms every
numerical use in the primary.

## 4. Scope

The accepted implication boundary is

```text
finite sum commutativity
 -> 01 equals transposed 10 with the opposite nesting only;

one ordered R-724 law
 -> symmetry of complete deleted-cross Gram coefficients only;

finite scalar positivity and M=beta^2 J
 -/-> an identity between complete grouped and mixed blocks.    (4.1)
```

R-726 does not claim that the finite Walsh law has one-`T` graph
provenance.  Consequently the free parameters in the stress refute only a
deduction from the displayed finite scalar/PSD data; they do not refute a
future theorem using additional physical chronology.  This is exactly the
scope stated in the frozen report.

Status: ACCEPT with the local feasibility qualification (0.7).  No change
to the central R-726 conclusion is required.
