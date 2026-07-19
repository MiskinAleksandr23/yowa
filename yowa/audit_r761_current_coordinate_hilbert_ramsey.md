# Independent hostile audit of R-761 current-coordinate Hilbert--Ramsey route

## 0. Verdict

**ACCEPT, with one harmless proof-budget clarification and one binding scope
clarification.**

The frozen R-761 note correctly separates the proved stagewise maximum
principle from the still-open entrance `G_legal-current`.  Proposition 3.2 is
valid under its stated common-arm factorization and block-rich coupled
selection hypothesis.  Its response constant

```text
||v_d||^2-2R epsilon-delta_d
```

is correct.  The level-symmetry obstruction at scales `100,101` and the
rank-one Hilbert--Schmidt stress are also exact.

The harmless clarification concerns the induction in Proposition 3.2.  At
each of the `d` recursive coordinate choices one should request norm error
at most `epsilon/d` (or use any summable budget with total below `epsilon`).
The triangle inequality then gives (3.5).  The frozen proof suppresses this
standard reparameterization, but the proposition and its constant do not
change.

The binding scope clarification is that the coupled selection property in
Proposition 3.2 is a substantive extra premise.  It must be cofinal in both
component indices after every already chosen legal prefix and must respect
the currently frozen dominance/determining threshold.  It does not follow
from finite dimensionality, weak compactness, or separate level symmetry.
With that reading, no material defect was found and no patch to the frozen
primary is required.

The verified ledger is

```text
common-arm factorization + nonzero vector iterated limit
+ two-coordinate-cofinal legal coupled selection
 -> positive actual legal current row;                         PROVED
                                                        Proposition 3.2

actual R-749 marked scalar
 -> that common-arm factorization and selection package;       OPEN G_feat

grouped positivity + PSD + weak compactness + individual rank
+ separate level symmetry
 -> positive legal current row;                                FALSE as a
                                                        purely soft arrow

positive current law supported on actual legal rows
 -> stagewise DER_row;                                         PROVED

DER_row -> all-common-edge coefficient;                        PROVED R-753

all-common edge -> normalized protected address;               OPEN G_split
```

No multiple-mixing theorem and no graph counterexample is obtained.

---

## 1. Proposition 3.2: quantifiers and coupled selection

Fix the depth `d`.  Write the ordered iterated limit recursively.  Once the
first `j-1` left coordinates have been chosen, norm convergence supplies a
tail threshold for `a_j` such that the remaining iterated limit changes by
less than `eta`.  The same statement, independently, supplies a threshold
for `b_j`.  Taking `eta<epsilon/d` makes the accumulated error strictly less
than `epsilon` on each arm.

At stage `j` there are therefore four finite requirements:

1. the next left coordinate lies beyond its feature threshold;
2. the next right coordinate lies beyond its feature threshold;
3. the new coupled entry lies beyond the R-730 dominance threshold of the
   selected prefix; and
4. it lies beyond the frozen finite determining-test threshold.

The proposition explicitly assumes that one actual coupled pair
`(a_j,b_j)` may be placed after all four.  This is exactly the quantifier
needed for simultaneous induction.  The separable typing is equally
essential: inserting `b_j` cannot change `phi_d(a_1,...,a_d)`, and inserting
`a_j` cannot change the right-arm feature.  Thus there is no hidden
rectangular independence claim about the physical compiler; it is part of
the additional `G_feat` package.

The phrase “block-rich” must not be weakened to cofinality of just one
component or to the existence of unrelated left and right choices.  Either
weakening would invalidate the maximum-of-thresholds step.  The frozen
statement includes the correct two-component version.

For use along cofinal depths, the fixed common Hilbert space and uniform
bounds `R,c` (or one uniformly norm-precompact common package) are also
needed.  Proposition 3.2 states that requirement and does not derive it from
the moving finite rank of the physical conditional expectations.

---

## 2. Constant audit

Put `x=phi_d(a)`, `y=phi_d(b)`, and `v=v_d`.  From (3.5), `||x||,||y||<=R`
and `||v||<=R`,

```text
|<x,y>-<v,v>|
 <=|<x-v,y>|+|<v,y-v>|
 <=R||x-v||+R||y-v||
 <2R epsilon.                                      (2.1)
```

Taking real parts and using `|E_d|<=delta_d` gives

```text
Re F_d(a;b)>=||v_d||^2-2R epsilon-delta_d
            >=c^2-2R epsilon-delta_d.              (2.2)
```

There is no missing factor of two or square root.  Norm boundedness passes
to the iterated limit, so `||v_d||<=R` is legitimate.  Choosing, for
example, `epsilon<c^2/(8R)` and eventually `delta_d<c^2/4` would leave a
uniform positive lower bound.  This last choice is conditional on the
uniform package; it is not asserted for the actual marked scalar.

---

## 3. Level-symmetry arithmetic

For `p(n)=(0,n,2n)`, the distinct oriented digit-gap classes are

```text
-2n,-n,0,n,2n.
```

Their minimum separation is `n` and their total spread is `4n`.  If scale
`100` is first, the second minimum separation is `101`, while the old
spread is `400`.  If scale `101` is first, the corresponding comparison is
`100` versus `404`.  Neither strict dominance inequality holds.

Whole-depth commutativity permits permuting an already positive multiset
without changing the current scalar, but the two calculations show that
this particular multiset has no legal order.  The frozen note therefore
uses level symmetry at exactly its valid strength.

---

## 4. Rank-one Hilbert--Schmidt stress

Let `P_x=|e_[x]><e_[x]|` for unordered `d`-sets `[x]`.  Then

```text
h_d(x,y)=Tr(P_xP_y)=1_([x]=[y]).                  (4.1)
```

The following claims all check independently.

- `(P_x)` is an orthonormal family in Hilbert--Schmidt space, so (4.1) is a
  positive-semidefinite Gram kernel and every projector has rank one.
- Independent permutations within `x` and within `y` preserve the unordered
  sets, hence give exact separate level symmetry.
- On `J` distinct sets the synchronized average is `1`, while the full
  rectangular average is `1/J` and every off-diagonal Ramsey value is zero.
- A sequence of distinct coordinate projectors converges weakly to zero in
  Hilbert--Schmidt space, so both ordered iterated limits are zero.
- For distinct sets,
  `||P_x-P_y||_HS^2=Tr(P_x)+Tr(P_y)=2`; individual rank one supplies no norm
  precompactness.

This stress is deliberately not identified with the actual R-749/R-730
endpoint.  It refutes only the proposed soft implication.  The actual
origin could contain additional structure excluding the moving orthogonal
defect; proving that remains the open task.

---

## 5. Actual `G_feat` firewall and final status

A common finite-dimensional factorization of the form (3.3) is much
stronger than saying that every separately chosen moving conditional
expectation has finite rank.  Equality of numerical atom labels on two
arms does not place their physical feature vectors in one common range, and
a uniform individual-rank bound does not make the union of moving ranges
norm compact.

R-751/R-747 rules out only an exact finite-rank **invariant** common-label
probability compiler carrying positive Rajchman-flat response.  It does not
rule out a moving marked scalar, an approximate diffuse/noncompact feature
description, or an origin-specific legal recurrence theorem.  Conversely,
the present R-761 note does not manufacture any of those alternatives.

Accordingly the decisive surviving statement is still
`G_legal-current`: positive current response must be placed on one actual
same-`T`, R-730-legal row at cofinally many growing stages.  Proposition 3.2
would prove it from a genuine `G_feat` package; the rank-one stress explains
why the currently registered soft hypotheses do not supply that package.
After `G_legal-current`, stagewise `DER_row` and the R-753 all-common-edge
reduction follow, while `G_split` remains open.

