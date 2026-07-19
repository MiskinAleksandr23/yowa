# R-696: the soft positive face square, an honest finite program, and the nonlinear wall

## 0. Verdict

Fix `r>=3`, put

```text
O={0,...,2r-1},
P={{0,1},{2,3},...,{2r-2,2r-1}},                    (0.1)
```

and, for `r=5`, retain the edge-disjoint matching

```text
Q={{1,2},{3,4},{5,6},{7,8},{9,0}}.                 (0.2)
```

This branch attacks the soft finite implication left open in R-693.  It
does **not** prove the universal multiple-mixing implication, and it does
not construct a licensed positive completion with crossed value one.
It gives an exact finite formulation and closes the most obvious positive
countercompletion families.

There are six conclusions.

1. There is a canonical literal sign-coordinate probability program on
   which the crossed R-664 functional is well typed.  Its atoms are signs

   ```text
   z_(x,a,b),       x in O, (a,b) in [r]^2,          (0.3)
   ```

   its two face axes are row and column restriction in `[r]^2`, and the
   `P`- and `Q`-role cochannels are conditional expectations in the **same**
   atom law.  Positivity, proper-role product marginals, forward and
   adjoint face identities, and the commuting square are finite linear
   equations/inequalities in the atomic weights.  The crossed objective is

   ```text
   L(lambda)=r^(-2r) sum_(theta in H_P, eta in H_Q)
      E_lambda product_(x in O) z_(x,theta(x),eta(x)). (0.4)
   ```

   For `r=5`, the fixed suffix word `(P,Q)` already separates all ten
   occurrences, so the injective Schur selector is one on this slice.

2. The number `L=1` is **not** licensed by R-664 or extracted from a bad
   row.  R-664 only constructs an abstract one-cut contraction attaining
   that normalization; R-693 proves that tensor violates another physical
   cut.  In the finite program below, `L=1` is a proposed feasibility
   constraint, not a consequence of the registered history ledger.

3. Every affine linear-code/parity completion is much too sparse.  If a
   Haar law on a binary subgroup has product marginal after deleting any
   one `P`-role, its Fourier annihilator projects injectively to every
   `P`-role.  There are only `r^4` possible restrictions of a two-axis
   history character to one two-occurrence role.  Therefore

   ```text
   |L| <= r^4/r^(2r)=r^(4-2r).                      (0.5)
   ```

   At `r=5` this is `1/15625`; at `r=3` it is `1/9`.
   Affine signs and convex mixtures whose every component separately has
   the same fair proper-`P` role marginals do not improve the bound.
   The tempting independent even-parity constraint at every address cell
   is worse: its intersection with `H_P times H_Q` is empty, so `L=0`.

4. Literal face reduction has an exact support consequence, but it must
   not be applied after an unlicensed tensor realignment.  If a matching
   `R` is itself declared to be a role grouping with the complete
   forward/adjoint face package, every nonconstant contributing address
   letter must split every `R`-edge.  Adding this as a deliberately
   **stronger third-grouping hypothesis** changes the one-axis mask to

   ```text
   H_(M,R)={theta: theta splits M and R, and
                   theta is not balanced}.          (0.6)
   ```

   The exact nuclear ledger is strict for `r=3` and `r=4`, but not for
   `r=5`:

   ```text
   r=3:  max_R tau(P,R)tau(Q,R)/3^6  <0.396;
   r=4:  max_R tau(P,R)tau(Q,R)/4^8  <0.997976;
   r=5:  min_R tau(P,R)tau(Q,R)/5^10 >1.01098.       (0.7)
   ```

   Thus even the strengthened third-grouping contraction test leaves a
   crossed norm larger than one at the first physically relevant arity.
   It cannot prove the desired `r=5` soft gap.

5. Positivity and the displayed proper `R`-bit role marginals admit an exact
   relaxed soft value-one completion if address orthogonality and the
   simultaneous honest `P/Q` address laws are dropped.  A two-point parity
   quasigroup, mixed with product measure by the rational weight
   `729/1552`, has `L=1`, full support on its collapsed three-bit algebra,
   and no norm-preserved nonconstant phase.  It lives on one common
   collapsed two-axis atom algebra.  But all 81
   nominal target pair functions collapse to one character, whereas the
   R-502/R-664 compression requires them to be orthonormal.  This is a
   sharp relaxed counterstress, not a completion of (0.3)--(0.4).

6. The first unresolved finite assertion is now precise: determine the
   supremum of (0.4) over positive atomic laws satisfying both licensed
   role groupings, their full forward/adjoint face identities, the
   orthogonal address embeddings, every physical cut contraction, and the
   common square equations.  Linear codes, independent parity cells,
   single-cut polar tensors, and collapsed quasigroups do not decide that
   nonlinear program.  Even a solution of it would still leave R-693's
   earlier bad-row-to-one-response extraction gap.

---

## 1. The common finite atom algebra

### 1.1 Occurrences, addresses, and the reference marginal

Let

```text
A_2=[r]^2,
Sigma_2={+-1}^(O times A_2).                         (1.1)
```

An atom is written `z=(z_(x,w))`.  For an occurrence pair
`e={x,y}` define its role block

```text
X_e=(z_(x,w),z_(y,w):w in A_2).                     (1.2)
```

The reference marginal on a block is the fair product law on its
`2r^2` signs.  In particular, the pair characters

```text
q_(e;u,v)=z_(x,u)z_(y,v),       u,v in A_2,          (1.3)
```

are orthonormal.  This is the binary minimum needed to model the distinct
two-cell Hoeffding vectors in the R-502 compression.  Replacing (1.2) by
one common sign would preserve atom positivity but would destroy the
orthogonality on which the crossed matricization is based.

For a perfect matching `M` of `O`, a law `lambda_2` is `M`-proper-product
when every subfamily of at most `r-1` blocks `(X_e)_(e in M)` has the fair
product law.  This is a finite list of marginal equations.  Requiring it
for both `P` and `Q` makes the two chronological role groupings coexist in
one probability law; it does not identify an arbitrary third tensor cut
with another Markov role grouping.

### 1.2 The two literal face axes

There are two lower sign spaces

```text
Sigma_1^(1)={+-1}^(O times [r]),
Sigma_1^(2)={+-1}^(O times [r]),
Sigma_0={+-1}^O.                                    (1.4)
```

For `a,b in [r]`, define restriction maps on atoms by

```text
pi_a^(1)z=(z_(x,a,c):x in O,c in [r]),
pi_b^(2)z=(z_(x,c,b):x in O,c in [r]),              (1.5)
```

and restrict once more to the cell `(a,b)`.  The two restrictions commute
pointwise:

```text
pi_b^(2)pi_a^(1)z=(z_(x,a,b))_(x in O)
                 =pi_a^(1)pi_b^(2)z.                (1.6)
```

Let `J_a^(1),J_b^(2)` be pullback on finite `L2` spaces.  The honest
two-axis hierarchy consists of `lambda_2`, its face laws, and for every
licensed matching/target orientation the conditional-expectation
cochannels `C_2,C_1,C_0`, with

```text
C_2 J_a =J_a^(tensor(r-1)) C_1,
C_2^*J_a^(tensor(r-1))=J_a C_1^*,                   (1.7)
```

and the analogous equations in the other axis.  Since every space is
finite, (1.7) is an equality of explicit matrices.  In atomic weights it
can be written without division by testing both sides against indicator
functions and adjoining the already prescribed product marginals.

This is stronger than merely asking that every face marginal have the
right law.  A hidden mixture parameter may be invisible in every proper
role marginal yet be revealed by conditioning on the full remote block;
such a mixture can fail (1.7).

### 1.3 The crossed functional

For a matching `M`, put

```text
H_M={theta:O->[r]:
       theta(x)!=theta(y) for every {x,y} in M,
       (|theta^(-1){a}|)_(a<r)!=(2,...,2)}.          (1.8)
```

Each pair `(theta,eta) in H_P times H_Q` gives the Walsh character

```text
chi_(theta,eta)(z)
 =product_(x in O)z_(x,(theta(x),eta(x))).           (1.9)
```

Distinct pairs give distinct orthonormal characters under the reference
product law.  Define

```text
W=sum_(theta in H_P,eta in H_Q)chi_(theta,eta).      (1.10)
```

Then (0.4) is simply

```text
L(lambda_2)=r^(-2r) int W dlambda_2.                 (1.11)
```

For `r=5`,

```text
|H_P|=|H_Q|=20^5-65280=3134720.                     (1.12)
```

The fixed `P,Q` suffix labels have the ten distinct two-addresses listed
in R-664, so no additional injective indicator appears in (1.10).

Equations (1.1)--(1.11) are the promised finite probability/Markov
program.  It is enormous (`2^250` top atoms at `r=5`) but unambiguous.
An SDP written only in the entries of one crossed Hilbert compression is
not equivalent to it: many positive atom laws have the same compression,
and positivity is an order-unit condition on the entire algebra.

---

## 2. The normalization audit

Let `f={0,2}`.  R-664 takes the two crossed zero-one masks
`M_(P,f),M_(Q,f)` and defines

```text
L_f(K)=5^(-10)<K,M_(P,f) tensor M_(Q,f)>.            (2.1)
```

On the single `f`-cut contraction ball,

```text
||L_f||=(tau_x/3125)^2>1.                            (2.2)
```

Scaling the polar partial isometry therefore gives an abstract `K` with
`L_f(K)=1`.  R-693 proves that this `K` has norm greater than one in a
different required cut.  It is not the compression of a law satisfying
(1.7), and no registered bad-row argument selects it.

Consequently the statement

```text
there is a feasible lambda_2 with L(lambda_2)=1       (2.3)
```

is exactly the question, not an input.  In particular, the number one in
(2.1) is not equality in conditional-expectation contractivity and cannot
be fed into the multiplicative-domain theorem.

---

## 3. Linear parity completions are too sparse

The most natural positive attempt is a uniform law on a binary subgroup
or affine coset.  The following bound is independent of face identities.

### Proposition 3.1 (constant-weight history bound)

Let

```text
V=F_2^(O times A_2)                                  (3.1)
```

and let `lambda_D` be Haar measure on a subgroup (or a translate) whose
Fourier annihilator is `D<=V`.  Suppose every proper `P`-role marginal of
`lambda_D` is the fair product law.  Then

```text
|D intersection {history words in H_P times H_Q}|<=r^4. (3.2)
```

For an affine translate the nonzero coefficients acquire signs, and

```text
|L(lambda_D)|<=r^(4-2r).                             (3.3)
```

#### Proof

Fix one edge `e={x,y} in P`.  If two codewords in `D` have the same
restriction to the coordinates of `e`, their difference is a nonzero
annihilator word vanishing on that role.  Its character depends only on
the other `r-1` roles and has expectation one under `lambda_D`, contrary
to the fair proper-role marginal.  Thus

```text
D -> V|e                                                (3.4)
```

is injective.

A history word (1.9) restricts to `e` as exactly one selected address
cell at `x` and one at `y`.  There are

```text
|A_2|^2=r^4                                           (3.5)
```

such restrictions.  Injectivity proves (3.2).  Haar Fourier coefficients
are zero off `D` and have modulus one on `D`; division by `r^(2r)` proves
(3.3).  Translating the subgroup only changes their signs.  QED.

The same estimate survives convex mixtures of affine-code laws **provided
every component separately satisfies Proposition 3.1's fair proper-`P`
marginal hypothesis**, because `L` is linear.  No such statement is made
for an arbitrary mixture whose inadmissible component Fourier defects may
cancel only after averaging.

### 3.1 Why independent address parity gives zero

At every address `w in A_2`, put the ten signs `(z_(x,w))_(x in O)` under
the uniform even-parity law, independently over `w`.  Its annihilator is
generated by

```text
gamma_w=sum_(x in O)e_(x,w).                         (3.6)
```

Every annihilator word is a union of complete address columns.  A history
word (1.9) selects exactly one sign in each occurrence row.  It belongs to
this annihilator only if all occurrences select the same address `w`.
That would make both `theta` and `eta` constant, impossible for
`theta in H_P` and `eta in H_Q`.  Hence every coefficient in (1.10) is
zero.

This corrects a tempting but false heuristic: an even-parity law has
Fourier support on the empty and **full** subsets, not on every even
subset.

---

## 4. What an additional literal role grouping would buy

This section is a strengthening stress, not a claim about the R-664
realignment.

Fix a perfect matching `R` containing the tested edge `f={0,2}`.  Suppose
the atom law is also made into an `R`-proper-product Markov hierarchy with
the full forward and adjoint face package.  If an address letter `theta`
is monochromatic on one `R`-edge and nonconstant, rerooting at that role
and applying (1.7) gives zero, exactly as in R-494 Proposition 2.1.
Therefore a surviving letter lies in (0.6).

Group the occurrences by `R`, use `f` as target, and let
`M_(M,R,f)` be the zero-one matrix whose rows are the `r(r-1)` ordered
different-color assignments on `f`, whose columns are the corresponding
assignments on the other `R`-edges, and whose entries select (0.6).  Put

```text
tau(M,R)=||M_(M,R,f)||_1.                            (4.1)
```

The two-axis contraction bound is

```text
|L|<=tau(P,R)tau(Q,R)/r^(2r).                        (4.2)
```

For `r=3,4`, exact enumeration of every matching `R` containing `f`
gives the first two lines of (0.7).  The worst `r=4` spectrum in both
axes is

```text
96 (times 3), 160 (times 2), 376 (times 3),
688 (times 3), 4120 (times 1),                        (4.3)
```

and exact square-root intervals give

```text
[3sqrt(96)+2sqrt(160)+3sqrt(376)+3sqrt(688)+sqrt(4120)]^2
 <4^8.                                               (4.4)
```

The margin is small: the normalized value is
`0.9979755952...`.

At `r=5`, the isomorphism type of `(M,R;f)` is determined by the sorted
half-lengths of the alternating components of `M union R` and the
half-length of the component containing `f`.  There are seven types.  The
two smallest relevant nuclear norms have spectra

```text
type (2;(2,3)):
  4316 (x6), 6524 (x5), 16376 (x4), 64136 (x4),
  650396 (x1);

type (5;(5)):
  3511 (x6), 5863 (x5), 32434 (x4), 50926 (x4),
  629599 (x1).                                      (4.5)
```

Among all `105` choices of `R`, the smallest product pairs these two
types.  Exact rational lower enclosures for the square roots give

```text
tau_(2;(2,3)) tau_(5;(5)) >5^10.                    (4.6)
```

Its normalized value is `1.0109827365...`.  Thus even granting a third
role grouping which the original tensor realignment does not automatically
license leaves room above one at `r=5`.

The typing warning is essential.  A tensor cut is always a Hilbert
matricization.  It becomes a Markov role grouping only after one supplies
proper product marginals, positivity, and both identities (1.7) in that
grouping.  Applying R-494 face deletion merely because a realigned row has
equal endpoint labels silently assumes this missing structure.

---

## 5. An exact relaxed soft completion and why it is not licensed

The next construction shows that atom positivity, a common collapsed
square, and the displayed proper `R`-bit role marginals do not by
themselves impose a soft gap if the address functions are allowed to
alias.  It does not satisfy the honest simultaneous `P/Q` address Gram
laws of Section 1.

Take `r=3`,

```text
P={{0,1},{2,3},{4,5}},
Q={{1,2},{3,4},{5,0}},
R={{0,2},{1,4},{3,5}}.                               (5.1)
```

On each occurrence choose the nine fixed signs recorded in the checker.
For each history pair form its base sign and sum as in (1.10).  There are

```text
|H_P|=|H_Q|=168.                                     (5.2)
```

For the displayed base arrays, exact enumeration gives a `9 by 9` target
matrix `W_0` and target endpoint signs `a,b` with

```text
a^T W_0 b=1552>3^6=729.                              (5.3)
```

Now give each `R`-role one fair bit `g_i`.  Multiply one distinguished
occurrence array in that role by `g_i`, and impose the parity quasigroup

```text
g_0g_1g_2=1.                                         (5.4)
```

Every two role bits are independent and fair.  Every history character
contains one distinguished occurrence from each role, so its parity-bit
factor is one.  The normalized crossed value of this hard endpoint is
`1552/729`.

Mix (5.4) with the product law on the three bits using weight

```text
t=729/1552.                                          (5.5)
```

The resulting law has full support on the collapsed three-bit algebra,
retains every proper marginal of the displayed `R`-bit roles, and has
crossed value exactly one.  On centered functions of the role bit, the
cochannel norm is `t<1`, so there is no norm-preserved nonconstant phase.
Row and column face labels can all be carried on this same collapsed bit
algebra, so the literal restriction square commutes.  No simultaneous
honest `P/Q` proper-marginal or orthogonal-address claim is made.

But for every nominal address pair the role function is only `+g_i` or
`-g_i`.  Its Gram matrix has rank one, not 81.  In the licensed algebra
(1.2), the 81 target pair functions are distinct orthonormal vectors.
Thus (5.3)--(5.5) obtain the gain precisely by erasing address
orthogonality.  They neither realize the R-664 compression nor refute a
strict bound in the honest program.

This stress is useful because a coarse atom-level LP which names 81
functions but fails to impose their complete marginal Gram matrix will
incorrectly report a positive value-one solution.

---

## 6. The remaining nonlinear finite problem

The exact unresolved feasibility problem is:

```text
maximize L(lambda_2) over atomic weights lambda_2(z)>=0, sum_z lambda_2(z)=1,

subject to
  fair proper-role marginals in every licensed P/Q orientation;
  the full orthogonal address Gram laws from (1.2)--(1.3);
  all forward and adjoint row/column face equations (1.7);
  the common intersection equations (1.6);
  every physical pair-cut contraction;
  the fixed injective P,Q suffix slice.                             (6.1)
```

The objective and all marginal/face constraints are rational linear
functionals of the atomic weights.  Conditional-expectation contractions
are automatic once the corresponding positive common law and proper
marginals are present; if one works only with compressed moments, they
must instead be imposed as PSD Gram constraints.  The difficulty is not
writing (6.1) but reducing its `2^(2r^3)` atoms without losing the order
structure.

The usual candidate families now have exact statuses:

```text
single-cut scaled polar:        violates another cut (R-693);
linear/affine parity code:      at most r^(4-2r), by Proposition 3.1;
independent address parity:     L=0;
third-group face transversality: still norm >1 at r=5;
collapsed quasigroup/OA:        exact soft L=1, but Gram rank one;
finite Gibbs/IFT near product:  gives a local positive direction, but no
                                radius reaching L>1 is proved.       (6.2)
```

No implication in (6.2) decides whether the supremum in (6.1) is below,
equal to, or above one.  A successful positive endpoint would have to be
genuinely nonlinear: its Fourier support cannot be a subgroup, yet it
must preserve the full address Gram system and both role-group face
packages.

Finally, even a proof that the supremum in (6.1) is strictly below one
would be only the finite half of the R-693 frontier.  One would still need
to extract from an arbitrary signed separated bad row one fixed `P,Q`
slice and a persistent response governed by this finite program.  Nothing
here changes that same-sequence/provenance requirement.

---

## 7. Checker and status

The exact checker is

```text
verify_r696_soft_face_square.py.                     (7.1)
```

It verifies:

* the `P,Q` injective suffix addresses and the history counts;
* the affine-code numerical bound and the zero intersection of independent
  address parity;
* every `R`-strengthened nuclear product for `r=3,4`, using integer Gram
  matrices and exact rational square-root intervals;
* the seven `r=5` overlay spectra, enumeration of all `105` third
  matchings, and the strict lower bound (4.6);
* the exact `1552/729` relaxed OA stress and the rational mixing weight
  giving value one.

**R-696 status.**  Exact formulation and obstruction audit completed.
No licensed soft positive completion and no uniform `r=5` strict bound is
proved.  The first finite obstruction is the nonlinear positive
orthogonal-address optimization (6.1); the prior dynamical extraction gap
remains separate.
