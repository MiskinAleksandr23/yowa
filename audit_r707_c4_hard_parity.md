# Independent hostile audit of R-707

Frozen primary artifacts:

```text
c4_lower_arity_r707.md
SHA-256 61a885ece88efa079893716af5039519e92ac6c875910fa54641cd9f1c4fabed

verify_r707_c4_lower_arity.py
SHA-256 e96c9a52ef8180973f1d61378038e7f5e8c3b10fffb179a7d04330daed7e11e9
```

## Verdict: ACCEPT in the literal physical scope

The R-707 obstruction is correct.  If signs `K_0,...,K_(r-1)` have product
one and every proper `K`-family is independent, their means cannot include
a strictly intermediate nonzero value.  The physical C4 commutator has
exact mean `1/16`, while the four pulled face relations force the hard
product.  This gives the exact contradiction for every `r>=5`, without any
condition on the remote supports.  The quantitative ledger is also correct:

```text
||product_i K_i-1||_2 >= 1/64,
||product_i Q_i-sigma||_2 >= 1/256.
```

I found no mandatory mathematical edit to the frozen primary.  There is one
mandatory **downstream scope reading**: choosing a different C4 role as the
target is only a relabelling of slabs inside an already literal physical
oldest-role hard relation.  R-707 does not produce that relation from an
occurrence rematricization, does not exchange a chronological axis with the
oldest role axis, and does not expose a physical C4 from the R-701 soft
scalar value.  Any registry or R-709 use must preserve that firewall.

The theorem supersedes R-706 at its exact hard-line endpoint: remote overlap
is harmless, and the threshold drops from `r>=7` to `r>=5`.  It remains a
conditional terminal theorem, not a proof of the missing exposure bridge or
of the cases `r=3,4`.

---

## 1. Exact proper-product hard-sign dichotomy

Let

```text
m_i=E Z_i,             product_i Z_i=1 a.s.
```

For every `i`, pointwise multiplication by `Z_i` gives

```text
Z_i=product_(j!=i) Z_j.                                  (1.1)
```

The complement of one role is a proper family.  Its law is the product of
its one-variable marginals, so taking expectations in (1.1) is licensed and
gives

```text
m_i=product_(j!=i)m_j.                                   (1.2)
```

This step genuinely uses `(r-1)`-wise proper-product independence; mere
pairwise independence would not suffice when `r>3`.

If `m_k=0` and some `m_i!=0`, then the right side of the `i`-equation in
(1.2) contains `m_k`, a contradiction.  Thus either all means vanish or no
mean vanishes.  In the latter case put `P=product_i m_i`.  Multiplying the
`i`-equation by `m_i` yields

```text
m_i^2=P                                                    (1.3)
```

for every `i`.  Hence `P>0` and all moduli equal a number `t>0`.  Taking
moduli in (1.3) and in the definition of `P` gives

```text
t^2=t^r.
```

For `r>=3`, `t=1`.  A sign with mean of modulus one is deterministic, so
the two alternatives in R-707 Lemma 1.1 are exhaustive and disjoint.  No
unmentioned symmetry or identical-marginal assumption is used.

The independent checker exhausts every denominator-eight hard-parity law
at `r=3,4` whose `(r-1)`-marginals are product.  It finds exactly the uniform
parity law plus the deterministic atoms: respectively five and nine laws.
Every one obeys the dichotomy.  It also stresses (1.2) on an exact rational
grid without importing the primary checker.

---

## 2. Quantitative constants and signs

Write `W=product_i Z_i` and

```text
delta=||W-1||_2.
```

For each role,

```text
|m_i-product_(j!=i)m_j|
 =|E[Z_i(1-W)]|
 <=delta.                                                (2.1)
```

The equality uses proper-product factorization only for the expectation of
the complement product; the inequality is Cauchy--Schwarz and `|Z_i|=1`.

Set `c=m_0=1/16` and `R=product_(i>0)m_i`.  If `delta<c/4`, the `i=0`
instance of (2.1) gives

```text
|R|>3c/4.                                                (2.2)
```

Thus every remote mean is nonzero.  For `i>0`, the complementary product is
`cR/m_i`; multiplying (2.1) by `|m_i|` gives, with no assumption on the
sign of `m_i` or `R`,

```text
|m_i^2-cR|<=delta |m_i|<=delta.
```

Since `|R|<=1`,

```text
|m_i|^2<c+delta<5c/4.                                   (2.3)
```

At `r>=5` there are at least four remote factors, hence

```text
|R|<(5c/4)^((r-1)/2)<=(5c/4)^2
    =25/4096
    <3/64=3c/4,                                         (2.4)
```

contradicting (2.2).  Therefore `delta>=c/4=1/64`.  All
inequality directions, strict endpoints, and powers are correct.  The
bound is conservative but uniform in depth, addresses, and remote laws.

---

## 3. Target C4 mean in the correct marginal

For a frustrated signed cycle

```text
Q(x)=1/2 sum_(j=0)^3 epsilon_j x_(s_j)x_(s_(j+1)),
product_j epsilon_j=-1,                                (3.1)
```

direct truth-table evaluation confirms `Q in {+-1}` pointwise.  Fix a
cycle edge `A`.  In the product of the two row copies and two column copies
of `Q`, a raw Walsh choice is constant exactly when every matrix cell has
even multiplicity.  The four chosen grid edges must then be the rectangle
`A times A`.  All four copies are forced to select the edge `A`; conversely
that selection is constant.  It is the unique raw constant survivor and
has coefficient

```text
(epsilon_A/2)^4=1/16.                                  (3.2)
```

The independent checker enumerates all `4^4` raw choices for all eight
frustrated coefficient patterns and all four target edges.  In all 32
cases it finds exactly this one survivor.

The iid fair matrix is only a convenient way to name the constant
coefficient.  The physical target slab `Y_0` in `eta_(2d+1)` has one-role
marginal `eta_(2d)`.  Every nonconstant term in the target commutator uses
cells in `S times S`, where `S` consists of four distinct complete words.
Consequently it uses at most four labels in each of the `2d` chronological
axes.  For `r>=5` it is strictly thin, and R-700's centered-base moment
formula kills it in `eta_(2d)`.  Therefore, in the actual marginal needed
by the proof,

```text
E_(eta_(2d)) K_0=1/16.                                 (3.3)
```

No iid assertion about the full physical matrix is being smuggled into
(3.3); it is a finite termwise thin-transfer calculation.

---

## 4. Four literal pulls in one source and the exact `K` ledger

Write cells of the ambient physical law `eta_(2d+1)` as

```text
(u,v,i),        u,v in [r]^d,        i oldest.         (4.1)
```

For `a` in the two-word target edge `A`, fixing the newest block at `u=a`
leaves the inherited `(v,i)` face with law `eta_(d+1)`.  Fixing the middle
block at `v=a` leaves the inherited `(u,i)` face with the same law.  These
are four individual face pullbacks.  They need not be independent.  They
are measurable functions on one ambient law, and their four full-measure
preimages may be intersected.

For arbitrary role-local sign readers `Q_i`, define

```text
R_i=product_(a in A) Q_i((Y_i(a,v))_v),
C_i=product_(a in A) Q_i((Y_i(u,a))_u),
K_i=R_i C_i.                                           (4.2)
```

Pointwise, with `F_a^row` and `F_a^col` denoting the corresponding four
face products,

```text
product_i K_i
 =product_(a in A) F_a^row product_(a in A) F_a^col.  (4.3)
```

Thus four exact relations `F=sigma` give `product_i K_i=sigma^4=1`.
Equation (4.3) also confirms that no role factor is lost or duplicated in
the definitions of `R_i,C_i,K_i`.

The independent checker tests (4.3) pointwise with a literal row/column
matrix model, a C4 target, nonlinear remote truth tables, and remote
supports which overlap the target edge, the rest of the target support,
and one another.  The identity survives every test because it is purely
an order-of-multiplication ledger.

---

## 5. Proper `K`-families and arbitrary remote overlap

The distinction between the two probability levels is essential and is
handled correctly:

```text
target mean:       K_0 is integrated in its marginal eta_(2d);
K independence:   (K_i) live together under eta_(2d+1).              (5.1)
```

For every proper role set `J`, inherited oldest-slab properness states

```text
Law_(eta_(2d+1))((Y_i)_(i in J))
   =eta_(2d)^(tensor |J|).                             (5.2)
```

Each `K_i` is a measurable sign function of `Y_i` alone.  Pushing (5.2)
through the coordinatewise maps `Y_i -> K_i` proves that every proper
`K`-family is independent with its actual one-variable marginals.  The
full `r`-tuple need not be independent; indeed its hard top product is the
feature being contradicted.

Formal address overlap between two remote readers does not identify their
physical cells: the readers are in different oldest slabs.  Overlap of a
remote support with `A` or with all of the target support also does not
matter.  R-707 never computes a remote Fourier mean and never asks a remote
commutator to be thin.  It uses only that `K_i` is a sign measurable in its
own slab.  This is precisely why the R-706 separation hypothesis and its
width-six threshold disappear.

As an independent data-processing stress, the checker constructs five
two-bit slabs with a single full five-role parity interaction.  Every
proper slab family is uniform product, while the full family is not.  It
then applies unrelated nonlinear local sign maps and exhaustively verifies
independence of every proper family of outputs.

---

## 6. Approximate telescope and the `1/256` floor

Suppose the original physical relation has defect

```text
epsilon=||product_i Q_i-sigma||_(L2(eta_(d+1))).       (6.1)
```

Every one of the four face maps has marginal exactly `eta_(d+1)`, so each
pulled copy has the same `L2` defect `epsilon`.  Normalize the four face
products by `sigma`, obtaining signs `U_1,...,U_4` with

```text
||U_j-1||_2=epsilon.
```

Their product is exactly `product_i K_i`, because `sigma^4=1` and (4.3).
For unit phases, pointwise,

```text
|product_(j=1)^4 U_j-1|<=sum_(j=1)^4 |U_j-1|.         (6.2)
```

Minkowski therefore gives

```text
||product_i K_i-1||_2<=4 epsilon.                      (6.3)
```

No independence of the four face errors is used or needed.  The checker
exhausts all correlated sign quadruples in (6.2).  Combining (6.3) with
the quantitative sign lemma and (3.3) yields

```text
4 epsilon>=1/64,
epsilon>=1/256.                                       (6.4)
```

The norm in this statement is the `L2` norm itself, not its square.

---

## 7. Physical role selection and rerooting firewall

If the same literal hard relation contains a C4 in physical oldest slab
`k` rather than slab zero, one may choose its edge for the four face pulls
and call the resulting sign `K_0` for the purpose of Lemma 1.2.  This is
only bookkeeping: multiplication is commutative, and oldest-slab
properness holds for every proper set of labels.  It requires no symmetry
of the full joining and no permutation of chronological axes.

What is **not** supplied by R-707 is any of the following:

1. converting an occurrence-rematricized quadratic into a function of one
   actual oldest slab;
2. exchanging an address axis with the physical oldest role axis;
3. realizing an abstract proper-product law as the four-face hierarchy;
4. deriving a hard or near-hard C4 relation from scalar response value one;
5. freezing a moving payload or treating `r=3,4`.

Accordingly, language such as “reroot to the C4 role” is valid here only if
it means selecting/reindexing a role already present in the same physical
oldest-role relation.  Any stronger rerooting must be an explicit premise
of the exposure theorem.  Arbitrary signed and interlaced time rows cause
no additional issue once the literal hierarchy exists: the face maps use
invariance and inherited coordinate order, not a positive-time chamber.

---

## 8. Independent checker and final classification

The independent artifact

```text
verify_audit_r707_c4_hard_parity.py
```

does not import the primary checker.  It verifies:

1. all frustrated C4 truth tables and all target raw Walsh expansions;
2. the unique `1/16` constant and width-four nonconstant ledger;
3. denominator-eight proper-product hard-parity laws at `r=3,4`;
4. exact rational mean-equation stresses;
5. preservation of proper-family independence by arbitrary slab readers;
6. the four-face identity with heavily overlapping remote supports;
7. the pointwise correlated-error telescope; and
8. the constants `1/64` and `1/256`.

Both the frozen primary checker and this independent checker pass.

**Final classification: ACCEPT.**  Register R-707 as a completed
conditional hard-C4 endpoint for `r>=5`, with exact physical oldest-role
typing, a centered fixed base Walsh sign, and one fixed exact signed-C4
target.  Remote sign readers and all address overlaps are unrestricted.
Do not register it as physical exposure, chronological rerooting, or a
statement about `r=3,4`.
