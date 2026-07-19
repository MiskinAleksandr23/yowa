# Hostile audit of R-763 legal-band chronology attack

## 0. Verdict: ACCEPT AFTER REVISION

The depth-two arithmetic firewall is correct.  For the arithmetic row
`p_i(n)=in`, the anchor-deleted R-425 row has the physical digit set

```text
{a,2a,...,sa,b,2b,...,sb},       s=r-1.              (0.1)
```

At the first hierarchy level its signed lower-gap spread is at least
`2(s-1)b_1`.  At the next level the loop class and the adjacent left-arm
class are distinct R-730 classes and are separated by exactly `a_2`.
Consequently

```text
a_2>2(s-1)b_1                                      (0.2)
```

is a valid necessary condition for R-730 legality.  It is not asserted to
be sufficient.  The order-of-limits calculation for
`H_kappa(a,b)=1_(kappa b>=a)` is also exact, as are the majority residual
scale, the R-478 endpoint warning, and the R-438 support count.

The initially audited primary needed two statement repairs.

1. Proposition 3.1 used more than the printed definition of
   `band-admissible`.  The definition records cofinal feasibility of the
   exposed constraints, while the proof asserts that a fully legal finite
   point can be chosen with its scalar arbitrarily close to `L_(d,Q)`.
   That conclusion is valid if “band-admissible scalar iterated value” means
   a **prefixwise recursively selectable restricted tail limit**, but this
   phrase is not defined.  A global cofinal set and an unrestricted iterated
   value do not suffice.  The proposition should state the recursive tail
   quantifiers, or at minimum require, for every tail `H` and every
   `epsilon>0`, a recursively selected admissible finite point beyond `H`
   whose scalar is within `epsilon` of `L_(d,k)`.  With that repair the
   telescoping proof is correct and remains conditional.
2. The sentence that “positive semidefiniteness ... of the scalar does not
   repair the order” was not established by the displayed triangular array.
   The matrix `(H_kappa(a,b))_(a,b)` is not even symmetric.  Formula (4.4)
   comes from the positive semidefinite equality kernel in the auxiliary
   block-name variables, but the two block names are selected jointly as
   functions of `(a,b)`; this does not make `H_kappa` a separated PSD kernel
   in the two chronology variables.  The supported conclusion is that
   boundedness and pointwise nonnegativity do not repair the order.

The current frozen revision has made both repairs.  It now distinguishes
**bare** band feasibility from the simultaneous response-weighted
realization actually used in the proof.  Its new hypothesis (3.4) requires
one fully legal point beyond every prescribed lower-tail vector which
simultaneously approximates all intermediate values.  The proof charges the
full `(2Q+1)epsilon_d` error at that same point.  Section 4 now denies PSD for
the rectangular chronology array and locates PSD only on the auxiliary
block-name equality kernel.

These are local statement repairs.  They do not affect the negative
chronology firewall or prove `G_band-swap`.  No graph counterexample and no
theorem on mixing of all orders is obtained.

---

## 1. Arithmetic and R-730 typing

Start with the normalized old row

```text
p_0(n)=0,       p_i(n)=in,       1<=i<=s.            (1.1)
```

R-425 Proposition 2.1 realizes its two arms at the coupled row times

```text
0; ia_M, ib_M,       1<=i<=s.                        (1.2)
```

After deleting the anchor, the digit set at one R-730 hierarchy level is
exactly (0.1).  Thus the primary is applying R-730 to the amplified
`2s`-role row, not silently applying it to two independent transformations.
The variables `a_j,b_j` are the two components of the coupled amplified row
chosen at physical hierarchy level `j`.

For a digit set `D`, R-730's first lower-gap set is

```text
G_1={y-x:x,y in D},
B_1=max_(g,h in G_1)|g-h|.                           (1.3)
```

The two right-arm edges from `b_1` to `s b_1` and back give the gaps
`+(s-1)b_1` and `-(s-1)b_1`.  Hence

```text
B_1>=2(s-1)b_1.                                      (1.4)
```

At the second level a loop has gap zero and the left edge from `a_2` to
`2a_2` has gap `a_2`.  Along the R-425 sequence `a_M->infinity`, so their
difference is not eventually constant.  They are therefore distinct
classes under R-730 (3.2).  Dominance (3.6) gives

```text
a_2>B_1>=2(s-1)b_1.                                  (1.5)
```

This proves precisely the claimed necessity.  Other digits can increase
`B_1`; for example, a large `a_1` makes (1.4) very far from equality.  The
checker explicitly exhibits parameters satisfying the coarse inequality
in (0.2) while failing `a_2>B_1`.  The primary correctly warns that its band
may be smaller.

There is also an essential scope restriction.  Nothing proves that a bad
proper-product graph cluster is witnessed by the arithmetic progression
row (1.1).  The row is a typed arithmetic stress: conditional on applying
the R-425/R-730 construction to this shape, it exposes the chronology
capacity.  It is not a reduction of the general problem to arithmetic
progressions and not an actual counterexample.

---

## 2. The triangular limit and the repaired quantifier defect

For positive integers and `kappa>=1`, put

```text
H_kappa(a,b)=1_(kappa b>=a).                         (2.1)
```

For each fixed `a`, every sufficiently late `b` gives one; for each fixed
`b`, every sufficiently late `a` gives zero.  Therefore

```text
lim_a lim_b H_kappa(a,b)=1,
lim_b lim_a H_kappa(a,b)=0.                          (2.2)
```

Every point in the necessary legal band

```text
A_kappa={(a,b):kappa b<a}                            (2.3)
```

has value zero.  The set (2.3) is globally cofinal in the product cone: for
every `H`, take `b=H` and `a=kappa H+1`.  But it is not recursively cofinal
in the grouped order “choose `a`, then send `b` late”: after `a` is fixed,
legality imposes the finite cap `b<a/kappa`.

This is exactly why the wording of Proposition 3.1 matters.  Under the weak
wording in the initially audited revision,
reading,

```text
cofinally many admissible finite points
+ an unrestricted scalar iterated value L
```

does not imply an admissible point close to `L`: equations (2.1)--(2.3)
give `L=1` and legal value zero.  This is a quantifier countermodel, not a
countermodel to the intended strengthened proposition and not a graph
counterexample.

### 2.1 Sufficient repair now present

Write the variables in order `O_k` as `x_1,...,x_(2d)`.  One sufficient
repair would be to define each `L_(d,k)` by recursively selectable restricted
tails.  The current primary uses a stronger and simpler same-point clause.
For its restricted finite scalars `C_(d,k)(z)`, it requires

```text
for every lower-tail vector H and epsilon>0,
there is one fully R-730-legal z>=H, on one unweighted row, with
max_(0<=k<=Q)|C_(d,k)(z)-L_(d,k)|<epsilon.           (2.4)
```

At `k=Q`, the primary defines `C_(d,Q)(z)=K_d(z)`, so the point supplied by
(2.4) is a genuine legal physical row.  Each adjacent finite inequality
loses at most `eta_(d,k)+2epsilon`; comparison of `C_(d,0)` with
`L_(d,0)=G_d` loses one further `epsilon`.  Hence

```text
Re K_d>=c_*-sum_(k<Q)eta_(d,k)-(2Q+1)epsilon.        (2.5)
```

The primary takes `epsilon_d=1/[d(2Q+1)]`; the last term in (2.5) is exactly
`1/d`.  Thus the revised Proposition 3.1 and its constant are correct.  The
intermediate scalar approximations coexist at the same point of the same
frozen array; they are not new probability joinings.  This hypothesis is
precisely the still-open `G_band-swap`, not an output of R-425 or R-730.

### 2.2 PSD scope

For a finite set of auxiliary block names, the equality matrix

```text
E_(j,k)=1_(j=k)                                      (2.6)
```

is positive semidefinite.  The Bernoulli stress evaluates (2.6) at two
names `j(a,b),k(a,b)` chosen jointly so that equality holds exactly on the
upper triangular region.  This proves the claimed one-`T` moving-reader
syntax stress, with the scope disclaimer already printed in the primary.

It does not give a representation

```text
H_kappa(a,b)=<u_a,u_b>                               (2.7)
```

or even a separated cross representation with the required chronology
typing.  Indeed, every PSD Gram matrix is Hermitian, whereas every finite
nontrivial matrix cut from (2.1) is generally asymmetric.  The current
primary now makes this distinction explicitly, so the defect is closed.

---

## 3. Majority residual and R-478

For odd `N`, let `S_N=sum_w X_w`, `L=sign(S_N)`, and

```text
beta_N=E|S_N|/N.                                    (3.1)
```

Permutation symmetry gives `E[X_wL]=beta_N`.  For distinct words `u,w`,

```text
<(I-P_L)X_u,(I-P_L)X_w>=-beta_N^2.                  (3.2)
```

Cauchy--Schwarz yields

```text
beta_N^2<=(E S_N^2)/N^2=1/N.                        (3.3)
```

Hence every individual off-word residual is `O(1/N)`.  On the normalized
flat, however, the collective magnitude is

```text
N^(-1)sum_(u!=w)beta_N^2=(N-1)beta_N^2 ->2/pi,      (3.4)
```

using `E|S_N|/sqrt(N)->sqrt(2/pi)`.  Exact enumeration for small odd `N`
and direct binomial evaluation at larger `N` agree with (3.2)--(3.4).

The proposed R-478 application is correctly rejected.  R-478 assumes
uniformly bounded one-source-cell line functions and proves decay for the
incidence sectors `v<2R`.  The majority reader depends on all `N` word
cells, so a two-atom output alphabet does not make it a bounded cell-local
payload.  Moreover R-478 explicitly excludes `v=2R`; its normalization
`N^(v/2-R)` is then order one.  The primary does not claim that the abstract
majority residual is literally the physical `v=2R` coefficient.

---

## 4. R-438 support count

In the two-replica amplified alphabet `{0,1}x[s]`, the full depth-`d` word
set has size `(2s)^d`.  A constant replica-bit history is either all zero or
all one, with `s^d` role strings in each case.  Thus

```text
#constant histories=2s^d,
(2s^d)/(2s)^d=2^(1-d).                              (4.1)
```

This exact count verifies the support mismatch.  R-438's axis permutation
argument applies to the uniform complete-grid coefficient tensor.  A
general marked tensor supported on the two constant histories is not
invariant under moving a single replica choice between depth axes.

The ratio (4.1) alone is not an energy estimate.  A unit vector can be
renormalized on an arbitrarily small coordinate subset and retain norm one.
The primary uses (4.1) only to deny identification with the R-438 symmetric
complete grid, not to infer small response from support cardinality, so no
defect occurs here.

---

## 5. Ryzhikov scope

The cited paper is V. V. Ryzhikov, “Mixing, rank, and minimal self-joining
of actions with an invariant measure,” *Russian Academy of Sciences. Sbornik
Mathematics* 75:2 (1993), 405--427,
[DOI 10.1070/SM1993v075n02ABEH003391](https://doi.org/10.1070/SM1993v075n02ABEH003391).
Its stated result includes that mixing rank-one transformations and flows
have mixing of every multiplicity.

The primary uses the tower-column/diffuse-weight discussion as a structural
comparison only.  It explicitly records that the present arbitrary mixing
transformation has neither a generating rank-one tower approximation nor a
registered diffuse column decomposition for the moving reader.  Therefore
no Ryzhikov lemma is imported into the proof of `G_band-swap`, and the scope
is acceptable.  The detailed “maximal shift weight” paragraph should remain
described as schematic unless a precise theorem from the paper is stated
and matched to the current variables.

---

## 6. Final ledger

```text
p_i(n)=in amplified digit typing;                         PASS
R-730 necessary band a_2>2(s-1)b_1;                       PASS
triangular iterated limits and zero legal-band response;  PASS
Prop. 3.1 in the initial revision;                         REVISE QUANTIFIERS
revised same-point realization clause (2.4);               PASS CONDITIONAL
PSD only on auxiliary block-name kernel;                   PASS
majority individual O(1/N), collective ->2/pi;            PASS
R-478 cell-local/v=2R scope;                              PASS
R-438 support ratio 2^(1-d);                              PASS AS SUPPORT ONLY
Ryzhikov theorem citation and non-import scope;            PASS
G_band-swap;                                               OPEN
G_split;                                                   OPEN
```

The completed revision neither proves nor disproves multiple mixing.  It
makes the conditional adjacent-swap lemma strong enough for its own proof
and prevents an auxiliary PSD kernel from being mistyped as a PSD chronology
array.  No audited defect remains in the current frozen files.
