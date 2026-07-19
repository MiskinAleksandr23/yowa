# Sparse-center geometry, Sidon obstructions, and decoder robustness

This note isolates the geometric question left by the sparse-center coding
construction in R-034.  The conclusion is negative for every argument which
uses a common finite family of translated bad rows.  Qualitative mixing can
make the central bits arbitrarily close to independent even under many
unbounded restrictions on the centers, but it supplies no additive overlap.
An allowed superlacunary offset column can be strongly Sidon.  For such a
column every choice of `K` centers and `J` common rows has smoothness at least
of order `sqrt(K)`, and hence cannot give a constant corruption fraction.

The estimates below are finite and self-contained.  They do not assert that
a bad off-diagonal sequence exists in a mixing system.  Rather, they show
that pairwise separation, recursive uses of twofold mixing, and the freedom
to choose centers as differences of later offsets do not by themselves
force the missing small-sumset geometry.

## 1. Exact translated-query ledger

Write `ell=r-1`.  Let

```text
C={t_1,...,t_K} subset Z                                  (1)
```

be the central times and let `J` common bad rows have typed remote offsets

```text
A_q={a_(q,1),...,a_(q,J)},       1<=q<=ell.              (2)
```

The physical times used by type `q` are

```text
U_q=C+A_q,                                                (3)
```

and the full binary word has at least

```text
N >= |U_q|                                                (4)
```

cells for each fixed type.  If several types are stored at one physical
time, regard the cell there as the corresponding finite vector.  This can
only increase the binary length, while (4) remains valid.  Alternatively,
retain `(time,type)` as the cell label.

For a fixed target `t` the row-uniform decoder chooses each row with
probability `1/J`.  If the offsets in one `A_q` are distinct, every cell
`t+a_(q,j)` in that typed column is therefore queried with probability
exactly `1/J` in the `q`-th query slot.  Consequently the least possible
smoothness parameter of the literal decoder obeys

```text
c_smooth >= N/J >= |C+A_q|/J.                            (5)
```

Cross-type collisions do not invalidate (5): they can only add query mass
to a physical cell.  Formula (5) is a lower bound on the actual smoothness,
not an assertion that all collisions have multiplicity one.

The conditional-support derandomization of R-034 is unchanged when the
sets in (3) overlap.  If the law of the `K` central fair bits is within
`rho<2^(-K)` of the uniform cube, every word has positive source
probability.  For each message one chooses a conditional remote word which
maximizes the average decoder success.  The query locations and their
probabilities are independent of this choice.  Thus all geometric bounds
in this note apply after the full-cube derandomization as well as before it.

## 2. What qualitative mixing can choose

The following slightly strengthened form of the sparse-sampling lemma is
useful for auditing adaptive choices.

### Lemma 2.1 (recursive sampling inside arbitrary unbounded candidate sets)

Let `F` be finite-valued and let `T` be mixing.  Suppose that after every
finite history `(t_1,...,t_j)` one is given a set
`E(t_1,...,t_j) subset Z` which is unbounded in absolute value.  Given
`K`, `rho>0`, and a prescribed finite set of forbidden values at each
stage, one can recursively choose

```text
t_(j+1) in E(t_1,...,t_j)                               (6)
```

outside the forbidden set so that

```text
||Law(F o T^(t_1),...,F o T^(t_K))-Law(F)^K||_TV<rho.   (7)
```

Here it is enough that each candidate set contains elements of arbitrarily
large absolute value after the finitely many forbidden elements are
removed.

**Proof.**  Once `t_1,...,t_j` are fixed, their joint finite sigma-algebra
has finitely many atoms.  Mixing applied to each such atom and each level
set of `F` gives, for every prescribed `rho_j>0`, a number `R_j` such that
every `|n|>R_j` appends `F o T^n` with total-variation error less than
`rho_j` from the old law tensored with `Law(F)`.  Choose an allowed
candidate beyond `R_j`.  Total variation is contracted by tensoring, so
the accumulated error is at most `sum_j rho_j`.  Choose this sum below
`rho`.  QED.

In particular the candidates may be differences of later bad offsets,
provided those differences are unbounded.  This removes a possible
quantifier objection: exponentially accurate message independence and a
prescribed unbounded arithmetic origin of each center are compatible.

The converse geometric fact is just as important.

### Lemma 2.2 (mixing-safe centers with maximal sumset)

For every fixed finite `A subset Z`, Lemma 2.1 can choose the centers so
that, in addition to (7),

```text
(C-C) intersect (A-A)={0}.                              (8)
```

Hence

```text
|C+A|=K|A|.                                             (9)
```

**Proof.**  At the stage where a new `t` is selected, (8) excludes only
the finitely many values `t_i+d`, with `t_i` already selected and
`d in A-A`.  Add these to the forbidden set in Lemma 2.1.  Equality of two
sums `t+a=t'+a'` then forces both summands to agree.  QED.

Thus recursive sparse independence has no built-in tendency toward query
reuse.  It can always coexist with the maximum possible query union.

## 3. A strong Sidon obstruction to every common-row choice

Call `S subset Z` **strongly Sidon** if every nonzero directed difference
has a unique ordered representation:

```text
s-s'=u-u' !=0  =>  (s,s')=(u,u').                      (10)
```

Every integer sequence escaping to `+infinity` has a strongly Sidon
subsequence.  Inductively, after `s_1,...,s_m` have been chosen, there are
only finitely many forbidden values for `s_(m+1)`: for each old directed
difference `d` and each `i`, exclude the solutions of
`x-s_i=d` and `s_i-x=d`.  Choose a later value larger than every old one
and outside this finite set.  The new positive differences are mutually
distinct, their negative counterparts are distinct, and none is an old
directed difference.  If an unnormalized offset column escapes to
`-infinity`, apply the same argument after negation; negation preserves
(10).  In the bad-tuple reduction used in R-034, translating the earliest
time to zero and fixing the coordinate order gives
`0<a_(1,j)<...<a_(ell,j)` with every column escaping to `+infinity`, so no
sign ambiguity remains.

This thinning does not weaken a putative defect.  First choose a subsequence
on which the relevant correlation stays a fixed positive distance from the
product (and, if desired, on which the off-diagonal joinings converge to a
fixed nonproduct joining).  The Sidon construction is then a further
subsequence of that already bad sequence.  The fixed lower defect is
preserved, and a previously chosen joining limit is unchanged on every
further subsequence.

Every subset of a strongly Sidon set is strongly Sidon.  The explicit
superlacunary set

```text
S={2^(2^n): n>=1}                                      (11)
```

has this property.  Indeed, for `a>b`, the 2-adic valuation of
`2^(2^a)-2^(2^b)` is exactly `2^b`; equality of two positive differences
first gives equality of the lower indices and then of the upper indices.

### Lemma 3.1 (Ruzsa and energy bounds)

Let `A` be a `J`-element subset of a strongly Sidon set and let `C` be any
`K`-element subset of `Z`.  Put `N=|A+C|`.  Then

```text
N^2 >= K (J(J-1)+1),                                   (12)

N >= J^2 K/(J+K-1),                                    (13)

N >= J+K-1.                                            (14)
```

**Proof of (12).**  Since all nonzero directed differences of `A` are
distinct,

```text
|A-A|=J(J-1)+1.                                        (15)
```

For every `d in A-A`, fix one representation `d=a_d-a'_d`.  The map

```text
(d,c) |-> (a_d+c,a'_d+c) in (A+C)^2                   (16)
```

is injective: the difference of the image recovers `d`, after which the
fixed representative recovers `c`.  This is the Ruzsa triangle inequality
`|A-A||C|<=|A+C|^2` in this special case and proves (12).

**Proof of (13).**  Let `r(x)` be the number of representations
`x=a+c`.  The diagonal pairs contribute `JK` to `sum_x r(x)^2`.  For every
ordered pair of distinct centers `(c,c')`, equation

```text
a+c=a'+c'                                               (17)
```

has at most one ordered solution `(a,a')`, by (10).  Therefore

```text
sum_x r(x)^2 <= JK+K(K-1)=K(J+K-1).                    (18)
```

Cauchy-Schwarz applied to `sum_x r(x)=JK` gives (13).

Finally, if `a_1<...<a_J` and `c_1<...<c_K`, the chain

```text
a_1+c_1<...<a_1+c_K<a_2+c_K<...<a_J+c_K               (19)
```

gives (14).  QED.

### Corollary 3.2 (no bounded small-sumset ratio)

For all `J,K>=1`,

```text
|A+C|/J >= sqrt(K/2).                                  (20)
```

For `J=1` the left side is `K`.  For `J>=2`, (12) and
`J(J-1)+1>=J^2/2` prove (20).  Equivalently, an estimate

```text
|A+C|<=LJ                                               (21)
```

forces

```text
K<=2L^2.                                                (22)
```

This holds for every `C`, with no restriction on how it is selected.  In
particular `C` may consist of differences of elements of `A` or of later
elements of the same infinite Sidon set.

Combining (5) and (20), if even one typed bad-offset column is strongly
Sidon, every common-row translated decoder has

```text
c_smooth >= sqrt(K/2).                                 (23)
```

Thus neither Ruzsa covering, a Freiman reduction, nor an adaptive choice of
the centers can produce constant smoothness from this allowed offset
geometry.  Full Freiman theory is not needed: the elementary Ruzsa
injection (16) already gives the sharp qualitative obstruction `K=O(L^2)`.

For `J` much larger than `K`, (13) is stronger.  It gives

```text
|A+C| >= KJ * J/(J+K-1).                               (24)
```

For example, if `J>=K^2`, the union is at least
`(1-1/K)KJ`.  Hence forcing each center to be one selected offset
difference creates only a negligible fraction of the overlaps when many
additional Sidon rows are used.

### Lemma 3.3 (an exact product tail after any centers)

Let `S` be infinite and strongly Sidon.  For every finite `C`, there is a
cofinite subset `S_C subset S` such that

```text
(S_C-S_C) intersect ((C-C)\{0})=emptyset.              (25)
```

Consequently every finite `A subset S_C` satisfies `|C+A|=|C||A|`.

**Proof.**  For each of the finitely many nonzero `d in C-C`, (10) gives at
most one ordered pair of elements of `S` with difference `d`.  Remove the
endpoints of all these pairs.  Only finitely many elements are removed,
and (25) follows.  QED.

This is the exact form of the superlacunary worst case used informally in
R-034: one may first construct exponentially independent centers and then
select arbitrarily many sufficiently late decoder rows with completely
disjoint translated columns.

## 4. Centers chosen as differences of later bad offsets

The preceding obstruction survives the most natural adaptive proposal.
Assume the first typed column of a bad sequence is an enumeration
`s_1,s_2,...` of an infinite strongly Sidon set tending to infinity.  Start
with `t_1=0`.  At the `j`-th mixing step, take as candidates

```text
E_j={s_q-s_p: q>p>=M_j},                               (26)
```

where `M_j` is beyond every row used earlier and beyond the tail on which
the decoder advantage is certified.  This set is unbounded.  Lemma 2.1
therefore selects a difference `t_(j+1)=s_q-s_p` beyond the current mixing
threshold while preserving any prescribed total-variation budget.  Record
the two endpoint rows `p,q`.

After `K` centers have been selected, let `A` contain all recorded
endpoints and fill it with additional later elements of `S` until it has
size `J`.  Then:

1. the central fair-bit law can be made `rho`-close to the uniform cube for
   arbitrarily small, even exponentially small, `rho`;
2. every center was deliberately chosen to create a collision
   `t_(j+1)+s_p=s_q`; and
3. nevertheless (12)--(24) apply to the final common row set.

Taking `J>=K^2` makes the total first-column union asymptotic to the maximal
size `KJ`.  Thus the lack of overlap is not caused by choosing the centers
before the rows.  Even a joint construction which explicitly uses future
row differences cannot turn one collision per center into the dense reuse
needed for a constant corruption fraction.

## 5. Dependent random choice and target-dependent rows

The incidence graph makes precise what dependent random choice can and
cannot do.  Its left vertices are centers, its right vertices are query
cells, and `t` is joined to `t+a` for `a in A`.  If `A` is strongly Sidon,
two different left neighborhoods intersect in at most one vertex.  Thus
the graph is `C_4`-free.  This is the opposite of the large-codegree input
needed by dependent random choice.

Even if a different `J`-element subset `A_t subset S` is selected for every
target, strong Sidonicity gives

```text
|(t+A_t) intersect (t'+A_(t'))|<=1   for t!=t'.        (27)
```

If `U` is their union and `d(u)` is the number of left neighborhoods
containing `u`, then

```text
sum_u d(u)=KJ,
sum_u binom(d(u),2)<=binom(K,2).                        (28)
```

Hence

```text
|U| >= KJ^2/(J+K-1).                                   (29)
```

This is exactly the Zarankiewicz/energy estimate (13), now for
target-dependent row subsets.  For `J>>K`, target adaptation still gives
essentially no reuse.

For `J<<K`, (29) alone permits collapse of one typed column.  For example,
with centers `t_i=-s_i` and one target-dependent row `s_i`, all first-query
locations equal zero.  One must then retain the other typed queries.  In
the concrete shape

```text
(0,s,2s),                                               (30)
```

the second locations are `s_i`, so the complete query union still has
`K+1` positions.  More generally, abandoning a common row distribution
leaves the sumset framework `C+A`; a proof would require a new simultaneous
incidence theorem for all typed columns and the actual row matching.  A
one-column DRC argument does not supply it.

For (30), each target-row occurrence gives an ordered queried pair

```text
(x,y)=(t+s,t+2s),       t=2x-y,  s=y-x.                (31)
```

Thus distinct occurrences inject into the ordered pairs of physical query
locations and only yield the weak bound `KJ<=N^2`.  This is compatible with
`N` of order `K` when `J` is of order `K`; it is not a route to a
contradiction.  The common-row hypothesis in Corollary 3.2 is therefore
essential and has been kept explicit.

## 6. Literal adversarial robustness and fractional covers

There is a simple necessary support condition for any fixed decoder family.

### Lemma 6.1 (support erasure)

Let `Enc:{-1,1}^K -> Sigma^N` be deterministic.  Suppose a randomized
decoder for coordinate `i` only ever reads cells in a fixed set
`V_i subset {1,...,N}`.  If an LDC guarantee is required for every message,
then this decoder cannot have positive advantage against an adversarial
fraction `delta` with

```text
delta N >= |V_i|.                                      (32)
```

**Proof.**  Take two messages with opposite `i`-th bits.  From each
codeword corrupt all cells in `V_i` to the same fixed symbols.  Both
received words are within `|V_i|` changes of their respective codewords,
and the decoder has the same observation and output law in the two cases.
The two success probabilities sum to one, so one is at most `1/2`.  QED.

For the literal `ell`-query translated family,

```text
|V_i|<=ell J.                                          (33)
```

With a common strongly Sidon column, (20) gives

```text
|V_i|/N <= ell J/|C+A| <= ell sqrt(2/K).               (34)
```

Thus these particular decoders cannot tolerate a fixed positive fraction
of adversarial errors.  In fractional-cover language, an adversary may
focus on one message coordinate and erase its entire query support.  An
expander property averaged over all targets does not prevent this attack;
constant robustness requires every fixed target to see a constant fraction
of the word.

Lemma 6.1 concerns the literal translated decoders.  The derandomized code
map might conceivably possess some other decoder not derived from the bad
rows.  No such decoder is forced by the source construction.  Establishing
one would itself be a new coding theorem, and standard LDC lower bounds
would then apply to it.

For order three, the exact Kerenidis--de Wolf bound recorded in R-034 is

```text
n >= 2^((3 delta epsilon^2/(98 ln 2)) k-1).             (35)
```

The Briet--Dvir--Gopi conversion takes a smoothness parameter `c` to a
certified `delta` of order `epsilon/c`.  Corollary 3.2 therefore rules out
a constant `delta` from Sidon sumset reuse.  It does not by itself create a
contradiction: a lower bound on `c` is not the upper bound needed to apply
(35).  A hypothetical construction with

```text
c=o(K/log N)                                           (36)
```

would contradict (35) after the R-034 extraction of `k=Omega(K)` bits,
but neither qualitative mixing nor the additive arguments above produce
(36).

## 7. Explicit superlacunary bad-shape test

Consider the formally allowed separated shapes

```text
(0,s_n,2s_n),       s_n=2^(2^n).                       (37)
```

All pairwise gaps tend to infinity, and the first remote column is the
strongly Sidon set (11).  Therefore every finite common row selection and
every finite center set, regardless of its probabilistic law, satisfies
(12)--(23).  The centers may be selected as later differences by Section 4.
Alternatively, after any mixing-based center selection, Lemma 3.3 gives
arbitrarily many later rows for which the query columns are exactly
disjoint.

This is a counterexample to any proposed *purely additive* lemma deriving
`|C+A|=O(J)` from pairwise separation, recursive mixing thresholds, or the
permission to use later bad offsets in choosing `C`.  It is not asserted to
be a counterexample transformation: realizing a persistent defect on (37)
inside a mixing `Z`-automorphism is precisely the origin-sensitive issue
that the global problem asks one to exclude.

## 8. Strongest surviving statement and exact gap

The strongest rigorous conclusion of this branch is:

> If one typed column of a common bad-row family is strongly Sidon, then
> every `K`-center translated decoder has smoothness at least
> `sqrt(K/2)`, even when the centers are chosen jointly with the rows and
> as differences of future offsets.  The literal decoder support occupies
> a vanishing fraction of the word and cannot yield constant adversarial
> robustness.

Every separated offset sequence has strongly Sidon subsequences, and an
entire separated configuration sequence is allowed to be superlacunary as
in (37).  Consequently no Ruzsa/Freiman, dependent-random-choice,
matching, fractional-cover, expander, or recursive-threshold argument based
only on the offset sets can supply the missing constant-overlap lemma.

To reopen the coding route one needs a property peculiar to an actual
nonproduct off-diagonal limit which does at least one of the following:

1. prohibits a persistent defect on every strongly Sidon bad-shape
   subsequence;
2. creates additional cross-type decoder identities not visible in the
   translated sumsets; or
3. constructs a new constant-robust decoder whose queries are not confined
   to the literal bad-row supports.

None of these follows from ordinary qualitative mixing or from the finite
additive geometry established here.
