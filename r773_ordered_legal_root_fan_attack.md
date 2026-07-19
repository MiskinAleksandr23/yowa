# R-773: ordered legal root fans -- chronology and joint-reader audit

## 0. Verdict

The presently registered inputs do **not** construct
`G_ordered-legal-root-fan`.  The obstruction is sharper than a vague lack
of simultaneous thinning.

The R-730 legality inequalities are eventual-tail conditions only in the
physical interleaved selection order

```text
a_1,b_1,a_2,b_2,...,a_d,b_d.                         (0.1)
```

The positive grouped R-767 table is read in the order

```text
a_1,a_2,...,a_d,b_1,b_2,...,b_d.                    (0.2)
```

Already at the first inversion, `a_2` is selected before `b_1` in (0.2),
whereas R-730 requires the new `a_2` gap classes to dominate the spread
created by `b_1`.  For the literal arithmetic row this leaves only a
finite band of admissible `b_1` values after `a_2` has been frozen.  It is
therefore invalid to intersect a cofinal response set with a cofinal legal
set: the legal **fiber** in the required nested order need not be cofinal,
let alone an eventual tail.

There is a second independent loss.  R-772's free-level count is for one
fixed inserted root pair.  Two terms in the finite R-767 product telescope
can have disjoint sets of root-neutral levels.  Thus finite catalogue size
does not produce one common coordinate; a maximum-of-thresholds argument
starts only after a common coordinate and common reader-last suffix have
already been found.

One useful positive statement does survive.  For a **single** bounded raw
insertion term, suppose a root-neutral remote-active coordinate occurs
before all branch-dependent graph approximation data, and suppose the
remaining occurrence-window separation requirements are eventual tails.
Then a common-suffix Bessel packet forces that term's ordered iterated limit
to be zero.  Positivity and response-triangular transfer are not needed for
this termwise conclusion.  The proof is the estimate

```text
M (|L|-3 epsilon)_+^2
 <=sum_(j<=M)|D_j|^2<=C_q,                           (0.3)
```

followed by `M->infinity` and `epsilon->0`.

This termwise lemma is strictly weaker than the requested physical fan:

- different insertion terms may use different coordinates and readers;
- its selected histories need only have the complete occurrence windows
  required by the R-771 Gram calculation separated, not the full R-730
  word catalogue legal;
- the matching graph row must be chosen after the finite branch tests, or
  already be represented by one common limiting operator in the licensed
  order;
- it proves scalar defect vanishing, not one common positive physical
  response branch.

Accordingly the frontier splits into two precise gates.

```text
one reader-last external free coordinate for one raw insertion term
+ eventual occurrence-window tails
 -> that term's ordered defect limit is zero;                   PROVED

one free level for each term separately
 -> one coordinate neutral for the whole finite telescope;     FALSE
                                                     as a combinatorial
                                                     inference

cofinal legal tuples + positive unrestricted iterated limit
 -> a positive legal common-suffix fan;                         FALSE
                                                     as a quantifier
                                                     inference

G_catalogue-reader-last
+ G_legal-tail-section
 -> G_ordered-legal-root-fan;                                   SUFFICIENT,
                                                               OPEN

terms with no reader-last external free coordinate
 -> protected collision/release;                               OPEN
                                                     locked/post-reader/
                                                     critical matching
```

No nonproduct graph cluster, counterexample, or proof of universal multiple
mixing is obtained.

---

## 1. The two orders and the exact location of the tail failure

At depth `d`, R-425 supplies two row parameters at every physical hierarchy
level.  The literal finite word flat is symmetric in its completed level
factors, but the construction and the grouped conditional square use two
different nested orders.  R-719 records them as (0.1)--(0.2).

For a nested scalar

```text
F(x_1,...,x_k),
L=lim_(x_1) ... lim_(x_k) F,                         (1.1)
```

finite approximation uses the variables from left to right: choose `x_1`
beyond an outer threshold, then `x_2` beyond a threshold depending on the
chosen `x_1`, and so on.  Consequently a finite list of conditions may be
imposed at step `j` by a maximum of thresholds only when every condition is
an **eventual tail in `x_j` after the old prefix is fixed**.

The distinction from mere cofinality is binding.  A set `C` in a directed
tail is cofinal when it meets every tail.  Two cofinal sets need not
intersect.  An eventual set contains a whole tail, and a finite intersection
of eventual sets is again eventual.  Every valid finite-catalogue maximum
argument in R-730, R-767 and R-772 uses the latter property, not the former.

### Lemma 1.1 (where R-730 gives eventual tails)

Fix an already legal R-730 prefix of coupled physical levels.  At the next
physical level, after the finite gap-class catalogue has been thinned so
that every interclass difference escapes, all dominance, determining-test
and finite occurrence-window constraints hold on one eventual tail of the
new row index.

#### Proof

The old signed-gap spread is finite.  There are finitely many new
interclass differences, and each has modulus tending to infinity on the
frozen R-730 thinning.  Take the maximum of their finitely many thresholds,
the determining-test thresholds, and the finitely many window-separation
thresholds.  Every later value works.  QED.

Lemma 1.1 is exactly what licenses the physical recursion (0.1).  It says
nothing about selecting `a_(j+1)` before the earlier coupled component
`b_j`, as required by (0.2).

---

## 2. Exact literal R-730 band stress

Take the separated three-role arithmetic row

```text
p(n)=(0,n,2n).                                      (2.1)
```

After the R-425 two-arm lift, the first physical hierarchy level contains

```text
{a_1,2a_1,b_1,2b_1}.                               (2.2)
```

Its signed lower-gap spread is at least `2b_1`: the gaps `+b_1` and `-b_1`
already occur.  At the next level, the loop class and the left-arm class
with gap `a_2` are distinct.  R-730 dominance therefore has the necessary
condition

```text
a_2>2b_1.                                          (2.3)
```

More generally, for the row with `s` nonroot arithmetic roles the same
calculation gives

```text
a_2>2(s-1)b_1.                                     (2.4)
```

Put `K=2(s-1)` and consider the bounded table

```text
H_K(a,b)=1_(K b>=a).                               (2.5)
```

It has the exact iterated limits

```text
lim_a lim_b H_K(a,b)=1,
lim_b lim_a H_K(a,b)=0.                            (2.6)
```

Every point satisfying the necessary legal band `a>Kb` has value zero.
After a fixed `a=A` is chosen in the grouped order, the admissible fiber

```text
{b:K b<A}                                          (2.7)
```

is finite.  It contains no cofinal sequence and no eventual tail.  On the
other hand, the necessary-band set in the product cone is globally cofinal:
given `R`, choose `b=R` and `a=Kb+1`.  Thus (2.5)--(2.7) prove the exact
failed inference at the level of this necessary R-730 band/product cone

```text
globally cofinal legal points
+ positive unrestricted grouped iterated value
 -/-> positive legal grouped common completion.     (2.8)
```

This is a chronology stress, not a theorem that an actual protected R-767
response table fails on its full legal set.  The arithmetic row and the
necessary inequality (2.4) have literal one-`T`/R-730 origin; the scalar
table (2.5) is an abstract bounded response syntax.  As in the audited
R-763 Bernoulli equality-kernel stress, it can be written using moving
one-`T` readers, but it is not asserted to be the fixed R-749 mark or a
nonproduct off-diagonal graph hierarchy.

---

## 3. Why the proposed chronology repairs do not prove the gate

### 3.1 Earliest or last free level

Choosing the earliest free physical level makes its old physical prefix
short, but its grouped suffix can still contain a variable which is earlier
in (0.1).  At depth two, choosing `a_2` as the free coordinate leaves `b_1`
in its grouped suffix, exactly the finite fiber (2.7).

Choosing the last free level has the dual problem.  The prefix needed to
put the nested response near its outer value may already have selected a
later physical scale.  A common prefix is no substitute for the common
suffix in R-771: if the matching graph approximation row was selected
before the branch test, ordinary graph convergence is only fixed-test and
does not apply uniformly to the subsequently moving packet.

Hence “earliest” and “last” are useful only after checking the actual two
partial orders and the reader row, not as address-only rules.

### 3.2 Move the completion after the free coordinate

R-772 Lemma 1.1 permits a later common completion because each scalar
convergence condition is eventual in the displayed suffix coordinate.  It
does not permit changing the order of the suffix.  Completing in physical
order repairs legality but abandons the grouped nested thresholds; completing
in grouped order retains the scalar limit but can encounter (2.7).

The required extra assertion is therefore a jointly cofinal **legal
section of the same nested table**, not merely the existence of some later
physical indices.

### 3.3 Ramsey and thinning

A subsequence of the finite fiber (2.7) is still finite.  Ramsey extraction
can stabilize finitely many colors on a cofinal set which already exists;
it cannot create cofinality in a bounded legality fiber.  Likewise, finite
intersections of arbitrary cofinal sets are invalid.  Only finite
intersections of eventual tails are used below.

### 3.4 Level permutation

The completed current word flat is invariant under a single fixed
permutation of all hierarchy levels.  This does not prove the requested
fan.

1. R-730 legality is dominance, not numerical sorting.  Comparable scales
   can fail in every level order.
2. A term-dependent permutation which moves each term's own free level to
   an endpoint is not one permutation of the frozen response table.
3. The hard atom, the selected adjacent swap, the side offsets and old
   response cylinders are part of the marked chart.  Permuting them
   branchwise changes the chart whose nested limit supplied positivity.

A fixed permutation is harmless only when one predetermined dominance-band
box and the correspondingly permuted marked catalogue have already been
licensed.  That is a special case of the missing legal-tail section.

### 3.5 Bounded finite insertion catalogue

Once one common coordinate and reader-last suffix are fixed, bounded
catalogue size is enough: take the maximum of the finitely many scalar,
legality, graph-approximation and cross-window thresholds.  Before that
point it gives no intersection theorem for the sets of neutral coordinates.

---

## 4. A finite catalogue can have no common neutral coordinate

The following address ledger is independent of the chronology stress.
Take two hierarchy levels and two insertion roots `R_1,R_2`, each a
two-occurrence matching pair.  Add one remote pair for each root.  At level
one choose digits so that

```text
R_1 is equal, its remote pair is unequal,
R_2 is unequal.                                      (4.1)
```

At level two reverse the roles:

```text
R_2 is equal, its remote pair is unequal,
R_1 is unequal.                                      (4.2)
```

Then the first insertion has exactly level one as a free candidate and the
second has exactly level two.  Both terms satisfy the R-772 one-term free
alternative, but no level is root-neutral for both insertions.

The ledger embeds in the canonical transverse cycle for `r>=5`.  For the
`00` insertion use its `P`-mate as `R_1`; for the `11` insertion use its
`Q`-mate as `R_2`.  The pairs are disjoint in the canonical cycle, and
another remote `P` pair and another remote `Q` pair supply the inequalities
in (4.1)--(4.2).  Recoloring occurrences leaves the same literal incidence
cycle.

Thus

```text
for every insertion alpha, exists a free level ell_alpha
 -/-> exists one level ell free for every alpha.     (4.3)
```

This does not refute a more flexible termwise proof, because a finite sum
of scalar limits may be treated term by term.  It does refute the claim
that R-772's one-root count plus finite pigeonhole automatically gives the
single all-catalogue fan demanded in `G_ordered-legal-root-fan`.

---

## 5. The positive termwise ordered-tail lemma

The strict physical gate is stronger than what is analytically needed to
kill one fixed insertion coefficient.  We record the exact weaker lemma.

### Definition 5.1 (reader-last external free coordinate)

Work at a least unresolved order `r>=5`.  Fix one bounded raw term `q` after
the R-767 grid, polynomial, Hoeffding and product telescopes have all been
frozen.  Here `q` is one post-Hoeffding one-insertion **full-top**
R-767/R-771 coefficient with its exact common-reader/common-operator
factorization; every empty or proper-face term has already been separated
and disposed of by the registered lower-order estimates.  Write its finite
nested response coordinates in their actual selection order as

```text
z_1,...,z_(ell-1), t, z_(ell+1),...,z_k.            (5.1)
```

The coordinate `t` is reader-last external free for `q` when:

1. its contribution to the inserted occurrence and the matching mate is
   the same modulo one `t`-independent common gauge;
2. at least one remote path edge has a relative `t`-shift whose modulus
   escapes on a cofinal thinning;
3. `t` is not the matching graph-approximation row and does not change the
   atom, arm, phase, side coboundary or root reader after the common gauge;
4. every graph row used to spatialize a branch-dependent test is selected
   in the remaining suffix after that test is fixed, or has already been
   replaced in the licensed order by one common conditional operator;
5. after persistent endpoint collisions are grouped, all finite
   occurrence-window separation requirements in the remaining suffix are
   eventual-tail conditions.

Clause 4 is the reader-last condition.  It excludes the R-771 weak-limit
Gram-floor mistake of varying graph approximants of one already fixed
history and the R-769 moving-test mistake of selecting the graph row before
the future branch tests.

### Lemma 5.2 (finite common-frame packet)

Assume `t` is reader-last external free for `q`.  For every `M`, every
lower-tail vector `H`, and every `epsilon>0`, one can choose

```text
one common prefix,
M distinct cofinal values t_1,...,t_M,
one common suffix,                                    (5.2)
```

so that:

1. all scalar values are within `3 epsilon` of the ordered iterated limit
   `L_q`;
2. the inserted leaf, reader, conditional operator, atom, arm and phase
   are common across the `M` branches;
3. the remote top tensors `h_(q,j)` satisfy

   ```text
   ||Gram(h_(q,1),...,h_(q,M))||_op<=C_q+epsilon,    (5.3)
   ```

   where `C_q` is independent of `M` and of the imposed lower-tail vector
   `H`.

#### Proof

Choose the prefix recursively so that the intermediate nested limit at the
`t` coordinate is within `epsilon` of `L_q`.  The existence of ordinary
successive limits gives eventual scalar tails at every prefix choice.

Choose `t_1,...,t_M` recursively beyond the scalar threshold and beyond the
finitely many old cross-window thresholds.  Root neutrality keeps the
reader datum fixed.  Remote activity and the standard finite R-730
gap-class thinning make the selected path edge escape every previously
chosen branch window.

Now choose the suffix variables in their declared order.  At each step the
scalar approximation conditions for the finite list of `M` branches are
eventual tails.  By clause 5, every new occurrence-window condition is also
an eventual tail after the old finite windows have been fixed.  The
intersection is therefore an eventual tail; choose beyond the maximum of
its finitely many thresholds.  Choose every graph-approximation row only
after its finite branch tests have been fixed, as required by clause 4.

This gives one common prefix and suffix, not branchwise completions.  The
R-771 path calculation applies with one common reader.  At least one remote
edge has four-window correlations as small as desired by mixing below the
least failed order, while all other factors have fixed bounded norms.
Gershgorin's estimate gives (5.3).  The three scalar approximation stages
give the stated `3 epsilon` loss.  QED.

### Proposition 5.3 (a reader-last free raw term has zero ordered limit)

Under the hypotheses of Lemma 5.2,

```text
L_q=0.                                               (5.4)
```

#### Proof

For the common packet write

```text
D_(q,j)=<y_q,h_(q,j)>,
||y_q||_2<=R_q,                                      (5.5)
```

where `R_q` is independent of `M`; all moving translates are unitary and
the frozen depth catalogue is bounded.  In particular `R_q` is uniform in
the imposed lower-tail vector; this common-reader bound is part of the exact
post-Hoeffding typing in Definition 5.1.  The analysis-map/Gram estimate
gives

```text
sum_(j<=M)|D_(q,j)|^2
 <=(C_q+epsilon)R_q^2.                              (5.6)
```

Every `D_(q,j)` is within `3epsilon` of `L_q`, so

```text
M (|L_q|-3epsilon)_+^2
 <=(C_q+epsilon)R_q^2.                              (5.7)
```

Let `M->infinity`, then `epsilon->0`.  QED.

No response baseline appears in this proof.  R-772's triangular identity is
needed when one wants one positive **physical branch** from a signed cross
response.  For the ordered scalar limit of one defect term, approximating
the same limit on every branch plus Bessel is stronger and directly gives
zero.

---

## 6. Interface with the exact R-767 telescope

At a fixed depth and fixed polynomial surrogate, the R-767 defect is a
finite sum

```text
Delta=sum_(q in Q_d)c_q D_q.                        (6.1)
```

R-767C allows all unmarked laws for this finite catalogue to be extracted
before one common boundary-null grid and polynomial catalogue are frozen.
Consequently every bounded raw scalar `D_q` may be included in the finite
simultaneous nested extraction.  If every `q` in a subcatalogue has some
reader-last external free coordinate, Proposition 5.3 gives

```text
lim_ordered sum_(q in Q_free)c_qD_q=0.              (6.2)
```

The coordinate and reader may depend on `q`; finite linearity is enough for
(6.2).  This does **not** give one physical history on which all terms are
small or all transported responses are positive.  Such a history requires
the common-catalogue coordinate and full legal-tail section of the strict
gate.

There is a small exact gain from the R-772 digit model.  In the amplified
row a digit has the form `(epsilon,i)` and contributes

```text
(1-epsilon)p_i(a)+epsilon p_i(b).                   (6.3)
```

If the two root digits agree, both the `a` and `b` contributions to the
root pair are neutral.  If a remote pair has unequal full digits, at least
one of its one-sided `a` or `b` dependencies is nonconstant.  Thus every
R-772 combinatorial free level contains a one-sided root-neutral
remote-active coordinate.  What the count does not decide is whether that
coordinate is external and reader-last in the actual nested order, or
whether several insertion terms share it.

This yields the sharper address classification

```text
reader-last external free term;                     killed by Proposition 5.3

free only after the matching reader row;             post-reader chronology

free only in a coordinate changing d/reader/chart;   protected-coordinate lock

no free level at all;                                R-772 address lock

critical all-common matching trace;                  R-772 normalization firewall.
                                                               (6.4)
```

Only the first line is closed here.

---

## 7. The two minimal remaining lemmas

The strong R-772 gate can now be factored without hiding the quantifiers.

### `G_catalogue-reader-last`

For the actual finite R-767 insertion catalogue carrying the protected
response, there is one coordinate `t` such that every insertion term has
the same branch-independent atom, arm and phase, its own fixed common
reader/operator datum, and a root-neutral remote-active path variation in
`t`; all graph rows needed for those branch tests are selected afterwards
on one common suffix.

The readers may differ with the insertion index, as in R-772 Proposition
3.1, but each reader must be common across branches.  If the intended gate
demands literally one reader/operator for all insertion indices, that is a
strictly stronger premise and is not supplied by any current incidence
identity.

### `G_legal-tail-section`

After every already selected legal physical prefix and every finite list of
cofinal fan values, the suffix relation in the **same R-767 nested order**
contains one recursively selectable section on which:

1. every completed history is pointwise R-730 legal;
2. all complete cross-history occurrence windows are separated after
   persistent collisions are grouped; and
3. all scalar response, mark and graph-approximation conditions hold on
   eventual tails at their declared choices.

This is stronger than global cofinality of legal tuples and weaker than a
rectangular legal tail for every possible future table.  It is exactly the
finite-fan jointly-cofinal section used by the maximum-of-thresholds proof.

Together these two lemmas imply the strict `G_ordered-legal-root-fan`.
Then R-772 Lemma 1.1 and Proposition 3.1 give response on `1-O(1/M)` of the
branches, and R-771 selects one positive branch with arbitrarily small
corner defect.

If either lemma fails, the failure is now typed.  It is not merely “a free
digit on the wrong side”: it is either a post-reader/moving-test sector, a
finite-band legal-fiber sector, a catalogue root-lock sector, or the
critical matching-scale atomic sector already isolated by R-772.  Turning
those sectors into a protected collision or a Cartesian spray remains the
localized `G_root-lock-to-release/G_row-release` problem.

---

## 8. Final ledger

```text
R-730 legal prefix + next physical level
 -> all finite legality conditions on one eventual tail;       PROVED

grouped response order
 -> the same eventual-tail property for R-730 legality;        FALSE
                                                     arithmetic band stress

earliest/last free level, Ramsey, cofinal thinning,
or finite catalogue size
 -> repair of the inverted legal fiber;                         NO

one free level per insertion term
 -> one common neutral catalogue coordinate;                   FALSE
                                                     two-term address ledger

reader-last external free raw term
+ eventual occurrence-window suffix
 -> zero ordered defect limit;                                 PROVED

all reader-last free raw terms in a frozen finite telescope
 -> zero limit of their finite defect subaggregate;            PROVED

those termwise conclusions
 -> one common positive fully R-730-legal physical fan;        NO

G_catalogue-reader-last + G_legal-tail-section
 -> G_ordered-legal-root-fan;                                  SUFFICIENT,
                                                              OPEN

remaining post-reader/locked/critical matching sector
 -> collision or release;                                     OPEN.
```

The report narrows the chronology obstruction and removes full-word
legality from one termwise analytic subproblem.  It does not close the
whole-catalogue physical fan, the locked matching sector, the later finite
swap fusion, or the universal theorem.
