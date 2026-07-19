# R-803: centered four-row same-sequence Cesaro fusion remains the analytic gate

## 0. Verdict

R-799/R-801 remove the post-interchange crossed constant asymptotically.
The remaining centered same-row graph-limit/Cesaro interchange is **not
proved** by any frozen input.

For one inherited packet depth and one complete finite polarization, a
literal four-row realization gives a finite sum

```text
C_(mathbf j,a)^0
 =sum_ell <K_(mathbf j,ell)^0,
                 V^a H_(mathbf j,ell)^0>.          (0.1)
```

The row tuple `mathbf j` consists of late rows of the same original graph
sequence; it is not a convex average of graph rows.  For each fixed
`mathbf j`, source mixing makes the Cesaro average of (0.1) tend to zero.
For each fixed finite translation block, graph convergence supplies a
cofinal tail of accurate row tuples.  These two statements have opposite
threshold dependence and do not produce one common rectangle.

The four proposed mechanisms were tested.

1. **Uniform Blum--Hanson/Fejer.**  It is sufficient if imposed uniformly
   on the moving-half catalogue, but the theorem for one fixed vector has
   no uniform modulus over moving graph rows.  Fixed multiplicative
   complexity is exactly the unproved graph-specific input; no frozen
   estimate exploits it quantitatively.
2. **Relative weak-mixing/compact dichotomy.**  Relative weak mixing of the
   complete all-role extension would kill the relevant fixed limiting
   centered coefficient.  Proper-face productness does not prove that
   hypothesis.  The alternative compact sector can be a pure full-top
   common-secret module whose conditional expectations on every proper
   original-role face are zero.
3. **Two-parameter van der Corput.**  The first difference in the
   translation variable is a doubled moving half.  It has eight endpoint
   groups before bounded-lag pairing (four paired group vertices afterward)
   and retains every original remote role.  Thus it is another complete
   full top, not an inductively controlled face.  The graph-row indices have
   no additive/Folner action on which a second van der Corput step could be
   applied while retaining one literal witness.
4. **Invariant-vector contradiction.**  Failure of uniform Fejer produces
   normalized **approximate** invariant vectors, generally weakly converging
   to zero, not a nonzero invariant vector in source `L2`.  Mixing
   transformations admit such families.  Even an actual invariant vector
   in the relative-square extension need not expose a proper face: a
   parity/quasigroup secret can live entirely in the all-role top.

The exact remaining statement is a cofinal intersection, named below
`G_centered-four-row-cofinal-Fejer-fusion`.  A direct complete-scalar
version is weaker than uniform spectral exclusion and is sufficient.
Neither it nor a graph-origin counterexample is obtained here.

Even if this centered gate is supplied, one must still respect the packet
chronology from R-793/R-799: a small next-spacer Cesaro invariant selects
some good adaptive continuation, not automatically the prescribed next
digit of the inherited marked packet.  No universal multiple-mixing theorem
is claimed.

---

## 1. Exact centered catalogue and cofinal quantifiers

Fix, in this order:

```text
the original separated graph sequence and its cluster;
one inherited superincreasing packet prefix at depth d;
the hard mark, readers, finite surrogate and full polarization;
all endpoint offsets, collisions, colors and conjugations;
an initial nested row-tail cutoff J_0.              (1.1)
```

At a legal four-row pullback, each `D` or `E` half from R-794 contributes
four endpoint groups.  Write the complete centered part as (0.1), absorbing
fixed scalar coefficients into the `K` entries.  The finite list includes
all cross-polarizations; individual signed terms are not substituted for
the complete scalar.

Let `C_d^infinity(a)^0` denote the corresponding centered coefficient after
the nested graph limits.  For every fixed `M` and `epsilon>0`, finite-
catalogue graph convergence gives a threshold `N_d(M,epsilon)` such that a
legal nested tuple sufficiently far beyond both `J_0` and that threshold
satisfies

```text
max_(1<=a<=M)
 |C_(mathbf j,a)^0-C_d^infinity(a)^0|<epsilon.      (1.2)
```

For every one fixed tuple, the mean ergodic theorem gives another threshold
`R_(mathbf j)(epsilon)` such that

```text
M>=R_(mathbf j)(epsilon)
 -> |M^(-1)sum_(a=1)^M C_(mathbf j,a)^0|<epsilon.  (1.3)
```

What is needed is one solution of both circular requirements

```text
mathbf j beyond N_d(M,epsilon),
M beyond R_(mathbf j)(epsilon),                    (1.4)
```

with `mathbf j` also beyond every prescribed `J_0`.  A triangular diagonal
which solves every previously frozen rectangle does not solve (1.4),
because enlarging `M` changes the required row tail, and changing the row
can reset its mean-ergodic scale.

The exact scalar firewall remains

```text
c_(j,a)=1_(a<=j),              N(M)=2M.             (1.5)
```

For fixed `a`, `c_(j,a)->1`; for fixed `j`, its Cesaro average tends to
zero.  Every admissible `j>=max(J_0,2M)` nevertheless has average one on
`1<=a<=M`.  The positive-definite interval-vector coefficients

```text
r_j(a)=(1-|a|/j)_+                              (1.6)
```

give the same spectral firewall in a mixing bilateral-shift
representation.  Bounded majority windows give it inside a mixing Koopman
system.  These examples are not literal fixed-complexity graph rows; they
show exactly what graph origin would still have to exclude.

---

## 2. The direct remaining gate

### `G_centered-four-row-cofinal-Fejer-fusion`

For every reached inherited depth `d`, every frozen complete finite
four-row polarization as in (1.1), every `epsilon>0`, every translation
lower bound `L`, and every initial nested row tail `J_0`, there exist
`M>=L` and one admissible literal compound row tuple `mathbf j` from the
same original graph sequence such that:

1. every component of `mathbf j` lies beyond `J_0` and the graph-
   approximation threshold for the complete `|a|<M` catalogue;
2. all four common-anchor rows and the two corresponding independent-anchor
   pullbacks retain their prescribed provenance and collision grouping;
3. the complete centered scalar obeys

   ```text
   |M^(-1)sum_(a=1)^M C_(mathbf j,a)^0|<epsilon.    (2.1)
   ```

Then (1.2) transfers (2.1) to the post-graph coefficient.  Repeating with
errors `epsilon_d->0` gives the centered `o_d(1)` required in R-799/R-801.
Their source-tensor variance theorem supplies the crossed constant
`R_d^fac=o_d(1)`, so

```text
E_d^inv=o_d(1)                                     (2.2)
```

for the complete R-794 invariant, subject to the already recorded finite-
approximation error order.

A clean stronger condition packages the moving halves into a finite vector
and asks

```text
max_(c in fixed polarization list)
 ||A_M sum_ell c_ell H_(mathbf j,ell)^0||_2^2
 <epsilon.                                         (2.3)
```

Uniform shrinking-arc exclusion over every late tuple implies (2.3).
Condition (2.1) is weaker: it asks only for the finitely many complete
`K/H` pairings and allows their licensed cancellations.  Thus the direct
cofinal scalar gate, not uniform spectral exclusion, is the weakest exact
interface isolated here.

The quantifier `J_0` is indispensable.  Without it, repeatedly finding one
good tuple in a bounded row prefix does not preserve the cofinal graph
origin.

---

## 3. Uniform Blum--Hanson and fixed-complexity colors

For one centered `H`, the exact Fejer identity is

```text
||A_MH||_2^2
 =1/M^2 [M||H||_2^2
   +2 sum_(k=1)^(M-1)(M-k) Re<V^kH,H>].            (3.1)
```

Mixing, or merely ergodicity for Cesaro convergence, proves (3.1) tends to
zero for this fixed `H`.  A Blum--Hanson estimate for a fixed vector or one
family with a common correlation modulus gives the same conclusion.  It
does not permit `H=H_(mathbf j)` to be selected after `M`.

The required uniform input would be, for example,

```text
lim_(L->infinity) sup_(mathbf j,ell)
 sup_(|k|>=L)|<V^kH_(mathbf j,ell)^0,
                 H_(mathbf j,ell)^0>|=0,           (3.2)
```

or the weaker uniform Fejer conclusion itself.  Source qualitative mixing
has no uniform rate over the `L2` unit ball.

Literal row functions do have fixed **role** complexity, but the frozen
proofs supply no compactness or correlation modulus for that family.
Bounded-gap grouping changes colors; it does not delete an original role.
The number of packet terms also grows with depth, although it is finite
when (1.1) is frozen.  Establishing (3.2), or just the cofinal version
(2.1), from this graph tag would be the new theorem-strength lemma.

This audit found no graph-origin majority-window construction.  Therefore
the generic bounded firewall does not refute (2.1); it only prevents using
Blum--Hanson without proving a graph-specific hypothesis.

---

## 4. Exact van der Corput typing

For a moving half `H_(mathbf j,ell)^0`, a fixed-lag coefficient in (3.1)
is

```text
<V^kH_(mathbf j,ell)^0,H_(mathbf j,m)^0>.          (4.1)
```

One `H` half has four endpoint groups, each containing all `r-1` protected
remote roles.  Before bounded-lag grouping, (4.1) has two copies:

```text
8 endpoint groups,             8(r-1) occurrences. (4.2)
```

Pairing the two bounded-`k` colors at each old vertex leaves four composite
group vertices, but every original remote role still occurs.  Centering
subtracts a product term; it does not turn the surviving covariance into a
positive proper-face measure.

Consequently the first van der Corput difference is a complete doubled
full top.  It is not controlled by the least-order induction.  This is the
corrected `8 -> 4 paired vertices` ledger, not the old `16 -> 8` count.

A second van der Corput step in `k` only adds more bounded copies at the
same original-role vertices.  A step in `mathbf j` is not formally
available: the selected graph row labels form a directed nested tail, not
an additive action or Folner sequence.  Averaging row functions produces a
mixture of graph joinings.  Even when a convex average is small, its
off-diagonal cross terms are not the diagonal same-row correlation in
(0.1), and no marked literal constituent is selected automatically.

Thus

```text
two-parameter van der Corput
 -> a deleted original role / proper face;                    FALSE
 -> the same doubled/full-top coefficient;                    EXACT STOP.
```

---

## 5. Relative weak mixing versus a compact full-top secret

Apply the relative weak-mixing/compact dichotomy to the full all-role
cluster extension over its source anchor, or equivalently inspect the
invariant sector of the corresponding relative square.

If the exact finite full-top functions in (0.1) lie in a relatively weakly
mixing sector and this identification is retained by the four-row graph
realization, their relative Cesaro correlations vanish.  This is a valid
conditional route to (2.1).

The frozen proper-face assumptions do not establish the premise.  A
compact or invariant module may be generated by the conditional image of a
pure all-remote-role character `F_top` satisfying

```text
E(F_top | any proper remote-role face)=0.           (5.1)
```

The elementary parity law illustrates the exact type.  Let `A,B` be
independent fair bits, set `Z=A+B mod 2`, and put

```text
F_top(A,B)=(-1)^(A+B),       QF_top(Z)=(-1)^Z.      (5.2)
```

Every pair among `Z,A,B` is independent, while the full triple carries the
deterministic secret (5.2).  The row and column means of `F_top` vanish, so
it is a pure remote top.  With an identity action its nonzero conditional
image is a compact invariant secret invisible after either remote role is
deleted.  This finite law is not a mixing graph cluster; it proves only that
proper-face algebra cannot eliminate the compact branch.

Tensoring or extending the marginal systems does not make relative
compactness contradict mixing of each marginal: compactness is relative to
the anchor and may be supported only by the joint all-role coordinate.
To use the dichotomy positively one needs the new statement

```text
G_no-full-top-relative-compact-secret:
the literal same-sequence cluster has no centered invariant/compact
module in the complete all-role four-replica sector.           (5.3)
```

Condition (5.3) is another structural formulation of the remaining gate,
not a consequence of the current proper marginals.

---

## 6. Why approximate invariants do not give a contradiction

Suppose a uniform Fejer bound fails.  After taking a sequence with

```text
||A_(M_s)H_s^0||_2>=delta,          M_s->infinity,  (6.1)
```

normalize

```text
v_s=A_(M_s)H_s^0/||A_(M_s)H_s^0||_2.
```

Then

```text
||Vv_s-v_s||_2<=2||H_s^0||_2/(M_s delta)->0.       (6.2)
```

This produces approximate invariant vectors.  Ergodicity says only that a
nonzero **strong** limit cannot be invariant.  In a mixing system these
vectors can converge weakly to zero.

The bilateral-shift interval vectors

```text
u_L=L^(-1/2)sum_(t=1)^L e_t                        (6.3)
```

satisfy

```text
<u_L,U^a u_L>=(1-|a|/L)_+,
||Uu_L-u_L||_2^2=2/L,
u_L weakly ->0.                                    (6.4)
```

Bounded odd majority windows supply the analogous phenomenon in a
Bernoulli Koopman system.  Hence (6.2) is not a forbidden invariant atom;
it is continuous spectral mass moving toward `1`.

Passing to a Hilbert ultrapower would create an invariant class, but the
frozen proper-face identities live in the original standard system and do
not automatically transfer a literal graph row or marked scalar back from
that class.  Conversely, if an actual relative-square invariant is
extracted, (5.1)--(5.2) show that it may be pure full top rather than a
proper face.

The proposed invariant-vector contradiction therefore stops at exactly
the same new graph-specific exclusion as (2.1) or (5.3).

---

## 7. Packet witness and final ledger

R-803 does not average graph rows and does not replace the inherited packet.
The gate (2.1) freezes the actual prefix and all its offsets before choosing
the finite translation rectangle and later same-sequence rows.  It thereby
preserves the graph and packet provenance **if proved**.

After (2.2), R-799's nonnegative Cesaro selection can choose an arbitrarily
large next spacer with small physical norm.  That selected candidate need
not be the preassigned next digit of the inherited packet.  Continuing with
it is an adaptive packet choice and still requires the R-793 marked-witness
bridge, unless the global compiler is independently shown to have been free
to choose the packet after the endpoint system was fixed.

```text
fixed literal four-row tuple
 -> centered Cesaro decay;                                  PROVED

finite translation rectangle
 -> cofinal accurate same-sequence row tuples;              PROVED

the two preceding arrows
 -> one simultaneous cofinal rectangle;                     FALSE IN GENERAL
                                      thresholds (1.4)--(1.6)

uniform Blum--Hanson for one fixed vector
 -> uniform moving-row bound;                               FALSE

fixed graph role complexity
 -> uniform correlation modulus / shrinking-arc exclusion; OPEN

one van der Corput difference
 -> doubled full top with every role retained;               PROVED

second row-parameter van der Corput
 -> one literal same-row witness;                            NO LICENSE

relative weak mixing of the complete top sector
 -> centered release;                                       CONDITIONAL

proper-face productness
 -> relative weak mixing / no compact top secret;            FALSE ALGEBRAICALLY

failure of uniform Fejer
 -> approximate invariant sequence;                          PROVED

approximate invariant sequence in a mixing system
 -> nonzero invariant source vector or proper face;           FALSE

G_centered-four-row-cofinal-Fejer-fusion;                     OPEN

same gate + R-799/R-801
 -> E_d^inv=o_d(1);                                         CONDITIONAL

small E_d^inv
 -> some good adaptive next spacer;                          PROVED R-799

some good adaptive next spacer
 -> prescribed inherited packet/witness continues;           OPEN R-793

R-803
 -> universal multiple mixing or graph-origin counterexample; NOT OBTAINED.
```

## Frozen inputs

```text
r794_direct_adaptive_physical_diagonal_attack.md
r795_literal_graph_invariant_release_attack.md
r797_metastable_double_cesaro_fusion_attack.md
audit_r798_uniform_spectral_exclusion_graph_origin_hostile.md
r799_crossed_partition_gram_variance_attack.md
r801_crossed_partition_source_tensor_decay_audit.md
```
