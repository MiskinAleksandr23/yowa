# R-086: tailored zero-entropy codings and the moving-window barrier

## 0. Verdict

After Pinsker localization, a least-order obstruction lives in a nontrivial
mixing zero-entropy factor.  It is tempting to choose a finite generator
*after seeing the bad separated tuple sequence*, arrange that the earliest
endpoint is decoded from a finite future window beginning at the first
remaining tuple site and lying wholly before the second remaining site, and
then regard that window together with the latter role as one cluster.

There are two independent obstructions.

1. **Even window placement has no universal rate-free theorem.**  In every
   nontrivial mixing zero-entropy system there are a nontrivial finite anchor
   partition `P`, remote cutoffs `a_m`, and gap lengths
   `g_m->infinity`, `g_m=o(m)`, such that for every fixed finite coding `Q`
   (including a generator chosen after the sequences),

   ```text
   (1/M) sum_(m<=M) I(P;Q^[a_m,a_m+g_m]) ->0.          (0.1)
   ```

   The cutoffs may be embedded as the first remaining sites of
   arbitrary-order pairwise-separated `r`-tuples whose immediately following
   gaps have length `g_m+1`.
   Consequently no fixed finite coding can reconstruct the anchor from all
   those fitted windows.  A subsequence on which the mutual information
   tends to zero is automatic.

   The proof uses only ordinary mixing and the exact identity

   ```text
   sum_m I(Y_m;Z)
    =TC(Y_1,...,Y_M)-TC(Y_1,...,Y_M|Z)
       +I((Y_1,...,Y_M);Z)
    <=TC(Y_1,...,Y_M)+H(Z).                            (0.2)
   ```

   The translates `Y_m=T^(a_m)P` are selected so that their total
   correlation is bounded, whereas the common normalized window
   `Z=Q^[0,g_M]` has entropy `o(g_M)=o(M)`.

2. **A fitted growing window is not a fixed mixing cluster.**  If
   `d_m` is a decoder supported on `Q^[a_m,a_m+ell_m]` and
   `d_m->f!=0` in `L^2`, then the normalized template

   ```text
   v_m=U^(-a_m)d_m
   ```

   is asymptotic to `U^(-a_m)f`.  Mixing makes it weakly null while its
   norm stays bounded away from zero.  Hence it escapes every `L^2`-compact
   set.  This remains true even if `ell_m<g_m` and the window is geometrically
   disjoint from every other tuple site.  A growing-diameter block is a
   moving observable, not one translate of a fixed observable; lower-order
   mixing is not uniform over it.

Exact Rokhlin and Alpern towers can solve every fixed finite-stage coding
problem.  Their safe-level errors are respectively

```text
tower complement + time span / height,
time span / height                                      (Alpern exact cover).
```

They give no fixed finite limiting code.  Passing from stage partitions
`Q_k` to one `Q` costs at least the block-length factor
`(ell_m+1)d(Q_k,Q)`.  The entropy obstruction (0.1) proves that, on the
displayed cutoffs, some alphabet, consistency, or block-stability cost must
fail; choosing taller towers cannot change that conclusion.

This does **not** assert that the tuples constructed for (0.1) carry bad
`r`-point correlations.  It refutes a universal geometry-only tailored-code
lemma derived from mixing, zero entropy, separation, and towers.  A theorem
using the special top-order defect to prove exceptional compressibility of
the actual bad cutoffs would be new.  Even such a theorem would still face
the second, compact-template obstruction.

Entropy may be taken in any fixed logarithmic base.  Write

```text
Q_n=T^(-n)Q,              Q^[a,b]=join_(n=a)^b Q_n,
Uf=f o T.                                                     (0.3)
```

## 1. Exact localized input and the proposed lemma

Let `r>=3` be a least failed order.  Pinsker localization gives a mixing
zero-entropy factor, fixed bounded observables `f_0,...,f_(r-1)`, and after
choosing one of finitely many order types,

```text
0=t_0^m<t_1^m<...<t_(r-1)^m,
min_i(t_(i+1)^m-t_i^m)->infinity,                    (1.1)

integral product_i U^(t_i^m)f_i ->delta!=0.          (1.2)
```

Originally signed times cause no loss: permute the roles together with
their times and subtract the least time.  The transformation is invertible,
and a common translation leaves every correlation unchanged.

Let `Q` be a finite generator of the zero-entropy factor.  For every fixed
cutoff `N`, the finite-process Rokhlin--Sinai entropy identity gives

```text
join_(n>=N)Q_n=join_(n in Z)Q_n.                     (1.3)
```

Thus a fixed `Q`-measurable anchor can be reconstructed from some finite
window `Q^[N,L]`.  The quantifiers are

```text
for every N and epsilon, there exists L=L(Q,N,epsilon). (1.4)
```

They do not compare `L-N` with the next gap in (1.1).

A useful tailored-window statement would have to say substantially more.
After choosing `Q` once, it would require errors `epsilon_m->0`, lengths
`ell_m<t_2^m-t_1^m` (or the analogous endpoint gap), and decoder functions

```text
d_m in L^2(Q^[t_1^m,t_1^m+ell_m]),
||d_m-f_0||_2<=epsilon_m.                            (1.5)
```

To invoke mixing of order `r-1`, it would also have to turn

```text
d_m=U^(t_1^m)v_m,
v_m in L^2(Q^[0,ell_m])                              (1.6)
```

into a fixed or `L^2`-precompact family of normalized templates.  Mere
containment of the support interval in one geometric gap does not provide
that last property.

The next two sections separately refute a universal version of (1.5) and
the proposed inference from (1.5) to fixed-cluster mixing.

## 2. Mixing creates an entropy-rich sparse time sequence

The following elementary selection is the source of the coding obstruction.

### Lemma 2.1 (near-independent translated anchors)

Let `T` be mixing and let `P` be a nontrivial finite partition.  Given any
positive summable sequence `epsilon_m` and any lower bounds `A_m->infinity`,
there are increasing integers `a_m>=A_m` such that

```text
H(T^(a_m)P | join_(j<m)T^(a_j)P)
 >=H(P)-epsilon_m.                                    (2.1)
```

Consequently

```text
H(join_(m=1)^M T^(a_m)P)
 >=M H(P)-sum_m epsilon_m,                            (2.2)

TC(T^(a_1)P,...,T^(a_M)P)
 <=sum_m epsilon_m.                                   (2.3)
```

Here total correlation of finite partitions means the sum of their
individual entropies minus the entropy of their join.

**Proof.**  Suppose `a_1,...,a_(m-1)` have been chosen and put

```text
R=join_(j<m)T^(a_j)P.                                 (2.4)
```

This is one fixed finite partition.  Mixing makes the joint atom law of
`R` and `T^nP` converge to the product atom law as `n->infinity`.  Entropy
is continuous on the corresponding finite probability simplex, so

```text
H(T^nP|R)->H(P).                                      (2.5)
```

Choose `n>=A_m` and larger than the preceding time so that the error is at
most `epsilon_m`.  The entropy chain rule gives (2.2), and subtracting it
from `sum_m H(T^(a_m)P)=M H(P)` gives (2.3).  QED.

Only twofold mixing is used: at the `m`-th step the entire previously chosen
join is frozen as one finite partition before the new translate escapes.
There is no density estimate for the selected `a_m`; its successive mixing
thresholds may grow arbitrarily fast.

## 3. A universal finite-code obstruction at slowly growing gaps

### Theorem 3.1 (tailored-window no-go)

Let `T` be a nontrivial mixing zero-entropy automorphism and let `P` be a
nontrivial finite partition.  Choose `a_m` from Lemma 2.1 with
`sum_m epsilon_m<infinity` and, for example,

```text
g_m=ceil(sqrt(m)),                 a_m>=m+g_m.         (3.1)
```

Then for every fixed finite partition `Q`, even if `Q` is chosen after the
two sequences,

```text
(1/M)sum_(m=1)^M I(P;Q^[a_m,a_m+g_m])->0.             (3.2)
```

The same conclusion holds for any increasing `g_m->infinity` with
`g_M=o(M)`, and for any subwindow or finite subalgebra contained in the
displayed window.

**Proof.**  Put

```text
Y_m=T^(a_m)P,                    Z_M=Q^[0,g_M].        (3.3)
```

Translation invariance of mutual information gives

```text
I(P;Q^[a_m,a_m+g_m])=I(Y_m;Q^[0,g_m])
                    <=I(Y_m;Z_M)          (m<=M).     (3.4)
```

For arbitrary finite random variables or partitions `Y_1,...,Y_M,Z`, define

```text
TC(Y|Z)=sum_m H(Y_m|Z)-H(Y_1,...,Y_M|Z)>=0.           (3.5)
```

Direct expansion gives the requested exact ledger

```text
sum_m I(Y_m;Z)
 =TC(Y_1,...,Y_M)-TC(Y_1,...,Y_M|Z)
    +I((Y_1,...,Y_M);Z)
 <=TC(Y_1,...,Y_M)+H(Z).                              (3.6)
```

Lemma 2.1 bounds the first term on the right uniformly in `M`.  Since the
ambient transformation has entropy zero, every fixed finite `Q` satisfies

```text
H(Z_M)=H(Q^[0,g_M])=o(g_M)=o(M).                      (3.7)
```

Sum (3.4), apply (3.6), and divide by `M`.  QED.

No uniformity over `Q` is needed.  The sequences `a_m,g_m` are fixed first;
for each finite coding selected afterward, its own zero-entropy limit in
(3.7) gives the contradiction.

### Corollary 3.2 (explicit vanishing subsequence)

For every fixed finite `Q`, there is an increasing sequence `m_k` such that

```text
I(P;Q^[a_(m_k),a_(m_k)+g_(m_k)])->0.                 (3.8)
```

Indeed, the summands in (3.2) are nonnegative, so for each `k` choose
`m_k>m_(k-1)` with the summand below `1/k`.  More strongly, for every
`eta>0` the proportion of `m<=M` for which the summand exceeds `eta` tends
to zero.

The extracted sequence may depend on `Q`.  Thus (3.8) does not rule out a
different, `Q`-dependent zero-density set of rows on which a decoder retains
positive information.  What (3.2) rules out is eventual decoding, or any
positive-density decoding guarantee, by one fixed finite code.  The
moving-template obstruction in Section 6 is the separate difficulty faced
even by such an exceptional fitted decoder.

If `P={A,A^c}` is binary and `q=1_A-mu(A)`, conditional Pinsker gives, in
natural-log units,

```text
I(P;G)>=2||E(q|G)||_2^2.                              (3.9)
```

Hence along a further sequence as in (3.8), every bounded decoder in the
gap has vanishing covariance with the fixed anchor.  In particular neither
full symbol reconstruction nor a fixed positive endpoint prediction can
hold on all sufficiently large rows.

The theorem applies in a concrete mixing zero-entropy model, for example a
restricted-growth staircase rank-one automorphism.  Choose any nontrivial
two-set partition `P`; the cutoffs are obtained recursively from its actual
mixing thresholds.  Thus this is an obstruction inside a genuine standard
mixing zero-entropy probability system, not a finite periodic audit.

## 4. Embedding the obstruction in separated `r`-tuple geometry

Fix arbitrary `r>=3`.  With `a_m,g_m` from Theorem 3.1 define

```text
t_0^m=0,
t_i^m=a_m+(i-1)(g_m+1),         1<=i<=r-1.            (4.1)
```

Then

```text
min_(i<j)|t_i^m-t_j^m|=min(a_m,g_m+1)->infinity.      (4.2)
```

The complete gap immediately following the cutoff site `t_1^m` is

```text
[t_1^m,t_2^m)=[a_m,a_m+g_m+1),                       (4.3)
```

so every future decoder window genuinely contained in that gap is covered
by Theorem 3.1.  Fixed cylinder radii cause no issue: replace `g_m` in
(4.1) by `4g_m`, reserve the middle half for the decoder, and use the same
proof because `4g_M=o(M)`.  All other adjacent gaps may likewise be enlarged
by fixed multiples without changing the entropy estimate.

For a prescribed arbitrary ordering of roles, apply the inverse permutation
to (4.1).  For signed times, either translate the whole tuple by an arbitrary
integer or reflect it through zero.  Reflection replaces `T` by `T^(-1)`,
which is again mixing and zero entropy, and proves the identical past-window
statement.  More generally, start with an arbitrary signed tuple, select one
of its finitely many order types, subtract its least time, and carry the
roles with the ordering.  No step assumes that the original times were
nonnegative.

The construction (4.1) is **not claimed to be a bad `r`-correlation
sequence**.  It proves that mixing, zero entropy, pairwise separation, and
the freedom to tailor a finite generator do not imply the desired window
placement.  A result valid only for the actual least-order bad sequence
would have to extract a new entropy restriction from its pure top-order
defect.

## 5. Exact finite-stage tower and coding ledger

The negative theorem is consistent with the enormous freedom available at
each fixed finite stage.

### 5.1 Every finite list can be coded exactly

For one cutoff `a_m`, the stage-dependent finite partition

```text
Q_m=T^(a_m)P                                           (5.1)
```

satisfies `T^(-a_m)Q_m=P`; one remote symbol decodes the anchor exactly.
For finitely many cutoffs `a_1,...,a_K`, the finite partition

```text
Q^(K)=join_(m=1)^K T^(a_m)P                           (5.2)
```

does the same simultaneously.  Its alphabet and entropy can grow with `K`.
Theorem 3.1 says that these finite joins cannot be replaced by one fixed
finite partition whose short windows work for every `m`.

This also exposes why a bare appeal to the finite-generator theorem is
insufficient.  Krieger supplies one finite generator because the **time
rate** is zero; it does not bound the entropy of the sparse join (5.2),
which Lemma 2.1 makes essentially `K H(P)`.

### 5.2 Rokhlin and Alpern safe-level errors

Let an ordinary Rokhlin tower of height `H` cover mass at least `1-eta`.
For any coding rule whose source and target coordinates lie in an interval
of span `M<H`, only the tower complement and the top `M` levels are unsafe.
Their mass is at most

```text
eta+M/H.                                               (5.3)
```

Refining the base by the finite `P`-name makes all source symbols constant
on each refined subcolumn, so an arbitrary finite source-to-target label
assignment can be installed exactly on the safe levels.  This proves a
genuine finite-stage coding lemma with the error (5.3); no mixing rate is
used.

An Alpern tower with column heights `H` and `H+1` covers the whole space.
The mass of the top `M` levels of the two columns is at most

```text
M(mu(B_H)+mu(B_(H+1)))<=M/H.                          (5.4)
```

Thus the exact-cover version removes `eta` but retains `M/H`.  Choosing
`H>>M/epsilon` solves any one finite coding problem.  It says nothing about
compatibility of the label partitions as the list of cutoffs grows.

### 5.3 Passing to one partition costs the decoder length

For two equally labelled finite partitions put

```text
d(Q,R)=mu({Q-name at zero differs from R-name at zero}). (5.5)
```

A union bound gives

```text
mu({Q^[0,L]-name differs from R^[0,L]-name})
 <=(L+1)d(Q,R).                                       (5.6)
```

Hence every bounded decoder of that block changes in `L^1` by at most a
constant times `(L+1)d(Q,R)`.  If a nested tower construction produces
stage partitions `Q_k` and claims a fixed limit `Q`, preservation of a
stage-`m` decoder requires at least

```text
(ell_m+1)d(Q_k,Q)->0                                  (5.7)
```

at the stage at which that decoder is certified.  With successive
modifications `delta_k=d(Q_(k+1),Q_k)`, the direct sufficient ledger is

```text
(ell_m+1)sum_(k>m)delta_k->0.                         (5.8)
```

Tower height can make (5.3) or (5.4) arbitrarily small for each fixed `m`.
It cannot force (5.8) while also installing all the entropy-rich delay
constraints of Theorem 3.1.  If it did, the limiting finite `Q` would
contradict (3.2).  Therefore any such attempted construction must lose a
fixed alphabet, make non-summably large label changes at the relevant block
scale, or let the decoder window exceed the prescribed gap.

If the transformation itself is also changed in a cutting-and-stacking
construction, uniform distance `d_u(S,T)=delta` adds the independent exact
cost

```text
mu({S^n!=T^n})<=|n|delta.                             (5.9)
```

A code involving times through `a_m+ell_m` then requires the corresponding
span times the tail transformation error to vanish.  The present obstruction
already holds for one fixed transformation, so allowing this extra moving
object cannot repair it without another preservation theorem.

## 6. Why even a successfully fitted window does not reduce order

The second obstruction is universal and does not depend on the special
cutoffs in Theorem 3.1.

### Proposition 6.1 (normalized decoder escape)

Let `T` be mixing, `a_m->infinity`, and let `f in L^2_0` be nonzero.  Suppose
bounded functions `d_m` satisfy

```text
||d_m-f||_2->0,
d_m in L^2(Q^[a_m,a_m+ell_m])                         (6.1)
```

for some fixed finite `Q` and arbitrary finite `ell_m`.  Put

```text
v_m=U^(-a_m)d_m in L^2(Q^[0,ell_m]).                  (6.2)
```

Then

```text
||v_m-U^(-a_m)f||_2->0,
v_m weakly ->0,
||v_m||_2->||f||_2>0.                                (6.3)
```

In particular `(v_m)` has no norm-convergent subsequence and is contained
in no `L^2`-compact set.

**Proof.**  The first assertion follows by unitarity.  Mixing gives
`U^(-a_m)f->0` weakly for centered `f`, and the norm is invariant.  The
approximation transfers both facts to `v_m`.  A relatively compact sequence
which converges weakly to zero has a norm-convergent subsequence with limit
zero, contradicting the positive norm limit.  QED.

For every fixed `L`, the unit ball of `L^2(Q^[0,L])` is finite-dimensional
and compact, so Proposition 6.1 also gives the familiar exact consequence

```text
||E(f|Q^[a_m,a_m+L])||_2->0.                          (6.4)
```

Thus every successful remote decoder must have unbounded normalized
complexity.  If the homogeneous reduction makes the next role `f_1` a sign,
multiplication by `f_1` is an `L^2` isometry, so `(v_m f_1)` is equally
noncompact.  The intended combined observable at the first remaining tuple
site is still moving.

Geometric fitting does not alter this calculation.  Even if

```text
ell_m<t_2^m-t_1^m                                    (6.5)
```

and the block meets no other tuple site, its diameter and Boolean rule vary
with `m`.  In the definition of multiple mixing, one may group a **fixed**
finite block and translate it; one may not replace it by an arbitrary
moving algebra whose diameter is merely smaller than the inter-cluster gap.
Doing so would assert precisely the unavailable uniform moving-block mixing.

### Concrete moving-window obstruction

Take a restricted-growth staircase mixing zero-entropy transformation, a
finite generator `Q`, and a bounded nonzero centered `Q`-measurable function
`S` (for example a centered atom indicator).  For any prescribed
`a_m->infinity`, (1.3) supplies finite `ell_m` and

```text
d_m=E(S|Q^[a_m,a_m+ell_m]),
||d_m-S||_2->0.                                       (6.6)
```

Now choose an ordered separated tuple after these lengths, for example

```text
0,
a_m,
a_m+ell_m+m,
a_m+ell_m+2m,... .                                   (6.7)
```

after first ensuring `a_m>=m`.  The decoder window fits before the next
site with a margin tending to infinity, yet

```text
<S,U^(a_m)v_m>->||S||_2^2                             (6.8)
```

for the moving `v_m` in (6.2).  This is an actual mixing zero-entropy system
with fitted remote blocks that remain maximally correlated with a fixed
anchor.  It directly falsifies the inference

```text
window fits inside a large gap  =>  treat it as one fixed mixing cluster.
```

The tuples (6.7), like those in Section 4, are a coding/uniformity audit and
are not asserted to be least-order bad tuples.

## 7. Translating one row to many common origins does not add density

Stationarity puts every translate of one bad finite row shape into the
process.  One might translate the same row to many origins, apply the
information bound (0.2) to their anchors, and hope that their decoder
windows occupy one interval of sublinear entropy.

There are two incompatible normalizations.

1. **Normalize every decoder window separately.**  Translating the row by
   `q` and then shifting its window `[q+a,q+a+ell]` back to `[0,ell]`
   sends its anchor to the same partition `T^aP`, independent of `q`.
   The putative many anchors collapse to one variable, so (0.2) has no
   extensive left side.
2. **Keep the different anchors in one probability diagram.**  Choose
   origins `q_1,...,q_K` so that `T^(q_j)P` are nearly independent.  Their
   decoder windows remain at the different translates
   `q_j+[a,a+ell]`; their union may have span as large as the last recursively
   chosen mixing threshold.

The exact information budget makes the tradeoff transparent.  Let `Y_j` be
the `K` translated anchor names and let `Z` be the joint name of the union of
all decoder windows.  If every translated decoder retains at least `delta`
information, then each individual decoder algebra is contained in `Z`, so
data processing and the exact total-correlation identity give

```text
K delta <=sum_(j=1)^K I(Y_j;Z)
        = TC(Y_1,...,Y_K)-TC(Y_1,...,Y_K|Z)
            +I((Y_1,...,Y_K);Z)
        <=TC(Y_1,...,Y_K)+H(Z).                       (7.1)
```

Sparse recursive selection can make `TC(Y_1,...,Y_K)=o(K)`, but then (7.1)
merely forces the widely scattered union name to have linear entropy.  This
is compatible with zero Kolmogorov--Sinai entropy because its containing
interval may have superlinear, or completely uncontrolled, span.  Dense
selection would put the union in an interval of length `O(K)` and hence give
`H(Z)=o(K)`, but qualitative mixing supplies no `o(K)` bound on the total
correlation of that growing dense anchor family.  The two needed estimates
are therefore never obtained simultaneously by the proposed replication.

For every fixed `K`, ordinary mixing does allow the origins in the second
case to be selected recursively: freeze the join of the first `K-1` finite
blocks and send the next one far away.  It supplies no bound on the span
`S_K` of those origins.  Zero entropy gives only

```text
H(Q^[min window,max window])=o(S_K),                  (7.2)
```

which need not be `o(K)`.  The recursive thresholds may make `K/S_K` tend
to zero faster than any prescribed rate.  Sparse window blocks can moreover
carry positive sequence entropy even when the contiguous entropy rate is
zero.

If instead one insists that `K` origins lie at positive density in a long
interval so that the union window entropy might be `o(K)`, qualitative
mixing does not give near-independence of the growing anchor family.  At a
least failed order, lower-order mixing gives product laws for fewer than `r`
fixed whole-row blocks, only a bounded amount of information.  Pairwise
independence for many anchors guarantees only a logarithmic joint-entropy
lower bound, and finite linear examples attain that scale; it does not
substitute for the linear entropy needed in (0.2).

Thus replicated common origins do not bypass Theorem 3.1.  A positive route
would require a new **density-controlled selection lemma**: linearly many
near-independent anchors in an orbit interval whose length is comparable to
their number, together with decoder windows of controlled union entropy.
Ordinary qualitative mixing supplies no such density or growing-order
factorization.  Proving it for the actual bad rows would be a new substantive
lemma, not an Alpern-tower bookkeeping consequence.

## 8. Fixed observables, uniform approximation, and endpoint symmetry

Choosing `Q` after the tuple sequence does not make the original witnesses
move.  If `Q` is a generator, approximate each fixed `f_i` once by a fixed
`Q^[-R,R]`-measurable function `g_i`.  For bounded witnesses,

```text
|integral product_i U^(n_i)f_i
  -integral product_i U^(n_i)g_i|
 <=sum_i ||f_i-g_i||_1 product_(j!=i)M_j.             (8.1)
```

The bound is uniform over every signed time tuple.  A fixed radius `R` only
shrinks each diverging gap by `2R`, so it causes no geometric problem.
What cannot be fixed uniformly is the later decoder window and its Boolean
rule.

The latest endpoint has the exact reflected statement.  Apply all results
to `T^(-1)`, or translate the latest time to zero and use a window in the
remote past.  An interior role uses two exterior windows; their union has
moving diameters on both sides and is even less like one fixed block.  The
finite number of role orderings is handled before selecting the subsequence,
and a common translation retains all originally negative times.

## 9. Exact scope and reopening condition

The fully quantified conclusions are:

1. no finite generator theorem, zero-entropy identity, Rokhlin tower, or
   Alpern exact tower gives a universal comparison between decoder length
   and prescribed tuple gaps;
2. Theorem 3.1 supplies an explicit family of separated geometries on which
   every fixed finite coding fails on a density-one set of rows in the
   mutual-information sense;
3. even on geometries for which a decoder does fit, Proposition 6.1 makes
   its normalized template noncompact, so lower-order mixing cannot use it
   as a fixed cluster;
4. translating the same row to many origins trades entropy independence for
   uncontrolled spatial density and does not repair either gap.

Theorem 3.1 is deliberately a geometry/coding obstruction, not a construction
of a bad multiple-mixing sequence.  The remaining possible statement would
have to use the actual pure top-order defect to prove that its cutoffs avoid
the entropy-rich behavior of Lemma 2.1 and admit unusually efficient coding.
It would then still need a uniform moving-block mixing theorem or a compact
normalized decoder to lower the order.  Either addition combines directly
with the established least-order predictor and is theorem-strength.

The tailored-zero-entropy-coding route is therefore blocked.  Reopen it only
with a defect-specific density/compressibility theorem and a fixed-template
conclusion; a taller tower, a generator chosen after the sequence, or a
window whose length is merely smaller than the next gap does not suffice.
