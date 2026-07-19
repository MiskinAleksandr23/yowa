# R-854: hostile audit of the translated-recurrence release attack

## 0. Verdict

**ACCEPTED UNCHANGED / ALL-ANCHOR AND FANO QUANTIFIERS, HOMOGENEOUS
QUASIGROUP PIJ DICHOTOMY, EXACT OVERLAP THINNING, FIXED-GAP SPECTRAL
TRANSFER, REPEATED-GAP EXCLUSION, AND FIREWALL SCOPE ALL PASS.**

The frozen R-851 bundle survives the requested independent audit.  The
all-anchor rule is exactly one Koopman orbit of one approximation error; it
does not provide independent errors.  A fixed finite parent quantization can
make the limiting prediction error arbitrarily small, but need not make it
zero.  Prediction error tending to zero requires a deliberately diagonal
catalogue of quantizers.  R-851 states this distinction correctly, and its
Fano and union bounds have the right order of choices.

The homogeneous finite theorem is also valid.  In the limiting joining,
quasigroup division turns pairwise process independence into uniformity of
every supported block law.  Consistency then gives a common integer number
of right extensions, those integers decrease and stabilize, and the entropy
is `log r`.  At `r=1` the finite support graph consists only of cycles, so the
factor is a finite union of periodic trajectories.  Thus a nontrivial factor
of a mixing zero-entropy system cannot occur in this homogeneous subcase.

The directed-difference criterion for two exact row overlaps is an if and
only if.  Its quantitative window form is correct when, as needed for an
overlap circuit, a "window-overlap" means a distinct correspondence between
two row sites.  Two such correspondences force the two directed signatures
within `2(N_l+N_m)`.  The recursive thinning may include `0` in the finite
forbidden set, and then every `N_l=o(l)` is eventually too small.  Literal
cardinality of the intersection of two thickened integer intervals is not
what is asserted: one pair of overlapping intervals can of course contain
several integer points.  This is an interpretive clarification, not a repair
to any R-851 deduction.

Finally, both fixed-gap-difference formulas have the correct shifts and
conjugations.  The repeated-gap corollary uses exactly the alternatives
"constant nonzero translation" and "escaping translation"; it makes no
claim that an arbitrary lacunary sequence repeats a difference.  Anchor
translation advances both selector paths and never produces the internal
quarter-turn.  The iid example is mixing but positive entropy and realizes
only one chosen row, whereas the periodic example is zero entropy but not
mixing and has no scalar-power graph origin.  Neither is a counterexample.

Accordingly R-851 closes only the homogeneous quasigroup and recurrent-row
subcases.  The fully lacunary typed non-Latin Schmidt release, threefold
mixing, and the universal all-orders theorem remain open.

---

## 1. Frozen provenance and audit boundary

The audited primary manifest is
`translated_recurrence_release_r851.sha256`, whose SHA-256 is

```text
ad1332ba41b1710ff922e805ce050c4f86836ad06deb1d5ed14fb4416edf23f7.
```

It freezes

```text
cd78f6560f2b9d816f696426895ab46c1eda46377c13dfe21822f79882b44c7d
  r851_translated_recurrence_release_attack.md

73fd5c4c48d65e37dafefa0bc0d75003241f3dc01813a290bc589fec76bc31dd
  verify_r851_translated_recurrence_release_attack.py
```

and the four upstream artifacts listed in the primary manifest.  Both the
manifest and the primary checker pass unchanged.  R-854 edits no R-851
artifact.

The hypotheses retained from R-838 are important: `f` and the finite
Schmidt coefficient fields are bounded, `f` is nonzero and centered,
`F_j -> f` strongly in `L2`, and

```text
|a_j|, |b_j|, |b_j-a_j| -> infinity.                    (1.1)
```

Every conclusion audited below is conditional on that attained branch.

---

## 2. All anchors, finite quantizers, and Fano

With `U^n g=g compose T^n`, equivariance gives, for every integer `n`,

```text
F_(j,n)=v(T^(a_j+n)x,T^(b_j+n)x)=U^nF_j,
||F_(j,n)-U^nf||_2=||F_j-f||_2=epsilon_j.               (2.1)
```

Thus a finite anchor set `W` gives

```text
sum_(n in W)||F_(j,n)-U^nf||_2^2=|W|epsilon_j^2.        (2.2)
```

This is an identity, not an orthogonal sum.  All errors are translates of
the same error vector.  In particular, neither (2.2) nor ordinary mixing
allows a uniform estimate over a moving window of tests.

Let `P` be a finite continuity partition of the bounded range of `f`.
Choose `eta>0`, and quantize the bounded coefficient vectors finely enough
that the value of the fixed finite bilinear Schmidt polynomial changes by at
most `eta/2`.  Outside the `eta`-neighborhood of the partition boundary, a
wrong label therefore implies `|F_j-f|>=eta/2`.  Chebyshev gives

```text
p_j <=mu[dist(f,boundary P)<eta]+4epsilon_j^2/eta^2.    (2.3)
```

The exact order of quantifiers is

```text
for every delta>0
  there exist one eta and one fixed pair of finite parent quantizers
  such that limsup_j p_j<delta.                         (2.4)
```

It is not

```text
there exist fixed finite parent quantizers with p_j->0. (2.5)
```

To obtain an actual sequence `p_j->0`, take a countable nested catalogue,
choose the `m`-th quantizer after its error is below (say) `2^(-m)`, and let
`m=m(j)` tend to infinity slowly.  The quantizer then depends on the row.
Only after this diagonalization may one choose `N_j->infinity` slowly with
`N_jp_j->0`.

For fixed quantizers at a fixed row, stationarity gives the same error at
each coordinate.  Conditional subadditivity and single-letter Fano yield

```text
H(P(f)_W | Q_Phi_(a_j+W),Q_Psi_(b_j+W))
 <=|W|[h_2(p_j)+p_j log(q-1)].                          (2.6)
```

The union bound gives whole-block success at least `1-|W|p_j`.  If one also
wants the two parent blocks approximately independent, a second diagonal
choice is necessary: twofold mixing supplies independence for each fixed
window and fixed quantizer, but has no window-uniform rate.  R-851 explicitly
preserves this order and draws no entropy contradiction from it.

---

## 3. Homogeneous finite quasigroup PIJ

Take a joining limit of

```text
x -> (x,T^(a_j)x,T^(b_j)x).                             (3.1)
```

Every pair of complete projected processes has product law by (1.1) and
twofold mixing.  Approximate decoding at time zero passes to

```text
X_n=q(Y_n,Z_n) for every n                              (3.2)
```

almost surely: first obtain it at each fixed `n` by stationarity, then
intersect the countably many probability-one events.  All three process
laws agree because the same factor occurs in all three roles.

For length `N`, write `p(w)` for the common block law and `L_N` for its
support.  If `a,b` are supported and `c=q(a,b)` coordinatewise, quasigroup
division makes the two events

```text
{Y=a,Z=b}={Y=a,X=c}.                                   (3.3)
```

Pairwise independence therefore gives

```text
p(a)p(b)=p(a)p(c),                                     (3.4)
```

so `p(b)=p(c)`.  Given arbitrary `b,c in L_N`, independence of `Z` and `X`
makes `{Z=b,X=c}` positive; division supplies a supported `a` with
`q(a,b)=c`.  Hence every word in `L_N` has probability `1/M_N`, where
`M_N=|L_N|`.

If `e_N(w)` is the number of one-symbol right extensions of `w`, consistency
of the uniform laws gives

```text
1/M_N=e_N(w)/M_(N+1),
e_N(w)=r_N:=M_(N+1)/M_N.                               (3.5)
```

Thus `r_N` is the same positive integer for every supported `w`.  The
extensions after an `(N+1)`-word form a subset of the extensions after its
length-`N` suffix, so

```text
r_(N+1)<=r_N.                                          (3.6)
```

The positive integers stabilize at some `r`, and

```text
h=lim_N log M_N/N=log r.                               (3.7)
```

If `r>=2`, then `h>=log 2`.  If `r=1`, `M_N` is eventually constant and the
finite directed support graph has outdegree one.  Stationarity assigns
positive mass only to its recurrent vertices, hence only to cycles.  The
complete process is supported on finitely many periodic trajectories.  It
is a finite permutation factor, and mixing forces that factor to be a
singleton.  This verifies every step of Theorem 2.1.  The cancellation
fails for typed alphabets or a non-Latin coarse decoder, exactly as R-851
states.

---

## 4. Exact overlap criterion and quantitative thinning

For `S_j={0,a_j,b_j}`, put

```text
Delta_j=(S_j-S_j)\{0}.                                 (4.1)
```

If two translates have two distinct common sites, subtracting the two
alignment equations produces one common nonzero directed difference.
Conversely, if `p_1-p_2=q_1-q_2` with distinct `p_i in S_j` and distinct
`q_i in S_k`, translating `q_1` to `p_1` also translates `q_2` to `p_2`.
This proves the exact if-and-only-if in Lemma 3.1.

All six members of `Delta_j` escape every fixed finite set.  At stage `l`,
include `0` and all previously retained signature values in the forbidden
finite set, and choose `j_l` so that every new signature value is more than
`l` from that set.  Then

```text
dist(Delta_(j_l),Delta_(j_m))>l  for l>m,
min{|u|:u in Delta_(j_l)}>l.                            (4.2)
```

This is the slightly explicit version of R-851's recursion; adding `0`
costs nothing and is useful for windows.

Let the three sites at level `l` be thickened by radius `N_l`.  A center
correspondence `(p,q)` between translated levels `l,m` obeys

```text
|(translation)+(p-q)|<=N_l+N_m.                        (4.3)
```

Two correspondences using distinct centers on both sides imply

```text
|(p_1-p_2)-(q_1-q_2)|<=2(N_l+N_m).                     (4.4)
```

If a center is repeated on one side, (4.3) instead makes a nonzero member
of the other signature at most `2(N_l+N_m)`.  For `N_l=o(l)`, the right
side is eventually smaller than the bounds in (4.2), uniformly over every
late pair (and separately for one fixed early partner).  Hence no two-center
overlap circuit survives.

One wording boundary is worth freezing.  Thickened intervals from a single
center pair can share several integer points.  The quantitative conclusion
is about two distinct row-site correspondences, the object needed for a
diamond/circuit, not literal cardinality at most one for the intersection of
the unions of intervals.  R-851's phrase "two window-overlaps" has precisely
this circuit meaning in its surrounding paragraph.  No later conclusion
uses the stronger, false literal reading.

---

## 5. Fixed gap-difference spectral transfer

Write `d_j=b_j-a_j`, let `d_k-d_j=h` be fixed, and put `c=a_k-a_j`.  Then

```text
U^cF_j=v(T^(a_k)x,T^(b_k-h)x).                         (5.1)
```

Strong attainment on both rows, with no assumption on the moving `c`, gives

```text
<F_k,U^cF_j>-<f,U^cf> ->0.                             (5.2)
```

Expanding the first inner product gives a fixed two-time cluster at the
second parent:

```text
sum_(r,t) sigma_r sigma_t
 int phi_r conjugate(phi_t) at time a_k
     conjugate(psi_r) (U^(-h)psi_t) at time b_k.        (5.3)
```

Since `|d_k|->infinity`, ordinary twofold mixing separates those two fixed
cluster functions.  Orthonormality of the `phi` family kills `r!=t`, so

```text
int conjugate(f) U^c f
 ->sum_r sigma_r^2 int conjugate(psi_r)U^(-h)psi_r.    (5.4)
```

The signs in (5.1) and (5.4) agree: after first-parent alignment the old
second parent is at `b_k-h`.

Aligning second parents instead uses `c'=b_k-b_j=c+h`.  The shifted old
first parent is then at `a_k+h`.  The common `psi` integral gives
`delta_(r,t)`, leaving

```text
int conjugate(f) U^(c') f
 ->sum_r sigma_r^2 int phi_r conjugate(U^hphi_r).       (5.5)
```

Thus both formulas and both conjugations in Proposition 4.1 pass.

For `h=0` there is also the exact finite-row identity

```text
F_k=U^cF_j.                                            (5.6)
```

Given infinitely many late nonduplicate equal-gap pairs, pass either to a
constant value of bounded `c`, or to `|c|->infinity`.  A constant `c=0`
means exact duplicate shapes.  A constant nonzero `c` gives `U^cf=f`, which
is impossible for centered nonzero `f` under mixing.  An escaping `c` makes
`<f,U^cf>->0`, while (5.4) at `h=0` makes it tend to
`sum sigma_r^2=s`.  This proves exactly the repeated-gap corollary.

For fixed nonzero `h`, (5.4) is only a compatibility test: an escaping `c`
forces the displayed weighted `psi` coefficient to vanish, and a constant
`c` forces it to match the corresponding coefficient of `f`.  R-851 does
not assert that the coefficient is always nonzero or that some fixed `h`
must recur.

---

## 6. Adjacent phase and endpoint firewalls

In the balanced rank-two table

```text
v_0(i,j)=s(j-i),
v_1(i,j)=s(j-i-1),
v_0v_1=-(-1)^i(-1)^j.                                  (6.1)
```

Replacing an anchor `n` by `n+1` changes the selector values from
`(I_(n+a),J_(n+b))` to `(I_(n+1+a),J_(n+1+b))`.  It does not hold the
selectors fixed and replace `j-i` by `j-i-1`.  A scalar weighted trace at a
fixed time difference likewise cannot be upgraded to the packet equality
`U^(-h)H=R^TH`.  R-851 therefore neither obtains nor assumes the missing odd
phase.

The iid selector construction has the advertised exact scope.  Conditional
on the complete `I` path, the independent uniform `J` coordinates give an
iid fair `K` path with a conditional law independent of `I`; the symmetric
statement holds conditional on `J`.  It realizes one fixed pair `(a,b)` and
all of that row's anchor translates in a positive-entropy Bernoulli shift.
Changing `(a,b)` changes the root observable, so it is not an infinite
fixed-root graph-origin model.

The R-834 period-eight endpoint has zero entropy and exact complete coarse
privacy, but its selector shift is periodic and not mixing; it is not a
scalar-power graph realization.  The small-error Markov example is also
correct: any stationary joining of an ergodic fair Markov chain with a
constant path makes the latter invariant coordinate independent of the
chain, hence mismatch probability `1/2`.  These endpoints demonstrate a
rate/circuit obstruction only.  They construct no mixing zero-entropy
counterexample.

---

## 7. Audit ledger

```text
primary manifest and checker;                              PASS

all-anchor identity and finite-window error ledger;        PASS

fixed-quantizer versus diagonal-quantizer order;            PASS

Fano and union bounds;                                      PASS

complete-process joining and quasigroup cancellation;       PASS

uniform word support and common extension counts;           PASS

r_N monotonicity, entropy log r, r=1 periodicity;            PASS

exact double-overlap signature criterion;                   PASS

quantitative thinning of distinct center correspondences;   PASS

fixed-gap psi formula and conjugations;                      PASS

fixed-gap phi formula and conjugations;                      PASS

repeated nonduplicate gap exclusion;                         PASS

arbitrary gaps contain a fixed repeated difference;          FALSE

anchor translation produces adjacent quarter phase;          FALSE

iid firewall has zero entropy;                               FALSE

period-eight firewall is mixing;                             FALSE

mixing zero-entropy graph-origin counterexample;              NONE

G_graph-origin-Schmidt-cycle-release;                        OPEN

threefold and all-orders mixing theorem;                     OPEN.
```

The independent checker pins the frozen R-851 manifest and rechecks the
algebraic overlap equivalence, its quantitative window implication, both
fixed-gap contractions on complex orthonormal packets, the quasigroup
entropy endpoints, complete iid privacy, and the adjacent-phase table.  It
does not purport to prove the remaining same-one-`T` release.

