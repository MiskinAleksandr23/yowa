# Independent adversarial audit of R676 and R677

Date: 2026-07-16 UTC.

Audited source files:

* `independent_mechanism_r676.md` and
  `verify_r676_independent_mechanism.py`;
* `independent_mechanism_r677.md` and
  `verify_r677_independent_mechanism.py`.

Comparison files:

* `ordered_interval_cuts_r252.md`;
* `simultaneous_cut_profiles_r593.md`;
* `independent_mechanism_r670.md`;
* `hellinger_kernel_dichotomy.md` (R117);
* `noise_semigroup_entropy_r183.md`;
* `orthogonal_face_information_amplification_r189.md`;
* `martingale_minimal_failure_r224.md`;
* `independent_mechanism_r669.md`.

The frozen source reports were not edited during this audit.  An independent
finite checker was added as `verify_audit_r676_r677.py`.

## 0. Verdict

### R676

The fair-sign extension, every cut/reanchoring sign, every pointwise
fusion identity, all four norm and weak-limit assertions, the Gram matrix,
and the three stress models are mathematically correct.  No signed-time or
endpoint case is lost.

The novelty classification is not correct.  The four bow-tie variables are
just two adjacent members of the simultaneous prefix flag and two adjacent
members of the simultaneous suffix flag from R593, reanchored at the common
interior role.  Equations (3.3)--(3.5) are immediate cancellation identities
for sign-valued versions of those already registered flags.  The role-
deleted diagonal is the individual summand already used in R670.  The
balanced four-vector Gram ledger is a local subledger of R593's balanced
all-cut matrix, whose pure-top parity stress is the same stress.

Accordingly, R676 must be scoped as a **duplicate algebraic corollary of
R593/R670**, not as a new mechanism family or new invariant.  Its proposed
“ordered flat-square decay lemma” is exactly the missing least-order
conclusion in bow-tie notation: every least-bad sign row automatically
satisfies all its hypotheses and `E(AD)` is the original bad correlation.

### R677

All pure-top likelihood formulas, the independent-increment counterexample,
the corrected affinity-drop compensator, its treatment of zero sets, and
the literal layered-Bernoulli graph realization are correct.  Its final
classification as a duplicate no-go is also correct.  R189 already contains
the exact base affinity

```text
(sqrt(1+c)+sqrt(1-c))/2,
```

R117 contains the relevant refinement monotonicity, and R224/R669 contain
the pure-top final-jump/moving-level obstruction.  R183 is an adjacent
coupled-noise entropy/KL no-go, but it does not itself use Hellinger
affinity; that comparison label should be tightened.

The primary R677 checker passes but its independent-increment section is
nearly tautological: it assigns `square_jump_sum=n*jump(c)` and checks that
same formula against itself.  The new independent checker explicitly
constructs the likelihood martingale on binary trees, includes `c=+-1`
zero branches, and verifies both the false square budget and the true
affinity compensator on additional non-product terminal likelihoods.

## 1. R676 fair-sign reduction and signed quantifiers

After selecting one of the finitely many chronological permutations, every
adjacent gap tends to infinity because the original minimum pairwise gap
does.  Translating or anchoring at any one selected time is valid for
positive and negative original integers.

For the randomized rounding, the phrase “iid uniform tracks” should say
explicitly “iid `Uniform[0,1]` tracks.”  With that convention,

```text
epsilon_i(x,omega)=1_{
 omega_(i,0)<=(1+f_i(x))/2}-1_{
 omega_(i,0)>(1+f_i(x))/2}
```

satisfies `E(epsilon_i|x)=f_i(x)`.  At arbitrary signed times, distinct role
indices use distinct independent tracks.  Conditioning on the base point
therefore gives

```text
E(product_(i in J) epsilon_i o R^(a_i) | x)
 =product_(i in J)f_i o T^(a_i),
```

with no separation assumption.  Integrating proves (1.4).  The Bernoulli
extension is all-orders mixing; products preserve every already known lower
mixing order, and the retained bad correlation proves that order `r` still
fails on the extension.  Thus this reduction is lossless.

## 2. R676 cut and fusion sign audit

Suppress `m` and write `g_q=s_(q+1)-s_q`.  Direct exponent calculation gives

```text
V^(g_q)Q_q
 =product_(j>q)V^(s_j-s_q)e_j,
```

so `P_q V^(g_q)Q_q` is the full row anchored at `s_q`.  Similarly,

```text
P_(q+1)=e_(q+1)V^(-g_q)P_q,
Q_(q-1)=e_qV^(g_q)Q_q.
```

Thus all signs in (2.2)--(2.4) are correct.

At an interior role `k`, the identifications with the old cut flags are

```text
A=P_k,
B=V^(-g_(k-1))P_(k-1),
C=Q_(k-1),
D=V^(g_k)Q_k.
```

All four are anchored at `s_k`.  Their role-incidence vectors over
`F_2` are respectively

```text
{j:j<=k}, {j:j<k}, {j:j>=k}, {j:j>k}.
```

Symmetric difference therefore proves pointwise

```text
AB=CD=e_k,
AD=BC=product_(j<r)V^(s_j-s_k)e_j,
AC=BD=product_(j!=k)V^(s_j-s_k)e_j.
```

No conjugation or inverse Koopman sign is missing.  The independent checker
verifies these identities for every sign vector through `r=9` and every
interior role.

## 3. R676 weak limits, norms, and Gram ledger

Each flag is sign-valued, hence has `L2` norm exactly one.

* Testing `A` against a fixed bounded `h` merges `h` with the role at the
  zero anchor.  There are `k+1<=r-1` separated clusters, with at least one
  remote centered singleton.
* Testing `B` adds the zero-time test cluster to its `k` negative-time
  centered roles.  Again there are `k+1<=r-1` clusters.
* The analogous counts for `C` and `D` are `r-k<=r-1`.

Lower-order mixing gives zero for every bounded test, and density of
`L-infinity` in `L2` plus the unit norm extends this to every `L2` test.
This proves ordinary weak convergence.  At `k=1` or `k=r-2`, the singleton
flags use only twofold mixing, so no endpoint is omitted.  For `r=3`, the
unique interior role is valid.

Taking expectations in the pointwise identities gives

```text
E(AB)=E(CD)=0,
E(AD)=E(BC)=c_m->rho,
E(AC)=E(BD)->0.
```

The last line is exactly order-`r-1` mixing after role `k` is deleted.  The
displayed Gram matrix and its eigenvalues `1+rho` and `1-rho`, each twice,
are correct.  Here `rho` is real because all witnesses are real; the phrase
about a complex `rho` is unnecessary and should be deleted.  Negative real
`rho` requires no repair—the same eigenvalue list already gives
`|rho|<=1`.

## 4. R676 stress audit

The pure-top law is a probability exactly for `|rho|<=1`.  Every proper
Walsh coefficient vanishes and its top coefficient is `rho`; the bow-tie
identities are pointwise, so the entire static ledger is realized.

For the literal Bernoulli construction, the first `r-1` translated readers
have singleton Walsh supports `{t_j}`.  The final translated reader has
support `{t_j:j<r-1}`.  Their full symmetric difference is empty, while the
symmetric difference of every nonempty proper subfamily is nonempty.  Thus
the full product is identically one and every proper moment is zero.  If
the same finite-radius readers are placed on a later shape whose internal
gaps exceed all reader diameters, their supports are disjoint and the full
moment is zero.  The model is correctly advertised as one-shape, not
persistent, provenance.

For the symmetric two-state Markov chain, write
`X_(n+1)=X_n Xi_(n+1)` with iid increments of mean
`lambda=2p-1`.  Cancelling repeated increments in an ordered product gives
zero for odd role count and

```text
lambda^[(t_1-t_0)+(t_3-t_2)+...]
```

for even role count.  This proves (4.3).  Primitive finite-state chains do
give uniform contraction for fixed-radius cylinder readers across a growing
gap, so the stated scope is sound.

## 5. R676 prior-art and strength classification

The following identifications leave no independent R676 lemma.

1. R252 already records that the same pure-top defect crosses every ordered
   interval cut and that a hard/noisy parity secret is compatible with all
   finite cut data.
2. R593 simultaneously keeps every prefix `P_a`, suffix `Q_a`, their exact
   nesting, their weak/profile behavior, and their whole cross-Gram matrix.
   In the balanced-sign case its matrix is `rho I`; the two nonzero crossed
   pairings in R676 are the diagonal entries at cuts `k` and `k-1`, while
   the deleted-role pairings are the adjacent off-diagonal zeros.
3. R670 already treats every role-deleted product
   `product_(j!=k)U^(n_j)f_j` and its profile/Bessel ledger.  R676's
   `H_(m,-k)` is precisely that object after reanchoring.

Multiplying two adjacent sign flags to recover the toggled role is a useful
type check, but it is a formal consequence of their incidence sets.  The
abstract parity law—already the sharp R593 balanced stress—satisfies the
pointwise identities.  Hence the identities add no restriction beyond the
registered family.

The successor statement in R676 assumes exactly the structure automatically
constructed from any hypothetical least-order failure and concludes that
its original full correlation vanishes.  It is therefore the target
induction step, not a lemma weaker than the target.

Mandatory scope repair: replace “new exact invariant” and “new exact
nonlinear compatibility” by “explicit pointwise sign corollary of the
R593/R670 all-cut ledger,” and mark R676 as a duplicate no-go.  It should
not receive a separate mechanism-family registry row.

## 6. R677 likelihood and moving-graph formulas

For

```text
nu_c(y)=2^(-r)(1+c product_i y_i),
```

summing over any missing coordinate kills the parity term.  Thus all proper
marginals are fair product and the top moment is `c`.  Relative to fair
product,

```text
L=1+c product_i y_i.
```

Conditioning on a strict prefix leaves at least one fair unrevealed sign, so
`L_k=1` for `k<r`.  At the last reveal,

```text
E(sqrt(L_r)-1)^2
 =2-sqrt(1+c)-sqrt(1-c)=:J(c).
```

The Taylor coefficient `J(c)=c^2/4+O(c^4)` and the endpoint bound
`J(c)<=2-sqrt(2)` are correct.

For a general finite row law `nu` and product of its one-role marginals
`pi`, let `L=dnu/dpi` and let `L_(r-1)` be its conditional expectation onto
the first `r-1` roles.  On histories with `L_(r-1)>0`, Bayes' formula gives

```text
L/L_(r-1)
 =d Law(Z|earlier roles)/d Law(Z).
```

On a zero history the `nu`-mass is zero and the ratio may be defined
arbitrarily.  In the balanced least-order application `pi` itself has full
support.  Sorting and anchoring the largest signed time changes no law, so
the moving-graph statement has the full arbitrary-signed quantifiers.

## 7. R677 false square budget and true affinity compensator

Let `epsilon_k` be iid fair and

```text
Z_k=1+c epsilon_k,
L_k=product_(j<=k)Z_j,
```

with `0<|c|<1`.  Then `E(Z_k)=1`, so `(L_k)` is a positive mean-one
martingale.  Independence gives

```text
E(sqrt(L_k)-sqrt(L_(k-1)))^2
 =E L_(k-1) E(sqrt(Z_k)-1)^2
 =J(c).
```

The proposed sum is therefore `N J(c)` and is unbounded.  This calculation
is exact.

For the corrected lemma, one should state explicitly either that `F_0` is
trivial or that `E(L_N|F_0)=1` almost surely.  Under that assumption,
conditional Jensen makes `sqrt(L_k)` a nonnegative supermartingale, hence

```text
sum_k(E sqrt(L_(k-1))-E sqrt(L_k))
 =1-E sqrt(L_N)<=1.
```

If `L_(k-1)=0` on an `F_(k-1)`-event, then
`E(L_k|F_(k-1))=0` there.  Nonnegativity forces `L_k=0` there almost surely.
Thus the ratio `R_k=L_k/L_(k-1)` can be assigned any value on that set and
the factor `sqrt(L_(k-1))` kills it.  On the positive set,

```text
E(sqrt(L_k)|F_(k-1))
 =sqrt(L_(k-1)) E(sqrt(R_k)|F_(k-1)),
```

which proves (5.5).  No hidden absolute-continuity assumption is needed.

For independent increments,

```text
E sqrt(L_k)=a(c)^k,
a(c)=(sqrt(1+c)+sqrt(1-c))/2,
```

so the valid affinity drops attenuate geometrically.  This exactly explains
why affinity telescoping cannot sum the moving row defects.

## 8. R677 literal graph stress

Use a stationary Bernoulli shift with iid site triples
`(A_n,B_n,C_n)`, where the first two layers are fair and
`E C_n=rho`.  For one chosen signed row, fixed coordinate offsets in three
role readers realize

```text
(Y_0,Y_1,Y_2)=(A_0,B_0,A_0B_0C_0).
```

Each `Y_i` is fair.  Every pair moment is zero and the top moment is
`E C_0=rho`; because the variables are signs, fair pairwise independence
follows.  Their full law is exactly `nu_rho`.  The product shift is
all-orders mixing.  Reader offsets depend on this one chosen row, so the
construction is correctly restricted to finite graph realizability.

The independent checker verifies the whole law for positive, negative,
zero, and endpoint `rho`.

## 9. R677 prior overlap

* R189 equation (4.3) is exactly the R677 one-row affinity
  `a(c)`.  R189's recursive face hypotheses even force affinity squaring,
  yet still do not give a fixed lower-order reader.
* R117 proves monotonicity of Hellinger affinity under refining finite
  partitions and its invariant-kernel decomposition.  The R677 affinity
  compensator is its elementary sequential likelihood form.
* R224 already identifies a least failed finite law as one pure highest
  Hoeffding/deletion jump and supplies a stronger fixed remote-tail
  envelope.
* R669 already records that fixed-shell paraproduct energy vanishes while
  the pure top jump can escape to moving levels.
* R183 is a closely related coupled-noise entropy/KL and zero-rate no-go,
  but a text search and its formulas show that it does not itself introduce
  Hellinger affinity.  Rename that bullet “coupled-noise information
  comparison”; do not cite R183 as direct provenance for Lemma 5.1.

Thus R677's final duplicate classification is mandatory and already stated
correctly.  Its only repairs are the `F_0` hypothesis, the R183 label, and a
non-tautological checker for (5.2)--(5.5).

## 10. Checker audit

Both primary checkers pass.  R676's checker genuinely verifies randomized
rounding on a rational grid, all bow-tie identities through `r=8`, a signed
unsorted Walsh shape, and exact Markov moments.  It is proportionate to the
claims.

R677's checker genuinely verifies the pure-top laws and one-row Hellinger
jump.  Its old square-budget regression, however, computes
`square_jump_sum=n*jump(c)` and immediately compares it to `n*jump(c)`; it
does not construct `L_k`.  The independent checker repairs this by:

1. explicitly constructing every level of the likelihood tree for
   `c in {-1,-3/5,1/4,1}`;
2. checking the martingale conditional means and every individual square
   jump;
3. checking affinity telescoping;
4. testing general terminal likelihood trees with entire zero subtrees;
5. checking formula (5.5) on every parent, including absorption at zero;
6. verifying the layered Bernoulli row law.

All three source/independent checkers pass.  Final audit classification:

```text
R676: mathematics PASS, novelty FAIL -> duplicate R593/R670 corollary.
R677: mathematics PASS, duplicate no-go classification PASS.
```
