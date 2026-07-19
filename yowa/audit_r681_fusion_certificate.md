# Independent audit of R-681 — fusion, certificates, and far readers

## 0. Verdict

I audited `fusion_certificate_r681.md` independently of its primary checker.
After the limited precision repairs listed in Section 8 below, every proved
statement in the package is valid with its stated scope.  In particular:

* the fixed-name singular mass is only `gamma`, with `0<rho<=gamma<=s`;
* the stopped-tree bound has the factor `1/2` and the finite sum of maximal
  proper-face total-variation errors exactly as written;
* randomization introduces neither a leaf-count factor into that bound nor
  an invalid Jensen reversal into the separate positive-leaf bound;
* the hard parity signed rank and positive cover are exactly
  `2^L` and `2^((r-1)L)`;
* redirection is exact under the graph law and is asymptotically faithful
  under the independent law for positive, negative, and interlaced rows by
  twofold mixing alone; and
* the redirection radius is the moving quantity `|t_(k,m)-t_(j,m)|+R`.

The package does not prove a role deletion at bounded radius and does not
prove an order drop.  Nothing in this audit promotes it to the target
theorem.

Throughout this audit, total variation means

```text
d_TV(P,Q)=sup_A |P(A)-Q(A)|=(1/2)||P-Q||_1.
```

## 1. Finite-name localization and invariant decomposition

### 1.1 Detecting one cluster with one finite partition

Let `lambda` be a nonproduct ordinary cluster of the graph joinings.  There
are measurable coordinate sets `B_1,...,B_r` for which

```text
rho=|lambda(product_i B_i)-product_i mu(B_i)|>0.
```

The common finite refinement of the two-set partitions
`{B_i,B_i^c}` is one finite partition `P`.  Its zero-name coordinate
therefore retains the same defect.  This step neither assumes a finite
generator nor lets the partition move with the graph row.

For each role, the complete `P`-name map is equivariant.  Its one-role law
`nu` is a mixing factor of `T`.  Consequently the diagonal shift on
`Q=nu^(tensor r)` is ergodic: mixing first proves this on product
rectangles, and the monotone-class extension gives it on the product sigma
field.

### 1.2 The Lebesgue decomposition survives the factor correctly

Write the Lebesgue decomposition of the pushed cluster as

```text
lambdabar=f Q+tau,              tau perpendicular Q.
```

The diagonal shift is invertible.  Pushing the two summands by it preserves
absolute continuity and singularity.  Uniqueness of Lebesgue decomposition
therefore makes both summands invariant.  Hence `f` is invariant under the
ergodic product shift and is constant.  Normalizing the singular part gives

```text
lambdabar=(1-gamma)Q+gamma sigma,
sigma perpendicular Q.
```

If `gamma=0`, this formula would give `lambdabar=Q`, contradicting the
retained defect; thus `gamma>0`.  Since `sigma` and `Q` are mutually
singular,

```text
d_TV(lambdabar,Q)=gamma,
rho<=gamma.
```

Every maximal proper marginal of `lambdabar` is the corresponding product
marginal by the least-failed-order hypothesis.  Taking such a marginal in
the mixture and using `gamma>0` gives `sigma_I=Q_I`.  No inference from
pairwise independence to joint independence occurs here.

If the full cluster has singular weight `s` relative to `mu^r`, total
variation and singular mass can be lost under a factor, but cannot be
created; hence `gamma<=s`.  Equality is justified only when the name map is
an isomorphism modulo null sets.  A generating finite partition has that
property simultaneously in all coordinates because every joining has
one-coordinate marginals `mu`.  The report correctly makes this equality
conditional.

### 1.3 Cylinder carrier and the slow diagonal

Choose a `Q`-null and `sigma`-conull carrier `S`, and let `F_q` be increasing
finite cylinder sigma fields.  For

```text
h_q=E_(Q+sigma)(1_S|F_q),       A_q={h_q>1/2},
```

martingale convergence gives `h_q->1_S` in `L1(Q+sigma)`.  On
`A_q symmetric_difference S`, the pointwise error is at least `1/2`, so

```text
Q(A_q)->0,       sigma(A_q)->1,
lambdabar(A_q)->gamma.
```

Each fixed `A_q` is a finite union of role rectangles, so ordinary graph
joining convergence applies to it.  It does not apply uniformly in `q`.
The repaired choice `M_q>=q`, `M_q` strictly increasing, and

```text
q(m)=max{q:M_q<=m}
```

ensures both `q(m)->infinity` and the legal order of limits.  This proves the
moving indicator sequence without inserting a growing block into a fixed
mixing limit.

## 2. Audit of the fusion-certificate-radius inequality

The randomized algorithm must use an external seed with the same law under
`P_m` and `Q`, independent of the input, and stop after finitely many
queries almost surely under both laws.  Those hypotheses are now explicit.

For `0<=F_m,Z_m<=1`, direct triangle inequality gives

```text
|E_(P_m)F_m^2-E_QF_m^2|
 <=epsilon_m+|E_(P_m)Z_m-E_QZ_m|.
```

The last expectation gap is at most the total variation of the two output
laws.  R-680 partitions every stopped path outside

```text
H_m union {C_m>R}
```

according to the least omitted role.  For a fixed omitted role `i`, the
surviving stopped output is a common sub-Markov kernel of the fixed
`(-i)` radius-`R` block.  Total-variation contraction bounds this entire
class of paths by `delta_(m,-i)(R)`; no summation over leaves is needed.
The discarded sublaws contribute half the sum of their masses.  Thus

```text
g_m<=epsilon_m+(h_m+t_(m,R))/2
                 +sum_i delta_(m,-i)(R).
```

I checked the constants against all deterministic stopped trees on three
binary one-symbol roles; Section 7 records the finite models.

At a least failed order, each face error tends to zero only for fixed `R`.
The report keeps that quantifier.  Rearranging first at fixed `R`, taking
`m->infinity`, and only then using uniform radius tightness proves

```text
liminf h_m>=2 gamma.
```

Without uniform tightness the valid conclusion is instead the fixed-cutoff
tail lower bound.  No claim for `R=R_m->infinity` is made.

For exact proper-product marginals and one fixed almost-surely finite tree,
`C<infinity` almost surely under both laws, so its two radius-tail
probabilities vanish as `R->infinity`.  This validates the exact-PI version.

## 3. Positive rectangles and randomized leaves

For a role rectangle `R=product_i B_i`, write `p_i=nu_i(B_i)` and
`q=product_i p_i`.  Since `R` is contained in every maximal proper-face
rectangle,

```text
Lambda(R)<=min_k product_(i!=k)p_i.
```

The product of the `r` quantities on the right is `q^(r-1)`, proving

```text
Lambda(R)^r<=Q(R)^(r-1),
```

including all zero-mass cases.  For a disjoint union of at most `L`
rectangles, Holder gives the factor `L^(1/r)`.

For a fixed random seed, accepting leaves are disjoint rectangles.  If
`alpha_Lambda(u),alpha_Q(u)` are their masses, then

```text
alpha_Lambda(u)
 <=L^(1/r)alpha_Q(u)^((r-1)/r).
```

Integration and concavity, in the correct direction, give

```text
E alpha_Q(u)^((r-1)/r)
 <=(E alpha_Q(u))^((r-1)/r).
```

Therefore the same bound holds for randomized acceptance probabilities.
The robust version follows from

```text
alpha_Lambda>=Lambda(A)-e_Lambda,
alpha_Q<=Q(A)+e_Q.
```

The report now defines the errors as probabilities of disagreement with
`1_A` and specifies the zero-denominator convention.  The logarithmic
depth/radius formula now states `a>=2`, as required for `log a`, and
restricts the displayed quotient to `Q(A)>0`; the zero-mass finite-block
case is vacuous by the rectangle bound.

This ledger controls positive accepting leaves.  It does not turn a
full-role rectangle into a proper-role rectangle, and its growth conclusion
does not supply radius tightness.

## 4. Marked redirection for arbitrary signed rows

For any distinct roles `j,k`, any integer offset `u`, and
`d_m=t_(k,m)-t_(j,m)`, the graph addresses satisfy the literal identity

```text
t_(j,m)+d_m+u=t_(k,m)+u.
```

It is unaffected by common translation, signs, chronological order, or
interlacing of the roots.  Replacing the `k` block by the shifted `j` block
therefore preserves the graph-law classifier pointwise.

Under `Q`, the original `j,k` blocks are independent copies of the same
stationary block.  The redirected pair consists of two blocks in one copy,
separated by `d_m`.  All other roles stay independent of this copy.
Hence data processing gives exactly

```text
|Q(Atilde_m)-Q(A)|<=beta_R(d_m).
```

Twofold mixing is sufficient for `beta_R(d)->0` as `|d|->infinity`:
for each pair of block atoms it is precisely a two-set correlation limit,
and there are finitely many atom pairs.  This works for `d->+infinity` and
`d->-infinity`; invertibility is what makes the signed formulation legal.
No higher-order mixing is used in this comparison.

The redirected full truth-table makes the same number of request
occurrences; caching coincidences can only reduce the number of distinct
queries.  Its far block contains offsets `d_m-R,...,d_m+R`, so the maximum
absolute offset is exactly

```text
|d_m|+R.
```

Pairwise separation gives `|d_m|->infinity`.  For a moving cylinder
`A_(q(m))`, one must again fix `q`, take `m`, and only then select a slow
diagonal that controls both graph convergence and `beta_(R_q)(d_m)`.  The
report does so.  The result is an exact proper-role compiler with a
non-tight, not a fixed, reader.

## 5. Hard parity ledger

Let each role alphabet be `Omega_i={-1,1}^L` and let

```text
A_L={product_i x_i(ell)=1 for every 0<=ell<L}.
```

Under independent product measure, each time constraint has probability
`1/2`, so `Q(A_L)=2^(-L)`.  Under the parity joining it has mass one.

The Fourier expansion has the `2^L` distinct characters

```text
2^(-L) sum_(S subseteq[L]) product_i chi_S(x_i),
```

which gives signed tensor rank at most `2^L`.  Flattening the first role
against the remaining roles yields a matrix whose remote columns are
standard basis vectors and contain every one of the `2^L` basis vectors.
Its matrix rank is `2^L`, giving the matching lower bound for tensor rank.

If a nonempty positive role rectangle lies inside `A_L`, fix one point in
all roles except role `i`.  The parity equations uniquely determine the
entire word in role `i`; therefore every factor of the rectangle is a
singleton.  Since the support has `2^((r-1)L)` points, its positive
rectangle cover is exactly that number.  This also shows that the leaf
bound is attained with equality.

On an accepting input, leaving any one of the `rL` bits unread allows that
bit to be flipped, producing a rejection; hence the one-certificate and
worst deterministic depth are `rL`.  A failed time is certified by its `r`
bits, and fewer than `r` bits cannot force any time parity, so the
zero-certificate complexity is exactly `r`.  Indexing the sites by
`0,...,L-1` makes the direct radius exactly `L-1`.

The soft parity tail uses i.i.d. full-order signs of mean `|rho|`.  The
stated binomial masses are exact, and Hoeffding with deviation
`|rho|/2` for variables in `[-1,1]` gives the exponent
`exp(-L rho^2/8)` on both sides.  This stress model has exact proper-process
product marginals but is not asserted to be an off-diagonal cluster.

## 6. Indicator-function and quantifier audit

Rewriting the package without operator language gives the following exact
chain:

1. a nonproduct graph cluster differs from product on a fixed rectangle;
2. one fixed finite name retains a positive defect `rho`;
3. invariant Lebesgue decomposition in that name factor yields singular
   mass `gamma>=rho`;
4. finite cylinder indicators `1_(A_q)` converge to a singular carrier;
5. a slow diagonal gives
   `Q(A_(q(m)))->0` and `P_m(A_(q(m)))->gamma`;
6. any bounded stopped output testing these indicators pays the gap through
   testing error, full-role paths, fixed-radius face error, or radius tail;
7. lower-order mixing removes only the fixed-radius face errors; and
8. marked redirection removes a role only by shifting the reader by one
   diverging row gap.

Every limiting use is ordinary.  Negative roots are retained.  Common
translation is used only as an exact invariance of graph laws.  No Cesaro,
density-one, ultrafilter, or rate-of-mixing conclusion enters the chain.

## 7. Independent finite countermodel search

`verify_audit_r681_fusion_certificate.py` does not import the primary
verifier.  It performs the following exact tests with `fractions.Fraction`.

1. For binary pure-top laws

   ```text
   P_rho(x)=2^(-r)(1+rho product_i x_i),
   ```

   it checks every role rectangle for `r=3,4` and
   `rho in {-1,-3/5,0,2/3,1}`, after independently checking every maximal
   proper marginal.

2. It enumerates all binary three-role events supplied as disjoint unions
   of at most two nonempty rectangles, plus the empty accept event; checks
   the deterministic leaf inequality; checks its robust classification
   form against all `256` target events; and tests thousands of rational
   random-seed mixtures.  This specifically attempts to falsify the Jensen
   step.

3. It recursively enumerates all distinct output/full-reveal behaviours of
   deterministic stopped binary trees on three one-symbol roles, including
   branch-dependent query order and early stopping.  It checks the factor `1/2` bound against four exact
   PI laws and against the approximate-PI law

   ```text
   (3/4)P_(1/2)+(1/4)delta_(-1,1,-1),
   ```

   charging its three pair-face total variations.  It also checks rational
   randomized mixtures of trees.

4. For hard parity with `(r,L)=(3,1),(3,2),(4,1),(4,2)`, it exhausts every
   nonempty role rectangle, verifies that each support rectangle is a
   singleton, counts the support, and computes the flattening rank by exact
   Gaussian elimination.

5. For the stationary two-state Markov chain with stay probability `3/4`,
   it computes the exact joint law of two radius-`R` blocks at arbitrary
   signed gap `d`.  For `|d|>2R`, it verifies

   ```text
   beta_R(d)=2^(-(abs(d)-2R+1)),
   ```

   its symmetry in the sign of `d`, and data processing for a nonlinear
   block classifier.  It separately checks address identities for signed
   and interlaced root tuples.

6. A finite factor model checks that singular weight can decrease under a
   noninjective name factor, while an injective/sufficient factor would
   retain it.  A synthetic triangular array checks the threshold order in
   the slow diagonal.

These tests are not evidence for the target conjecture; they are adversarial
checks of the finite lemmas only.

## 8. Repairs made during this audit

Only precision repairs were required:

1. fixed the total-variation convention explicitly;
2. required the slow-diagonal thresholds to satisfy `M_q>=q` and increase
   strictly, and defined the irrelevant finite initial segment;
3. stated that the randomized seed is common and input-independent and
   that the stopped algorithm is almost surely finite under both laws;
4. defined `C_m=0` for an empty transcript;
5. stated the randomized acceptance-probability inequality explicitly,
   defined the two classification errors, and handled a zero denominator;
6. added the necessary `a>=2` and `Q(A)>0` hypotheses to logarithmic
   quotient bounds;
7. distinguished request occurrences from cached distinct queries in the
   redirection theorem; and
8. indexed the parity sites by `0,...,L-1`, making the claimed radius
   `L-1` literal.

None changes the mechanism, constants, or scoped conclusion.

## 9. Reproducibility

Run

```text
python3 verify_r681_fusion_certificate.py
python3 verify_audit_r681_fusion_certificate.py
python3 -m py_compile verify_r681_fusion_certificate.py
python3 -m py_compile verify_audit_r681_fusion_certificate.py
```

The audit checker has no random choices and prints deterministic ledger and
source hashes.  The Markdown and final source hashes are to be recorded
externally after freeze so that the report contains no self-referential
hash.
