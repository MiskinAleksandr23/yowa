# Hostile audit of the R-772 bundle

## 0. Verdict

**PASS WITH BINDING QUALIFICATIONS.**  The three R-772 reports contain
several correct new conditional statements, but no report closes the
root-fiber release, row release, synchronized-root gate, or the multiple
mixing theorem.

The independently checked positive content is:

```text
locked one-level address count and its depth product;             PROVED
exact nonloop inclusion--exclusion and Cartesian-flat decay;      PROVED
matching-scale normalization firewall;                           PROVED

one genuinely ordered frozen table + a jointly legal common suffix
+ fixed finite common-reader Bessel catalogue
 -> all but O(1) transported branches retain response;            PROVED

fixed compact input state + an independent uniform Bernoulli tag
 -> universally boundary-null stochastic cells;                  PROVED
exploration + local reconstruction
 -> a per-history fixed-weight positive lower frame;              PROVED
```

The absent arrows are just as important:

```text
address-free digit
 -> an ordered, jointly legal, common-suffix physical fan;        NO ARROW

exponentially small locked Cartesian address fraction
 -> decay of the protected M^(-1/2) all-common trace;             FALSE
                                                        matching stress

one stochastic rule
 -> one common pulled-back atom/projector/root reader;            FALSE

fixed-rank trace bound
 -> failure of the actual ordered R-771 defect fan;               NO ARROW
                                      without an additional typing identity
```

There are two corrections which must remain attached to any use of the
bundle.

1. The initial R-772T Lemma 1.1 draft allowed finitely many conditions which
   were merely *cofinal*.  That did not make them simultaneously
   satisfiable.  The frozen audited revision has repaired this: it requires
   eventual tail conditions, or one explicitly jointly cofinal admissible
   set after the already fixed prefix.  That repaired formulation is
   sufficient for the conditional lemma.
2. In R-772Q Proposition 4.1, the rank estimate applies to the same vectors
   which form the bounded-Gram packet.  R-771 makes the defect tails
   `h_(alpha,j)` Bessel; it has not identified those tails with the
   natural-response flat/window vectors quantized by `P`.  Thus the rank
   calculation is a valid orthogonal implication stress, not a proof that
   a genuinely ordered fixed-mark fan can retain response on only `O(m)`
   branches.  The frozen audited R-772Q revision now states this
   qualification explicitly.

No graph counterexample, no nonproduct cluster of the required origin, and
no proof of universal multiple mixing is present.

---

## 1. Audit of the locked-address count

Write `r>=2` for the number of physical `P` pairs and `b>=2` for the old
word alphabet.  At one digit level there are `2r` occurrence digits.  With
the distinguished root pair fixed, a free candidate has equal root digits
and at least one unequal remote pair.  Direct counting gives

```text
F=b*b^(2r-2)-b^r=b^(2r-1)-b^r,
L=b^(2r)-F=b^(2r)-b^(2r-1)+b^r.                    (1.1)
```

Digit levels are independent coordinates, so the locked fraction in the
unrestricted depth-`d` occurrence cube is

```text
(L/b^(2r))^d=theta^d,
theta=1-1/b+b^(-r)<1.                              (1.2)
```

These formulas were brute-forced independently for several small values of
`b,r,d`.

### 1.1 Nonloop inclusion--exclusion

Force a chosen set of `k` remote word pairs to be loops.  At one digit
level, the locked count with the root not yet forced to be a loop is

```text
B_k=(b-1)b^(2r-1-k)+b^r.                           (1.3)
```

The first term is the unequal-root sector and the second is the sector in
which the root and all remote pairs are digitwise equal.  Therefore the
oriented locked nonloop count is exactly

```text
A_or=sum_(k=0)^(r-1)(-1)^k binom(r-1,k)B_k^d.      (1.4)
```

Subsets which also force the root word to be a loop contribute
`b^(rd)` times `-(1-1)^(r-1)=0`; this is where `r>=2` is used.  Independent
pair reversal preserves the predicate and every nonloop orbit has size
`2^r`, so division by `2^r` is exact.  With `N=b^d` and
`M=binom(N,2)`, the resulting unordered fraction satisfies

```text
A_or/[N(N-1)]^r
 <=theta^d/(1-b^(-d))^r ->0.                       (1.5)
```

Thus the R-519 **linear unit Cartesian flat** restricted to locked tuples
has norm `o(1)`.  Contractivity and a uniformly bounded linear reader then
give decay.  This conclusion is fully valid in that Hilbert-space typing.

### 1.2 Why this does not kill the protected trace

The R-749 off-word normalization and R-753 all-common normalization obey

```text
E_N=(2/N)sum_e gamma_e
    =(2sqrt(M)/N) M^(-1/2)sum_e gamma_e,
(2sqrt(M)/N)^2=2(N-1)/N.                           (1.6)
```

A matching has `J=floor(N/2)=Theta(sqrt(M))` edges.  Unit mass on those
edges gives

```text
J/sqrt(M) ->1/sqrt(2),
J/M^r ->0.                                         (1.7)
```

Every all-common tuple `(e,...,e)` is locked: at each digit the root either
moves, or all role pairs are internally diagonal.  Hence (1.7) is an exact
normalization firewall.  The R-762 selector is not a graph-origin
counterexample, but it is sufficient to refute the implication from raw
address rarity to protected-trace decay.

### 1.3 Scope of the weighted trichotomy

For one specified nonnegative history decomposition,

```text
D+C_off=sum_e A_e^2>=A^2/s                       (1.8)
```

and Proposition 6.1 follows.  This is correct algebra.  A physical use must
still supply the nonnegative protected diagonal representation.  Moreover,
`D=sum_h a_h^2` depends on the chosen atomic history representation (formal
duplication can change it), so the phrase "critical atomic sector" is
origin meaningful only for a canonical unsplit atomic catalogue.  The
matching selector supplies such an exact stress; the original signed cross
chart does not supply it automatically.

Audit verdict for R-772C:

```text
combinatorics and nonloop normalization;                         PASS
linear Cartesian conclusion;                                    PASS
protected matching firewall;                                    PASS
count -> G_row-release or G_root-lock-to-release;                FAIL/OPEN.
```

---

## 2. Audit of the ordered response transfer

### 2.1 The common-suffix lemma and its quantifiers

For a bounded nested table

```text
G=lim_t lim_(s_1)...lim_(s_k)F(t,s_1,...,s_k),     (2.1)
```

the finite common-suffix selection is correct.  Choose finitely many late
`t_j` for which the suffix iterated limit is near `G`; choose `s_1` beyond
the maximum of the finitely many first thresholds, then `s_2`, and so on.
This gives one suffix for all selected branches.  A frozen finite catalogue
only enlarges finite maxima.

The initial extra sentence about "finitely many cofinal legality/determining
conditions" was false under the ordinary definition of cofinal.  In `N`,
the even and odd sets are both cofinal and have empty intersection.  The
frozen R-772T report now makes the required replacement:

```text
every imposed condition contains a tail after the fixed prefix,
```

or the explicit hypothesis

```text
the simultaneous admissible intersection is cofinal at each choice.
                                                               (2.2)
```

The same repaired qualification applies to recursively imposed cross-history template
avoidance.  Having only finitely many old histories does not by itself show
that the complement of all forbidden R-730 bands is jointly cofinal.

### 2.2 The triangular estimate

The abstract Proposition 3.1 is exact.  If

```text
A_j-B_j=Delta_j=sum_alpha c_alpha D_(alpha,j),
D_(alpha,j)=<y_alpha,h_(alpha,j)>,                 (2.3)
```

and the finite catalogue is frozen so that `c_alpha,y_alpha` are fixed
across branches and

```text
||Gram(h_(alpha,1),...,h_(alpha,M))||<=C_alpha,
||y_alpha||<=R_alpha,                              (2.4)
```

then analysis-map Bessel plus Minkowski gives

```text
sum_j|Delta_j|^2
 <=[sum_alpha |c_alpha|sqrt(C_alpha)R_alpha]^2.     (2.5)
```

Consequently `Re A_j>=c` and `Re B_j<c/2` costs more than `c^2/4` of the
budget.  Only `O(1)` branches can be bad.  This uses the signed equality for
the complete defect; it never assigns positivity termwise to a signed
polynomial or polarization summand.

The R-767 product telescope supplies (2.3) at a fixed surrogate catalogue.
The R-771 path lemma supplies (2.4) only after all of the following physical
typing is verified:

1. the varied coordinate is root-neutral for the particular insertion
   term;
2. the root color, side coboundary, arm, phase, conditional operator and
   reader are fixed across branches (a different fixed `y_alpha` for each
   finite catalogue term is allowed);
3. every complete four-window remote comparison is separated after all
   bounded templates and persistent endpoint collisions are grouped; and
4. one common suffix makes the natural and exactly transported histories
   pointwise legal in the same frozen chart.

One digit can be free relative to one inserted `00 -> 10` root pair without
being root-neutral for every other insertion term in the R-767 telescope.
The address count therefore does not establish this checklist.

### 2.3 What positivity does and does not give

If the checklist and (2.2) hold in one table whose total natural response
has positive iterated limit, the common-suffix lemma gives
`Re A_j>=c` for every selected branch.  The triangular estimate then makes
response retention automatic on `1-O(1/M)` branches.  This is the genuine
gain of R-772T.

Positivity of the original sum cannot be localized to an address
subcatalogue or to individual telescope terms.  Nor does an unspecified
"common completion" imply the nested-table premise: separate branchwise
suffixes, a chronology-ineligible digit, a moving reader, or a different
grid/order all invalidate the use.

Audit verdict for R-772T:

```text
pure finite common-suffix selection;                            PASS
patched eventual-tail/joint-cofinal legality clause;            PASS CONDITIONAL
finite-catalogue Bessel triangular transfer;                    PASS CONDITIONAL
incidence/free address -> all physical hypotheses above;        OPEN
G_ordered-legal-root-fan;                                       OPEN.
```

---

## 3. Audit of universal randomized quantization

### 3.1 Positive construction

Fix one compact clipped state space `K`, a finite `h`-net, and a continuous
partition of unity `psi_gamma`.  With

```text
phi_gamma=(1-epsilon)psi_gamma+epsilon/m,
L=gamma iff F_(gamma-1)(Z)<=A<F_gamma(Z),           (3.1)
```

where `A` is uniform independently of `Z`, every atom boundary lies in a
finite union of graphs `A=F_gamma(Z)`.  Fubini makes it null under
`nu times Leb` for every law `nu` on `K`.  This is correct and stronger than
choosing a deterministic grid after a countable law extraction.

The scope is fixed `K`, fixed finite coordinate catalogue, and a tag which
remains independent uniform.  Reusing a tag inside `Z`, a literal time
collision, or changing the state dimension requires a new check; universal
here means universal over laws of that fixed `Z`.

The reconstruction bound and atom floor are also correct:

```text
p_gamma>=p_*=epsilon/m,
||(I-P_L)v||<=tau+eta.                             (3.2)
```

Writing

```text
S_L=sum_gamma |1_(B_gamma)><1_(B_gamma)|
```

gives, in the normalized atom basis,

```text
p_*P_L<=S_L<=P_L,       rank(S_L)<=m.              (3.3)
```

For an exact orthogonal word flat, trace then proves

```text
E_L^soft
 >=p_*[||q||^2-(tau+eta)^2]-m||q||^2/N.            (3.4)
```

Equation (3.4) is a valid per-history positive fixed-weight marked scalar.
It is not literally the original `p_gamma^(-1)` conditional-projection
joining.  Inserting it into the main proof still requires the corresponding
fixed mark and graph provenance; the report correctly does not claim that
this has been done.

Passing to `T times Bernoulli` preserves every lifted base correlation and
mixing through the previous orders, including signed pairwise-separated
rows.  That reduction is legitimate.

### 3.2 The moving-feature obstruction

The rule `Q` is fixed, but its pullback

```text
B_gamma^j={Q(Z_j,A_j)=gamma}
```

depends on the branch input.  Thus adapted projectors `P_j` give (3.4)
separately but do not give a common R-771 reader.  The shared-uniform
Bernoulli sign example verifies exactly

```text
||E(Z_j|L_j)||^2=alpha^2,
E(Z_j|L_k)=0  (j!=k).                              (3.5)
```

Independent tag times give cross responses `+alpha^2,0,-alpha^2` under the
same one-arm laws.  A shared tag still gives a negative opposite-sign
response `1-2alpha` when `alpha>1/2`.  These are sound implication stresses.

The R-425 calculation also survives audit.  Deleting the full common anchor
makes the remote Bernoulli tags independent.  Retaining it gives the bare
whole-anchor square and the exact decomposition

```text
<Qf,Qg>=<P_LQf,P_LQg>+<(I-P_L)Qf,(I-P_L)Qg>.       (3.6)
```

On the orthogonal-sign stress, the off-word residual cancels the positive
projected response exactly.  This does not construct a bad graph joining;
it prevents one from discarding the residual by formal positivity.

### 3.3 Binding scope qualification for the rank firewall

R-772Q Proposition 4.1 is a correct Hilbert-space theorem:

```text
||Gram(z_1,...,z_M)||<=C, rank(P)<=m
 -> sum_j||Pz_j||^2<=mC.                           (3.7)
```

It follows that only `O(m)` of these same `z_j` can retain a fixed positive
`P`-energy.  The Bernoulli example realizes this obstruction exactly.

What has not been proved is the typing

```text
natural-response flat/window vector z_j
       = R-771 Bessel defect tail h_(alpha,j),       (3.8)
```

or any estimate giving the left premise of (3.7) for the natural-response
vectors.  R-771 supplies bounded Gram matrices for the remote tails inside
`Delta_j`; R-772T deliberately allows the natural responses `A_j` to retain
a common component while only `Delta_j` has bounded total branch energy.
Therefore (3.7) does not prove the unqualified line from the initial draft

```text
freeze one L/P -> only O(m) actual ordered branches have A_j>=c.
```

It proves that line only in the orthogonal-flat stress or after an additional
identification such as (3.8).  The frozen R-772Q report has been patched to
say precisely this.  The qualification does not make the
randomized construction succeed: adapting `P_j` still loses the common
reader, while freezing one feature has not been shown to preserve the
per-history frame.  It simply prevents a stress model from being promoted
to a no-go theorem for the actual ordered fan.

Audit verdict for R-772Q:

```text
universal boundary-nullity in fixed-state scope;                 PASS
exploration/reconstruction/fixed-weight frame;                    PASS
adapted-feature and cross-chart stresses;                         PASS
R425 exact-anchor residual firewall;                              PASS
rank theorem;                                                     PASS
rank theorem applied to actual R771 natural-response fan;         CONDITIONAL
                                              on a missing same-vector lemma
randomized quantizer -> common physical feature/release;          OPEN.
```

---

## 4. Surviving frontier

After the valid R-772 gains, the immediate proof frontier can be stated
without any response-density sublemma:

### `G_ordered-legal-root-fan`

Produce arbitrarily large fans in one frozen nested physical response table
with a jointly cofinal common suffix, positive total natural response,
common per-term root readers/operators, and full cross-history remote-window
separation.  If this is achieved, the R-772T triangular estimate and R-771
Bessel selection close that free branch.

### `G_critical-locked-matching-release`

If no such fan exists, exclude or release the protected
`Theta(sqrt(M))` atomic matching spine which survives at
`M^(-1/2)` normalization despite negligible Cartesian address mass.  This
is a localized form of `G_root-lock-to-release/G_row-release`.

Upstream, any use of a positive nonnegative root-fiber decomposition still
needs the signed cross-chart-to-positive-stage transfer.  Downstream, legal
finite swaps, simultaneous row histories, and the terminal release remain.
The R-772 bundle narrows the obstruction; it does not finish it.
