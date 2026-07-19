# Hostile audit of R-770 and R-771B/S/C

## 0. Verdict

The bundle is **accepted with binding scope qualifications**.  I found no
typing error in the proved analytic lemmas, no illegal `WOT -> strong`
upgrade, and no identification of physical multiplication by `d` with a
spectral polynomial.  The four reports also correctly leave the universal
multiple-mixing problem open.

The exact component verdicts are

```text
R-770 fixed-feature spray lemma:                         PASS
R-770 literal graph -> fixed-feature spray:              OPEN, correctly

R-771B compact-tight adaptive spray lemma:               PASS
R-771B literal conditional image -> compact tightness:    OPEN, correctly

R-771S anchored Fourier identity and signs:              PASS
R-771S compactness/HS collapse on a reducing envelope:   PASS
R-771S moving Fourier diagonal:                           OPEN, correctly

R-771C mate/common-reader and weak-limit Gram floor:      PASS
R-771C free-level Bessel lemma:                           CONDITIONAL PASS
R-771C response-retaining free packet/root release:       OPEN, correctly

R-767 finite-family quantizer + finite-fan pigeonhole
 -> positive-density root-fiber response retention:       NO ARROW

R-770/R-771 bundle -> G_PG-synchronized-root:             NO ARROW
R-770/R-771 bundle -> universal Rokhlin implication:      NO ARROW.
```

Two qualifications must be carried forward literally.

1. In R-771B, a "finite sum of sprays" must mean a number of spray
   components bounded independently of `n`, with uniformly controlled
   coefficients/remainders, or else one must assume the summed `L2` error
   tends to zero.  Componentwise `o(1)` for a row-dependent growing finite
   sum is insufficient.
2. In R-771C, "cross-history pairwise separated" must mean a simultaneous
   thinning which makes the complete off-diagonal edge correlation small:
   after grouping every persistent endpoint collision, all remaining time
   blocks in the four-window correlation escape pairwise.  Mere difference
   of relative addresses, gauge inequivalence, or reversal inequivalence is
   insufficient.  The reader `K_d^*x` must also be common to the packet.

Under those readings the primary statements are sound.  Neither
qualification is supplied automatically by transverse-cycle syntax.

---

## 1. Reproduction and frozen inputs

The four primary manifests verify, and all four primary checkers print
`PASS`.  The audited hashes are

```text
2e7a150c4aee58c94575dc2e86900f441340f8bf278a99b023b3fba916e2a5a9
  r770_rank_one_spray_transfer_attack.md
12b34ad72484ea943ae69a07cd4c47fc4daf28bda4957dd721af3e74136cd1c4
  verify_r770_rank_one_spray_transfer_attack.py
824d699de3ea22201bc34cb43987ebc5b74c95292d873856b7cff24748b924e9
  rank_one_spray_transfer_attack_r770.sha256

9580fccb13ab406e2b9a407892cc6987400970eaaab1b89593cc731445fa8822
  r771_compact_feature_spray_attack.md
fad9ffba0f628a826d6d1a6af60a2af2dabe8ab0bc2ece19d42d0d634676beda
  verify_r771_compact_feature_spray_attack.py
dc7c3f7e7a49b2eb15b95d4aad3c9240461af2d2e98c8433832080c5bcd579ac
  compact_feature_spray_attack_r771.sha256

52b1c850ee3de6b99d2ace8d8c8b37ef94e3b2eb366ddecde8ba49f6e8f7756e
  r771_anchored_incidence_spectral_channel_attack.md
fe6391a2ef006b46012fe3acf1d2ad81724a5723e1ddf28e24f7d400c823c76a
  verify_r771_anchored_incidence_spectral_channel_attack.py
2ae985c09d36b052da7f3a0fa1fb03d7d0fb7a4c7f675a2cc241c447415c6bee
  anchored_incidence_spectral_channel_attack_r771.sha256

e581dd08bcd8b5115228cd30c61b87f4e45664447bd829d547f985684648bcc0
  r771_common_root_bessel_packet_attack.md
991a8c73f10e1b427e790fd07ac65b61ba0e3e73ae94777b61e3df2faddff79d
  verify_r771_common_root_bessel_packet_attack.py
74e9d68118f01451eaf4bb00a72ff89713b7c1e8a77e79575f65088fef8ebf0a
  common_root_bessel_packet_attack_r771.sha256
```

The arXiv metadata used by R-770 was independently checked: version 2 of
Ryzhikov's *Around Kalikow's theorem on multiple mixing* is dated 14 July
2026 and states a rank-one theorem, not a theorem for arbitrary mixing
automorphisms.

The supplied checkers are useful finite exact regressions and scope guards.
They are not formal proofs of the infinite-dimensional lemmas; the proofs
were therefore audited independently below.

---

## 2. R-770: fixed-feature spraying

### 2.1 The norm estimate is correctly quantified

For one probability weight `a_z`, write

```text
P_n f=sum_z a_z U^z f,              delta_n=max_z a_z.
```

For a fixed `K`, the total weight of pairs with `|z-z'|<=K` is at most
`(2K+1)delta_n`.  Mixing controls every remaining self-correlation of the
one fixed `f`.  Thus

```text
||P_n f||_2^2
 <=(2K+1)delta_n||f||_2^2
   +sup_(|w|>K)|<f,U^w f>|.
```

The order `K`, then `n`, is legal.  A fixed finite catalogue permits one
common `K`; bounded moving readers are harmless because norm convergence is
obtained before pairing.  The fixed `Q`, bounded `c_(n,q)`, and `L2`-small
remainder in R-770 are exactly the hypotheses needed for the finite sum.

### 2.2 No hidden `WOT -> strong` step

R-770 explicitly distinguishes its strong spray certificate from the
literal graph identity

```text
V_m^alg H=product_a U^[s_a(m)]h_a.
```

Graph convergence supplies fixed-test `WOT` convergence only.  It gives no
same-row `L2` approximation for moving `h_n`, and the report does not claim
one.  The adaptive Bernoulli packet

```text
g_j=U^[-s_j]f,             M^(-1)sum_j U^[s_j]g_j=f
```

correctly blocks promotion of diffuse external weights to a fixed-feature
spray.  Pulling every branch to a common feature frame collapses the shift
measure to one atom; no common-gauge information is lost in the audit.

### 2.3 Scope verdict

The implication

```text
G_PG-fixed-feature-spray -> ||V_kappa P_top h_n||_2->0
                         -> synchronized-root decay
```

is proved.  The premise is not derived from literal graph origin.  PASS.

---

## 3. R-771B: compact-tight adaptive spraying

### 3.1 Compact tightness proof

The common gauge

```text
(s_i,g_i) -> (s_i+tau_n,U^[-tau_n]g_i)
```

leaves every transported summand unchanged and translates, rather than
changes, the aggregate shift law.  Therefore `delta_n=max_t A_n(t)` is
gauge invariant.

For one fixed norm-compact `K subset H_0`, mixing is uniform on `K x K` by
a finite norm net.  The near-pair mass estimate

```text
sum_t A_n(t)sum_(|u-t|<=L)A_n(u)<=(2L+1)delta_n
```

is correct even when several displayed branches share one shift.  Weighted
mean-square approximation by `K` controls the spray error by
Cauchy--Schwarz.  Taking `n`, then `L`, then the tightness tolerance gives
strong `L2` decay.  No weak compactness is used.

The orthogonal Bernoulli edge family `chi_{0,L_j}` correctly shows that a
fixed physical color dictionary and a transverse root cycle need not give
strong compact tightness after a single common gauge.

### 3.2 Binding finite-sum qualification

Corollary 1.2 says that a conditional root tail may have a finite sum of
such sprays.  This is valid for a fixed number of components with uniform
coefficient control.  It is false under the weaker reading

```text
for each n there are Q_n<infinity components,
each component is o_n(1),             Q_n->infinity.
```

For example, `Q_n=n` mutually orthogonal components of norm `n^(-1/2)`
have componentwise norm tending to zero while their sum can have order-one
norm.  The primary fixed-catalogue antecedent in R-770 uses fixed `Q`, so
the intended reading is consistent; it must remain explicit in later use.

### 3.3 Scope verdict

The compact-tight lemma passes.  Literal conditional image tightness and a
positive scalar spray decomposition remain open.  PASS with the fixed-sum
qualification.

---

## 4. R-771S: spectral channel and compactness

### 4.1 Physical/spectral typing and signs

With `h_n=mathcal R^[k_n]a_n` and `Vmathcal R^k=U^kV`, direct spatial
calculation gives

```text
<U^[k_n]y,P_0M_(d_n)Vh_n>
 =<conjugate(d_n),U^[k_n]
     P_0[conjugate(y)Va_n]>.
```

The centering step uses `int d_n=0`.  For
`d_n=U^[L_n]f-U^[R_n]f`, unitarity gives frequencies `k_n-L_n` and
`k_n-R_n`.  These signs agree with the independent finite-vector
regression.

Crucially, this is a cross spectral measure formed **after** the spatial
trilinear product.  Nowhere does the report replace `M_d` by
`U^L-U^R`.  The operator identity retained in the report,

```text
K_(U^t f)=U^t K_f mathcal R^[-t],
```

has the correct domain/codomain synchronization.

Each fixed cross measure is Rajchman, but the threshold may depend on `n`.
The Haar inverse-tracking packet correctly refutes the moving diagonal
quantifier exchange.  Absolute continuity of the ambient representation
does not localize the response band, and multiplication by `y` need not
preserve a spectral band.

### 4.2 Compactness-collapse proof

On a reducing envelope `mathcal A`, `mathcal R^j h->0` weakly.  If
`v=Vh`, then

```text
||P_0(dU^jv)||_2^2
 =int |d|^2 U^j|v|^2 dmu-|int dU^jv dmu|^2
 ->||d||_2^2||v||_2^2.
```

Mixing extends from bounded `L2` tests to the `L1` function `|v|^2` by
truncation.  Hence compactness of `K_d|mathcal A` for one fixed nonzero
bounded `d` forces `v=0`; the converse and the Hilbert--Schmidt statement
follow.  The same orbit argument proves the corresponding fact for `V`.

This theorem is for a fixed `d`.  It supplies no uniform statement for a
moving sequence `d_n`; R-771S does not make that inference.

### 4.3 Scope verdict

The pure singular ambient branch is correctly delegated to Host's
pairwise-independent joining theorem.  In a mixed ambient system the
singular response branch and the moving AC diagonal remain open.  PASS.

---

## 5. R-771C: common-root Bessel packet

### 5.1 Mate, reader, and graph-approximant no-go

For a `00` occurrence, transversality forces its `P` mate out of the root
`Q` block, hence the mate is `10`; the transposed `11` statement is the same
argument with the axes exchanged.  Both occurrences receive the same
`P`-graph shift, which one common source translation removes.  The reader
is consequently independent of that graph-approximation index.

For fixed inner row `n`, graph convergence gives only

```text
Z_(m_j,n) -> V_kappa h_n                         weakly.
```

The iterated Gram identity

```text
lim_i lim_j <Z_(m_i,n),Z_(m_j,n)>=||V_kappa h_n||_2^2
```

is exact.  It correctly rules out obtaining an orthogonal retained packet
from many approximants of one fixed history.  This is a useful firewall,
not a compactness claim.

### 5.2 Exact strength required by the Bessel lemma

For two histories, an edge Gram entry is a centered correlation of at most
four transported occurrence colors.  Lower-order mixing makes it small if,
after grouping coincident/boundedly locked time windows, the remaining
blocks are pairwise far apart and at least one surviving singleton block
has zero mean.  This condition can be arranged recursively for a finite
packet only when the legally-free hypothesis includes one simultaneous
cross-gap thinning for all pairs.

Relative-address distinctness alone is not this condition.  A finite
Bernoulli stress illustrates the typing loss.  Let

```text
f=chi_{0}+chi_{1},          C(c)=<f,U^c f>,
q_v=vN,                    q'_v=vN+c_v,
c_v in {0,1}.
```

For `N` large, the same-edge cross-history covariance factorizes as

```text
C(c_u)C(c_v),
```

which is nonzero for `c=0,1`, even when the bounded decoration vector
`(c_v)` is nonconstant and the two address templates are not literal
translates.  Thus gauge/reversal/template distinctness cannot replace
decorrelation of the actual endpoint windows.

R-771C Definition 3.1 clause 2 can be read strongly enough to include this
decorrelation, and its proof explicitly invokes it.  Under that reading the
Gershgorin/Bessel estimate is correct.  Under a weaker reading as merely
distinct relative digits, Lemma 3.2 would be false.

The common-reader clause is equally binding.  With orthonormal `h_j`, one
may take branch-dependent readers `y_j=h_j` and obtain
`<y_j,h_j>=1` for every `j`; no Bessel estimate controls that diagonal.
Proposition 3.3 is valid precisely because one fixed `K_d^*x` is paired
against all `h_j`.

### 5.3 Finite-fan diagonalization does not prove retention

For every fixed `M`, R-767C permits the following legal operation:

```text
specify M unmarked witness laws
 -> take one simultaneous finite-family thinning
 -> choose one common boundary-null grid
 -> freeze a common finite surrogate
 -> make all listed scalar limits exist.
```

This is not the missing positive-density conclusion.  The R-749 lower
frame is a grouped law/whole word-table estimate.  It is not a lower bound
for the response mass in every root-neutral outer-history fiber.  A
pigeonhole on finitely many atom names says that many candidates use the
same name; it says nothing about which names or histories carry the
protected response.  The response may still be

```text
R_j=1_(j=1),
```

exactly while the remote tails form a perfect Bessel family.

There are two additional chronology firewalls.

1. If the finite values `t_1,...,t_M` are fixed before the grid is chosen,
   convergence of the unmarked outer laws gives no hard-indicator estimate
   on those already frozen finite rows.  Portmanteau becomes usable only
   after the grid is fixed and one moves farther out again.
2. If a common later completion makes all candidates approximants of one
   fixed conditional history, the weak-limit Gram floor above blocks the
   desired orthogonality whenever response is retained.  If the later
   completions are allowed to depend on the branch in order to retain a
   Bessel packet, common `K_d`, common reader, pointwise R-730 legality, and
   one response law must be proved anew.  R-767 finite-family extraction
   does not prove those physical identifications.

Moreover all constants/catalogues obtained merely for a fixed finite fan
may depend on `M`; finite pigeonhole alone gives no density `rho>0`
uniform in arbitrarily large `M`.

Therefore the proposed order

```text
M free values first -> common later scales -> R-767 quantizer
 -> finite atom pigeonhole
```

does not close response retention.  It becomes sufficient only after adding
a uniform root-fiber mass statement, which is exactly
`G_root-fiber-release`/the localized `G_row-release` premise already marked
open in R-771C.

### 5.4 Scope verdict

The mate identity, common matching-row reader, weak-limit obstruction, and
conditional Bessel selection pass.  Existence of a legally decorrelated
packet with a fixed positive-density response-retaining subfamily does not.
CONDITIONAL PASS; release remains open.

---

## 6. Final gate statement

The bundle supplies three valid sufficient analytic endpoints:

```text
fixed-feature diffuse spray,
compact-tight adaptive spray modulo one common gauge,
common-reader decorrelated remote Bessel packet with response retention.
```

It also supplies valid no-go statements against adaptive features, weak
compactness, moving Fourier diagonals, graph-approximant packets, and
unlocalized finite-fan pigeonhole.  What it does not supply is an
origin-sensitive theorem forcing any sufficient endpoint on the actual
response-weighted legal hierarchy.

The surviving combined gate is

```text
G_root-fiber-release:
  either one fixed root/reader fiber contains arbitrarily large legally
  decorrelated remote packets carrying a uniform positive fraction of the
  response,
  or a root-locked physical collision fiber carries a nonvanishing fraction
  of that response.
```

That statement remains unproved.  The R-770/R-771 bundle must not be
registered as a proof of `G_PG-synchronized-root`, of the final collision
endpoint, or of the universal theorem.
