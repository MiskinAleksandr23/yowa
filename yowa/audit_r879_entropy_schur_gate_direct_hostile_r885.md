# R-885: hostile audit of R-879 entropy/Schur gate attack

## 0. Verdict

**REPAIR REQUIRED / ROW-AVERAGE AND ENTROPY-RELATIVE FANO CORE ACCEPTED /
EXACT `(s-1)`-PRIVACY THRESHOLD ACCEPTED / THE SECOND RELEASE GATE HAS AN
INVALID FIXED-VERSUS-DIAGONAL ENTROPY QUANTIFIER.**

R-879 makes a genuine and correct advance.  From the strict scalar packet
tail it constructs, separately at every anchor length `N`, a finite remote
catalogue which reconstructs one fixed nontrivial zero-entropy secret word
with conditional entropy `o(H_N)`, where

```text
H_N=H(C_[0,N))->infinity,                 H_N=o(N).       (0.1)
```

This construction really avoids the R-860 decoder-radius circularity:
accuracy is improved by increasing the number of packet rows, not by
localizing a fixed decoder in a growing time window.  Lower mixing through
order `s` really gives privacy only against at most `s-1` remote role names.
Nothing in Shannon, Shearer, Fano, or an ordinary fixed-channel SDPI enlarges
that protected coalition.  The first proposed release,

```text
I(C_[0,N); all hardening shares)=o(H_N),                  (0.2)
```

is therefore a correctly scoped sufficient **open** graph theorem.

The frozen report nevertheless needs one material quantifier repair and two
smaller precision/provenance repairs.

1. Sections 6 and 8.2 combine incompatible quantifiers.  A fixed late Schur
   triple and fixed quantizers do define a fixed zero-entropy output channel,
   so their block mutual information is `o(N)` as `N->infinity`.  But that
   triple has only finite packet gaps, hence there is no unbounded sequence
   of windows which stays shorter than those gaps.  Conversely, choosing a
   new triple with larger gaps for every `N` also changes the packet
   observables and generally the exposing quantizers.  Zero KS entropy is
   pointwise in each fixed finite partition; it gives no uniform `o(N)`
   bound for this moving diagonal.  Thus the statement that a diagonal
   below-gap tensorization is contradicted by zero entropy is not proved.
2. Section 5 says that a fixed finite row decoder has nonzero coordinate
   error.  Strict Gram geometry does not imply this.  For example, with
   independent fair signs and

   ```text
   eta=(4/5)S,          xi_j=(4/5)S+(3/5)R_j,             (0.3)
   ```

   one has `||xi_j||_2=1`, crossed Gram `theta=16/25 in (0,1)`, and a
   nonzero wanderer, but `sign(xi_j)=S=sign(eta)` exactly for every `j`.
   This is only a soft non-graph model, but it disproves the claimed arrow
   from the strict ledger to positive decoder error.  The fork must include
   the exact-decoder case; it still gives no contradiction because
   fixed-threshold privacy does not control the reconstructing coalition and
   all fixed output processes can have zero entropy rate.
3. The primary manifest pins the unaudited R-875 primary manifest even
   though R-878 and the combined audited R-875 manifest already exist.  A
   repaired freeze should pin
   `arbitrary_arity_strict_gate_direct_attack_audited_r875.sha256`.

These repairs do not damage the row-hardening theorem, do not prove a Schur
release, and do not change the open status of threefold or multiple mixing.

---

## 1. Frozen boundary and independent provenance

The primary manifest
`entropy_schur_gate_direct_attack_r879.sha256` has SHA-256

```text
c1d9b05330945cf7a7929311907e49ae1af0de1c31b7fba05fddcb07add094bb.
```

It freezes

```text
af8283ea62bd465b38b0e5dc2e5d42c54f3c138a0840487dc673f43baa32f59b
  r879_entropy_schur_gate_direct_attack.md

cc0449dd5dd4174f459147c62c56afe69ef5fc33eaf002a83ee57045b5f0b132
  verify_r879_entropy_schur_gate_direct_attack.py.
```

The manifest integrity check, Python compilation, and primary checker all
pass.  Those finite checks do not inspect the fixed-versus-moving
partition quantifier in Sections 6 and 8.2 and do not test whether a strict
Gram decoder can already be exact.

This audit independently pins the audited input chain:

```text
ae282cd639befa69d8a326bb13204e8d7da78861939f4ac66e64ad3a085aee7a
  direct_triple_scalar_return_reduction_audited_r865.sha256

fffab4ae5100785ba65bcac7bd82e142e738ee408305fcd2f6d1033c9d79c49b
  scalar_return_decoherence_direct_attack_audited_r870.sha256

6fdf0d30459ba2edd7297eff5f1c9c5cdc3dabfa417dbce1c78049aaa74c8126
  arbitrary_arity_strict_gate_direct_attack_audited_r875.sha256

784d2bf914befd856965fd87c81c439c10a37ff97a1e147d77324acfe2024b89
  infinite_rank_scalar_return_release_audited_r860.sha256.
```

No conclusion of this audit is inferred from the primary checker.

---

## 2. Row-average hardening is correct

The strict input is one normalized tail

```text
xi_j ->eta weakly,
||xi_j||_2^2 ->1,
<xi_i,xi_j> ->theta tail-uniformly for i<j,
theta=||eta||_2^2 in (0,1).                               (2.1)
```

Set `w_j=xi_j-eta`.  Weak convergence gives both one-index limits

```text
<xi_j,eta> ->theta,              <eta,xi_j> ->theta.      (2.2)
```

Together with (2.1), these imply

```text
||w_j||_2^2 ->1-theta,
<w_i,w_j> ->0 tail-uniformly for distinct late i,j.       (2.3)
```

The uniformity in (2.3) is legal: the crossed term is uniform by
hypothesis, while each one-index sequence is uniformly close to its limit
after deleting one finite prefix.  For a prescribed finite `m`, choose all
`m` rows after a tail on which the diagonal and off-diagonal errors total at
most `epsilon`.  Then

```text
A_m=m^(-1) sum_(l=1)^m xi_(j_l),

||A_m-eta||_2^2
 =m^(-2) sum_(p,q)<w_(j_p),w_(j_q)>
 <=(1-theta)/m+epsilon.                                  (2.4)
```

For complex functions the double sum is real because it is a squared norm;
controlling every off-diagonal term in modulus is more than sufficient.
The order of limits is finite and legal: first choose `m`, then choose a
late tail and only finitely many rows.  No uniform mixing rate is invoked.

The packet products are uniformly bounded, so their L2-weak limit `eta` is
bounded.  It is centered and nonzero, hence nonconstant.  After multiplying
by a phase if necessary, select a continuity threshold `t_0` for which

```text
C=1_{Re eta>t_0},             0<P(C=1)<1.                (2.5)
```

For `C_hat=1_{Re A_m>t_0}` and every `gamma>0`,

```text
P(C_hat!=C)
 <=P(|Re eta-t_0|<=gamma)
   +gamma^(-2)||A_m-eta||_2^2.                           (2.6)
```

A continuity threshold, followed by large finite `m` and sufficiently late
rows, makes this error arbitrarily small.  Approximating each fixed bounded
reader by a finite-valued reader preserves the conclusion: the telescoping
product identity gives a row-uniform L2 error, and averaging does not
multiply that error by `m`.  Thus the eventual decoder is genuinely a
function of finitely many finite remote names.

---

## 3. Anchor translation and the entropy-relative Fano schedule pass

Freeze the chosen rows and translate them together over
`t=0,...,N-1`.  Stationarity makes the same one-coordinate error `delta`
valid at every anchor.  Conditional subadditivity and binary Fano give

```text
H(C_[0,N)|C_hat_[0,N))
 <=sum_(t=0)^(N-1) H(C_t|C_hat_t)
 <=N h_2(delta).                                         (3.1)
```

Since the decoded word is a deterministic function of the remote role
names, conditioning on all those names can only reduce (3.1).

The coding process of the nontrivial partition `C` is a mixing factor.
Its contiguous block entropy is unbounded.  Indeed, recursively choose
sparse times at which the next binary coordinate is arbitrarily close to
independent of the finite join already chosen.  Their joint entropy can be
made arbitrarily close to `k H(C)`, and that finite sparse join lies inside
one sufficiently long contiguous interval.  Hence

```text
H_N=H(C_[0,N))->infinity.                                (3.2)
```

Because `T` has zero entropy, `H_N/N->0`.  Choose
`delta_N downarrow 0` with

```text
h_2(delta_N)<=sqrt(H_N)/N.                               (3.3)
```

Then

```text
N h_2(delta_N)<=sqrt(H_N)=o(H_N).                        (3.4)
```

Section 2 supplies a finite `m_N`, finite reader quantizations, and then a
late finite row catalogue attaining coordinate error at most `delta_N`.
This proves the frozen claim

```text
H(C_[0,N)|all s m_N remote role names)=o(H_N).           (3.5)
```

The legal diagonal order is

```text
N,H_N ->delta_N ->m_N and finite quantizations
 ->finite error catalogue ->late rows with gaps >3N
 ->freeze rows ->translate through the N anchors.         (3.6)
```

The decoder uses the same relative anchor in every role name.  Its temporal
radius is exactly the target anchor block; the accuracy parameter is bought
by extra remote rows.  Thus there is no hidden localization radius
`R(delta_N)` which must be compared with `N`.  The catalogue is allowed to
depend on `N`, and the report correctly refuses to reinterpret it as one
fixed stationary finite-share channel.

---

## 4. Lower mixing gives exactly coalitions of size at most `s-1`

For fixed `N`, regard the root word partition `C_[0,N)` as one translated
process coordinate, and each remote role word `S_q^N` as one other
translated partition.  All alphabets and all finitely many coalitions are
frozen before their physical centers are sent apart.

Mixing through order `s` controls a joint law containing at most `s`
process coordinates.  Therefore it controls

```text
root + q remote roles          exactly when 1+q<=s.       (4.1)
```

For every prescribed `epsilon_N>0`, finite-alphabet entropy continuity and
late enough separation give simultaneously

```text
I(C_[0,N); (S_q^N)_(q in A))<=epsilon_N
                                      for every |A|<=s-1. (4.2)
```

The same hypothesis makes every share-only coalition of at most `s` roles
asymptotically product.  A complete packet row has `s` remote roles; after
adding the root it contains `s+1` coordinates, precisely the first
uncontrolled arity.  No regrouping changes this count.

For `s=2`, (4.2) says only that each single share is private from the root,
and that every two share variables are asymptotically independent.  It says
nothing about the root together with one complete two-share row, much less
the growing `2m_N`-share reconstructing coalition.

There is no alphabet-uniformity problem in (4.2): at each `N` the catalogue
is finite and frozen first, and its centers may then be chosen beyond the
finite mixing tolerance.  What is unavailable is a conclusion about a
coalition whose cardinality itself grows beyond the fixed mixing order.

---

## 5. Fano, Shearer, and SDPI do not enlarge privacy

For any protected coalition `A`, reconstruction yields only inequalities of
the form

```text
H_N <=o(H_N)
      +H((S_q^N)_(q notin A)|(S_q^N)_(q in A))+o(1).     (5.1)
```

Shearer can average (5.1), but it cannot delete all unprotected shares or
turn `(s-1)`-privacy into privacy of `s m_N` shares.  Exact orthogonal-array
and Shamir schemes show why: every coalition below the threshold is private,
while a threshold coalition reconstructs the secret exactly.  Such a law
violates full-coalition privacy by design, not by an estimation error.

Likewise, a fixed-channel SDPI has no uniform contraction coefficient for
the moving high-synergy catalogue produced in (3.6).  The packet channels
and their number change with `N`; no contraction estimate in R-879 controls
that diagonal family.

The fixed-`m` paragraph needs the exception exposed by (0.3).  The correct
fork is:

1. If the frozen decoder has positive coordinate error `delta_m`, its
   available Fano upper bound `N h_2(delta_m)` is linear and is useless
   relative to the sublinear `H_N` for sufficiently large `N`.
2. If a frozen finite catalogue happens to decode `C` exactly, the Fano loss
   is zero, but there is still no contradiction.  Lower mixing does not make
   its full reconstructing coalition private, and both the secret and every
   fixed finite family of output processes have zero entropy rate.
3. Taking `m=m_N` guarantees the entropy-relative decoder (3.5), but leaves
   the same missing full-coalition privacy and additionally prevents use of
   any nonuniform fixed-partition entropy estimate.

Thus the exact-decoder repair does not weaken the main negative conclusion.
It only removes an implication not licensed by strict Gram geometry.

---

## 6. Fixed output processes have zero MI and CMI rates

Freeze any finite family of packet rows and finite quantizers.  Every output
name process is a factor of the same transformation `T`.  If `X,Y,Z` are
any fixed finite-alphabet processes obtained this way, then

```text
H(X_[0,N))/N ->0,
H((X,Y,Z)_[0,N))/N ->0.                                  (6.1)
```

Consequently

```text
0<=I(X_[0,N);Y_[0,N))/N<=H(X_[0,N))/N ->0,               (6.2)

0<=I(X_[0,N);Y_[0,N)|Z_[0,N))/N
   <=H(X_[0,N)|Z_[0,N))/N
   <=H(X_[0,N))/N ->0.                                   (6.3)
```

This proves the frozen zero-MI/CMI-rate claim for every **fixed** output
family.  Positive one-site Schur covariance is compatible with (6.2): after
freezing a sufficiently late triple, subtracting means, and taking a real
phase, the positive Schur residual gives dependent bounded variables; some
finite quantizations have positive one-site mutual information, but their
block dependence may be almost completely temporally redundant.

The R-879 static independent-sign construction is a valid firewall.  An
atomless zero-entropy mixing probability space supports countably many
independent signs as time-zero functions.  Translating those fixed functions
by `T` creates fixed factor processes, so (6.1)--(6.3) apply even though the
time-zero equicorrelation and Schur residual are positive.  The construction
is explicitly not a literal remote-packet graph witness.

---

## 7. The anchor tensorization gate must be repaired

Let a frozen late triple define fixed bounded observables `X=Q(xi_i)` and
`Y=Q'(R_k)`.  Zero entropy gives

```text
I(X_[0,N);Y_[0,N))=o(N)                   as N->infinity. (7.1)
```

Therefore the following is a valid sufficient open release:

### `G_fixed-triple-anchor-information-tensorization(s)`

> Produce one fixed late Schur triple, fixed finite quantizers `Q,Q'`, a
> constant `c>0`, and an unbounded sequence `N_l` such that
>
> ```text
> I(Q(xi_i)_[0,N_l);Q'(R_k)_[0,N_l))>=cN_l-o(N_l).       (7.2)
> ```

Equations (7.1)--(7.2) contradict each other.  Notice that (7.2) makes no
claim that every `N_l` remains shorter than the fixed packet gaps; that is
impossible once `N_l` is unbounded.

If one insists that anchor windows remain below packet gaps, the triple must
move with `N`.  Write the resulting observables as `X_N,Y_N`.  Then the
pointwise fixed-partition statement (7.1) says nothing about

```text
I((X_N)_[0,N);(Y_N)_[0,N))/N.                            (7.3)
```

Even binary partitions on one zero-entropy system can have nearly maximal
length-`N` name entropy when the partition is allowed to depend on `N`; a
Rokhlin-tower labeling gives the standard finite-window example.  Thus a
valid diagonal alternative must add a separate hypothesis such as

```text
H((X_N,Y_N)_[0,N))=o(N)                                  (7.4)
```

uniformly along the chosen diagonal.  But (7.4) is not a consequence of
`h_mu(T)=0`, ordinary mixing, or the current scalar packet ledger.  It is an
additional theorem-strength uniform-complexity gate.

The frozen phrases “uniformly for a diagonal sequence of anchor lengths
below the packet gaps” and “zero entropy makes its left side `o(N)`” must
therefore not appear in the same implication without (7.4).

---

## 8. Scope of the two repaired releases

The growing-coalition release is already logically sharp:

```text
I(C_[0,N);all hardening shares)=o(H_N)                   (8.1)
```

contradicts the proved reconstruction identity

```text
I(C_[0,N);all hardening shares)=H_N-o(H_N).              (8.2)
```

Both sides concern the same moving catalogue at the same `N`, so no fixed-
partition entropy-rate limit is used.  This gate needs no quantifier repair.

The anchor release has two legal versions and they must be distinguished:

```text
one fixed triple + fixed quantizers + N_l->infinity;      OPEN

moving below-gap triples + linear MI
 + an independent uniform o(N) output-complexity bound;  OPEN. (8.3)
```

Neither follows from present hypotheses.  They attack different missing
uniformities: (8.1) forbids synergy across a growing role coalition, while
(8.3) forbids temporal redundancy for packet outputs.  Neither is presently
equivalent to the scalar Schur release.

---

## 9. Audited ledger

```text
strict scalar tail Gram
 ->m-row L2 decoder error <=(1-theta)/m+o(1);             PASS

bounded nonzero eta
 ->one fixed nontrivial binary secret process;            PASS

mixing + zero entropy
 ->H_N->infinity and H_N=o(N);                            PASS

m=m(N) hardening + finite quantization
 ->H(C_[0,N)|all remote names)=o(H_N);                   PASS

lower mixing through s
 ->privacy for every coalition of at most s-1 roles;     PASS

strict Gram geometry
 ->every fixed finite decoder has positive error;         FALSE
                                             exact-sign firewall (0.3)

fixed-threshold privacy + reconstruction
 ->growing-coalition privacy by Shearer/Fano/SDPI;         NO ARROW

one fixed finite output family on h(T)=0
 ->all finite-partition MI and CMI rates vanish;          PASS

moving below-gap output family on h(T)=0
 ->uniform o(N) block entropy or MI;                       NO ARROW

G_entropy-relative-growing-coalition-release(s);          OPEN, WELL SCOPED

G_fixed-triple-anchor-information-tensorization(s);       OPEN, REPAIR

moving-diagonal tensorization + uniform complexity;       OPEN, REPAIR

threefold mixing / least-order induction / multiple
mixing;                                                    OPEN

same-one-T graph counterexample;                           NONE.
```

After the three stated repairs, R-879 should be accepted as an audited
obstruction theorem.  It does not close any `G_s` gate and supplies no
affirmative proof of the universal multiple-mixing implication.
