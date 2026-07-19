# R-775: the grouped finite-rank matching firewall and the transport-defect gate

## 0. Verdict

There is an exact useful firewall on the grouped R-749 side.  Let
`W` have size `N`, let `(X_w)_(w in W)` be a `C`-Bessel family, and let
`K` be a rank-`m` Hilbert contraction.  For every matching `S` on `W`,

```text
sum_({u,v} in S) |<KX_u,KX_v>| <= Cm/2.                  (0.1)
```

The polarized version, with two Bessel families and two finite-rank
contractions, is

```text
sum_((u,v) in S) |<K_L X_u,K_R Y_v>|
 <=sqrt(C_X C_Y m_L m_R).                               (0.2)
```

Both estimates are uniform in the matching, including a matching selected
after the finite arrays have been displayed.  In R-749,
`X_w=J_wq` is an orthogonal family and `K=P_d` is the projection onto the
fixed finite label.  Hence every grouped matching carries only

```text
M_N^(-1/2) O(m||q||_2^2)=O(m/N),
M_N=binom(N,2),                                          (0.3)
```

although the complete off-word grouped coefficient can remain order one.
Thus a protected physical matching of size `Theta(N)` with an order-one
normalized scalar cannot be inherited unchanged from the grouped
finite-rank projection.

This does **not** close the physical atom.  If grouped and physical columns
are already represented in one common response Hilbert space and the same
matching selector `S` with its phases is identified on both sides, then
there is the exact identity

```text
Q_phys(S)-Q_grp(S)=D_transport(S).                    (0.4)
```

This algebra is uniform in `S`, so the selector may even be adaptive.
Consequently a positive physical critical trace forces a positive
matching-supported transport defect **in that common chart**.  What does
not follow is that this selector was legally fixed before the graph row
needed to kill the defect.  Moreover, the common-chart hypotheses are not
registered for the actual R-773/R-774 scalar:

1. the grouped columns are `P_dJ_wq`, whereas the protected marked response
   is a diagonal quadratic query such as
   `<m_d,|h_(u,v)|^2>` or `<z_e,Q^*M_mQz_e>`;
2. finite output rank alone does not make an algebraically polarized
   physical column family Bessel; if the columns have the literal bounded
   one-arm atom-feature provenance of R-750, then they *are* Bessel/finite
   energy and the matching already vanishes;
3. the surviving matching, sector and polarization may be selected only
   after the physical response and graph cluster have been exposed; and
4. fixed-test graph convergence and reader-last decay do not hold uniformly
   over this growing selector class.

Two finite stresses make the losses exact.  A rank-one physical column
family can carry the critical matching while violating every uniform
Bessel bound.  Conversely, a family with Bessel constant exactly two can
carry a critical **adaptively selected** perfect matching while every
matching in a previously frozen catalogue of size `K_N=o(N)` has vanishing
normalized response.  Equivalently, any stagewise finite catalogues can be
defeated along a diagonal chosen with `N/K_N->infinity`.  The latter is a
positive semidefinite Gram stress.  No such conclusion is asserted for an
unrestricted growing catalogue, which could contain all matchings.

Therefore R-775 proves the grouped firewall and identifies a macroscopic
transport defect, but only under an explicit same-chart bridge.  It does not
turn that defect into a legally fixed reader-last term.  The remaining
origin statement is

```text
G_grouped-matching-defect-release:
  represent the actual protected physical critical scalar and its selected
  matching in the R749 grouped response chart before the relevant row is
  taken, or release a positive part of the resulting transport defect to a
  uniformly Bessel / reader-last / synchronized-root endpoint.          (0.5)
```

No proof or counterexample to universal multiple mixing is obtained.

---

## 1. Finite-rank energy for a Bessel packet

Let `H,E` be Hilbert spaces.  A finite family `(X_w)_(w in W)` in `H` is
`C_X`-Bessel when

```text
sum_w |<h,X_w>|^2 <= C_X ||h||^2             (h in H). (1.1)
```

Equivalently, its synthesis operator

```text
T_X:ell_2(W)->H,             T_X delta_w=X_w,          (1.2)
```

satisfies `||T_X||^2<=C_X`.

### Lemma 1.1 (finite-rank Bessel energy)

For every finite-rank operator `K:H->E`,

```text
sum_w ||KX_w||^2
 =||KT_X||_HS^2
 <=C_X ||K||_HS^2
 <=C_X rank(K)||K||^2.                                (1.3)
```

#### Proof

The equality is the definition of the Hilbert--Schmidt norm on the standard
basis of `ell_2(W)`.  Since `T_XT_X^*<=C_X I`,

```text
||KT_X||_HS^2
 =Tr(KT_XT_X^*K^*)
 <=C_X Tr(KK^*)=C_X||K||_HS^2.                       (1.4)
```

Finally `||K||_HS^2<=rank(K)||K||^2`.  QED.

The Hilbert--Schmidt form in (1.3) is more general than the rank form.  The
latter is the one used for a rank-`m` conditional expectation, whose
operator norm is one.

### Proposition 1.2 (same-packet matching firewall)

Let `S` be an undirected matching on `W`, let `|lambda_e|<=L`, and suppose
`rank(K)<=m`.  Then

```text
sum_(e={u,v} in S) |lambda_e <KX_u,KX_v>|
 <=(L/2) sum_(w in vertices(S))||KX_w||^2
 <=(LC_X/2)||K||_HS^2
 <=LC_Xm||K||^2/2.                                   (1.5)
```

#### Proof

Apply

```text
2|<a,b>|<=||a||^2+||b||^2                           (1.6)
```

on each edge.  Every vertex occurs in at most one edge, so the resulting
energies are counted once.  Lemma 1.1 finishes the proof.  QED.

The selector may be arbitrary or adaptive in this proposition.  Uniformity
comes from the global finite-rank Bessel energy, not from a convergence
argument for the selector.

The same firewall has a purely PSD matrix form.  If `G>=0`, then

```text
|G_(u,v)|<=sqrt(G_(u,u)G_(v,v))
           <=[G_(u,u)+G_(v,v)]/2.                  (1.6a)
```

Consequently every matching satisfies

```text
sum_({u,v} in S)|G_(u,v)|<=Tr(G)/2
 <=rank(G)||G||_op/2.                               (1.6b)
```

For `G_(u,v)=<KX_u,KX_v>`, Lemma 1.1 gives the sharper provenance
bound on the trace.  Formula (1.6b) also shows exactly why **rank alone** is
not a firewall: the top eigenvalue must remain bounded.  The rank-one
physical stress in Section 4 has operator norm `N`.

### Proposition 1.3 (polarized matching firewall)

Let `(X_w)` and `(Y_w)` be respectively `C_X`- and `C_Y`-Bessel.  Orient a
matching `S` and let

```text
y_u=K_LX_u,              z_v=K_RY_v.                (1.7)
```

Then

```text
sum_((u,v) in S)|lambda_(u,v)<y_u,z_v>|
 <=L [sum_((u,v) in S)||y_u||^2]^(1/2)
       [sum_((u,v) in S)||z_v||^2]^(1/2)
 <=L sqrt(C_X C_Y)||K_L||_HS||K_R||_HS.             (1.8)
```

In particular, if `K_L,K_R` are contractions of ranks `m_L,m_R`, the last
line is at most

```text
L sqrt(C_X C_Y m_Lm_R).                              (1.9)
```

#### Proof

Cauchy--Schwarz over the matching edges gives the first inequality.  The
source vertices are distinct and the target vertices are distinct, so both
partial energy sums are bounded by their full sums.  Apply Lemma 1.1 on the
two sides.  QED.

This is the correctly typed polarized statement.  It does not follow if
the displayed physical columns merely lie in an `m`-dimensional space;
they must be images of Bessel packets under uniformly bounded finite-rank
maps, or obey the corresponding energy bound directly.

### Corollary 1.4 (the literal R-749 grouped side)

The hierarchy word identity gives

```text
<J_uq,J_vq>=1_(u=v)||q||_2^2.                        (1.10)
```

Thus `(J_wq)` is `||q||_2^2`-Bessel.  For the R-749 label projection
`P_d`, `rank(P_d)<=m` and `||P_d||=1`.  Every matching `S_d` therefore
satisfies

```text
M_N^(-1/2)sum_({u,v} in S_d)
 |<P_dJ_uq,P_dJ_vq>|
 <=m||q||_2^2/(2sqrt(M_N))=O(m/N).                  (1.11)
```

This is compatible with the positive complete grouped response.  If
`g_w=P_dJ_wq`, then

```text
N^(-1)sum_(u!=v)<g_u,g_v>
 =||P_d[N^(-1/2)sum_wJ_wq]||^2
  -N^(-1)sum_w||g_w||^2.                            (1.12)
```

The first term can be order one while the second is `O(m/N)`.  There are
`Theta(N^2)` complete off-word entries but only `O(N)` edges in a matching.
The firewall says that a fixed-rank grouped response cannot concentrate its
order-one normalization on such a matching.

### Corollary 1.5 (literal bounded-reader physical features)

There is a sidewise extension already implicit in R-750.  Suppose

```text
ell_w=C_LX_w^L,              r_w=C_RX_w^R,           (1.13)
```

where the two word packets are respectively `C_L^word`- and
`C_R^word`-Bessel, and the feature analysis maps obey

```text
||C_L||_HS^2<=A_L,           ||C_R||_HS^2<=A_R.     (1.14)
```

Then every oriented matching satisfies

```text
sum_((u,v) in S)|<ell_u,r_v>|
 <=sqrt(C_L^word C_R^word A_LA_R).                  (1.15)
```

Indeed Lemma 1.1 bounds the total column energies on both sides and one
applies Cauchy--Schwarz over the matching.  For a fixed rare-atom catalogue,
R-750 obtains (1.14) from the uniformly bounded normalized atom readers;
the recursive one-`T` Gram choice supplies the word-packet Bessel bounds.
Thus a physical scalar which really is the matching restriction of those
literal one-arm atom-feature matrices is `O(1/N)` after the critical
normalization, even when its matching is adaptive.

This corollary is a typing test, not an identification theorem.  R-750's
cross-FER audit records that a general polarization of the actual
interleaved scalar need not have the common-label/one-arm provenance in
(1.13).  A positive critical matching therefore proves that this literal
identification has not yet been made.

---

## 2. The exact grouped-to-physical defect identity

The next statement is finite algebra.  Its hypotheses are deliberately
strong enough to expose the typing which the graph proof must supply.

Let one response Hilbert space `E_d` contain grouped columns `g_w`, left
physical columns `ell_w`, and right physical columns `r_w`.  Put

```text
Delta_w^L=ell_w-g_w,            Delta_w^R=r_w-g_w.  (2.1)
```

Let `S_d` be an oriented matching and let the phases `lambda_e`,
`|lambda_e|<=L`, be identified in this same finite chart.  They may be
selected after the arrays are displayed for the algebra below.  Define

```text
Q_grp(S)=M_N^(-1/2)sum_((u,v) in S)
              lambda_(u,v)<g_u,g_v>,

Q_phys(S)=M_N^(-1/2)sum_((u,v) in S)
              lambda_(u,v)<ell_u,r_v>.              (2.2)
```

There are two exact telescopes:

```text
<ell_u,r_v>-<g_u,g_v>
 =<Delta_u^L,r_v>+<g_u,Delta_v^R>                   (2.3)

 =<Delta_u^L,g_v>+<g_u,Delta_v^R>
   +<Delta_u^L,Delta_v^R>.                          (2.4)
```

Write the corresponding normalized sum as `D_transport(S)`.  Then

```text
Q_phys(S)=Q_grp(S)+D_transport(S).                  (2.5)
```

### Proposition 2.1 (conditional positive-defect reduction)

Assume the common-chart representation (2.2), the grouped Bessel/rank
hypotheses of Proposition 1.2 or 1.3 with ranks fixed independently of
`N`, and

```text
Re Q_phys(S_d)>=c>0.                                 (2.6)
```

Then

```text
Re D_transport(S_d)>=c-o(1).                        (2.7)
```

#### Proof

The grouped firewall gives `Q_grp(S_d)=o(1)` uniformly in `S_d` and its
bounded phases.  Take real parts in (2.5).  QED.

The conclusion is genuinely useful: a physical critical matching, if it is
in the same chart, locates a macroscopic failure of grouped-to-physical
transport.  It is not yet a decay theorem for that failure.

### 2.1 The response-weighted swap seminorm would be sufficient

Regard the three column families as matrices `A_G,A_L,A_R` with columns
`g_w,ell_w,r_w`.  Cauchy--Schwarz in (2.3) gives, for **every** matching,

```text
|D_transport(S)|
 <=L M_N^(-1/2)[
      ||A_L-A_G||_HS ||A_R||_HS
     +||A_G||_HS ||A_R-A_G||_HS].                   (2.8)
```

Hence the R-749 response-weighted transport scale

```text
N^(-1/2)||A_L-A_G||_HS=o(1),
N^(-1/2)||A_R-A_G||_HS=o(1),                         (2.9)
```

together with `||A_G||_HS+||A_R||_HS=O(sqrt(N))`, kills (2.8)
uniformly over adaptive matchings.  This is a restricted consequence of the
open AFS seminorm, not something supplied by rank alone.

Conversely, suppose `||A_R||_HS^2<=C_RN`, the grouped energy is `O(m)`,
the phases are uniformly bounded, and `|D_transport(S)|>=c`.  Since
`||A_R-A_G||_HS=O(sqrt(N)+sqrt(m))`, the second term of (2.3) is
`O(sqrt(m/N))` after normalization.  The first term must therefore have
size at least `c-o(1)`, which forces

```text
sum_(u in sources(S))||Delta_u^L||^2=Omega(N).       (2.10)
```

Thus a critical defect is not a finite collection of small column errors.
It is a macroscopic restricted transport-energy failure.  Turning (2.10)
into a fixed graph reader is the origin problem.

---

## 3. Why the actual protected scalar is not yet in (2.2)

The R-749 grouped feature has an exact type:

```text
g_w=P_dJ_wq.                                        (3.1)
```

Its finite-rank/Bessel provenance survives the atom-coordinate rewrite.
The physical critical object isolated by R-773 has a different displayed
type.  On an exact-gap edge it is

```text
a_e=<m_d,|h_e|^2>,                                  (3.2)
```

and the many-thin-gap scalar is a weighted sum of these diagonal squares.
In the R-774 physical-arm notation one instead sees

```text
a_e=<z_e,A_m z_e>,             A_m=Q^*M_mQ.          (3.3)
```

Even if `(z_e)` is Bessel, `A_m` is only bounded.  On a non-atomic factor
copy, multiplication by a nonzero mark is generally noncompact and not
Hilbert--Schmidt.  A Bessel packet does not bound the diagonal quadratic
trace in (3.3).

Equations (3.2)--(3.3) are not automatically the off-diagonal word Gram

```text
<ell_u,r_v>                                         (3.4)
```

of (2.2).  Producing (3.4) with the same edge, mark, conditional source,
polarization and graph row is already a release/intertwining statement.  A
formal relabeling of edge responses as columns loses the grouped projection
`P_dJ_wq`; a polarization of `M_m` produces an indefinite bounded reader,
not a finite-rank Bessel map.

There is a second, independent issue.  An algebraic polarization of the
R-749 interleaved scalar may use a fixed finite coordinate alphabet, but

```text
rank of their coordinate matrix <=m
```

does not imply

```text
sum_w||ell_w||^2=O(m)                               (3.5)
```

or a depth-uniform Bessel synthesis bound.  The grouped estimate (1.3)
uses that the columns are the image of the orthogonal word packet under one
contraction.  If the physical columns have the literal bounded-reader
factorization of Corollary 1.5, R-750 supplies the corresponding energy and
the matching vanishes.  What remains unlicensed is identifying the actual
marked quadratic/polarized scalar with those columns in one common-label
chart.  The missing physical swap is exactly where that provenance can be
lost.

Finally, the matching support and its phases must be fixed at the correct
quantifier location.  The no-free/protected sector is isolated after a
finite telescope, graph clustering and positivity/polarization selection.
Ordinary graph WOT controls each test frozen before the later row.  It does
not control

```text
sup_(S in a growing matching catalogue)|D_transport(S)|.       (3.6)
```

Calling the selected `S_d` finite at each depth does not repair (3.6).
The selector can encode `Theta(N)` future edge decisions.

This is consistent with the earlier endpoint and collision audits.  R-753
keeps the retained physical scalar on one common coupled row and leaves its
positive endpoint mean as an origin statement; internal word-gap dispersion
does not manufacture that mean.  R-757 can restrict its protected PSD Gram
by a fixed finite union of source-incidence patterns, but explicitly does
not license an arbitrary entrywise mask selected after the compiler `K`.
Neither result turns the algebraically selected matching in (2.5) into a
previsible graph selector.

---

## 4. Fixed-rank stress: rank without physical Bessel control

Let `N` be even, `W={1,...,N}`, `X_w=e_w` in `ell_2(W)`, and

```text
v=N^(-1/2)sum_we_w,               P=|v><v|.          (4.1)
```

Then `P` is a rank-one orthogonal projection and

```text
g_w=Pe_w=N^(-1/2)v,
<g_u,g_v>=1/N.                                      (4.2)
```

The complete grouped off-word coefficient is

```text
N^(-1)sum_(u!=v)<g_u,g_v>=(N-1)/N ->1.              (4.3)
```

For every perfect matching `S`, however,

```text
M_N^(-1/2)sum_({u,v} in S)<g_u,g_v>
 =1/[2sqrt(M_N)] ->0.                               (4.4)
```

Now put `ell_w=r_w=f` for one unit vector `f`.  These physical columns also
have rank one, but their Bessel constant is `N`:

```text
sum_w|<f,ell_w>|^2=N.                               (4.5)
```

For the same fixed perfect matching,

```text
M_N^(-1/2)sum_({u,v} in S)<ell_u,r_v>
 =N/[2sqrt(M_N)] ->1/sqrt(2).                       (4.6)
```

Thus fixed rank on both displayed coordinate matrices does not control the
matching.  What distinguishes (4.2) from (4.5) is the grouped orthogonal-
packet contraction, not dimension.  This is an abstract response-array
stress, not a one-`T` graph construction.  In particular, the physical
rank-one family violates the bounded-reader/word-Bessel premise of R-750;
it does not contradict Corollary 1.5.

---

## 5. Adaptive-selector stress with a uniform Bessel bound

The previous stress violates physical Bessel control.  The next one keeps
a uniform Bessel constant and isolates the selector quantifier.

Let `Pi` be a perfect matching on `W`.  Give every edge `e in Pi` an
orthonormal vector `f_e` and set

```text
y_w^Pi=f_e             when w is an endpoint of e.  (5.1)
```

Every basis vector occurs exactly twice, so for all `h`,

```text
sum_w|<h,y_w^Pi>|^2=2||h||^2.                       (5.2)
```

The Gram is positive semidefinite and has the exact off-diagonal pattern

```text
<y_u^Pi,y_v^Pi>=1_({u,v} in Pi)       (u!=v).       (5.3)
```

The selector which reads the displayed Gram chooses `S=Pi` and obtains

```text
M_N^(-1/2)sum_(e in Pi)<y_u^Pi,y_v^Pi>
 =N/[2sqrt(M_N)] ->1/sqrt(2).                       (5.4)
```

In contrast, freeze any perfect matching `S_0` before choosing `Pi`
uniformly.  A fixed edge belongs to a uniform perfect matching with
probability `1/(N-1)`.  Hence

```text
E |S_0 intersect Pi|=N/[2(N-1)],
E [M_N^(-1/2)sum_(e in S_0)<y_u^Pi,y_v^Pi>]
 =O(1/N).                                           (5.5)
```

More strongly, for any previously frozen catalogue
`S_1,...,S_K` and `N>2`, there is a `Pi` such that

```text
sum_(j=1)^K|S_j intersect Pi|<=KN/[2(N-1)]<K.       (5.6)
```

Thus every one of the `K` frozen normalized tests is `O(K/N)`, while the
adaptive test (5.4) is critical.  The frozen responses vanish when
`K=K_N=o(N)`.  In particular, a recursive construction can defeat any
stagewise finite catalogue selected at an earlier stage by choosing the
next word size so that `N/K_N->infinity`, and then choosing its current
matching from the newly displayed Gram.  The claim is deliberately not
uniform over arbitrary growing catalogues: a catalogue containing all
perfect matchings necessarily contains `Pi`.

One may place the grouped rank-one family (4.2) and the physical family
(5.1) in orthogonal summands of one ambient response space.  Then (4.3)
remains positive, every grouped matching is negligible, the physical
adaptive matching is critical, and (2.5) records an order-one transport
defect.  Along the diagonal `K_N=o(N)`, no selector in the earlier frozen
catalogue sees a nonvanishing normalized defect.

The scope is precise.  This finite PSD/Bessel construction has no claimed
R-730 word-time, conditional-source or one-transformation provenance.  It
refutes only the soft implication

```text
depth-uniform Bessel + decay for every frozen finite selector catalogue
 -> decay for the subsequently selected critical matching.             (5.7)
```

Uniform finite **rank plus** Bessel would exclude (5.4) by Section 1.  The
physical family (5.1) has rank `N/2`; the rank-one physical stress of
Section 4 instead loses Bessel.  These are the two exact ways the grouped
firewall can fail during transport.

---

## 6. Reader-last and Bessel audit of the defect

### 6.1 What reader-last would prove

Suppose, in addition to the common-chart identity, that
`D_transport(S_d)` is an exact **fixed finite** sum of R-767 raw insertion
terms, and every nonzero term has an external root-neutral/remote-active
coordinate which is reader-last in its target ordered limit.  R-773's
termwise fan lemma then kills every term.  The reader and the reader-last
coordinate may depend on the term; finite linearity is sufficient.

This conditional conclusion is valid.  It would contradict (2.7) and
eliminate the physical matching.

### 6.2 Why the premise is not registered

R-774's reader-last exhaustion audit gives five coordinate classes.  Only
the genuinely reader-last class is eliminated.  There are also matching-row
coordinates, reader-changing/protected coordinates, late-free coordinates
strictly after the matching reader, and the genuine no-free lock.  The
late-free sector is disjoint from the no-free critical matching sector and
can have bulk Cartesian size.  Moving it before the reader is precisely an
unproved order-exchange/WAP statement.

Using the opposite grouped order does not kill the same scalar.  If `J`
exchanges replicas, the exact identity is

```text
Lambda_AB(Jq)=conjugate(Lambda_BA(q)),               (6.1)
```

so reverse-order decay of `q` kills its partner `Jq` in the target order,
not `q` itself.  The R-774 triangular counterchart shows that positivity and
transpose closure do not repair this mismatch.

An adaptive matching indicator also becomes part of the moving reader if it
is inserted after the physical Gram is known.  Expanding it edge by edge
produces `Theta(N)` terms and no uniform rate; calling that expansion finite
at each depth is not the fixed finite catalogue required by reader-last
decay.  Stress (5.1)--(5.6) is the exact finite-array version of this loss.

### 6.3 What Bessel would prove, and what it does not

If the transported physical columns retained a uniformly bounded
finite-rank Bessel representation, Proposition 1.2 or 1.3 would kill every
matching, adaptive or not.  Thus that strong conclusion is sufficient.

Separate Bessel control of edge vectors is weaker.  It does not bound a
diagonal trace through an arbitrary bounded reader.  In R-774 this is the
non-Schatten firewall for `A_m=Q^*M_mQ`; in (5.1) it is visible in the
rank-`N/2` PSD Gram itself.  A Bessel bound controls coherent synthesis,
whereas the adaptive matching trace chooses one positive diagonal block per
edge.

Consequently neither of the following arrows is valid:

```text
physical Bessel packet + bounded quadratic reader
 -> O(1) sum of matching diagonal responses;

termwise decay for every selector frozen before the row
 -> decay for a matching selector chosen after the row.        (6.2)
```

---

## 7. Corrected handoff

The finite-rank argument sharpens the remaining origin gate but does not
replace it.  The exact ledger is

```text
orthogonal/Bessel grouped word packet + rank-m label projection
 -> O(m) total projected energy;                              PROVED

the preceding line + any matching
 -> O(m/N) normalized grouped matching trace;                 PROVED

literal R750 bounded-reader physical atom-feature provenance
+ any matching
 -> O(1/N) normalized physical matching trace;                PROVED

same-chart physical matching scalar + same identified selector/phases
+ positive critical physical trace
 -> positive matching-supported transport defect;            PROVED,
                                                    even if adaptive

positive algebraic transport defect
 -> selector legally frozen before the controlling graph row; NO ARROW

R749 full response-weighted HS swap seminorm
 -> uniform decay of that defect, even for adaptive matchings; SUFFICIENT

finite coordinate rank of arbitrary polarization factors alone
 -> physical matching decay;                                  FALSE
                                                    rank-one stress

physical Bessel bound + every frozen finite selector test
 -> adaptive matching decay;                                  FALSE
                                                    PSD matching stress

actual R773/R774 marked quadratic scalar
 -> same-chart off-diagonal Gram (2.2);                        NO ARROW

positive transport defect
 -> fixed finite reader-last raw term;                         NO ARROW

opposite grouped order / replica transpose
 -> same-component target-order decay;                         FALSE

uniform finite-rank Bessel transport or a legally fixed
reader-last/synchronized-root release of the defect
 -> critical physical matching decay.                         SUFFICIENT,
                                                               OPEN
```

The shortest new lemma is therefore not merely a finite-rank estimate; that
estimate is now complete.  It is the bridge (0.5), with the quantifier
`selector fixed before the controlling row` or with a genuinely uniform
matching norm that makes this order irrelevant.

The companion checker
`verify_r775_grouped_matching_defect_attack.py` verifies the exact rank-one
grouped response, the matching normalizations, the transport telescopes,
the Bessel-two PSD matching Gram, and the frozen-catalogue overlap average.

**Status:** R-775 primary.  No universal multiple-mixing conclusion is
claimed.
