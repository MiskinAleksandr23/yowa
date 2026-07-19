# Hostile audit of the complete R-775 bundle

## 0. Verdict

**PASS WITH BINDING QUALIFICATIONS.**

The three R-775 primaries were recomputed independently:

```text
r775_grouped_matching_defect_attack.md
r775_same_order_origin_self_transpose_attack.md
r775_post_reader_finite_lookahead_attack.md
```

Their exact finite claims survive the audit.  In particular:

1. a `C`-Bessel packet followed by a rank-`m` contraction has total
   projected energy at most `Cm`, so every matching has normalized grouped
   mass `O(m/N)`;
2. the bound is uniform over a matching and bounded phases chosen after the
   finite grouped Gram is displayed;
3. a positive physical matching gives a positive transport defect only
   after the physical and grouped scalars, selector and phases have been
   identified in one common chart;
4. transverse all-two incidence has the stated corner counts and cannot be
   a literal marked fixed point of completed-replica complement at `r>=3`;
5. the Bernoulli/Walsh table really has values `1` and `0` in the two
   displayed active orders;
6. cutoff, Koopman-block, tail-projection and diagonal-trace stresses are
   exact; and
7. a correctly typed factorization through one fixed reflexive space does
   have the double-limit property.

Two scope defects were found and patched before this audit was frozen.

```text
adaptive matching stress:
  frozen catalogue decay requires K_N=o(N), or a diagonal N/K_N->infinity;

Walsh insertion stress:
  the nine ordinary colors and base f_* are translates of chi_0,
  whereas d=U^L f_*-U^R f_* is a difference of two translates.
```

The first correction is material: an unrestricted finite catalogue at each
`N` may contain all perfect matchings and therefore the adaptive matching
itself.  The second prevents the special coboundary from being mislabeled as
one translate.

The audit does **not** validate any of the following arrows:

```text
finite physical output dimension -> physical Bessel energy;
positive protected quadratic response -> common-chart off-diagonal Gram;
adaptive algebraic selector -> selector previsible before a graph row;
one-T finite-row Walsh syntax -> one cofinal bad graph sequence;
pointwise graph convergence + suffix cofinality -> self-closing packet;
level commutativity -> legal marked level permutation;
weak compactness of two moving legs -> reflexive factorization of the table.
```

Accordingly the bundle sharpens the obstruction but proves neither universal
multiple mixing nor a counterexample.

---

## 1. Audited state and hashes

After the two corrections, the primary hashes are

```text
98ca4a365db8b11a4b07e11965e7303b0b3c54a2921b8d09956098cbe2d3a2e8
  r775_grouped_matching_defect_attack.md

bf4820cc13dbb081dc6d06495bf949d704d97d5fa0a1c9b8aa81dbaa3da25385
  r775_same_order_origin_self_transpose_attack.md

c27e9892d0746dfffe78f8b1f5126a1e8c7bf1df6daaf70c56143f728d4e4240
  r775_post_reader_finite_lookahead_attack.md
```

All three primary checkers and all three primary manifests pass after the
patches.  The companion hostile checker recomputes the finite claims rather
than importing the primary checker functions.

---

## 2. Grouped finite-rank matching firewall

### 2.1 Energy and same-packet matching bound

Let `T_X:ell_2(W)->H` synthesize a `C_X`-Bessel family.  Then

```text
T_X T_X^* <= C_X I.
```

For `K:H->E`,

```text
sum_w ||KX_w||^2
 = ||KT_X||_HS^2
 = Tr(KT_XT_X^*K^*)
 <= C_X ||K||_HS^2
 <= C_X rank(K)||K||^2.                         (2.1)
```

For a matching `S`, every vertex is counted at most once, hence

```text
sum_({u,v} in S)|<KX_u,KX_v>|
 <= (1/2)sum_(w in vertices(S))||KX_w||^2
 <= C_X||K||_HS^2/2.                              (2.2)
```

No selector measurability or previsibility enters (2.2).  It is a
simultaneous finite inequality for all matchings of the displayed Gram.
This verifies the primary's claim that an adaptive selector is harmless on
the already typed grouped side.

For R-749, `X_w=J_wq` is orthogonal with squared norm `||q||_2^2`, and
`P_d` is a contraction of rank at most `m`.  Thus

```text
M_N^(-1/2) sum_(e in S)|<P_dJ_uq,P_dJ_vq>|
 <= m||q||_2^2/[2sqrt(binomial(N,2))]
 = O(m/N).                                         (2.3)
```

The decay conclusion requires `m/N->0`.  In the literal R-749 use, `m` is
frozen before the depth/word count tends to infinity.  A rank growing like
`N` would not be killed by (2.3).

### 2.2 Polarized typing

For two Bessel packets and maps into the **same** response Hilbert space,
Cauchy--Schwarz over oriented matching edges gives

```text
sum_((u,v) in S)|<K_LX_u,K_RY_v>|
 <= [sum_u||K_LX_u||^2]^(1/2)
    [sum_v||K_RY_v||^2]^(1/2)
 <= sqrt(C_XC_Y)||K_L||_HS||K_R||_HS.              (2.4)
```

The source and target vertices are separately distinct because `S` is a
matching.  Formula (2.4) needs actual Bessel synthesis provenance (or the
same total-energy estimate directly).  It does not follow from finite
coordinate dimension alone.  This qualification is stated correctly in
the primary.

### 2.3 Normalization stress

For `v=N^(-1/2)sum e_w`, `P=|v><v|`,

```text
Pe_w=N^(-1/2)v,
<Pe_u,Pe_v>=1/N.
```

Therefore

```text
N^(-1)sum_(u!=v)<Pe_u,Pe_v>=(N-1)/N,
M_N^(-1/2)sum_(e in S)<Pe_u,Pe_v>=1/[2sqrt(M_N)].   (2.5)
```

For physical columns all equal to a unit vector, the same perfect matching
instead gives

```text
N/[2sqrt(M_N)] -> 1/sqrt(2),                       (2.6)
```

but the synthesis Bessel constant and Gram operator norm are both `N`.
This verifies that rank one without a uniform Bessel/operator bound is not
the grouped firewall.

### 2.4 Transport identity and selector scope

With `Delta_u^L=ell_u-g_u`, `Delta_v^R=r_v-g_v`,

```text
<ell_u,r_v>-<g_u,g_v>
 =<Delta_u^L,r_v>+<g_u,Delta_v^R>
 =<Delta_u^L,g_v>+<g_u,Delta_v^R>
  +<Delta_u^L,Delta_v^R>.                          (2.7)
```

Summing (2.7) over any one identified selector and its bounded phases is
exact.  Hence a critical physical value and the uniform grouped bound force
a critical defect **conditional on this common-chart identification**.

The algebra does not say when that selector became available.  If its edge
mask is chosen only after the physical response or graph cluster is shown,
ordinary fixed-test graph convergence cannot be applied to it.  Expanding a
size-`Theta(N)` matching into individual tests also destroys the fixed
finite catalogue and rate required by reader-last decay.

### 2.5 Corrected adaptive-catalogue stress

For a perfect matching `Pi`, assign one orthonormal vector `f_e` to its two
endpoints.  The synthesis Bessel constant is exactly two, the Gram has rank
`N/2`, operator norm two, and

```text
G_(u,v)=1_({u,v} in Pi)       (u!=v).               (2.8)
```

A fixed matching has expected overlap

```text
E|S_0 intersect Pi|=N/[2(N-1)].                    (2.9)
```

For a frozen catalogue of `K` matchings there exists `Pi` with total
overlap at most `KN/[2(N-1)]<K`.  Thus every catalogue member is at most
`O(K/N)` after the critical normalization.  This tends to zero only for

```text
K=K_N=o(N).                                        (2.10)
```

The corrected primary now states (2.10) and the equivalent diagonal choice
`N/K_N->infinity`.  It expressly excludes an unrestricted growing catalogue.

---

## 3. Same-order marked transpose

### 3.1 Corner count

Let the root blocks of two transverse all-two matchings be `P_0,Q_0` and
put `t=|P_0 intersect Q_0|`.  Since both blocks have size two and cannot be
equal, `t` is zero or one.  Membership in the two root blocks gives

```text
n_01=t,
n_00=n_11=2-t,
n_10=2r-4+t,
n_10-n_01=2r-4.                                   (3.1)
```

Completed replica complement exchanges `10` and `01`, so (3.1) rules out a
literal occurrence-permutation fixed point for every `r>=3`.  It does not
rule out accidental equality after specially chosen colors are integrated;
the primary includes this qualification.

For the canonical alternating cycle, the count is

```text
(n_00,n_01,n_10,n_11)=(1,1,2r-3,1),               (3.2)
```

and at `r=5` it is `(1,1,7,1)` versus complement `(1,7,1,1)`.

### 3.2 Active transpose is a different marked chart

The R-766 active-axis transpose preserves the mixed corner types but adds
occurrence-dependent offsets.  On the side pair one can have

```text
(Delta_00,Delta_11)=(L_i-R_i,R_i-L_i),             (3.3)
```

with zero offsets on mixed corners.  When `L_i!=R_i`, (3.3) is not a common
source translation.  It also changes the common matching reader from the
`P` chart to the `Q` chart and changes the inverse-shifted remote tail.
Same-`T` stationarity removes one common translation, not (3.3).

Thus graph origin alone gives no equality between the two conditional
operators or their nested values.  The primary correctly treats the
same-order origin transfer as an open lemma.

### 3.3 Independent Walsh recomputation

At `r=5`, use canonical edges

```text
e_i=(P_i,Q_i),       o_i=(P_i,Q_(i-1)),
tau_(P_i,Q_j)(a,b)=ia+jb,
S_j=10000j.
```

At `(a,b)=(10,100)`, every ordinary edge in `Q_j` is shifted to `chi_(S_j)`.
For `x_*=o_1`, take

```text
L=1000, R=1777,
f_*=chi_(S_0-tau_(x_*)(10,100)-L),
d=U^Lf_*-U^Rf_*.
```

The `L` branch has every `S_j` exactly twice, so its Bernoulli character
moment is one.  The `R` branch has the additional unmatched coordinate
`777`, so its moment is zero.  Therefore

```text
G(10,100)=1-0=1.                                   (3.4)
```

After swapping to `(100,10)`, final coordinate increments are zero on
`e_i`, `90` on `o_i` for `1<=i<5`, and `-360` on `o_0`.  The spacing by
`10000` and the extra `777` make all ten coordinates distinct in both
branches, hence

```text
G(100,10)=0-0=0.                                   (3.5)
```

In every displayed branch/order, the two coordinates in each `P` block are
distinct, so its quadratic payload is centered and the displayed product is
full-top in those blocks.

The corrected provenance is:

```text
nine ordinary base colors and f_*: translates of chi_0;
d: difference of two centered translates.
```

The offsets were selected for the named finite row.  This is an exact
finite-stage identity stress, not a previsible cofinal graph construction.

### 3.4 Two-order orbit algebra

For the antilinear completed-replica involution,

```text
Lambda_AB(Jq)=conjugate(Lambda_BA(q)).              (3.6)
```

If reverse-order reader-last decay gives `Lambda_BA(q)=0` while
`Lambda_AB(q)=L`, then `Lambda_AB(Jq)=0`.  Both the `J`-even and `J`-odd
orbit combinations retain the component `L` in target order.  Finite
closure therefore does not transfer the zero to the same raw component.

---

## 4. Post-reader finite lookahead

### 4.1 Exact quantifier obstruction

The existing implications have the forms

```text
finite future catalogue T fixed -> choose graph row m;
graph row m fixed -> choose legal suffix t beyond B(m).
```

They do not imply that a member of the already frozen `T` remains beyond
the threshold discovered after `m` is chosen.  The table

```text
H_b(m,t)=1_(t>=b(m)),                               (4.1)
```

with increasing `b(m)->infinity` has ordered limits one and zero.  For
every finite `T`, choose `m` with `b(m)>max T`: all frozen tests see zero,
while none belongs to the future tail of that row.  With `b(m)=m`,

```text
H(2i,2j-1)=1_(i<j).                                (4.2)
```

Larger finite intervals, a gliding-hump tree and Ramsey thinning preserve
this orientation.  The stress is a logical countermodel to the proposed
inference; it is not asserted to be the actual R-767 raw table.

### 4.2 Same-transformation stresses

For Bernoulli coordinates and

```text
G_L=L^(-1/2)sum_(k=1)^L X_k,
```

orthogonality gives exactly

```text
<U^mG_L,G_L>=(L-m)_+/L.                            (4.3)
```

The two iterated limits are one and zero.  This family has Walsh degree one
and bounded `L2` norm, but `||G_L||_infinity=sqrt(L)`.

For odd-block majority signs, the readers are bounded by one and centered.
For fixed `m`, anti-concentration of the common block gives

```text
P(U^mF_L!=F_L)<=(2m+1)/sqrt(L-m),                  (4.4)
```

so the first iterated limit is one; disjoint blocks give zero in the other
order.  Here Walsh degree grows with `L`.  Thus the two stresses do not
jointly provide uniform degree and uniform `L-infinity`, a qualification
correctly stated in the primary.

### 4.3 Tail projection and trace firewall

For the future conditional expectation `P_m` and `e_t=X_t`,

```text
P_m ->0 strongly on L2_0,
<e_t,P_me_t>=1_(t>=m).                              (4.5)
```

This combines bounded degree-one readers with strong operator convergence,
but `P_m` is not claimed to be the literal finite graph pullback.

If `T` has `M` indices beyond `m`, then

```text
K_T=M^(-1)sum_(t in T)|e_t><e_t|,
||K_T||_1=1,
||K_T||_2=M^(-1/2),
Tr(P_mK_T)=1.                                       (4.6)
```

Thus Hilbert--Schmidt diffusion of the moving diagonal does not control its
pairing with the non-Schatten projection.  Averaging the two Hilbert legs
before taking the quadratic response inserts cross terms and yields `1/M`,
not the original diagonal average one.

### 4.4 Reflexive double-limit boundary

Suppose the **complete** table, in one fixed typed chart, is

```text
D(m,t)=x_m(y_t),
sup_m||x_m||_(X*)<infinity,
sup_t||y_t||_X<infinity,
```

where `X` is reflexive and both iterated limits exist.  Choose weakly
convergent subnets `x_m->x` in `X*` and `y_t->y` in `X`.  For fixed `m`,
the `t`-limit equals `x_m(y)`; taking the `m`-subnet gives `x(y)`.  In the
other order, the `m`-limit at fixed `t` is `x(y_t)`, and the `t`-subnet
again gives `x(y)`.  Existing full limits agree with subnet limits.

This verifies the positive boundary.  It depends on all of the words
`complete`, `one fixed typed chart`, `reflexive`, `uniformly bounded`, and
`both iterated limits exist`.  Merely placing each moving leg in some
Hilbert space does not establish such a factorization.

The cutoff table itself factors through the nonreflexive space `c_0`:
take `y_t=1_{[1,t]}` and the coordinate functional `x_m=e_m^*`.  Then
`x_m(y_t)=1_(m<=t)`.  This makes reflexivity a genuine hypothesis rather
than a formal decoration.

### 4.5 Level permutation legality

Commutativity of powers gives a finite identity only after simultaneously
permuting the level variables and the complete marked datum.  It relates

```text
(original chart, original order)
to
(transported chart, permuted order),
```

not two orders of the same raw component.

For `p_i(n)=iB^n`, `B>2r-1`, increasing exponent tuples satisfy the
dominance recursion because the next scale dominates twice the total old
spread.  Reversal installs a smaller scale after a larger one and normally
violates the same inequality immediately.  Relabeling first and selecting
new increasing values constructs a new legal witness; identifying its
ordered scalar with the old one is the missing order-exchange statement.

Finite symmetrization only averages post-reader and reader-last orbit
members.  Without an exact coefficient identity or signed cancellation, a
zero average component does not kill the original post-reader value.

---

## 5. Binding qualifications and remaining gates

The following qualifications are part of the audit verdict.

1. The grouped matching estimate is uniform over adaptive selectors only
   after one Bessel packet, bounded finite-rank map and common codomain have
   been typed.  It says nothing about arbitrary physical polarizations.
2. Normalized decay needs `m/N->0`; literal R-749 freezes `m`, but a rank of
   order `N` is outside the conclusion.
3. The transport identity is algebraically uniform in the selector.  Graph
   convergence is not: its test must be frozen at the licensed earlier
   quantifier location, unless a genuinely uniform matching norm is proved.
4. The PSD adaptive stress defeats catalogues only along `K_N=o(N)` (or a
   chosen diagonal `N/K_N->infinity`).
5. Corner counts forbid a literal marked address fixed point, not every
   accidental scalar equality after integration.
6. The Walsh stress is frozen-row and its insertion is a difference of two
   translates.  It has no cofinal/previsible graph claim.
7. The degree-one Koopman block is not uniformly bounded; the bounded
   majority block has growing degree; the strong tail projection is not the
   registered graph algebra map.
8. The reflexive theorem requires a fixed factorization of the complete
   two-variable table, not separate weak compactness of its moving pieces.
9. A level permutation must transport insertion, offsets, atom, reader,
   inverse-shifted tail and response coefficient, and it need not preserve
   R-730 legality.

After these qualifications, the live positive exits remain exactly:

```text
G_grouped-matching-defect-release;
G_same-order-origin-transfer;
G_post-reader-self-closing-packet;
or a typed reflexive/WAP/compact-leg factorization of the actual raw table.
```

None is proved by R-775.  They are not interchangeable without an additional
same-chart origin theorem.  The complete R-775 bundle therefore passes as a
no-go reduction and conditional-bound package only.

**Status:** hostile audit of R-775.  No proof or counterexample to the
universal multiple-mixing implication is claimed.

