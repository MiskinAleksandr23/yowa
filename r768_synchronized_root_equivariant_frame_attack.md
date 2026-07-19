# R-768: synchronized-root coboundary and equivariant-frame attack

## 0. Verdict

The special side-corner leaf supplied by R-766A has more structure than an
arbitrary R-766B singleton payload.  In the exact notation of the remaining
coefficient,

```text
D_n=<x_n,K_(d_(L,R))h_n>,
x_n=U^[q_w(n)]f_y,
K_g=P_0 M_g V_kappa P_top,
d_(L,R)=U^L f_*-U^R f_*.                           (0.1)
```

Let `mathcal R=U_0^[tensor(r-1)]` be the remote top representation.  The
intertwining identity `V_kappa mathcal R^t=U^tV_kappa` gives exactly

```text
K_(U^t f_*)=U^tK_(f_*)mathcal R^(-t),               (0.2)

D_n=b_n(L)-b_n(R),
b_n(t)=<U^(-t)x_n,K_(f_*)mathcal R^(-t)h_n>.        (0.3)
```

Thus the coboundary is a difference of two **separately synchronized
diagonals**.  It is not a small `L2` vector, a compact commutator, or a
decoupled WAP difference.  Even when `|L-R|->infinity`, mixing and
centeredness of `f_*` give

```text
||d_(L,R)||_2^2 ->2||f_*||_2^2.                    (0.4)
```

An exact parity joining with product proper marginals has weakly-null
`x_n,h_n` and nevertheless `D_n=1`.  This stress is not a graph cluster of
the Bernoulli marginal, so it does not refute the graph-origin lemma.  It
does prove that coboundary form, proper marginals, diagonal invariance and
intertwining alone supply no decay.  The exact remaining statement is the
origin-sensitive stability

```text
b_n(L)-b_n(R)->0                                    (0.5)
```

on the physical surrounding scales.  By a two-test version of R-766B's
tracking lemma, failure of (0.5) is equivalent to the existence of a
nondecaying, accurately tracking difference of two literal graph diagonals.
Call this narrowed form
`G_PG-synchronized-root`; it remains **OPEN**.

There is also a genuine positive algebraic result for the proposed paired
quantizer.  Quantize both oriented flats and let transpose permute the pair
atom names.  After the R-749 rare floor `delta`, the symmetric numerical weights

```text
omega_gamma=1/max(p_gamma,p_(sigma gamma))          (0.6)
```

on the orbits with `max(p_gamma,p_(sigma gamma))>=delta` are bounded by
`delta^(-1)`.  They retain at least a factor `delta` of the rare-truncated
**grouped self-square** response, while their word diagonal remains
`O(m^2/N_d)`.  Thus threshold support and rare deletion do not obstruct
equivariant weights.

They do not solve the physical problem.  After interleaving, the scalar is
a cross-chart pairing of two arm readers, not the grouped self-square.
Transpose-equivariant atom names and invariant numerical weights do not
identify that cross chart.  Same, independent and opposite couplings of one
uniform two-atom equivariant label give cross responses `+1,0,-1`, with no
rare atoms and identical one-arm catalogues.  Replacing the cross pairing by
a self-square, or averaging the graph law with its transpose, changes the
physical coefficient/provenance.

The grouped catalogue is swap-closed.  Unless the grouped law itself is
exchangeable, this does **not** furnish a measure-preserving swap on the
grouped Hilbert space; only closure of the catalogue and symmetry of the
numerical weights are asserted.

Consequently

```text
paired equivariant label + symmetric weights
 -> positive grouped self-square fraction;                     PROVED

that grouped self-square
 -> positive physical interleaved cross response;              FALSE
                                          as a soft implication

E+E^transpose
 -> transport of positivity to the desired component;         FALSE
                                          without cross-chart input

literal graph origin + the synchronized root form (0.1)
 -> D_n->0;                                                     OPEN.
```

The paired construction can remove a formal atom-name asymmetry, but it
trades the problem for the already identified common-label/cross-chart gate.
No graph counterexample and no multiple-mixing theorem is obtained.

### Scope inherited from R-767

The hard-boundary chronology problem from R-749 is **CLOSED** in the scope
needed here: one freely chosen fixed-depth label and every prescribed finite
family of witness swap orders.  R-768 does not reopen that issue.  It uses
the frozen R-767 adaptive-quantizer package

```text
r767_adaptive_quantizer_chronology_attack.md
  ebf7bb9c76c47678aae285dc07bd325f7e24b30161ec795942d767b4d2435c80
verify_r767_adaptive_quantizer_chronology_attack.py
  d6c3a9d6f79792b19ea8c5c60db12ff539679a62973d1395bd5cbc1f8379589a
adaptive_quantizer_chronology_attack_r767.sha256
  72d6d8e321ad7dbd2561b4564723d5a8c9f1ec112847e167e264e49f5cdacf48
```

Only the later synchronized-root and physical cross-chart arrows are under
attack below.  No uniform whole-table boundary theorem is claimed or needed.

---

## 1. Exact synchronized-root identity

Fix the R-766B pure graph cluster `kappa`, its anchor conditional operator

```text
V_kappa:L2(mu^[r-1])->L2(mu),                       (1.1)
```

and the centered projections `P_top,P_0`.  Diagonal invariance of `kappa`
is exactly

```text
V_kappa mathcal R^t=U^tV_kappa.                    (1.2)
```

The centered projections commute with the corresponding Koopman actions,
and multiplication obeys

```text
M_(U^t f)=U^tM_fU^(-t).                             (1.3)
```

Therefore

```text
K_(U^t f)
 =P_0U^tM_fU^(-t)V_kappa P_top
 =U^tP_0M_fV_kappa mathcal R^(-t)P_top
 =U^tK_fmathcal R^(-t).                            (1.4)
```

Subtracting (1.4) at `t=L,R` proves (0.2), and moving the two anchor
unitaries to the first slot proves (0.3).

If `g=R-L`, the same operator can be written

```text
K_(d_(L,R))
 =U^L[K_f-U^gK_fmathcal R^(-g)]mathcal R^(-L).     (1.5)
```

The bracket is a conjugation defect of `K_f`, not the ordinary intertwiner
commutator `U^gK_f-K_fmathcal R^g`.  The latter would vanish for an
intertwiner.  The leaf-weighted `K_f` deliberately fails to intertwine
because multiplication by `f` singles out the root.

Nor is the leaf difference small.  For centered `f` and a mixing `T`,

```text
||U^L f-U^R f||_2^2
 =2||f||_2^2-2 Re<f,U^[R-L]f>
 ->2||f||_2^2                                      (1.6)
```

as `|R-L|->infinity`.  Calling (0.1) a coboundary records its algebraic
provenance; it supplies no norm gain.

---

## 2. Literal graph tracking gives an equivalence, not decay

Let `F_t(m,n)` be the original finite `2r`-occurrence graph moment whose
cluster limit has the leaf payload `U^t f_*`.  For every fixed triple
`(n,L,R)`, graph convergence gives

```text
lim_j[F_L(m_j,n)-F_R(m_j,n)]=D_n.                  (2.1)
```

### Lemma 2.1 (two-branch tracking)

For every sequences `n_l,L_l,R_l`, there is an increasing `j_l` such that

```text
|F_(L_l)(m_(j_l),n_l)-F_(R_l)(m_(j_l),n_l)-D_(n_l)|
 <1/l.                                             (2.2)
```

Every finite condition eventually valid in the graph-row variable `m` may
be imposed simultaneously.

#### Proof

After `n_l,L_l,R_l` are fixed, the two leaf choices give two fixed bounded
tensor tests.  Choose `j_l` beyond the convergence threshold for each test,
beyond `j_(l-1)`, and beyond the finite legality thresholds.  Make the two
individual errors smaller than `1/(2l)` and subtract.  QED.

It follows that a nonzero limsup in (0.5) is equivalent to the existence of
a nonzero accurately cluster-tracking diagonal difference in the literal
graph moments.  This is
stronger provenance than an arbitrary Hilbert diagonal, but the physical
diagonal still contains the full moving occurrence budget.  Lower-order
mixing controls either branch after the other moving data are frozen; it
does not compare the two synchronized branches in (2.2).

The exact narrowed gate is therefore:

### `G_PG-synchronized-root`

For the actual R-766 side-corner payloads and the actual nested surrounding
scales,

```text
<U^(-L)x_n,K_fmathcal R^(-L)h_n>
-<U^(-R)x_n,K_fmathcal R^(-R)h_n> ->0.             (2.3)
```

This is equivalent to the required coboundary coefficient decay and, by
Lemma 2.1, to the nonexistence of a nondecaying accurately tracking literal
two-branch diagonal.  Arbitrary graph-row diagonals need not track (2.3) and
may retain row artifacts.  The gate is narrower than arbitrary `G_PG-HA`,
but no registered theorem proves it.

---

## 3. Exact parity stress for the synchronized coboundary

Let `X` be the fair Bernoulli sign shift and let `kappa_par` be the invariant
`r`-joining defined pointwise by

```text
z_0(k)=product_(a=1)^(r-1) z_a(k),                 (3.1)
```

where the remote tracks are independent Bernoulli shifts.  Every proper
marginal is product.  For a nonempty finite `A subset Z`, write

```text
chi_A(z)=product_(k in A)z(k).                     (3.2)
```

The conditional operator of (3.1) satisfies

```text
V_(kappa_par)(tensor_(a=1)^(r-1)chi_A)=chi_A.       (3.3)
```

Choose distinct integers `L,R,q_n`, with `|q_n|->infinity`, and put

```text
f_*=chi_{0},
d_(L,R)=chi_{L}-chi_{R},
x_n=chi_{q_n},
h_n=tensor_(a=1)^(r-1)chi_{ {L,q_n} }.             (3.4)
```

Every remote factor is centered, so `P_top h_n=h_n`.  Equations (3.3)--(3.4)
give

```text
V h_n=chi_{ {L,q_n} },
d_(L,R)Vh_n=chi_{q_n}-chi_{ {R,L,q_n} }.           (3.5)
```

Both terms in the last expression are centered, hence `P_0` changes
nothing.  Walsh orthogonality now gives exactly

```text
<x_n,P_0M_(d_(L,R))Vh_n>=1.                        (3.6)
```

Meanwhile `x_n->0` weakly and `h_n->0` weakly.  The same construction may
use moving `L_l,R_l,q_l`, provided the `q_l` are distinct and the remote
supports `{L_l,q_l}` are pairwise distinct and escape every fixed finite
set; (3.6) stays one along that nested diagonal.

This stress satisfies diagonal invariance, product proper marginals, the
exact intertwiner identity, the special coboundary form and both weak-null
statements.  Its missing tag is literal separated graph origin for the
Bernoulli marginal.  That marginal mixes of all orders, so its nonproduct
parity joining cannot be such a graph cluster.  The example is an exact
barrier to a soft operator proof, not a counterexample to
`G_PG-synchronized-root`.

---

## 4. What the equivariant paired quantizer does prove

The adaptive-grid result R-767C permits one fixed-depth label to be chosen
after the finite family of unmarked ordered laws is extracted.  Include both
oriented clipped flat windows in the compact state:

```text
Z=(Z^0,Z^1),              transpose(Z^0,Z^1)=(Z^1,Z^0). (4.1)
```

Use the same scalar grid on the two components.  Its pair atoms are indexed
by `gamma=(i,j)`, with involution

```text
sigma(i,j)=(j,i).                                  (4.2)
```

Boundary-nullity can be imposed simultaneously on this larger finite state.
The number of atoms is at most `M=m^2`, still fixed before the large depth is
chosen.  Since the pair label refines the original first-coordinate label,
conditional projection onto it retains at least the original R-749 total
flat energy.  Its ordinary grouped word diagonal is at most
`M||q||_2^2/N_d`.

Let `p_gamma` be the pair-atom masses in the grouped law and let
`a_gamma=int_(C_gamma)v_d`.  After discarding `p_gamma<delta`, R-749's
fourth-moment estimate leaves a positive lower frame; denote its retained
total part by

```text
T_delta=sum_(p_gamma>=delta)|a_gamma|^2/p_gamma>=c>0. (4.3)
```

Define the swap-closed orbit set and symmetric weights

```text
R_delta={gamma:max(p_gamma,p_(sigma gamma))>=delta},
omega_gamma=1/max(p_gamma,p_(sigma gamma)).         (4.4)
```

Zero-zero orbits are omitted.  Then

```text
omega_(sigma gamma)=omega_gamma,
0<=omega_gamma<=delta^(-1),                         (4.5)
```

and for every originally retained atom

```text
omega_gamma |a_gamma|^2
 >=delta |a_gamma|^2/p_gamma.                      (4.6)
```

Consequently the symmetric positive frame

```text
S_sym=sum_(gamma in R_delta)
       omega_gamma |1_(C_gamma)><1_(C_gamma)|       (4.7)
```

satisfies

```text
<v_d,S_sym v_d> >=delta T_delta>=delta c.           (4.8)
```

On the orthogonal atom directions its eigenvalues are
`omega_gamma p_gamma<=1`.  Hence `0<=S_sym<=I`,
`rank(S_sym)<=M`, and for the grouped orthonormal word family

```text
N_d^(-1)sum_w<X_w,S_sym X_w>
 <=M||q||_2^2/N_d=o(1).                            (4.9)
```

Equations (4.4)--(4.9) are the precise positive result: a swap-closed
grouped catalogue with symmetric numerical weights gives a positive frame
that retains a fixed (possibly small) fraction of the grouped self-square.
It is not called a transpose-invariant operator without an exchangeable law
or a licensed swap unitary.  A tiny transpose-partner mass is not a problem;
the `max` denominator stays bounded on the orbit selected by (4.4).  There
is no rare-atom loss beyond the already paid R-749 loss.

---

## 5. Why the paired frame is not the physical cross response

The grouped expression (4.8) uses one reader on both sides.  After physical
interleaving there are two arm embeddings.  In the R-762 notation,

```text
C_LC_L^*=I,                 C_RC_R^*=I,
S_cross=C_LC_R^*,
physical flat term=<z_L,S_cross z_R>.              (5.1)
```

Atom names, masses and weights describe the two sidewise coordinate lists.
They do not determine `S_cross`.  Replacing (5.1) by the self-square
`<z,S_sym z>` silently sets the cross chart to the identity.  This is the
common-label premise of R-750, not a consequence of paired quantization.

### Exact equivariant two-atom stress

Let `Gamma={+,-}` with the transpose involution `sigma(+)=-`.  Give each
one-arm label the uniform law and use the invariant weights

```text
omega_+=omega_-=2.                                  (5.2)
```

There are no rare atoms for `delta<=1/2`.  On the centered direction
`z=2^(-1/2)(1,-1)`, three couplings of the same two one-arm catalogues give

```text
right label = left label:       <z,S_cross z>= 1,
right label independent:        <z,S_cross z>= 0,
right label = sigma(left):      <z,S_cross z>=-1.   (5.3)
```

All three have the same finite alphabet, invariant numerical weights,
uniform one-arm masses, exact continuity atoms and the same within-arm
positive frame.  Thus no positive fraction of the grouped self-square is
forced in the physical cross chart.

There is a separate support warning if one insists that symmetrization be a
subcatalogue dominated by one paired law.  Let `V` be uniform on `Z/3` and
`W=V+1 mod 3`.  The three atoms

```text
(0,1),(1,2),(2,0)                                  (5.4)
```

have mass `1/3`, while all their transposed partners have mass zero.  The
largest transpose-invariant submeasure dominated by this paired law is zero.
For `f(V)=(1,-1,0)`, conditioning on `(V,W)` retains the full energy `2/3`,
so orbit deletion loses all of it despite the absence of rare atoms.

The scalar max-weight frame (4.7) avoids this support deletion by adjoining
the missing atom tests with bounded weights.  Precisely for that reason it is
not a transpose-invariant probability sublaw or a common physical coupling.
This distinction does not hurt (4.8); it is fatal only when (4.8) is promoted
to the interleaved cross scalar.

---

## 6. Symmetrizing the whole scalar does not transport its component

Let `E(a,b)` be the actual cross response and define

```text
H(a,b)=E(a,b)+E(b,a).                               (6.1)
```

Then `H(a,b)=H(b,a)` pointwise.  If the two ordered values of `E` are

```text
A=lim_a lim_b E(a,b),
B=lim_b lim_a E(a,b),                               (6.2)
```

both ordered values of `H` are merely

```text
A+B.                                               (6.3)
```

Thus symmetry of `H` is a tautology and gives no equality `A=B`.  A coherent
abstract double-array stress is

```text
E(a,b)= 1  if b>a,
       -1  if a>b,
        0  if a=b.                                 (6.4)
```

It has `A=1`, `B=-1`, and `H=0` pointwise.  This is a formal implication
stress, not a claim that this array has the required graph provenance.  It
shows that symmetrization alone cannot transport a component limit.  The
static two-atom coupling stress in (5.3) separately shows that one-arm
catalogues do not determine the sign of the cross response.

Nor is the deleted word diagonal automatically harmless in both components.
The grouped self-square diagonal is controlled by the finite-rank trace.
The physical interleaved diagonal is a cross term between two feature
charts.  R-750 proves its `o(1)` bound only after the literal common feature
provenance `G_feat`; algebraic polarization or paired atom names do not give
that provenance.  R-762's shared-anchor residual shows the same issue in
finite one-`T` syntax: the positive label response is exactly cancelled by
the within-label residual when the whole anchor is deleted.

If one replaces the second cross component by its own self-square, every
term becomes nonnegative, but the result is no longer the physical marked
coefficient.  If one averages the graph row with its transpose, the result
is a convex mixture of two rows, not one unweighted graph row.  Both changes
leave the declared theorem route.

---

## 7. Final ledger

```text
side-corner leaf
 -> d_(L,R)=U^L f-U^R f;                            GIVEN R-766A

diagonal invariance/intertwining
 -> K_d=U^L K_f mathcal R^(-L)-U^R K_f mathcal R^(-R);
                                                               PROVED

nonzero synchronized-root coefficient
 <-> nonzero difference of two literal tracking diagonals;     PROVED

coboundary form + proper marginals + weak-null vectors
 -> synchronized-root decay;                                  FALSE
                                             exact parity stress

literal separated graph origin
 -> synchronized-root decay;                                  OPEN
                                      as G_PG-synchronized-root

paired adaptive quantizer + max-orbit weights
 -> swap-closed grouped catalogue with symmetric numerical weights,
    and a bounded positive frame retaining at least delta
    of the rare-truncated total response;                       PROVED

that frame
 -> positive physical two-arm cross response;                  NO ARROW
                                      exact +1/0/-1 chart stress

transpose-closed support by deleting unmatched pair atoms
 -> retain a fixed grouped fraction;                           FALSE
                                      exact Z/3 support stress

E+E^transpose pointwise symmetry
 -> equality/positivity of the desired E component;            FALSE
                                      ordered value is only A+B.
```

The R-749 fixed-witness boundary transfer is already closed by R-767 and is
not part of the remaining ledger.  The first exact new barrier is the
outer-shift stability (2.3) for accurately tracking literal graph diagonals.
The second is the common physical cross chart.
The equivariant label solves neither by itself.  `G_corner-transpose-defect`
may be removed algebraically only after changing to the paired symmetric
frame, but positivity of the actual interleaved response then requires the
same cross-coupling input already isolated in R-750/R-762.  `G_PG-HA`, later
legal-current selection and protected release remain open.

No graph-origin counterexample and no proof of multiple mixing is claimed.
