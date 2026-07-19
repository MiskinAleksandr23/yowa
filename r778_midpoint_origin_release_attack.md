# R-778: complement midpoint resonance and the inverse-start origin firewall

## 0. Verdict

The exact R-776 complement resonance has two sharply different vector
lifts.  They must not be conflated.

For a complement edge with start `s`, end `t`, common sum `C_d` and gap
`g=t-s`,

```text
t=C_d-s,                 g=C_d-2s,
-s=(g-C_d)/2.                                      (0.1)
```

The phase-free R-776 lift is

```text
h_g=V^(-s)h_0,             V^s h_g=h_0.            (0.2)
```

If the physical vectors in (0.2) are outputs of one bounded conditional
operator on the orthonormal R-519 all-common edge inputs, then (0.2) is
impossible on a growing matching.  Indeed, for `J` orthonormal inputs
`v_e`, one common operator `A`, and `Av_e=h_0`, Bessel gives

```text
J||h_0||_2^2<=||A||^2.                             (0.3)
```

Thus a fixed nonzero `h_0` cannot be copied to `Theta(N)` distinct full-top
edge cells.  If the missing root factor is literally the constant one, the
same branch is also a proper root face.

This does **not** eliminate the marked square resonance.  The exact
inverse-start identity from R-775 is

```text
(V^sF)H=V^s(F V^(-s)H).                            (0.4)
```

Choose two fixed centered bounded **source-side** functions `F,H`, with `F`
a sign and

```text
|H|^2=1+c m,                  int m=0.              (0.5)
```

Then the gap-gauge reader

```text
r_s=F V^(-s)H                                      (0.6)
```

is centered, and

```text
|r_s|^2=1+cV^(-s)m,
<V^(-s)m,|r_s|^2>=c||m||_2^2.                     (0.7)
```

At the physical edge, however,

```text
V^s r_s=(V^sF)H.                                   (0.8)
```

On a Bernoulli source the translates `(V^sF)` can be orthonormal even after
the common weight `|H|^2` is inserted.  Hence the physical outputs in (0.8)
are Bessel, while their squares have exactly the R-776 midpoint resonance.
The nonconstant source phase `F` prevents this algebraic table from
collapsing to the phase-free `F=1` branch.  Whether it occupies the literal
distinguished R-767 root role is part of the open typing problem.

There is an exact static conditional-star realization.  In each of the
`2r` canonical-cycle occurrence roles put an infinite sequence of fair
signs.  For every selected start `s`, let `P_s` be the product of the `s`th
sign over all `2r` occurrences.  Conditional on a Bernoulli source, bias
the full parity by

```text
z_s=rho (V^sF)H,             |rho H|<=1.            (0.9)
```

and make the parity blocks conditionally independent.  Every incomplete
occurrence face is uniform, the unconditional remote marginal is product,
the `P_s` are orthonormal, and one conditional expectation satisfies

```text
QP_s=z_s.                                           (0.10)
```

Thus a stationary source-side Bernoulli table, a fixed parity rule on
distinct coordinate tracks, proper faces, one bounded static conditional
operator, the canonical transverse cycle and a depth-independent Bessel
bound are all compatible with the midpoint marked square.  The `P_s` here
are separate coordinate tracks.  They are not proved to be translates of
one fixed endpoint observable, and the conditional operator is not proved
to intertwine a `Z`-action.

The construction is deliberately **not** asserted to be an off-diagonal
graph cluster of that Bernoulli shift.  The Bernoulli shift mixes of all
orders, so every pairwise-separated graph cluster is product.  The static
conditional kernel in (0.9)--(0.10), although it has the exact source-side
one-`T` inverse-start table, lacks both the decisive cofinal graph
provenance and an equivariant identification of its tracks with literal
R-767 edge inputs.

Consequently R-778 proves a conditional no-go only for the phase-free
common-output lift.  It also proves that the listed static Hilbert/proper-
face constraints do not kill the square after an algebraically nontrivial
root phase is restored.  It does not prove that this phase is licensed by
the actual R-767 compiler.  The remaining sufficient origin-sensitive gate
is

### `G_midpoint-origin-release`

For every actual previsible fixed-function R-767/R-425/R-519 full-top term
whose thin matching contains `Theta(N_d)` complement edges and whose marked
square has a macroscopic midpoint-resonant component, the literal same-row
compiler admits a finite, response-retaining decomposition such that each
resonant summand is one of:

1. a constant-root/proper-face or repeated-address/collision summand already
   in a registered vanishing sector;
2. a phase-free common-output summand to which the common-operator Bessel
   estimate (0.3) applies; or
3. a nontrivial inverse-start summand of the form (0.6)--(0.8), whose fixed
   common tail `H`, root phase, mark, atom, arm and canonical-cycle chart are
   transferred with positive response to the licensed common-root/root-lock
   release endpoint.

The decomposition and the last response-retaining transfer are open.  In
particular, merely observing the common factor `H` in (0.8) does not prove
that it is a collision term in the physical occurrence partition.  This is
the same root-lock-to-release typing problem isolated in R-771, now with the
exact midpoint formula exposed.

The three-way list is a proposed **sufficient** release classification.  It
is not proved exhaustive, minimal, or forced by the current compiler.

No proof or counterexample to universal multiple mixing is obtained.

---

## 1. Integer midpoint normalization

The complement matching in R-776 uses

```text
W_d={0,1}^d,
s_w=sum_(ell<d)w_ell3^ell,
C_d=sum_(ell<d)3^ell,
t_w=C_d-s_w.                                      (1.1)
```

The midpoint can be a half-integer.  To keep every Koopman exponent
integral, put

```text
epsilon_d=C_d mod 2,
B_d=(C_d-epsilon_d)/2=floor(C_d/2),
k=B_d-s.                                           (1.2)
```

Then exactly

```text
s=B_d-k,
t=B_d+k+epsilon_d,
g=2k+epsilon_d,
-s=k-B_d=(g-C_d)/2.                                (1.3)
```

Thus after the common **integer** midpoint gauge `B_d`, the endpoints are

```text
(-k,k+epsilon_d).                                  (1.4)
```

No half-power of `V` is needed.  With midpoint-translated functions

```text
m_d^mid=V^(-B_d)m,
H_d^mid=V^(-B_d)H,
```

the resonant track becomes

```text
V^(-s)m=V^k m_d^mid,
V^(-s)H=V^k H_d^mid.                               (1.5)
```

The base of (1.5) may move by the one common depth gauge `B_d`, but its
autocorrelation and norm are unchanged.  The dangerous fact is that all
`N_d/2` singleton gaps lie on the one affine equation (1.3), not the parity
of the midpoint.

---

## 2. The phase-free common-operator firewall

Let `S_d` be the complement matching and let `(v_e)_(e in S_d)` be the
all-common full-top edge inputs in the R-519/R-760 pair sector.  Distinct
matching edges give distinct pair cells, hence

```text
<v_e,v_f>=1_(e=f).                                  (2.1)
```

Let `Q_d` be the one conditional expectation onto the R-425 source and let
`R_d` be any fixed previsible multiplier/projection/reader which is common
to this finite response chart.  Put

```text
A_d=R_d Q_d P_top,                ||A_d||<=L.       (2.2)
```

The physical source response is

```text
z_e=A_dv_e,
h_(d,g)=V^(-s_e)z_e.                               (2.3)
```

The exact phase-free R-776 vector lift says

```text
h_(d,g)=V^(-s_e)h_0,               z_e=h_0.         (2.4)
```

For any `y` in the source Hilbert space, Bessel gives

```text
sum_(e in S_d)|<y,z_e>|^2
 =sum_e|<A_d^*y,v_e>|^2
 <=L^2||y||^2.                                     (2.5)
```

Take `y=h_0`.  If `h_0!=0`, (2.5) yields

```text
|S_d| ||h_0||^4<=L^2||h_0||^2,
|S_d| ||h_0||^2<=L^2.                              (2.6)
```

The same proof allows scalar phases `z_e=lambda_eh_0`, `|lambda_e|=1`.
Therefore no fixed nonzero phase-free/common-line feature can occur on
`Theta(N_d)` orthogonal inputs under one uniformly bounded operator.

There are three binding hypotheses in this conclusion.

1. The `v_e` must be the same orthonormal full-top edge inputs, not an
   abstract list with a growing Gram norm.
2. `A_d` must be one common uniformly bounded operator.  An edge-dependent
   family `A_(d,e)` is not controlled by (2.5).
3. The conclusion concerns the vectors, not only their pointwise absolute
   squares.  Orthogonal vectors may have identical squares.

R-776's abstract assignment satisfies (2.4), so it cannot itself be the
output of the common chart (2.2) at arbitrarily large depth.  The marked
scalar, however, remembers only `|h_(d,g)|^2`; it does not certify (2.4).

---

## 3. The exact inverse-start source-side lift

R-775 records the identity

```text
(V^[a_e]F_g)H
 =V^[a_e](F_g V^[-a_e]H).                          (3.1)
```

On the complement matching take `a_e=s` and choose the fixed branch
`F_g=F`.  Equations (0.1) and (3.1) give

```text
r_(d,g)=F V^[(g-C_d)/2]H=F V^(-s)H,
z_(d,e)=V^s r_(d,g)=(V^sF)H.                      (3.2)
```

This uses no gap-dependent color and no half-integer exponent.  The entire
gap dependence comes from the inverse start of one fixed post-edge tail.

Take independent Bernoulli source channels `F,xi,m`, with `F` and `xi`
signs, and put

```text
alpha=4/5,              beta=3/5,
c=2alpha beta=24/25,
H=xi(alpha+beta m).                                  (3.3)
```

Then exactly

```text
int F=int H=int m=0,
||H||_2=1,
|H|^2=1+cm,
||H||_infinity=7/5.                                 (3.4)
```

Here `F,H,m` are source-side functions.  This calculation does **not** put
`F` or `H` individually into a literal R-767 remote occurrence top block.
The exact full-top input supplied later is the parity `P_s` of Section 4;
binding that abstract parity, its image, and the distinguished root to the
raw fixed-function compiler remains part of the open origin gate.  The
source factor `F` is centered and nonconstant, so the algebraic reader is
not the phase-free `F=1` case, but this alone does not certify a licensed
R-767 root factor.

Equations (3.2)--(3.4) give

```text
|r_(d,g)|^2=1+cV^(-s)m,
<V^(-s)m,|r_(d,g)|^2>=c.                           (3.5)
```

Every complement gap is a singleton, so

```text
sum_g |<V^(-s)m,|r_(d,g)|^2>|^2=(N_d/2)c^2.        (3.6)
```

Put `mathcal_M_d=binomial(N_d,2)` for the number of unordered vertex pairs.
At the critical trace normalization this same table gives

```text
mathcal_M_d^(-1/2)sum_(e in S_d)<V^(-s_e)m,|r_(d,g_e)|^2>
 =[N_d/(2sqrt(binomial(N_d,2)))]c ->c/sqrt(2).      (3.6a)
```

Nevertheless the physical vectors are orthonormal:

```text
<z_(d,e_s),z_(d,e_t)>
 =int (V^sF)(V^tF)|H|^2
 =1_(s=t).                                         (3.7)
```

The last equality uses independence of the `F` channel from `H` and the
orthogonality of distinct Bernoulli translates.  Thus (3.7) has Bessel
constant one.  It does not contradict Section 2 because the vectors in
(3.7) are different even though their gap-gauge squares follow the same
affine predictor.

This also locates the common-root feature precisely.  In physical gauge
all edges contain the same fixed tail `H`, while the root phase `V^sF`
moves.  Calling the common `H` a collision is not an algebraic identity:
within each raw edge term it appears only once.  A response-retaining
root-lock release theorem is needed.

---

## 4. Static conditional-star realization with exact proper faces

The preceding table can be placed behind one bounded conditional
expectation without changing its fixed functions.

Fix `r>=3` and let

```text
O={(P_i,Q_i),(P_i,Q_(i-1)):i mod r}                (4.1)
```

be the `2r` occurrences of the canonical transverse cycle.  In every
occurrence role `x in O`, let the remote coordinate carry a sequence of
fair signs `(Y_(x,s))_(s in Z)`.  Define the full occurrence parity

```text
P_s=product_(x in O)Y_(x,s).                        (4.2)
```

On the source take the Bernoulli processes generated by `F,xi,m`.  Choose

```text
rho=1/2,
z_s=rho(V^sF)H.                                    (4.3)
```

Since `|rho H|<=7/10`, for every finite set `I` of distinct indices the
conditional cylinder law

```text
kappa_source(dY)
 =product_(s in I) 2^(-2r)[1+z_sP_s]               (4.4)
```

is positive; Kolmogorov consistency gives the infinite product kernel.
The blocks indexed by `s` are conditionally independent.

The conditional expectation `Q` satisfies

```text
QP_s=z_s.                                          (4.5)
```

Every proper individual-occurrence marginal of one block is uniform,
because summing one missing sign kills `P_s`.  In fact, deleting any one
occurrence role together with its whole sign sequence kills every parity
perturbation in every finite cylinder, so the source and all remaining
roles have the product marginal.  More strongly, after deleting the source,
every finite collection of remote blocks is jointly uniform.
Indeed, expanding (4.4), every nonempty coefficient is

```text
E product_(s in I) z_s
 =rho^|I| E[H^|I| product_(s in I)V^sF]=0,          (4.6)
```

since the distinct Bernoulli phase coordinates occur once.  Hence the
remote marginal is product and the `P_s` are orthonormal.

The joint law in (4.4) has probability source and remote marginals, so its
conditional expectation `Q:L^2(remote)->L^2(source)` is a contraction.
On the closed span of the orthonormal `P_s`, exactly

```text
<QP_s,QP_t>=rho^2 1_(s=t).                          (4.7)
```

The perturbation `P_s` uses every canonical-cycle occurrence.  It is
therefore a full-top character for both transverse all-two incidence
partitions **inside this abstract star**; no singleton fiber, repeated
occurrence or proper face is created by the finite conditional-star
algebra.  This models incidence and top parity only.  It does not model the
special R-767 inserted difference/coboundary, same-row previsibility, or a
literal raw-window address map, so it does not certify `P_s` as an actual
compiler edge input.

Translate (4.5) back to the gap gauge:

```text
V^(-s)QP_s=rho F V^(-s)H,
|V^(-s)QP_s|^2=rho^2[1+cV^(-s)m].                  (4.8)
```

Thus the marked singleton coefficient is `rho^2c` on every complement
edge, and its normalized matching trace tends to `rho^2c/sqrt(2)`.  This
verifies simultaneously:

```text
fixed source functions;
exact inverse-start one-T translations;
centered nonconstant source-side phase and tail;
static canonical transverse all-two top parity;
product proper faces;
one static Markov/conditional contraction;
depth-independent Bessel output;
macroscopic midpoint marked square.                (4.9)
```

The scope loss is equally exact.  The joining in (4.4) is a static
conditional-source law built over the Bernoulli source.  No diagonal
`Z`-invariance of that joining and no intertwining identity for `Q` has
been proved.  Under the natural source shift, the common factor `H` moves
to `VH`, whereas merely relabeling the one-index tracks replaces `s` by
`s+1` and leaves `H` at the chosen origin.  Thus the `P_s` are distinct
coordinate tracks, not an orbit of one fixed observable established by
(4.4).

One can make a formally equivariant two-index response table

```text
z_(a,b)=rho(V^aF)(V^bH),
V z_(a,b)=z_(a+1,b+1).                              (4.9a)
```

But the required inverse-start outputs are the slice `z_(s,0)`.  This
slice crosses the diagonal invariants `a-b=s`; it is not a single diagonal
orbit.  Routing those changing invariant differences through fixed raw
colors and the previsible compiler is precisely unproved provenance, not
an equivariant repair of the one-index star.

The joining is also not the weak limit of pairwise-separated graph rows of
that Bernoulli shift.  Since that shift mixes of all orders, no such
nonproduct graph limit exists.  Relabeling the block indices by the literal
complement word starts supplies a finite address table, not graph
provenance.

The model therefore refutes the soft implication

```text
stationary Bernoulli source + fixed source functions
+ static coordinate-track full parity + proper faces
+ bounded static Q + Bessel + transverse cycle
 -> midpoint square is a proper face/collision or tends to zero. (4.10)
```

Here the implication is only a static algebraic one.  The model does not
refute an origin theorem which uses a single fixed endpoint observable, an
intertwining conditional expectation, the actual cofinal graph diagonal,
and the inherited R-749 response mark.

---

## 5. Why the canonical cycle does not force a release by itself

The canonical cycle has one `00`, one `01`, one `11`, and `2r-3` `10`
occurrences.  Removing the inserted edge only for bookkeeping exposes the
remote path used in R-771, but no occurrence is removed from the actual
full-top term.  The parity `P_s` in (4.2) uses all `2r` occurrences and
therefore survives both incidence Hoeffding projections.

There are three possible easy releases, none automatic for the nontrivial
phase model.

1. If `F=1`, the distinguished root block is absent and the term is a
   proper face.  The phase-free output also violates (2.6) if it is kept as
   a nonzero common-Q vector.
2. If a literal R-767 input omits one remote path block, the term is a
   proper remote face.  The static parity `P_s` prevents the analogous
   omission inside the abstract star, but Section 4 gives no identification
   of the source-side `H` itself with a product of raw remote path blocks.
3. If occurrence windows actually coincide, the equality partition sends
   the term to a registered collision sector.  Distinct occurrence roles
   in (4.2) show only that the abstract midpoint algebra can be written
   without identifying coordinates; they do not certify distinct physical
   raw-window addresses.

What remains is a root lock: physical responses have the fixed common tail
`H` and moving root phases `V^sF`.  R-771 proves a Bessel packet when a
remote address can vary while the root reader is fixed, but it does not
prove that a root-locked positive response transfers to the protected
collision endpoint.  The midpoint equation supplies no missing address
variation; it concentrates all starts on one inverse-tail track.

Nor does the `00/11` mirror cancel this track algebraically.  The mirror
retelescope changes the `P/Q` reader and its inverse-start tail.  In the
companion mirror calculation supplied to this attack, the unmatched part
is the literal residual `D(n_0-t_1)`.  The complement identity `s+t=C_d`
determines the midpoint track but does not imply `n_0=t_1`, does not make
that residual zero, and does not identify the `P`-tail with the `Q`-tail.
Thus any mirror use of the common factor `H` requires an additional fully
typed `P/Q` mirror-tail equality; midpoint symmetry alone supplies none.
That companion calculation is not among the frozen R-778 inputs, so this
mirror paragraph is a stated dependency rather than an independently
certified R-778 sublemma.

Thus `G_midpoint-origin-release` is not a new analytic inequality.  It is a
specialized origin/typing implementation of `G_root-lock-to-release` for the
affine complement track.

---

## 6. Fixed-row one-`T` scope stress

Even without the conditional-star model, the source-side identity is a
literal one-transformation calculation.  On the two-sided Bernoulli shift,
use the same fixed `F,H,m` at every depth and the literal ternary word starts
`s_w`.  For every complement edge set

```text
r_w=F U^(-s_w)H.                                   (6.1)
```

Then all displays (3.2), (3.5)--(3.7) hold exactly for every finite depth.
No color, polynomial coefficient or midpoint half-power is chosen after an
edge is seen.  Independent Bernoulli source channels prevent accidental
moment identifications in this source-side table.  They do **not** prove
that literal compiler windows have distinct physical addresses, so no
collision-free R-730 raw-window realization is claimed.

This is the strongest fixed-function one-`T` table stress available: the
same functions and the same formula work along the whole complement word
family.  It is still not a bad graph coefficient.  In the Bernoulli system,
actual separated graph moments of centered full-top functions tend to zero.
Writing down the moving source readers (6.1) does not identify them with the
conditional responses of one nonproduct graph cluster.

Conversely, the abstract R-776 phase-free lift (0.2) has even less graph
typing: it assigns the gap vectors directly and suppresses the private root
phase required by a common Bessel compiler.  R-778 replaces it by the
stronger compatible stress (6.1), while keeping the graph-origin caveat.

---

## 7. Final ledger

```text
complement endpoints
 -> integer midpoint form (-k,k+epsilon_d);                    PROVED

exact complement gap
 -> inverse-start exponent -s=(g-C_d)/2;                       PROVED

one common bounded operator on orthonormal full-top edge inputs
+ phase-free outputs z_e=h_0
 -> J||h_0||^2<=||A||^2;                                      PROVED

fixed nonzero phase-free R776 lift on Theta(N) edges
 -> one common bounded full-top conditional chart;             FALSE

F=1 inverse-start realization
 -> surviving root full-top term;                              FALSE
                                                    proper root face

fixed centered source-side F,H + |H|^2=1+cm
 -> exact source-table midpoint marked-square resonance;       PROVED

Bernoulli translates V^sF independent of H
 -> orthonormal physical outputs (V^sF)H;                       PROVED

canonical-cycle full parity conditional star
 -> proper faces + one bounded Q + Bessel + same resonance;     PROVED
                                    static, non-equivariant source law

canonical-cycle static parity P_s
 -> literal R767 special-insertion/full-top edge input;         OPEN

one-index tracks P_s and static Q
 -> orbit translates + Z-intertwining conditional operator;    NOT PROVED

the static law / fixed one-T source table
 -> nonproduct cofinal off-diagonal graph cluster;              FALSE
                                             Bernoulli graph limit product

midpoint arithmetic + transverse cycle + proper faces + Bessel
 -> collision/lower-face decay;                                FALSE
                                             inverse-start phase stress

actual previsible R767/R425/R519 graph compiler
 -> sufficient gate G_midpoint-origin-release;                 OPEN.
```

No universal multiple-mixing theorem and no counterexample is claimed.

## Frozen inputs

```text
r776_fixed_degree_thin_gap_attack.md
r775_same_order_origin_self_transpose_attack.md
r767_corner_defect_root_cycle_attack.md
conditional_square_arity_lift_r425.md
conditional_square_box_r519.md
r760_joint_tag_root_to_cartesian.md
r771_anchored_root_path_frame_attack.md
r773_critical_matching_collective_mark_attack.md
```
