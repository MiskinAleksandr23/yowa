# R-779: midpoint resonance in the full signed mirror telescope

## 0. Verdict

The complement midpoint identity aligns the **inserted** `00/11`
divided differences in the R-767 natural-versus-transported telescope.  It
does not align the two hybrid tails which multiply that insertion.

For two adjacent side occurrences, ordered `00` and then `11`, write their
natural colors as `n_0,n_1` and their exactly transported colors as
`t_0,t_1`.  With the R-767 orientation the exact signs are

```text
n_0-t_0=-D,                 n_1-t_1=+D.             (0.1)
```

The complete two-factor telescope is therefore

```text
n_0n_1-t_0t_1
 =(-D)t_1+n_0(+D)
 =D(n_0-t_1).                                      (0.2)
```

Thus opposite insertion signs cancel only if the `11` natural prefix and
the `00` transported suffix agree.  In the actual full-top chart they are
the two different mirror tails.  Schematically, after all fixed response
weights have been retained, the paired term is

```text
 R_e=
 +omega_(11,e)<u_(11,e),P_0 M_(D_e)V_(kappa_Q)P_top h^P_(11,e)>
 -omega_(00,e)<u_(00,e),P_0 M_(D_e)V_(kappa_P)P_top h^Q_(00,e)>. (0.3)
```

The complement relation `s+t=C_d` and the inverse-start identity
`-s=(g-C_d)/2` can make the two multipliers `M_(D_e)` in (0.3) literal
copies after one common midpoint gauge.  They do not identify

```text
kappa_P with kappa_Q,
h^Q_(00,e) with h^P_(11,e),
u_(00,e) with u_(11,e),
or omega_(00,e) with omega_(11,e).                 (0.4)
```

There is no finite algebraic cancellation from midpoint symmetry alone.
An exact finite conditional-star model below keeps both mirror charts
nonzero, positive, Markov, Bessel and full-top, makes every proper remote
face product, and gives

```text
E[m(H_Q-H_P)]=-rho^2 c !=0.                        (0.5)
```

The model is deliberately static.  It is not a single diagonally
invariant cofinal graph joining whose `P`- and `Q`-reader charts arise by
the literal R-767 compiler.  Hence (0.5) is a stress for every soft
cancellation argument, not a counterexample to the theorem.

The exact remaining statement is

### `G_midpoint-mirror-tail-transfer`

For an actual previsible complement packet of the R-767 full-top telescope,
the weighted `P/Q` tail difference in (0.3), in the original target nested
order, either transfers to one common mirror chart and cancels, or releases
with positive inherited response to an already licensed proper-face,
collision, common-root/root-lock, or reader-last endpoint.

This gate is open.  It is the midpoint specialization of
`G_same-order-origin-transfer`, with the insertion ambiguity removed and
the remaining mirror-tail ambiguity exposed.  No universal
multiple-mixing theorem and no counterexample is claimed.

---

## 1. The exact full-product sign ledger

Fix one frozen monomial/cycle datum from R-767, order its side occurrences
as `x_1,...,x_m`, and let

```text
N=product_j n_j,                   T=product_j t_j. (1.1)
```

Here `n_j` is the natural-transpose color and `t_j` is the exactly
transported color, including its active translate, occurrence offset,
conjugation and frozen response mark.  R-767 gives the exact telescope

```text
N-T=sum_a (product_(j<a)n_j)(n_a-t_a)
                    (product_(j>a)t_j).            (1.2)
```

For a source `00` occurrence and a source `11` occurrence the two inserted
differences, in the same natural-minus-transported orientation, are

```text
00: n_a-t_a=-U^[tau_a+c]d_(i,f_a),
11: n_b-t_b=+U^[tau_b+c]d_(k,f_b).                 (1.3)
```

Suppose the fully marked complement/midpoint identification has aligned
the two translated divided differences to one function `D`.  Put `a<b`
and abbreviate

```text
A=product_(j<a)n_j,               C=product_(j>b)t_j,
B_N=product_(a<j<b)n_j,           B_T=product_(a<j<b)t_j,
n_0=n_a,                           t_1=t_b.          (1.4)
```

The sum of precisely the `00` and `11` summands of (1.2) is

```text
R_(a,b)
 =-A D B_T t_1 C+A n_0 B_N D C
 =A D C(n_0B_N-t_1B_T).                           (1.5)
```

Equation (0.2) is the adjacent case `B_N=B_T=1`.  Formula (1.5) is the
correct full signed natural-versus-transported ledger: intervening hybrid
colors cannot be suppressed.  If other side occurrences also differ,
their summands remain elsewhere in (1.2); retelescoping the bracket in
(1.5) merely moves, rather than removes, those terms.

There is a useful converse parametrization.  Given arbitrary bounded
commuting `D,H_Q,H_P`, set

```text
n_0=H_Q,             t_0=H_Q+D,
t_1=H_P,             n_1=H_P+D.                   (1.6)
```

Then (0.1) holds and

```text
n_0n_1-t_0t_1=D(H_Q-H_P).                          (1.7)
```

Consequently no identity using only the two insertion signs can force
cancellation.  One must prove the mirror-tail equality `H_Q=H_P`, with
all actual weights and charts carried, or prove that their difference is
in a registered vanishing sector.

---

## 2. What midpoint resonance really identifies

For the ternary complement family of R-776,

```text
s_w=sum_(ell<d)w_ell3^ell,
C_d=sum_(ell<d)3^ell,
t_w=C_d-s_w,
g_w=t_w-s_w=C_d-2s_w.                              (2.1)
```

Hence

```text
-s_w=(g_w-C_d)/2.                                  (2.2)
```

If `epsilon_d=C_d mod 2` and `M_d=floor(C_d/2)`, then, with
`k_w=M_d-s_w`, the endpoints are exactly

```text
s_w=M_d-k_w,            t_w=M_d+k_w+epsilon_d,
g_w=2k_w+epsilon_d.                                (2.3)
```

All exponents remain integral.  One common translation by `M_d` therefore
puts every complement edge on the same affine midpoint law.  In the
inverse-start lift of R-778,

```text
r_s=F V^(-s)H=F V^[(g-C_d)/2]H,
V^s r_s=(V^sF)H.                                  (2.4)
```

The midpoint law identifies the exponent of the marked insertion and the
fixed post-edge tail in a chosen chart.  It does not act on the
combinatorial reader label.  The fully marked active transpose still makes
the following changes:

```text
corner:             00 <-> 11;
offset:             Delta_00=L_i-R_i,
                    Delta_11=R_k-L_k;
outer row:          P-reader <-> Q-reader;
cluster:            kappa_P <-> kappa_Q;
normalized tail:    h^Q <-> h^P;
arm data:           inverse shifts and conjugations transported. (2.5)
```

One-`T` stationarity removes one common translation.  It cannot remove
the occurrencewise offsets in (2.5), and it does not conjugate two clusters
taken in different places of a nested limiting chronology.

The canonical transverse cycle has

```text
(n_00,n_01,n_10,n_11)=(1,1,2r-3,1).               (2.6)
```

Thus there is a distinguished local `00/11` pair, but the completed
replica complement and the active-axis transpose are not the same map:

```text
completed complement J: 00<->11, 10<->01;
active transpose hatsigma: 00<->11, 10->10, 01->01. (2.7)
```

Using `J` therefore changes the mixed-corner catalogue; using `hatsigma`
preserves it but pays exactly the offset and reader changes (2.5).

---

## 3. The fully weighted `P/Q` residual

After the equality partition and every proper Hoeffding face have been
removed, an oriented `00/P` insertion has the R-767 form

```text
D^P_(00,e)
 =<u_(00,e),P_0 M_(D_e)V_(kappa_P)P_top h^Q_(00,e)>. (3.1)
```

Here `u_(00,e)` includes the marked weak input, `M_(D_e)` the centered
side insertion together with its fixed root multipliers, and `h^Q` the
normalized full `Q`-arm tail.  Its fully marked `11/Q` mirror is

```text
D^Q_(11,e)
 =<u_(11,e),P_0 M_(D'_e)V_(kappa_Q)P_top h^P_(11,e)>. (3.2)
```

All response coefficients, atom weights, polarization phases,
conjugations and finite catalogue multiplicities are denoted by
`omega_(00,e),omega_(11,e)`.  The exact side signs give

```text
R_e=omega_(11,e)D^Q_(11,e)-omega_(00,e)D^P_(00,e). (3.3)
```

On a complement-resonant packet, grant the strongest conclusion supplied
by the midpoint arithmetic:

```text
D'_e=D_e.                                          (3.4)
```

Substituting (3.1)--(3.2) into (3.3) gives exactly (0.3), not zero.  To
factor (3.3) as one insertion against one difference, an identification
of the two Hilbert charts is itself required.  Even after choosing such an
identification formally, the bracket is

```text
omega_(11,e) T^Q_(11,e)-omega_(00,e)T^P_(00,e),    (3.5)
```

where `T^Q,T^P` retain different readers, clusters and inverse-shifted
tails.  Midpoint symmetry has no statement about (3.5).

This is the operator version of `D(n_0-t_1)`.  Any proof which replaces
both terms by an unweighted common scalar before establishing (2.5) has
dropped precisely the unresolved origin data.

---

## 4. Mirror sorting paths give a zero loop, not termwise cancellation

At one fixed finite tuple, changing the two factors in the opposite order
gives a second exact telescope:

```text
n_0n_1-t_0t_1
 =(n_0-t_0)t_1+n_0(n_1-t_1)                       (path A)
 =t_0(n_1-t_1)+(n_0-t_0)n_1.                      (path B) (4.1)
```

Their difference is the exact zero loop

```text
[-Dt_1+n_0D]-[t_0D-Dn_1]
 =D(n_0+n_1-t_0-t_1)=0.                           (4.2)
```

The last equality uses both relations in (0.1).  Notice that each complete
path has the same generally nonzero value

```text
D(n_0-t_1)=D(t_0-n_1).                             (4.3)
```

Thus equality of complete finite sorting paths does not kill the residual.
It says only that the residual has two decompositions.  A term from one
path cancels only after it is combined with terms at different intermediate
vertices of the other path.

In the physical retelescope those intermediate vertices select different
active rows, `P/Q` readers, occurrence offsets and normalized tails.  The
finite zero loop remains exact before limits, but moving its cross terms
through the target nested order is exactly the missing same-order
origin/WAP transfer.  Selecting only the critical matching component before
that transfer is not licensed by (4.2).

---

## 5. A two-chart static full-top stress

This section realizes the post-Hoeffding residual (1.7) with two nonzero
mirror charts.  It retains positivity, the Markov property, exact proper
faces, fixed functions, Bessel outputs and the complement inverse-start
table.

### 5.1 Source functions and physical outputs

On a two-sided Bernoulli source take independent sign tracks

```text
m, xi, eta, F, G.
```

Put

```text
alpha=4/5,             beta=3/5,
c=2alpha beta=24/25,
H=xi(alpha+beta m),    |H|^2=1+cm,
rho=1/2.                                               (5.1)
```

For a complement start `s` define two physical responses

```text
z^P_s=rho(V^sF)H,
z^Q_s=rho(V^sG)eta.                                  (5.2)
```

They come from fixed inverse-start readers:

```text
r^P_s=rho F V^(-s)H,       V^s r^P_s=z^P_s,
r^Q_s=rho G V^(-s)eta,     V^s r^Q_s=z^Q_s.          (5.3)
```

Within each chart the vectors `(z^P_s)_s` and `(z^Q_s)_s` are orthogonal
and have squared norm `rho^2`.  Both are therefore uniformly Bessel.  Both
are centered and nonzero.  Their squares are

```text
H_P=(z^P_s)^2=rho^2(1+cm),
H_Q=(z^Q_s)^2=rho^2.                                (5.4)
```

The private phases move with `s`; the tails `H` and `eta` are fixed.

### 5.2 Positive conditional parity kernels

Let `O` be the `2r` occurrence roles of the canonical transverse cycle.
For every `s`, chart `X in {P,Q}` and replica `a in {0,1}`, put fair remote
signs `(Y^X_(s,a,x))_(x in O)` and their full parity

```text
Pi^X_(s,a)=product_(x in O)Y^X_(s,a,x).             (5.5)
```

Conditional on the source, make all blocks independent and give one block
the law

```text
K^X_(s,a)(dY | source)
 =2^(-2r)[1+z^X_s Pi^X_(s,a)].                     (5.6)
```

Since

```text
|z^P_s|<=rho(7/5)=7/10,          |z^Q_s|=1/2,      (5.7)
```

(5.6) is positive and has total mass one.  It is a finite Markov kernel.
Every proper occurrence marginal of each block is exactly uniform, since
summing any missing sign kills the full parity.  Its only nonconstant
Walsh coefficient is

```text
E[Pi^X_(s,a)|source]=z^X_s.                         (5.8)
```

For the two conditionally independent replicas,

```text
E[Pi^X_(s,0)Pi^X_(s,1)|source]=(z^X_s)^2.           (5.9)
```

After the private phases are integrated while retaining the centered mark
`m`, the doubled remote law has only a constant and the full
`(top x top)` character:

```text
P chart: 2^(-4r)[1+rho^2(1+cm)Pi^P_(s,0)Pi^P_(s,1)],
Q chart: 2^(-4r)[1+rho^2 Pi^Q_(s,0)Pi^Q_(s,1)].     (5.10)
```

Consequently every proper marginal of the doubled occurrence set is
uniform, even with `m` retained.  The sole surviving nonconstant
Hoeffding coefficient is full-top in both replicas.  This is stronger than
checking only the one-coordinate means.

### 5.3 The surviving signed residual

At the frozen post-Hoeffding source algebra take

```text
D=m,
n_0=H_Q,          t_0=H_Q+D,
t_1=H_P,          n_1=H_P+D.                       (5.11)
```

These are bounded fixed functions, independent of the chosen complement
edge in physical gauge.  Equations (0.1) and (1.7) hold literally.  The
centered marked value of the complete signed telescope is

```text
E[n_0n_1-t_0t_1]
 =E[m(H_Q-H_P)]
 =-rho^2 c=-6/25.                                  (5.12)
```

The constant parts of the two nonzero mirror tails cancel; their marked
full-top parts do not.  In gap gauge the same identity is

```text
<V^(-s)m, |r^Q_s|^2-|r^P_s|^2>=-rho^2c.            (5.13)
```

For the complement matching `S_d`, `|S_d|=N_d/2`, so the critical trace is

```text
binomial(N_d,2)^(-1/2) sum_(e in S_d)(-rho^2c)
 ->-rho^2c/sqrt(2).                                (5.14)
```

Thus full-top projection, all proper-face deletions, opposite `00/11`
signs, midpoint resonance, Markov positivity and a depth-independent
Bessel bound are jointly compatible with a macroscopic signed residual.

The construction is fully typed as a finite/static conditional-star and
as a post-Hoeffding two-chart telescope.  It is **not** typed as a single
cofinal graph-origin object.  In particular, it does not prove that the
two kernels in (5.6) are the `P`- and `Q`-rerootings of one diagonally
invariant cluster selected by the literal nested compiler.  That missing
global consistency is exactly what could still force (3.5) to transfer or
release.  Nothing in this section is a bad graph joining for the Bernoulli
shift.

---

## 6. The exact-anchor residual

The physical `P` responses in (5.2) all display the common fixed tail `H`.
Let

```text
P_H f=E[f | sigma(H)].                              (6.1)
```

Independence and centering of the private phase give, for every `s`,

```text
P_H z^P_s=rho H E[V^sF | H]=0,
(I-P_H)z^P_s=z^P_s.                                (6.2)
```

Hence the visible common factor `H` is not a common rank-one vector
feature.  All linear response lies in the exact-anchor residual, while
the nonlinear square retains

```text
|z^P_s|^2=rho^2(1+cm).                             (6.3)
```

Projecting onto the entire source sigma-field recovers `z^P_s`, but that
projection is the repeated exact source anchor and supplies no remote
address variation.  Projecting only onto `sigma(H)` loses the response.
Deleting `H` from a remote parity payload instead turns the term into a
proper face.  None of these three observations is a root-lock release.

There is also no automatic complement identity for a selected critical
matching.  If one completed grouped functional `Phi` satisfies `Phi(I)=0`,
then of course

```text
Phi(I-P_H)=-Phi(P_H).                               (6.4)
```

But (6.4) applies to the same completed functional on the same full word
packet.  The two summands in (0.3) use different `P/Q` readers and selected
mirror charts.  Before a same-order identification proves that they are
one `Phi`, applying (6.4) separately drops the exact residual being
studied.

The Hoeffding ledger in (5.10) makes the surviving component explicit:
all proper remote characters vanish, the constant square is killed by
`E[m]=0`, and the coefficient `rho^2cm` on the full double parity gives
`rho^2c` after the mark is paired.  The response is neither a constant face
nor a proper occurrence face.

---

## 7. Minimal remaining gate

The midpoint calculation removes one possible ambiguity: on the resonant
packet the inserted divided difference may be taken to be one common
`D_e`.  What remains is precisely the weighted tail transfer.

### `G_midpoint-mirror-tail-transfer`

Fix an actual previsible R-767 full-top response term after the R-749 mark,
grid, polynomial, arm, phase, equality partition, atom, occurrence colors,
conjugations and finite response weights have been frozen.  Suppose its
critical thin matching contains a complement-resonant packet and pair each
`00/P` insertion with its fully marked `11/Q` mirror.  After the one common
integer midpoint gauge has identified the two insertions as `D_e`, one of
the following must hold in the original target nested order.

1. **Mirror-tail transfer.**  There is a finite, response-retaining
   same-order identification of the two reader charts under which the
   normalized sum of

   ```text
   omega_(11,e)T^Q_(11,e)-omega_(00,e)T^P_(00,e)   (7.1)
   ```

   tends to zero after pairing with `D_e`.  The identification carries
   every `Delta_00/Delta_11`, `P/Q` row, cluster, inverse shift, arm
   conjugation, selector and exact-anchor residual.

2. **Licensed release.**  A finite response-retaining decomposition sends
   the nonzero part of (7.1) to a registered proper-face/collision sector,
   the common-root/root-lock release endpoint, or a reader-last/Bessel
   endpoint already known to vanish.

The first alternative is the exact missing equality behind the tempting
but unjustified replacement `n_0=t_1` in (0.2).  The second allows origin
to kill the residual without a literal termwise mirror equality.  A claim
only that both clusters have graph origin, only that the source is
stationary, or only that the two complete finite sorting paths agree is
strictly weaker.

The gate remains open.  Proving it closes this midpoint-resonant mirror-tail
sector; it does not by itself assert that every other previously registered
sector of the global proof has been closed.

---

## 8. Final ledger

```text
R767 natural-minus-transported orientation
 -> 00 insertion -D, 11 insertion +D;                       PROVED

adjacent 00/11 two-factor telescope
 -> D(n_0-t_1);                                             PROVED

nonadjacent 00/11 pair in the full product telescope
 -> A D C(n_0B_N-t_1B_T);                                  PROVED

complement midpoint / inverse-start identity
 -> one common inserted multiplier D_e after midpoint gauge; PROVED

same midpoint identity
 -> equality of weighted P/Q mirror tails;                   FALSE

two complete finite mirror sorting paths
 -> exact zero loop;                                         PROVED

exact zero loop
 -> termwise cancellation in the target nested order;        FALSE

two nonzero parity-biased mirror charts
 -> positive Markov kernels + Bessel + exact proper faces;    PROVED

P square rho^2(1+cm), Q square rho^2
 -> signed marked residual -rho^2c;                          PROVED

common physical tail H
 -> common linear feature after projection to sigma(H);       FALSE
                                                P_H z^P_s=0

finite/static two-chart stress
 -> one cofinal diagonally invariant graph-origin compiler;   NOT SHOWN

G_midpoint-mirror-tail-transfer;                              OPEN.
```

No proof or counterexample to universal multiple mixing is obtained.

## Frozen inputs

```text
r767_corner_defect_root_cycle_attack.md
r775_same_order_origin_self_transpose_attack.md
r776_fixed_degree_thin_gap_attack.md
r778_midpoint_origin_release_attack.md
```
