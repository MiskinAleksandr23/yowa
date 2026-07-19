# R-793: generalized complement recursion does not by itself replace the inherited packet

## 0. Verdict

There is a genuine positive algebraic improvement over the literal ternary
presentation of R-784.  Let `(s_j)` be any integer superincreasing sequence,
form its binary subset-sum words and pair every word with its digitwise
complement.  The exact midpoint recursion survives.  Its two child payload
shifts are

```text
s_d,                 s_d-2s_(d-1).                 (0.1)
```

Thus the adaptive spacers of R-790 do not destroy complement/midpoint
recursion.  Under `s_d>4 sum_(j<d)s_j`, both shifts are positive and escape.
Ternary powers merely make the second shift equal to the previous ternary
power.

This does **not** supply the packet-replacement bridge.  The upstream
nonzero marked scalar is attached to one already compiled packet: its actual
hierarchy rows, selected matching, critical response weights, fixed payload,
mark, `P/Q` readers, tails, offsets and target nested order have already been
chosen.  R-790 instead says that after the endpoint operator `W` is fixed,
one can choose a new spectral sequence `(s_j)` for which a Riesz tensor mean
converges.  No frozen result says that the marked scalar remains nonzero for
that newly chosen packet.

The missing implication is a quantifier interchange:

```text
there exists an upstream packet carrying a persistent scalar,
and for every fixed W there exists an adaptive Riesz packet

-/-> there exists one packet with both properties.            (0.2)
```

At a recursive stage the Riesz contraction supplies a nonempty set of late
candidate scales.  Persistence of the compiled scalar supplies, at most, a
different existential continuation along the already selected hierarchy.
There is no theorem that these two candidate sets intersect while preserving
the same matching weights and `P/Q` readers.

Accordingly the first R-790 gate is sharpened but not removed.  The adaptive
packet is algebraically admissible for a newly constructed post-cluster
normal form, including the generalized recursion below.  It is not licensed
as a replacement for the inherited R-784/R-786 witness.  This report makes
no persistence assumption for the new packet and proves no multiple-mixing
theorem or counterexample.

---

## 1. Arbitrary-weight complement and midpoint recursion

Let positive integers `(s_j)_(j>=0)` satisfy

```text
s_j>sum_(i<j)s_i.                                  (1.1)
```

The stronger R-790 condition may be used later.  Put

```text
C_d=sum_(j<d)s_j,
epsilon_d=C_d mod 2,
M_d=(C_d-epsilon_d)/2,
W_d={sum_(j<d)omega_j s_j:omega_j in {0,1}}.       (1.2)
```

Superincrease makes all subset sums distinct and gives the disjoint split

```text
W_d=W_(d-1) disjoint_union (W_(d-1)+s_(d-1)).      (1.3)
```

Orient each complement edge by the endpoint whose newest digit is zero and
define, for `d>=1`,

```text
K_d={M_d-x:x in W_(d-1)}.                          (1.4)
```

For `k=M_d-x`, the two physical endpoints are exactly

```text
x=M_d-k,
C_d-x=M_d+k+epsilon_d.                             (1.5)
```

At the next depth set

```text
a_d=M_(d+1)-M_d
   =(s_d+epsilon_d-epsilon_(d+1))/2,
b_d=a_d-s_(d-1).                                   (1.6)
```

The numerator in `a_d` is even because
`epsilon_(d+1)=epsilon_d+s_d mod 2`.  More explicitly,

```text
s_d even: epsilon_(d+1)=epsilon_d,   a_d=s_d/2;

s_d odd, epsilon_d=0: epsilon_(d+1)=1, a_d=(s_d-1)/2;
s_d odd, epsilon_d=1: epsilon_(d+1)=0, a_d=(s_d+1)/2. (1.7)
```

Substituting (1.3) into (1.4) gives the exact disjoint recursion

```text
K_(d+1)=(K_d+a_d) disjoint_union (K_d+b_d),
a_d-b_d=s_(d-1).                                  (1.8)
```

The two physical children of a parent start `x` are

```text
zero child: (x, C_d+s_d-x),
one child:  (x+s_(d-1), C_d+s_d-s_(d-1)-x).        (1.9)
```

Thus one child keeps the first endpoint and moves the second by `s_d`; the
other moves the two endpoints by `s_(d-1)` and `s_d-s_(d-1)` respectively.
No parity regularity beyond (1.7) is required.

---

## 2. Exact functional and marked recursion

Retain the R-784 notation

```text
A_k^r(xi)=Delta^*(U^(-k) tensor U^(k+r))xi.        (2.1)
```

For arbitrary integers `c,r,r'`, direct exponent comparison gives

```text
A_(k+c)^r'(xi)
 =U^(-c)A_k^r((I tensor U^(2c+r'-r))xi).           (2.2)
```

Taking `r=epsilon_d`, `r'=epsilon_(d+1)` and using (1.6) yields

```text
2a_d+epsilon_(d+1)-epsilon_d=s_d,
2b_d+epsilon_(d+1)-epsilon_d=s_d-2s_(d-1).         (2.3)
```

Hence the two child identities are exactly

```text
A_(k+a_d)^(epsilon_(d+1))(xi)
 =U^(-a_d)A_k^(epsilon_d)((I tensor U^s_d)xi),

A_(k+b_d)^(epsilon_(d+1))(xi)
 =U^(-b_d)A_k^(epsilon_d)
    ((I tensor U^(s_d-2s_(d-1)))xi).               (2.4)
```

Let `Q` be a fixed conditional operator with `QU=VQ`, put

```text
Phi_k^r(xi)=S(QA_k^r(xi)),
H_d(xi)=|K_d|^(-1)sum_(k in K_d)Phi_k^(epsilon_d)(xi). (2.5)
```

Covariance and (1.8) give

```text
H_(d+1)(xi)
 =1/2 V^(-a_d)H_d((I tensor U^s_d)xi)
  +1/2 V^(-b_d)H_d
       ((I tensor U^(s_d-2s_(d-1)))xi).            (2.6)
```

For `m_d=V^(-M_d)m` and `c_d(xi)=<m_d,H_d(xi)>`, the marked recursion is

```text
c_(d+1)(xi)
 =1/2 <V^(-M_d)m,H_d((I tensor U^s_d)xi)>
  +1/2 <V^(-(M_d+s_(d-1)))m,
           H_d((I tensor U^(s_d-2s_(d-1)))xi)>.    (2.7)
```

This is the exact arbitrary-weight version of R-784 (2.10).  If

```text
s_d>4 sum_(j<d)s_j,                                (2.8)
```

then `s_d-2s_(d-1)>2s_(d-1)` and both payload shifts in (2.4)--(2.7)
escape.  Thus adaptive Riesz spacers retain the payload-changing two-child
structure; they do not turn it into a recurrence for one fixed payload.

The midpoint-rerooted leaf formula also survives unchanged in form.  For

```text
x_d(omega)=sum_(j<d-1)omega_js_j,
```

one has

```text
Y_d(omega)
 =S(Q Delta^*(U^(x_d(omega))
              tensor U^(C_d-x_d(omega)))xi),
b_d=E Y_d,
<V^(-M_d)m,H_d>=<m,b_d>.                           (2.9)
```

Equation (2.9) is an identity for whatever packet has been chosen.  It does
not assert that the scalar on its left is nonzero.

---

## 3. What survives packet replacement arithmetically

For every superincreasing binary packet, the complement matching has
`2^(d-1)` edges and every complement gap is unique.  Therefore the purely
combinatorial critical normalization

```text
N_d=2^d,
J_d=N_d/2,
P_d=binom(N_d,2),
alpha_d=P_d^(-1/2)                                 (3.1)
```

has the same cardinality ledger as in the ternary packet.  The signed
endpoint separation used in R-786 and the exceptional-pair estimates used
in R-788 also follow from newest-digit domination under (2.8).

These observations preserve only formal address counts and uniform
normalization.  The inherited coefficients are more data than (3.1).  An
actual R-774/R-779/R-781 term carries

```text
edge/gap multiplicity,
atom and response weight,
polarization phase and conjugation,
P/Q reader and conditional kernel,
inverse shifts, mirror tail and target nested order.          (3.2)
```

Changing the physical word times changes the gap table on which these data
were compiled.  No canonical reindexing theorem identifies the old
coefficient with the same reader applied to the new edge.  Equal packet
cardinality and equal formal `alpha_d` therefore do not preserve the marked
scalar.

---

## 4. Upstream chronology audit

### 4.1 R-730

R-730 starts from one fixed marked graph cluster coefficient and fixed role
tests.  At recursive stage `j`, the finite relative-orbit catalogue, all
lower word gaps and the required avoidance thresholds are fixed first; only
then is the next actual graph row index `m_j` chosen.  The physical word
times are

```text
sum_j p_(u_j)(m_j),                                (4.1)
```

not freely replaceable abstract spacers.  R-730 proves that one recursively
chosen hierarchy can satisfy its finite tables and gap bounds.  It does not
prove that every sufficiently late scale, or every scale in a prescribed
spectral subset, retains a positive protected arm response.

### 4.2 R-774

The thin marked scalar is evaluated after an exact matching and its gap
fibers have been fixed.  Its weights contain the actual multiplicities
`j_g`, and its coefficient `a_g` uses the start set, payload and reader
attached to that same gap.  The positive critical trace and the subsequent
thin/heavy alternatives are statements about this selected finite table.
R-774 supplies no lower bound uniform over a replacement complement
matching and no identity transporting `a_g` to a newly chosen gap.

### 4.3 R-776

R-776 may choose a next hierarchy scale late enough to kill a completed
finite catalogue, but its recursive positive statement assumes the exact
persistent-child compatibility

```text
c_d((0,u),(0,v))=c_(d-1)(u,v).                    (4.2)
```

It also requires a hereditary nonresonance partition and says explicitly
that a changing depth gauge is admissible only with separately summable
square error.  These are compatibility hypotheses for the already typed
coefficient.  They do not show that a scale chosen from the spectral
contraction set of a later endpoint operator preserves (4.2), the resonant
release, or the inherited marked response.

### 4.4 R-781/R-784/R-786

By the midpoint stage the actual finite-projective payload, mark, graph
cluster `Q`, matching weights, atom/phase data, `P/Q` readers, mirror tails
and target order are frozen.  The favorable statement that `Q` is fixed
before the finite `k` packet is **read** licenses fixed-test graph
approximation for that already compiled packet.  It does not say that the
same marked coefficient is nonzero for every packet selected later.

R-786 begins its compactness conclusion with the explicit assumption

```text
|<m,b_d>|>=delta                                   (4.3)
```

along a subsequence of the literal inherited packet.  Its weak-law
barycenter argument transports (4.3) through rerooting of that packet only.
It contains no packet-continuity or replacement statement.

---

## 5. The exact quantifier dependency

Package all frozen compiler data other than the word weights into `D`, and
write

```text
Persist(S,D,Q)
```

for persistence of the actual marked scalar on packet `S`.  The upstream
chain supplies, conditionally on reaching this branch, a statement of the
form

```text
there exist S_0,D_0,Q_0 with Persist(S_0,D_0,Q_0). (5.1)
```

R-790 supplies

```text
for every already fixed W_0 and lower bounds L
there exists S_1=S(W_0,L) with Riesz(S_1,W_0).     (5.2)
```

Here `W_0` is built after the relevant graph cluster/relative square has
been fixed.  What the global application needs is

```text
there exist S_1,D_1 such that
Riesz(S_1,W_0) and Persist(S_1,D_1,Q_0),            (5.3)
```

together with an exact identification of the `D_1` coefficient with the
inherited `D_0` coefficient.  Neither (5.1) nor (5.2) supplies (5.3).

The dependency is visible one stage at a time.  Given a prefix, let

```text
A_d(W_0,prefix)=late scales giving the Riesz contraction,
G_d(D_0,Q_0,prefix)=late scales admitting a persistence-compatible child.
                                                               (5.4)
```

The spectral block-average proof shows `A_d` is nonempty beyond every
threshold.  The upstream existential hierarchy gives no density or
largeness statement for `G_d`, and in its frozen form may give only the one
already chosen continuation.  There is no registered assertion

```text
A_d intersect G_d !=empty.                         (5.5)
```

A simple parity firewall shows why two separate cofinal choices cannot be
intersected formally.  For the spectral atom `lambda=-1`, a Riesz factor
annihilates that mode exactly when the new spacer is odd and leaves it
untouched when the spacer is even.  A logically independent persistence
condition could hold only on even continuations.  Both parity classes
contain arbitrarily superincreasing sequences, but their intersection is
empty.  This is a quantifier counterledger, not a dynamical counterexample
to the compiler.

Keeping `D_0` while replacing `S_0` evaluates a new family of physical
tests and loses (5.1).  Rebuilding the compiler on `S_1` produces new
matching/readers `D_1` and requires a new persistence theorem; if the
rebuild also changes the relevant cluster channel, the spectral choice was
made for the wrong `W`.  The ability of R-790 to handle a fixed countable
direct sum does not help with a channel that is selected only after the
rebuild unless that entire catalogue and the persistence transfer were
fixed beforehand.

---

## 6. What would close the packet bridge

Any one of the following would be sufficient new input.

1. **Choice-robust continuation.**  After `Q/W` and the compiler data are
   frozen, prove that the persistence-compatible set `G_d` meets every
   sufficiently long block, or at least every Riesz-good block used in the
   proof of R-790, with all response weights and `P/Q` readers unchanged.
2. **Positive packet disintegration.**  Express the inherited marked scalar
   as a positive average of scalars of adaptive packets with the same fully
   typed readers and weights, so one adaptive child inherits a quantitative
   lower bound.
3. **Exact same-row packet transport.**  Before the graph WOT split, map the
   old complement coefficient to the new one while preserving the payload,
   mark, matching weights, two reader charts, mirror tails and target order.
4. **Previsible universal spectral catalogue.**  Fix in advance a licensed
   countable family containing every channel that the upstream selection can
   later output, choose one Riesz sequence for its direct sum, and prove the
   upstream lower-frame extraction inside that prescribed sequence.

No frozen report proves any item.  In particular, merely assuming (4.3) for
the new packet would restate the missing bridge and is not used here.

---

## 7. Final ledger

```text
arbitrary superincreasing complement weights
 -> exact midpoint recursion (1.8), (2.6);                    PROVED

child payload translations
 -> s_d and s_d-2s_(d-1);                                    PROVED

R-790 adaptive growth
 -> both child payload translations escape;                  PROVED

new adaptive packet
 -> same complement cardinalities and formal critical alpha_d; PROVED

same cardinalities/formal weights
 -> inherited edge coefficients and P/Q readers;              FALSE

Q fixed before a finite packet is read
 -> upstream marked scalar persists for every later packet;    FALSE

upstream existential persistent packet
+ post-cluster existential Riesz packet
 -> one packet satisfying both;                                NO ARROW

generalized recursion
 -> persistence of its new barycenter;                         NO ARROW

adaptive packet replacement of the inherited R-784/R-786 witness; OPEN

uniform moving physical-diagonal/invariant-tail release of R-790; OPEN.
```

R-793 removes the claim that adaptive weights lose midpoint recursion.  It
does not remove either substantive R-790 gate: packet replacement still
needs a persistence-preserving origin bridge, and the physical diagonal
still needs its uniform reader/tail estimate or same-row release.

## Frozen inputs

```text
one_t_interleaved_lower_frame_attack_r730.md
r774_thin_gap_joint_energy_attack.md
r776_fixed_degree_thin_gap_attack.md
r781_antidiagonal_midpoint_graph_release_attack.md
r784_recursive_antidiagonal_depth_attack.md
r786_cantor_barycenter_weak_escape_attack.md
r790_adaptive_superincreasing_riesz_diagonal_attack.md
```

