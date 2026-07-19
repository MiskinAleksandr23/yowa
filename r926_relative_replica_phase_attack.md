# R-926: a mixing proper-face graph limit can retain a relative replica phase

## 0. Verdict

**GENERIC GRAPH-LIMIT RELATIVE ERGODICITY IS FALSE / ERGODIC-COMPONENT,
EXTREMALITY, AND `K^*K` ROUTES ARE FALSE / A MIXING STRICT PROPER-FACE
CHANNEL WITH A NONTRIVIAL INVARIANT REPLICA PHASE IS CONSTRUCTED / IT IS
A WEAK LIMIT OF MIXING DETERMINISTIC COMMUTING AUTOMORPHISM-GRAPH SYSTEMS / THE
APPROXIMATING MAPS ARE NOT POWERS OF THE DISTINGUISHED GENERATOR /
RELATIVE PHASE EXCLUSION FOR LITERAL PAIRWISE-SEPARATED POWER GRAPHS IS
OPEN.**

Let

```text
lambda(dx,dy)=mu(dx)P_x(dy),             y=(y_1,y_2),       (0.1)
```

be the shared-root channel arising in the strict `s=2` packet reduction.
The tempting missing shortcut is that graph origin should make

```text
lambda tensor_X lambda
 =mu(dx)P_x(dy)P_x(dy')                                  (0.2)
```

ergodic, or at least remove a time-invariant relative phase between `y`
and `y'`.  This report gives a sharp negative result for every version of
that assertion which uses only the following soft data:

* every approximant is a deterministic invariant graph of commuting
  automorphisms over one fixed mixing source;
* the limiting joining itself is mixing and hence ergodic and extreme;
* every strict role face of the limit is product;
* a fixed fair-sign top packet has a strict response
  `0<||Kv||_2^2<1`;
* the graph maps commute with the shift and the convergence holds on every
  fixed process cylinder.

There is an explicit channel with all those properties for which (0.2)
has a nonconstant invariant `Z/3Z` phase.  Its packet direction satisfies

```text
Kv=rho S_0,              K^*S_0=rho v,
K^*K v=rho^2 v,          rho=1/3.                         (0.3)
```

Thus the ordinary cochannel is strictly contractive on the active packet
and nevertheless a compact relative phase survives elsewhere in the
complete-process relative square.

The channel is also the weak limit of deterministic shift-commuting
automorphism graphs on a countable-track Bernoulli shift.  Rare reset markers make the
compact cocycle exact on every fixed window with error `O(L epsilon_m)`.
On windows of length comparable to `1/epsilon_m`, a reset remains visible
with probability bounded away from zero.  This is an exact model of the
fixed-cylinder/moving-cycle noncommutation isolated in R-920.

The maps in this construction are not powers of the one generator.  They
do not satisfy the signed endpoint-collision and common-difference
identities of literal off-diagonal power rows.  Consequently the report is
not a counterexample to `G_2`, triple mixing, or Rokhlin's problem.

The explicit same-carrier Bernoulli system has infinite Kolmogorov--Sinai
entropy.  Thus the construction also does not show that the same firewall
can be realized on the zero-entropy carrier forced in the active
least-failed-order reduction.  Both zero entropy and literal power origin
remain extra structure not tested by this example.

The minimal premise which removes this particular obstruction is exactly

### `G_R926-literal-power-relative-phase-exclusion`

> For every strict proper-face cluster obtained from one pairwise-separated
> sequence of powers of one mixing `Z`-automorphism, the extension over the
> retained root is relatively weakly mixing; equivalently, every invariant
> function in its relative square is root-measurable.

That premise is not proved.  Moreover it only removes the invariant-phase
firewall.  To close R-920 one must still spatialize the relevant replica
ratio on two frozen physical rows at the moving cycle-completing offsets,
or prove a uniform relative Blum--Hanson statement for that moving reader
catalogue.  Fixed-cylinder relative weak mixing alone does not exchange
those limits.

---

## 1. The strict proper-face channel

Work additively in `G=Z/3Z`.  Let the root carry two independent iid
processes

```text
S=(S_t)_(t in Z),             S_t in {-1,1},
R=(R_t)_(t in Z),             R_t in G,                    (1.1)
```

with their fair and Haar laws.  Independently choose `C_0` Haar in `G`
and define the two-sided compact cocycle path by

```text
C_(t+1)=C_t+R_t.                                           (1.2)
```

Let `A=(A_t)` be another iid fair-sign process, independent of everything
above.  Fix

```text
f(0)=f(1)=1,             f(2)=-1,
rho=E_Haar f=1/3,                                         (1.3)
```

and define the two remote sign processes

```text
Y_(1,t)=A_t,
Y_(2,t)=S_t f(C_t) A_t.                                  (1.4)
```

This is first a typed process joining with root `(S,R)` and two sign
roles.  To put all three roles on the same standard space, take the base
space to have countably many independent sign and `G` Bernoulli tracks.
Use `(S,R)` as two distinguished root tracks and attach independent filler
tracks of the required types to both remote roles.  A fixed enumeration of
the countable tracks identifies every completed role with the same
Bernoulli system `(X,mu,T)`.  Filler tracks never enter any displayed
identity, so it is enough to verify the typed core.  This convenient
countable-track carrier has `h_mu(T)=infinity`; no zero-entropy
same-carrier realization is asserted.

### Proposition 1.1 (all strict process faces are product)

The three pair marginals

```text
(X,Y_1),                 (X,Y_2),                 (Y_1,Y_2) (1.5)
```

are products after the independent filler completion.

### Proof

`Y_1=A` is independent of the root.  Conditional on `(S,R,C)`, the pad
`A` makes `Y_2` an iid fair-sign process, so its law does not depend on the
root.  Finally put

```text
B_t=Y_(1,t)Y_(2,t)=S_t f(C_t).                           (1.6)
```

The iid fair process `S` is independent of `C`.  Coordinatewise
multiplication by `S` makes `B` an iid fair process independent of `A`.
The invertible change `(A,B) -> (Y_1=A,Y_2=AB)` therefore shows that
`Y_1,Y_2` are independent Bernoulli processes.  Independent filler tracks
preserve all three product statements.  `square`

For the fixed top packet

```text
v(Y)=Y_(1,0)Y_(2,0),              ||v||_2=1,             (1.7)
```

Haar invariance of the conditional phase gives

```text
Kv=E[v|X]=rho S_0,
theta=||Kv||_2^2=rho^2=1/9.                              (1.8)
```

Thus this is a literal strict scalar channel, not merely an unrelated
compact extension appended to a product packet.

### Proposition 1.2 (the complete joining is mixing)

The diagonal process system carrying the joining is mixing.

### Proof

Under Haar `C_0` and iid Haar increments `R_t`, the process `C=(C_t)` is
itself iid Haar; conversely `R_t=C_(t+1)-C_t`.  Hence the whole joining is
a shift-equivariant factor of the product Bernoulli process

```text
(S,C,A, all filler tracks).                              (1.9)
```

Factors of mixing systems are mixing.  `square`

In particular the joining has only one diagonal ergodic component and is
an extreme invariant joining.  Passing to an ergodic component or an
extreme point cannot change the example.

---

## 2. The invariant relative phase

Disintegrate over the complete root `X`, including `S` and `R`.  One
conditional sample contains an independent Haar initial phase `C_0` and
an independent pad `A`.  Two samples in the relative square have phases
`C^(1),C^(2)` driven by the same root increment process `R`.

### Theorem 2.1 (nontrivial invariant replica phase)

In `lambda tensor_X lambda`,

```text
Delta=C_0^(1)-C_0^(2) in G                              (2.1)
```

is a measurable, Haar-distributed, nonconstant invariant variable.
Consequently the extension `lambda -> X` is not relatively weakly mixing
and its relative square is not ergodic.

### Proof

First check measurability.  From one complete remote pair and the root one
knows

```text
f(C_t)=S_t Y_(1,t)Y_(2,t)              for every t.       (2.2)
```

For each of the three candidates `c` for `C_0`, the root increments `R`
determine a candidate path by (1.2).  Almost every iid increment path
visits every group state infinitely often.  For each nonzero
`delta in G`, the two words `f(a)` and `f(a+delta)` differ for some `a`.
Therefore exactly one candidate phase agrees with the complete word in
(2.2), almost surely.  This recovers `C_0` measurably.

Under one time shift both replica phases acquire the same increment:

```text
C_1^(1)-C_1^(2)
 =(C_0^(1)+R_0)-(C_0^(2)+R_0)=Delta.                     (2.3)
```

Conditional independence makes the two initial phases independent Haar,
so their difference is Haar and nonconstant.  `square`

This example is stronger than the constant biased sign in the R-920
firewall.  There is no nonergodic component in the one-copy joining to
discard: the one-copy joining is mixing.  The compact datum appears only
after two fibers are synchronized over the root.

### Corollary 2.2 (finite polynomial recurrences do not remove it)

The phase ratio in this example is constant in time.  It therefore
satisfies every scalar finite-difference period equation and every
annihilating Laurent polynomial which vanishes on constants.  Thus the
exact cofactor-cycle recurrences of the R-924 type collapse the phase only
when the replicas live on a weakly mixing spatial system, or when relative
weak mixing of the synchronized replica system has independently been
proved.  Channel algebra alone permits the phase.

---

## 3. `K^*K` does not see the phase

Let `K:L2(mu^2)->L2(mu)` be the conditional-expectation operator of the
two-remote-role channel.  The remote process pair has product law by
Proposition 1.1.  With `v` from (1.7),

```text
Kv=rho S_0.                                               (3.1)
```

Moreover `C` is iid Haar in the unconditional representation.  Hence the
variables

```text
v_t=S_t f(C_t)                                            (3.2)
```

are iid fair signs, and a one-site Bayes calculation gives

```text
E[S_0|Y_1,Y_2]=rho v,
K^*S_0=rho v.                                             (3.3)
```

This is conditioning on the complete remote processes, not only on their
time-zero coordinates.  Indeed `(Y_1,Y_2)` generates `(A,v)`, up to
independent fillers.  The process of pairs `(S_t,C_t)` is iid, so
`(S_0,v_0)` is independent of `(v_t)_(t!=0)`; and `A` and the fillers are
independent of `(S,v)`.  Thus the complete-process conditional expectation
reduces exactly to the displayed one-site Bayes calculation.

Therefore

```text
K^*K v=rho^2v,                 0<rho^2<1.                 (3.4)
```

The invariant `Delta` is a two-replica, complete-process variable.  It is
not a norm-one vector in the one-copy packet eigenspace (3.4).  Neither a
spectral gap nor strict contraction of `K^*K` on the exposed packet rules
out compact relative structure elsewhere in the relative square.

Conversely, merely finding eigenvalue one for a nonlinear relative-square
reader would identify the obstruction but would not spatialize it into
two fixed original graph rows.  `K^*K` and moving physical cycles have
different limit orders.

---

## 4. Deterministic mixing automorphism-graph approximants

The preceding channel is not only a static joining.  It is a fixed-cylinder
limit of deterministic commuting automorphism-graph systems.

Take a countable-track Bernoulli source with distinguished tracks `S,R`
and infinitely many independent reservoirs of fair signs and Haar
`G`-symbols.  At stage `m`, reserve fresh tracks, with all their track
indices escaping as `m->infinity`, and construct:

```text
M_(m,t) in {0,1},         P[M_(m,t)=1]=epsilon_m=2^(-m),
Q_(m,t) in G              iid Haar,
A_(m,t) in {-1,1}         iid fair.                         (4.1)
```

For instance `M_(m,t)=1` iff `m` fresh fair bits are all `+1`.  The marker
process is iid.  Let

```text
tau_m(t)=max{k<=t:M_(m,k)=1},
C_(m,t)=Q_(m,tau_m(t))+sum_(u=tau_m(t))^(t-1) R_u.       (4.2)
```

The last marker is finite almost surely.  Define the distinguished output
tracks

```text
Y_(1,m,t)=A_(m,t),
Y_(2,m,t)=S_t f(C_(m,t))A_(m,t).                         (4.3)
```

Enumerate the sign tracks and the `G`-tracks separately, and regard the
track occupied by `S` as the distinguished sign slot in every copy of
`X`.  For each `m`, choose two type-preserving track-permutation
automorphisms `P_(1,m),P_(2,m)` with the following properties.

* Both distinguished output sign slots read the source track `A_m`.
* Apart from that intentional common track, the source preimages of every
  fixed finite catalogue of output tracks are eventually pairwise
  disjoint, avoid the stage controls, and have indices escaping to
  infinity.

Such permutations are obtained by assigning the first `m` output tracks
of each type to disjoint fresh blocks and then completing the two finite
partial bijections arbitrarily.

Define a controlled flip `D_m` on the source by changing only the `A_m`
track:

```text
(D_m A_m)_t=S_t f(C_(m,t))A_(m,t),                      (4.4)
```

and leaving every control and every other track unchanged.  The
multiplier in (4.4) does not use `A_m`, so `D_m^2=id`.  Conditional on all
control tracks it is translation of the Haar sign process `A_m` by a
fixed sign path.  Hence `D_m` is measure preserving.  Formula (4.2) is
shift equivariant, so `D_m` commutes with `T`.

Now set

```text
F_(1,m)=P_(1,m),             F_(2,m)=P_(2,m) o D_m.      (4.5)
```

These are invertible measure-preserving transformations commuting with
`T`.  Their distinguished output processes are exactly (4.3), are each
Bernoulli, and are independent by the same `S`-pad calculation as
Proposition 1.1.  The two *complete* outputs cannot be independent at a
finite stage, because each automorphism retains all source information.
The escaping track permutations instead make every fixed joint output
cylinder converge to the independent filler completion used in Section
1.  This is the same weak, rather than finite-stage exact, proper-face
separation available for power graphs.

Put

```text
lambda_m=(id,F_(1,m),F_(2,m))_*mu.                       (4.6)
```

Every `lambda_m` is a deterministic graph over its root.  Projection to
the root is a dynamical isomorphism from `(X^3,lambda_m,T^3)` to
`(X,mu,T)`, so every graph system is mixing.

### Proposition 4.1 (fixed-cylinder graph convergence)

```text
lambda_m ->lambda.                                        (4.7)
```

### Proof

Fix a cylinder using finitely many root and output tracks and a time window
`E`.  For large `m`, every reserved stage track and every source preimage
of a requested noncore output track is outside the root catalogue; the
requested noncore preimages in the two outputs are pairwise distinct and
avoid the core controls.  They therefore have exactly the fresh independent
laws of the limiting filler coordinates.  The complete maps remain
automorphisms because the unrequested source tracks, including all
controls, are merely sent to output indices escaping with `m`.

On an interval containing `E`, (4.2) obeys

```text
C_(m,t+1)=C_(m,t)+R_t                                    (4.8)
```

unless there is a marker at `t+1`.  If the interval contains `L`
transitions, the probability of any defect is at most

```text
L epsilon_m.                                               (4.9)
```

Before the first possible defect, the reset value at the last marker is
Haar and independent of the fixed root cylinder, so it supplies exactly
the Haar initial phase in (1.2).  Coupling by (4.8) and (4.9) proves
convergence on the chosen cylinder.  A countable determining family gives
(4.7).  `square`

The construction deliberately has no moving-window uniformity.  For a
window of `L_m` transitions,

```text
P[at least one reset]
 =1-(1-epsilon_m)^(L_m).                                 (4.10)
```

This tends to zero for every fixed `L`, but for
`L_m=1/epsilon_m=2^m` it stays above `1/2` and tends to `1-e^(-1)`.
Thus a row-dependent cycle window can locate precisely the defects which
disappear from every fixed process cylinder.

---

## 5. Why this is not a power-graph counterexample

The maps `F_(a,m)` are automorphisms and commute with `T`, but they are
track-permutation/marker-reset maps, not powers `T^(n_(a,m))`.  This
distinction is exact: a power sends the distinguished `S` track to a time
translate of that same track, whereas `F_(1,m)` sends it to the independent
track `A_m`, and `F_(2,m)` sends it to the controlled flip of `A_m`.
Thus neither map agrees almost surely with any power.  In particular there
is no common integer labelling for which all cross-row identities reduce to signed endpoint
equalities such as

```text
T^(n_i)T^d=T^(n_i+d).                                     (5.1)
```

The rare resets are exactly where the power-row rectangle or cofactor
cycle would fail.  Fixed-window weak convergence hides them, whereas a
moving endpoint collision may hit them with the positive probability in
(4.10).

This establishes the following sharp separation.

```text
weak limit of deterministic mixing commuting automorphism graphs
+ mixing/extreme limit
+ all proper faces product
+ strict top response
    -> relative weak mixing                              FALSE;

same assertions plus literal powers of one fixed T
+ pairwise-separated signed endpoint chronology
    -> relative weak mixing                              OPEN. (5.2)
```

An actual realization of the second line with a surviving phase would be
a genuine power-origin obstruction of theorem strength.  No such
realization is constructed here.

---

## 6. Ergodic decomposition and the exact remaining premises

For completeness, if an arbitrary proper-face joining is decomposed into
diagonal ergodic components, every proper face remains product on almost
every component: its barycenter is the ergodic product action, hence an
extreme invariant probability.  A nonzero top correlation survives on at
least one component.  This familiar reduction does not imply relative
weak mixing of the component over its root.

The present joining is already mixing, so it is a direct counterexample to
that attempted implication.  Relative compactness is compatible with a
mixing total extension; only the synchronized fibre square reveals the
compact difference coordinate.

There are therefore two logically separate remaining inputs.

1. **Phase exclusion.**  Prove
   `G_R926-literal-power-relative-phase-exclusion`, namely relative weak
   mixing of the channel produced by a literal separated power cluster.
   This exactly forbids a nonconstant `Delta` in the abstract replica
   system.
2. **Moving spatialization.**  Realize the cycle/cofactor ratio on two
   physical rows frozen before a later gap escapes, respecting all literal
   endpoint collisions.  Equivalently, prove the R-920 moving-cycle TV
   premise or a uniform relative Blum--Hanson substitute.

Premise 1 does not imply Premise 2 by ordinary fixed-cylinder convergence.
If a polynomial recurrence first appears only after taking the abstract
relative-product limit, qualitative relative weak mixing has the same
moving-vector quantifier problem as qualitative mixing on the original
source.

---

## 7. Ledger

```text
all proper process faces in the Z/3 channel are product          PROVED
fixed top packet has theta=1/9                                   PROVED
one-copy joining is mixing / ergodic / extreme                   PROVED
relative square has nonconstant invariant phase Delta            PROVED
ergodic-component selection removes the phase                    FALSE
K^*K strict contraction excludes relative compact phase          FALSE
deterministic commuting mixing graph approximants exist          PROVED
approximating graph maps can be chosen automorphisms              PROVED
fixed-window cocycle error is O(L epsilon_m)                      PROVED
moving L_m=1/epsilon_m reset probability stays positive          PROVED
approximating graph maps are powers of one generator              FALSE
explicit approximating carrier has h_mu(T)=infinity              PROVED
zero-entropy automorphism-graph realization                       NONE
generic graph-limit origin forces relative weak mixing            FALSE
literal separated power origin forces relative weak mixing        OPEN
R-920 moving-cycle spatialization                                 OPEN
G_2 / triple mixing                                               OPEN
same-one-T power-graph counterexample                             NONE.
```
