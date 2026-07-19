# R-812: the physical replica lift reaches two complete rows, not the R-808 invariant atom

## 0. Verdict

**PARTIAL POSITIVE / OPEN; THE TWO GATES DO NOT YET UNIFY.**  There are two
exact replica lifts of the current R-810 energy, and each stops at a
different already-typed boundary.

1. Expand the current norm on the source and recover endpoint graph origin
   in the correct two-index triangular order.  This gives two complete
   packet rows which share the same source root.  Strong complement
   separation makes every other bounded packet collision negligible, but
   the common-root collision has full weight.  Thus one gets an ordinary
   unweighted **rooted** paired-row witness, not an all-separated one.
2. After taking the endpoint weak limit, the same-fiber replica is the
   positive channel `J^*P_0J`.  It is a product of weak operator limits.
   The same-index graph replica gives `J_j^*P_0J_j`, which retains the
   diagonal/collision, not `J^*P_0J`.  Independent row indices can recover
   the latter only in an iterated or moving-base limit.  A finite product
   source does not make that passage same-row.

The first lift gives a nonzero rooted full-row **mean**, not a nonzero
invariant projection of the centered fixed tensor.  Separating the two
source roots replaces the relative square by the independent product and
deletes the very covariance being measured.  Even after a hypothetical
separation, either complete row is a proper marginal.  Grouping the two
rows rolewise would require transferring a moving graph base to a fixed
product base, which is exactly the R-124 barrier.  Thus the lift stops
strictly before the all-separated two-row boundary of R-123; it does not
lower arity or prove the R-808 gate.

There is one genuine conditional bridge.  If a separately licensed replica
spatialization puts the current energy into one fixed-vector unitary Riesz
form, R-811 reduces every survivor to a root-of-unity atom.  Passing to the
corresponding finite power `T^r` and freezing graph-time residues turns that
atom into an invariant pure-full-top atom of exactly the R-808 type.  The
physical diagonal and conditional covariance do not furnish the required
spatialization.

An iid timewise parity joining is an exact firewall.  It is mixing, all of
its proper process marginals are product, and its current same-fiber
response has norm one, while every centered invariant projection is zero.
It is not a separated off-diagonal graph cluster.  Consequently joining
axioms, finite product sources, and proper-face typing alone cannot turn
current response into an invariant secret; literal one-generator origin
would have to do the missing work.

No current-energy release, graph-cluster ergodicity theorem, or universal
multiple-mixing theorem is proved.

---

## 1. The honest lift is a common-root paired-row Gram average

Let the current phase-persistent complement subcube have

```text
X_m={sum_(i<m) theta_i g_i:theta_i in {0,1}},
N_m=2^m,                 C_m=sum_(i<m)g_i,          (1.1)
```

with `g_i>4 sum_(h<i)g_h`.  Let `Y_x` denote the complete centered physical
leaf after every fixed reader, tail, mark, and finite polarization has been
summed.  R-810's current vector is

```text
B_m=1/N_m sum_(x in X_m)Y_x.                       (1.2)
```

On the frozen post-limit source, exactly

```text
||B_m||_2^2
 =1/N_m^2 sum_(x,y in X_m)<Y_x,Y_y>.              (1.3)
```

Write `Y_x=P_0Jf_x` at the endpoint interface.  Its pairing is

```text
<Y_x,Y_y>=<f_x,J^*P_0Jf_y>,                       (1.4)
```

the relative-square pairing minus its independent-product constant.  To
recover graph origin, first fix the finite packet catalogue, then choose
one late endpoint graph row for the left test and a second, still later row
for the right test.  This is the only weak-convergence order which recovers
the product `J^*P_0J`.  Both rows are nevertheless conditioned on the same
source point.  In the two-arm prototype the remote packet times are

```text
x, C_m-x, y, C_m-y,                               (1.5)
```

while the two rows have one common source root.  The full compiler adds a
frozen finite catalogue of roles.  It is fixed before the two graph stages
are chosen, so their remote gaps can be made larger than that entire finite
catalogue.  One expands the complete finite polarization before selecting
a term or a row.

### Lemma 1.1 (bounded-collision pairs have zero density)

For every fixed `R`, the proportion of pairs `(x,y) in X_m^2` for which
two remote packet times in (1.5) are within `R` tends to zero.  The common
source root is excluded from this statement and remains an exact collision.

**Proof.**  The six pairwise differences reduce, up to sign, to

```text
2x-C_m,  2y-C_m,  x-y,  x+y-C_m.                  (1.6)
```

Every expression in (1.6) is a signed digit sum with coefficients in
`{-1,0,1}`.  If `k` is its highest nonzero digit, strong separation gives

```text
|sum_(i<=k) epsilon_i g_i|
 >=g_k-sum_(i<k)g_i>3g_k/4.                       (1.7)
```

Hence a value of magnitude at most `R` has no nonzero digit above the
fixed index `K_R` determined by `g_k<=4R/3`.  For `x-y`, every higher pair
of digits must be equal; for `x+y-C_m`, every higher pair must be
complementary.  Each condition leaves two choices per higher block and at
most four choices per lower block.  Thus each bad cross form has at most

```text
N_m 2^(K_R+1)=O_R(N_m)                             (1.8)
```

pairs.  The within-row forms `2x-C_m` and `2y-C_m` exceed `R` for all
large `m` by (1.7).  Divide the finite union bound by `N_m^2`.  `QED`

Frozen packet offsets only enlarge `R`, and a frozen finite polarized
catalogue only multiplies the union bound by a fixed constant.  Remote
endpoint offsets are handled afterward by the triangular graph-stage
choice; none of this removes the shared source root.

Assume `||Y_x||_2<=M_0`.  Deleting the bad pairs changes (1.3) by at most
`M_0^2 o(1)`.  Therefore, if `||B_m||_2>=delta` along a subsequence, some
pair with no non-root bounded collision has

```text
Re <Y_x,Y_y> >=delta^2-o(1).                       (1.9)
```

After the usual finite-polarization pigeonhole, two-index graph
approximation, and subsequence choices, (1.9) gives an ordinary unweighted
same-`T` configuration of two complete remote rows with one common source
root.  One fixed paired tensor has nonzero rooted covariance.

This is useful provenance, but it is neither off-diagonal nor an order
descent.  Translating the second root away makes the two source replicas
asymptotically independent and replaces the relative-square term by the
product term subtracted in (1.4).  Retaining the covariance retains the
collision.  Moreover, if one somehow separates the roots, either complete
row remains a proper marginal of the doubled joining and may be the
original nonproduct row.  This is the complete-row obstruction in R-123
and Section 6 of `ergodic_component_origin_r461.md`.

Pairing the two copies of each role would formally restore the old role
count.  At finite stage, however, a role pair has a moving graph base such
as `(z,T^(y-x)z)`, while another role can see the opposite or another affine
lag.  Replacing these moving graph bases by `mu tensor mu` while the other
row times also move is a higher-order assertion.  Ordinary mixing applies
only after the other tests are fixed.  This is the moving-base/diagonal
decoder barrier of R-124, not a licensed finite-product-source reduction.

---

## 2. The post-limit relative square is not a same-index graph lift

Let the frozen endpoint reader be the intertwining Markov operator `J`.
For bounded endpoint tests `f,g`, the current centered pairing is

```text
<P_0Jf,P_0Jg>
 =<f,J^*P_0Jg>.                                    (2.1)
```

The channel `J^*P_0J` is the endpoint relative square over the source,
minus the independent-product constant part.  It is positive, but it is a
quadratic product of the already-taken weak limit.

Suppose literal graph readers `J_j` converge weakly to `J`.  Weak operator
convergence does not imply

```text
J_j^*P_0J_j -> J^*P_0J.                            (2.2)
```

For graph unitaries on the centered space, the left side of (2.2) is
`P_0` for every `j`.  The desired relative square instead uses two
conditionally independent copies of the limiting fiber.  It is approached,
when available, by crossed indices `J_j^*P_0J_k` with the two indices sent
late in the correct triangular order.

The bilateral shift gives the exact Hilbert firewall.  On finitely
supported centered vectors,

```text
U^j ->0 weakly,
(U^j)^*U^j=I,
(U^j)^*U^k=U^(k-j)->0 weakly when |k-j|->infinity. (2.3)
```

Thus the same-index replica retains the identity collision while the
independent-index replica sees the product of weak limits.  No compactness
or choice of a finite product source changes (2.3).

The literal diagonal has the same issue in measure language.  Evaluating
`S(z,w)` at `z=w` integrates against the singular graph measure
`Delta_mu`, not against `mu tensor mu`.  A replica lift can either retain
that collision, in which case it is not all-separated, or replace it by a
product base, in which case it changes the physical reader.  Synchronizing
two late graph rows while retaining the physical diagonal is precisely the
unproved current/future interchange, not an algebraic identity.

There is one safe escape: fix (1.3), then return to two finite literal
approximants in the triangular order described in Section 1.  That escape
is why the common-root paired-row provenance is honest.  It also explains
why the root collision and two complete rows remain and why no lower-arity
invariant atom is produced.

---

## 3. Conditional positive bridge: torsion becomes invariant after a finite power

The R-811 information is not lost.  It becomes decisive under one extra,
explicit spatialization hypothesis.

### Proposition 3.1 (torsion-to-invariant power bridge)

Suppose an ordinary cofinal same-sequence graph cluster `lambda`, one fixed
bounded pure-full-top tensor `F`, and its diagonal Koopman unitary `R` give
an exact fixed-vector representation

```text
E_m=||p_m(R)(F-int F dlambda)||_2^2+o(1),
p_m(z)=product_(i<m)(1+z^(c_iq^i))/2,              (3.1)
```

where `c_i` lies in one finite nonzero set.  If `limsup E_m>0`, then after
passing to a subsequence there are a root of unity `zeta`, of order `r`,
and a nonzero `zeta`-eigenprojection of the fixed vector.

Indeed, R-811 kills the component perpendicular to the closed span of all
root-of-unity eigenspaces.  If every individual rational atom were killed
in the limit, dominated convergence on that countable atomic sector would
kill the whole norm, so a surviving root may be fixed after a subsequence.

Now put `S=T^r`.  It is mixing.  Freeze every graph time modulo `r`:

```text
n_(ell,j)=r m_(ell,j)+s_ell.                       (3.2)
```

The finite residues `s_ell` are absorbed into the fixed colors, and the
same rows become literal graph rows of the one transformation `S`.  The
`zeta`-eigenvector is invariant under the diagonal `S` action.  Product
proper faces remain ergodic under `S`, so conditional expectation of this
centered invariant vector onto every strict face is zero.  It is therefore
an invariant pure-full-top atom of exactly the R-808 type, now for the
finite power `T^r`.

Proposition 3.1 proves that a *licensed fixed-vector unitary replica* adds
no new rational obstruction beyond the invariant-secret gate.  It does not
provide that replica.  In R-810 the map through `Diag` is unbounded, the
same-fiber channel is the noncontinuous product (2.1), and the physical
reader and terminal translation change along the current packet.  Hence
nonvanishing after the reader does not imply nonvanishing of the
pre-diagonal norm in (3.1).

---

## 4. Exact ergodic firewall: current response without an invariant atom

At every time choose independent fair signs `X_t,A_t` and put

```text
B_t=X_tA_t.                                        (4.1)
```

The resulting three-process joining is iid in time and therefore mixing
under the diagonal shift.  Every strict coordinate subcollection is a
product of Bernoulli processes.  With `X` as source and `A,B` as the two
remote roles,

```text
E(A_0|X)=E(B_0|X)=0,
E(A_0B_0|X)=X_0.                                   (4.2)
```

Thus the R-810 one-leaf quantities are

```text
S_X^0=0,
c_X=X_0,
B_X=X_0,
||B_X||_2=1.                                       (4.3)
```

Nevertheless the joining is mixing, so the invariant projection of every
centered fixed tensor is zero.  The visible top tensor itself satisfies

```text
X_0A_0B_0=1,                                      (4.4)
```

and becomes zero after centering.  Hence a nonzero current conditional
response is not even abstractly equivalent to a nonzero invariant
projection.

This joining can be generated from a finite product Bernoulli source by
fixed factor maps.  It is not a joining of separated powers of one fixed
color along one transformation.  Bernoulli cylinder spraying forbids that
literal realization.  Turning (4.1) into a separated off-diagonal graph
cluster would be theorem-strength, so (4.1)--(4.4) are a joining-level and
finite-product-source firewall, not a graph counterexample.

R-794 supplies a time-separated version of the same warning at the exact
relative-square physical level: its fixed positive iid kernel has mixing
source, all required pair products, and a strictly positive future-spacer
Cesaro invariant.  It too deliberately lacks separated one-generator graph
origin.  Therefore adding separation at the abstract joining level still
does not manufacture the missing invariant atom.

---

## 5. Relation to R-123 and R-124

R-123 already proves the strongest available implication in the
nonergodic branch:

```text
invariant pure-top atom in a least-order cluster
 -> slow near-one spectral mass in fixed graph pullbacks
 -> one ordinary separated witness consisting of two complete rows.
                                                               (5.1)
```

The derivative in (5.1) does not lower arity because either complete bad
row survives.  Section 1 reaches only the common-root precursor of that
paired-row geometry, and starts with a nonzero mean rather than an
invariant atom.  R-123 uses the invariant atom to choose a slow nonzero
translation which separates the roots while retaining covariance.  Current
energy supplies no such translation.  It therefore cannot improve (5.1).

R-124 identifies the exact proposed escape: pair corresponding roles,
regard the pair as one role of a product source, and transfer the moving
graph-base identity to the fixed product base.  Weak joining convergence
does not license that transfer while the decoder and the other row move.
Section 2 is the physical-reader form of the same obstruction.

The branch not seen by R-808 is an ergodic nonproduct cluster with nonzero
current conditional response.  In that branch every centered invariant
projection vanishes, so only a literal cyclic-origin theorem, a direct
physical-reader estimate, or a successful moving-base transfer can close
the gate.

---

## 6. Exact remaining interface

The valid implications are

```text
current physical norm nonvanishing
 -> ordinary common-root paired complete-row witness;          PROVED

common-root paired witness
 -> covariance-retaining all-separated paired witness;         OPEN
                                      requires slow translation/invariance

paired complete-row witness
 -> lower-arity pure-top joining on a fixed product base;       OPEN
                                      moving-base R-124 barrier

post-limit relative square
 -> same-index literal graph relative square;                   FALSE
                                      identity/collision (2.3)

licensed fixed-vector unitary replica + fixed-block nondecay
 -> torsion atom
 -> invariant pure-full-top atom for one finite power T^r;      PROVED

current physical norm nonvanishing
 -> licensed fixed-vector unitary replica;                      OPEN / NO ARROW

nonzero current conditional response
 -> nonzero centered invariant projection;                     FALSE ABSTRACTLY
                                      mixing parity firewall
```

One may name the missing conjunction

### `G_same-row-physical-replica-spatialization`

Starting from the literal current packet, either:

1. spatialize `P_0[Diag S_X^0+c_X]` as one fixed-vector unitary graph
   replica without replacing the physical diagonal, multiplying WOT limits,
   changing the current/future order, or retaining a complete bad row; or
2. prove its norm tends to zero directly on the phase-persistent fixed-block
   subcubes.

If the first alternative is achieved, Proposition 3.1 reduces its rational
sector to the R-808 invariant-secret gate.  R-812 does not achieve either
alternative.  Thus `G_current-diagonal-covariance-release` and
`G_finite-color-off-diagonal-cluster-ergodicity` remain distinct live gates,
with a conditional bridge but no unconditional unification.

No universal multiple-mixing theorem and no literal graph counterexample
is obtained.

## Frozen inputs

```text
r794_direct_adaptive_physical_diagonal_attack.md
r808_finite_color_entropy_spraying_attack.md
r810_current_energy_crossed_variance_comparison_attack.md
r811_fixed_block_riesz_torsion_dichotomy.md
ergodic_component_origin_r461.md
slow_selector_spectrum.md
singular_secret_decoder.md
```
