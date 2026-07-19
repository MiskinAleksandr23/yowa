# Hostile audit of R-812: physical replicas and the invariant-secret bridge

## 0. Verdict

**PASS / BOTH UNCONDITIONAL GATES REMAIN OPEN.**  The frozen R-812 report,
checker, and manifest have the advertised hashes.  The bounded-collision
count, extraction from the complete complex Gram energy, mandatory source-
root collision, same-index/crossed-index WOT distinction, conditional
torsion-to-invariant-power bridge, parity firewall, and the stated uses of
R-123 and R-124 are correct.

No primary repair is required.  The positive output is exactly a rooted
two-complete-row witness and a conditional reduction of any *licensed fixed-
vector* Riesz replica to the invariant-secret gate for a finite power.  It
does not spatialize the physical current energy, separate the common roots
while preserving covariance, transfer a moving graph base to a product
base, prove cluster ergodicity, or prove multiple mixing.

---

## 1. Frozen bundle and collision ledger

For the packet cube

```text
X_m={sum_(i<m) theta_i g_i:theta_i in {0,1}},
C_m=sum_(i<m)g_i,
g_i>4 sum_(h<i)g_h,
```

the four prototype remote times are

```text
x, C_m-x, y, C_m-y.                                  (1.1)
```

Their six differences reduce, up to sign, to

```text
2x-C_m, 2y-C_m, x-y, x+y-C_m.                       (1.2)
```

If the highest nonzero signed digit is `k`, newest-digit domination gives

```text
|sum_(i<=k) epsilon_i g_i|
 >=g_k-sum_(i<k)g_i>3g_k/4.                         (1.3)
```

Thus a bounded cross difference forces all sufficiently high digit pairs
to be equal or complementary.  Each of the two cross forms has
`O_R(2^m)` solutions, while the within-row forms have none for all large
`m`.  The bad proportion is therefore `O_R(2^(-m))`.  At radius zero the
two bad cross sets are exactly `x=y` and `x+y=C_m`; they are disjoint
because `2x=C_m` is impossible, so there are exactly `2N_m` bad pairs.

There are two different kinds of offsets in the full compiler, and R-812
keeps them in the right order.

1. A fixed finite packet/polarization catalogue contributes bounded
   additive offsets and only changes the finite union constant.  More
   generally, for any frozen offsets, an equation of the form

   ```text
   epsilon x-epsilon' y+D=e, |e|<=R,
   ```

   with a nonzero packet coefficient has at most `(2R+1)N_m` solutions:
   after one packet vertex and `e` are fixed, the other is determined.
   A within-row equation `2x+D=e` has the same `O_R(N_m)` bound after the
   unused second vertex is counted.
2. Two parallel endpoint tracks with the same packet coefficient would
   have a difference independent of `(x,y)` and could collide on all
   `N_m^2` pairs.  They are not covered by the digit count.  R-812 instead
   fixes the finite packet catalogue first and then chooses the two graph
   stages triangularly, with all distinct endpoint tracks farther apart
   than that catalogue.  This removes the parallel collisions before the
   density argument is invoked.

This separation of duties is essential and is present in the primary
report.  It also explains why the root is explicitly excluded: the two
conditional endpoint replicas are based at the same source point for every
`(x,y)`.  That collision has weight one and no packet digit or later remote
track choice changes it.

---

## 2. Complete complex Gram extraction

Let the fully summed physical leaf be `Y_x`, including all finite
polarization coefficients and cross terms, and put

```text
B_m=N_m^(-1)sum_x Y_x.
```

In a complex Hilbert space the exact identity is

```text
||B_m||^2=N_m^(-2)sum_(x,y)<Y_x,Y_y>.               (2.1)
```

The complete sum in (2.1) is real because it is a squared norm; individual
matrix coefficients need not be real or positive.  If `||Y_x||<=M_0` and
`D_m` is the symmetric set of non-root collision pairs, then

```text
|N_m^(-2)sum_((x,y) in D_m)<Y_x,Y_y>|
 <=M_0^2 |D_m|/N_m^2=o(1).                         (2.2)
```

Consequently nonvanishing of `||B_m||` leaves positive *real part* in the
good-pair sum, so some good pair satisfies

```text
Re <Y_x,Y_y> >= ||B_m||^2-o(1).                    (2.3)
```

No termwise positivity is used.  R-810 first sums the fixed finite
projective payload linearly and only then expands the final norm.  Expanding
the selected nonzero coefficient of the two complete sums yields one of a
fixed finite number of polarized pairs; a subsequence fixes that pair.
Its raw complex covariance is nonzero whenever its nonzero coefficient-
weighted contribution is nonzero.  Hence the resulting witness is an
ordinary, unweighted-in-the-packet-index paired tensor, while all original
finite complex coefficients were handled before the pigeonhole step.

The two endpoint graph approximations must be taken in the triangular WOT
order.  That order recovers a literal pair of complete remote rows.  Both
remain over the same source root, so (2.3) is a rooted witness, not an
off-diagonal one and not an arity descent.

---

## 3. Same-index and crossed-index replicas

For the limiting endpoint reader `J`, the centered relative-square channel
is

```text
<P_0Jf,P_0Jg>=<f,J^*P_0Jg>.                        (3.1)
```

If `J_j->J` only in WOT, multiplication is not continuous.  The bilateral
shift is the exact firewall:

```text
U^j ->0 in WOT,
(U^j)^*U^j=I,
(U^j)^*U^k=U^(k-j)->0 in WOT if |k-j|->infinity.   (3.2)
```

Thus a same-index graph replica retains its deterministic diagonal.  It
does not converge to the product of the weak limits.  Crossed indices can
recover `J^*P_0J` only in the iterated order: with `j` fixed take `k` late,
then take `j` late.  A diagonal choice can be made only after freezing a
finite or countable dense test catalogue.  R-812 says "when available" and
uses precisely this triangular order; it does not assert joint WOT
continuity.

The measure version is identical.  Same-index evaluation lives on the
singular diagonal/graph base.  Replacing it by two independent fibers
changes the base.  Returning to two finite graph approximants preserves
literal origin but also preserves their common source root.  This is why
the WOT escape proves the rooted provenance and nothing stronger.

---

## 4. The conditional torsion bridge

Proposition 3.1 begins with an explicit extra hypothesis: one fixed vector
`xi=F-int F` and one fixed unitary `R` satisfy

```text
E_m=||p_m(R)xi||^2+o(1),
p_m(z)=product_(i<m)(1+z^(c_iq^i))/2.               (4.1)
```

R-811 gives convergence to zero on the orthogonal complement of the
countable direct sum of root-of-unity eigenspaces.  On the rational atomic
sector,

```text
||p_m(R)xi||^2=sum_z |p_m(z)|^2 ||P_z xi||^2.       (4.2)
```

The summands are dominated by the fixed summable atomic masses.  If every
fixed rational atom vanished, dominated convergence would make (4.2)
vanish.  Therefore fixed-vector nondecay selects one fixed root of unity
`zeta` with `P_zeta xi !=0` and nondecay along a subsequence.  This argument
would be false for a moving vector or moving spectral measure; those are
excluded by the premise.

Let `r` be the order of `zeta`.  Then the selected eigenvector is invariant
for the diagonal action of `S=T^r`.  After a subsequence, each finite list
of graph times has a fixed residue,

```text
n_(ell,j)=r m_(ell,j)+s_ell.                        (4.3)
```

The coordinatewise fixed powers `T^(s_ell)` are absorbed into the fixed
colors, and the remaining rows are literal rows of `S`.  Pairwise gap
escape survives division by `r`.  Since powers of a mixing transformation
are mixing, every strict product face is ergodic for diagonal `S`.
Conditional expectation onto a strict face intertwines the diagonal
action; applied to the centered invariant eigenprojection it is therefore
a centered invariant function on an ergodic face and equals zero.  The
selected vector is pure full top.

This proves only the conditional bridge

```text
licensed fixed-vector replica
 -> torsion atom
 -> invariant pure-full-top atom for a finite power.           (4.4)
```

It does not construct (4.1) from the physical current norm.  The unbounded
physical diagonal, the product `J^*P_0J`, and the moving reader/vector are
exactly the missing spatialization.  R-812 marks that arrow open.

---

## 5. Parity firewall

At each time let `X,A` be independent fair signs and put `B=XA`.  Across
time take iid copies.  The three-process system is Bernoulli and hence
mixing.  Every strict coordinate-process marginal is product: each of
`(X,A)`, `(X,B)`, and `(A,B)` is obtained by a bijection from two
independent fair-sign processes.  Yet

```text
E(A|X)=E(B|X)=0,
E(AB|X)=X,
||E(AB|X)||_2=1.                                   (5.1)
```

Every centered invariant projection is zero because the joining is
mixing.  The visible top monomial satisfies `XAB=1` and itself disappears
after centering.  This exactly separates current conditional response from
an invariant centered secret at the abstract joining level.

The example is generated by a finite product Bernoulli source, but its
three roles are fixed factor maps, not separated powers of one fixed color
along one transformation.  It is therefore a firewall against a soft
joining inference, not a graph-origin counterexample.  R-812 states this
scope correctly.

---

## 6. Exact scope of R-123 and R-124

R-123 starts with a nonzero invariant pure-top projection in a least-order
cluster.  Mean ergodicity and a slow diagonal then choose
`d_j->infinity` with `d_j` negligible relative to the original row gaps,
while retaining a nonzero covariance.  The resulting `2r` sites are all
separated and contain two complete original-size rows.  Either complete
row is a proper face of the doubled configuration, so this is not an
order descent.  R-812 starts only from a current mean/common-root covariance
and has no invariant projection with which to choose the slow root
translation.  Calling its output the common-root precursor, rather than
the R-123 all-separated witness, is exact.

R-124 distinguishes an identity on the singular moving graph base from
the desired identity on the fixed product base.  Weak convergence controls
fixed tests, whereas the decoder/paired role and the coordinatewise row
translation move together.  Its Bernoulli swap audit disproves the weak-
base inference in general; it is explicitly not a cross-separated graph
counterexample.  In the cross-separated case the desired promotion is an
unavailable higher-order correlation, not a consequence of ordinary
mixing.  R-812 invokes R-124 only for this barrier and leaves the transfer
open; it does not cite R-124 as an impossibility theorem for literal graph
origin.

---

## 7. Audit ledger

```text
primary report/checker/manifest hashes;                         PASS
prototype collision density and exact zero-radius count;       PASS
full frozen offsets plus triangular endpoint-track ledger;     PASS
complete complex Gram extraction and finite polarization;      PASS
mandatory common-root collision of full weight;                PASS
same-index identity versus crossed triangular WOT limit;       PASS
fixed-vector torsion selection by dominated convergence;       PASS
finite-power residues and pure-face inheritance;               PASS
mixing parity/current-response firewall;                       PASS
R-123 all-separated complete-row scope;                        PASS
R-124 moving-base scope;                                       PASS

G_same-row-physical-replica-spatialization;                    OPEN
common-root -> covariance-retaining separated roots;           OPEN
moving graph base -> fixed product base;                       OPEN
G_current-diagonal-covariance-release;                         OPEN
G_finite-color-off-diagonal-cluster-ergodicity;                OPEN
material flaw requiring primary repair;                       NONE.
```

## Frozen primary bundle

```text
r812_physical_replica_invariant_secret_unification_attack.md
verify_r812_physical_replica_invariant_secret_unification_attack.py
physical_replica_invariant_secret_unification_r812.sha256
```
