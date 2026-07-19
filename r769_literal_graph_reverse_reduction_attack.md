# R-769D: literal-graph reverse-reduction and incidence-norming attack

## 0. Verdict

The synchronized-root gate is equivalent to productness if its moving
vectors are allowed to be arbitrary.  It is **not currently proved
equivalent** at the much narrower physical incidence syntax used by
R-766--R-768.

Let `kappa` be an `r`-fold diagonally invariant joining with product proper
marginals, let

```text
V=V_kappa P_top:H_top->L2_0(mu),
K_d=P_0M_dV,
mathcal R=U_0^[tensor(r-1)],                       (0.1)
```

and let `0!=d in L_infinity intersect L2_0`.  Then

```text
kappa!=mu^[r]
 <=> V!=0
 <=> K_d is noncompact
 => there are weakly-null x_n,h_n with
       liminf |<x_n,K_dh_n>|>0.                   (0.2)
```

The last vectors can be chosen explicitly.  Take `h` with `v=Vh!=0`, put
`h_n=mathcal R^[k_n]h`, and normalize

```text
x_n=K_dh_n/||K_dh_n||_2.                          (0.3)
```

Mixing gives `||K_dh_n||_2->||d||_2||v||_2`.  Thus an unrestricted
weak--weak version of the gate would already be exactly productness.

But (0.3) is not the root vector licensed by the physical chart.  The
licensed root has one fixed-color orbit form `U^[k_n]y`.  For the same
canonical remote sequence, every such co-moving root satisfies the exact
opposite conclusion:

```text
<U^[k_n]y,K_d mathcal R^[k_n]h>
 =int d U^[k_n](conjugate(y)v)dmu ->0.             (0.4)
```

Here `d` is centered and mixing applies after `L1` truncation.  Therefore
noncompactness of `K_d`, although equivalent to nonproductness, does not
synthesize a permitted synchronized-root coefficient.

The actual remote vectors are still narrower:

```text
h_n=tensor_(a!=a_*)
 [U^[q_(alpha(a))(n)]f_(a,0)
  U^[q_(beta(a))(n)]f_(a,1)-mean],                (0.5)
```

with fixed bounded centered colors, one legal incidence map, and all
required active gaps escaping.  The colors and incidence are selected once
before `n` moves.  The unrestricted parity stress of R-768 has a special
multiplicative alignment with `d`, but its repeated remote tensor is
**not** an instance of (0.5).  In fact the parity conditional operator
annihilates every actual finite-cylinder surjective loopless incidence
payload of this type once the active windows separate.  Thus even that
abstract stress does not supply the missing physical converse.

At a finite literal graph row there is an exact additional identity, but it
does not close the gap.  The conditional pullback is multiplicative on
bounded cylinder tensors.  Its domain norm is the actual moving remote graph
marginal, not the limiting product Hilbert space, and only fixed-test WOT
convergence survives.  Multiplication is not WOT-continuous.  Consequently
finite-row multiplicativity neither turns a fixed nonproduct witness into
(0.5) nor gives a common/finite-rank packet of the branch-adaptive tails in
R-768C.

The exact ledger is

```text
nonproduct kappa
 -> unrestricted weak--weak nondecaying K_d diagonal;          PROVED

that canonical diagonal
 -> co-moving single-orbit root coefficient;                   DECAYS,
                                                           equation (0.4)

nonproduct kappa
 -> some fixed-color split-quadratic incidence coefficient
    fails to decay;                                            OPEN
                                      G_reverse-incidence-norming

literal finite graph pullback multiplicativity
 -> common or uniformly low-rank outer-history tail packet;    NO ARROW

norm-precompact desynchronized tail packet
 -> synchronized-root coefficient decays;                      PROVED

common-tail BH packet + simultaneous licensed branch limits
 -> one small retained branch;                                 CONDITIONAL
                                                               R-768C

failure of G_PG-synchronized-root
 -> nonproduct literal graph cluster;                          PROVED

nonproduct literal graph cluster
 -> failure of G_PG-synchronized-root for that same kappa;     NOT PROVED.
```

Thus `G_PG-synchronized-root` remains a sufficient origin-sensitive gate,
but no same-cluster reverse equivalence is registered.  No nonproduct
literal graph cluster, graph counterexample, or proof of multiple mixing is
constructed here.

---

## 1. Unrestricted reverse reduction

Product proper marginals imply that the only possible defect of `kappa` is
its full centered tensor.  Hence

```text
kappa=mu^[r] iff V_kappa P_top=0.                  (1.1)
```

Suppose `Vh=v!=0`.  Diagonal invariance gives

```text
V mathcal R^k h=U^k v.                            (1.2)
```

Since the remote top representation is mixing,
`mathcal R^k h->0` weakly.  R-766B's compactness calculation gives

```text
||K_d mathcal R^k h||_2^2
 =||P_0(dU^kv)||_2^2
 ->||d||_2^2||v||_2^2.                            (1.3)
```

Indeed

```text
||P_0(dU^kv)||_2^2
 =int |d|^2U^k|v|^2dmu-|int dU^kv dmu|^2,         (1.4)
```

and mixing plus truncation handles `|v|^2 in L1`.  The normalized images
in (0.3) are weakly null because a bounded operator maps weakly convergent
sequences to weakly convergent sequences and the denominator has a positive
limit.  Their pairing with `K_dh_n` equals `||K_dh_n||_2`, proving (0.2).

This also locates the strength of arbitrary compactness: asking every
weakly-null diagonal to decay forces `K_d` compact and therefore forces
`kappa` product.  The physical gate asks for decay on one very special
dictionary and is formally weaker.

---

## 2. Why the canonical witness misses the physical root orbit

Let `y in L2_0(mu)` be fixed and let `|k_n|->infinity`.  Because `U^[k_n]y`
is centered, `P_0` may be removed from the second slot.  Equations
(1.2)--(1.3) give

```text
<U^[k_n]y,K_dmathcal R^[k_n]h>
 =int conjugate(U^[k_n]y)dU^[k_n]v dmu
 =int d U^[k_n](conjugate(y)v)dmu.                 (2.1)
```

The product `conjugate(y)v` lies in `L1`.  Approximate it in `L1` by bounded
functions, apply twofold mixing to each approximation, and use
`int d dmu=0`.  This proves (0.4).

The unrestricted root (0.3) instead has the moving modulated form

```text
P_0[d U^[k_n]v]/||P_0[dU^[k_n]v]||_2.             (2.2)
```

It is not one orbit of a fixed color unless an additional multiplicative
module identity is available.  The exact Bernoulli-Walsh check in the
companion verifier makes the distinction literal: the modulated outputs
remain orthogonal with norm `sqrt(2)`, while every co-moving fixed Walsh
orbit pairs to zero eventually.

Thus the following is a genuinely additional statement, not a restatement
of `V!=0`:

### `G_reverse-incidence-norming`

For every nonproduct literal graph cluster with product proper marginals,
there exist one legal singleton/root-cycle incidence, fixed bounded centered
occurrence colors, one nonzero side coboundary
`d=U^Lf-U^Rf`, and a separated active row such that the corresponding
coefficient (0.5) has nonzero limsup.

This gate is exactly the requested same-cluster reverse implication.  It is
open.  The old repeated-support parity tensor verifies only the larger
unrestricted special-coboundary syntax, not this conclusion.  The canonical
general noncompactness witness verifies the premise but fails the physical
root syntax by (2.1).

### Lemma 2.1 (typed parity annihilation)

For the coordinatewise `r`-fold parity joining of a fair Bernoulli shift,

```text
V_par(tensor_(a=1)^(r-1)chi_(A_a))
 =chi_A,       if A_1=...=A_(r-1)=A,
 =0,           otherwise.                         (2.3)
```

At each Bernoulli time this is the Fourier rule for the uniform remote sign
law conditioned on its product: only the empty character and the full
remote character survive.

Now take a physical surjective loopless incidence and bounded centered
finite-cylinder occurrence colors.  Once the active `Q`-windows are
disjoint, every Walsh monomial in one remote `P`-edge product has a nonempty
piece in each of its two endpoint windows.  If all `r-1` remote supports in
(2.3) were equal, every remote edge would have the same unordered endpoint
pair.  Together with the one distinguished `P`-edge, the whole occurrence
map would then use at most four `Q` labels, contradicting surjectivity onto
`r>=5` labels.  Hence

```text
V_par h_n=0                                        (2.4)
```

eventually for finite-cylinder colors.  For arbitrary bounded centered
colors, use centered bounded cylinder conditional expectations.  Product
and tensor telescoping give a uniform `L2` approximation to `h_n`, while
`V_par` is an `L2` contraction; therefore `||V_par h_n||_2->0`.

This is a strict typing correction to the R-768 parity warning.  Parity
blocks a proof based only on arbitrary weak-null tensors, but it is not a
stress against the exact transverse/singleton incidence dictionary.

---

## 3. What literal finite graph origin gives

Normalize the root graph time to zero and write

```text
lambda_m=(Id,T^[s_1(m)],...,T^[s_(r-1)(m)])_*mu.  (3.1)
```

For a bounded remote tensor `H=tensor_(a>0)h_a`, its conditional pullback is

```text
V_m^alg H(x)=product_(a>0)U^[s_a(m)]h_a(x).        (3.2)
```

On the bounded remote cylinder algebra,

```text
V_m^alg(HG)=V_m^alg(H)V_m^alg(G),
V_m^alg(conjugate(H))=conjugate(V_m^alg(H)).       (3.3)
```

This is a unital star-homomorphism and an `L2` isometry when its domain is
given the actual remote marginal of `lambda_m`.  That domain changes with
`m`.  It is not an isometry on the fixed limiting product space
`L2(mu^[r-1])`.

For each fixed bounded tensor test, graph convergence gives the WOT matrix
coefficient limit

```text
int phi V_(m_j)^alg H dmu
 ->int phi V_kappa H dmu.                         (3.4)
```

It does not give strong convergence of `V_m^alg H`, uniformity over a
moving family `H_n`, or convergence of products of two weak limits.  The
elementary one-T stress

```text
U^n chi_{0}->0 weakly,       (U^n chi_{0})^2=1    (3.5)
```

already shows that multiplication is not WOT-continuous.

For one fixed physical tail, the finite-row coboundary is

```text
D_(m,n)=B_(m,n)(L)-B_(m,n)(R),
B_(m,n)(t)=int U^[t]f z_(m,n)dmu,                 (3.6)
```

where `z_(m,n)` is the pullback product of all remaining occurrence colors.
Mixing controls (3.6) when `z_(m,n)` is fixed while `t` escapes.  In the
actual hierarchy `z_(m,n)` is selected from the same outer history and can
track `U^t f`.  Pointwise graph convergence lets one choose `m` after one
such moving test; it gives no uniform tail in `m` for the whole orbit.

This explains both directions of the provenance statement.  If a cluster
coefficient is already nonzero, the two-branch tracking lemma realizes it
on a diagonal of literal finite graph moments.  Starting only from a fixed
witness `Vh!=0`, however, (3.2)--(3.4) do not manufacture the split-quadratic
moving tensors (0.5).

There is one further exact origin invariant.  Before either row limit, every
literal occurrence has a common-source sum-grid time

```text
t_x(m,n)=p_(A(x))(m)+q_(theta(x))(n)+c_x.          (3.7)
```

Since all powers of one `T` commute, the correctly transposed finite table
obeys

```text
F_(A,theta,c,f)^(p,q)(m,n)
 =F_(theta,A,c^T,f^T)^(q,p)(n,m).                 (3.8)
```

The transposition includes the inherited payload, conjugation, and mark
permutation.  An abstract parity conditional-operator packet has no one
common two-axis table (3.7).  But (3.8) only swaps the two finite axes; it
does not commute their iterated limits or control a diagonal chosen after a
moving test.  The symmetric table `delta_(mn)` already has zero iterated
limits and unit diagonal.  Thus the sum-grid invariant is genuine and still
insufficient by itself.

The conjugacy orbit also has a sharp infinite-dimensional boundary.  For a
fixed nonzero centered `f`,

```text
K_(U^t f)=U^tK_fmathcal R^[-t],
||K_(U^t f)||=||K_f||,                             (3.9)
```

while `K_(U^t f)->0` in WOT as `|t|->infinity`: every fixed matrix
coefficient is an ordinary mixing correlation with `U^t f`.  If this
operator orbit were norm precompact, WOT convergence would force its norm
to tend to zero.  Equation (3.9) would give `K_f=0`, and R-766B's
compactness-collapse theorem would then make `kappa` product.  Thus for a
nonproduct cluster the branch conjugacy orbit is intrinsically norm
nonprecompact and cannot lie in one fixed finite-dimensional operator
space.  Exact equivariance alone does not distinguish graph origin from the
abstract parity channel; it identifies why a finite-rank branch conclusion
would be genuinely new.

---

## 4. No common-tail or low-rank packet from multiplicativity

There is a sharp conditional positive statement.  Put

```text
x_n=U^[k_n]y,
tilde h_n=mathcal R^[-k_n]h_n.                    (4.0)
```

If `{tilde h_n}` is norm precompact in the remote top space, then

```text
<x_n,K_dh_n>
 =int d U^[k_n](conjugate(y)V tilde h_n)dmu ->0.  (4.0a)
```

Indeed `V{tilde h_n}` is norm precompact in `L2`, multiplication by fixed
`y` maps it to a norm-precompact subset of `L1`, and a finite-net mixing
argument is uniform on that compact set.  In particular any bounded common
payload or fixed finite-dimensional desynchronized packet suffices.

The physical incidence syntax does not supply this premise.  Its relative
shapes continue to escape after removal of the root shift.  In the old
repeated-support parity tensor, for example,
`mathcal R^[-q_n]h_n` has remote Walsh support `{L-q_n,0}` and is not norm
precompact.  The typed parity lemma above instead kills the actual incidence
payload for a different reason.

For a branch `j` of the R-768C outer packet, a typical remote tensor has

```text
h_(j,n)=tensor_(a!=a_*)
 product_(epsilon=0)^1
 U^[q_(theta(a,epsilon))(n)+c_(a,epsilon)(j)]
 f_(a,epsilon),                                    (4.1)
```

up to centering and fixed transported marks.  Substitution into (3.2)
gives

```text
V_m^alg h_(j,n)
 =product_(a!=a_*,epsilon)
  U^[s_a(m)+q_(theta(a,epsilon))(n)+c_(a,epsilon)(j)]
  f_(a,epsilon).                                   (4.2)
```

The branch offsets `c_(a,epsilon)(j)` occur on selected occurrences, not as
one common global translate.  Multiplicativity therefore expands the
branch adaptation explicitly; it does not remove it.  Nothing in
(3.2)--(3.3) bounds the dimension of the span of (4.2) as `j` varies.

Nor can one pass a finite-row Gram estimate through (3.4).  A Gram entry of
the cluster tails contains

```text
int |x_n|^2
 (V_kappa h_(i,n))conjugate(V_kappa h_(j,n))dmu.   (4.3)
```

Finite-row multiplicativity computes instead products
`V_m^alg h_i conjugate(V_m^alg h_j)=V_m^alg(h_i conjugate(h_j))` before the
WOT limit.  Weak limits do not commute with that product.  Realizing the
product of the two conditional limits requires the conditional two-star
or relative-square construction of R-425, which increases the occurrence
budget and still retains branch-dependent inputs.

Accordingly finite-row origin does not supply the common tails required by
R-768C's Blum--Hanson lemma, nor a uniform finite-rank substitute.  The
missing statement remains an origin-sensitive outer-history packet bound.

There is also a selection quantifier to retain explicitly.  A bound

```text
sum_(j<=M)|D_j(n)|^2<=C                            (4.4)
```

gives a small branch for each `n`, but not a fixed branch with small
`limsup`; rotating spikes have (4.4) and every fixed branch has limsup one.
One may first extract a common inner subsequence on which all finitely many
branch scalars converge and only then select `j`.  For use in the nested
hierarchy this simultaneous extraction must be licensed without changing
the retained response or the already frozen outer history.  Neither
finite-row multiplicativity nor ordinary pointwise graph convergence
supplies that chronology compatibility.  It is part of the conditional
outer-packet premise, not a consequence of (4.4).

---

## 5. Scope and exact remaining question

At the level of one fixed `kappa`, the logical implications now read

```text
failure of a permitted synchronized-root coefficient
 -> K_d noncompact -> kappa nonproduct;                         PROVED

kappa nonproduct
 -> K_d noncompact -> unrestricted moving diagonal;            PROVED

unrestricted moving diagonal
 -> fixed-color orbit/split-quadratic incidence diagonal;       NO ARROW

finite graph origin
 -> post-test tracking of either branch;                        PROVED

finite graph origin
 -> reverse incidence norming or common branch packet;          OPEN.
```

Thus proving `G_reverse-incidence-norming` would show that the local
synchronized-root gate detects every nonproduct literal cluster and is
equivalent, at that scope, to the original order-`r` defect.  Refuting it
would require a nonproduct literal graph cluster invisible to every
permitted incidence dictionary, which would itself be at least as hard as
constructing a multiple-mixing counterexample.  Neither direction is
presently available.

The strict new information is (0.4): the canonical noncompactness witness
cannot be the missing reverse reduction.  Any successful converse must
derive a parity-like fixed-leaf module alignment or an origin-licensed
common-tail/low-rank packet from the one-T graph rows.
