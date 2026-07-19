# Independent frozen hostile audit of R-748

## 0. Verdict

**ACCEPT.**  The frozen R-748 package correctly identifies the canonical
invariant noncompact orbit-factor conditional expectation, isolates its exact
nonlinear word-label leakage, and proves two sharp implication stresses showing
that the available static data do not force that leakage to dilute.  It does
not manufacture graph provenance from invariance.

The binding ledger is

```text
orbit-factor invariant/proper-face anchor mixer;             PROVED
conditional k_d-orbit symmetry bound;                        PROVED
full-proper torus implication stress;                         PROVED STRESS
coherent nested pairwise implication stress;                  PROVED STRESS

orbit-label dilution from licensed one-T origin;              G_label OPEN
orbit-factor coefficient -> interleaved graph row;            G_graph+chron OPEN
physical edge -> normalized pair-flat/CI entrance;            G_split OPEN.
```

The two stresses have deliberately different scopes.  The hyperplane family
has every proper track marginal product but varies with `N`.  The digit family
is coherent on one system but has only pairwise word independence.  Neither is
an off-diagonal graph hierarchy.  R-748 proves neither a full
multiple-mixing theorem nor a Rokhlin counterexample.

---

## 1. Frozen inputs

The audited package is frozen at

```text
dd5bf075871597a3dcfc88d2d1a3b30c7be914d0d45377de14e6a7c76e1e8391
  orbit_factor_diagonal_dilution_r748.md

9a8d28bf1e78f83efd4e206ecd6e3ab77cac4e17bc3f15a77c0519a1b41e07fc
  verify_r748_orbit_factor_diagonal_dilution.py

a40adb8aae8c523b8137924ed56114bbd4e3c68579a49f5b6944abbf67799312
  orbit_factor_diagonal_dilution_r748.sha256
```

The manifest and primary checker pass.  The independent audit checker pins
all three digests, verifies the manifest, reruns the primary checker, and then
checks separate exact ledgers for the conditional-expectation diagonal, the
spectral trace, orbit symmetries, proper-face laws, the two torus stresses,
fixed offsets, convex powers, and the final OPEN-gate typing.

---

## 2. Orbit conditional expectation and probability provenance

Keep the physically licensed orientation and persistent words

```text
K_d=C_d^*: H_remote -> H_anchor,
X_w=K_dF_w=J_wq,
v_d=N_d^(-1/2)sum_w X_w.                            (2.1)
```

The word copies are orthogonal and reducing, while
`U_dJ_w=J_wU_0`.  Hence `||v_d||_2=||q||_2` and the centered mixing payload
has Rajchman correlation

```text
<U_d^n v_d,v_d>=<U_0^nq,q> -> 0.                   (2.2)
```

For

```text
G_(d,orb)=sigma(U_d^n v_d:n in Z),
R_d=E(.|G_(d,orb)),                                 (2.3)
```

the factor is invariant.  Thus `R_d` is a positive unital orthogonal
projection, commutes with `U_d`, and

```text
R_dv_d=v_d,
<b_d,K_d^*R_dK_db_d>=||q||_2^2.                    (2.4)
```

This also preserves every old scalar response marker when it is paired with
`v_d`; no claim that all vectors are preserved is needed.

Disintegrating the marked joining over the orbit factor gives

```text
rho_(d,orb)=int bar(kappa)_s tensor bar(kappa)_s dtheta(s),
arm(rho_(d,orb))=K_d^*R_dK_d.                       (2.5)
```

Covariance of the disintegration makes this law invariant.  Conditional
privacy says that an incomplete complete-arm kernel has a fixed product
marginal independent of the anchor, and therefore independent of `s`.
Deleting any one arm-role removes the shared label; consequently every proper
arm-role marginal is product.  Equation (2.4), for nonzero `q`, gives a
nonzero full-arm correlation and makes the law nonproduct.

The cyclic span of the nonzero Rajchman vector `v_d` is infinite dimensional
and lies in `L2(G_(d,orb))`.  An orthogonal projection is compact only when its
range is finite dimensional, so `R_d is noncompact`.  The separate assertion
that `K_d^*R_dK_d is noncompact` does not follow merely by compressing a
noncompact operator; it follows from the frozen R-747 compact/Rajchman
obstruction, since this invariant positive compression retains the nonzero
quadratic form in (2.4).  These facts prove invariant probability provenance,
not one-`T` off-diagonal graph provenance.

---

## 3. Exact leakage and spectral trace

Let `H(q)` be the base cyclic space and define

```text
I_dh=N_d^(-1/2)sum_w J_wh.                           (3.1)
```

Orthogonality makes `I_d` an isometry onto `H(v_d)`.  Pairing with every
`I_dh` gives, for the projection `P_(d,cyc)` onto this linear cyclic space,

```text
P_(d,cyc)X_w=v_d/sqrt(N_d),
||P_(d,cyc)X_w||_2^2=||q||_2^2/N_d.                 (3.2)
```

Because `H(v_d)` is contained in the orbit factor, `P_(d,cyc)<=R_d` and
`R_d-P_(d,cyc)` is again an orthogonal projection.  Pythagoras therefore
gives the exact, non-asymptotic identity

```text
D_d:=N_d^(-1)sum_w ||R_dX_w||_2^2
   =||q||_2^2/N_d+L_d^(nl),                         (3.3)

L_d^(nl):=N_d^(-1)sum_w
          ||(R_d-P_(d,cyc))X_w||_2^2.               (3.4)
```

The response term is `||q||_2^2`, so the deleted-word functional is

```text
Phi(K_d^*R_dK_d)=||q||_2^2-D_d.                     (3.5)
```

Thus the desired analytic entrance is equivalent to
`L_d^(nl)=o(1)`; the fact that `v_d` is one scalar generator controls only
the linear cyclic subspace and does not prove this nonlinear statement.

On the persistent cyclic direct sum, the common scalar spectral
representation is

```text
direct_sum_w H(J_wq)=L2(sigma_q;C^N),
U_d=M_z tensor I_(C^N).                             (3.6)
```

The compression of the commuting positive contraction `R_d` is a measurable
positive-contraction field `A_d(zeta)`.  With the normalized flat vector
`e_N=N^(-1/2)(1,...,1)`, its exact constraints are

```text
A_d(zeta)e_N=e_N,
D_d=N_d^(-1)int tr A_d(zeta) d sigma_q(zeta).        (3.7)
```

The rank-one field `e_Ne_N^*` spends trace one and gives the linear
`1/N_d` term; `A_d=I_N` spends trace `N_d` and gives maximal label leakage.
Therefore (3.7) is an effective spectral-multiplicity problem, not a scalar
cyclicity consequence.

---

## 4. The conditional symmetry theorem

Assume an actual measure-preserving group `Gamma_d` commutes with `U_d`,
permutes the functions `X_w`, and has `k_d` word orbits.  A group element
fixes `v_d`, hence every `U_d^nv_d`, and consequently fixes the orbit factor
pointwise.  Conditional expectation is equivariant, so `R_dX_w` is a common
function `h_O` on each word orbit `O`.  Contractivity and word orthogonality
give

```text
|O|^2||h_O||_2^2
 <=||sum_(w in O)X_w||_2^2
 =|O|||q||_2^2.                                     (4.1)
```

After summation,

```text
D_d<=||q||_2^2 k_d/N_d.                             (4.2)
```

For one transitive orbit, summing the equal conditional expectations forces
`R_dX_w=v_d/sqrt(N_d)`, so equality holds at the desired
`||q||_2^2/N_d` scale.  This theorem is conditional on genuine automorphisms
of the completed marked law.  The registered axis covariance and orthogonal
equivariant copies do not supply them; no physical conclusion is inferred
from the formal count `binom(d+r-1,r-1)=o(r^d)`.

---

## 5. Full-proper hyperplane stress

Choose one bounded perfect `Q`-linearly independent set meeting both signs,
a nonatomic barycenter-zero probability on it, and a mod-zero Borel
probability isomorphism from the circle.  The resulting payload q is Borel,
not continuous; it is bounded, centered, and independent of `N`.  An equality of
finite sums of values of `q` is an integer linear relation in its essential
range, so it determines the unordered multiset.  On the conull distinct-value
set, Lusin--Souslin supplies a measurable inverse.

For `N>=3`, set

```text
a^(N)=(1,2,4,...,2^(N-1)),
H_N={x in T^N:sum_i a_i x_i=0 mod 1}.                (5.1)
```

The vector is primitive, hence `H_N` is a connected `(N-1)`-torus.  Every
proper coordinate projection is onto: one omitted circle coordinate solves
the remaining character equation because multiplication by its nonzero
integer coefficient is onto.  The pushforward of Haar is therefore product
Haar on every proper coordinate set.

The scalar sum `S_N=sum_iq(x_i)` first recovers the unordered multiset.  For
a fixed nonidentity permutation, an alternative ordering in `H_N` would make
both coefficient characters `a` and `pi a` vanish.  The annihilator of
`H_N` is `Z a`, while distinct positive entries imply `pi a` is not in
`Z a`.  The second restricted character is nontrivial, and its kernel has
Haar measure zero on the connected torus.  Coordinate collisions are also
nontrivial character kernels.  A finite union over permutations is null, and
finite Borel selection gives an almost-everywhere labeled decoder.
This zero-measure step uses the connected torus.  In a finite-group analogue,
a second independent character kernel has positive relative mass; finite
models audit only the projection and lattice algebra, not the torus null-set
conclusion.

Taking iid `H_N` symbols over time yields identical circle Bernoulli tracks,
product law on every proper set of track processes, and exact Haar temporal
spectrum for every centered track payload.  Each orbit coordinate of the
flat sum recovers its whole labeled time symbol, whence

```text
sigma(U^nv_N:n in Z)=the full joint sigma-algebra,
R_N=I,
D_N=||q||_2^2.                                      (5.2)
```

Every scalar moment of degree `m<N` sees at most `m` coordinates and hence
agrees exactly with the iid normalized-sum moment.  This does not weaken the
maximal conditional leak.  Scope is essential: the family is not coherent
in `N`, since the first `N` coordinates of the `N+1` law are product, and it
is not an off-diagonal cluster of the Bernoulli marginal shift.  It is an
implication stress, not a Rokhlin counterexample.

---

## 6. Coherent nested pairwise stress

On one iid torus-pair Bernoulli shift, let

```text
D={0,1,3},
S_d={sum_(k=0)^(d-1)delta_k10^k:delta_k in D},
X_s(n)=q(A_n+sB_n),                                  (6.1)
```

so `|S_d|=3^d`.  For distinct `s,t`, the torus map
`(A,B)->(A+sB,A+tB)` has nonzero determinant `t-s`, is onto, and pushes
Haar to product Haar.  Thus the word tracks are pairwise independent and
their centered cyclic Hilbert copies are orthogonal and equivariant.

The exact nesting is

```text
S_(d+1)=disjoint union_(c in D)(c10^d+S_d).          (6.2)
```

The shear `(A,B)->(A+c10^dB,B)` has determinant one, so every top-digit
block has precisely the previous-depth law.

The flat payload sum also decodes the latent pair almost surely.  Multiset
recovery produces a permutation `pi` of `S_d` and equations

```text
A+sB=A'+pi(s)B' mod 1.                              (6.3)
```

The equations at `s=0,1` give

```text
B=(pi(1)-pi(0))B',
[s(pi(1)-pi(0))-(pi(s)-pi(0))]B'=0 mod 1.           (6.4)
```

If any bracket is nonzero, both `B'` and `B` lie in finite torsion sets, a
Haar-null exception.  Otherwise `pi` is an affine stabilizer of `S_d`.
Diameter forces slope `+1` or `-1`; the increasing map is the identity, and
reflection fails because `max(S_d)-1` has forbidden final digit `2`.  Finite
Borel selection now recovers `(A,B)` almost everywhere.  Hence the orbit
factor is full and `D_d=||q||_2^2` at every depth.

This stress is coherent across depth on one system with one payload.  Its
licensed conclusion is pairwise word independence, not all proper word
marginals.  Its shear blocks are not ordered same-row limits of separated
powers of the marginal Bernoulli shift, so it too is not an off-diagonal
graph hierarchy.

---

## 7. Audited post-completion no-go routes

Finite factors increasing to the orbit factor give strong martingale
approximants

```text
M_(d,l)=K_d^*E(.|G_(d,l))K_d.                       (7.1)
```

They are finite rank, but that analytic fact is not graph provenance.  If an
approximant were also an invariant graph-cluster arm operator retaining the
Rajchman response, the R-747 compact obstruction would kill that response.
The R-085 realization uses an atom-matching density on a changing
noninvariant source, with no uniform refinement control.  Removing the
weight removes the conditional match.

Every lawful fixed hidden-anchor offset remains exactly word-diagonal:

```text
<X_u,U_d^kX_v>=1_(u=v)<q,U_0^kq>,
Phi(K_d^*U_d^kK_d)=0.                               (7.2)
```

For unbounded integer offsets the Rajchman response tends to zero; every
bounded integer subsequence has a constant subsequence and still satisfies
(7.2).

For convex powers put `c(k)=Re<v_d,U_d^kv_d>`.  Mixing and strict
Cauchy--Schwarz give a positive gap for each nonzero `k`, and Rajchman decay
makes the tail gaps tend to `||q||_2^2`.  Therefore

```text
delta:=inf_(k!=0)(||q||_2^2-c(k))>0.                 (7.3)
```

If `A_n=sum_k a_(n,k)U_d^k`, with nonnegative coefficients summing to one,
then

```text
||q||_2^2-Re<v_d,A_nv_d>
 >=delta(1-a_(n,0)),
||A_n-I||<=2(1-a_(n,0)).                            (7.4)
```

Retaining the full response forces `a_(n,0)->1`, norm collapse to `I`, and
hence collapse of the compressed operator to the bare zero-`Phi` square.
Signed combinations are outside the positive Markov graph class.  These
arguments close the audited post-completion finite-factor, fixed-offset and
convex-power proposals; they do not claim to classify every conceivable
noncompact grouped higher-order mechanism.

---

## 8. Minimal interleaved target and OPEN gates

A full realization of the factor-relative law is stronger than necessary.
The exact sufficient row statement is: at infinitely many completed depths,
construct one unweighted pairwise-separated one-`T` interleaved row, on the
original invariant source and one fixed bounded finite payload catalogue,
whose two-arm operator `L_d` satisfies

```text
Re<b_d,L_db_d> >= c_0>0,
N_d^(-1)sum_w Re<F_w,L_dF_w> <= o(1),                (8.1)
```

and whose every proper arm-role marginal is product.  Subtracting the second
line from the first yields a positive deleted-word functional.  The stronger
orbit-factor approximation may replace `c_0` by `||q||_2^2-o(1)`, but that
strength is not required by the minimal lemma.

The histories must be interleaved level by level before completion.  No
post-completion conditional expectation, scalar cyclicity, shallow moment,
finite matching refinement, fixed offset, or convex power supplies this
one-`T` row.  Establishing (8.1) combines `G_label` with the earliest part of
`G_graph+chron`; the downstream normalized pair-flat/conditional-independence
gate `G_split` remains OPEN even afterward.

Accordingly the final registry is

```text
G_label OPEN
G_graph+chron OPEN
G_split OPEN

R-748 -> full multiple-mixing theorem;               NOT PROVED
R-748 -> Rokhlin counterexample;                      NOT PROVED.
```

The frozen primary files remain untouched.
