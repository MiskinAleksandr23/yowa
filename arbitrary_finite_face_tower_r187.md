# R-187: arbitrary finite soft towers with orthogonal complete faces

## 0. The finite-depth theorem

The R-186 pair-face correction iterates.  For every prescribed finite
depth `D`, there is an `epsilon_D>0` such that every
`0<|rho|<epsilon_D` admits a projective family

```text
eta_d on {+-1}^([3]^d),       1<=d<=D,                (0.1)
```

with all of the following exact properties at every available level:

1. `eta_1=P_rho`;
2. every proper family of the three innermost slabs of `eta_d` is the
   corresponding product of copies of `eta_(d-1)`;
3. every complete newest outer face has law `eta_(d-1)`;
4. every pair of complete newest outer faces is independent;
5. both full cochannel and adjoint face identities hold;
6. all cross-face operators vanish, so every R-179 interlevel identity
   holds exactly;
7. the choices may be made invariant under independent permutations of
   the three labels on every coordinate axis, namely under `S_3^d` on
   `[3]^d`.

In particular every coordinate-axis line has the same nonproduct
`P_rho` law.  Thus no contradiction can use only a bounded number of
levels from this package.  The number `epsilon_D` is not uniform in `D`,
and no one fixed nonzero `rho` all-depth tower is asserted.

---

## 1. Induction package

Put `Omega_d={+-1}^([3]^d)`.  Suppose `eta_d` is a full-support law and,
when decomposed into its three oldest innermost slabs, every proper slab
family is product with common marginal `eta_(d-1)`.  Relative to that
product write

```text
{d eta_d over d eta_(d-1)^3}=1+k_d,
k_d in H_(d-1)^(tensor3),
H_j=L^2_0(eta_j).                                     (1.1)
```

Assume also that the three complete newest outer-face algebras
`A_(d,a)`, `a=0,1,2`, are pairwise independent and have common law
`eta_(d-1)`.  Let

```text
J_(d,a):H_(d-1)->H_d                                  (1.2)
```

be their centered pullbacks.  Pairwise independence says

```text
J_(d,a)^*J_(d,b)=0                 (a!=b).             (1.3)
```

This is the induction hypothesis.  It holds at `d=1`, because the three
single signs under `P_rho` are pairwise independent.

---

## 2. The uncorrected next level

Take three innermost slabs `z_0,z_1,z_2`, independently distributed
according to `eta_d`.  For each newest outer face put

```text
k_(d,a)(z_0,z_1,z_2)
 =k_d(J_(d,a)z_0,J_(d,a)z_1,J_(d,a)z_2).             (2.1)
```

Initially define the density

```text
D_(d+1)^0=1+sum_(a=0)^2 k_(d,a)                      (2.2)
```

relative to `eta_d^3`.

Every `k_(d,a)` is a pure top tensor across the three innermost roles.
Hence (2.2) has all proper innermost-slab marginals product.  Projecting
to outer face `a` retains `k_(d,a)` and kills the other two terms by
(1.3), so that face has law `eta_d`.  The same orthogonality gives, on
the whole `H_(d-1)`,

```text
C_dJ_(d,a)=J_(d,a)^(tensor2)C_(d-1),
C_d^*J_(d,a)^(tensor2)=J_(d,a)C_(d-1)^*.             (2.3)
```

This is the general version of the simple R-181 extension.

---

## 3. Simultaneous pair-face correction

Apply the R-186 construction with `M=eta_d`.  Namely, let

```text
V_a=J_(d,a)H_(d-1),
K_d=H_d minus (V_0 direct_sum V_1 direct_sum V_2),    (3.1)
```

and let `W_(ab)` be the pure Hoeffding space of the independent face pair
`A_(d,a) join A_(d,b)`.  Conditional expectation defines

```text
Q_(ab):K_d->W_(ab).                                   (3.2)
```

For the pair `(a,b)`, with remaining face `c`, the marginal density from
(2.2) differs from the desired `eta_d tensor eta_d` density by

```text
d_(ab)=k_(d,a)k_(d,b)
       -E[k_(d,c)|complete face arrays a,b]
       in W_(ab)^(tensor3).                           (3.3)
```

At `rho=0`, all laws constructed below are uniform product laws.  The
ordinary Hoeffding decomposition then makes

```text
G |->(Q_(01)^(tensor3)G,
      Q_(02)^(tensor3)G,
      Q_(12)^(tensor3)G)                              (3.4)
```

from `K_d^(tensor3)` onto
`direct_sum_(a<b)W_(ab)^(tensor3)`: each pure pair sector is mapped
identically to its own component and to zero in the other two.

All state spaces at a fixed depth are finite.  If the earlier densities
have been chosen continuously in `rho`, their Gram projections and the
map (3.4) are continuous.  Surjectivity is therefore retained in a
neighborhood of zero.  Choose `G_(d+1) in K_d^(tensor3)`, continuously
and tending to zero with `rho`, such that all three projections equal
the defects (3.3).  Set

```text
D_(d+1)=D_(d+1)^0+G_(d+1).                            (3.5)
```

Exactly as in R-186:

* membership in `K_d^(tensor3)` makes the correction invisible to every
  proper innermost-slab marginal;
* orthogonality to every `V_a` makes it invisible to each single outer
  face and to both contractions in (2.3);
* equation (3.4) makes all three complete outer-face pairs product.

Thus (3.5) has the full induction package whenever it is positive.

---

## 4. Positivity at any prescribed finite depth

At `rho=0`, start with the product law at every level and choose every
correction zero.  Suppose continuous positive densities have been
constructed through level `d`.  The kernels `k_d`, the defects (3.3), and
the chosen correction in (3.5) all tend uniformly to zero as `rho->0`.
The last assertion follows from the locally bounded finite-dimensional
right inverse of (3.4), followed by equivalence of all norms on the fixed
finite state space.  Hence

```text
D_(d+1)->1 uniformly as rho->0.                       (4.1)
```

After shrinking the current neighborhood of zero, `D_(d+1)` is strictly
positive.  Repeating this only finitely many times gives a positive
radius `epsilon_D` for every prescribed `D`.  Choosing a nonzero
`rho` inside that radius proves the theorem of Section 0.

Every complete outer-face pair is product, so all cross operators at that
level vanish.  Consequently

```text
R_(ab)^[d]J_(d,c)=0=J_(d,c)R_(ab)^[d-1]              (4.2)
```

for every available interlevel equation.  Projecting repeatedly to an
axis line gives `eta_1=P_rho`, so the top coefficient remains nonzero at
every one of the finitely many levels.

### 4.1 Equivariant choice of the corrections

The induction can be performed with the symmetry in item 7.  At level one,
`P_rho` is invariant under every permutation of its three coordinates.
Assume `eta_d` is invariant under the coordinatewise action of `S_3^d`.
The reference law `eta_d^3`, the uncorrected density (2.2), the single-face
spaces, the pure pair spaces, and the combined projection (3.4) are then
equivariant for `S_3^(d+1)`: permutations on the old axes act inside every
slab, and the permutation on the new axis permutes the three slabs and the
corresponding face/pair labels.  The defect triple in (3.3), regarded as
one vector in the direct sum in (3.4), is invariant under this combined
action.

Choose any continuous local solution `G_(d+1)` of (3.4) and average it over
the finite group `S_3^(d+1)`.  Equivariance and invariance of the defect
show that the averaged correction is still a simultaneous solution.  The
subspace `K_d^(tensor3)` is invariant, so all marginal and channel
orthogonality properties are retained.  Averaging is a contraction in the
uniform norm and preserves continuity at `rho=0`; hence the positivity
argument is unchanged.  The resulting `eta_(d+1)` is
`S_3^(d+1)`-invariant, completing the symmetric induction.

---

## 5. Exact limitation

The proof repeatedly shrinks the allowed interval of `rho`.  It gives no
positive lower bound for

```text
inf_D epsilon_D.                                      (5.1)
```

It therefore neither supplies an inverse-limit soft tower nor a
counterexample to multiple mixing.  It also does not realize any level as
an off-diagonal graph cluster of the preceding level under powers of one
fixed transformation.  Its precise force is adversarial: every bounded
collection of proper-slab, full face-channel, pair-face, and interlevel
cross-operator identities admits a positive nonzero soft model.
