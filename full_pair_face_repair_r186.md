# R-186: simultaneous full pair-face repair at the second soft level

## 0. Result

R-184 computes that the simplest R-181 next-level density satisfies both
full face-channel identities but misses R-179's interlevel cross-face
identity.  The first parity defect can be repaired by a direction
orthogonal to every single face.

The repair is not limited to that scalar.  For all sufficiently small
nonzero `rho`, a finite-dimensional Hoeffding argument simultaneously
repairs the **entire joint law of every pair of complete outer faces**.
The resulting positive law `eta_3` has:

* product law on every proper family of innermost slabs;
* the R-181 law `eta_2` on every complete outer face;
* both full R-151 channel identities on every outer face;
* product law on every pair of complete outer faces.

Thus all cross operators at levels one and two vanish, and R-179's first
interlevel identity holds exactly.  This still does not give the actual
one-orbit graph recursion or an all-depth tower at one fixed `rho`.

---

## 1. Single- and pair-face Hoeffding spaces

Let `M_rho=eta_2` be the modified R-181 law on three complete outer faces
`A_0,A_1,A_2`.  Each face has law `eta_1=P_rho`, and every pair of faces
is independent.  Put

```text
H=L^2_0(M_rho),
V_a=L^2_0(A_a)=J_aL^2_0(eta_1).                       (1.1)
```

Pairwise independence makes `V_0,V_1,V_2` mutually orthogonal.  Define

```text
K=H minus (V_0 direct_sum V_1 direct_sum V_2).        (1.2)
```

Equivalently,

```text
g in K  iff  E[g|A_a]=0 for a=0,1,2.                 (1.3)
```

For a pair `a<b`, let

```text
W_(ab)=L^2(A_a join A_b)
       minus (constants direct_sum V_a direct_sum V_b).  (1.4)
```

Since `A_a,A_b` are independent, `W_(ab)` is the usual pure pair
Hoeffding space.  Conditional expectation gives a linear map

```text
Q_(ab):K->W_(ab),       Q_(ab)g=E[g|A_a join A_b].    (1.5)
```

### Lemma 1.1 (simultaneous pair projection is onto)

For all sufficiently small `|rho|`,

```text
Q=(Q_(01),Q_(02),Q_(12)):
K -> W_(01) direct_sum W_(02) direct_sum W_(12)      (1.6)
```

is surjective.  Moreover it has a right inverse whose norm remains
bounded as `rho->0`.

#### Proof

All spaces are finite-dimensional because the underlying alphabet is
finite, and the strictly positive measures depend continuously on `rho`.
At `rho=0`, `M_0` is the product of its three complete faces.  Its exact
Hoeffding decomposition is

```text
K_0=W_(01) direct_sum W_(02) direct_sum W_(12)
    direct_sum W_(012),                               (1.7)
```

where `W_(012)` is the pure three-face space.  At that point `Q` is the
identity on the first three summands and zero on the last, hence is onto.
Choose fixed raw-coordinate bases and transport the subspaces by their
continuous Gram projections.  A nonzero maximal minor of `Q_0` remains
nonzero for all sufficiently small `rho`.  This proves surjectivity and,
by finite-dimensional continuity, a locally bounded right inverse.  QED.

We need the three-role tensor version.

### Lemma 1.2 (simultaneous top-tensor projection)

For all sufficiently small `|rho|`, the map

```text
mathcal Q:K^(tensor3)
 -> direct_sum_(a<b) W_(ab)^(tensor3),
mathcal Q(G)=(Q_(ab)^(tensor3)G)_(a<b)                (1.8)
```

is surjective, with a locally bounded right inverse.

#### Proof

At `rho=0`, an input from `W_(ab)^(tensor3)` maps identically to the
`(a,b)` component and to zero in the other two components.  Hence
`mathcal Q_0` is onto.  The same nonzero-minor argument proves the result
near zero.  Notice that surjectivity of (1.8), rather than merely tensoring
one arbitrary right inverse for (1.6), is what permits all three pair
constraints to be solved simultaneously.  QED.

---

## 2. The uncorrected next-level law and its pair defects

Let

```text
1+k=d eta_2/d eta_1^3,       k in H_1^(tensor3),      (2.1)
```

where `H_1=L^2_0(eta_1)`.  On three innermost slabs
`z_0,z_1,z_2`, independently distributed according to `M_rho`, set

```text
k_a=k(J_az_0,J_az_1,J_az_2),
D_0=1+k_0+k_1+k_2.                                   (2.2)
```

This is the positive R-181 density for small `rho`.

Fix `a<b` and let `c` be the third face.  Under the reference
`M_rho^3`, the complete face arrays `a,b` have independent reference law
`eta_1^3 tensor eta_1^3`.  Their marginal density induced by `D_0` is

```text
1+k_a+k_b+L_(ab),
L_(ab)=E[k_c | complete face arrays a,b].             (2.3)
```

The desired product `eta_2 tensor eta_2` has density

```text
(1+k_a)(1+k_b)=1+k_a+k_b+k_ak_b.                     (2.4)
```

Define the exact defect

```text
d_(ab)=k_ak_b-L_(ab).                                 (2.5)
```

### Lemma 2.1

```text
d_(ab) in W_(ab)^(tensor3).                           (2.6)
```

#### Proof

Expand `k_a,k_b,k_c` into elementary top tensors across the three
innermost roles.  In one role, a product of a centered `A_a` function and
a centered `A_b` function belongs to `W_(ab)`, because those faces are
independent.  Hence `k_ak_b` belongs to `W_(ab)^(tensor3)`.

For a centered function of face `c`, its conditional expectation to
`A_a join A_b` has zero projection to either single face: face `c` is
independent of each of `a,b`.  It therefore belongs to `W_(ab)`.  Applying
this in each innermost role proves the same assertion for `L_(ab)`.  QED.

---

## 3. Simultaneous correction

By Lemma 1.2 choose `G in K^(tensor3)` such that

```text
Q_(ab)^(tensor3)G=d_(ab)       for all a<b.           (3.1)
```

Define

```text
D=1+k_0+k_1+k_2+G,
d eta_3=D d(M_rho^3).                                 (3.2)
```

### Theorem 3.1

For every sufficiently small nonzero `rho`, `eta_3` is a full-support
probability law satisfying all four properties listed in Section 0.

#### Proof

Because `G in K^(tensor3)`, every one of its innermost-role factors is
centered.  Hence `G` has zero every proper innermost-slab marginal.  It
also has zero projection to any complete single outer face, by (1.3) in
each role.  Thus it changes neither the proper slab laws nor the
individual outer-face laws furnished by `D_0`.

The same orthogonality proves that `G` changes neither face-channel
identity.  Contracting a target factor against `J_af` gives zero because
`K perpendicular V_a`; contracting the prescribed remote face tensor
gives zero for the same reason.  Therefore the two identities

```text
C_2J_a=J_a^(tensor2)C_1,
C_2^*J_a^(tensor2)=J_aC_1^*                           (3.3)
```

remain exact on all of `H_1`.

For the pair `(a,b)`, projecting `G` to the two complete face arrays adds
`Q_(ab)^(tensor3)G=d_(ab)`.  Equations (2.3)--(2.5) then give exactly the
product density (2.4).  This holds simultaneously for all three pairs by
(3.1).

It remains only positivity.  As `rho->0`, the kernels `k_a` tend uniformly
to zero.  The defects (2.5) also tend to zero.  The right inverse in Lemma
1.2 is locally bounded, so `G->0` in `L^2`, hence uniformly on the fixed
finite state space.  Therefore `D->1` uniformly and is strictly positive
for all sufficiently small `|rho|`.  Normalization was already proved by
the zero proper marginals.  QED.

---

## 4. Exact frontier

Every complete outer-face pair is product under the corrected `eta_3`.
Thus

```text
R_(ab)^[1]=0,
R_(ab)^[2]=0                                           (4.1)
```

on the full centered spaces, and in particular

```text
R_(ab)^[2]J_c=J_cR_(ab)^[1]                           (4.2)
```

holds for every nested face `c`.  The R-184 coefficient `-rho^2` has been
repaired as one entry of the full operator correction, not by a special
scalar cancellation.

This is still a finite probability completion.  It does not assert that
`eta_3` is a weak limit of graph joinings of `eta_2` under one marked row
of powers, nor that the correction can be iterated at one fixed nonzero
`rho` through unbounded depth.  What it proves is that positivity, all
proper slab laws, two full levels of channel identities, and the first
interlevel cross-face identity have no finite soft contradiction near the
product law.
