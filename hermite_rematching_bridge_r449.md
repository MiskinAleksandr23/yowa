# R-449: nonlinear Hermite responses and the complete rematching frame

## 0. Question and outcome

The physical hierarchy supplies, for a nonzero top response `y=Cf`, a
common-word statistic

```text
B_Ny=N^(-1/2) sum_(u<N) y_u
```

and an independently rematched statistic `D_Ny`.  R-438 separates their
fourth laws, while R-442 shows that the linear projection from the
independent statistic back through the physical cochannel has coefficient
`N^((1-s)/2)`.  This note tests two possible ways of recovering the missing
opposite bridge:

1. replace the common statistic by nonlinear (in particular Hermite)
   functions of it;
2. average all word rematchings and use the resulting large multiplicity
   to cancel the coefficient `N^((1-s)/2)`.

The first operation does not change the incidence obstruction in the hard
parity stress: the conditional expectation of the independent chaos onto
the entire sigma-field of aligned parity variables is already the same
attenuated linear statistic.  The second operation does recover the
independent chaos exactly, but it requires `N^(s-1)` mutually orthogonal
rematched common channels.  The one physical cochannel contains exactly
one of them; R-442 annihilates all the other rematchings.  Thus the exact
new target is an origin-specific construction of the complete rematching
frame, not a nonlinear function of the existing common channel.

The parity calculation is an abstract probability stress.  It is not
asserted here that its recursive hierarchy is an off-diagonal limit of a
mixing `Z`-automorphism.  Accordingly it refutes only origin-free nonlinear
claims, not a future theorem exploiting additional one-`T` identities.

---

## 1. The hard-parity cell model

Fix integers `s>=2` and `N>=1`.  Let `G` be any finite abelian group of
cardinality `N`; the additive notation is used only to enumerate
rematchings.  On a product probability space take independent Rademacher
variables

```text
xi_(j,u),       1<=j<=s, u in G.
```

Put

```text
zeta_u=product_(j=1)^s xi_(j,u),
X_0=N^(-1/2)sum_(u in G)zeta_u,                       (1.1)

G_j=N^(-1/2)sum_(u in G)xi_(j,u),
D=product_(j=1)^s G_j
 =N^(-s/2)sum_(v in G^s)product_j xi_(j,v_j).         (1.2)
```

Here `X_0` is the aligned/common statistic and `D` is the independently
rematched chaos.

### Proposition 1.1 (full nonlinear aligned projection)

Let `A=sigma(zeta_u:u in G)`.  Then

```text
E(D|A)=N^((1-s)/2)X_0.                                (1.3)
```

Consequently, for every Borel `phi` for which the displayed quantities are
integrable,

```text
E[D phi((zeta_u)_u)]
 =N^((1-s)/2)E[X_0 phi((zeta_u)_u)],                  (1.4)

E(D|sigma(X_0))=N^((1-s)/2)X_0.                      (1.5)
```

In particular no nonlinear function, no fixed Hermite polynomial, and no
bounded clipping of the existing aligned data can increase the projection
coefficient.

Precisely, if `F` is a centered unit vector in `L2(sigma(X_0))`, then

```text
|<D,F>|=N^((1-s)/2)|<X_0,F>|<=N^((1-s)/2).           (1.5a)
```

The upper bound, rather than equality, is the assertion for a normalized
nonlinear/Hermite vector; equality is attained by the linear direction
`F=X_0`.

#### Proof

Condition on all `zeta_u`.  In column `u`, the vector
`(xi_(1,u),...,xi_(s,u))` is uniform on the parity fibre with prescribed
product `zeta_u`; distinct columns remain conditionally independent.  For
a set `S subset {1,...,s}`,

```text
E(product_(j in S)xi_(j,u)|zeta_u)
 =1                         if S=emptyset,
 =zeta_u                    if S={1,...,s},
 =0                         otherwise.               (1.6)
```

Consider a summand in (1.2), indexed by `v=(v_1,...,v_s)`.
For each occupied column `u`, formula (1.6) is nonzero only if the set
`{j:v_j=u}` contains every role.  Since every role occurs exactly once,
this happens precisely when

```text
v_1=...=v_s=u.                                       (1.7)
```

The `N` surviving summands give

```text
E(D|A)=N^(-s/2)sum_u zeta_u=N^((1-s)/2)X_0.
```

Taking conditional expectations once more proves (1.5), and pairing with
an arbitrary `A`-measurable integrable test proves (1.4).  QED.

### Corollary 1.2 (Hermite modes remain common-word modes)

Let `H_q` be any polynomial (or any bounded Borel function after
truncation).  Then the component of `D` seen by `H_q(X_0)` is completely
determined by (1.4):

```text
<D,H_q(X_0)>=N^((1-s)/2)<X_0,H_q(X_0)>.              (1.8)
```

Thus passage to higher Gaussian/Hermite degree cannot turn the one aligned
sum into the decoupled chaos.  This statement is stronger than a mere
vanishing covariance: it conditions on every aligned cell parity before
projecting to `X_0`.

---

## 2. The complete rematching frame

For

```text
delta=(delta_2,...,delta_s) in G^(s-1),
```

set `delta_1=0` and define

```text
X_delta=N^(-1/2)sum_(u in G)
              product_(j=1)^s xi_(j,u+delta_j).       (2.1)
```

These are all translation rematchings of the aligned parity statistic.

### Proposition 2.1 (orthonormal rematching resolution)

The family

```text
(X_delta)_(delta in G^(s-1))                         (2.2)
```

is orthonormal in `L2`, and

```text
D=N^((1-s)/2)sum_(delta in G^(s-1))X_delta.           (2.3)
```

Thus `D` is the normalized sum of exactly `N^(s-1)` orthogonal common-type
statistics.  Its coefficient along any one member is
`N^((1-s)/2)`.

#### Proof

Every summand in (2.1) is a Walsh character.  A character in the
`delta`-sum and one in the `delta'`-sum can coincide only if their role-one
indices agree, hence their base points `u,u'` agree; equality in every
remaining role then forces `delta=delta'`.  Distinct Walsh characters are
orthogonal, proving (2.2) and `||X_delta||_2=1`.

Every tuple `v=(v_1,...,v_s) in G^s` has a unique representation

```text
u=v_1,       delta_j=v_j-v_1  (j>=2).                (2.4)
```

Summing (2.1) over `delta` therefore enumerates each character in (1.2)
once.  Comparing normalizations gives (2.3).  QED.

### Corollary 2.2 (sharp multiplicity requirement)

For a subset `E subset G^(s-1)`, let

```text
V_E=span{X_delta:delta in E}.
```

Then

```text
||Proj_(V_E)D||_2^2=|E|/N^(s-1).                     (2.5)
```

Hence a family containing `o(N^(s-1))` orthogonal rematchings captures
`o(1)` of the independent chaos energy.  Cancelling the attenuation needs
a positive proportion of the full frame, not finitely many nonlinear
variants of the aligned statistic.

---

## 3. Comparison with the physical cochannel

In the persistent word sector of the actual hierarchy, let `M_v` denote
the remote word block indexed by `v=(v_1,...,v_s)`.  R-442 proves, for the
one physical target cochannel `C_d`,

```text
C_d^*M_v=0                         if v is nonconstant,
C_d^*M_(u,...,u)=J_u C_0^*.                         (3.1)
```

After identifying the word set with a group of cardinality `N`, define the
typed translation sums

```text
B_delta=N^(-1/2)sum_u
 M_(u,u+delta_2,...,u+delta_s).                       (3.1a)
```

Then (3.1) says directly

```text
C_d^*B_0=A_dC_0^*,             C_d^*B_delta=0
                                      (delta!=0),    (3.1b)
D_d=N^((1-s)/2)sum_delta B_delta.                    (3.1c)
```

The aligned member `X_0` of the parity calculation is the model of the
constant-word sum in (3.1).  Every nonzero translation rematching
`X_delta` uses only nonconstant word tuples and is therefore killed by
`C_d^*` on the persistent tensor sector.  Summing (3.1) gives exactly

```text
C_d^*D_d=N^((1-s)/2)A_d C_0^*.                       (3.2)
```

Thus Proposition 2.1 does not itself create a positive bridge.  It
identifies a Hilbert-level resolution and what additional compatibility
would be sufficient: construct, from the one-`T` off-diagonal origin, a
family of order `N^(s-1)` compatible target channels whose diagonal
supports are the distinct translation rematchings and whose normalized
sum is itself realized by a state-preserving positive contraction.  The
existing hierarchy supplies only the single support in (3.1).

Coordinate permutations or depth-axis permutations do not automatically
provide this family.  The limiting cell law need not be invariant under
independent word permutations in different roles, and commutativity of
Koopman powers permits a common permutation of depth scales, not an
independent role-by-role rematching.  Any use of such permutations must
prove preservation of the physical limiting joining rather than merely
relabel the persistent Hilbert basis.

---

## 4. Soft parity and exact scope

Add independent signs `epsilon_u` with `E epsilon_u=rho` and define source
cells

```text
tau_u=epsilon_u zeta_u.                               (4.1)
```

Then

```text
E(tau_u | all remote xi)=rho zeta_u,                  (4.2)
```

so the linear aligned response is softened by `rho`.  Fixed conditional
orthogonal-polynomial modes are attenuated by the corresponding powers of
`rho` (the finite-binomial Krawtchouk relation, tending to the Hermite
noise relation).  They still remain functions of the aligned parity sum;
Proposition 1.1, which concerns projection of `D` onto the remote aligned
parities, is unchanged.  Softening therefore adds a posterior coefficient
but does not generate any missing rematching.

The conclusions of this note are deliberately limited:

* origin-free nonlinearization of one aligned channel cannot be the needed
  common-to-independent bridge;
* the full rematching frame would be sufficient at the Hilbert level and
  has the exact required cardinality;
* obtaining that frame as compatible positive channels from one mixing
  transformation is a new, unproved origin-sensitive statement.

No unrestricted multiple-mixing conclusion is claimed.
