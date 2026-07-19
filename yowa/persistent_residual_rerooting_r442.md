# R-442: parastrophic rerooting annihilates the persistent many-cell residual

## 0. Scope and conclusion

Let `r=s+1>=3`.  In the physical ordered hierarchy, regard
`eta_(d+1)` as the proper-product joining of its `r` oldest innermost slabs,
each having law `eta_d`.  For every target role `a`, let

```text
C_(a,d):H_d -> tensor_(i!=a)H_d,
H_d=L2_0(eta_d),                                      (0.1)
```

be the pure-top cochannel.  Let

```text
J_u:H_0->H_d,                 u in W_d=[r]^d,         (0.2)
```

be the persistent base-cell word embeddings.  Only the following certified
facts are used:

```text
J_u^*J_v=1_(u=v)I,                                    (0.3)

C_(a,d)J_u=J_u^(tensor s)C_(a,0),
C_(a,d)^*J_u^(tensor s)=J_uC_(a,0)^*                  (0.4)
```

for every target orientation `a`.  No orthogonality of full newest-outer
face spaces, no joint product law for newest siblings, and no R-423 moment
recursion is assumed.

R-426 left an apparent residual when `C_(a,d)^*` was applied to an
independent-word block.  Using only one target orientation determines its
projection onto the persistent one-cell sector but not its orthogonal
complement.  The missing observation is that the same correlation can be
rerooted at any one of the remote roles.  The forward identity in that
orientation exposes a persistent word mismatch, and (0.3) kills it.

The exact result is

```text
C_(a,d)^* M_(a,v)
 =0,                                      v nonconstant,

C_(a,d)^* M_(a,(u,...,u))
 =J_u C_(a,0)^*.                                     (0.5)
```

Here

```text
M_(a,v)=tensor_(i!=a)J_(v_i).                         (0.6)
```

Consequently the R-426 residual is identically zero:

```text
C_(a,d)^*D_(a,d)
 =beta_d A_d C_(a,0)^*,
beta_d=N^((1-s)/2),             N=r^d.               (0.7)
```

Every root switch sends an independent-word vector directly into the
common-word range with the coefficient `beta_d`; no many-cell component
survives.  In incidence language, the only surviving configuration is the
aligned complete `r`-line at one persistent word.  A Latin transversal, or
any other skew tuple of remote words, has an exposed mismatch and vanishes.

This closes the residual-sector gap in R-426.  It does not construct a
positive map in the opposite common-to-independent direction.  Root-switch
cycles reduce exactly to depth-zero posterior cycles and may remain soft;
no lower-order correlation follows without an additional norm-one/common-
data argument.

---

## 1. Typed multilinear form and persistent word blocks

Let `I={0,...,r-1}` be the role set.  The joining `eta_(d+1)` defines the
centered multilinear form

```text
Lambda_d((h_i)_(i in I))
 =integral product_(i in I)h_i(x_i)deta_(d+1).        (1.1)
```

Every proper role marginal is product.  For target `a`, the cochannel is
characterized by

```text
<C_(a,d)h_a, tensor_(i!=a)h_i>
 =Lambda_d((h_i)_(i in I)).                           (1.2)
```

The tensor coordinate order is fixed once and for all by increasing role
labels; canonical reorderings will be suppressed.

For `u in W_d`, define

```text
L_(a,u)=tensor_(i!=a)J_u.                             (1.3)
```

For an arbitrary remote word tuple

```text
v=(v_i)_(i!=a) in W_d^s,
```

define `M_(a,v)` by (0.6).  Persistent word orthogonality gives

```text
L_(a,u)^*M_(a,v)
 =1_(v_i=u for every i!=a)I.                         (1.4)
```

Equation (1.4) uses only the copies of `H_0` carried by fixed full words.
It makes no assertion about the orthogonal complements of their ranges in
`H_d`.

The normalized source, common, and independent maps are

```text
A_d=N^(-1/2)sum_(u in W_d)J_u,                        (1.5)

B_(a,d)=N^(-1/2)sum_(u in W_d)L_(a,u),                (1.6)

D_(a,d)=N^(-s/2)sum_(v in W_d^s)M_(a,v).             (1.7)
```

They are isometries on the persistent centered tensor sectors, and

```text
B_(a,d)^*D_(a,d)=N^((1-s)/2)I.                       (1.8)
```

---

## 2. The parastrophic diagonal-support theorem

### Theorem 2.1

For every target role `a`, depth `d`, and word tuple
`v in W_d^s`, the operator

```text
C_(a,d)^*M_(a,v):tensor_(i!=a)H_0 -> H_d             (2.1)
```

satisfies (0.5).

#### Proof: constant word tuple

If `v_i=u` for every `i!=a`, then `M_(a,v)=L_(a,u)`.  The adjoint identity
in (0.4) gives directly

```text
C_(a,d)^*M_(a,v)=J_uC_(a,0)^*.                       (2.2)
```

#### Proof: containment in the persistent one-cell sector

It is enough first to test (2.1) on real algebraic tensors.  Write

```text
z=tensor_(i!=a)z_i,               z_i in H_0,         (2.3)
```

and let `h in V_d^perp`.  Choose any role `b in I\{a}`.  (The case
`s>=2` ensures that at least one such rerooting role exists, including the
edge case `s=2`.)

Read the same joining correlation with role `b` as target.  Equations
(1.1)--(1.2) give

```text
<h,C_(a,d)^*M_(a,v)z>
 =Lambda_d(h in role a,
           J_(v_i)z_i in role i!=a)

 =<C_(b,d)J_(v_b)z_b,
      h tensor tensor_(i!=a,b)J_(v_i)z_i>.            (2.5)
```

Use the forward identity in orientation `b`:

```text
C_(b,d)J_(v_b)z_b
 =J_(v_b)^(tensor s)C_(b,0)z_b.                      (2.6)
```

Move the persistent word adjoints from the first entry of the inner
product to its second entry.  There are two cases.

* If some `c in I\{a,b}` has `v_c!=v_b`, the tensor contraction contains

  ```text
  J_(v_b)^*J_(v_c)z_c=0.                              (2.7)
  ```

* If every `v_c=v_b` for `c in I\{a,b}`, contract the corresponding legs
  of the general tensor `C_(b,0)z_b` against the vectors `(z_c)`.  This
  leaves some vector `g_a in H_0` in the role-`a` leg, and (2.5) becomes

  ```text
  <J_(v_b)g_a,h>=0                                   (2.8)
  ```

  because `h in V_d^perp`.

Thus

```text
C_(a,d)^*M_(a,v)z in V_d                             (2.9)
```

for every word tuple `v` and every real algebraic tensor `z`.  This is the
stage at which all target orientations are used; no conclusion about a
particular `J_u` component has yet been inserted.

#### Proof: computation of every persistent projection

For `u in W_d`, use the `a`-oriented forward identity:

```text
J_u^*C_(a,d)^*M_(a,v)z
 =C_(a,0)^*L_(a,u)^*M_(a,v)z
 =1_(v_i=u for every i!=a)C_(a,0)^*z.                (2.10)
```

If `v` is nonconstant, every projection in (2.10) is zero.  Containment
(2.9) then forces `C_(a,d)^*M_(a,v)z=0`.  If
`v=(u,...,u)`, (2.10), orthogonality of the ranges `(J_wH_0)_w`, and
(2.9) give

```text
C_(a,d)^*M_(a,v)z=J_uC_(a,0)^*z.                    (2.11)
```

This agrees with the direct adjoint identity (2.2).

Real algebraic tensors are dense and all operators have norm at most one,
so the identities extend to the real Hilbert tensor product.  Every
cochannel and word embedding commutes with complex conjugation; applying
the real result separately to real and imaginary parts proves the complex
operator identity without an inner-product convention ambiguity.  QED.

### Remarks on the proof

1. The proof does not estimate a moving correlation.  It is an exact
   finite-depth Hilbert identity after the ordered hierarchy limits have
   been taken.
2. Only one remote role is rerooted.  A mismatched remote role supplies
   (2.7); if there is no mismatch relative to the chosen root, the target
   `V_d^perp` leg supplies (2.8).
3. Both target orientations are essential.  With only `C_(a,d)` and its
   adjoint, one sees the projection of (2.1) onto persistent one-cell
   ranges but not its possible many-cell part.  The forward equation for
   `C_(b,d)` kills that part.
4. No full-space relation `J_a^*J_b=0` for newest faces is used.  Every `J`
   in (2.5)--(2.7) has domain exactly the persistent base space `H_0`.
5. At `d=0`, `W_0` consists of the empty word, `V_0=H_0`, and there are no
   nonconstant word tuples.  The theorem reduces to the tautological
   identity `C_(a,0)^*=C_(a,0)^*`.

---

## 3. Exact elimination of the R-426 residual

R-426 defined

```text
V_d=direct_sum_(u in W_d)J_uH_0                      (3.1)
```

and initially obtained only

```text
Pi_(V_d)C_(a,d)^*D_(a,d)z
 =beta_d A_dC_(a,0)^*z.                              (3.2)
```

Theorem 2.1 upgrades the projection identity to a full operator identity.

### Corollary 3.1

For every `z in tensor_(i!=a)H_0`,

```text
C_(a,d)^*D_(a,d)z
 =beta_d A_dC_(a,0)^*z,
beta_d=N^((1-s)/2).                                  (3.3)
```

In particular,

```text
(I-Pi_(V_d))C_(a,d)^*D_(a,d)=0.                      (3.4)
```

#### Proof

Expand `D_(a,d)` using (1.7).  Theorem 2.1 kills every nonconstant tuple;
there remain exactly the `N` constant tuples:

```text
C_(a,d)^*D_(a,d)
 =N^(-s/2)sum_(u in W_d)J_uC_(a,0)^*
 =N^((1-s)/2)A_dC_(a,0)^*.                           (3.5)
```

QED.

For a second target role `b`, put

```text
E_(ba,d)=C_(b,d)C_(a,d)^*,
Q_(ba)=C_(b,0)C_(a,0)^*.                             (3.6)
```

The forward averaged identity

```text
C_(b,d)A_d=B_(b,d)C_(b,0)                            (3.7)
```

and (3.3) give the exact product-to-common formula

```text
E_(ba,d)D_(a,d)z
 =beta_d B_(b,d)Q_(ba)z.                             (3.8)
```

There is no additional orthogonal summand.

### Corollary 3.2 (all finite root-switch cycles)

For roles `a_0,...,a_k`,

```text
E_(a_k a_(k-1),d)...E_(a_1a_0,d)B_(a_0,d)z
 =B_(a_k,d)
   Q_(a_k a_(k-1))...Q_(a_1a_0)z,                    (3.9)
```

whereas

```text
E_(a_k a_(k-1),d)...E_(a_1a_0,d)D_(a_0,d)z
 =beta_d B_(a_k,d)
   Q_(a_k a_(k-1))...Q_(a_1a_0)z.                   (3.10)
```

In (3.10), the first switch changes `D` to `B` and pays `beta_d`; all later
switches act only on the depth-zero payload.  Equations (3.9)--(3.10) follow
by induction from R-426's common-sector formula and (3.8).

---

## 4. Incidence and collision interpretation

This section rewrites Theorem 2.1 in the requested finite-cylinder and
physical-time language.  It is explanatory; the operator proof above is
the rigorous limit argument and avoids an illegal exchange of ordered
limits.

Normalize the base bad row by `p_a(m_0)` in the oldest innermost role axis.
For an outer word `u=(u_1,...,u_d)`, write

```text
tau_u(m_1,...,m_d)=sum_(q=1)^d p_(u_q)(m_q).          (4.1)
```

Let a target cylinder rectangle be

```text
h((x_u)_(u in W_d))=product_(u in F)h_u(x_u),         (4.2)
```

with finite `F subset W_d`, and take a simple remote tensor
`z=tensor_(i!=a)z_i`.  Before the ordered limits are taken, the matrix
coefficient in (2.5) is the correlation

```text
integral
 product_(u in F)
   h_u(T^(p_a(m_0)+tau_u(m_1,...,m_d))x)

 times product_(i!=a)
   z_i(T^(p_i(m_0)+tau_(v_i)(m_1,...,m_d))x)
 dmu(x).                                              (4.3)
```

The hierarchy coefficient is the prescribed ordered limit of (4.3).
Formula (4.3) is valid with arbitrary signs among the times; only their
differences enter the graph construction.

Make an incidence table whose rows are the innermost roles and whose
columns are persistent outer words.  The remote part of (4.3) marks exactly
one cell `(i,v_i)` in every row `i!=a`; the target cylinder may mark several
cells in row `a`.

Reroot at the marked remote cell `(b,v_b)`.  The forward identity replaces
its response by a star using column `v_b` in *every* other role.  If the
remote word tuple is skew, another marked remote cell `(c,v_c)` lies in a
different column.  In role `c`, the rerooted star and the actual test then
carry the two persistent words

```text
v_b != v_c.                                           (4.4)
```

At the first outer hierarchy axis on which these two words differ, the
collision graph has an open mismatch.  Its exact Hilbert value is
`J_(v_b)^*J_(v_c)=0`.  No collection of complete lines on other axes can
repair that zero, because after rerooting the remote role marginal is a
literal Hilbert tensor product and the zero is one tensor factor.

Thus:

* a Latin transversal, in which the remote words are deliberately
  different, vanishes immediately;
* a partially repeated but nonconstant tuple also vanishes;
* the only surviving remote incidence is one aligned column
  `v_i=u` for every `i!=a`, namely the complete innermost `r`-line at the
  persistent word `u`;
* for that aligned line, the target cylinder contributes only through its
  one-cell projection `J_u^*h`.  If `h` is orthogonal to every persistent
  cell range, even the aligned line vanishes.

This is stronger than a classification by closed Latin subconfigurations:
there is no skew closed pattern at all in the one-cell-per-remote-role
sector defining the R-426 residual.

### 4.1 Density and uniform approximation

At fixed `d`, bounded rectangles of the form (4.2) are dense in
`L2(eta_d)` because the depth array has finitely many standard-space
coordinates.  Algebraic centered tensors are dense in
`tensor_(i!=a)H_0`.  The cochannels, word embeddings, and their adjoints all
have norm at most one.  Therefore the zero identity obtained on bounded
rectangles and algebraic tensors extends with the estimate

```text
|<h,C_(a,d)^*M_(a,v)z>|
 <=||h||_2||z||_2                                    (4.5)
```

to the complete spaces.  There is no exceptional word tuple and no error
depending on `d`; Theorem 2.1 is exact at every finite depth.

---

## 5. Hard and noisy parity audits

Let the base alphabet be a fair sign and let the one-line proper-product
law be

```text
P_rho(x_0,...,x_s)
 =2^(-r)(1+rho product_(i=0)^s x_i),
|rho|<=1.                                             (5.1)
```

For the centered unit sign `e(x)=x`, every orientation satisfies

```text
C_(a,0)e=rho e^(tensor s),
C_(a,0)^*e^(tensor s)=rho e.                          (5.2)
```

Take `z=e^(tensor s)`.  Theorem 2.1 gives

```text
C_(a,d)^*M_(a,v)z
 =rho J_ue,                    v=(u,...,u),
 =0,                            v nonconstant.        (5.3)
```

Consequently

```text
C_(a,d)^*D_(a,d)z=beta_d rho A_de,                   (5.4)

E_(ba,d)D_(a,d)z
 =beta_d rho^2 B_(b,d)e^(tensor s).                  (5.5)
```

Each later root switch multiplies the sign payload by another `rho^2`.
At the hard endpoint `|rho|=1`, the base payload is retained but the single
diagonal/product coefficient `beta_d` is still paid.  At every strict soft
endpoint, root cycles decay geometrically in addition to that coefficient.

The static hard tensor-line field `W_r^(tensor(d+1))` has the same ledger:
all aligned line characters survive, while every skew one-cell-per-role
character vanishes.  Theorem 2.1 explains this without a Fourier-code
calculation.

A tempting finite perturbation is to add a character supported on two
target cells and one skew cell in each remote role.  It preserves the
proper role marginals and can create a many-cell response in one favored
orientation.  It is not an admissible stress here.  Reroot at any remote
role, which appears only once in that character: its single-cell forward
identity demands an aligned star, and the skew character gives exactly the
zero factor (2.7).  Thus simultaneous R-151 identities in all orientations
exclude the perturbation.

---

## 6. Consequences and remaining boundary

The diagonal-support theorem supplies a complete answer for the R-426
residual:

```text
independent persistent word blocks
 --C_(a,d)^*-->
 aligned persistent source blocks only.              (6.1)
```

There is no theorem-strength moving-cylinder remainder in (6.1).  All
root-switch compositions on `B` and `D` reduce to the depth-zero Markov
operators `Q_(ba)` and the one geometric coefficient `beta_d`.

This does **not** prove that the joining is product.

1. The desired fourth-law route needs a positive map from common words to
   independent words.  Equation (3.3) is in the opposite, adjoint
   direction and attenuates by `beta_d`.
2. A nonzero strict-soft base cochannel is compatible with every formula:
   noisy parity gives the explicit factor `rho^2` per root cycle.
3. A norm-one fixed vector of a base cycle `Q_(a_ka_(k-1))...Q_(a_1a_0)`
   would enter a multiplicative-domain/common-data analysis, but neither
   proper-product marginals nor (0.4) force such a vector.
4. More general remote cylinders using several persistent cells in every
   role are outside `M_(a,v)`.  They can support closed higher incidence
   patterns.  They are not generated when a root-switch circuit starts
   from the independent-word statistic `D_(a,d)`, because Theorem 2.1
   sends every one-cell-per-role summand directly to the aligned sector.

No convergence rate, outer-face independence, full-space orthogonality,
finite-rank assumption, or exchange of ordered limits occurs.

**Status.**  The physical persistent-cylinder residual of R-426 is proved
to vanish exactly.  Root-switch cycles are completely reduced to
depth-zero posterior cycles plus the diagonal/product coefficient.  No
unrestricted order descent is claimed.
