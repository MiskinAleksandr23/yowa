# R-831 hostile audit: response-minimal payloads and masked common roots

## 0. Verdict

**ACCEPTED AFTER ONE SCOPE REPAIR.**  The corrected R-826 bundle is
rigorous.  Its endpoint response quotient, leafwise Hilbert minimizer,
finite-catalogue interpolation lemma, strict-loss estimate, zero-entropy
augmentation, and abstract outer-mask law all have the stated typing.

The first frozen version called the full-output kernel the *weakest*
response quotient preserving the limiting square.  Only sufficiency had
been proved, and degenerate constant-output or payload-dependent nonlinear
equivalences can be larger.  The primary now calls it a canonical
payload-independent sufficient quotient.  No minimality claim remains.

The exact outcome is two-sided.

1. For every fixed finite set of endpoint differences, one bounded
   symmetric finite-projective payload can approximate all desired
   leafwise least-norm representatives simultaneously.  This follows by
   `L2` density on a finite sum of mutually singular graph measures and a
   legal transpose symmetrization.
2. The approximating payload and its projective norm may depend on that
   finite set.  Nothing produces one payload for the infinite growing
   Cantor catalogue.  Even if such a payload existed, removing `ker Q`
   would leave a fixed positive defect on every strict response sector.

Common-root amplification also has an exact abstract repair: outer parity
shares hide every old bad proper face when all observations are grouped as
one typed role.  At fixed replica count this gives an all-proper-product
nonproduct joining, not a deterministic perfect secret.  A perfect-secret
factor appears only when the asymptotically hard decoder is retained in the
growing/infinite-replica limit; the explicit parity relation already
contains that outer secret.  Neither static marginal isomorphisms nor
invertible padded recodings turn this typed construction into separated
powers of one zero-entropy mixing system.

Thus R-826 isolates two genuine open origin gates.  It proves no universal
multiple-mixing theorem and constructs no graph-origin counterexample.

---

## 1. Endpoint factoring and the Banach response quotient

For a bounded algebraic payload

```text
xi=sum_l f_l tensor g_l,
B_n^xi=sum_l f_l U_R^n g_l,                            (1.1)
```

literal multiplication gives

```text
A_(d,x)^xi=U_R^x B_(C_d-2x)^xi.                       (1.2)
```

The map in (1.1) is well defined on the algebraic tensor product: the
bilinear multiplication map
`(f,g) -> f U_R^n g` is bounded from `L_infinity x L_infinity` to
`L_infinity`.  No restriction of an arbitrary product-space `L_infinity`
equivalence class to a singular graph is used.

The invariant cluster channel intertwines the diagonal actions, so

```text
QA_(d,x)^xi=U^xQB_(C_d-2x)^xi.                       (1.3)
```

On the proper-face product cluster,

```text
QB_n^xi=int B_n^xi+QP_topB_n^xi.                     (1.4)
```

The first summand is constant and the second centered.  Equality of
`QB_n` therefore preserves both the R-791 scalar and top output, hence the
entire limiting leaf square.  It does not preserve raw finite-row squares,
and R-826 correctly makes no such claim.

Let `D` be the actual endpoint-difference set.  The analysis map

```text
O_Qxi=(QB_n^xi)_(n in D)                              (1.5)
```

obeys

```text
sup_n||QB_n^xi||_infinity<=||xi||_(pi,infinity).      (1.6)
```

It extends from the symmetric algebraic payload space to its projective
Banach completion with values in `ell_infinity(D;L_infinity)`.  Its kernel
is closed in that completion.  An algebraic bounded symmetric element of
the kernel may be subtracted as one legal fixed payload and preserves all
limiting outputs exactly.

This is a quotient statement only.  The projective completion is not a
Hilbert space, need not contain a norm-minimizing representative of each
affine class, and an element of the completion need not be a bounded finite
projective payload.  Projective-norm minimization would not minimize the
depth-dependent `L2` Gamma seminorms.  The corrected report consequently
describes `ker O_Q` only as a canonical payload-independent sufficient
quotient, not as the largest possible response equivalence.

---

## 2. Leafwise projection and covariance

On the remote full-top Hilbert space put

```text
P_0=P_((ker Q)^perp).                                  (2.1)
```

If `Qh'=Qh`, then

```text
h'=P_0h+k,                  k in ker Q.               (2.2)
```

The decomposition is orthogonal, so `P_0h` is the unique least-`L2`
representative and `QP_0h=Qh`.

The covariance claim is also exact.  From

```text
QU_R^t=U^tQ                         for every t in Z  (2.3)
```

one obtains invariance of `ker Q` under both `U_R` and `U_R^*`.  Hence the
kernel is reducing and

```text
P_0U_R^t=U_R^tP_0.                                  (2.4)
```

Equivalently, using (2.3) for both signs and taking adjoints shows that
`Q^*Q` commutes with `U_R`.

This diagonal covariance does not commute a projection through the
unequal-power multiplication

```text
xi -> Delta^*(I tensor U_R^n)xi.                     (2.5)
```

Thus the separate leafwise minimizers do not assemble automatically into
one payload.  An exact legal replacement must solve, for all endpoint
differences,

```text
P_topB_n^(xi_min)=P_0P_topB_n^xi,
int B_n^(xi_min)=int B_n^xi.                         (2.6)
```

A family `xi_n`, or payloads that change with depth, is not admissible.

---

## 3. Finite-catalogue graph-measure interpolation

The positive finite-catalogue lemma in R-826 survives hostile checking.
Let `F` be finite and let

```text
gamma_n=(Id,T_R^n)_*nu,
tau_F=sum_(n in F union -F)gamma_n.                   (3.1)
```

Because `T_R` is mixing, it is aperiodic.  For `n!=m`, the graph supports
intersect only where `T_R^(n-m)a=a`, a null set.  The graph measures in
(3.1) are therefore mutually singular.

Bounded rectangle functions generate the product sigma-field and are dense
in `L2(tau_F)`.  An arbitrary compatible target family
`g_n in L2(nu)` defines one `L2(tau_F)` function by setting its restriction
to the `n`-th graph equal to `g_n`.  Approximation by a bounded rectangle
sum

```text
zeta(a,b)=sum_l f_l(a)g_l(b)                         (3.2)
```

is exactly simultaneous approximation

```text
B_n^zeta ->g_n                       for n in F union -F.
                                                               (3.3)
```

Symmetry is legal.  If `zeta^tau(a,b)=zeta(b,a)`, then

```text
B_n^(zeta^tau)=U_R^nB_(-n)^zeta.                     (3.4)
```

For targets satisfying

```text
g_n=U_R^n g_(-n),                                    (3.5)
```

the symmetrized tensor `(zeta+zeta^tau)/2` has at most the average of the
two paired errors.  It remains bounded, algebraic, finite-projective and
symmetric.

The actual targets

```text
g_n=int B_n^xi+P_0P_topB_n^xi                        (3.6)
```

obey (3.5): symmetry of `xi` gives the relation for `B_n`, invariant
integration handles the scalar, and both `P_top` and `P_0` commute with the
diagonal action.

This proves only a finite statement.  The rectangle approximation depends
on `F`; its projective norm has no uniform bound.  Weak or compactness
limits in `L2(tau_F)` change their carrier when `F` changes and need not be
finite-projective.  Hence the lemma does not solve the infinite fixed-
payload interpolation or the target chronology.

---

## 4. Strict loss after kernel removal

For `h_0=P_0h`, the minimal response-preserving defect is

```text
d_min(h)=||h_0||_2^2-||Qh_0||_2^2.                   (4.1)
```

If the relevant closed response sector satisfies

```text
||Qu||_2<=rho||u||_2,                 rho<1,          (4.2)
```

then `QP_0h=Qh` and

```text
||P_0h||_2^2>=rho^(-2)||Qh||_2^2.
```

Subtracting the output norm gives the sharp bound

```text
d_min(h)>=(rho^(-2)-1)||Qh||_2^2.                    (4.3)
```

The hypothesis in (4.2) is essential; R-826 states it explicitly.  Kernel
removal alone only deletes the zero spectral subspace.  It cannot turn a
strict response sector into an isometry, and it supplies neither low
defect nor the same-leaf marked selection required by R-817.

---

## 5. Zero-entropy response-invisible augmentation

The Bernoulli auxiliary in R-824 can be replaced, for the entropy ledger,
by an independent nontrivial mixing rank-one zero-entropy system.  Mixing
rank-one transformations mix of every finite order, so their fixed-arity
separated graph cluster is product.

For the R-788 packet,

```text
n_(d,x)=C_d-2x,
min_(x in W_(d-1)) n_(d,x)=(3^(d-1)+1)/2 ->infinity. (5.1)
```

Consequently, for fixed bounded centered pure-top `F`,

```text
sup_(x in W_(d-1))
 |<U_R^xF,U_R^(C_d-x)F>| ->0.                       (5.2)
```

The symmetric endpoint leaf has squared norm `1/2+o(1)`, its product-
cluster top output is zero, and its average Gamma tends to `1/2`.  The
payload is fixed; only exact finite-depth orthogonality is lost.

Taking a product with the hypothetical zero-entropy branch preserves zero
entropy and mixing.  At every finite graph row the joining factors between
the old and auxiliary systems; all-orders mixing makes the auxiliary
cluster product at the required fixed arity.  The construction is still
conditional on the old persistent branch and is not a graph-origin
counterexample.

---

## 6. Outer-mask proper faces and quantifiers

Let `S_1,...,S_k` be independent fair signs,

```text
X=product_iS_i,
W_j=XE_j,
E E_j=rho>0,                                         (6.1)
```

and group `W=(W_1,...,W_M)` as one role.  Every proper subfamily of the
`k+1` roles `S_1,...,S_k,W` is product.

Indeed, a face omitting `W` contains only independent shares.  A proper
face containing `W` omits at least one fair share; conditional on every
retained share, that missing sign makes `X` fresh and fair.  Thus the full
law of the grouped `W` role—not its individual coordinates—is independent
of all retained shares.  Internal correlations within `W` are part of its
one-role marginal and do not violate typed face productness.

The full joining is nonproduct because `W_1` has correlation `rho` with the
full share parity.  For odd `M`, majority satisfies

```text
P(sign(sum_jW_j)!=X)=P(sum_jE_j<0)->0.               (6.2)
```

There are two distinct claims.

1. At each fixed finite `M`, the error in (6.2) is positive.  The variables
   form an all-proper-product nonproduct joining, but no deterministic
   perfect-secret decoder is inferred.
2. If the growing/infinite observation role is retained, the strong law
   recovers `X`.  Together with `X=product_iS_i`, this yields a genuine
   perfect-secret factor.

R-826 states this distinction explicitly.  It does not turn finite
nonproductness into a hard decoder.

Adding independent pads and applying invertible maps role by role cannot
erase an old nonproduct face: invert the maps and marginalize the pads to
recover it.  The explicit outer mask succeeds only because it introduces a
new noninvertible full-top secret-sharing layer.

---

## 7. Same-system and graph-origin barrier

The abstract roles in Section 6 do not initially have the same marginal
dynamical system.  Nonatomic padding and static probability-space
isomorphisms can identify their underlying measure spaces and preserve the
typed product ledger.  They do not intertwine a prescribed transformation.

An equivariant identification of the grouped common-root observation role
with one copy of the share system would be a new factor/isomorphism theorem.
For an iid parity implementation it imports positive entropy.  For a
compact abelian Haar implementation, mixing forces positive entropy.  A
non-group zero-entropy implementation is precisely the R-487 independent-
factor/PID frontier.

Literal spatialization additionally requires several graph rows to share
one moving source root and then to be represented by separated powers of
the same transformation.  Replacing that carrier by a fixed product base
is the R-124/R-812 moving-base exchange; R-823 supplies no reverse decoder
which would solve it.

Thus static typing is not one-system graph provenance.  R-826 correctly
leaves the equivariant/moving-base step open.

---

## 8. Final ledger

```text
endpoint leaf factoring and full-output analysis map;          VERIFIED

projective Banach extension and closed response kernel;        VERIFIED

minimality of that quotient among every response equivalence;  NOT CLAIMED

leafwise least-L2 representative P_0h;                         VERIFIED

P_0 diagonal covariance;                                      VERIFIED

one fixed payload realizes all leafwise projections;           OPEN

every fixed finite compatible catalogue is symmetrically
approximable by one finite-projective payload;                  VERIFIED

uniform projective control as the catalogue grows;              OPEN

strict-loss lower bound after kernel deletion;                 VERIFIED

zero-entropy rank-one response-invisible augmentation;         VERIFIED

outer parity mask has every proper typed face product;         VERIFIED

finite masked joining automatically has a deterministic secret; FALSE

infinite retained decoder yields the parity perfect secret;     VERIFIED

static role isomorphism gives one-system equivariance;          FALSE

zero-entropy one-T graph realization of the mask;               OPEN

response-minimal saturation / strict-spectrum elimination;      OPEN

universal multiple mixing theorem;                              OPEN

graph-origin counterexample;                                    NONE.
```

The corrected R-826 primary is accepted without further repair.

---

## 9. Frozen provenance

The repaired R-826 report/checker/manifest and all audit artifacts are
frozen in `audit_response_minimal_masked_common_root_r831.sha256`.
