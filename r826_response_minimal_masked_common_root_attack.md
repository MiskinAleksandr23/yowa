# R-826: response-minimal fixed-payload compression and masked common-root amplification

## 0. Verdict

R-824 leaves two tempting repairs of the average-Gamma gap:

1. remove every top component which is invisible to the graph channel before
   asking for saturation;
2. amplify a strict channel with common-root replicas, then hide the resulting
   bad proper faces behind an outer secret-sharing mask.

Both operations are exact at an abstract level.  Neither is presently a legal
one-generator graph operation.

For the R-788 two-endpoint packet, put

```text
B_n^xi=Delta^*(I tensor U_R^n)xi,
n_(d,x)=C_d-2x.                                            (0.1)
```

Then the whole leaf has the exact normal form

```text
A_(d,x)^xi=U_R^x B_(n_(d,x))^xi,
Q A_(d,x)^xi=U^x Q B_(n_(d,x))^xi.                         (0.2)
```

Consequently the correct fixed-payload response kernel is

```text
N_Q={eta:Q B_n^eta=0 for every endpoint difference n}.     (0.3)
```

Subtracting a bounded symmetric finite-projective `eta in N_Q` preserves
every limiting scalar `c_(d,x)`, every `Qh_(d,x)`, and hence every complete
R-791 limiting leaf response.  This is a genuinely licensed removal, and it
deletes the Bernoulli augmentation of R-824.

For one individual top leaf the unique least-`L2` representative of the
response class `h~h' iff Qh=Qh'` is

```text
h_min=P_0h,             P_0=P_((ker Q)^perp).               (0.4)
```

The projection `P_0` commutes with the diagonal remote action.  However,
realizing (0.4) simultaneously for the whole Cantor packet requires one
fixed payload `xi_min` solving the infinite interpolation problem

```text
P_top B_n^(xi_min)=P_0 P_top B_n^xi,
int B_n^(xi_min)=int B_n^xi                 for every n.    (0.5)
```

The multiplication maps in (0.1) use unequal powers.  Diagonal covariance
of `P_0` does not imply (0.5), and a separate payload depending on `n`, `d`
or `x` is forbidden.  The projective payload quotient gives no orthogonal
projection and need not have a finite-projective norm-minimizing
representative.  Thus R-824's legal-compression gate is exactly an infinite
fixed-payload interpolation, not the soft Hilbert projection (0.4).

More importantly, even granting (0.5) does not prove saturation.  The least
leaf defect is

```text
d_min(h)=||P_0h||_2^2-||QP_0h||_2^2.                       (0.6)
```

If the response-cyclic part of `Q` has norm at most `rho<1`, then

```text
d_min(h)>=(rho^(-2)-1)||Qh||_2^2.                          (0.7)
```

Every persistent output therefore retains a fixed positive defect after
perfect kernel removal.  R-825 shows that independent Cartesian powers,
repetition, majority and contractive functional calculus do not improve
`rho`.  Response minimality removes null energy; it does not turn a strict
channel into an isometry.

There is an exact abstract outer-mask construction which clarifies the only
remaining amplifier.  Take fair independent signs `S_1,...,S_k`, set
`X=product_i S_i`, and let one grouped observation role contain conditionally
independent noisy copies

```text
W_j=X E_j,             E E_j=rho>0.                         (0.8)
```

Every proper subfamily of the `k+1` roles

```text
S_1,...,S_k, W=(W_1,...,W_M)                               (0.9)
```

is product: if the grouped role is retained but one share is deleted, the
missing fair share makes `X` fresh and independent.  Yet majority of the
`W_j` recovers the full parity `product_iS_i` with error tending to zero.
Thus outer secret sharing can hide the bad proper triples of a common-root
amplifier at the level of an abstract typed joining.

This construction does not come for free dynamically.  Product padding and
rolewise invertible recodings preserve every old nonproduct proper face.
A noninvertible finite-replica recoding which erases those faces while
retaining a nonzero full signal creates a new all-proper-product nonproduct
joining at the larger arity.  If it retains the asymptotically hard decoded
directing factor as the replica count grows, its infinite-replica limit also
creates a perfect-secret factor.  In the explicit parity construction that
perfect outer relation is already `X=product_iS_i`.  Realizing either object
by separated powers of the same zero-entropy mixing transformation is again
the R-487/R-823 PID and moving-base frontier, not a soft recoding theorem.
The standard Haar/parity implementation is either iid positive entropy or a
compact abelian mixing factor, the latter being incompatible with zero
entropy.  Static nonatomic measure-space isomorphisms can equalize the role
marginals, but are not equivariant and provide no scalar-power graph origin.

The two exact remaining gates are therefore

### `G_fixed-payload-leafwise-minimal-interpolation`

Produce one admissible fixed bounded symmetric finite-projective payload
satisfying (0.5), or a target-order approximation strong enough for every
growing Cantor average and every later chronology choice.

### `G_response-cyclic-strict-channel-elimination`

After null payloads have been removed, prove that a nonzero response-cyclic
graph channel cannot have a strict singular-value sector.  Equivalently,
force approximate norm one by a genuinely same-root/same-index operation
without importing a new perfect-secret graph joining.

R-826 proves neither gate.  It proves that fixed-payload compression and
outer masking are additional origin-sensitive problems, and that even a
successful compression leaves the strict-channel obstruction intact.  No
multiple-mixing theorem or graph-origin counterexample is claimed.

---

## 1. Exact endpoint response quotient

Retain the R-788 notation

```text
R=X^(r-1),       U_R=U^(tensor(r-1)),
Q:L2(R)->L2(X),  QU_R=UQ.                                 (1.1)
```

Let `P_alg^sym` be the bounded symmetric algebraic projective tensors on
`R times R`.  For

```text
xi=sum_l f_l tensor g_l                                  (1.2)
```

define

```text
B_n^xi=sum_l f_l U_R^n g_l.                              (1.3)
```

The definition is independent of the chosen algebraic representation of
`xi`: `(f,g) -> f U_R^n g` is a bounded bilinear map on the `L_infinity`
equivalence classes, so the universal property of the algebraic tensor
product gives (1.3).  This justification is important; pullback of an
arbitrary `L_infinity(R times R)` equivalence class to a singular graph
would not be well defined.  Directly,

```text
A_(d,x)^xi
 =sum_l (U_R^x f_l)(U_R^(C_d-x)g_l)
 =U_R^x sum_l f_l U_R^(C_d-2x)g_l
 =U_R^x B_(C_d-2x)^xi.                                  (1.4)
```

Intertwining gives the second identity in (0.2).  Since every nonconstant
proper Hoeffding component is killed by the product proper faces,

```text
QB_n^xi=int B_n^xi+Q P_top B_n^xi.                       (1.5)
```

The constant and centered terms in (1.5) are orthogonal and uniquely
recoverable.  Equality of the full outputs `QB_n` therefore preserves both
the R-791 constants and the top outputs.

Let

```text
D={C_d-2x:d>=2, x in W_(d-1)}.                            (1.6)
```

The exact output analysis map is

```text
O_Q:P_alg^sym -> product_(n in D)L2(X),
O_Qxi=(QB_n^xi)_(n in D).                                (1.7)
```

Its algebraic kernel is (0.3).  If `eta` lies in that kernel, then for every
legal leaf

```text
QA_(d,x)^(xi+eta)=QA_(d,x)^xi.                           (1.8)
```

Thus the complete centered square `S(|QA|^2)`, its pairing with the fixed
mark, and its target-order phase are unchanged at the limiting-channel
level.  This does not assert equality of raw finite graph-row squares.

For the bounded projective norm

```text
||xi||_(pi,infinity)=inf sum_l||f_l||_infinity||g_l||_infinity, (1.9)
```

one has uniformly in `n`

```text
||B_n^xi||_infinity<=||xi||_(pi,infinity),
||QB_n^xi||_infinity<=||xi||_(pi,infinity).               (1.10)
```

Hence `O_Q` is bounded into `ell_infinity(D;L_infinity)` after completing
the projective payload space, and its kernel is closed there.  This gives a
well-defined Banach response quotient.

It does not give the desired compression.  The projective `L_infinity`
tensor space is not a Hilbert space, so the quotient construction supplies
no orthogonal projection or theorem that an affine response class has a
norm-minimizing representative.  A representative obtained only in the
completion would in any case not automatically be bounded
finite-projective.  Even projective-norm minimality would not minimize the
R-824 average `L2` leaf defect.  That defect is a different, depth-dependent
family of quadratic seminorms.

There is a second important scope distinction.  Quotienting only by the one
fixed marked scalar would be much larger than (0.3), but is not safe.  The
marked quadratic response can cancel between nonzero output directions,
and later compiler buckets can read those directions.  The full-output
kernel (0.3) is a canonical payload-independent sufficient quotient which
automatically preserves the whole limiting R-791 leaf square.  No minimality
among all possibly nonlinear or payload-dependent phase equivalences is
claimed.

---

## 2. Leafwise Hilbert minimization versus one fixed payload

Let `H_top` be the remote full Hoeffding top and put

```text
P_0=P_((ker(Q|H_top))^perp).                              (2.1)
```

For `h in H_top`, every `h'` with `Qh'=Qh` belongs to the affine space

```text
P_0h+ker Q.                                               (2.2)
```

The two summands are orthogonal, so `P_0h` is the unique least-norm member.
Also `QP_0h=Qh`.

The kernel of `Q|H_top` is reducing for the diagonal remote action.  Indeed,
`QU_R=UQ` and the adjoint relation imply that `Q^*Q` commutes with `U_R`;
equivalently both the kernel and its orthogonal complement are invariant
under `U_R` and `U_R^*`.  Hence

```text
P_0U_R^t=U_R^tP_0.                                      (2.3)
```

This covariance is useful but insufficient.  Define

```text
S_nxi=P_top B_n^xi.                                      (2.4)
```

The desired leafwise representatives are `P_0S_nxi`.  One fixed replacement
payload must belong to the intersection of the infinitely many affine
constraints

```text
S_nxi_min=P_0S_nxi,
int B_n^(xi_min)=int B_n^xi,       n in D.                 (2.5)
```

Formula (2.3) handles the outer factor `U_R^x` in (1.4).  It gives no
commutation with

```text
xi -> Delta^*(I tensor U_R^n)xi,                           (2.6)
```

because (2.6) multiplies two unequally shifted inputs before `P_0` is
applied.  A family `xi_n` solving each constraint separately is not legal;
R-788 requires one payload fixed before `d` and `x`.

There are three progressively weaker interpolation statements, none proved:

```text
exact:       (2.5) for every n in D;

uniform:     sup_(n in D)||S_nxi_min-P_0S_nxi||_2 small;

target:      2^(-(d-1))sum_(x in W_(d-1))
             ||S_(C_d-2x)xi_min-P_0S_(C_d-2x)xi||_2^2 ->0.
                                                               (2.7)
```

Even the target version must be compatible with choosing all graph rows,
tails and readers later in the declared triangular chronology.  Ordinary
density of finite tensors gives approximation for each fixed finite
catalogue, but permits the approximant to change with that catalogue.  It
does not produce the one fixed payload demanded in (2.7).

The finite-catalogue statement can in fact be proved exactly at the level
needed for approximation.  Let `T_R` denote the diagonal transformation on
`R`, let `F` be a finite set of endpoint differences, and put

```text
gamma_n=(Id,T_R^n)_*nu,
tau_F=sum_(n in F union -F) gamma_n.                       (2.8)
```

Mixing makes `T_R` aperiodic, so the distinct graphs in (2.8) meet only on
null sets.  Bounded rectangle functions are dense in `L2(tau_F)`.  Hence
any finite compatible target family `g_n in L2(nu)` can be approximated
simultaneously as

```text
B_n^zeta -> g_n,                  n in F union -F,          (2.9)
```

by one bounded finite-projective `zeta`.  If

```text
g_n=U_R^n g_(-n),                                       (2.10)
```

symmetrizing `zeta` preserves the simultaneous approximation.  The targets

```text
g_n=int B_n^xi+P_0P_topB_n^xi                          (2.11)
```

obey (2.10), because the original payload is symmetric and `P_0`, `P_top`
commute with the diagonal action.  Thus every **fixed finite** portion of
(2.5) is approximable by a legal symmetric finite-projective payload.

This positive fact sharpens rather than removes the obstruction: the
approximant furnished from `tau_F` depends on `F`, and its projective norm
need not remain bounded as `F` grows.  Compactness of these interpolants, or
one representative working for the infinite Cantor difference set, is the
missing assertion.  No finite-dimensional or fixed-depth checker can refute
or prove it.

The R-824 Bernoulli augmentation lies in the special easy part of (0.3): its
entire endpoint orbit is killed by the product-cluster top channel, so its
fixed payload can simply be subtracted.  That special direct-sum removal
does not solve the simultaneous interpolation problem for an arbitrary
response-bearing payload.

The use of Bernoulli in that firewall is not essential to the entropy
ledger.  It may be replaced by an independent nontrivial mixing rank-one
zero-entropy transformation, known to be mixing of all finite orders.  Its
separated graph cluster is product at the required arity, while for a fixed
bounded centered pure-top `F`

```text
<U_R^xF,U_R^(C_d-x)F>
 =<F,U_R^(C_d-2x)F> ->0                                (2.12)
```

uniformly over `x in W_(d-1)`, because the minimum endpoint difference
tends to infinity.  The same fixed symmetric endpoint payload therefore has
asymptotic average defect `1/2`.  Product with a zero-entropy hypothetical
branch remains zero entropy.  Exact finite-depth orthogonality is lost, but
the limiting response-invisible ambiguity survives.  This is still only a
conditional augmentation firewall, not a bad graph joining.

---

## 3. Kernel removal leaves strict loss

For a top leaf `h`, set `h_0=P_0h`.  Its least possible response-preserving
defect is

```text
d_min(h)=||h_0||_2^2-||Qh_0||_2^2
        =<h_0,(I-Q^*Q)h_0>.                               (3.1)
```

This is zero precisely when `h_0` belongs to the norm-one spectral subspace
of `Q^*Q`.  Merely removing `ker Q` says only that the spectral measure has
no atom at zero.

Suppose on the closed response-cyclic subspace under consideration

```text
||Qh||_2<=rho||h||_2,             0<rho<1.                 (3.2)
```

Then

```text
||h_0||_2^2>=rho^(-2)||Qh||_2^2,                         (3.3)
```

and subtraction of `||Qh||^2` gives (0.7).  Thus a marked branch with
`||Qh||>=epsilon` has defect at least

```text
(rho^(-2)-1)epsilon^2.                                  (3.4)
```

This lower bound is attained by an ordinary scalar contraction.  It is not
an artifact of an unused kernel.

If `||Q||=1` but one is only approaching a continuous spectral edge, the
defects can tend to zero while the normalized inputs escape weakly.  R-817
shows that a fixed mark on the same low-defect leaves then forces an attained
equality.  Response-minimal compression itself provides neither low defect
nor the fixed marked selection.

R-825 eliminates all independent amplification of (3.2): on `N` product
copies the centered channel is the orthogonal direct sum of
`Q_0^(tensor |S|)` over nonempty copy sectors `S`, so its norm remains
`rho`.  The only operation which changes the statistical experiment is to
reuse one source root in conditionally independent replicas.  Section 4
tests whether an outer mask can make that reuse compatible with proper
faces.

---

## 4. Exact outer masking of a common-root amplifier

Fix integers `k>=2`, odd `M>=1`, and `0<rho<1`.  Let

```text
S_1,...,S_k                    iid fair signs,
X=product_(i=1)^k S_i,
E_1,...,E_M                    iid signs with E E_j=rho,
W_j=XE_j.                                               (4.1)
```

Regard `W=(W_1,...,W_M)` as one grouped role.  The role family is

```text
(S_1,...,S_k,W).                                        (4.2)
```

### Proposition 4.1 (all proper typed faces are product)

Every proper subfamily of (4.2) has the product of its role marginals.

**Proof.**  A subfamily without `W` consists of independent shares.  If it
contains `W` but is proper, at least one share, say `S_i`, is absent.  Given
all retained shares, the missing fair sign makes `X` fair and independent
of those retained shares.  Since the noise vector is independent, the
conditional law of `W` is its unconditional law and is independent of all
retained shares.  `QED`

The full family is nonproduct.  Its full share parity is `X`, and

```text
hat X_M=sign(sum_(j=1)^M W_j)                              (4.3)
```

obeys

```text
P(hat X_M!=X)=P(sum_j E_j<0)->0.                          (4.4)
```

For example Hoeffding's inequality gives an exponential upper bound in
`M rho^2`.  Thus a strict binary observation channel is amplified to an
asymptotically hard decoder while every proper **typed** role face remains
product.

This construction corrects an overly broad informal no-go: common-root
amplification can be hidden algebraically if a complete outer secret-sharing
layer is supplied.  The cost is precisely that layer.

The typed role marginals in (4.2) differ.  Adding independent nonatomic
pads and applying separate measure-space isomorphisms can identify each
with one common standard nonatomic probability space.  Such static local
bijections preserve the proper-product and full-nonproduct statements.
They do not commute with a prescribed transformation, do not identify the
role dynamics, and do not make the joining an off-diagonal cluster of powers
of one automorphism.

### 4.1 Why ordinary padding cannot implement the mask

Start instead from actual common-root replicas and add independent product
pads to every role.  If each padded role is then changed by an invertible
measurable recoding, every old nonproduct proper face remains nonproduct:
apply the inverse recodings and delete the independent pads to recover it.
Equivalently, productness is invariant under rolewise measure-space
isomorphism and product extension.

Therefore a repair must use a noninvertible factor which deletes the old
triple witness.  If a nonzero full signal survives at a fixed replica count,
the retained factor variables have a nonzero full-top dependence while
every proper factor face is product.  They form a new higher-arity
all-proper-product nonproduct joining.  They become a deterministic
perfect-secret factor only if the asymptotically hard common-root decoder is
also retained in the growing/infinite-replica limit; that extra limiting
clause must not be inferred from mere finite nonproductness.

In the explicit construction, the new ingredient is the equivariant
identity one would need at process level:

```text
bold X=product_i bold S_i.                                (4.5)
```

Together with independence of every proper share family, (4.5) is an
equivariant compact-group perfect secret.  An iid sign implementation has
positive entropy and is mixing of all orders.  A nontrivial compact abelian
Haar implementation which is mixing has positive entropy by Rokhlin's
compact-group entropy theorem.  Hence neither gives the required
zero-entropy one-generator branch.

Without a group law, producing a zero-entropy mixing graph realization of
the outer shares is exactly the unrestricted R-487 independent-factor/PID
frontier.  Requiring the same shares to be separated scalar powers adds the
R-823 moving-base origin gate.  The mask therefore moves the hard secret to
a higher-order joining; it does not manufacture it from twofold mixing.

### 4.2 Grouping does not supply one-system origin

Putting all noisy observations into the single role `W` prevents their
internal common-root correlations from appearing as a proper **typed**
face.  In a self-joining theorem that grouped role must nevertheless be one
copy of the same marginal dynamical system as every share role.  A static
probability-space isomorphism is insufficient.  An equivariant isomorphism
would identify a common-root relative power with one system copy and retain
the decoder; no such isomorphism follows from graph convergence.  Its
finite spatialization again compares multiple graph rows over one moving
source root, the R-124/R-812 barrier.

---

## 5. Exact remaining frontier

The compression and amplification ledger is now:

```text
one fixed endpoint payload
 -> endpoint-difference output map O_Q;                         PROVED

bounded finite-projective eta in ker O_Q
 -> exact preservation of every limiting leaf output;          PROVED

one leaf response class Qh
 -> unique least-L2 representative P_0h;                        PROVED

diagonal covariance of P_0
 -> one fixed payload realizes P_0 on every unequal endpoint;   NO ARROW

ordinary finite-tensor density
 -> one fixed target-order interpolant for growing catalogues;  NO ARROW

perfect kernel removal
 -> average Gamma tends to zero;                                FALSE
                                                        strict loss (3.4)

independent Cartesian powers of a strict channel
 -> norm approaches one;                                       FALSE by R-825

common-root replicas
 -> statistical amplification;                                 POSSIBLE

common-root replicas plus outer parity shares
 -> abstract proper-face product amplification;                 PROVED

product padding plus invertible local recoding
 -> deletion of old nonproduct proper triples;                  FALSE

zero-entropy one-T graph realization of the outer shares;       OPEN / R-487,
                                                        R-823 moving-base

response-minimal relative-square saturation;                    OPEN
attained finite-rank decoder contradiction;                     OPEN
universal multiple mixing theorem;                              OPEN
graph-origin counterexample;                                    NONE CLAIMED.
```

The narrow positive route after R-826 is not merely “project away the
kernel.”  It must combine a legal one-payload interpolation with an
origin-sensitive exclusion of strict response spectrum, or bypass both by
the moving-base release already isolated in R-823.  Any outer mask that
really repairs the common-root face ledger imports another full secret and
therefore reaches the same frontier from above.

---

## 6. Frozen provenance

```text
dc855396623ac976adf5126c8a230df57fbad79fb91d4a934ae01e2a47abbc57  sequence_specific_homoclinic_stress_r212.md
a3c1377f4e4dd299f3063f6c9ec6afa654a6fb7e00186d21d1ad20a1bc4e8061  r788_strict_cofinal_two_leaf_product_gate.md
d26fd2360b3e71de0f58c44dc1cd0ce58d8fd20dac100e564fcc1ca39587453e  r791_carre_du_champ_multiplicative_domain_attack.md
fcfab6f79d34274b3ee48f900c4e479c3478f3dc5741dc8b7405e9ccfe85063d  r817_graph_origin_norm_attainment_attack.md
2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237  r823_attained_graph_decoder_reroot_attack.md
4ede947307a1ec5073ae8861740c0748c813bd28f6922bcd9f93e3310c4c870e  r824_marked_average_gamma_saturation_attack.md
eae0bece4cbd5066ea3fa1c6a0d4aecd5703ad9b666fb022f5671aa6f8e4f349  r825_strict_channel_amplification_attack.md
```
