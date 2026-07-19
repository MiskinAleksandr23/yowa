# R-750: Two-arm flat-energy retention and the conditional automatic diagonal theorem

## 0. Verdict

R-749 constructs a positive **grouped**, finite-label, marked scalar
coefficient and defines its concrete interleaved AFS scalar without choosing
a matrix factorization.  The grouped atom features give a licensed map

```text
A_d^g:C^(N_d) -> C^m,
e_d=N_d^(-1/2)(1,...,1).                            (0.1)
```

The physical interleaved scalar is bilinear, but a polarization of it may
require an auxiliary coupling Hilbert space `H_d` of growing dimension.  In
general one may write

```text
E_d^g=||A_d^g e_d||_2^2
      -N_d^(-1)||A_d^g||_HS^2,

A_d^L,A_d^R:C^(N_d) -> H_d,

E_d^int=Re[<A_d^L e_d,A_d^R e_d>_(H_d)
      -N_d^(-1)<A_d^L,A_d^R>_(HS)].                (0.2)
```

Here (0.2) is conditional only on the chosen factorization representing the
actual finite polarized scalar; it makes no rank or atom-feature claim about
`H_d`.  Replacing the two arms by one `A_d^int`, or identifying `H_d` with
the grouped `C^m`, is not licensed.  The two readers have distinct histories
after the first exchange `b_1 <-> a_2`.

This exposes an earlier provenance gate:

```text
G_feat:
there are one H_d, an isometric embedding iota_d:C^m->H_d, and compatible
iota_dA_d^g,A_d^L,A_d^R:C^(N_d)->H_d; the two physical arms factor the
actual word kernel B_d(u,w) entrywise as in (1.5), iota_d preserves the
canonical grouped metric, and every map is a literal bounded-reader payload
feature with reader energy O(m_d), m_d=o(N_d), and uniformly bounded word
Gram.                                                                      (0.3)
```

R-749 proves the grouped finite-label factorization, not `G_feat` for the
interleaved scalar.  An arbitrary algebraic polarization can have growing
rank and does not imply (0.3).

Conditional on `G_feat`, Bessel's inequality gives

```text
N_d^(-1)||A_d^g||_HS^2=o(1),
N_d^(-1)|<A_d^L,A_d^R>_HS|=o(1).                  (0.4)
```

The same compatible factorization makes the normalized Hilbert--Schmidt
differences from `iota_dA_d^g` also `o(1)`.  At a common finite one-`T`
realization the required uniform Gram bound follows after adding one legal,
summable cross-Gram requirement to the recursive scale choice.  Neither
R-730 gap multiplicity nor R-742 additive energy is needed after `G_feat`
has been supplied.

Conditional on `G_feat`, the AFS inequality reduces to the one-sided
**two-arm flat-energy retention** estimate

```text
Re <A_d^L e_d,A_d^R e_d>_(H_d)
 >=||A_d^g e_d||_2^2-o(1).                         (cross-FER)
```

Without `G_feat`, the original concrete scalar AFS target of R-749 remains
well-defined and open; the diagonal reduction above is unavailable.  Under
`G_feat`, `cross-FER` is equivalent up to `o(1)` to AFS.  A positive lower
limit of the left-right flat cross response then already gives a positive
physical coefficient.

There is a tempting conditional common-label shortcut.  If one first
grants that the two physical arms carry the **same** hidden label and the
same conditional response as the grouped factor-relative square, then the
cross response is exactly the grouped squared norm.  This is a valid
conditional lemma, proved below.  Its hypothesis is precisely what is absent
after interleaving: R-749's label is a nonlinear function of the completed
whole-depth flat, and no registered unweighted one-`T` graph construction
transports that label diagonally through `b_1 <-> a_2`.

An exact Bernoulli majority model has a binary self-generated label on each
synchronized block, a rank-two conditional expectation, a rank-one centered
grouped feature matrix, the R-730 word times and the R-742 Bernoulli energy
ledger.  After rectangular exposure there is no shared diagonal label: the
cross response vanishes while the grouped flat response tends to `2/pi`.
This is a mandatory implication stress.  It is not a literal R-425
interleaving, not a counterexample to AFS, and not a counterexample to
multiple mixing.

The frontier after this report is

```text
physical interleaved scalar -> bounded common feature provenance; G_feat OPEN
G_feat -> HS/diagonal dilution;                                  PROVED
shared hidden label after physical interleaving;                  NOT GIVEN
G_feat + two-arm flat cross-energy retention;                     G_cross-FER OPEN
direct moving-label grouped-to-interleaved transport;             G_AFS OPEN
same-sequence interleaved graph coefficient;                      G_graph+chron OPEN
normalized edge splitting;                                       G_split OPEN.
```

No theorem or counterexample for the Rokhlin multiple-mixing problem is
claimed.

---

## 1. A physical bilinear factorization has two arms

Let `K` be the payload Hilbert space and let

```text
X_1,...,X_N in K,
J_N:C^N -> K,              J_N delta_w=X_w,
G_N=J_N^*J_N.                                       (1.1)
```

For a finite measurable partition `{B_gamma:gamma in Gamma}`, put
`p_gamma=mu(B_gamma)>0`.  With conditional means as in R-749, define

```text
z_w=(sqrt(p_gamma) E(X_w|B_gamma))_gamma,
A_N delta_w=z_w.                                    (1.2)
```

If `e_N=N^(-1/2)1`, then

```text
A_Ne_N=(sqrt(p_gamma)E(v_N|B_gamma))_gamma,
v_N=N^(-1/2)sum_wX_w.                               (1.3)
```

Thus the grouped total response and its averaged word diagonal are

```text
T_N^g=||A_N^g e_N||_2^2,
D_N^g=N^(-1)||A_N^g||_HS^2,
E_N^g=T_N^g-D_N^g.                                  (1.4)
```

For the physical interleaved marked scalar, let `B_N=(B_N(u,w))` be its
finite polarized word kernel.  A Hilbert factorization representing this
kernel means

```text
B_N(u,w)=<A_N^L delta_u,A_N^R delta_w>_(H_N),
A_N^L,A_N^R:C^N -> H_N.                             (1.5)
```

Every finite kernel has some such algebraic factorization, but its space
`H_N` may have rank comparable to `N`, and its vectors need not be atom
features.  For any factorization which actually represents `B_N`, the
physical quantities are

```text
T_N^int=<A_N^L e_N,A_N^R e_N>,
D_N^int=N^(-1)<A_N^L,A_N^R>_HS,
E_N^int=Re(T_N^int-D_N^int).                        (1.6)
```

The real part is necessary because the polarized marked coefficient may be
complex.  Neither `T_N^int` nor `D_N^int` is individually positive.  The
scalar values in (1.6) depend only on `B_N`, but sidewise Hilbert--Schmidt
bounds do not follow from the existence of an arbitrary factorization.  A
single-matrix notation would silently assert an equality of the two arm
histories which is not present in R-425 or R-749.

`G_feat` asserts substantially more than (1.5): it asks for a compatible
factorization of the **actual** `B_N` in which both arms arise from literal
bounded analysis readers applied to the word payload family, with total
reader energy `m_N=o(N)` and a uniform payload Gram bound.  It is an open
physical provenance assertion.  R-749's finite label supplies (1.2) only
for the grouped coefficient.

The compatible isometric embedding in `G_feat` makes the stronger two-arm
vector comparison well typed:

```text
||(A_d^L-iota_dA_d^g)e_d||_2
 +||(A_d^R-iota_dA_d^g)e_d||_2=o(1)                (1.7)
```

would certainly preserve the total response, but it is not the minimal
scalar requirement.  Neither `G_feat` nor its embedding `iota_d` is being
inferred from a general polarization.  Sections 2 and 3 isolate the
conditional theorem from that open provenance input.

---

## 2. Atom features factor through a bounded analysis operator

Put

```text
h_gamma=1_(B_gamma)/sqrt(p_gamma),
C:K -> C^Gamma,           (Cf)_gamma=<f,h_gamma>.   (2.1)
```

The functions `h_gamma` are orthonormal.  Therefore

```text
A_N=CJ_N,
C^*C=P_Gamma,                                      (2.2)
```

where `P_Gamma` is conditional expectation onto the atom-constant space.

### Proposition 2.1 (finite-rank atom-feature bound)

If `m=|Gamma|`, then

```text
||A_N||_HS^2
 =tr(P_Gamma J_NJ_N^*)
 <=m||G_N||_op.                                    (2.3)
```

#### Proof

The first identity follows from (2.2) and cyclicity of the finite trace.
The positive operator `J_NJ_N^*` has operator norm
`||J_N^*J_N||_op=||G_N||_op`.  Since `P_Gamma` is a rank-at-most-`m`
orthogonal projection,

```text
tr(P_Gamma J_NJ_N^*)
 <=||J_NJ_N^*||_op tr(P_Gamma)
 <=m||G_N||_op.                                    (2.4)
```

This proves the claim.  Deleting atoms replaces `P_Gamma` by a
subprojection and cannot worsen the estimate.  QED.

The nearby finite-graph version need not have exactly normalized indicator
readers.  Let the retained readers be `h_(gamma,N)^#` and define

```text
C_N^#f=(<f,h_(gamma,N)^#>)_gamma.
```

If

```text
sum_gamma||h_(gamma,N)^#||_2^2<=C_atom,             (2.5)
```

then the same trace argument gives

```text
||C_N^#J_N||_HS^2
 <=C_atom||G_N||_op.                               (2.6)
```

R-749 first fixes the finite label catalogue, then deletes atoms below a
fixed threshold `delta`.  Its continuity-set readers are consequently a
fixed finite `L2`-bounded catalogue, so (2.5) holds uniformly.  Exact
equality of the grouped, left-arm and right-arm atom masses is not needed
for the sidewise Hilbert--Schmidt conclusion.

### 2.1 Completed hierarchy

For the completed persistent word payloads, R-747 gives

```text
<X_u,X_w>=1_(u=w)||q||_2^2.                         (2.7)
```

Hence `G_N=||q||_2^2 I_N`.  Proposition 2.1 yields, separately for every
literal finite atom-feature reader,

```text
||A_N^alpha||_HS^2<=m||q||_2^2,
alpha in {g,L,R}.                                   (2.8)
```

This is exactly the finite-rank diagonal dilution used on the grouped side
of R-749.  It applies sidewise, not by identifying the two arms.

### 2.2 A legal uniform finite-stage Gram bound

The same estimate can be installed before completion, on one common
finite one-`T` realization.  At depth `d`, write the recursively chosen word
payloads as

```text
S_(d-1)={s_u:u in [r]^(d-1)},       n=N_(d-1),
X_(a,u)=U^(p_a(m_d)+s_u)q.                          (2.9)
```

The depth-`d` Gram matrix has `r` diagonal blocks equal to `G_(d-1)`.  If
`a!=b`, the entries of its `(a,b)` block are

```text
<q,U^(p_b(m_d)-p_a(m_d)+s_v-s_u)q>.                (2.10)
```

After the lower stage is frozen, the set of differences `s_v-s_u` is
finite.  Pairwise separation makes every exponent in (2.10) escape as the
new row parameter grows.  Mixing therefore permits adding the finite
requirements

```text
max_(a!=b,u,v)|(2.10)|<=eta_d/n,                    (2.11)
```

where `sum_d eta_d<infinity`.  This is compatible with the existing R-730
joining-catalogue and gap-separation requirements: it is only one more
finite condition imposed after the previous stage is fixed.

Every off-diagonal `n x n` block then has operator norm at most `eta_d`.
The block Schur estimate gives

```text
||G_d||_op
 <=||G_(d-1)||_op+(r-1)eta_d.                      (2.12)
```

Consequently

```text
sup_d||G_d||_op<=C_q<infinity.                      (2.13)
```

The same recursive choice handles a fixed finite catalogue of centered
payloads by imposing all finitely many cross-Gram estimates in (2.11).
Centering is essential here: it is what lets twofold mixing send each
cross entry to zero.  No uniform Rajchman rate is assumed.

### Theorem 2.2 (automatic two-arm diagonal dilution)

Assume `G_feat`.  Thus, after writing
`widetilde(A)_d^g=iota_dA_d^g`, the three compatible maps into the common
coupling space `H_d` have literal factorizations

```text
widetilde(A)_d^g=C_d^gJ_d^g,
A_d^L=C_d^LJ_d^L,             A_d^R=C_d^RJ_d^R,
||C_d^alpha||_HS^2<=C_atom,                         (2.14)
```

factor the actual interleaved word kernel entrywise as in (1.5), preserve
the canonical grouped metric, and have word synthesis maps satisfying the
uniform Gram bound (2.13).  For a fixed retained catalogue,

```text
||widetilde(A)_d^g||_HS+||A_d^L||_HS+||A_d^R||_HS=O(1), (2.15)

N_d^(-1/2)(||A_d^L-widetilde(A)_d^g||_HS
           +||A_d^R-widetilde(A)_d^g||_HS)=o(1),   (2.16)

D_d^g=o(1),               |D_d^int|=o(1).          (2.17)
```

More generally, if `C_atom=O(m_d)` with `m_d=o(N_d)`, then (2.15) is
replaced by `O(sqrt(m_d))`, while (2.16)-(2.17) still hold.

#### Proof

Equations (2.6) and (2.13), applied in an orthonormal basis of `H_d`, give
(2.15), or `O(sqrt(m_d))` in the growing regime.  The isometry `iota_d` and
the triangle inequality give (2.16).  Finally,

```text
D_d^g=N_d^(-1)||A_d^g||_HS^2=O(m_d/N_d),

|D_d^int|
 <=N_d^(-1)||A_d^L||_HS||A_d^R||_HS
 =O(m_d/N_d)                                      (2.18)
```

by Hilbert--Schmidt Cauchy--Schwarz.  QED.

The `G_feat` hypothesis matters.  An arbitrary factorization of the physical
kernel (1.5) need not satisfy (2.14), need not have reader energy
`O(m_d)=o(N_d)`, and need not carry the canonical grouped `C^m` with the
same metric.  Theorem 2.2 does not manufacture those facts.  Establishing
them for the actual interleaved scalar is an earlier open
chronology/provenance gate, not a trace estimate.

---

## 3. Conditional on G_feat, cross-FER is the remaining scalar gate

Assume `G_feat`, so Theorem 2.2 applies to the physical factorization.
From (1.4) and (1.6), exactly

```text
E_d^int-E_d^g
 =Re<A_d^L e_d,A_d^R e_d>-||A_d^g e_d||_2^2
  -Re D_d^int+D_d^g.                               (3.1)
```

Theorem 2.2 makes the last two terms `o(1)`.  Hence, conditional on
`G_feat`,

```text
E_d^int>=E_d^g-o(1)
```

is equivalent to

```text
Re<A_d^L e_d,A_d^R e_d>
 >=||A_d^g e_d||_2^2-o(1).                         (3.2)
```

This is `cross-FER`.  It is weaker than separately proving

```text
||(A_d^L-widetilde(A)_d^g)e_d||_2
 +||(A_d^R-widetilde(A)_d^g)e_d||_2=o(1),          (3.3)
```

because the two arm readers need not converge individually to the grouped
reader.  Only their real cross response has to survive.

R-749 already supplies, after fixing small `epsilon,delta`, a grouped lower
frame `E_d^g>=c_*>0` for all large depths.  Thus the still weaker condition

```text
liminf_d Re<A_d^L e_d,A_d^R e_d>>0                 (3.4)
```

would be enough to obtain a positive physical coefficient, because
`D_d^int=o(1)` is then already available; comparison with the exact grouped
value is unnecessary.  Condition (3.4) is the minimal positive
cross-response gate **after `G_feat`**.

Without `G_feat`, the concrete R-749 AFS scalar remains the primary open
target.  Equations (3.1)-(3.4) are still algebraically meaningful for any
factorization representing its kernel, but no theorem here makes
`D_d^int=o(1)`, so positive flat cross response alone would not finish the
scalar estimate.

### 3.1 The conditional common-label shortcut

There is one exact way to make (3.2) tautological, but it must be typed as a
conditional one-arm marginal statement.  Let `zeta` be a probability law on

```text
Z times Y^0 times Y^1,
```

let `{B_gamma}` be a finite partition of the proposed common label space
`Z`, and put `p_gamma=(zeta_Z)(B_gamma)>0`.  For one-arm payloads `F_w`,
define

```text
(A^epsilon delta_w)_gamma
 =p_gamma^(-1/2)
   int 1_(B_gamma)(z)F_w(y^epsilon) dzeta,
epsilon in {0,1}.                                   (3.5)
```

This is the same as
`sqrt(p_gamma)E(F_w(y^epsilon)|B_gamma)`.  Suppose the two marked one-arm
marginals genuinely agree with the grouped marked marginal `theta`:

```text
(z,y^0)_*zeta=(z,y^1)_*zeta=theta.                  (3.6)
```

Let `A^g` be the feature matrix obtained from `theta`.

#### Lemma 3.1 (common-label one-arm shortcut)

Under (3.5)-(3.6),

```text
A^L=A^R=A^g                                         (3.7)
```

entry by entry.  Consequently

```text
Re<A^L e_N,A^R e_N>=||A^g e_N||_2^2.               (3.8)
```

##### Proof

Every entry in (3.5) is the integral of a function depending only on the
marked one-arm pair `(z,y^epsilon)`.  Equality of the two marked marginals
with `theta` therefore identifies each entry with the corresponding grouped
entry.  Equation (3.8) follows.  QED.

If this common-label law represents the **actual physical interleaved
kernel**, it also supplies `G_feat` with `H_d=C^m`, the canonical grouped
embedding, and fixed reader energy.  Thus it closes both the feature-
provenance and cross-energy gates at once.  The conditional clause is
essential.

An approximate flat-only version is also valid.  If the three response
vectors

```text
A_d^L e_d,
A_d^g e_d,
A_d^R e_d                                           (3.9)
```

agree up to `o(1)` and their norms are bounded, then (3.8) holds up to
`o(1)`.  This weaker conclusion does not identify the word columns, but it
is already enough for cross-FER.

The full-label grouped probability law of R-749 has exactly the shared
hidden-label form

```text
nu_d(dz)kappa_z(dy^0)kappa_z(dy^1).                 (3.10)
```

Thus Lemma 3.1 is valid **inside that grouped post-completion law**.

It is not a graph-realization theorem.  The physical interleaved row carries
only the original source and its ordered powers.  R-749's label is computed
from the completed moving flat and is retained as a marked test; it has not
been compiled into a common hidden coordinate of an unweighted row.  After
`b_1 <-> a_2`, the left and right marked tests have different graph
histories.  No registered identity constructs `zeta` with (3.6).

Three possible label placements make the gap explicit.

1. Keeping the completed grouped label on both arms retains (3.10), but it
   does not construct the remote-only interleaved graph row.
2. Building one completed label separately on each arm gives two one-arm
   marginals, but no common label coordinate; their coupling and hence their
   cross response remain undetermined.
3. Freezing a common label before the future suffix moves is lawful on the
   canonical R-749 prefix face, but its exact retained energy is only

```text
||E(v_d|A_(1,d))||_2^2=r^(1-d)||q||_2^2 ->0.        (3.11)
```

There is also an algebraic provenance warning.  A finite-stage scalar polarization
may be factored as

```text
B_(u,w)=<l_u,r_w>_H.                                (3.12)
```

Nothing in this identity makes `H=C^m`, makes its factors the conditional
features (3.5), or bounds its dimension by the number of grouped atoms.  A
moving suffix can turn one scalar atom test into a high-rank operator.
Therefore the finite-rank estimate of Section 2 and the common-label lemma
must both remain conditional on literal feature provenance.  Invoking them
for an arbitrary polarization would assume the missing chronology bridge.

### 3.2 Why norm retention on each arm is still insufficient

Even lower bounds on `||A_d^Le_d||_2` and `||A_d^Re_d||_2` do not determine
their cross response.  Polarization gives

```text
Re<A_d^Le_d,A_d^Re_d>
 =1/2(||A_d^Le_d||_2^2+||A_d^Re_d||_2^2
      -||(A_d^L-A_d^R)e_d||_2^2).                  (3.13)
```

The relative phase or distance of the two moving readers is an independent
piece of information.  A proof via separate arm energies therefore still
needs a cross-cohesion estimate.  Formula (3.2) states that requirement
without demanding more vector control than the coefficient uses.

---

## 4. Existing chronology identities do not supply the shared label

The common-label lemma identifies the precise attractive shortcut, so it is
important to audit whether earlier physical symmetries already provide its
hypothesis.  They do not.

### 4.1 R-726 gives an opposite-order transpose

At depth two, let `M` be the outer ordinary index and `N` the inner one.
For the two mixed replica histories, R-726 proves the finite identity

```text
Theta_01(M,N)=transpose_*Theta_10(N,M).              (4.1)
```

If `I_N` and `O_M` denote the inner and outer limiting operations, the
licensed consequence has the schematic type

```text
O_M I_N[01-left]
 =transpose_* I_N O_M[10-right].                    (4.2)
```

It is not

```text
O_M I_N[01-left]
 =transpose_* O_M I_N[10-right].                    (4.3)
```

The latter exchanges two moving limits.  A common label on the two
same-order arms would require exactly the missing passage from (4.2) to
(4.3), together with compatibility of the nonlinear marked test.  Finite
commutativity of the raw integer sums proves (4.1), not that passage.

### 4.2 The known symmetry and positivity scopes are too small

R-438 commutes axes only for its axis-invariant, unfiltered complete-grid
tensors.  The R-749 object contains the moving label projection and the
off-word mask.  It is not one of those tensors, so the R-438 exception does
not exchange its histories.

R-512 protects positivity across the oldest innermost complete-arm plane.
R-519 supplies a nonnegative completion of the relevant arm form.  Those
results give at most

```text
Re<x_d,P_d^arm x_d> >=0,                            (4.4)
```

and R-519 explicitly allows this protected flat energy to tend to zero.
They provide neither (3.4) nor a common-label identification.  Positivity
cannot replace a quantitative lower frame.

Likewise, choosing a symmetric finite row or a diagonal subsequence does
not commute the two nested limits.  The literal choice `M=N` also creates
sum collisions

```text
q_i(M)+q_j(M)=q_j(M)+q_i(M),                        (4.5)
```

so nominally distinct depth-two cells need not be separated.  A diagonal
subsequence with distinct scales constructs a simultaneous cluster; it
does not identify the two registered ordered iterated limits.

### 4.3 Exact order-of-limits Hilbert stress

The missing information is visible in a two-dimensional stress.  Let
`e_0,e_1` be orthonormal and, for `M!=N`, put

```text
x_(M,N)=e_0 if N>M,          x_(M,N)=e_1 if N<M,
y_(M,N)=x_(N,M).                                     (4.6)
```

Then

```text
y_(M,N)=x_(N,M),
||x_(M,N)||=||y_(M,N)||=1.                           (4.7)
```

Thus finite arm-swap/opposite-order covariance is exact.  Nevertheless,

```text
lim_(M->infinity)lim_(N->infinity)x_(M,N)=e_0,
lim_(M->infinity)lim_(N->infinity)y_(M,N)=e_1,       (4.8)
```

so the real inner product of the same-order nested limits is zero.

Turn this into rank-one feature matrices by making every one of `K` columns
equal to `x_(M,N)/sqrt(K)` on the left and `y_(M,N)/sqrt(K)` on the right.
For `e_K=K^(-1/2)1`,

```text
A^L_(M,N)e_K=x_(M,N),       A^R_(M,N)e_K=y_(M,N),
||A^L_(M,N)||_HS=||A^R_(M,N)||_HS=1.                (4.9)
```

Hence the normalized Hilbert--Schmidt diagonals vanish while both arm flat
norms stay one, the global involution is exact, and the same-order cross
response can still be zero.  This is an abstract nested-limit stress, not a
one-`T` graph construction.  It proves that arm-swap covariance, equal side
norms, rank one and diagonal dilution do not logically imply cross-FER.

The failure in (4.6)-(4.9) is exactly the absence of a same-order
common-label one-arm marginal identity.  Therefore there are two honest
ways forward:

1. prove a physical common-label one-arm realization, after which (3.7)
   closes cross-FER immediately; or
2. bypass such a realization and prove the positive cross response (3.4)
   directly from the actual same-sequence histories.

---

## 5. R-730 and R-742 control the wrong geometry

R-730 proves the sharp exact gap multiplicity bound

```text
M_d(g)<=N_d.                                         (5.1)
```

This is consistent with an order-one flat response.  A unit reader aligned
with the normalized flat has coefficients of order `N_d^(-1/2)` in all
`N_d` orthogonal word directions.  Its word diagonal is `O(N_d^(-1))`,
while its total flat response is order one.  Such a reader is necessarily
spread over `Omega(N_d)` gap types, exactly as (5.1) allows.

R-742 estimates a matched **linear** reverse polynomial through the identity

```text
F_d=sqrt(N_d)A_d^*f,                                 (5.2)
```

with one fixed bounded spectral density.  The R-749 atom label is a
nonlinear function of the whole moving flat.  No registered identity puts
that reader in the matched reverse-polynomial class (5.2).  The additive
energy estimate can therefore control the underlying linear word family
while saying nothing about the two nonlinear flat readers in (3.2).

Theorem 2.2 explains why these combinatorial tools are also unnecessary for
the diagonal half: finite-rank Bessel control already proves it.  What they
do not prove is the surviving flat cross response.

---

## 6. Mandatory Bernoulli majority stress

Fix an odd arity `r` and one recursively separated R-730 word-time set

```text
S_d={s_w:w in [r]^d},             N=r^d.             (6.1)
```

On the two-sided fair Bernoulli shift let `f(x)=x_0 in {-1,1}`.  Choose
translations `h_j` so that, at the depth under consideration, the finite
sets `h_j+S_d` are pairwise disjoint.  Put

```text
X_(w,j)=U^(h_j+s_w)f,
V_j=N^(-1/2)sum_wX_(w,j),
L_j=sign(V_j),
P_j=E(.|sigma(L_j)).                                (6.2)
```

The variables `X_(w,j)` are independent signs.  Since `N` is odd, `L_j`
has two atoms of mass exactly `1/2`; `P_j` has rank two.  Permutation
symmetry gives

```text
P_jX_(w,j)=beta_N L_j,
beta_N=E|sum_wX_(w,j)|/N=c_N/sqrt(N),
c_N ->sqrt(2/pi).                                   (6.3)
```

Indeed, summing the common value of `E(X_(w,j)L_j)` over `w` gives
`E|sum_wX_(w,j)|`.

For the two atom rows, every grouped centered feature column is

```text
z_w=2^(-1/2)(beta_N,-beta_N).                       (6.4)
```

Thus the centered feature matrix is rank one and

```text
||A^(j,j)e_N||_2=c_N,
||A^(j,j)||_HS=c_N,
N^(-1)||A^(j,j)||_HS^2=c_N^2/N.                    (6.5)
```

If `k!=j`, the label block and payload block are independent and the
payload is centered, so

```text
P_jX_(w,k)=0,
A^(j,k)=0.                                          (6.6)
```

Use the synchronized matrix `A^g=A^(j,j)` on the grouped side.  In the
rectangular local type, let both arms expose payload blocks independent of
their moving labels, so

```text
A^L=A^R=0.                                          (6.7)
```

Then

```text
Re<A^Le_N,A^Re_N>=0,
||A^ge_N||_2^2=c_N^2 ->2/pi,                        (6.8)

||(A^L-A^g)e_N||_2=||(A^R-A^g)e_N||_2=c_N,
N^(-1/2)||A^alpha-A^g||_HS=c_N/sqrt(N)->0
                                  (alpha=L,R).      (6.9)
```

The grouped coefficient is entirely off-word:

```text
E_N^g
 =||A^ge_N||_2^2-N^(-1)||A^g||_HS^2
 =c_N^2(1-1/N)
 =N^(-1)sum_(u!=w)<P_jX_(u,j),P_jX_(w,j)>.          (6.10)
```

The diagonal-to-rectangular failure is also exact.  For this stress only,
put `A^L_(j,k)=A^R_(j,k)=A^(j,k)`.  Then

```text
J^(-1)sum_(j<=J)||A^(j,j)e_N||_2^2=c_N^2,

J^(-2)sum_(j,k<=J)
 Re<A^(j,k)e_N,A^(j,k)e_N>=c_N^2/J.                (6.11)
```

There is a second, equivalent way to see the common-label provenance gap.
For `j!=k`, the two synchronized marked one-arm pairs

```text
(L_j,(X_(w,j))_w),          (L_k,(X_(w,k))_w)       (6.12)
```

have identical laws.  After separately identifying the two abstract label
alphabets with `{-1,1}`, their numerical two-row feature matrices are
identical.  On the actual common Bernoulli source, however, their flat
response functions are `c_NL_j` and `c_NL_k`, so

```text
<c_NL_j,c_NL_k>=c_N^2 E(L_jL_k)=0.                 (6.13)
```

Identical marked **marginal** laws therefore do not produce the diagonal
common-label coupling of Lemma 3.1.  Taking the Euclidean inner product of
the two separately coordinatized numerical matrices would silently insert
that coupling.  The actual two-arm factorization must retain the coupling
space, or equivalently the common ambient `L2` response functions.  This is
why a finite polarization and two matching marginal catalogues do not by
themselves license cross-FER.

The model simultaneously has

1. one all-orders-mixing Bernoulli transformation and literal powers of one
   bounded generator;
2. the exact R-730 word times, hence their registered gap-multiplicity
   ledger;
3. the R-742 Bernoulli additive-energy ledger for the underlying matched
   linear polynomial;
4. no rare atoms, a self-generated binary label, a rank-two conditional
   expectation and a rank-one centered feature matrix; and
5. an `O(N^(-1))` word diagonal with order-one synchronized response.

The scope restriction is essential.  Equations (6.6)-(6.11) define a local
rectangular chronology type.  They do **not** identify the actual R-425
first exchange with that type.  Such an identification would itself be the
missing origin/chronology theorem.  Since the Bernoulli shift mixes of all
orders, this construction is neither an AFS counterexample nor a Rokhlin
counterexample.  It only rules out deriving cross-FER from the listed soft
inputs without additional graph-history information.

---

## 7. Exact handoff

Conditional on `G_feat`, R-750 removes the Hilbert--Schmidt half of the
R-749 swap seminorm: the word diagonal on each arm is automatically `o(1)`,
including at one common finite one-`T` realization after the summable Gram
choice.  Without `G_feat`, this reduction is unavailable and the direct
concrete scalar AFS inequality of R-749 remains open in its original form.

After `G_feat`, what remains at this bridge is one flat scalar:

```text
Re<A_d^Le_d,A_d^Re_d>.                              (7.1)
```

Conditional on `G_feat`, the strongest convenient target is cross-FER
(3.2), and the weakest target needed for a positive coefficient is (3.4).
A genuine physical common-label one-arm realization would establish
`G_feat` and prove the stronger target exactly, but no such realization
survives the current provenance audit.  R-726 relates only opposite nested
orders; R-438 does not apply to the marked word-masked object; R-512/R-519
positivity has no nondecaying flat lower frame; and the two stresses above
show that diagonal dilution, rank, equal side norms and finite swap
covariance are insufficient.

Either a direct AFS proof, or `G_feat` together with a successful cross-FER
lemma, would close only the R-749 scalar transport route inside
`G_graph+chron`.  One would still have to place every retained marked
summand on a common unweighted proper-face interleaved row in the original
source, and then cross the separate normalized edge-splitting gate
`G_split`.  R-750 claims neither of those steps.

```text
physical scalar -> compatible bounded feature provenance; G_feat OPEN
G_feat -> sidewise HS/diagonal dilution;                  PROVED
finite-stage uniform Gram choice after G_feat;            PROVED
common-label shortcut, conditional on physical provenance; PROVED
physical common-label provenance;                         OPEN
G_feat + positive two-arm flat cross response;            G_cross-FER OPEN
direct grouped-to-interleaved scalar transport;            G_AFS OPEN
same-sequence interleaved graph chronology;                G_graph+chron OPEN
normalized pair-flat entrance;                           G_split OPEN.
```

The classical theorem therefore remains open.
