# R-319 — Stationary Gibbs operators versus copied all-depth recursion

## 0. Scope and exact outcome

Let `r=s+1>=3` be a least possibly failed order.  At hierarchy level `d`,
write

```text
C_(d,i):L2(Omega_d,eta_d)->L2(Omega_d,eta_d)^(tensor s),
P_(d,i)=C_(d,i)^*C_(d,i)                              (0.1)
```

for the target-to-complement channel and its posterior square in target
orientation `i`.  R-306 asks whether the same-sequence all-depth recursion
can be represented by powers of one fixed heat-bath or cyclic-projection
operator.  This note carries that construction as far as the exact
identities permit.

There is a canonical positive construction, but it exposes rather than
removes the missing step.

1. On the target marginal, the random-scan heat bath is the lazy posterior

   ```text
   L_(d,i)=((r-1)I+P_(d,i))/r.                        (0.2)
   ```

   It is exactly the compression of the full `r`-role Gibbs sampler to the
   target coordinate.  Its fixed algebra is the deterministic common factor
   of the target and one complementary coalition.
2. The genuine zero-face identities imply

   ```text
   L_(d,i)J_(d,a)=J_(d,a)L_(d-1,i)                   (0.3)
   ```

   for every outer face.  Along any chosen face chain, the operators in
   (0.2) therefore glue to one positive self-adjoint Markov operator
   `L_(infinity,i)` on the inverse-limit probability space.
3. Powers of this canonical operator do not realize the depth recursion:

   ```text
   L_infinity^n iota_0 f=iota_0 L_(0,i)^n f,         (0.4)
   ```

   whereas copying the one-step response to depth `n` gives

   ```text
   iota_n J_(0,n)L_(0,i)f=iota_0L_(0,i)f.            (0.5)
   ```

   Thus (0.4) iterates a soft singular value and (0.5) copies it once.
4. This mismatch is quantitatively equivalent to the desired endpoint:

   ```text
   r^2(L^2-L)=(P-I)(P+(r-1)I).                       (0.6)
   ```

   Since `P+(r-1)I` is invertible, identifying even the depth-two copied
   update with the second power on a vector forces `Pf=f`.  That vector is
   deterministically measurable from one complementary coalition.  An
   asymptotic identification has the same conclusion by the spectral
   theorem.
5. A graded forward-shift construction can make powers traverse the depth
   labels, but it is not a heat bath: a nonzero pure forward shift cannot be
   self-adjoint, and it has no probability-stationary level law.  Symmetric
   or cyclic-projection completion introduces backtracking and returns to
   the Gibbs-boundary theorem of R-306.
6. Neither the R-292 internal factor circuit nor returned-source maps give
   the missing target--complement commuting square.  The former is defined
   under the internal law `kappa`, while `P_(d,i)` uses the external cluster
   law.  The latter are stagewise inverse hyperpowers; they do not compare
   the target and complementary conditional-expectation projections.
7. There is a quantified stress inside one fixed zero-entropy mixing
   Gaussian automorphism.  It has a projective tower of invariant factors,
   one fixed time action, exact covariance and returns for every power, and
   an R-292-type internal Gaussian factor circuit.  Nevertheless its two
   conditional projections have

   ```text
   ||[E,F]||>=rho sqrt(1-rho^2),
   (EFE)^2-EFE=-rho^2(1-rho^2)
   ```

   on an explicit first-chaos vector.  Every level copies the same soft
   angle, while powers of one fixed heat bath attenuate it.

The stress is not a same-row off-diagonal hierarchy and is not a
counterexample to multiple mixing.  It proves that one fixed `T`, zero
entropy, exact returned powers, invariant factor circuits, projective
consistency, and operator covariance do not imply the needed commuting
square.  The remaining possible source is the full singular off-diagonal
origin itself.  A stationary-power representation of that origin would
already prove the finite one-line multiplicative-domain descent.

---

## 1. One-level projection ledger

Let `eta` be a joining of `r` probability spaces with every proper role
marginal equal to product.  Work in `L2(eta)`.  Let

```text
I_i:L2(X_i,mu_i)->L2(eta)                            (1.1)
```

be target-coordinate pullback, and let

```text
E_i=E_eta(.|F_(-i))                                  (1.2)
```

be conditional expectation onto all roles except `i`.  The target channel
and posterior square are

```text
C_i=E_i I_i,
P_i=C_i^*C_i=I_i^*E_iI_i.                           (1.3)
```

The equalities use that `E_i` is an orthogonal projection.  Thus `P_i` is a
positive self-adjoint Markov contraction on `L2(mu_i)`.

### Proposition 1.1 (the target marginal of random-scan Gibbs)

Let

```text
H=(1/r)sum_(k=0)^(r-1)E_k                            (1.4)
```

be the full random-scan heat bath.  Then

```text
I_i^*HI_i=((r-1)I+P_i)/r=:L_i.                       (1.5)
```

The operator `L_i` is positive, self-adjoint, Markov, and

```text
<f,(I-L_i)f>
 =(1/r)(||f||_2^2-||C_if||_2^2)
 =(1/r)||I_if-E_iI_if||_2^2.                         (1.6)
```

#### Proof

If `k!=i`, the target coordinate `x_i` belongs to the complement of role
`k`; hence `E_kI_if=I_if` and `I_i^*E_kI_i=I`.  For `k=i`, (1.3) gives
`I_i^*E_iI_i=P_i`.  Averaging proves (1.5).  Formula (1.6) follows from
orthogonality of `E_i`.  Positivity, self-adjointness, and the Markov
properties follow from (1.5).  QED.

### Proposition 1.2 (the fixed algebra is exactly one-line recovery)

For bounded `f in L2(mu_i)`, the following are equivalent:

```text
L_if=f;
P_if=f;
||C_if||_2=||f||_2;
f(X_i) is F_(-i)-measurable under eta.                (1.7)
```

Consequently `Fix(L_i)` is the `L2` space of the deterministic common
factor of target `i` and its complementary coalition.  Moreover

```text
L_i^n -> E(.|Fix(L_i))                               (1.8)
```

strongly.

#### Proof

The first two statements are equivalent by (1.5).  If `P_if=f`, then

```text
||C_if||_2^2=<f,P_if>=||f||_2^2.                    (1.9)
```

Conversely equality of norms in (1.9), together with `0<=P_i<=I`, puts
`f` in the spectral `1`-space of `P_i`.  Finally

```text
||I_if-E_iI_if||_2^2=||f||_2^2-||C_if||_2^2,        (1.10)
```

so equality is exactly complement measurability.  The spectral theorem for
the positive contraction `L_i` gives (1.8).  QED.

Thus a nonzero centered fixed vector of the target-marginal heat bath is
already the R-288 finite one-line endpoint.  It is not a weaker auxiliary
object.

---

## 2. Exact interlevel coherence

Return to the genuine hierarchy.  Include constants and write

```text
Hbar_d=L2(Omega_d,eta_d).
```

For every outer face label `a`, pullback is an isometry

```text
J_(d,a):Hbar_(d-1)->Hbar_d.                          (2.1)
```

R-151/R-301 gives, in every target orientation,

```text
P_(d,i)J_(d,a)=J_(d,a)P_(d-1,i).                    (2.2)
```

Define

```text
L_(d,i)=((r-1)I+P_(d,i))/r.                         (2.3)
```

### Lemma 2.1 (lazy heat-bath naturality)

For every `d>=1`, `i`, and `a`,

```text
L_(d,i)J_(d,a)=J_(d,a)L_(d-1,i).                    (2.4)
```

The adjoint relation also holds:

```text
J_(d,a)^*L_(d,i)=L_(d-1,i)J_(d,a)^*.                (2.5)
```

#### Proof

Equation (2.4) is the affine combination of (2.2) and
`IJ_(d,a)=J_(d,a)I`.  Take adjoints for (2.5).  QED.

Fix an arbitrary face chain `a_1,a_2,...` and abbreviate

```text
J_d=J_(d,a_d),
J_(m,n)=J_n...J_(m+1),             m<n.             (2.6)
```

No face-exchange symmetry is used; the labels can be ordered and
nonstationary.

### Theorem 2.2 (canonical inverse-limit Gibbs operator)

There are a probability space `(Omega_infinity,eta_infinity)`, isometries

```text
iota_d:Hbar_d->L2(Omega_infinity,eta_infinity),      (2.7)
```

with dense increasing union and

```text
iota_d=iota_(d+1)J_(d+1),                            (2.8)
```

and a unique positive self-adjoint Markov contraction `L_(infinity,i)` such
that

```text
L_(infinity,i)iota_d=iota_dL_(d,i).                  (2.9)
```

It commutes with the inverse-limit time action whenever the finite-level
operators do.

#### Proof

The chosen face maps form a countable projective system of standard
probability spaces.  Its projective limit realizes (2.7)--(2.8); equivalently
one may take the Hilbert inductive limit of the pullback isometries.

Define (2.9) on the algebraic union of the ranges.  If the same vector is
represented at a later level, (2.4) gives the same image, so the definition
is well posed.  Every `L_(d,i)` is a contraction, hence the map extends
uniquely to all of `L2`.  Positivity and preservation of the constant pass
from the dense union.  Relation (2.5) makes the extension self-adjoint.
The same calculation with the compatible Koopman actions proves time
covariance.  QED.

This is the strongest canonical fixed-Hilbert-space construction furnished
by the interlevel identities.  It uses the genuine ordered hierarchy, not a
static replacement.

---

## 3. Copied depth is not a Markov semigroup

Equation (2.9) immediately gives, for every `n>=1`,

```text
L_(infinity,i)^n iota_d f=iota_d L_(d,i)^n f.        (3.1)
```

On the other hand, interlevel copying gives

```text
iota_(d+n)J_(d,d+n)L_(d,i)f=iota_dL_(d,i)f.         (3.2)
```

The left side of (3.2) is the one-step target response transported through
`n` new outer faces.  It is independent of `n` after the inductive-limit
identification.  The right side of (3.1) is an actual posterior iteration.

### Theorem 3.1 (depth-two stationary-power obstruction)

Let `P` be any positive contraction and put

```text
L=((r-1)I+P)/r.                                     (3.3)
```

Then

```text
r^2(L^2-L)=(P-I)(P+(r-1)I).                         (3.4)
```

For every vector `f`,

```text
||(L^2-L)f||
 >=(r-1)/r^2 ||(I-P)f||.                            (3.5)
```

In particular,

```text
L^2f=Lf     iff     Pf=f.                           (3.6)
```

Thus any identification of the depth-two copied update (3.2) with the
second power (3.1) on a nonzero centered vector already makes that vector a
deterministic one-coalition factor.

#### Proof

Expand the square in (3.3):

```text
r^2(L^2-L)=P^2+(r-2)P-(r-1)I
          =(P-I)(P+(r-1)I).                         (3.7)
```

The two factors are commuting self-adjoint functions of `P`.  On
`spec(P) subset [0,1]`, the second factor is at least `(r-1)I`.  Spectral
calculus gives (3.5).  It also shows that the product in (3.7) vanishes on
`f` exactly when the spectral measure of `f` is supported at `P=1`, proving
(3.6).  Proposition 1.2 gives the deterministic-factor interpretation.
QED.

### Theorem 3.2 (asymptotic stationary-power obstruction)

Let `E_1=1_{\{1\}}(P)`.  Then

```text
lim_(n->infinity)||L^n f-Lf||^2
 =integral_[0,1) ((r-1+t)/r)^2 d mu_f^P(t)           (3.8)
 >=((r-1)/r)^2||(I-E_1)f||^2.                       (3.9)
```

Consequently, if the stationary powers asymptotically agree with the copied
one-step depth response,

```text
||L^n f-Lf||->0,                                    (3.10)
```

then `Pf=f`.  More generally, an error at most `epsilon` in (3.10) forces

```text
||(I-E_1)f||<=r epsilon/(r-1).                       (3.11)
```

#### Proof

For the spectral value `t` of `P`, the value of `L` is

```text
ell(t)=(r-1+t)/r in [(r-1)/r,1].                    (3.12)
```

As `n->infinity`, `ell(t)^n` tends to zero for `t<1` and equals one for
`t=1`.  Therefore `ell(t)^n-ell(t)` tends to `-ell(t)` off `t=1` and to
zero at `t=1`.  Dominated convergence gives (3.8), and the lower endpoint
in (3.12) gives (3.9)--(3.11).  QED.

### Corollary 3.3 (explicit soft eigenvalue discrepancy)

If `Pf=lambda f`, `||f||=1`, and `0<=lambda<1`, put

```text
b=(r-1+lambda)/r.                                   (3.13)
```

The depth hierarchy copies the coefficient `b`, whereas the `n`th power of
the stationary lazy heat bath has coefficient `b^n`.  Their discrepancy is

```text
b-b^n,
```

and already at depth two it is

```text
b(1-b)=((r-1+lambda)(1-lambda))/r^2>0.               (3.14)
```

Thus copied singular values cannot be reinterpreted as a stationary Gibbs
semigroup without first hardening `lambda` to one.

---

## 4. Why a graded shift is not a heat bath

There is a formal way to make powers move through depth.  On

```text
Kcal=direct_sum_(d>=0) Hbar_d                        (4.1)
```

define the block forward contraction

```text
W|Hbar_d=J_(d+1)L_(d,i):Hbar_d->Hbar_(d+1).          (4.2)
```

By (2.4),

```text
W^n f=J_(0,n)L_(0,i)^n f.                           (4.3)
```

This is again iteration, not the copied expression `J_(0,n)L_(0,i)f`.
Replacing (4.2) by a rule designed to apply `L` only on the first step is
not time homogeneous; it must remember whether an update has already
occurred.

### Lemma 4.1 (self-adjoint pure-forward shifts vanish)

Let `Kcal=direct_sum_(d>=0)K_d` and let `W=W^*`.  If

```text
W K_d subset K_(d+1)                                (4.4)
```

for every `d`, then `W=0`.

#### Proof

For `x in K_d` and `y in K_(d+1)`, self-adjointness and (4.4) give

```text
<Wx,y>=<x,Wy>=0,                                    (4.5)
```

because `Wy in K_(d+2)` is orthogonal to `x`.  Since `Wx` lies in
`K_(d+1)`, (4.5) for every `y` gives `Wx=0`.  QED.

A deterministic forward motion on the level set `N` also has no invariant
probability assigning positive mass to a level: invariance would make all
level masses equal.  A bilateral counting-measure shift or a unilateral
Hilbert shift can encode the grading, but neither is a probability-preserving
self-adjoint Markov heat bath.  Adding the adjoint creates backtracking.
Taking a finite cyclic grading makes the construction depend on the chosen
maximum depth and powers subsequently repeat the scan.

For a systematic scan `G=E_(r-1)...E_0`, the cyclic projections theorem
gives `G^n->E(.|intersection_i F_(-i))` strongly.  Therefore an exact
alternating-projection realization with persistent norm has the same
deterministic boundary as the random scan; non-self-adjointness does not
evade the endpoint.

---

## 5. The missing commuting square

On one external joining, let

```text
E=I_iI_i^*,               F=E_i.                    (5.1)
```

These are the orthogonal projections onto the target and complementary
coalition algebras in `L2(eta)`.  On the target range,

```text
EFE=I_iP_iI_i^*.                                    (5.2)
```

For two orthogonal projections, `EFE` is a projection if and only if
`EF=FE`.  Hence

```text
P_i^2=P_i
```

is exactly the target--complement commuting-square identity.  The outer
face projections commute with `P_(d,i)` by R-301, but they are not the
projection `F` in (5.1).

### 5.1 Returned sources do not compare `E` and `F`

At a finite graph stage a role embedding and its return are

```text
j_(i,m)=T^(-p_i(m)),
r_(i,m)=T^(p_i(m)),
r_(i,m)j_(i,m)=id.                                  (5.3)

This is a one-coordinate identity.  The coalition projection `F` is formed
only after the singular graph laws converge to the external joining.  Its
`s` role returns are the tensor product of different powers.  Pointwise
multiplication can intertwine that tensor return with one physical
measure-algebra automorphism only in the diagonal case when all exponents
are equal.  Thus (5.3) supplies no unitary `V` on `L2(eta)` satisfying

```text
VEV^*=F.                                             (5.4)
```

Nor does it imply `EF=FE`.  Weak graph convergence permits the finite-stage
full inverse relations to collapse exactly as in R-295/R-301.

### 5.2 The minimal response circuit has the wrong measure type

R-292 gives, under the internal same-source law

```text
kappa=(pi_0,...,pi_s)_*mu,
```

isometries

```text
D_i:L2(beta_i)->L2(kappa_hat(i)),
D_i^*D_i=I.                                         (5.5)
```

The external channel instead has type

```text
C_i:L2(beta_i)->L2(product_(j!=i)beta_j).            (5.6)
```

The coordinate sets agree, but the measures need not; they can be mutually
singular.  Hence `D_i^*C_i` is generally undefined.  Even if the two
complement measures happen to agree, the exact soft-parity model of R-301
has

```text
C_i=rho D_i,
D_i^*C_i=rho I,
C_i^*C_i=rho^2I                                    (5.7)
```

on the response character.  All finite conditional replicas and the hard
internal circuit coexist with the strict angle `0<|rho|<1`.

Therefore the circuit does not imply the cross identity `D_i^*C_i=I`, the
commuting square, or idempotence.  A genuine external shared rectangle
would add such information in the hard branch; it has not been derived from
the ordered typed hierarchy.

---

## 6. A quantified one-`T`, zero-entropy projection stress

This section tests every operator consequence which uses only one fixed
time action, invariant factors, exact returned powers, projective
consistency, and the internal factor circuit.

Let `(Y,nu,S)` be a nontrivial mixing zero-entropy Gaussian automorphism.
Choose a nonzero real cyclic first-chaos space `K` and a unit vector
`xi in K`.  On the countable product

```text
(X,mu,T)=product_(d>=0)(Y_(d,0) times Y_(d,1)),
T=product_(d>=0)(S times S),                         (6.1)
```

the automorphism `T` is mixing and has zero entropy.  Fix
`0<rho<1`, put `sigma=sqrt(1-rho^2)`, and in layer `d` write

```text
x_d=(xi in copy (d,0)),
z_d=(xi in copy (d,1)),
y_d=rho x_d+sigma z_d.                               (6.2)
```

Let `A_d` be the invariant Gaussian factor generated by the full `S`-orbit
of `x_0,...,x_d`, and let `B_d` be the invariant Gaussian factor generated
by the orbits of `y_0,...,y_d`.  Denote their conditional-expectation
projections on the finite-layer factor by `E_d,F_d`.

### Proposition 6.1 (exact copied principal angle)

For every `k<=d`,

```text
E_dx_k=x_k,
F_dx_k=rho y_k,
E_dF_dE_dx_k=rho^2x_k.                               (6.3)
```

Dropping the newest independent layer gives isometries `J_d` satisfying

```text
E_dJ_d=J_dE_(d-1),
F_dJ_d=J_dF_(d-1),
(E_dF_dE_d)J_d=J_d(E_(d-1)F_(d-1)E_(d-1)).          (6.4)
```

All projections commute with the same Koopman action `U_T`.  For every
signed integer `n`,

```text
U_T^(-n)U_T^n=I                                     (6.5)
```

on every named factor and layer.

#### Proof

In the first chaos of one layer, the closed subspaces generated by the
orbits of `x_d` and `y_d` are

```text
K times {0},
{(rho h,sigma h):h in K}.                           (6.6)

Orthogonal projection of `(h,0)` to the second subspace is
`rho(rho h,sigma h)`.  Gaussian conditional expectation restricts on first
chaos to orthogonal projection, proving (6.3).  Independent layers make the
decomposition orthogonal and prove (6.4).  Invariance of the Gaussian
subspaces proves Koopman commutation, and (6.5) is the group law.  QED.

### Proposition 6.2 (quantified failure of the commuting square)

The plane `span{x_d,z_d}` reduces both projections, and

```text
||[E_d,F_d]|_(span{x_d,z_d})||
 =rho sqrt(1-rho^2).                                 (6.7)
```

In particular the norm of the full commutator is at least the right-hand
side.

and

```text
||(E_dF_dE_d)^2x_d-E_dF_dE_dx_d||
 =rho^2(1-rho^2).                                   (6.8)
```

For the lazy operator

```text
L_d=((r-1)I+E_dF_dE_d)/r                            (6.9)
```

on the `A_d` side, put `b=(r-1+rho^2)/r`.  Then

```text
L_dx_k=bx_k,
L_d^n x_k=b^n x_k,                                  (6.10)
```

while projective depth transport copies the one-step coefficient `b` at
every later level.  The depth-`n` stationary-power discrepancy is exactly

```text
b-b^n.                                              (6.11)
```

#### Proof

In the orthonormal basis `(x_d,z_d)`,

```text
E_d=[[1,0],[0,0]],
F_d=[[rho^2,rho sigma],[rho sigma,sigma^2]].         (6.12)
```

Their commutator has matrix

```text
[[0,rho sigma],[-rho sigma,0]],                     (6.13)
```

whose norm is `rho sigma`.  Formula (6.3) gives (6.8)--(6.11).  QED.

### 6.1 The internal circuit can be named in the same system

For `r=s+1`, replace each layer by `s` independent Gaussian copies and put

```text
v_0=e_1,...,v_(s-1)=e_s,
v_s=e_1+...+e_s.                                    (6.14)
```

Let `G_(d,i)` be the invariant Gaussian factor generated by the orbit
subspace `K tensor span(v_i)` in layer `d`.  Any `s` of the `s+1` vectors
span the entire layer, so

```text
G_(d,i) subset join_(j!=i)G_(d,j),
join_(j!=i)G_(d,j)=the full layer factor.            (6.15)
```

These are exact equivariant internal Gaussian divisions of the R-292 type.
Taking the product with the soft-angle pair (6.2) leaves (6.3)--(6.13)
unchanged.  Hence the same fixed zero-entropy mixing `T` supports both the
internal factor circuit and a strictly noncommuting target/complement
projection pair, with every named map covariant under `T` and every power
having its exact inverse.

This does not identify the circuit complement with the external complement;
that absent identification is precisely the type gap in (5.5)--(5.7).

### 6.2 Exact scope of the stress

The construction is a projective tower of invariant factors inside one
literal automorphism.  It is stronger than a varying-conjugate finite
microstate stress for conclusions using only:

```text
one fixed T;
mixing and zero entropy;
projective old-layer embeddings;
time covariance of every conditional projection;
exact inverse powers / returned-source identities;
and an internal all-but-one factor circuit.          (6.16)
```

It is not a tower satisfying

```text
eta_(d+1)=lim_m Law_eta_d((S_d^(p_i(m))z)_i)         (6.17)
```

with a retained nonproduct defect.  Providing (6.17) together with the
soft geometry would amount to the unresolved off-diagonal problem.  Thus
the stress rules out a formal operator consequence of (6.16); it does not
rule out a new identity peculiar to the complete one-orbit graph origin.

---

## 7. Adjacent-face conditional independence audit

Let `M_A,M_B` be two complete adjacent face algebras in a depth-two grid,
with intersection algebra `M_0`, and let `E_A,E_B,E_0` be their conditional
expectation projections.  The adjacent-face commuting-square axiom is

```text
E_AE_B=E_0=E_BE_A.                                  (7.1)
```

The identities currently available have different forms:

```text
P_(d,i)Q_(d,a)=Q_(d,a)P_(d,i),                      (7.2)

C_(d,i)J_(d,a)=J_(d,a)^(tensor s)C_(d-1,i).         (7.3)
```

Here `Q_(d,a)` is a projection onto one outer face and `P_(d,i)` is a
posterior corner on the complete depth-`d` state.  Neither (7.2) nor (7.3)
is a product of the two adjacent complete-face projections in (7.1).

The R-292 circuit gives an equality of factors under the internal root law;
it does not change the external conditional projections in (7.1).  Returned
sources conjugate each individual graph leg to its source but do not
conjugate the joint two-face law to a product over `M_0`.  Therefore neither
addition supplies (7.1).

If (7.1) were proved, repeated face conditioning could be reordered and a
fixed Gibbs scan could be extracted.  In the hard deterministic case this
is the shared rectangle used by R-306/R-128.  In the soft case it would
force the relevant posterior corner to be idempotent and invoke
Proposition 1.2.  It is consequently endpoint-strength, not an already
implicit tower identity.

---

## 8. Arbitrary-order and convergence audit

1. The coefficient `(r-1)/r` in (1.5) is valid for every finite
   `r=s+1>=3`; no three-role specialization is used in Theorems 1.1--3.2.
2. The face chain in Theorem 2.2 is arbitrary and ordered.  No permutation
   of weak-limit axes or cube symmetry is assumed.
3. All operators act on full `L2` spaces including constants; centered
   restrictions are taken only when declaring a nontrivial factor.
4. The inverse-limit operator is obtained from exact interlevel identities,
   not from a WOT product or an exchange of graph limits.
5. Equation (3.1) is an ordinary power of one fixed operator.  Equation
   (3.2) is one application transported through face isometries.  They are
   never identified without explicitly invoking the hypothesis audited in
   Theorems 3.1--3.2.
6. The spectral conclusions are ordinary strong convergence, not Cesaro,
   density-one, or subsequential convergence.
7. The Gaussian stress uses one fixed mixing zero-entropy automorphism and
   fixed invariant factors.  Its failure of (6.17) is stated explicitly.
8. The internal factor circuit and external channel are not silently put on
   the same measure.  The exact cross operator needed to do so is the
   missing object.
9. Literal returned powers are used only as coordinatewise inverse
   identities.  No tensor return is multiplied into a physical base-space
   automorphism.
10. If a future argument supplies stationary-power agreement on one
    nonzero centered response vector, (3.5) or (3.9) already puts a nonzero
    component in the corresponding one-line deterministic factor.  If the
    same construction supplies the aligned factor in every target
    orientation, as required by R-288, its Latin/medial entropy endpoint
    then gives the contradiction.  One orientation is not silently called
    sufficient.

---

## 9. Registry ledger and exact status

### Proposed mechanism

Realize the same-sequence all-depth recursion as powers of one stationary
random-scan heat bath or cyclic alternating-projection operator.  Use its
strong Gibbs-boundary limit to extract a deterministic complementary-
coalition factor.

### Strongest positive theorem

The target-marginal lazy heat baths form an exact interlevel natural family
and glue along every ordered face chain to one positive self-adjoint Markov
operator on the inverse-limit probability space (Theorem 2.2).  Its fixed
space is exactly the one-line deterministic common factor.

### Exact obstruction

The hierarchy copies one application of the lazy posterior through each
new depth; powers of the glued operator iterate it.  Equality at depth two
obeys the quantified bound

```text
||(L^2-L)f||>=(r-1)r^(-2)||(I-P)f||,                (9.1)
```

and therefore already forces `Pf=f`.  Asymptotic agreement gives the same
conclusion with the quantitative estimate (3.11).  A graded forward shift
can encode depth but cannot be a nonzero self-adjoint probability heat bath.

### Returned-source and circuit audit

Returned sources are individual inverse hyperpowers and do not compare the
target/complement projections.  The R-292 circuit is an internal-law
isometry of a different `L2` type.  Neither gives the target--complement
commuting square, posterior idempotence, or adjacent-face conditional
independence.

### Concrete stress

One fixed zero-entropy mixing Gaussian automorphism supports projectively
consistent invariant-factor projection pairs, exact time covariance and
returns, and an internal all-but-one Gaussian factor circuit, while

```text
||[E,F]||=rho sqrt(1-rho^2),
||(EFE)^2-EFE||>=rho^2(1-rho^2).                    (9.2)
```

Every level copies the same soft angle.  The stress lacks the retained
same-row off-diagonal limit (6.17), which is the only certified hypothesis
not represented.

### Strength of the remaining step

A proof that the complete graph origin identifies copied depth with powers
of the inverse-limit heat bath would, by Theorem 3.1, directly prove the
finite one-line multiplicative-domain descent.  It is therefore not a
weaker compactness lemma.  This Gibbs route is blocked unless a new
off-diagonal identity supplies precisely that identification or the
equivalent adjacent-face commuting square.

**Status:** completed/registered.
