# R-731 — coherent projective exposure with a complete-injective atomic gauge

## 0. Honest verdict

This attack does **not** derive Route B of R-729 from a raw moving response.
It proves the exact positive reduction which a successful derivation would
use, and it separates the two numerical estimates still missing from the
raw origin.

On an already exposed finite physical fair-cube window, let `q_0` be the
unit target quadratic and let `T` be its response after projection to the
remote physical quadratic cochannel.  Define the atomic projective gauge
using only role products whose whole coefficient rectangle lies in the
literal complete-injective selector.  Then

```text
||T||_2^2 <= pi_CI(T) eps_CI(T),                    (0.1)
```

where `eps_CI` is the largest correlation with one admissible physical
role product.  Consequently, for every `tau>0`, some admissible tuple has

```text
sigma E_lambda product_(i<r) q_i
  > ||T||_2^2/pi_CI(T)-tau.                         (0.2)
```

There is no compactness, closure, or attainment assumption in this
implication.  In the actual finite fair-cube window the atom set is compact,
so `tau=0` is also available, but none of the asymptotic conclusions below
uses that fact.

Thus the two quantitative estimates

```text
||T_d||_2^2 ->1,              pi_CI(T_d)->1          (0.3)
```

expose a support-preserving rank-one tuple with correlation tending to one.
R-708 then gives near-Boolean physical quadratics and all-target product
relations.  Because admissibility was imposed before taking the gauge,
R-708's rounding retains global address injectivity in the all-monomial
branch.  Under the full literal hierarchy and rerooting hypotheses of
R-709, the tuple reaches the already closed terminal contradiction.

The restrictions in `pi_CI` are essential.  An unrestricted projective
decomposition may cancel noninjective coefficient rectangles and does not
preserve the physical terminal typing.

R-710, R-716, and R-728 show that neither estimate in (0.3) follows from
the registered raw-response identities.  R-710's majority response is
already abstractly rank one but stays a fixed distance below isometry.
R-716's diffuse abelian response is an exact isometry but has projective
mass `sqrt(N)`.  R-728's first normalized bent residual has projective mass
`sqrt(N-1)`, and every later nonzero residual retains a divergent lower
bound.  These are implication stresses, not counterexamples to multiple
mixing.

For an independently supplied synchronized finite group field, the other
conditional endpoint remains exactly R-716/R-720: a nonabelian block has a
quantitative medial-square defect, while a real commutative field with

```text
[1-(2/3) beta]/L >1/sqrt(2)                         (0.4)
```

selects a nontrivial order-two character.  An abstract selected character
still has to inherit the same fixed cell payload, fair address cube, and
literal R-709 hierarchy.  R-731 neither constructs that coherent field nor
asserts that a raw scalar response already contains it.

---

## 1. The finite physical coefficient window

Fix `r>=5` and one depth.  Let `lambda` be the common `r`-role law in the
literal target orientation under consideration.  Its every proper role
marginal is product.  For each role `i`, let

```text
Omega_i={+-1}^(A_i),             beta_i=uniform,     (1.1)
```

be the displayed finite fair address cube.  Every coordinate in every
`A_i` is the physical copy, at a complete address word, of one fixed
centered one-cell Walsh sign `w`.  It is not a newly chosen payload for
that address or depth.

For a physical pair edge `e={a,b}` write

```text
chi_(i,e)(x_i)=x_(i,a)x_(i,b).                       (1.2)
```

Let `V_i` be a chosen finite subspace of centered homogeneous quadratics
spanned by such physical pair characters.  The one-role marginal (1.1)
makes these characters orthonormal.  Choose a unit target

```text
q_0=sum_(e in S_0)c_(0,e)chi_(0,e) in V_0.          (1.3)
```

The response operator `C_0` is defined weakly by

```text
<C_0 f, tensor_(i=1)^(r-1) h_i>
 =E_lambda f(x_0) product_(i=1)^(r-1)h_i(x_i).       (1.4)
```

The remote proper marginal is `tensor_(i>0) beta_i`, so its `L2` space is
the ordinary Hilbert tensor product.  Put

```text
V_rem=tensor_(i=1)^(r-1)V_i,
T=P_(V_rem) C_0 q_0.                                (1.5)
```

Projection in (1.5) is part of the statement.  A large norm of the raw
response outside the displayed quadratic spaces gives no lower bound for
`||T||_2`.

### 1.1 Literal complete-injective admissibility

For nonzero `q_i in V_i`, let `S_i` be its nonzero pair-coefficient
support.  A tuple `(q_0,...,q_(r-1))` is **CI-admissible** if

```text
S_0 times S_1 times ... times S_(r-1) subset I_d,   (1.6)
```

where `I_d` is the literal complete-injective selector at the actual oldest
cut.  Equivalently, every Cartesian choice of one supported pair edge in
each role uses `2r` distinct complete occurrence addresses.  This is a
condition on the complete physical addresses, not merely on fresh local
labels.  In the R-664 slice, a fixed older suffix may be what distinguishes
two occurrences; (1.6) is interpreted with that suffix retained.

Define the sign-symmetric remote atom set

```text
A_CI(q_0)={q_1 tensor ... tensor q_(r-1):
            ||q_i||_2=1 and (q_0,...,q_(r-1))
            is CI-admissible}.                      (1.7)
```

Changing the sign of one factor keeps an atom admissible.  Notice what is
built into (1.7):

* every factor is a homogeneous physical quadratic on its honest fair cube;
* all its coordinates are copies of the same fixed cell payload `w`;
* the **whole** coefficient rectangle, not only one selected monomial, is
  globally complete-injective with the target support.

The common law and its address cubes are not changed when an atom is
selected.  Hence fair-cube marginality and physical occurrence provenance
are inherited, rather than inferred from an abstract tensor factorization.

---

## 2. The restricted atomic gauge

For a remote tensor `X`, define the extended CI-atomic gauge

```text
pi_CI(X)=inf {sum_(k=1)^m |a_k|:
              m<infinity,
              X=sum_(k=1)^m a_k A_k exactly,
              A_k in A_CI(q_0)}.                   (2.1)
```

If there is no exact finite decomposition, the infimum is `+infinity`.
No completion of the atomic span and no limiting infinite series is hidden
in this definition.  Define its dual correlation score by

```text
eps_CI(X)=sup_(A in A_CI(q_0)) |<X,A>|,              (2.2)
```

with supremum zero if the atom set is empty.

### Theorem 2.1 (CI atomic extraction)

If `0<pi_CI(T)<infinity`, then

```text
||T||_2^2<=pi_CI(T) eps_CI(T).                      (2.3)
```

Consequently, for every `tau>0` there is an atom
`A=q_1 tensor...tensor q_(r-1)` and a sign `sigma` such that

```text
sigma E_lambda q_0 product_(i=1)^(r-1)q_i
 >||T||_2^2/pi_CI(T)-tau.                           (2.4)
```

#### Proof

Take any one of the exact finite decompositions allowed in (2.1).  Since
`T` itself appears in the inner product, no dual-space representation is
needed:

```text
||T||_2^2
 =<T,T>
 =sum_k a_k <T,A_k>
 <=eps_CI(T) sum_k |a_k|.                           (2.5)
```

Taking the infimum over all exact decompositions proves (2.3).  This step
does not say that the infimum is attained.  Equation (2.3) says that the
supremum in (2.2) is at least `||T||_2^2/pi_CI(T)`.  By the definition of a
supremum, for every `tau>0` one atom comes within `tau` of that value.  Flip
one factor sign to make its correlation positive.

Finally, `A` belongs to `V_rem`, so by (1.4)--(1.5)

```text
<T,A>=<C_0q_0,A>
      =E_lambda q_0 product_(i=1)^(r-1)q_i.          (2.6)
```

This proves (2.4).  QED.

The proof works verbatim for any sign-symmetric atom family in a Hilbert
space.  In the present finite cube, (1.7) is a finite union of products of
unit spheres in coordinate subspaces and is compact.  One may therefore
attain (2.2), but compactness is only an optional strengthening and is not
used in Theorem 2.1.

### Corollary 2.2 (the two numerical exposure estimates)

If

```text
||T||_2^2>=1-epsilon,             pi_CI(T)<=1+zeta, (2.7)
```

then, for every `tau>0`, an admissible physical tuple has

```text
rho:=sigma E_lambda product_(i<r)q_i
 >(1-epsilon)/(1+zeta)-tau.                         (2.8)
```

Thus `epsilon,zeta,tau->0` imply `rho->1`.  The contraction property of
`C_0` also gives `||T||_2<=1`; since every atom is a Hilbert unit vector,
`pi_CI(T)>=||T||_2` whenever the gauge is finite.  Hence (2.7) really says
that the projected response is simultaneously almost isometric and almost
minimal in the physically restricted projective geometry.

For a merely strict selection endpoint one can weaken (2.7) to

```text
||T||_2^2/pi_CI(T)>1/sqrt(2).                       (2.9)
```

For the R-708/R-709 hard terminal the ratio must tend to one, not merely
cross the threshold in (2.9).

---

## 3. Feed to R-708 and R-709

Let `gamma=1-rho`.  Because every proper role marginal of `lambda` is
product and every `q_i` is a unit fair-cube quadratic, R-708 applies on the
same common law.  For every target orientation it gives

```text
||q_i-sigma product_(j!=i)q_j||_2^2=2gamma.          (3.1)
```

With

```text
A_r=9^(r+1)r+9,
eta=max_i E_(beta_i)(|q_i|-1)^2,                    (3.2)
```

its quantitative near-Boolean estimate is

```text
eta<=2 A_r sqrt(2gamma).                            (3.3)
```

After R-703 rounding to Boolean homogeneous quadratics `H_i`, R-708 gives

```text
||product_i H_i-sigma||_2
 <=sqrt(2gamma)+r sqrt(2eta).                       (3.4)
```

Put `B_r=ceil(sqrt(A_r))` and `y=(2gamma)^(1/4)`.  From (3.3)--(3.4),

```text
rounded defect <=y^2+2r B_r y.                     (3.5)
```

For example, the explicit condition

```text
gamma < 1/[2(1024 r B_r)^4]                        (3.6)
```

makes the right side of (3.5) strictly smaller than `1/256`.  One must
also be below R-703's universal classification threshold; this is
automatic along a sequence with `gamma->0`, but R-731 does not replace that
threshold by a new numerical claim.

The physical typing is preserved as follows.

1. Rounding is performed on the variables already present in each `q_i`.
2. The atom selected in (2.4) obeys the full rectangle condition (1.6).
3. Once `2eta<1/4`, R-708 Proposition 3.2 forces every rounded support edge
   to remain in the corresponding original support.  Therefore the
   all-monomial rounded tuple is globally complete-injective.
4. Every address coordinate remains a copy of the one fixed payload `w`,
   and selection does not alter the fair one-role marginals.

If a rounded role is a frustrated `C4`, R-707/R-709 still require its four
physical pulls and rerooting in one literal recursively proper ordered
same-`T` hierarchy.  If all roles round to monomials, R-700/R-709 require
the global `2r`-address injectivity just inherited above.  Arbitrary-face
projectivity, all-orientation oldest-role laws, and the literal hierarchy
are normative hypotheses on the exposed common law.  The atomic inequality
does not manufacture them from a static fair cube.

Accordingly, (0.3) closes the numerical rank-one exposure arrow **once the
honest physical window and hierarchy have been supplied**.  It is not a
substitute for their one-`T` provenance.

---

## 4. The synchronized finite-group alternative

Suppose, independently of Theorem 2.1, that one has already exposed one
fixed synchronized finite group field with literal product order in every
target orientation, iid Haar open interior (or the audited TV
approximation), and the physical full-block line calibration required by
R-717.  Let `f` be a real centered unit coefficient field and put

```text
beta=delta_square(f)^2.                              (4.1)
```

R-716's exact block formula gives

```text
w_nonab<=2beta/3,
w_1>=1-2beta/3.                                    (4.2)
```

If a nonabelian mass stays positive, its medial-square defect stays
positive, and the already exposed full block reaches the R-717 endpoint
(with R-718/R-722 giving the audited `D8` scalar dictionaries).  A single
scalar coefficient without full-block calibration does not license that
conclusion.

In the one-dimensional branch write

```text
P_1f=sum_chi c_chi chi,
L=sum_chi |c_chi|.                                  (4.3)
```

R-720 gives

```text
M=max_chi |c_chi|
 >=[1-(2/3)beta]/L.                                 (4.4)
```

If the right side is strictly greater than `1/sqrt(2)`, reality forces the
maximizer to be a nontrivial order-two character, and

```text
||f-sigma chi||_2^2
 <=2[1-(1-(2/3)beta)/L].                            (4.5)
```

For a diagonal commutative coalgebra, `L` is exactly the ordinary
projective norm.  The CI gauge is stronger: it permits only decompositions
whose individual physical rectangles already satisfy (1.6).

Equations (4.2)--(4.5) classify an already synchronized coefficient field;
they do not expose one.  Moreover, an abstract character selected in (4.4)
is not yet a fair-cube fixed-payload homogeneous quadratic in the actual
oldest cochannel.  That physical inheritance and the complete R-709
hierarchy must be established separately.

---

## 5. The two estimates missing from the raw origin

Within an honestly synchronized physical window, the raw-origin problem is
now reduced to two explicit estimates.

### E1. Quadratic cochannel near-isometry

For some unit physical target `q_(0,d)` on the fixed-payload fair cube,

```text
1-||P_(V_rem,d) C_(0,d)q_(0,d)||_2^2 ->0.           (E1)
```

This rules out response mass lost into constants, higher cell degree,
collisions, or entangled remote sectors outside the selected physical
quadratic tensor space.  R-710 proves only a nonzero moving response at the
scale of the bad coefficient; it does not prove (E1).

### E2. CI-projective tightness

For the same target, cut, payload, and response tensor,

```text
pi_CI(P_(V_rem,d)C_(0,d)q_(0,d))->1.                (E2)
```

Equivalently, it is enough to prove that the ratio of (E1)'s squared norm
to this gauge tends to one.  This is stronger than finite unrestricted
projective norm.  It forbids both diffuse diagonal mass and decompositions
which achieve cancellation only through noninjective rectangles.

The synchronized window itself must also come from the one-`T` origin:
one fixed payload, honest finite fair address cubes, literal oldest cuts,
all required target orientations, and the recursively proper ordered face
hierarchy.  Conditional on that structural exposure, (E1) and (E2) are the
two remaining numerical inequalities.  Neither is a consequence of the
other.

---

## 6. Mandatory adversaries

### 6.1 R-710 majority: rank one without near-isometry

For odd `L`, R-710 defines

```text
a_L=2^(-(L-1)) binom(L-1,(L-1)/2),
b_L=L a_L^2 ->2/pi,                                 (6.1)
```

and a unit flat quadratic `v_L` with `<A_L,v_L>=b_L`.  For `s=r-1`,
the remote quadratic projection of its hard response is

```text
T_L=b_L^r v_L^(tensor s).                           (6.2)
```

Even after dropping the CI restriction, this is exactly rank one:

```text
||T_L||_2=||T_L||_pi=b_L^r,
||T_L||_2^2/||T_L||_pi=b_L^r ->(2/pi)^r<1.          (6.3)
```

Its role-product correlation and Boolean calibration remain a fixed
distance from one.  Hence perfect abstract projective form does not imply
(E1).  The example has selected row/column face identities but not the full
ordered hierarchy or one-`T` bad-cluster origin; it is an implication
stress only.

### 6.2 R-716 diffuse abelian field: isometry without projective tightness

Let `q_1,...,q_N` be orthonormal real order-two quadratic characters and

```text
f_N=N^(-1/2)sum_(k=1)^N q_k.
```

The exact group graph cochannel satisfies

```text
C f_N=N^(-1/2)sum_k q_k^(tensor s),
||C f_N||_2=1,
||C f_N||_pi=sqrt(N),
||C f_N||_epsilon=1/sqrt(N).                        (6.4)
```

Thus (E1) holds exactly while unrestricted projective tightness fails
arbitrarily badly.  Since `pi_CI` is no smaller than the unrestricted
projective norm whenever both are defined (and may be infinite), the CI
restriction cannot rescue (E2).  The medial-square defect is zero, so the
nonabelian endpoint is silent.

### 6.3 R-728 bent residual: iteration does not create (E2)

For `N=4^m`, the normalized residual of the centered bent sign has

```text
sum_chi |d_chi|=sqrt(N-1),
max_chi |d_chi|
 =(1+1/sqrt(N))/sqrt(N-1)->0.                       (6.5)
```

Every nonzero normalized residual iterate preserves the two coefficient
classes and obeys a divergent projective lower bound.  Fixed-word
residualization also cycles rather than producing an orthogonal Bessel
tree.  Therefore residual iteration supplies neither (E2) nor R-720's
`ell1` hypothesis.

Together (6.2)--(6.5) separate the missing estimates cleanly:

```text
abstract rank one   does not imply near-isometry,   [R-710]
exact isometry      does not imply projective tightness, [R-716]
residual iteration  does not manufacture tightness. [R-728]
```

---

## 7. Dependency handoff

```text
raw moving physical response
  -> synchronized fixed-payload fair-cube window and literal hierarchy
                                                        [OPEN structural]
  -> projected quadratic near-isometry (E1)             [OPEN numerical]
  -> CI-projective tightness (E2)                        [OPEN numerical]
  -> one admissible rank-one physical tuple              [R-731]
  -> all-target relation + near-Boolean rounding         [R-708/R-703]
  -> injective monomial or rerootable C4 terminal        [R-700/R-707/R-709]

or, after an independently exposed coherent finite field,

  -> nonabelian full block                               [R-716/R-717]
  or strict real character concentration                [R-720]
  -> physical fixed-payload hierarchy inheritance       [OPEN]
  -> terminal                                            [R-709].
```

The new closed arrow is the support-preserving atomic extraction theorem.
The raw-to-window, (E1), and (E2) arrows remain open.  No complete proof of
multiple mixing and no dynamical counterexample is claimed.
