# R-715: the `D_8 x C_2` quadratic block, exact rematched privacy, and the cyclic-face firewall

## 0. Verdict

Put `Omega={-1,1}^4` with fair product measure and write

```text
Q_11=(x_1x_2+x_2x_3)/sqrt(2),
Q_21=(x_1x_2-x_2x_3)/sqrt(2),
Q_22=(x_1x_4+x_3x_4)/sqrt(2),
Q_12=(-x_1x_4+x_3x_4)/sqrt(2).                    (0.1)
```

This report independently reconstructs the finite-group mechanism behind
(0.1).  The exact outcome has a positive part and two separate firewalls.

### The positive local statement

There is a measure-preserving bijection

```text
Phi:Omega -> G=D_8 x C_2                              (0.2)
```

under which the matrix `Q=(Q_ab)` is the normalized matrix-coefficient
block `sqrt(2) rho` of the standard real two-dimensional representation of
`D_8`.  If

```text
g_1,...,g_n iid Haar(G),       g_0=g_1...g_n,         (0.3)
```

then every proper role marginal is Haar product and every role is a hard
target parastrophe.  For every `a,b in {1,2}`, the target coefficient is the
unit open-boundary matrix-product state

```text
Q_ab(g_0)
 =2^(-(n-1)/2) sum_(i_1,...,i_(n-1))
   Q_(a i_1)(g_1) Q_(i_1 i_2)(g_2)...Q_(i_(n-1)b)(g_n).
                                                               (0.4)
```

Its exact norms are

```text
L2 norm                         =1,
maximal overlap with n unit product factors
                                =2^(-(n-1)/2),
Hilbert projective norm         =2^((n-1)/2).         (0.5)
```

Thus the hard cochannel correlation is exactly `1`, while the best
role-product correlation is `2^(-(r-2)/2)` for `r=n+1` roles.  There is no
near-rank-one conclusion even though the response is perfectly calibrated.

The occurrence privacy is also exact, not merely a check of the visible
two-dimensional block.  Split each four-bit role into

```text
L_i=(x_(i,1),x_(i,3)),       R_i=(x_(i,2),x_(i,4)).  (0.6)
```

For every bipartite rematching `R_i--L_(pi(i))` and every deleted rematched
role, the remaining `4(r-1)` signs are a fair product cube.  Any one fixed
pair of perfect matchings `P,Q` can be put in this form by orienting its
alternating cycles **before** the four-bit encodings are installed.
Restriction of the hard graph support to the retained signs is a
bijection.  Consequently all
one-dimensional representations, the second two-dimensional block, and
all even Walsh sectors have been checked automatically; none leaks into a
proper rematched marginal.

This is not simultaneous privacy for every possible third matching under
one frozen `L/R` orientation.  A same-side deletion can expose the
determinant character `x_2x_4`.  Section 5 gives the exact positive scope
and this regression separately.

### The two firewalls

The coordinatewise graph lift on address words has honest literal
**internal** address faces at every depth.  It is a valid local stress for
the R-708 fair-cube response program.  It is not the complete cyclic
ordered hierarchy.  If its external role coordinate is flattened as the
oldest address coordinate, fixing that coordinate gives a fair product
cube, not the preceding nonproduct graph law.

Trying to repair this by imposing the same hard ordered group graph in
both directions of a depth-two square is impossible for nonabelian `G`.
Proper slabs make the open `(r-1) by (r-1)` corner iid Haar.  The two ways
to complete the last corner force every crossing pair to commute.  Since
`D_8 x C_2` is nonabelian, no such hard cyclic `eta_2` exists.

Finally, (0.3) is an abstract finite proper-product graph joining.  Its
coordinatewise Bernoulli realization is stationary and mixing, but its
nonproduct joining is not a separated off-diagonal limit of that Bernoulli
shift.  No off-diagonal origin from powers of one mixing transformation is
constructed here.  The cyclic-lift failure and the missing one-`T` origin
are independent gaps.

Hence (0.1)--(0.6) are a sharp local obstruction to rank-one extraction.
They are not a counterexample to multiple mixing and not an all-depth
cyclic ordered stress.

---

## 1. Uniform group encoding

Set

```text
M(x)=Q(x)/sqrt(2).                                   (1.1)
```

If `x_1=x_3`, then

```text
M(x)=diag(x_1x_2,x_1x_4).                            (1.2)
```

If `x_1=-x_3`, then

```text
M(x)=[[0,-x_1x_4],[x_1x_2,0]].                       (1.3)
```

Thus `M(x)` runs through the eight signed `2 by 2` permutation matrices.
They form the order-eight dihedral group, denoted here by `D_8`.  This
notation means order eight, not order sixteen.

There is a particularly transparent signed-permutation parametrization.
Put

```text
epsilon=x_1,             sigma=x_1x_3,
tau_0=x_1x_2,            tau_1=x_3x_4.               (1.4)
```

The sign `sigma` says whether the underlying permutation is the identity
or the transposition, and `tau_j` is the sign carried by column `j`.  Define

```text
Phi(x)=(M(x),epsilon) in D_8 x C_2.                  (1.5)
```

Given `(M,epsilon)`, read `sigma` and the two column signs from `M` and
recover

```text
x_1=epsilon,       x_3=sigma epsilon,
x_2=tau_0 epsilon, x_4=tau_1 sigma epsilon.          (1.6)
```

Therefore `Phi` is a bijection.  Fair measure on the sixteen cube atoms is
exactly Haar measure on `G`.

Let `rho(M,epsilon)=M`.  It is the standard irreducible real
two-dimensional representation of `D_8`, extended trivially across the
last factor.  Equations (1.1)--(1.3) give

```text
Q_ab=sqrt(2) rho_ab o Phi.                            (1.7)
```

Schur orthogonality is therefore

```text
E Q_ab Q_cd =delta_(ac)delta_(bd).                   (1.8)
```

In particular all four displayed quadratics are centered, unit, and
orthogonal.

---

## 2. The complete Peter--Weyl ledger

The abelianization of `D_8` is `C_2^2`.  Convenient generators for its
one-dimensional characters are the permutation sign and determinant:

```text
chi_s=x_1x_3,              chi_d=det M=x_2x_4.       (2.1)
```

Together with the extra central character `chi_e=x_1`, all eight
one-dimensional characters of `G` are

```text
chi_(alpha,beta,gamma)
 =(x_1x_3)^alpha (x_2x_4)^beta x_1^gamma,
 alpha,beta,gamma in {0,1}.                          (2.2)
```

There are two two-dimensional irreducibles.  Their normalized matrix
coefficients are

```text
Q_ab,                   x_1 Q_ab.                    (2.3)
```

The eight functions in (2.2) and the eight functions in (2.3) are an
orthonormal basis of `L2(G)`.  The dimension ledger is

```text
8*1^2+2*2^2=16=|G|.                                  (2.4)
```

For later use, the regular-character identity is

```text
16 1_{h=e}
 =sum_(alpha,beta,gamma) chi_(alpha,beta,gamma)(h)
  +2 Tr rho(h)+2 chi_e(h) Tr rho(h).                 (2.5)
```

This matters because retaining only the `Q` block would silently discard
half of the two-dimensional sector and every one-dimensional/even sector.
The privacy proof in Section 5 is a literal bijection of cube atoms, so it
does not make that mistake.

---

## 3. The hard group graph and every target parastrophe

Let `n=r-1>=2`.  Define `lambda_r` by (0.3), with all variables transported
back to fair four-bit cubes through `Phi^(-1)`.  Relative to Haar product
on `G^r`, its density is

```text
K(g_0,...,g_n)=16 1_{g_0=g_1...g_n}.                 (3.1)
```

Every `n`-role marginal is Haar product.  This is immediate when role zero
is removed.  If an input `g_k` is removed, then all other roles determine
it by

```text
g_k=(g_1...g_(k-1))^(-1) g_0
    (g_(k+1)...g_n)^(-1).                            (3.2)
```

For fixed values of the other `n` roles this is one group element, and
Haar invariance makes the marginal uniform.  Thus every role is a hard
target and every proper role family is product.

Expanding (3.1) with (2.5) displays all sectors explicitly:

```text
K=sum_chi chi(g_0) product_(j=1)^n chi(g_j)
  +2 Tr[rho(g_0)^T rho(g_1)...rho(g_n)]
  +2(epsilon_0 product_(j=1)^n epsilon_j)
       Tr[rho(g_0)^T rho(g_1)...rho(g_n)].            (3.3)
```

All one-dimensional characters take values in `{+1,-1}`, so inversion at
role zero does not change their displayed factor.  Formula (3.3) confirms
that the hard graph really contains nonzero even and one-dimensional top
sectors.  Their absence from proper marginals must be proved, not assumed.

---

## 4. Exact MPS, product overlap, and projective norm

Fix `a,b in {1,2}`.  Under the remote Haar product marginal, define

```text
T_ab(g_1,...,g_n)=Q_ab(g_1...g_n).                   (4.1)
```

Matrix multiplication and (1.7) give exactly (0.4).  There are
`2^(n-1)` mutually orthogonal product-basis words, each with coefficient

```text
c_n=2^(-(n-1)/2).                                    (4.2)
```

Consequently

```text
||T_ab||_2^2=2^(n-1)c_n^2=1.                         (4.3)
```

This is an open-boundary bond-dimension-two MPS.  It is important not to
confuse its unit Hilbert norm with product calibration.

Let `f_j in L2(G)` be unit functions.  Project `f_j` to the `Q` block and
write its coefficient matrix as

```text
C_j=(<f_j,Q_pq>)_(p,q=1)^2.                          (4.4)
```

Then `||C_j||_F<=1`, and contraction of (0.4) gives

```text
<T_ab,f_1 tensor...tensor f_n>
 =c_n(C_1...C_n)_ab.                                 (4.5)
```

Hence

```text
|<T_ab,tensor_j f_j>|
 <=c_n product_j ||C_j||_op
 <=c_n.                                              (4.6)
```

Compatible matrix units attain equality.  Thus the injective, or maximal
fully product, norm is exactly `c_n`.

The displayed path expansion has projective cost

```text
2^(n-1)c_n=2^((n-1)/2).                              (4.7)
```

Conversely, projective/injective duality and (4.3)--(4.6) give

```text
||T_ab||_pi >=<T_ab,T_ab>/||T_ab||_epsilon
             =1/c_n=2^((n-1)/2).                    (4.8)
```

So (4.7) is minimal and (0.5) follows.

The graph cochannel sends `Q_ab(g_0)` to `T_ab`, and therefore

```text
E_(lambda_r) Q_ab(g_0) T_ab(g_1,...,g_n)=1.          (4.9)
```

If another role is chosen as target, (3.2) writes it as an ordered product
of the other `n` roles with some inversions and a possible reversal.
On the real orthogonal representation, inversion is matrix transpose.
Transposition, reversal, and boundary relabeling are local orthogonal
changes of the coefficient bases.  They preserve (4.3), (4.6), and (4.8).
Thus every target parastrophe has the same exact MPS ledger.

For the project notation `r=n+1`, the gap is

```text
hard response=1,
best role-product response=2^(-(r-2)/2),
projective mass=2^((r-2)/2).                         (4.10)
```

---

## 5. A fixed `P/Q` frame is honestly private after alternating orientation

This is the main leakage audit.  Fix the two matchings `P,Q` which occur in
the crossed calculation.  Their union is a disjoint union of even
alternating cycles.  Orient each cycle first, call the two endpoints of
every `P` edge `L_i,R_i` according to that orientation, and only then
install (0.1) on that role.  In these installed coordinates, `P` pairs
`L_i` with `R_i` and `Q` has the form

```text
R_i -- L_(pi(i))                                     (5.1)
```

for a permutation `pi` of the `r` original roles.  Fixed points include a
doubled `P/Q` edge and cause no problem.

Delete the rematched role indexed by `k`.  The retained signs are exactly

```text
all R_i with i!=k,       all L_j with j!=pi(k).       (5.2)
```

There are `4(r-1)` retained signs.  We prove that restriction from the
support of `lambda_r` to (5.2) is a bijection.

The map

```text
ell:G->C_2^2,       ell(Phi(x))=(x_1,x_1x_3)         (5.3)
```

is a group homomorphism: its coordinates are the extra central character
and the permutation character.  Since both have order two, the graph
relation implies

```text
product_i x_(i,1)=1,
product_i (x_(i,1)x_(i,3))=1,                        (5.4)
```

where the product runs over all input and output roles.  The retained
`L` halves therefore recover the missing `x_1` and `x_3` uniquely.

After that recovery, every complete group symbol except possibly `g_k` is
known.  Indeed, the only missing `R` half is `R_k`.  Apply the appropriate
parastrophe (3.2), or (0.3) if `k=0`, to recover the whole symbol `g_k`.
Its quotient (5.3) agrees with the already recovered `L_k` by (5.4), and
the inverse map (1.6) then recovers `R_k` uniquely.

This is injective recovery.  Both finite sets have cardinality

```text
|supp(lambda_r)|=16^(r-1)=2^(4(r-1)),                (5.5)
```

so restriction is bijective.  Uniform graph measure is sent to the fair
product measure on (5.2).

Several consequences are worth spelling out.

1. Every `r-1` rematched-role marginal is exactly product, and hence every
   smaller rematched marginal is product.
2. The complete rematched law is itself a hard graph in every rematched
   target orientation, although its target operation need not be ordinary
   ordered multiplication.
3. Uniformity is at the level of the actual occurrence signs.  Therefore
   every nonconstant Walsh word on a proper rematched family has expectation
   zero.  This includes the one-dimensional characters (2.2), the block
   `x_1Q`, determinant/even sectors, and mixed sectors.  No Peter--Weyl
   truncation is being used.
4. The full `r`-role law still has top constraints such as (5.4) and the
   determinant-character constraint.  Proper privacy does not claim that
   the complete law is product.

The checker exhausts every permutation and every deleted edge for `r=3,4`
and also the cyclic family for `r=5`.  The proof above is uniform in `r`
and in the alternating-cycle structure of the one fixed `P/Q` frame.

### 5.1 Why the orientation must be installed with the frame

Freeze one `L/R` orientation and ask it to handle an unrelated third
matching containing same-side edges.  The preceding proof no longer
applies, and the failure can be literal.  At `r=3`, take the new matching

```text
(L_0,R_0),       (L_1,L_2),       (R_1,R_2).         (5.6)
```

Delete `(L_1,L_2)`.  The retained variables include every `R_i`, as well
as the full zeroth role.  The determinant character in (2.1) obeys on the
group graph

```text
product_(i=0)^2 (x_(i,2)x_(i,4))=1.                 (5.7)
```

Every factor in (5.7) is retained.  Thus this marginal is not fair
product.  Exact enumeration gives support `96`, rather than the required
`2^8=256`, on its eight retained signs.

There is no contradiction with the positive result: for the pair formed
by `P` and the matching in (5.6), one would orient their alternating cycles
anew and install the cube coordinates accordingly.  What is unavailable
is a single frozen encoding which promises privacy for all possible
rematchings simultaneously.  Any argument requiring such simultaneous
privacy needs an additional construction.

---

## 6. What the coordinatewise all-depth lift really proves

Let `V_d=[r]^d`, let

```text
Omega_d=G^(V_d),        mu_d=Haar product,            (6.1)
```

and define a joining `Lambda_d` of `r=n+1` external role arrays by taking
`X^1,...,X^n` independently with law `mu_d` and setting

```text
X^0(v)=X^1(v)...X^n(v)       for every v in V_d.      (6.2)
```

This construction is completely literal.  For any internal address face
`v_q=a`, restriction commutes with (6.2), so

```text
(pi_(q,a))_* Lambda_d=Lambda_(d-1).                  (6.3)
```

All iterated internal face restrictions commute.  Proper external-role
marginals are product `mu_d`, and the occurrence-rematching proof of
Section 5 applies independently at every address word.  Thus (6.1)--(6.3)
are a genuine all-depth local fair-cube/MPS stress.

They are not the cyclic ordered hierarchy required when the role axis is
itself promoted to the next address axis.  Flatten `Lambda_d` to a law on
cells `(i,v) in [r] x V_d`.  Fixing the oldest coordinate `i` leaves the
single role array `X^i`, whose law is

```text
Law(X^i)=mu_d=Haar product on G^(V_d).                (6.4)
```

The preceding intended cyclic law would be `Lambda_(d-1)`, which is a
nonproduct graph joining as soon as it has a role axis.  Therefore

```text
oldest/external face: fair product,
internal address face: preceding graph law.          (6.5)
```

Calling both sides of (6.5) the same `eta_d` loses a type and is false.
This is the exact local-versus-cyclic firewall.

---

## 7. Why a hard two-axis repair forces commutativity

Suppose one tries to construct a depth-two law on an `r by r` array
`(g_ij)` such that every ordered row and every ordered column has the hard
graph relation

```text
g_(i,1)...g_(i,r)=e,
g_(1,j)...g_(r,j)=e,                                 (7.1)
```

and the proper row/column slabs have the required product laws.  The open
corner

```text
h_ij=g_ij,       1<=i,j<=r-1                         (7.2)
```

is then iid Haar and in particular has full support.

The first `r-1` row constraints and column constraints force

```text
g_(i,r)=(h_(i,1)...h_(i,r-1))^(-1),
g_(r,j)=(h_(1,j)...h_(r-1,j))^(-1).                 (7.3)
```

The bottom-right corner computed from its column must equal the same corner
computed from its row.  Set all `h_ij=e` except

```text
h_(1,2)=a,             h_(2,1)=b.                    (7.4)
```

The column completion gives `ba`, while the row completion gives `ab`.
Thus compatibility for the full-support corner implies

```text
ab=ba       for every a,b in G.                      (7.5)
```

But signed permutation matrices in `D_8` include a quarter rotation and a
reflection which do not commute.  Hence the desired hard cyclic `eta_2`
does not exist for `D_8 x C_2`.

This obstruction is deliberately scoped.  It rules out the literal hard
ordered-group repair (7.1).  It does not rule out every soft channel,
mixture, entangled carrier, or hierarchy with a different nonlinear law.
It also does not invalidate the typed coordinatewise construction in
Section 6; that construction never asserts (7.1) in both address axes.

---

## 8. The off-diagonal-origin firewall is separate

One may put independent copies of (6.1) at the times of a Bernoulli shift
and apply (6.2) coordinatewise.  This makes `Lambda_d` a stationary mixing
joining of Bernoulli marginal systems.  It does not make `Lambda_d` an
off-diagonal cluster of separated powers of one of those systems.

Indeed, fixed Bernoulli cylinder windows shifted by a pairwise-separated
row are eventually disjoint, so their joint laws converge to product.  In
contrast, (4.9) is a fixed nonzero witness for `Lambda_d`; under product
law its value is zero.  The obvious Bernoulli realization therefore has no
such off-diagonal origin.

More generally, the algebra above starts from an abstract graph joining.
It does not derive that graph as a weak limit of

```text
Law((T^(p_i(m))x)_i)                                 (8.1)
```

for one mixing transformation and a signed pairwise-separated row.  Such a
derivation would be an additional theorem about same-source graph origin.

The two missing arrows must not be merged:

```text
abstract D8 graph -> cyclic all-address hierarchy      fails by Section 7;
abstract D8 graph -> one-T off-diagonal cluster        not constructed.    (8.2)
```

Even if some different recursive lift repaired the first arrow, the second
would remain.  Conversely, the missing dynamic origin does not weaken the
finite local stress in Sections 1--5.

---

## 9. Exact frontier

The `D_8 x C_2` block proves the following sharp negative lesson for the
current proof program:

```text
proper-product graph law
+ every target parastrophe
+ honest proper occurrence marginals for one fixed, alternately oriented
  P/Q frame
+ exact response one
does not imply a large role-product quadratic response.              (9.1)
```

The remote response may be a bond-two MPS with exact product overlap
`2^(-(r-2)/2)` and projective mass `2^((r-2)/2)`.

What (9.1) does not provide is equally precise:

```text
no common cyclic eta_d with every role/address face,
no separated one-transformation off-diagonal provenance,
no counterexample to universal twofold mixing implying all orders.    (9.2)
```

Accordingly, R-708's remaining exposure arrow cannot be justified from
local properness or from selected Peter--Weyl sectors alone.  It must use
the literal recursively proper cyclic hierarchy, the same-source
off-diagonal tag, or another property which excludes the MPS block.

---

## 10. Reproducibility

The companion checker is

```text
verify_r715_d8_z2_mps_firewall.py
```

It independently:

* enumerates the cube-to-group bijection and the signed-permutation group;
* verifies the four quadratic formulas and the complete sixteen-function
  Peter--Weyl basis, including the regular-character delta identity;
* exhausts the hard graph proper marginals and target recovery;
* checks the MPS path coefficient, Hilbert norm, displayed projective cost,
  and compatible-matrix-unit attainment;
* exhausts all bipartite `P/Q` permutations/deletions for `r=3,4`, cyclic
  deletions for `r=5`, and the same-side determinant leakage (5.6)--(5.7);
* checks the typed coordinatewise-face/oldest-face mismatch on a finite
  two-cell lift; and
* exhibits noncommuting `D_8` elements and the two incompatible square
  completions.

The checker uses only exact integer and rational arithmetic.
