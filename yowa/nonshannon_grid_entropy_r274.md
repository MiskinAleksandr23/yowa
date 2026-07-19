# R-274: grid-entropy curvatures, common-information balance, and the finite-partition barrier

## 0. Scope and exact outcome

Fix `r>=3` and put `s=r-1`.  This note audits information inequalities on
the ordered same-row Hamming hierarchy.  There is one exact all-depth
calculation which is stronger than the previously used one-sided Shearer
bound.

For an **exact finite diagram**, let `h_d` be the entropy of a depth-`d`
slab, and let

```text
Delta_d=r h_(d-1)-h_d                                (d>=1)       (0.1)
```

be the total correlation of its `r` innermost slabs.  Define the forward
and reverse entropy curvatures

```text
g_d =TC(the r outer faces of the target innermost slab
        | all s remote innermost slabs),

a_d =TC(the r outer remote-row vectors
        | the complete target innermost slab).                         (0.2)
```

The full forward and adjoint R-151 identities give

```text
g_d=Delta_(d+1)-s Delta_d,

a_d-s g_d=(s-1)(r Delta_d-Delta_(d+1)).                (0.3)
```

Consequently

```text
Delta_(D+1)=s^D Delta_1+
             sum_(d=1)^D s^(D-d)g_d,                 (0.4)

sum_(d=1)^D [a_d-sg_d]/r^d
 =(s-1)[Delta_1-Delta_(D+1)/r^D],                    (0.5)

sum_(d>=1)[a_d-sg_d]/r^d=(s-1)Delta_1.               (0.6)
```

All summands in `a_d` and `g_d` have explicit conditional-mutual-
information chain decompositions.  Thus (0.3)--(0.6) are genuine Shannon
LP certificates, not heuristic entropy-rate statements.

The identity isolates the exact common-information lemma which would close
this branch:

```text
scalar deterministic common data at level d
       => a_d<=s g_d.                                 (0.7?)
```

If (0.7?) held in every exact finite quotient, then
`Delta_(d+1)>=r Delta_d`; iteration would give

```text
h_d<=r^d h_0-d r^(d-1)Delta_1,                       (0.8)
```

which is impossible for large `d` unless `Delta_1=0`.  The hard tensor
code violates (0.7?) and has an exposed deterministic common factor,
exactly as desired.

However, (0.7?) is **not** a proved Shannon, Zhang--Yeung, DFZ, Ingleton,
Matús, or Gács--Körner consequence of the R-151 diagram.  R-151 supplies
two crossed Markov conditions, not a random variable which materializes
their mutual-information redundancy.  The usual double-Markov theorem
applies only after such a common variable has been supplied.  Producing it
from the sign of `a_d-sg_d` is the missing assertion, not an entropy lemma
which may be silently assumed.

There are two further sharp boundaries.

1. Random-order chain rules localize `g_d` only to cells with a **global,
   order-dependent conditioning set**.  A full-support noisy-parity secret
   puts its entire information in the last revealed share, so the average
   local term is `O(1/N)` although there is no finite deterministic common
   part.  Conditional mutual information is not monotone under deleting
   that conditioning set.
2. In a general standard system, a finite cell partition is not a
   sufficient statistic for the full remote slab.  The exact R-151
   conditional independences hold on the full process spaces.  Finite
   block projections recover them by martingale convergence at every
   **fixed** depth, but no block size works uniformly through unbounded
   depth.  Therefore (0.6) cannot be transferred to one fixed finite
   partition without an additional uniform-sufficiency theorem.

These are the exact reasons that the non-Shannon/common-information route
does not presently close the least-order induction.  The calculations
below also give the sharp tests requested in the branch assignment.

All entropies are in bits.  Conditional total correlation is

```text
TC(Z_0,...,Z_(q-1)|W)
 =sum_i H(Z_i|W)-H(Z_0,...,Z_(q-1)|W).                (0.9)
```

It is nonnegative and is allowed to be `+infinity` only outside the finite
diagram of Sections 1--7.

---

## 1. The exact finite Hamming diagram

Let `A_d` be a finite random array indexed by `[r]^d`, with entropy
`h_d=H(A_d)`, and put `A_0` for one finite cell.  Assume that, at every
available depth, the following finite probability statements hold.

1. In the distinguished innermost direction, every proper family of the
   `r` complete slabs is a product of copies of `A_(d-1)`.
2. Every complete outer face has law `A_(d-1)`.
3. The full forward and adjoint R-151 conditional-independence identities
   hold between outer faces and innermost slabs.

This is exactly the entropy/CI package of R-151/R-220 when the relevant
state spaces themselves are finite.  It is stronger than taking one
arbitrary finite partition of an infinite process; Section 8 records that
distinction.

At depth `d`, write the innermost slabs as

```text
Z_0,Z_1,...,Z_s,                                      (1.1)
```

with `Z_0` the target and `B=(Z_1,...,Z_s)` the remote coalition.  Proper
slab product gives

```text
H(B)=s h_(d-1),
H(Z_0|B)=h_d-s h_(d-1).                               (1.2)
```

Put

```text
u_d=h_d-s h_(d-1)=H(Z_0|B),
v_d=h_d-h_(d-1)=H(B|Z_0).                             (1.3)
```

The second formula follows from the entropy chain rule.  In particular

```text
Delta_d=r h_(d-1)-h_d=h_(d-1)-u_d,                   (1.4)
v_d-s u_d=(s-1)Delta_d.                              (1.5)
```

No independence between all newest outer faces is assumed in this
notation.  Only the literal innermost proper-product direction is used.

---

## 2. Forward curvature and its exact localization

Inside the next array `A_(d+1)`, decompose the target innermost slab into
its `r` newest outer faces:

```text
Z_0=(X_0,...,X_s).                                    (2.1)
```

For each `i`, let `B_i` be the vector of the `s` corresponding outer
faces in the remote innermost slabs.  Thus the whole remote coalition is
`B=(B_0,...,B_s)` after reordering coordinates.

The forward R-151 identity is precisely

```text
Law(X_i|B)=Law(X_i|B_i),                              (2.2)
```

and the latter is the depth-`d` target-given-remotes kernel.  Therefore

```text
H(X_i|B)=u_d                                           (all i). (2.3)
```

Since

```text
H(X_0,...,X_s|B)=u_(d+1),                             (2.4)
```

we get the first exact curvature identity.

### Proposition 2.1 (forward entropy curvature)

```text
g_d:=TC(X_0,...,X_s|B)=r u_d-u_(d+1)>=0,             (2.5)
Delta_(d+1)=s Delta_d+g_d.                           (2.6)
```

#### Proof

Equation (2.5) is (0.9) together with (2.3)--(2.4).  Substituting
`u_d=h_(d-1)-Delta_d` from (1.4) gives (2.6).  QED.

This is the exact LP certificate for (2.6).  For any permutation `pi` of
`[r]`, the chain rule gives the finer decomposition

```text
g_d=sum_(k=1)^(r-1)
 I(X_(pi(k));X_(pi(0)),...,X_(pi(k-1))|B).            (2.7)
```

Average (2.7) over all `r!` permutations.  This is a symmetric sum of
elemental conditional mutual informations, all with coefficient
`1/r!`.

There is also a cellwise random-order decomposition.  Let the face `X_i`
contain `N=r^(d-1)` physical cells or lower blocks, and choose an order
`sigma_i` of them.  Expanding each term of (2.7),

```text
I(X_i;X_J|B)
 =sum_(ell=1)^N I(X_(i,sigma_i(ell));X_J
      |B,X_(i,sigma_i(1)),...,X_(i,sigma_i(ell-1))). (2.8)
```

Equations (2.7)--(2.8) express `g_d` as a finite sum of nonnegative terms
on physical subfaces.  Under full Hamming transitivity, averaging also
over the `sigma_i` makes the *marked cell* uniform.  It does **not** make
the conditioning sigma-algebra local: it contains the complete remote
coalition, whole previously exposed faces, and a random initial segment
of the current face.

Iterating (2.6) proves (0.4).  It also shows that `g_d=0` is the exact
minimal-growth equality case `Delta_(d+1)=sDelta_d`.

---

## 3. Reverse curvature and the balance identity

Now group all `s` remote slabs by outer face:

```text
B=(Y_0,...,Y_s),
Y_i=(the s remote faces in outer row i).              (3.1)
```

The adjoint R-151 identity says

```text
Law(Y_i|X_0,...,X_s)=Law(Y_i|X_i).                   (3.2)
```

The row `(X_i,Y_i)` has the preceding depth law, hence

```text
H(Y_i|X_0,...,X_s)=H(Y_i|X_i)=v_d.                  (3.3)
```

The complete reverse conditional entropy is

```text
H(Y_0,...,Y_s|X_0,...,X_s)=v_(d+1).                 (3.4)
```

### Proposition 3.1 (reverse entropy curvature)

```text
a_d:=TC(Y_0,...,Y_s|X_0,...,X_s)
    =r v_d-v_(d+1)>=0.                               (3.5)
```

It has the same permutation and cellwise chain decompositions as
(2.7)--(2.8), with `X` and `Y` interchanged.

Combining (1.5), (2.5), and (3.5) gives the central balance.

### Theorem 3.2 (finite and infinite curvature balance)

For every `d>=1`,

```text
a_d-sg_d=(s-1)(rDelta_d-Delta_(d+1)).                (3.6)
```

Consequently, for every finite `D`,

```text
sum_(d=1)^D [a_d-sg_d]/r^d
 =(s-1)[Delta_1-Delta_(D+1)/r^D].                   (3.7)
```

Moreover

```text
Delta_(D+1)/r^D ->0,                                 (3.8)
```

so (0.6) follows.

#### Proof

Subtract `s(2.5)` from (3.5):

```text
a_d-sg_d
 =r(v_d-su_d)-(v_(d+1)-su_(d+1)).                   (3.9)
```

Use (1.5) at levels `d,d+1` to obtain (3.6).  Divide by `r^d`
and telescope to get (3.7).

For (3.8), put `e_d=h_d/r^d`.  Entropy subadditivity gives
`e_d<=e_(d-1)`, so `e_d` has a limit.  Since

```text
Delta_(d+1)/r^d=r(e_d-e_(d+1)),                     (3.10)
```

the expression tends to zero.  QED.

Equations (3.6)--(3.7) identify the exact theorem-strength gap.  If one
could prove

```text
a_d<=s g_d                                            (3.11)
```

whenever the matched target/remote channel at level `d` has scalar
deterministic common-data algebra, then (3.6) would give
`Delta_(d+1)>=rDelta_d`.  Iterating the entropy recursion

```text
h_d=r h_(d-1)-Delta_d                                (3.12)
```

would prove (0.8).  The hard/common-data alternative would then be passed
to the existing multiplicative-domain endpoint theorems.

No proof of (3.11) is supplied by Shannon submodularity: it is a sign
condition on a difference of two nonnegative conditional total
correlations.  Conditional mutual information has no monotonicity which
would compare the two sides.

---

## 4. What zero forward curvature really says

There is a complete finite equality classification which is useful and
must not be overstated.

Let

```text
K_d(dx|b)=Law(X_0,...,X_s in dx | B=b)               (4.1)
```

be the target-slab conditional kernel at level `d+1`, and let
`K_(d-1)(dx_i|b_i)` be the preceding face kernel.

### Proposition 4.1 (tensorized-kernel equality case)

```text
g_d=0
```

if and only if, for almost every remote configuration `b`,

```text
K_d(dx_0,...,dx_s|b)
 =product_(i=0)^s K_(d-1)(dx_i|b_i).                 (4.2)
```

#### Proof

Conditional total correlation is the averaged KL divergence

```text
g_d=integral D(K_d(.|b) || product_i K_d^i(.|b))dP_B(b).
                                                                    (4.3)
```

It vanishes exactly when the conditional law is the product of its
conditional marginals.  Forward R-151 identifies the `i`-th marginal
with `K_(d-1)(.|b_i)`, proving (4.2).  QED.

Thus `g_d=0` is a fresh-noise tensorization statement.  It is stronger
than a scalar entropy equality.  It is still not, for arbitrary
alphabets, a proved deterministic Latin/medial operation or a
multiplicative-domain vector.

### 4.1 Binary Lancaster classification

There is a complete binary test.  Suppose the whole base state is one
fair sign and the line law is

```text
P_rho(x_0,...,x_s)=2^(-r)(1+rho product_i x_i),
|rho|<=1.                                             (4.4)
```

Then the target-given-remotes kernel is

```text
E(X_0|X_1,...,X_s)=rho product_(j=1)^s X_j.          (4.5)
```

If `g_1=0`, (4.2) constructs the target column by independent uses of
(4.5) down its rows, from `s` independent input columns of law `P_rho`.
The output top moment is therefore

```text
rho^r product_(j=1)^s E product_(i=0)^s X_i^j
 =rho^(r+s)=rho^(2r-1).                              (4.6)
```

But its prescribed marginal is again `P_rho`.  Hence

```text
rho=rho^(2r-1),                                      (4.7)
```

so

```text
rho=0 or |rho|=1.                                    (4.8)
```

The soft interval `0<|rho|<1` has strictly positive `g_1`.  Pinsker gives
the quantitative finite-alphabet bound

```text
g_1 >=(rho-rho^(2r-1))^2/(2 ln 2),                  (4.9)
```

because the actual and tensorized laws have the displayed difference in
the expectation of a unit sign character.

This calculation does not apply to a general standard transformation by
calling one marked sign its whole state.  The full remote process can
carry response components invisible to that one sign; Section 8 explains
the exact finite-factor issue.

### 4.2 Affine finite-group equality case

The same conclusion holds in the standard affine-noise family.  Let `G`
be a finite abelian group and

```text
K(y|x_1,...,x_s)=nu(y-c-sum_j alpha_jx_j),           (4.10)
```

where the `alpha_j` commute.  A fresh tensorized square replaces the
noise by

```text
nu'=nu*(alpha_1)_*nu*...*(alpha_s)_*nu.              (4.11)
```

If the line law is fixed by this operation, `nu'=nu`.  Fourier transform
gives

```text
hat nu(chi)=hat nu(chi)product_j hat nu(alpha_j^*chi). (4.12)
```

For every nonzero coefficient on the left, all factors on the right have
modulus one.  Such a character is deterministic under the corresponding
noise measure and supplies a finite common quotient.  If no nontrivial
coefficient survives, `nu` is Haar on the relevant quotient and the top
interaction is product there.  Thus the affine equality case is
product-or-hard.

Neither the binary nor affine calculation classifies arbitrary stochastic
kernels.  Replacing that missing classification by the word
"Yang--Baxter", "medial", or "standard" would be circular.

---

## 5. Why random-order localization does not descend to a fixed star

The chain decomposition (2.7)--(2.8) has a sharp full-support stress.
For `N>=3`, let `(U_1,...,U_N)` be fair signs with law

```text
P_epsilon(u)=2^(-N)(1+epsilon product_(j=1)^N u_j),
0<|epsilon|<1.                                       (5.1)
```

Every proper marginal is product, the support is complete, and its
Gács--Körner common part across every nontrivial split is scalar.  Its
total correlation is

```text
d(epsilon)=1-h_2((1+epsilon)/2)>0.                   (5.2)
```

For every ordering `sigma`,

```text
I(U_(sigma(k));U_(sigma(1)),...,U_(sigma(k-1)))=0
                                                      (k<N), (5.3)

I(U_(sigma(N));U_(sigma(1)),...,U_(sigma(N-1)))
 =d(epsilon).                                        (5.4)
```

Thus a uniformly marked share receives average chain information
`d(epsilon)/N`, although the full secret remains fixed.  More explicitly,

```text
I(U_1;U_2)=0,
I(U_1;U_2|U_3,...,U_N)=d(epsilon).                   (5.5)
```

This is the exact conditional-MI nonmonotonicity obstruction to replacing
the global conditioning set in (2.8) by a fixed cell-star sigma-algebra.
Strict positivity and absence of finite deterministic common data do not
give a depth-uniform local lower bound.

The same example can be repeated conditionally over a latent sign.  If
`Theta` is fair and `V_k=Theta E_k` with iid nondegenerate noises, every
finite joint law has full support and no finite decoder, while the
empirical mean of countably many `V_k` recovers `Theta`.  Hence an
exchangeable/localization argument naturally produces an **infinite
directing tail**, not a finite multiplicative-domain vector.  This is the
entropy version of the face-tail alternative in R-270.

---

## 6. Hard tensor, finite soft towers, and syndrome tests

### 6.1 The hard tensor code is the equality stress

Let `W` be an `(r-1)`-dimensional parity hyperplane over a finite field,
and at depth `d` take a Haar hard coordinate in `W^(tensor d)`.  Add an
independent exposed noise coordinate of entropy `b` to every cell.  If
the hard one-cell entropy is `a`, then

```text
h_d=s^d a+r^d b,
Delta_d=s^(d-1)a,
u_d=r^(d-1)b.                                        (6.1)
```

Consequently

```text
g_d=0,
a_d=(s-1)s^(d-1)a.                                   (6.2)
```

Substitution in (0.6) gives

```text
sum_(d>=1)a_d/r^d=(s-1)a=(s-1)Delta_1.              (6.3)
```

Thus every bit of the bottom defect is stored in reverse curvature, while
the forward kernel tensorizes exactly.  The hard coordinate is a finite
deterministic common factor.  Since this is an actual linear probability
model, it satisfies every universal non-Shannon inequality and also
Ingleton.  Any proposed inequality contradicting (6.1)--(6.2) is invalid.

### 6.2 Strict-positive finite-depth completions

R-181/R-232 and the arbitrary finite-depth correction theorem R-187 give,
for every prescribed `D`, strictly positive nonzero soft diagrams with all
proper slabs, complete forward/adjoint channels, and pair-face identities
through depth `D` (for `r=3`).  Their permitted soft radius may shrink
with `D`.

At one square the R-181 strict-positive Lancaster density has six forced
first-order row/column parity characters.  Orthogonality of those
characters gives

```text
Delta_2=3Delta_1+O(rho^4),
g_1=Delta_1+O(rho^4)                                 (r=3), (6.4)
```

with the exact R-181/R-232 laws lying on the nonnegative side of the
tested tensorization inequality.  The different R-232 conditional-common-
syndrome square has

```text
Delta_2=4Delta_1+O(rho^4)                             (r=3), (6.5)
```

so it also lies strictly on that side.  These are useful sanity checks,
not a proof of (3.11).  The finite-depth theorem shows that no bounded list of
Shannon, Zhang--Yeung, DFZ, Matús, common-information, or support-positive
constraints can close the argument at a fixed depth.

### 6.3 R-255/R-260 and the noisy syndrome secret

The sparse R-255/R-260 Fourier tables have a Bessel/Gram obstruction only
after one uses an unbounded family of adjacent planes.  At every fixed
depth they are strictly positive for a sufficiently small nonzero
parameter.  Their plane-parity information is concentrated in a complete
face secret, so the local cell chain terms do not add independently.

R-261's syndrome formulation makes the entropy loss explicit.  Row and
column syndrome vectors `R,C` obey the deterministic common-information
identity

```text
product_i R_i=product_j C_j=:S.                      (6.6)
```

For any prescribed syndrome marginals,

```text
H(R,C)<=2H(R)-H(S),                                  (6.7)
```

with equality when `R` and `C` are conditionally independent over `S`.
The uniform affine cell lift adds exactly `(r-1)^2 log 2` bits in the
binary plane.  Thus the only saving over naive row-plus-column addition
is the entropy of the common complete-face syndrome `S`.

The soft common-parity construction of R-261/R-232 has full cell support,
but `S` is decoded only from a complete row family or complete column
family; no proper coalition sees it.  Repeating this mechanism through
unbounded depth produces precisely the tail-to-finite descent problem,
not a contradiction from (6.7).

---

## 7. Common-information and named-inequality audit

For a finite pair `(U,V)`, the Gács--Körner common part is the connected
component of the support bipartite graph.  The double-Markov theorem says:
if

```text
I(U;Z|V)=I(V;Z|U)=0,                                 (7.1)
```

then all information which `(U,V)` has about `Z` factors through that
common part.  If the support graph is connected, `Z` is independent of
`(U,V)`.

This theorem is legitimate but does not prove (3.11).  At one R-151
square the available conditions are crossed:

```text
I(X_i;Y_(-i)|Y_i)=0,
I(Y_i;X_(-i)|X_i)=0.                                 (7.2)
```

They involve two different candidate variables `Y_(-i)` and `X_(-i)`.
To apply (7.1), one first needs a single random variable `Z` which
materializes their shared redundancy.  General mutual information is not
the entropy of a deterministic common random variable; full-support noisy
parity is the standard counterexample.

The constrained non-Shannon inequalities obtained by copy lemmas and the
Matús families can exploit (7.1) once the double-Markov variable exists.
They do not manufacture that variable from the numerical positivity of
`a_d-sg_d`.  Doing so would assert that all positive multivariate
redundancy is Gács--Körner common information, which is false.

Ingleton has no universal status on entropic vectors.  Adding it as an LP
constraint is nevertheless harmless to the hard stress because (6.1) is
linear-representable plus modular.  Zhang--Yeung and DFZ inequalities are
universal and therefore hold automatically on every explicit soft law in
Section 6.  No enumeration of them can invalidate an actual probability
distribution.

For an arbitrary polymatroid, (2.5), (3.5), and (3.7) remain formal
Shannon consequences whenever the displayed CI equalities are imposed.
Nonrepresentable polymatroids can only enlarge the Shannon feasible cone.
Conversely, restricting to representable polymatroids leaves the hard
tensor ray (6.1).  Thus neither relaxation supplies (3.11).

---

## 8. The finite-partition quantifier barrier

The preceding entropy telescope is exact for finite random variables whose
full conditional kernels satisfy R-151.  A general standard system does
not automatically give such a quotient.

Let `alpha` be a finite partition of the base process, and project every
cell of the Hamming array to its `alpha`-name at time zero.  R-151 says
that, for a target test `f(alpha)`, conditioning on the **complete remote
process slabs** leaves a response in the corresponding complete face.
It does not say that conditioning on only the remote `alpha`-cells is
sufficient.  Information elsewhere in the remote process can improve the
posterior.

Let `alpha^[−L,L]` be the finite orbit-block partition.  Since the orbit
blocks generate the factor process,

```text
E(f | alpha^[−L,L] remote slabs)
 ->E(f | complete remote slabs)                      (8.1)
```

in `L^2` and in conditional entropy as `L->infinity`.  For every fixed
depth `D`, there are only finitely many R-151 faces and tests, so one may
choose `L=L(D,epsilon)` making the finite CI defects smaller than
`epsilon` through that depth.

There is no estimate in twofold mixing or in R-151 which is uniform in
`D`.  The physical pullbacks and the required sufficient partitions move
with depth.  Therefore one cannot:

1. fix `L` and assert the exact finite CIs at all depths;
2. take `D->infinity` in (3.7) and afterwards take `L->infinity`;
3. exchange these two limits using entropy upper semicontinuity.

A uniform sufficient-factor theorem would itself be an origin-sensitive
all-depth statement.  Without it, (0.6) is a rigorous theorem for exact
finite diagrams and a fixed-depth approximation tool for the standard
system, not a completed induction.

This also audits finite measurable algebras: approximation error for a
fixed set is uniform under one measure-preserving translate, but posterior
sufficiency error is not uniform over the growing family of remote
Hamming slabs.

---

## 9. Zero-entropy and rate tests

Nothing above converts sparse Hamming entropy into ordinary time entropy.
After Pinsker localization, every finite joining and every finite
conditional-replica grid can have entropy rate zero.  Dividing the finite
identities by a consecutive time-window length then gives only `0=0`.

More sharply, a zero-entropy process can be exactly recoverable from a
whole infinite noisy output path even when the one-letter channel is
strictly positive.  Thus one-letter full support or a one-letter
strong-data-processing constant does not exclude a process
multiplicative domain.  Conversely, an abstract softening

```text
eta_c=c(product joining)+(1-c)eta                    (9.1)
```

can have scalar one-row multiplicative domain while every finite replica
joining still has zero entropy and the infinite empirical replica tail
recovers the response parameter.  This is the exact R-253 stress.

The `r^d` physical Hamming times may be superlacunary and have zero density
in intervals.  A positive entropy deficit per Hamming cell therefore does
not imply positive Kolmogorov--Sinai entropy.  No Cesaro, density-one, or
entropy-rate substitute appears in (0.1)--(0.6).

---

## 10. Quantifier and endpoint audit

1. Every time-normalization issue occurs before the finite Hamming law is
   formed.  The entropy identities are indifferent to positive or negative
   physical times and do not exchange nested limits.
2. `g_d` and `a_d` are ordinary finite conditional mutual informations,
   not rates or subsequential averages.
3. The chain localization (2.8) retains its complete random conditioning
   set.  It is never replaced by a bounded star.
4. `g_d=0` gives the tensor kernel (4.2), not automatically a Latin map,
   a Yang--Baxter relation, or an MD vector.
5. The binary and affine equality classifications are asserted only under
   their displayed hypotheses.
6. The hard tensor code is an endpoint stress, not a counterexample to
   multiple mixing.  The finite soft completions are not claimed to arise
   from one fixed mixing transformation through all depths.
7. The desired sign inequality (3.11) is explicitly unproved.  Calling it
   a common-information inequality would merely rename the missing
   theorem.
8. A tail directing variable is not a finite factor.  Descent to one fixed
   observable is a separate step and is not obtained from standardness of
   the probability space.
9. The exact finite-partition approximation order is: fix depth and tests,
   enlarge the block partition, then pass to the limit.  No conclusion is
   taken after reversing that order.

## 11. Registry verdict

The strongest new rigorous object is the two-curvature balance
(0.3)--(0.6), together with the exact random-order localization and
tensorized-kernel equality classification.  It identifies one precise
route to a complete contradiction:

```text
one-orbit same-row origin
 -> materialized finite common information whenever a_d>s g_d
 -> finite MD/norm-one factor
 -> existing hard-endpoint exclusion.                (11.1)
```

The first arrow in (11.1) is not an entropy inequality currently proved
here.  Abstract crossed Markov squares, finite-depth soft completions,
noisy parity secrets, infinite directing tails, zero-entropy processes,
and the finite-partition order of limits all survive the established
ledger.  Reopening this family requires an origin-specific theorem which
either proves (3.11) on scalar-MD levels with uniform finite-partition
control, or descends the positive curvature imbalance to one fixed
finite common observable.
