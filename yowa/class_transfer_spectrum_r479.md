# R-479: the full cycle-class transfer spectrum and the tensorization audit

## 0. Scope and outcome

Fix `r>=5`.  R-467 treats one cycle type at a time in the first
all-fiber-two sector.  This note sums all cycle types and diagonalizes the
resulting central operator exactly.

Let `c(pi)` denote the number of cycles of `pi in S_r`, including fixed
points, and let

```text
w(pi)=2^(r-c(pi)).                                      (0.1)
```

On `ell2(S_r)` use right convolution

```text
(Wf)(sigma)=sum_(pi in S_r)w(pi)f(sigma pi).           (0.2)
```

The conclusions are the following.

1. If `lambda` is a partition of `r`, then the scalar of `W` on the
   `lambda`-isotypic component of the regular representation is

   ```text
   theta_lambda=product_(b in lambda)(1+2 cont(b)),    (0.3)
   cont(i,j)=j-i.
   ```

   This gives every irreducible eigenvalue, with regular multiplicity
   `(dim lambda)^2`.  The trivial eigenvalue is

   ```text
   theta_+=(2r-1)!!,                                  (0.4)
   ```

   and the largest absolute nontrivial eigenvalue is

   ```text
   theta_*=(2r-3)!!.                                  (0.5)
   ```

2. Removing the diagonal `sigma=tau` replaces `W` by `W-I`, hence replaces
   every eigenvalue by `theta_lambda-1`.  At tensor depth `d`, the full
   tensor operator has eigenvalues `product_a theta_(lambda_a)`, while
   removal of the one global diagonal replaces them by
   `product_a theta_(lambda_a)-1`.

3. One has the strict numerical spectral inequality

   ```text
   ||W||=(2r-1)!!<r^r.                                (0.6)
   ```

   Nevertheless it does not prove decay of the physical flat-pair
   coefficient.  Even for the transversal catalogue the unnormalized
   trace has `(r!)^d` diagonal energies.  More importantly, at depth at
   least two the complete all-fiber-two occurrence sum is not the trace
   against `W^(tensor d)`: independently recoloring the two edges at each
   axis rematches the two word tails.

4. The exact tensor trace exists for a smaller, explicitly defined
   coordinatewise-transversal catalogue.  A two-axis all-fiber-two word
   pattern is exhibited which belongs to the physical occurrence sum but
   to no such transversal Gram entry.  The failure occurs before taking
   limits.  Chronological ordered limits prevent repairing it by applying
   the one-axis formula successively, because after the first axis the two
   occurrence slots carry different moving tail tests.

5. Neither cumulant subtraction nor R-172's single-cell zero-face identity
   kills the trivial isotype.  An explicit rank-one positive semidefinite
   Gram family, invariant under every class, inversion, transpose, and
   simultaneous relabeling symmetry, lives entirely in that isotype and
   has a nondecaying normalized off-diagonal trace.  It is an implication
   stress, not a claimed one-`T` hierarchy.

Thus the all-type central spectrum has a large and exact gap, but the
physical pair sector neither tensorizes into that operator nor annihilates
its Perron component by any identity presently certified.

---

## 1. The Jucys--Murphy factorization

In the real group algebra of `S_r` put

```text
J_1=0,          J_k=sum_(1<=i<k)(i k),   2<=k<=r.    (1.1)
```

The Jucys identity is

```text
product_(k=1)^r(x+J_k)=sum_(pi in S_r)x^(c(pi))pi.   (1.2)
```

For completeness, (1.2) follows inductively.  Given `rho in S_(r-1)`,
the term `x rho` leaves `r` as a new singleton cycle, while the term
`rho(i r)` inserts `r` immediately after `i` in the cycle of `rho`
containing `i`.  These alternatives give every permutation of `[r]`
once, and change the cycle count in precisely the displayed way.

Substitute `x=1/2` and multiply by `2^r`.  The central group-algebra
element which represents (0.2) is therefore

```text
Z_r=sum_pi 2^(r-c(pi))pi
   =product_(k=1)^r(1+2J_k).                          (1.3)
```

On a Young seminormal basis vector of shape `lambda`, `J_k` acts by the
content of the box occupied by `k`.  The product in (1.3) is independent
of the tableau, and hence is central with scalar

```text
theta_lambda=product_((i,j) in lambda)(1+2(j-i)).    (1.4)
```

No factor is zero, since every factor in (1.4) is an odd integer.  In the
regular representation the `lambda`-isotypic space has dimension
`(dim lambda)^2`, which proves the full spectral statement.

For example, at the first relevant arity `r=5`, in dominance order the
eigenvalues are

```text
lambda        (5)  (4,1)  (3,2)  (3,1,1)
theta          945  -105    -15      45

lambda        (2,2,1)  (2,1,1,1)  (1,1,1,1,1)
theta              9          -45             105.   (1.5)
```

### Proposition 1.1 (the first two spectral radii)

For `r>=2`,

```text
max_lambda |theta_lambda|=(2r-1)!!,                  (1.6)
max_(lambda!=(r))|theta_lambda|=(2r-3)!!.             (1.7)
```

The first maximum is attained by the row partition `(r)`.  The second is
attained by `(r-1,1)` and `(1^r)`.

#### Proof

The kernel of `W` is nonnegative and every row sum is

```text
sum_pi w(pi)=theta_(r)=(2r-1)!!,                     (1.8)
```

so the first equality follows either from (1.4) and the triangle
inequality or from the Perron eigenvector.

Here is an elementary sharp audit of the second equality.  For a box `b`
write

```text
a_b=|1+2 cont(b)|.                                   (1.9)
```

If `lambda!=(r)`, then for every `1<=k<=r-2` at least `k+1` boxes have
content in the band

```text
-k<=cont(b)<=k-1.                                    (1.10)
```

Indeed, take the first `min(lambda_1,k)` boxes of the first row and the
first `min(lambda'_1,k+1)` boxes of the first column.  All of them lie in
(1.10).  If their union has at least `k+1` boxes, we are done.  Otherwise
necessarily `lambda_1<k`, `lambda'_1<k+1`, and
`lambda_1+lambda'_1-1<k+1`.  Every box of the whole diagram then has
content between `1-lambda'_1` and `lambda_1-1`, hence lies in (1.10), and
there are `r>=k+2` such boxes.

Consequently at most `r-k-1` of the numbers `a_b` are at least `2k+1`.
Thus the increasing rearrangement of `(a_b)` is coordinatewise bounded
by

```text
1,1,3,5,...,2r-3.                                   (1.11)
```

Multiplication gives (1.7).  For `(r-1,1)` the contents give
`theta=-(2r-3)!!`; for `(1^r)` the absolute value is the same.  QED.

Since the arithmetic mean of `1,3,...,2r-1` is `r`, strict AM--GM gives

```text
(2r-1)!!<r^r                 (r>=2).                 (1.12)
```

This is the proposed strict spectral-radius inequality.

---

## 2. Exact diagonal deletion and tensor spectra

The matrix entry of `W` is, up to the harmless inverse convention,

```text
W_(sigma,tau)=w(sigma^(-1)tau).                      (2.1)
```

Because `w(id)=1`, deleting the single diagonal term `sigma=tau` gives

```text
W^circ=W-I,                                          (2.2)
```

with irreducible eigenvalues

```text
theta_lambda^circ=theta_lambda-1.                    (2.3)
```

The matrix `W-I` has nonnegative off-diagonal entries and zero diagonal.
Hence

```text
||W-I||=(2r-1)!!-1.                                  (2.4)
```

On the orthocomplement of the trivial representation, Proposition 1.1
gives the exact norm

```text
max_(lambda!=(r))|theta_lambda-1|=(2r-3)!!+1,         (2.5)
```

attained on `(r-1,1)`.

At depth `d` put

```text
G_d=(S_r)^d,            W_d=W^(tensor d).             (2.6)
```

The irreducibles of `G_d` are indexed by
`bold lambda=(lambda_1,...,lambda_d)`, and

```text
Theta_(bold lambda)=product_(a=1)^d theta_(lambda_a).
                                                               (2.7)
```

Deleting only the one global diagonal `bold sigma=bold tau` gives

```text
W_d^circ=W^(tensor d)-I_(G_d),                       (2.8)

Theta_(bold lambda)^circ
 =product_a theta_(lambda_a)-1.                      (2.9)
```

The trivial eigenvalue and the exact largest eigenvalue off the all-trivial
isotype are respectively

```text
theta_+^d-1,
theta_+^(d-1)theta_*+1.                              (2.10)
```

The second number is attained by taking one factor `(r-1,1)` and all
other factors trivial.  Notice the exact unshifted ratio

```text
theta_*/theta_+=1/(2r-1).                            (2.11)
```

Deleting the diagonal independently in every tensor coordinate would
instead give `(W-I)^(tensor d)`.  It is different from (2.8).

There is a further distinction for the quadratic Hoeffding sector.  If
`bold pi=(pi_1,...,pi_d)` is the relative transversal tuple, the two word
addresses in role `i` coincide precisely when

```text
i in intersection_(a=1)^d Fix(pi_a).                (2.12)
```

Thus requiring a distinct pair in every role gives the kernel

```text
k_d(bold pi)
 =product_a w(pi_a)
   1_(intersection_a Fix(pi_a)=emptyset).            (2.13)
```

Even within the transversal catalogue this is not obtained merely by
subtracting the global identity in (2.8).  For `d=1`, (2.13) retains only
derangements, whereas `W-I` retains every nonidentity permutation,
including those with fixed points.  For `d>=2`, (2.13) is invariant under
simultaneous conjugation of all coordinates but not under independent
conjugations; it is not a central tensor power to which (2.7) applies.

---

## 3. The exact trace which does exist

Fix finite marked rows `m_0,...,m_d`, a bounded real centered `h`, and
`bold sigma=(sigma_1,...,sigma_d) in G_d`.  Define the coordinatewise
transversal monomial

```text
H_(bold sigma)(m_0,...,m_d)
 =product_(i in [r]) h o T^[p_i(m_0)
                   +sum_(a=1)^d p_(sigma_a(i))(m_a)].             (3.1)
```

Let

```text
A_d(bold sigma,bold tau)
 =<H_(bold sigma),H_(bold tau)>_(L2(mu)).             (3.2)
```

Then `A_d` is a positive semidefinite Gram matrix and, before taking any
limit,

```text
Tr(A_d W^(tensor d))
 =sum_(bold sigma,bold tau)
    [product_a 2^(r-c(sigma_a^(-1)tau_a))]
    <H_(bold sigma),H_(bold tau)>.                   (3.3)
```

Deleting the global entry `bold sigma=bold tau` replaces the right side
by

```text
Tr(A_d(W^(tensor d)-I)).                             (3.4)
```

Equations (3.3)--(3.4) are exact, and finite sums allow every licensed
ordered limit to pass through them.  At `d=1`, alternating edge coloring
and the multiplicity calculation of R-467 identify (3.3) with the full
all-fiber-two occurrence sum.  At `d>=2`, (3.3) is only the
coordinatewise-transversal rematching catalogue.  It is not the complete
physical occurrence sum.

The spectral expansion of (3.4) is also exact.  If
`P_(bold lambda)` is the isotypic projection, then

```text
Tr(A_d(W_d-I))
 =sum_(bold lambda)
   (Theta_(bold lambda)-1)Tr(A_dP_(bold lambda)),     (3.5)

Tr(A_dP_(bold lambda))>=0.                           (3.6)
```

For the trivial projection `P_+=(|G_d|)^(-1)mathbf 1mathbf 1^*`, its
energy is

```text
Tr(A_dP_+)
 =|G_d|^(-1)||sum_(bold sigma)H_(bold sigma)||_2^2.  (3.7)
```

Nothing in positivity makes (3.7) zero.

The estimate supplied by the spectral radius is only

```text
r^(-rd)|Tr(A_d(W_d-I))|
 <=r^(-rd)(theta_+^d-1)Tr(A_d).                     (3.8)
```

Even if every `H_(bold sigma)` has norm at most one,
`Tr(A_d)<=|G_d|=(r!)^d`, so the exponential factor is essentially

```text
[r! (2r-1)!!/r^r]^d
 =[(2r)!/(2^r r^r)]^d,                              (3.9)
```

which is greater than one for every `r>=2`.  The strict inequality
`theta_+<r^r` therefore does not by itself control the trace appearing in
the physical normalization.

---

## 4. Why the complete pair occurrence sum does not tensorize

At one axis, an ordered occurrence map

```text
theta:[r] times {0,1}->[r]                           (4.1)
```

with every label used twice has a 2-regular bipartite incidence graph.
Alternating coloring produces two permutations.  The one-axis monomial is
unchanged when the two incident edges at a role are exchanged, because
the two factors have the same remaining offset.  This is the exact reason
the R-467 class trace works.

At two axes, the two edge exchanges rematch different tails.  The
following explicit pattern proves that the failure is not merely a
counting issue.  Read labels modulo `r` and define

```text
theta_1(i,0)=i,          theta_1(i,1)=i+1,            (4.2)

theta_2(i,0)=i,          theta_2(i,1)=i+1,   i!=0,
theta_2(0,0)=1,          theta_2(0,1)=0.              (4.3)
```

Every label occurs exactly twice on each axis, and the two complete word
addresses in every role are distinct.  Suppose this unordered word pair
tuple occurred in a Gram entry (3.2).  Choose in every role one endpoint,
and let `epsilon_i` record whether the original slots were exchanged.  On
axis one the selected labels and their complements are both permutations
only if

```text
epsilon_0=epsilon_1=...=epsilon_(r-1).                (4.4)
```

Indeed a cyclic binary word containing a transition `1,0` produces a
repeated label; absence of such a cyclic transition forces it to be
constant.  On axis two the same argument gives

```text
epsilon_i+1_(i=0) mod 2   is constant in i.           (4.5)
```

Equations (4.4)--(4.5) are incompatible.  Hence this physical
all-fiber-two pattern is absent from the support of every transversal
Gram entry in (3.3).

This is a literal monomial obstruction.  To see it without possible
additive coincidences, take a base `B>2r` and assign the three scale
offsets

```text
p_i^(0)=iB^2,       p_j^(1)=jB,       p_k^(2)=k.     (4.6)
```

The time `iB^2+jB+k` records the role and both labels injectively.  In the
Bernoulli shift coordinate algebra the resulting products are distinct
Walsh monomials.  Thus no weighted reindexing of (3.3) can manufacture
the monomial (4.2)--(4.3).

The ordered-limit version of the same obstruction is the one already
visible in R-467.  After an inner row limit, a label `j` carries a function

```text
F_j=product_i (U^(outer offset of occurrence 0)h)^a_(ij,0)
                  (U^(outer offset of occurrence 1)h)^a_(ij,1).  (4.7)
```

The two outer offsets in (4.7) are generally different.  Exchanging the
two incident inner edges now replaces

```text
(U^a h)(U^b h)   by   (U^(a+q)h)(U^(b-q)h),          (4.8)
```

not by the same product.  Moreover, once the inner limit has been taken,
the functions in (4.7) are moving top-synergy tests, so applying the
one-axis R-467 formula to the next noninnermost axis would exchange the
chronological limits.  Hence neither finite recoloring nor ordered-limit
iteration yields `W^(tensor d)` for the complete physical sum.

The actual flat quadratic coefficient is still larger: it includes axes
whose label multiplicities are not all two.  The counterexample above lies
inside the all-fiber-two-on-every-axis subfamily, so adding the remaining
patterns cannot repair the proposed exact tensor identity.

---

## 5. Cumulants and the R-172 identity do not remove the Perron isotype

Let `g_i` be centered pair-Hoeffding observables in the `r` role blocks of
a proper-product joining.  For every set of roles `I` with
`emptyset!=I!=[r]`,

```text
E product_(i in I)g_i=product_(i in I)Eg_i=0.        (5.1)
```

Therefore the moment--cumulant formula has no surviving proper partition
and gives

```text
kappa(g_0,...,g_(r-1))=E product_i g_i.              (5.2)
```

Thus cumulant subtraction does not project away the trivial permutation
isotype.  The subtraction in `q=S^2-E(S^2)` removes repeated-cell and
one-cell pieces.  Global identity deletion (2.8) records only part of
that removal, as (2.12)--(2.13) emphasize; neither operation is the
projection `P_+` in (3.7).

R-172 proves that the response tensor on **single-cell factors** is

```text
c_d(u_0,...,u_(r-1))
 =Phi 1_(u_0=...=u_(r-1)).                           (5.3)
```

Every `H_(bold sigma)` in (3.1), however, is a complete `r`-cell
top-synergy observable.  The R-172 full-`L2` audit explicitly leaves such
synergy layers outside the face-orthogonality theorem.  Consequently
(5.3) supplies no equation saying

```text
sum_(bold sigma)H_(bold sigma)=0.                    (5.4)
```

The hard parity Gram `A=I` gives a concrete finite check: its trivial
energy (3.7) is positive, although its total nontrivial-cycle traces vanish
by cancellation among isotypes.  Thus even the model in which every
cycle coefficient vanishes does not annihilate the trivial component
itself.

---

## 6. A PSD stress with all class and transpose symmetries

Put

```text
n_d=|G_d|=(r!)^d,        a=(2r-1)!!,                 (6.1)

alpha_d=r^(rd)/[n_d(a^d-1)].                         (6.2)
```

For `r>=5` one has `0<alpha_d<=1`.  To verify this without asymptotics,
put

```text
Q_r=r!a/r^r=(2r)!/(2^r r^r).
```

Then

```text
Q_(r+1)/Q_r=(2r+1)(r/(r+1))^r>1,
```

because `(1+1/r)^r<3<2r+1`, and `Q_5=36.288`.  Since also
`r!<=r^r`, this gives `r!(a-1)>r^r`.  Therefore

```text
(r!a)^d-(r!)^d
 >=[r!a-r!]^d>=r^(rd).                               (6.3)
```

Let `Z` be one centered Rademacher variable and, for every
`bold sigma in G_d`, set

```text
V_(bold sigma)=sqrt(alpha_d) Z.                      (6.4)
```

Its Gram matrix is

```text
B_d=alpha_d mathbf 1 mathbf 1^*.                     (6.5)
```

It is positive semidefinite, has diagonal at most one, and is invariant
under simultaneous left or right translation, independent left/right
class averaging, inversion, coordinate permutations, and the transpose
map which exchanges the marked axes.  It therefore satisfies every
positivity, conjugacy-class, and transpose symmetry used in R-467.

Nevertheless

```text
r^(-rd)Tr(B_d(W^(tensor d)-I))
 =r^(-rd)alpha_d n_d(a^d-1)=1.                      (6.6)
```

The stress lives entirely in the all-trivial isotype.  If one wants to
record the R-172 single-cell sector simultaneously, take an orthogonal
direct sum with a cell-response space satisfying (5.3).  Since R-172
places no cross equation between that cell space and the top-synergy Gram
in (6.5), every listed identity remains exact.

Matrix (6.5) is not asserted to arise from products of cells in a single
mixing automorphism.  Its role is narrower and rigorous: positivity,
class symmetry, transpose symmetry, global-diagonal deletion, bounded
diagonal energy, and the single-cell R-172 identities do not imply
annihilation of the Perron component or decay of the normalized trace.
Any successful use of the spectrum must first prove a new one-`T`
identity which controls (3.7), and must separately overcome the physical
rematching obstruction of Section 4.

---

## 7. Quantifier and circularity audit

1. The Jucys--Murphy calculation is finite representation theory and uses
   no convergence or mixing hypothesis.
2. Equations (3.3)--(3.4) hold at a fixed finite depth before any limit.
   They are asserted only for the coordinatewise-transversal catalogue.
3. Pattern (4.2)--(4.3) has pairwise distinct endpoints in every role and
   is all-fiber-two on both axes.  Its exclusion from (3.3) is a finite
   simultaneous-coloring contradiction, not a limiting claim.
4. The one global diagonal, the coordinatewise diagonals, and the
   rolewise equal-address locus are distinguished in (2.8)--(2.13).
5. The AM--GM inequality (1.12) is not turned into a trace contraction;
   the catalogue dimension in (3.9) and the explicit stress (6.6) retain
   the missing energy.
6. Cumulant subtraction is evaluated using the exact proper-product
   marginals.  No assumption that pairwise independence implies joint
   independence is made.
7. The PSD stress is labeled as an implication test and not as an
   off-diagonal joining of one transformation.

**Status.**  Completed the full all-cycle irreducible spectrum, exact
global-diagonal and tensor spectra, sharp high-isotype gap, finite
transversal trace, explicit two-axis non-tensorization theorem, cumulant
and R-172 audits, and a normalized PSD Perron-isotype stress.  The
spectral gap does not close the physical all-pair sector.
