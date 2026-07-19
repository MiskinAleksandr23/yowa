# R-055: convex gliding humps, hybrid grids, and selector fusion

## 0. Verdict

Mazur and Banach--Saks convexification can be made completely compatible
with a least-order bad off-diagonal sequence.  The strongest useful output
is an exact **diagonal hybrid-grid lemma**.  After thinning, every finite
grid obtained by choosing the `i`th time from one of several source tuples
has the following limiting correlation tensor:

```text
                    c,  if all source labels are equal,
Lambda(j_1,...,j_s) =
                    0,  otherwise.                         (0.1)
```

Here `s=r-1`, the test at the origin may be the fixed weak limit `h`, and
`c=||h||_2^2>0`.  At the same time the coupled averages of the composite
products converge strongly to `h`.

This is genuine off-diagonal information, but it points in the wrong
direction for convex fusion.  A convex average of the whole composites
uses one common selector and retains `c`; multiplying separately
convexified coordinates uses independent selectors and retains only their
collision probability.  For uniform selectors this is `K^(1-s)` and
tends to zero.  Derandomizing a common-selector average only selects one
of the original bad tuples.  Taking norms or higher moments expands into
ordinary separated correlations of order `2s,3s,...`, rather than a
lower-order correlation.

A complementary splice makes the obstruction especially sharp.  It turns
the common weak component into two weakly null sequences whose cross Gram
matrix is asymptotically `c delta_(jk)`.  Thus a synchronized moving pair
has a nonzero coefficient, whereas every diffuse pair of convex blocks
has coefficient tending to zero.  This is precisely the sparse WAP
diagonal marker, and noisy parity arrays realize it with actual bounded
random variables (even with every proper marginal product).

Consequently gliding humps, Hilbert uniform convexity, Gram positivity,
finite hybrid splicing, and ordinary derandomization do not force either a
local root plateau or a coefficient of two fixed observables.  The first
unavailable assertion is a provenance-sensitive theorem saying that the
common selector in (0.1) can be standardized to a fixed finite orbit
template, or that a sparse diagonal hybrid grid cannot have one-generator
graph origin.  Neither assertion follows from the convex geometry below;
for a fixed order it has the strength of eliminating the original bad
sequence.

## 1. Least-order setup and signed-time normalization

Assume that `r>=3` is the least failed order and put `s=r-1`.  Expanding
indicators around their means and using mixing at every lower order gives
real functions

```text
f_0,...,f_s in L^infinity(mu),
integral f_i dmu=0,       ||f_i||_infinity<=1,          (1.1)
```

and integer tuples which, after subtracting their zeroth time, satisfy

```text
n_0(m)=0,
min_(0<=i<j<=s)|n_i(m)-n_j(m)| -> infinity,
integral f_0 product_(i=1)^s U^(n_i(m))f_i dmu -> delta !=0.
                                                               (1.2)
```

The common translation is legitimate for arbitrary positive and negative
times.  Replacing `f_0` by its negative if necessary, take `delta>0`, and
write

```text
H_m=product_(i=1)^s U^(n_i(m))f_i.                     (1.3)
```

After a subsequence,

```text
H_m -> h weakly in L^2,
integral h dmu=0,
<f_0,h>=delta,
h !=0.                                                  (1.4)
```

The uniform `L^infinity` bound lets us take the same subsequence weak-star
in `L^infinity`; hence `h in L^infinity` and `||h||_infinity<=1`.  In
particular `h` is a legitimate fixed test observable.  Put

```text
c=||h||_2^2>0,       w_m=H_m-h.                         (1.5)
```

Then `w_m ->0` weakly.

## 2. Simultaneous gliding hump and hybrid diagonalization

For a selected source index `j`, abbreviate

```text
x_(i,j)=U^(n_i(m_j))f_i,          1<=i<=s.              (2.1)
```

A selector is a vector `alpha=(alpha_1,...,alpha_s)` of source labels, and
its hybrid composite is

```text
H_alpha=product_(i=1)^s x_(i,alpha_i).                  (2.2)
```

The next theorem is the main positive result of this route.

### Theorem 2.1 (diagonal hybrid-grid gliding hump)

Let `(g_a)_(a>=1)` be a countable `L^2`-dense family of bounded real
functions containing `h`, and let `(eta_j)` decrease to zero so fast that

```text
sum_(j>=1) j^(s+2) eta_j < infinity.                    (2.3)
```

There is a subsequence `(m_j)` such that:

1. every new remote time is far from zero and from every previously
   selected remote time:

   ```text
   min{|n_i(m_j)|,
       |n_i(m_j)-n_k(m_j)| : i<k,
       |n_i(m_j)-n_k(m_l)| : l<j} >=j;                  (2.4)
   ```

2. the residuals and the primitive coordinate translates are gliding
   humps:

   ```text
   |<w_(m_j),w_(m_l)>| <=eta_j,
   |<x_(i,j),x_(i,l)>| <=eta_j       (l<j);             (2.5)
   ```

3. the diagonal selectors approximate the weak limit,

   ```text
   |<g_a,H_(j,...,j)>-<g_a,h>| <=eta_j       (a<=j);    (2.6)
   ```

4. every nonconstant selector whose largest label is the new label is
   small:

   ```text
   |<g_a,H_alpha>| <=eta_j
   ```

   whenever `alpha in {1,...,j}^s`, `max_i alpha_i=j`, `alpha` is not
   constant, and `a<=j`.                                (2.7)

Consequently, for every fixed `g in L^2`,

```text
<g,H_(j,...,j)> -> <g,h>,                               (2.8)

<g,H_alpha> ->0                                         (2.9)
```

along every sequence of nonconstant selectors for which the largest
source label tends to infinity.

#### Proof

Suppose `m_1,...,m_(j-1)` have been chosen.  There are only finitely many
conditions in (2.4)--(2.7) at stage `j`.

Conditions (2.4) follow from the original pairwise separation.  Each
`n_i(m)` escapes every fixed integer, and the differences inside the new
tuple escape zero.  Conditions (2.5) follow respectively from
`w_m ->0` weakly and from twofold mixing of the centered `f_i`.
Condition (2.6) is weak convergence.

It remains to justify (2.7), which is where least-order minimality is used.
Fix a nonconstant `alpha` with largest label `j`, and put

```text
I={i:alpha_i=j}.                                        (2.10)
```

Then `I` is nonempty and proper.  All factors with indices outside `I`,
together with `g_a`, form one fixed bounded observable

```text
G=g_a product_(i notin I)x_(i,alpha_i).                 (2.11)
```

while the candidate `m` tends down the original sequence.  Thus the
quantity in (2.7) is

```text
integral G product_(i in I) U^(n_i(m))f_i dmu.          (2.12)
```

This is a correlation of `|I|+1` separated clusters.  Since
`1<=|I|<=s-1`, its order is at most `s<r`.  Mixing at all lower orders
applies, and its limit is

```text
(integral G dmu) product_(i in I)(integral f_i dmu)=0.  (2.13)
```

Choose the candidate far enough to meet all finitely many requirements.
Induction constructs the subsequence.  Approximation by the dense family,
using the uniform `L^2` bound on every hybrid, gives (2.8)--(2.9).  No
ordering or sign restriction on the times was used.  QED.

### Corollary 2.2 (arbitrarily large finite diagonal tensors)

For every `K` and `epsilon>0`, one can choose `K` source tuples whose union
of remote times is pairwise `K`-separated and for which

```text
| integral h H_alpha - c 1_(alpha_1=...=alpha_s) |
    <epsilon                                               (2.14)
```

for every `alpha in {1,...,K}^s`.

Indeed, take a sufficiently late consecutive block of labels in Theorem
2.1.  This conclusion is stronger than merely having large Gram matrices:
it records every coordinatewise splice and shows that all proper splices
can be made small simultaneously.

## 3. What Mazur and Banach--Saks actually retain

Define the coupled convex block and the separately convexified coordinate
blocks by

```text
G_N=(1/N)sum_(j=1)^N H_(j,...,j),                       (3.1)

F_(i,N)=(1/N)sum_(j=1)^N x_(i,j).                       (3.2)
```

### Lemma 3.1 (strong coupled convergence, strong coordinate extinction)

After the thinning in Theorem 2.1,

```text
G_N ->h strongly in L^2,                                (3.3)
F_(i,N)->0 strongly in L^2       (1<=i<=s).             (3.4)
```

#### Proof

Expanding the squared norm of `N^(-1)sum_j w_(m_j)`, (2.5) gives

```text
||G_N-h||_2^2
 <= N^(-2)sum_j||w_(m_j)||_2^2
    +2N^(-2)sum_(l<j)eta_j ->0.                         (3.5)
```

The same calculation, using the second part of (2.5), proves (3.4).  This
is the Hilbert-space Banach--Saks proof with all time and hybrid
requirements imposed during the same gliding-hump recursion.  QED.

The two operations in (3.1) and (3.2) are not interchangeable.  The first
uses one common random label `J` in every coordinate:

```text
G_N=E_J product_i x_(i,J).                              (3.6)
```

The product of (3.2) uses independent labels:

```text
product_i F_(i,N)
 =E_(J_1,...,J_s) product_i x_(i,J_i).                  (3.7)
```

By (3.3),

```text
integral h G_N dmu ->c.                                 (3.8)
```

By either (3.4) and the uniform `L^infinity` bounds, or by expanding the
hybrid tensor in (2.14),

```text
integral h product_i F_(i,N)dmu ->0.                    (3.9)
```

More precisely, the diagonal contribution to (3.9) is

```text
c * P(J_1=...=J_s)=c N^(1-s),                           (3.10)
```

and the total off-diagonal error is `o(1)` by (2.3).

The same ledger works for probability weights `(a_j)`.  A coupled selector
retains

```text
sum_j a_j integral h H_(j,...,j) approximately c,       (3.11)
```

whereas independent coordinate selectors retain only

```text
c sum_j a_j^s.                                          (3.12)
```

For diffuse weights `max_j a_j->0`, (3.12) tends to zero.  Thus strong
convexification succeeds precisely by retaining a hidden common selector.
Forgetting that selector loses the defect; retaining it no longer gives a
single graph tuple.

### Derandomization audit

Derandomization supplies no extra configuration here.  If an average in
(3.6) has nonzero correlation, one may select a label `j`, but that returns
the already known original bad tuple.  If a probability law on selector
vectors gives a nonzero expectation against (2.14), it must put mass on the
selector diagonal.  Selecting a contributing vector again returns a
constant selector.  A product selector law has vanishing diagonal mass;
a common-label law has diagonal mass one but is a randomized coupling, not
an ordinary off-diagonal graph joining.

Root-of-unity polarization does not change this conclusion.  The identity

```text
sum_j a_j H_(j,...,j)
 =E_z product_(i=1)^s
      [sum_j a_j^(1/s) z_j x_(i,j)]                    (3.13)
```

holds when the independent `z_j` are uniform `s`th roots of unity.  A
chosen phase in (3.13) produces block-dependent sums of many translates,
not translates of fixed observables.  Expanding it back into ordinary
tuples again leaves only the diagonal terms.  Their `L^infinity` bounds
also grow with the block size under the normalization in (3.13), so no
uniform measurable-set approximation is available.

## 4. Complementary splicing produces the WAP diagonal kernel

Fix a nonempty proper subset `S` of `{1,...,s}` and pair late source labels
`p_l<q_l`.  Define complementary hybrids

```text
K_l=product_(i in S)x_(i,p_l)
    product_(i notin S)x_(i,q_l),                       (4.1)

L_l=product_(i in S)x_(i,q_l)
    product_(i notin S)x_(i,p_l).                       (4.2)
```

Both selectors are nonconstant, so Theorem 2.1 gives

```text
K_l ->0 weakly,       L_l ->0 weakly.                   (4.3)
```

On the synchronized diagonal, commutativity gives the exact identity

```text
K_l L_l=H_(p_l,...,p_l) H_(q_l,...,q_l).                (4.4)
```

Choose `p_l,q_l` from the residual gliding-hump sequence.  Then

```text
<K_l,L_l> ->c.                                          (4.5)
```

Since both sequences in (4.3) are weakly null, a further gliding-hump
thinning, imposed symmetrically, gives

```text
<K_j,L_k> -> c 1_(j=k)                                  (4.6)
```

in the sense that the diagonal tends to `c` and every off-diagonal entry
can be bounded by `eta_(max(j,k))`.  The same thinning can make the
self-Gram off-diagonal entries of both sequences small.  Hence

```text
(1/N)sum_j K_j ->0 strongly,
(1/N)sum_j L_j ->0 strongly,                            (4.7)
```

while

```text
(1/N)sum_j <K_j,L_j> ->c.                               (4.8)
```

The inner product of the two convex averages tends to zero: the common
label in (4.8) has been decoupled.  Therefore hybrid splicing does not
descend to two fixed observables.  It replaces a rank-one common component
among the `H_j` by an identity matrix between two moving weakly null
families.

Notice also that every `K_l` and `L_l` still contains `s` primitive moving
factors.  Splicing repartitions the `2s` factors in (4.4); it does not
reduce their number.  Applying twofold mixing to (4.5) would incorrectly
treat these moving composites as fixed observables.

## 5. Norms and higher moments only raise the uncontrolled order

The strong convergence (3.3), together with uniform boundedness, implies
strong convergence in every finite `L^p`.  The same calculation applies
to averages over arbitrarily late blocks whose lengths tend to infinity.
For such a block average `G_B` and every even `p>=2`,

```text
integral G_B^p dmu -> integral h^p dmu>0.               (5.1)
```

Expanding the left side gives convex averages of

```text
integral product_(a=1)^p product_(i=1)^s
        U^(n_i(m_(j_a)))f_i dmu.                        (5.2)
```

Terms with repeated source labels have proportion `O(1/|B|)` and are
uniformly bounded.  Thus some terms with `p` distinct labels retain a
nonzero correlation.  Taking the blocks after label `L->infinity`, (2.4)
makes the entire union of times in (5.2) pairwise separated.  Hence the
selected terms form an ordinary pairwise-separated bad sequence of order
`ps`.

For `p=2` this is exactly the `2r-2` Gram amplification of R-025.  Larger
moments make the order still higher.  Complementary hybrid factorization
does not alter this count.  A Mazur argument therefore cannot serve as the
induction step `r -> r-1`; its norm identities move in the opposite
direction.

## 6. Failure to create a local root box

For two source labels `p,q`, consider the selector cube

```text
{p,q}^s.                                                (6.1)
```

With the fixed test `h`, its two constant corners have value approximately
`c`, while all `2^s-2` proper hybrid corners have value approximately zero.
For `K` labels, the bad set is the diagonal of a `K^s` selector grid, of
density

```text
K/K^s=K^(1-s) ->0.                                      (6.2)
```

The coordinate replacement from source `p` to source `q` is the moving
root displacement

```text
(n_i(m_q)-n_i(m_p)) rho_i.                              (6.3)
```

These displacements can be arbitrarily large and unrelated across `i`.
The grid is neither a box made from fixed roots nor a plateau around a bad
point.  Root-box telescoping from R-052 requires control of all intermediate
unit-root translates; convex fusion supplies only the sparse corners in
(6.1).  There is no legitimate passage from (6.1) to the growing local
boxes required there.

## 7. Adversarial models

### 7.1 Hilbert/WAP marker

Let

```text
H=C e_0 direct_sum l^2(N),       v_j=e_0+e_j.           (7.1)
```

Then

```text
v_j ->e_0 weakly,
(1/N)sum_(j<=N)v_j ->e_0 strongly,
<v_j,v_k>=1+delta_(jk).                                 (7.2)
```

At a complementary split take `K_j=L_j=e_j`.  Their cross matrix is
exactly `delta_(jk)`, both sequences are weakly null, and all diffuse
convex averages tend strongly to zero.  The function `delta_(jk)` is the
standard WAP diagonal marker: both iterated limits are zero, while the
moving diagonal is one.  Thus Hilbert positivity, every Gram determinant,
Mazur, Banach--Saks, and the WAP double-limit property all coexist with the
selector obstruction.

### 7.2 Noisy XOR realization with bounded random variables

The marker is not merely a Hilbert artefact.  Fix `0<rho<=1`.  Let `Z` be
a fair sign.  For each `j`, let `N_j` be an independent sign with
`E N_j=rho`, and let

```text
A_(1,j),...,A_(s-1,j)
```

be independent fair signs, all variables independent apart from the
definitions below.  Put

```text
X_(i,j)=A_(i,j)                         (i<s),
X_(s,j)=Z N_j product_(i<s)A_(i,j).                    (7.3)
```

For every selector `alpha`, direct cancellation of the fair signs gives

```text
E[ Z product_(i=1)^s X_(i,alpha_i) ]
 =rho 1_(alpha_1=...=alpha_s).                          (7.4)
```

Every proper marginal of `(Z,X_(1,j),...,X_(s,j))` is product.  The
diagonal composites are

```text
H_j=product_i X_(i,j)=Z N_j,                            (7.5)
```

so

```text
H_j ->rho Z weakly,
(1/N)sum_(j<=N)H_j ->rho Z strongly.                    (7.6)
```

For `rho=1`, every `H_j` is already exactly the same fixed sign `Z`; even
individual strong convergence of the composites does not reveal a
two-point correlation among the primitive variables.  For `rho<1` the
law has full support and the residuals are orthogonal.  Shamir/MDS coset
arrays give the same phenomenon over larger alphabets.  These are static
probability tests rather than counterexamples among mixing `Z`-actions;
they show exactly which convex and marginal-independence implications are
false.

### 7.3 Superlacunary shapes and the root marker

Take formal time shapes, for example,

```text
n_i(m)=2^(2^(sm+i)).                                    (7.7)
```

Every bounded-complexity integer relation among distinct tail coordinates
is absent.  In particular, no common shift makes two different composite
shapes into translates of one fixed finite template, and a hybrid
replacement supplies no bounded root displacement.  Convex weights change
coefficients but create no new time positions, so they cannot defeat this
formal obstruction.

The sparse mixed-derivative marker of R-052 realizes the same geometry at
the level of all currently established root-lattice identities: it has
isolated separated spikes, zero fixed-root slices and collision
boundaries, vanishing root-box means, and a `delta_(jk)` diagonal/iterated
matrix.  Thus any proposed local-plateau conclusion based only on
convexity, WAP, lower-order boundary limits, or mixed-difference
telescoping is false.  What remains untested by that marker is precisely
singular one-generator graph origin.

## 8. Comparison with R-025, R-045, and R-052

### R-025 (Gram positivity)

Theorem 2.1 strengthens the configuration ledger surrounding the R-025
Gram lemma: one may impose strong convex blocks and simultaneously control
every proper coordinate splice.  The result is not a matched alignment;
Corollary 2.2 and (4.6) show that splicing manufactures the exact sparse
identity kernel which R-025 could not exclude.  Formula (5.2) confirms the
order count `2r-2` and its higher-moment analogues.

### R-045 (global explained-variance extremality)

R-045 has extra information absent here: near a global cap, a finite row
decoder is nearly a common statistic of the row and its directing
variable.  Generic Mazur minimality gives only a common weak component and
does not make any individual `H_j` close to `h`.  Conversely, the hybrid
grid explains why even an exact common row syndrome need not standardize:
the syndrome can be carried by the common selector.  Independent splicing
loses it, while retaining it gives a block/pro decoder.  The noisy XOR
model attains both phenomena exactly.  Thus R-055 supplies no missing
finite-complexity bound for R-045.

### R-052 (mixed-root derivatives)

The selector diagonal in (6.2) is an explicit anti-plateau.  Convex
fusion makes a large sparse grid but gives no intermediate unit-root
values and no positive-density root box.  It therefore cannot turn the
ordinary bad sequence into the local mean stability that would contradict
R-052 telescoping.  The WAP marker is the sharp functional model of this
failure.

## 9. Exact unresolved assertion and status

A successful continuation of this route would have to prove at least one
of the following genuinely new statements from one-generator graph origin:

1. **selector standardization:** the common selector in arbitrarily large
   diagonal hybrid grids admits a fixed finite orbit-block decoder whose
   complexity is bounded independently of the grid;
2. **template compactness modulo shifts:** complementary hybrids with
   coefficient (4.5) contain fixed finite templates, with a remote common
   shift difference, so ordinary twofold mixing applies;
3. **origin-sensitive anti-diagonal inequality:** a graph-origin tensor
   cannot approximate (2.14) for arbitrarily large `K`, even though bounded
   probability tensors and WAP/Hilbert models can;
4. **localization:** a nonzero diagonal hybrid value forces nonzero mean on
   a growing unit-root box rather than only on the sparse selector grid.

No one of these follows from Mazur's lemma, Banach--Saks, Gram positivity,
uniform convexity, lower-order mixing, or finite derandomization.  In the
fixed-order setting, forbidding the diagonal entry in (2.14) is the original
order-`r` conclusion; merely renaming it a compactness or localization
lemma would be circular.  The route is therefore blocked at a
theorem-strength, graph-origin selector-standardization step.  Reopen it
only if a new invariant controls the orbit-template complexity of the
convex blocks or couples approximation error to that complexity.
