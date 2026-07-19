# R-899: off-surface Ramsey propagation needs genuinely scalar-`Z` input

## 0. Verdict

**NO OFF-SURFACE RELEASE / DIRECT CONTAINMENT IS FALSE BY R-898 / AN EXACT
ALL-ARITY MOMENT-SUPPORT FIREWALL BLOCKS PURE MULTILINEARITY AND POSITIVITY /
A MIXING ZERO-ENTROPY `Z^2` LEDRAPPIER FIREWALL HAS A LITERAL STRICT
TWO-PACKET GRAM / THE LISTED GROUP-GENERAL PREMISES DO NOT FORCE
PROPAGATION / ONLY A SCALAR-`Z`-SPECIFIC LEMMA REMAINS.**

R-898 proves that, after a legal thinning, the selected bad packet surface
itself contains no admissible `tilde-Sigma_(2s-1)` set.  The only possible
Ramsey rescue is therefore dynamical propagation to configurations outside
the selected surface.

No such propagation follows from the presently available algebra.  There are
two exact firewalls.

1.  The R-875 common/private parity law has a stronger support property than
    previously recorded.  Among distinct physical variables, a moment is
    nonzero only when its support is a union of complete packet rows; without
    the root, the number of rows must also be even.  In particular every
    selected two-row `2s` moment equals `rho^2`, while every other distinct
    `2s` moment is exactly zero.  This is a genuine positive probability law
    with all marginals of size at most `s` product.  It rules out any
    off-surface conclusion based only on multilinearity, finite polarization,
    moment positivity, Schur complements or Cauchy--Schwarz.

2.  There is a stationary firewall which retains much more of the desired
    provenance.  On the mixing zero-entropy Ledrappier `Z^2` Haar action,
    take two independent copies and fixed bounded centered readers

    ```text
    phi_1=chi^X_0,
    phi_2=alpha chi^X_0+beta chi^Y_0,
    alpha^2+beta^2=1,                 0<alpha<1.          (0.1)
    ```

    At the fully separated rows

    ```text
    (n_(1,j),n_(2,j))=(2^j e_1,2^j e_2),                 (0.2)
    ```

    the literal graph packets satisfy

    ```text
    xi_j=alpha chi^X_0+beta w_j,
    (w_j) orthonormal,
    xi_j ->alpha chi^X_0 weakly,
    ||xi_j||_2=1,
    <xi_i,xi_k>=alpha^2 in (0,1)       (i!=k).            (0.3)
    ```

    Thus it realizes the exact strict `s=2` scalar normal form, including
    fixed readers, one action, full physical separation, strong mixing and
    zero **`Z^2`-action** entropy.  Bergelson--Zelada simultaneously says that
    the ambient bad four-point correlation set contains no admissible
    `tilde-Sigma_3`.  Hence a propagation theorem using only facts valid for
    arbitrary mixing countable-abelian actions cannot exist.

The second firewall is **not** a `Z`-counterexample.  Its two remote times use
the independent directions `e_1,e_2`; no homomorphism from `Z` can place both
families on one scalar orbit.  Moreover zero entropy of a `Z^2` action is an
area-normalized statement and does not imply zero entropy for each cyclic
subaction.  It leaves open scalar-`Z` arguments using the total order/additive
chronology of one integer sequence, one-generator zero entropy and interval-
name complexity, or both.

The remaining sufficient lemma is therefore the explicitly group-specific

### `G_Ramsey-off-surface-scalar-Z-propagation(s)`

stated with exact quantifiers in Section 1.  It is open already at `s=2` and
is theorem-strength: together with Bergelson--Zelada it proves `G_s`.  R-899
proves neither this lemma, any `G_s`, nor Rokhlin's multiple-mixing
implication.

---

## 1. Exact target after the R-898 noncontainment theorem

Fix `s>=2` and the strict normal form of R-875/R-881 on a scalar `Z` action:

```text
xi_j=d^(-1) product_(a=1)^s U^(n_(a,j))phi_a,
||xi_j||_2^2 ->1,
<xi_i,xi_k> ->theta in (0,1) uniformly on late i<k.       (1.1)
```

All `phi_a` are fixed bounded centered nonzero readers and the physical times
are tail-fully separated.  Root the crossed coefficient at the first reader
of the left row.  For `g=(g_1,...,g_(2s-1)) in Z^(2s-1)`, define the fixed
bounded-reader correlation

```text
Lambda(g)=d^(-2) integral conjugate(phi_1)
  product_(a=2)^s U^(g_(a-1))conjugate(phi_a)
  product_(a=1)^s U^(g_(s-1+a))phi_a dmu.                (1.2)
```

Since every reader is centered, the product target is zero.  For a fixed
`0<epsilon<theta/2`, put

```text
Bad_epsilon={g:|Lambda(g)|>=epsilon}.                    (1.3)
```

The rooted packet surface `E={g(i,k):i<k}` is eventually contained in
`Bad_epsilon`.  R-898 proves that one may first thin the rows so that `E`
contains no admissible `tilde-Sigma_m` for any `m>=2`.  Consequently the old
on-surface admissibilization assertion is false.

Here is the exact surviving statement.

### `G_Ramsey-off-surface-scalar-Z-propagation(s)`

Under (1.1), after any legal thinning which retains the strict tail, there
exist `m=2s-1` vector sequences

```text
h^(r)_k in Z^m,                 r=1,...,m, k>=1,          (1.4)
```

admissible in the Bergelson--Zelada sense, such that

```text
sum_(r=1)^m h^(r)_(k_r) in Bad_epsilon
for every k_1<...<k_m.                                   (1.5)
```

The points in (1.5) are allowed, and after R-898 generally required, to lie
outside `E`.  The readers in (1.2) and the tolerance in (1.3) are frozen
before the sequences in (1.4) are selected.

The bounded-reader form of Bergelson--Zelada audited in R-892 says that the
good set for (1.2) is `tilde-Sigma^*_m`.  It must meet the admissible set
(1.5), contradicting (1.3).  Thus

```text
Bergelson--Zelada
 +G_Ramsey-off-surface-scalar-Z-propagation(s)
 ->G_s.                                                    (1.6)
```

This proves sufficiency only.  The propagation lemma is stronger than the
minimal no-strict-Gram statement `G_s` and is not derived here.

### 1.1 Finite reader palettes can be frozen

Finite polarization is not obstructed merely because it produces several
reader tuples.  The following elementary observation records the exact
usable scope.

Suppose an admissible sumset as in (1.5) is already available and there are
fixed correlations `Lambda_1,...,Lambda_M` such that at every ordered sum

```text
sum_(c=1)^M |Lambda_c(g)|^2 >=delta^2.                    (1.7)
```

At least one term is at least `delta/sqrt(M)`.  Color the corresponding
`m`-subset of indices by the least such `c`.  Infinite Ramsey and restriction
of every generator to one common infinite index set make the color constant.
The restricted generators remain admissible, and one fixed bounded-reader
bad set contains the entire restricted `tilde-Sigma_m`.

Therefore a **finite fixed** polarization palette may be Ramsey-frozen.  A
moving or infinitely growing reader catalogue cannot: Bergelson--Zelada
requires the reader tuple to be fixed.  More importantly, (1.7) on an
admissible sumset is itself the missing off-surface lower bound.

---

## 2. Why the standard operations stop at the selected Gram

The obstruction is not just a shortage of ingenuity in parametrizing `E`.
Each standard analytic operation has an exact one-way or typing limitation.

### 2.1 The ambient correlation is not positive definite

The row kernel

```text
C(i,k)=<xi_i,xi_k>                                        (2.1)
```

is positive semidefinite.  Its strict tail is the legitimate common/private
Gram `(1-theta)I+theta 11^*`.  But the `2s`-point function `Lambda(g)` on
`Z^(2s-1)` is not, in general, a positive-definite function of `g`.  Moment
positivity therefore gives PSD matrices only after the packet vectors have
already been chosen; it supplies no Bochner extension or lower bound for
`Lambda` at an unrelated ambient point.

### 2.2 Multilinearity and polarization change readers, not times

Expanding or polarizing a fixed correlation gives a finite linear
combination of correlations at the same physical configuration.  Currying a
whole packet into one reader makes that reader depend on the row's internal
gaps.  Neither operation turns the sums of the actual times `n_(a,j)` into
the `2s-1` independent admissible directions in (1.4).  Section 1.1 explains
how to freeze a finite reader palette **after** an admissible sumset exists;
it does not create that sumset.

### 2.3 Finite differences contain unknown off-surface terms

For an ambient shift `h`,

```text
Delta_h Lambda(g)=Lambda(g+h)-Lambda(g).                 (2.2)
```

The strict tail controls the second term only when `g in E`; it says nothing
about `Lambda(g+h)`.  Reversing (2.2) to lower-bound the unknown term requires
an additional equality, sign rule or near-extremality statement.  The strict
branch has none: its Schur defect is `theta(1-theta)>0`, not an equality case.

### 2.4 Cauchy--Schwarz and van der Corput are one-way here

For a Hilbert sequence, the identity

```text
||N^(-1)sum_(j<=N)xi_j||^2
 =N^(-2)sum_(i,k<=N)<xi_i,xi_k>                          (2.3)
```

recovers the already known common weak component `eta`.  Van der Corput
upper-bounds an average by averaged pair coefficients; it does not turn a
nonzero average into pointwise lower bounds at prescribed new group
configurations.  Moreover the row label `j` is not a group homomorphism:
`n_(a,j+h)-n_(a,j)` is a moving gap, not one fixed shift.  Repeated
Cauchy--Schwarz introduces more complete row blocks and higher moments.  It
does not delete the synchronous role support, and without a reversible
equality it cannot push a lower bound through the upper-bound chain.

### 2.5 IP, Szemeredi and Ramsey do not supply ambient additivity

The row-index complete graph is already homogeneous after the tail selector.
Ramsey thinning preserves this fact but does not raise its two ambient row
parameters to `2s-1` admissible summand directions.  Hindman or Szemeredi on
the indices would concern sums of row labels; there is no identity

```text
n_(a,i+j)=n_(a,i)+n_(a,j).                               (2.4)
```

The superlacunary thinning used in R-898 deliberately retains no such
compatibility.  Ambient density results are also silent because the selected
surface has density zero.  A dynamical theorem could still create new bad
points, but none of these combinatorial results creates the required
correlation lower bound.

---

## 3. Exact positive moment-support firewall at every arity

Fix `s>=2`, countably many rows and `0<rho<1`.  Let

```text
X                         be a fair sign,
B_j                       independent signs with E B_j=rho,
A_(a,j), 1<=a<s           independent fair signs,        (3.1)
```

all mutually independent, and put

```text
Y_(a,j)=A_(a,j)                                  (a<s),
Y_(s,j)=X B_j product_(a<s)A_(a,j),
H_j=product_(a=1)^s Y_(a,j)=X B_j.                       (3.2)
```

R-875 proves that every marginal of at most `s` physical variables is
product and that

```text
E[H_iH_k]=rho^2,                 i!=k.                   (3.3)
```

The following exact support rule is the new off-surface point.

### Lemma 3.1 (complete-row moment support)

For any finite set `I` of distinct physical labels `(a,j)`,

```text
E product_((a,j) in I)Y_(a,j) !=0                        (3.4)
```

only if, in every row touched by `I`, all `s` roles occur.  If `I` is the
union of exactly `q` complete rows, then

```text
E product_((a,j) in I)Y_(a,j)
 =0,                         q odd,
 =rho^q,                     q even.                     (3.5)
```

#### Proof

In a fixed row, if `Y_(s,j)` is absent then every selected fair mask
`A_(a,j)` occurs once, so the moment is zero unless the row is empty.  If
`Y_(s,j)` is present, its product contains every `A_(a,j)`; each such mask
has even exponent only when all the other `s-1` roles are also present.
Thus every nonempty row must be complete.  A complete row contributes
`H_j=XB_j`.  The product over `q` rows has expectation
`E[X^q] product_j E[B_j]`, which is (3.5).  QED.

In particular, among sets of exactly `2s` distinct physical variables,

```text
moment=rho^2       for a union of two complete rows,
moment=0           for every other support.              (3.6)
```

This is not merely a formal cumulant table: (3.1)--(3.2) is a positive
probability law.  Its nonzero Fourier supports form the even complete-row
code and remain in that code under products/symmetric differences.  Hence
multilinearity, finite polarization, positivity, Schur conditioning and
finite Cauchy--Schwarz manipulations cannot, from the advertised marginal
ledger alone, force a nonzero `2s` moment on an off-row support.  They may
produce higher moments on unions of four, six, ... complete rows, but those
retain the same synchronous block geometry.

This model is not stationary graph provenance.  Its purpose is the exact
negative implication

```text
lower product faces +strict PSD packet Gram +moment positivity
 ->off-surface bad correlation                              FALSE. (3.7)
```

The next section shows that adding general abelian stationarity, strong
mixing and zero action entropy is still insufficient.

---

## 4. A literal strict graph packet in a mixing zero-entropy `Z^2` action

### 4.1 The Ledrappier Haar system

Let `G=Z^2`, with basis `e_1,e_2`, and let

```text
L={x in F_2^G:
   x_g+x_(g+e_1)+x_(g+e_2)=0 mod 2 for every g in G}.    (4.1)
```

Give the compact group `L` Haar measure and let `G` act by translations.
Write

```text
chi_g(x)=(-1)^(x_g).                                     (4.2)
```

Then

```text
chi_g chi_(g+e_1) chi_(g+e_2)=1.                        (4.3)
```

The dual module is

```text
F_2[u^(+-1),v^(+-1)]/(1+u+v)
  isomorphic to F_2[u^(+-1),(1+u)^(+-1)].               (4.4)
```

Here the exponent notation `(+-1)` means that both an element and its
inverse are adjoined.
The ring in (4.4) is a domain.  For two fixed nontrivial characters `P,Q`,
a nonzero two-point coefficient after translation by `(m,n)` can occur only
if

```text
P/Q=u^m(1+u)^n.                                         (4.5)
```

The valuations at the irreducibles `u` and `1+u` determine `(m,n)`
uniquely.  Thus each character pair has at most one exceptional translation.
Finite Fourier sums mix exactly outside a finite set; density gives strong
mixing of the Haar action.

The action has zero `Z^2` entropy.  The recursion

```text
x_(i,j+1)=x_(i,j)+x_(i+1,j) mod 2                       (4.6)
```

shows that an `N by N` square is determined by at most `2N-1` bottom-row
bits.  Hence its pattern count is at most `2^(2N-1)`, whose logarithm divided
by `N^2` tends to zero.

This entropy assertion is deliberately about the whole amenable `Z^2`
action with square Folner normalization.  A fixed generator, for example
translation by `e_1`, has positive one-dimensional entropy here: every
finite horizontal coordinate family is fair product, since no nonzero
polynomial in `u` alone vanishes in the domain (4.4).  Thus the example does
not test an argument which uses zero entropy of the sole generator in the
scalar problem.

### 4.2 Strict common/private packets from two copies

Take two independent copies `(X,Y)` of (4.1), with the diagonal `G` action.
The product action is again strongly mixing and has zero `Z^2` entropy.  Fix
`0<alpha<1`, put `beta=sqrt(1-alpha^2)`, and define the fixed readers (0.1).
They are bounded, centered and satisfy

```text
||phi_1||_2=||phi_2||_2=1.                              (4.7)
```

Put

```text
p_j=2^j e_1,                  q_j=2^j e_2.              (4.8)
```

Characteristic two and the Frobenius identity give

```text
(1+u+v)^(2^j)=1+u^(2^j)+v^(2^j),
chi^X_0 chi^X_(p_j) chi^X_(q_j)=1.                      (4.9)
```

Therefore the literal two-packet is

```text
xi_j=(U^(p_j)phi_1)(U^(q_j)phi_2)
    =alpha chi^X_0+beta w_j,
w_j=chi^X_(p_j)chi^Y_(q_j).                             (4.10)
```

The characters `w_j` are pairwise distinct, hence orthonormal in
`L2(L times L)`.  They are also orthogonal to `chi^X_0`.  Consequently
(0.3) holds exactly, with

```text
eta=alpha chi^X_0,                 theta=alpha^2.        (4.11)
```

The physical group times are fully separated.  Indeed all differences have
one of the forms

```text
(2^i-2^j,0), (0,2^i-2^j), (2^i,-2^j), (2^j,-2^j),      (4.12)
```

and leave every finite subset of `Z^2` when the participating row labels go
late and distinct as required.

Thus (4.10) has every item used by a group-general version of the strict
`s=2` gate:

```text
one fixed action and fixed bounded centered readers;
strong mixing and zero acting-group entropy;
fully separated literal graph rows;
weak packet limit eta with ||eta||^2 in (0,1);
tail Gram exactly theta.                                 (4.13)
```

### 4.3 Why it forbids a group-general off-surface theorem

The crossed Gram is one fixed four-point correlation, hence after rooting it
has an ambient bad set in `(Z^2)^3`.  Choose `epsilon<alpha^2/2`.  Every
selected pair point is bad by (4.10).  On the other hand, the bounded-reader
Bergelson--Zelada theorem says its good set is `tilde-Sigma^*_3`.  Therefore
its bad set cannot contain an admissible `tilde-Sigma_3` at all.

It follows formally that the implication

```text
mixing zero-entropy countable-abelian action
 +strict fully separated literal two-packet Gram
 ->off-surface admissible bad tilde-Sigma_3                (4.14)
```

is false.  In particular, no proof whose hypotheses are only the listed
group-general stationarity/mixing, `G`-entropy, multilinearity, positivity,
finite-difference, Cauchy--Schwarz/van der Corput and IP/Ramsey inputs can
establish (4.14), because those inputs hold in this example.  This sentence
does not cover a proof using one-generator entropy or another property
special to cyclic actions.

The conclusion is deliberately scoped.  The scalar `Z` has only one orbit
direction, while (4.8) uses two linearly independent directions.  Restricting
the action to a cyclic subgroup makes all orbit times collinear and destroys
the packet relation (4.9); that subaction also need not have zero entropy.
The example neither constructs a mixing zero-entropy `Z` transformation with
a strict packet Gram nor disproves a propagation theorem which explicitly
exploits scalar integer chronology or one-dimensional zero-entropy name
complexity.

---

## 5. What a successful scalar-`Z` argument must add

After R-898 and the two firewalls, a viable Ramsey proof must supply a new
same-one-`T` statement with all of the following features.

1. **Off-surface production.**  The produced configurations cannot be only
   the selected packet pairs or any subset of them.
2. **Fixed-reader freezing.**  After at most a finite Ramsey-freezable
   palette, one tuple of bounded readers must work on the complete sumset.
3. **Pointwise lower bounds.**  Density averages or a nonzero average norm
   are insufficient; every ordered sum after a thinning must lie in one bad
   set.
4. **Full admissibility.**  There must be `2s-1` coordinatewise escaping and
   pairwise-separating summand directions, not synchronous packet blocks.
5. **Scalar-`Z` specificity.**  The proof must use a fact not present in the
   group-general premises of the Ledrappier `Z^2` action: one-dimensional
   order/scalar differences, zero entropy of the sole generator and interval-
   name complexity, or an equivalent rigidity of powers of one
   transformation.

These requirements are exactly `G_Ramsey-off-surface-scalar-Z-propagation(s)`.
They also explain why merely iterating van der Corput or Cauchy--Schwarz does
not constitute progress unless the iteration is accompanied by a reversible
lower-bound identity and a proof of admissibility.

The Ledrappier boundary is classical and sharp for this purpose.  Its
`Z^2` random field is mixing and zero entropy but has Frobenius nonmixing
shapes.  De la Rue's analysis of why three-dot-type constructions do not
directly transfer to one dimension is compatible with, but does not prove,
the strict scalar gate considered here.

---

## 6. Status ledger

```text
R-898 direct on-surface admissible containment;                  FALSE

strict packet Gram +lower faces +moment positivity
 ->nonzero off-row 2s moment;                                   FALSE

finite fixed polarization palette on an already admissible sumset
 ->one fixed bad reader tuple after Ramsey thinning;            PROVED

strict packet Gram
 ->finite-difference/vdC pointwise off-surface lower bound;      NOT DERIVED

mixing zero-Z^2-entropy Ledrappier product action
 ->literal fully separated strict two-packet Gram;               PROVED

group-general off-surface admissible propagation at s=2;         FALSE

scalar-Z off-surface admissible propagation for any s>=2;        OPEN

R-899 ->G_2, every G_s, or universal multiple mixing;            NOT DERIVED
```

The Ramsey route has now been reduced to a genuinely scalar-`Z` dynamical
propagation theorem.  Standard moment algebra and the listed general
countable-abelian premises cannot supply it.

---

## 7. Provenance and references

The direct scalar normal form and pure `2s` cumulant wall are pinned through
R-875/R-881.  The Bergelson--Zelada typing and bounded-reader extension are
pinned through audited R-888/R-892.  R-898 supplies the exact
admissible-free thinning theorem used in Section 1.

The compact algebraic firewall is the binary three-dot system associated to
F. Ledrappier, *Un champ markovien peut etre d'entropie nulle et melangeant*,
C. R. Acad. Sci. Paris Ser. A-B **287** (1978), A561--A563.  The distinction
between its `Z^2` geometry and the open scalar problem is discussed in
T. de la Rue, *2-fold and 3-fold mixing: why 3-dot-type counterexamples are
impossible in one dimension*, Bull. Braz. Math. Soc. **37** (2006), 503--521,
arXiv:math/0603154.  These references are used only for provenance; the
mixing, entropy, Frobenius and strict-packet calculations needed here are
given explicitly in Section 4.
