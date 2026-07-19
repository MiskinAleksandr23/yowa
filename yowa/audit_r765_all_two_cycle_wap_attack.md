# Independent hostile audit of R-765C transverse all-two cycle WAP

## 0. Verdict

**ACCEPT, WITH THE PHYSICAL-R494 AND AGGREGATE-SCOPE FIREWALLS
ESSENTIAL.**

The matching classification and the `r=5` counts are exact.  With one
perfect matching `P` fixed, another perfect matching `Q` is either aligned,
shares at least one edge with `P` without being aligned, or is edge-disjoint
from `P`.  In the last case the two-colored union is a disjoint union of
alternating cycles of length at least four.  At `r=5`, exactly `544` of the
`945=9!!` matchings are edge-disjoint: `384` give one ten-cycle and `160`
give a six-cycle plus a four-cycle.  Labeling the five `Q`-blocks gives the
registered `945*5!=113400` all-two maps.

The typing ledger is also correct.

* R-046 combines two occurrences into one whole-coordinate observable only
  when `theta` is constant on each `P`-pair.  Since `P,Q` both have `r`
  two-element blocks, this is precisely `P=Q` as partitions.
* If `P!=Q` but an edge is shared, one `P`-pair is monochromatic under the
  surjective, hence nonconstant, all-two map `theta`.  R-494 Proposition 2.1
  deletes the **physical pair-cochannel top form**.
* If `P meet Q=hat 0`, every `P`-pair is split and all `2r` coefficient
  lines are distinct.  Both fiber-degree sequences are `(2,...,2)`, so
  neither orientation supplies R-507's singleton leaf.

The physical qualifier in the second bullet is indispensable.  R-494 is an
exact identity for the registered pair embeddings and cochannel; it is not a
theorem that an arbitrary abstract scalar form with the same two partitions
vanishes.  R-765C works inside the frozen physical R-749 catalogue, so its
use is licensed, but the provenance must not be discarded after writing the
schematic scalar formula (2.1).

The scopes of R-467 and R-499 are stated correctly.  R-467 gives a symmetric
class trace only after summing the complete cycle-type catalogue with one
common payload.  It sends one labeled graph to its transpose; it does not
make an arbitrarily marked or weighted individual graph symmetric.  R-499
uses one global Hilbert--Schmidt budget to control the signed physical
aggregate over all all-two histories as depth tends to infinity.  It gives
neither a termwise fixed-depth WAP factorization nor the exchange of the two
exposed scale limits.

Disconnected cycles do not factor from proper marginals alone.  An exact
parity pure joining has every proper marginal product, zero moment on each
of two proper cycle-coordinate groups, and full joint moment one.  Thus a
proof for the connected cycle cannot simply be multiplied over disconnected
components.  This parity joining is not a separated graph cluster of its
Bernoulli marginal, so it blocks only the automatic factorization step; it
does not refute a graph-origin reduction theorem.

The independently audited ledger is

```text
P=Q aligned all-two
 -> r whole-coordinate observables / R-046;                   PROVED

P!=Q with a shared edge, physical pair-cochannel top form
 -> R-494 monochromatic-pair deletion;                        PROVED

P meet Q=hat 0
 -> alternating-cycle decomposition;                         PROVED

transverse all-two
 -> an R-507 singleton in either orientation;                 FALSE

complete common-payload R-467 cycle-type aggregate
 -> transpose-symmetric same-sequence class table;            PROVED

arbitrary marked individual cycle term
 -> the licensed R-467 aggregate;                             NO ARROW

R-499 physical signed all-two depth aggregate
 -> exponential decay for r>=5;                               PROVED

R-499 aggregate decay
 -> fixed-depth two-scale WAP for a marked term;               NO ARROW

connected-cycle theorem + proper marginals
 -> disconnected-cycle theorem by factorization;              FALSE

literal graph-origin transverse cycle table
 -> G_PG-cycle-swap(d);                                       OPEN.
```

No multiple-mixing theorem and no graph-origin counterexample is obtained.

---

## 1. Independent matching enumeration

Fix a perfect matching `P` on `2r` occurrence vertices.  For a second
perfect matching `Q`, the two-colored multigraph `P union Q` is 2-regular:
at every occurrence vertex there is one edge of each color.  A common edge
is a doubled two-cycle.  Every other connected component is an alternating
cycle of even length at least four.

Let

```text
lambda=(1^m_1 2^m_2 ...),       sum_l l m_l=r,
c(lambda)=sum_l m_l,
z_lambda=product_l l^(m_l)m_l!.                     (1.1)
```

Here a part `l` denotes an alternating component on `2l` occurrence
vertices.  The number of `Q` of type `lambda`, relative to fixed `P`, is

```text
N_lambda=2^(r-c(lambda)) r!/z_lambda.               (1.2)
```

One way to derive (1.2) is to order the `r` labeled `P`-edges around the
cycles, quotient by rotations, equal-component permutations and reversal
of each component, and then choose which endpoint of each successive
`P`-edge is used.  Equivalently, it is the standard permutation cycle count
multiplied by the `2^(r-c(lambda))` endpoint orientations.  Summing (1.2)
over all partitions of `r` gives `(2r-1)!!`, the total number of perfect
matchings `Q`.

The lattice identities follow directly:

```text
P meet Q=hat 0    iff m_1=0 iff P,Q share no edge,
P join Q=hat 1    iff c(lambda)=1.                  (1.3)
```

At `r=5`, the edge-disjoint types are precisely the partitions of five
with no part one:

```text
lambda=(5):
 N_(5)=2^4 5!/5=384,

lambda=(3,2):
 N_(3,2)=2^3 5!/(3*2)=160.                         (1.4)
```

Thus there are `544` transverse matchings.  The remaining matchings split
as

```text
1 aligned + 400 shared but nonaligned + 544 transverse =945. (1.5)
```

A `Q`-partition has `r!` labelings by the values of `theta`, so the total
number of labeled all-two maps is `945*120=113400`, exactly as stated.

The example

```text
P={{0,1},{2,3},{4,5},{6,7},{8,9}},
Q={{1,2},{3,4},{5,6},{7,8},{9,0}}                  (1.6)
```

has type `(5)`: it is edge-disjoint and its union is one alternating
ten-cycle.  Hence `P meet Q=hat 0` and `P join Q=hat 1`.

---

## 2. Exact theorem typing

### 2.1 R-046: only the aligned matching

For a frozen term

```text
F(a,b)=int product_(x in O)
 U^[c_x+p_(A(x))(a)+p_(theta(x))(b)] f_x dmu,       (2.1)
```

the two occurrences in a `P=ker A` block already share their `a`-translate.
They can be combined into one fixed observable for the `b` row exactly when
they also have the same `theta` value.  This says

```text
P<=Q=ker theta.                                     (2.2)
```

Both partitions have `r` blocks of size two, so (2.2) forces `P=Q`.
R-046 then sees `r` whole-coordinate observables.  If `P meet Q=hat 0`,
the `2r` pairs `(A(x),theta(x))` are all distinct; applying R-046 directly
would require the unavailable `2r`-occurrence lower-order budget.

### 2.2 R-494: physical monochromatic-pair deletion

If `P!=Q` and the matchings share an edge, that common edge is a full
`P`-block contained in one `Q`-block.  Thus it is monochromatic under
`theta`.  Because all-two `theta` is surjective onto `r>=2` labels, it is
nonconstant.  These are exactly the hypotheses of R-494 Proposition 2.1,
which makes the physical top form zero.

The word "physical" carries content.  R-494 uses the pair-embedding identity

```text
J_(d+1,a)^*Z_j
 =1_(theta(x_j)=theta(y_j)=a)K_(u_j,v_j)^d(...).    (2.3)
```

and the forward cochannel face identity.  Partition incidence alone does
not prove (2.3).  R-765C invokes the result only for retained R-749 terms
with that provenance; it does not export it to arbitrary positive joinings
or abstract scalar arrays.

### 2.3 R-507: no singleton in the all-two corner

R-507's leaf theorem needs a singleton fiber of the axis clustered first.
For a surjective non-all-two map on `2r` occurrences with `r` nonempty
fibers, the degrees sum to `2r`; failure of all degrees being two forces a
degree one and a degree at least three.  For two perfect matchings, however,
both degree sequences are exactly `(2,...,2)`.  Reversing `P,Q` does not
create a leaf.

Clustering `P` first leaves

```text
J_b(kappa_P)=int product_(B in P)
 [product_(x in B)U^[p_(theta(x))(b)+c_x]f_x(z_B)]d kappa_P. (2.4)
```

In the transverse case each bracket contains two differently translated
factors.  It is not a whole-coordinate translate of a fixed observable, and
the singleton-leaf argument has no input.  The same statement holds with
`P,Q` reversed.

---

## 3. Exact aggregate scopes

### 3.1 R-467

R-467 fixes one common centered observable `h`.  Alternating edge colorings
write an unmarked cycle graph as two matchings `sigma,tau`, and the monomial
is a Gram entry

```text
A_(sigma,tau)(a,b)=<H_sigma(a,b),H_tau(a,b)>.       (3.1)
```

For a whole cycle type `lambda`, the exact sum over all ordered maps is

```text
2^(r-c(lambda))Tr(A(a,b)R_lambda).                 (3.2)
```

The one-`T` transpose identity sends

```text
(sigma,tau,a,b) -> (sigma^(-1),tau^(-1),b,a).       (3.3)
```

Inversion preserves a conjugacy class, so the **complete class aggregate**
is symmetric.  For the same selected ultrafilter or the same two cofinal
copies of the marked sequence, its two ordered limits agree.

None of this makes one labeled graph invariant.  A retained R-749 term can
carry occurrence-dependent functions, offsets, a hard atom mark and a
response coefficient.  Transposition changes that data unless the whole
marked catalogue has been proved closed under the operation with equal
weights.  No such closure is presently registered.  Also, same-sequence
class symmetry is not being promoted to the arbitrary-subsequence WAP
property.

### 3.2 R-499

R-499 inserts one common pair payload into a single physical cochannel
contraction

```text
B_d:ell_2(E_d)->ell_2(E_d)^(tensor(r-1)),
sum |c_d(e_0,...,e_(r-1))|^2<=|E_d|.               (3.4)
```

There are

```text
n_r=(2r)!/2^r                                      (3.5)
```

labeled all-two letters.  Cauchy--Schwarz over all depth-`d` all-two
histories and the one-cochannel square budget yield

```text
|D_d^A|<=C_r beta_r^d,
beta_r=sqrt(n_r)/r^(r-1)<1,        r>=5.            (3.6)
```

The estimate is a depth-asymptotic signed aggregate statement.  It does not
give separated maps

```text
a -> xi_a,       b -> eta_b,
F(a,b)=<xi_a,eta_b>                                 (3.7)
```

for an individual marked table at one fixed depth.  Nor does it exchange
the two exposed ordinary scale limits.  The primary correctly declines to
use (3.6) as a termwise WAP theorem.

R-664 supplies an additional no-go only for a proof method: the connected
`r=5` pair `P,Q` is a licensed address history and the changing-matching
mask/realignment family has joint spectral radius one on an abstract
coefficient line.  That coefficient line is not furnished with the full
physical cochannel identities or off-diagonal graph provenance.  It is not
a dynamical counterexample.

---

## 4. Why disconnected cycles do not automatically factor

Take the `r=5` Bernoulli parity joining.  Let `z_1,...,z_4` be independent
fair signs and set

```text
z_5=z_1z_2z_3z_4.                                  (4.1)
```

Every proper marginal of `(z_1,...,z_5)` is product.  Split the five joining
coordinates according to the disconnected half-cycle type `(2,3)`:

```text
C_1={1,2},       C_2={3,4,5}.                      (4.2)
```

For the centered coordinate functions,

```text
E product_(i in C_1)z_i=0,
E product_(i in C_2)z_i=0,
E product_(i=1)^5 z_i=1.                           (4.3)
```

Thus the full joining integral is not the product of the two component
integrals, even though both components use proper coordinate sets and every
proper marginal is product.  The full-top component couples the cycles.

The sequence version of (4.1) is a positive diagonally invariant pure
joining of one Bernoulli shift, but Bernoulli mixing of all orders prevents
it from being a nonproduct separated graph cluster of that shift.  Hence
(4.3) proves only

```text
proper marginals + disconnected incidence
 -> component factorization                              FALSE. (4.4)
```

It does not prove that literal graph origin can never supply an additional
reduction.  Accordingly R-765C uses the correct phrase "does not
automatically settle": a theorem for the connected cycle is necessary but
does not, without new graph-specific input, settle every disconnected type.

---

## 5. Gate and final scope

The gate `G_PG-cycle-swap(d)` is correctly stagewise.  It asks only for the
finite catalogue after depth `d` and all earlier choices are frozen.  It can
be proved termwise, or directly for the exact fixed response-weighted sum if
the two-order cylinder transfer is preserved.  No bound uniform in depth is
required.

The connected `2r`-cycle is a genuine irreducible open subcase.  The gate
must additionally cover disconnected types unless a new graph-origin
factorization theorem is proved.  Combining this cycle gate with
`G_PG-HA(d)` and the separate two-order cylinder-transfer hypothesis would
close the first swap conditionally, but none of those hypotheses is supplied
by the cycle classification itself.

The primary checker verifies its frozen source dependencies and the `r=5`
enumeration.  The independent checker accompanying this audit additionally
verifies the general cycle-count formula through `r=7`, the R-499 numerical
base, and the exact parity no-factorization stress.

**Final audit verdict: ACCEPT.**  The corrected all-two taxonomy is valid,
the aggregate theorems are not overextended, and `G_PG-cycle-swap(d)` remains
an open graph-origin lemma.  The universal multiple-mixing implication
remains unresolved.
