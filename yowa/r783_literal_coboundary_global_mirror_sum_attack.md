# R-783: literal coboundaries and the global complement/mirror sum

## 0. Verdict

Summing the R-779 residual over all complement edges, both active-axis
orientations and complete sorting paths does **not** give an automatic
discrete-divergence cancellation.

Literal R-767 syntax does add one exact cancellation which was absent from
the static `D=m` stresses of R-779 and R-782.  If two real side colors are
bare transfer functions for the same translated coboundary,

```text
D=(U^a-I)f=(U^b-I)g,                               (0.1)
```

then, writing `B(u,v)=int uv dmu` for the invariant symmetric complex
bilinear pairing,

```text
B(D,f-g)=0,                 Re <D,f-g>=0.           (0.2)
```

Thus an unweighted adjacent `00/11` pair, with no intervening colors,
readers, tails or unequal weights, has zero integrated residual even though
`D(f-g)` need not vanish pointwise.  This is a genuine repair to the
scope ledger: the R-779 static parity example does not test (0.2).

The repair stops exactly where the real R-779 term begins.  A nonconstant
full-top multiplier changes (0.2) to

```text
Re <H D,f-g>,                                      (0.3)
```

and stationarity supplies no weighted Dirichlet identity.  Summing a
time-coboundary over the complement starts also leaves a macroscopic
boundary, because that ternary Cantor packet is not a Folner set for the
offset translation.

An exact Bernoulli/Walsh calculation below keeps the literal special
colors, for an arbitrary positive integer `K`,

```text
D=(U^K-I)(chi_0+chi_K)
 =(U^(2K)-I)chi_0=chi_(2K)-chi_0,                  (0.4)
```

uses the canonical transverse `r=5` cycle, and is termwise top for both
incidence partitions.  At one active orientation its complete natural and
transported products satisfy

```text
int N=1,                  int T=0,                  (0.5)
```

whereas after active-axis reversal both integrals are zero.  Every complete
sorting path gives the same endpoint `1`; the difference of two paths is
only the tautological zero loop.  The construction can be copied as a
formal edge-labelled triangular array, with one equal coefficient on the
designated copy for every edge of any finite complement matching.  That
formal designated-edge sum has critical normalization tending to
`1/sqrt(2)`, not zero.

This is a finite actual-**syntax** stress, not an actual cofinal compiler.
At each finite depth its fixed colors are chosen after the finite graph
rows have been displayed.  It does not prove that the inherited R-749 atom
or one previsible fixed-function catalogue realizes those colors along one
nested separated sequence.  Replication over `N_d/2` edges uses a growing
finite catalogue of edge-dependent translates (or, equivalently, growing
independent Walsh lanes).  It is therefore not a fixed finite response
catalogue across cofinal `d` and not a graph counterexample.  Its force is
only that there is no universal finite/global algebraic divergence identity.

The only exact global cancellation found is the already exposed marked
coefficient involution:

```text
sum_q kappa_q(F_q(a,b)-F_q(b,a))
 =sum_q (kappa_q-kappa_(hatsigma q))F_q(a,b).       (0.6)
```

It vanishes if the complement selector and the complete marked response
measure are `hatsigma`-invariant.  Natural address blindness gives
invariance under `sigma_nat`, not under the fully transported
`hatsigma`; literal coboundary syntax does not repair that support defect.

Hence R-783 rejects a free global divergence argument and sharpens the
open statement to a same-row, response-weighted transfer/release lemma.
No universal multiple-mixing theorem and no counterexample is claimed.

---

## 1. Complete sorting paths do not create new summands

Fix one finite marked monomial and write its natural and transported
products as

```text
N=product_j n_j,                 T=product_j t_j.   (1.1)
```

For every ordering `pi` of the changed occurrences, the corresponding
complete telescope is an identity

```text
N-T=sum_k
  (product of the pi-earlier natural colors)
  (n_(pi(k))-t_(pi(k)))
  (product of the pi-later transported colors).    (1.2)
```

Changing `pi` changes the intermediate vertices but not the left side.
Consequently:

```text
sum of two complete paths with the same response sign =2(N-T),
difference of the two complete paths                 =0.      (1.3)
```

The second line is the finite sorting zero loop.  It is not a cancellation
of the physical endpoint unless the response expansion actually contains
the two path copies with opposite coefficients.  The R-767 polynomial
contains one endpoint; a sorting path is a proof decomposition of it, not
an additional response term.

For an adjacent `00/11` pair,

```text
n_0-t_0=-D,                  n_1-t_1=D,             (1.4)
```

the two standard paths are

```text
-Dt_1+n_0D,                  t_0D-Dn_1.             (1.5)
```

Both equal `D(n_0-t_1)`.  Their difference is zero, while either complete
path may have a nonzero integral once the other full-top colors are
retained.

---

## 2. The exact active-axis orbit divergence

Let `hatsigma` be the fully marked R-766 active transpose.  It is an
involution and satisfies

```text
F_(hatsigma q)(a,b)=F_q(b,a).                      (2.1)
```

Extend the actual marked coefficient `kappa_q` by zero to every missing
term.  Include in `kappa_q` the complement-edge selector, atom weight,
polynomial coefficient, equality/Hoeffding coefficient, polarization,
conjugation and any frozen path/arm multiplicity.  Reindexing the second
orientation by `hatsigma` gives exactly

```text
sum_q kappa_qF_q(a,b)-sum_q kappa_qF_q(b,a)
 =sum_q[kappa_q-kappa_(hatsigma q)]F_q(a,b).        (2.2)
```

Thus the global active-axis sum is a discrete divergence on the
two-element marked orbits.  It is identically zero under the sufficient
condition

```text
kappa_q=kappa_(hatsigma q) for every fully marked q. (2.3)
```

Equation (2.3) is not supplied by summing “all orientations”.  The
canonical flat coefficient is address blind under the natural relabeling
`sigma_nat`.  At a side occurrence, `hatsigma` additionally transports
the frozen offset and color.  The required shifted marked term may be
absent, in which case its extended coefficient in (2.2) is zero.

Nor does complement reversal repair this.  If an unordered complement
edge is written as `(s,C_d-s)`, reversing it changes a translate `U^s d`
to `U^(C_d-s)d`.  There is no literal identity

```text
U^(C_d-s)d=-U^s d                                  (2.4)
```

for an R-767 color `d=(U^L-U^R)f`.  The coboundary direction is the fixed
occurrence offset `L-R`; it is not the complement-edge direction
`C_d-2s`.

There can be accidental cancellation from scalar dependencies among the
`F_q`, so coefficient invariance is not necessary for one chosen system.
It is the exact universal finite involution available from the current
syntax.  The Walsh stress in Section 5 separates one noninvariant orbit and
shows that no larger sign-free identity is forced.

---

## 3. The tail-free literal-coboundary cancellation

Let `U` be unitary on a real `L^2` space and suppose

```text
D=(U^a-I)f.                                         (3.1)
```

Then

```text
||D||_2^2
 =2||f||_2^2-2 Re<U^a f,f>,

Re<D,f>
 =Re<U^a f,f>-||f||_2^2
 =-(1/2)||D||_2^2.                                 (3.2)
```

If also `D=(U^b-I)g`, the same calculation gives

```text
Re<D,g>=-(1/2)||D||_2^2,
Re<D,f-g>=0.                                       (3.3)
```

Common outer translations and the two frozen `R` endpoints can be absorbed
by unitarity.  Therefore, if

```text
n_0=U^R f,       t_0=U^L f,
t_1=U^(R')g,     n_1=U^(L')g,

t_0-n_0=n_1-t_1=D,                                (3.4)
```

then the bare adjacent residual has

```text
Re int D(n_0-t_1)dmu=0.                            (3.5)
```

There is also an exact complex-bilinear version.  For
`B(u,v)=int uv dmu`, Koopman invariance and symmetry give

```text
B(D,f)=-(1/2)B(D,D),              B(D,f-g)=0.       (3.5a)
```

Thus the unconjugated complex graph coefficient cancels as well.  For a
Hermitian polarization arm, (3.2)--(3.5) instead apply to the real part of
the Hermitian pairing.  What is required in either case is that the actual
conjugation flags put both representations of `D` into the same invariant
bilinear or Hermitian pairing; an incoherent mixed arm is not covered
without checking its transported conjugations.  These are integrated, not
pointwise, identities.

This is the strongest cancellation obtained from the literal special
color alone.  With a nonconstant multiplier `H`,

```text
Re int H D(n_0-t_1)dmu                             (3.6)
```

is a Dirichlet form for the weighted measure `H dmu`, which is not
`U`-invariant.  Intervening natural/transported colors, inverse-shifted
tails, conditional readers and unequal response weights all enter exactly
through such a multiplier.  No version of (3.2) applies to (3.6) without
an additional invariance or transfer statement.

---

## 4. Summation by parts on complement starts has a large boundary

After one common translation, a literal side color can be written

```text
d=(U^delta-I)f.                                     (4.1)
```

For a finite set of oriented starts `S` and arbitrary weighted tails
`W_s`, the exact function identity is

```text
sum_(s in S) U^s d W_s
 =sum_t U^t f[
      1_(S+delta)(t)W_(t-delta)-1_S(t)W_t].         (4.2)
```

Thus it is a boundary/divergence only when the bracket on the right is
controlled.  Vanishing would require both translation compatibility of
the selector and transport compatibility of the complete weighted tail.

For the oriented complement matching at depth `d`, take

```text
S_d={sum_(ell<d-1)w_ell3^ell:w_ell in {0,1}},
|S_d|=2^(d-1).                                      (4.3)
```

For the simplest offset `delta=1`, exactly the starts with units digit
zero remain in `S_d` after adding one.  Hence

```text
|S_d intersect(S_d+1)|=2^(d-2),
|S_d symmetric_difference(S_d+1)|=2^(d-1)=|S_d|.   (4.4)
```

The boundary is macroscopic.  Since

```text
sqrt(binomial(2^d,2)) asymptotic 2^d/sqrt(2),       (4.5)
```

an `O(|S_d|)` boundary is exactly of critical constant scale.  The
complement packet is not a Folner averaging set for the R-767 offset
translation.  Calling `d` a coboundary therefore does not make its
complement sum negligible.

---

## 5. A literal `r=5` full-top Walsh stress

### 5.1 The graph row and cycle

Let `T` be the fair two-sided Bernoulli shift and

```text
chi_j(x)=x_j,                    U^h chi_j=chi_(j+h). (5.1)
```

Take the canonical transverse cycle

```text
e_i=(P_i,Q_i),        o_i=(P_i,Q_(i-1)),   i mod 5. (5.2)
```

The side occurrences are

```text
o_1: 00,                         o_0: 11.           (5.3)
```

Use `p_i(t)=it`.  At an arbitrary displayed row `a<b`,

```text
tau_(P_i,Q_j)(a,b)=ia+jb.                           (5.4)
```

For an ordinary occurrence `x=(P_i,Q_j)` with target coordinate `c_x`,
take the fixed color

```text
f_x=chi_(c_x-tau_x(a,b)).                           (5.5)
```

It becomes `chi_(c_x)` at the displayed orientation.  At the reversed
orientation it becomes

```text
chi_[c_x+(i-j)(b-a)].                              (5.6)
```

This is exactly the row-local Walsh localization used in the literal
one-`T` stress of R-775.

### 5.2 Two literal representations of the same insertion

Put, for a positive integer `K`,

```text
h=chi_0,                 A=chi_0+chi_K,
D=chi_(2K)-chi_0.                                  (5.7)
```

Then exactly

```text
(U^K-I)A=D,                (U^(2K)-I)h=D.          (5.8)
```

For the `00` occurrence `o_1`, whose active time at (5.4) is `a`, take

```text
f_00=U^(-a)A.
```

Choose the inactive role with `p_1(L)-p_1(R)=K`.  Its natural and exactly
transported colors at `(a,b)` are

```text
n_00=A,                   t_00=U^K A,
n_00-t_00=-D.                                      (5.9)
```

For the `11` occurrence `o_0`, whose active time is `4b`, take

```text
f_11=U^(-4b)h.
```

Choose the inactive role with `p_2(L)-p_2(R)=2K`.  Then

```text
n_11=U^(2K)h=chi_(2K),    t_11=h=chi_0,
n_11-t_11=+D.                                     (5.10)
```

Equations (5.9)--(5.10) are literal R-767 side colors, not an arbitrary
centered insertion.  After removing one common frozen gauge, one may take
`L-R=K` and `p_i(t)=it` for the two inactive roles.  At one finite depth
`K` can be chosen much larger than every displayed active gap while all
four outer/active row values remain distinct.  This does not repair the
cofinal catalogue caveat: the convenient `K` is allowed to grow with that
finite packet.

### 5.3 The eight ordinary colors and full-top ledger

At the displayed row assign

```text
e_0:chi_(3K), e_1:chi_(3K), e_2:chi_0,    e_3:chi_0,
e_4:chi_K,    o_2:chi_K,    o_3:chi_K,    o_4:chi_(2K). (5.11)
```

Their product is

```text
R=chi_K chi_(2K).                                   (5.12)
```

Every block of both incidence matchings is centered, term by term in the
two branches of `A` and `UA`:

```text
P_0: chi_(3K) with chi_(2K) or chi_0,
P_1: chi_(3K) with chi_0,chi_K or chi_(2K),
P_2: chi_0 with chi_K,
P_3: chi_0 with chi_K,
P_4: chi_K with chi_(2K);

Q_0: chi_(3K) with chi_0,chi_K or chi_(2K),
Q_1: chi_(3K) with chi_K,
Q_2: chi_0 with chi_K,
Q_3: chi_0 with chi_(2K),
Q_4: chi_K with chi_(2K) or chi_0.                 (5.13)
```

Distinct Walsh coordinates have zero product mean.  Thus no singleton,
constant block or proper incidence face was introduced at the displayed
row.  The complete cycle term is in the transverse all-two top sector.

### 5.4 Endpoint and both sorting paths

The natural and transported endpoint products are

```text
N=R A chi_(2K),               T=R(UA)chi_0.         (5.14)
```

Walsh parity gives

```text
int N=1,                      int T=0.              (5.15)
```

Indeed, the two natural branches have parity supports `{0,K}` and the
empty set, while the transported branches have supports `{0,2K}` and
`{0,K}`.

The `00`-first path is

```text
R[-D t_11+n_00D],                                    (5.16)
```

whose two summands have integrals `0` and `1`.  The `11`-first path is

```text
R[t_00D-D n_11],                                     (5.17)
```

whose summands also have integrals `1` and `0`.  Thus both complete paths
give `1`; subtracting (5.16) and (5.17) gives zero but kills only the
duplicated decomposition.

The nonconstant tail `R` is exactly why the bare identity (3.5) does not
apply:

```text
int R D(n_00-t_11)dmu=1.                            (5.18)
```

### 5.5 The reversed active orientation

Let `g=b-a>0`.  Under (5.6), the eight ordinary colors have total parity
support

```text
{K,2K+g}.                                          (5.19)
```

The `00` coordinates acquire `+g`, and the `11` coordinates acquire
`-4g`.  The four expanded reversed endpoint supports are

```text
natural:
  {-4g+2K,K,g,2K+g},     {-4g+2K,K,g+K,2K+g};

transported:
  {-4g,K,g+K,2K+g},      {-4g,K}.                   (5.20)
```

If `K>5g`, none is empty.  Hence

```text
int N(b,a)=int T(b,a)=0.                            (5.21)
```

At a fixed complement depth choose one common `K>5 max_e g_e`.  Then the
coordinates paired in every `P` and `Q` block in the reversed orientation
are also distinct, so the reversed expanded terms remain in the same
full-top incidence sector.  The checker verifies this blockwise on every
complement edge through depth nine.  The choice is deliberately finite-
packet and is another manifestation of the noncofinal scope loss.

Therefore the complete two-orientation antisymmetric scalar is

```text
[int N(a,b)-int T(a,b)]
-[int N(b,a)-int T(b,a)]=1.                        (5.22)
```

Since the reversed scalar is zero, adding rather than subtracting the two
orientations also cannot cancel this example.

### 5.6 Equal weights on every complement edge

Fix one finite depth and its complement matching `S_d`; choose one common
`K>5 max_e(b_e-a_e)`.  For each displayed edge `(a_e,b_e)`, use (5.5),
(5.9) and (5.10) with that finite row.  These are fixed bounded colors once
the finite packet is displayed.  Give every
cycle monomial the same real response coefficient `omega`; the two
branches of `A` inherit coefficient `+omega`, and the `00/11` telescope
signs are exactly `-/+`.

The designated edge-labelled copy contributes `omega` to (5.22).  With
`N_d=2^d` and `|S_d|=N_d/2`, its formal triangular sum has

```text
binomial(N_d,2)^(-1/2)
 sum_(e in S_d) omega
 ->omega/sqrt(2).                                  (5.23)
```

Thus the formal edge-labelled complement sum, with equal response weights,
both active orientations and every complete sorting path, is compatible
with a macroscopic finite signed residual.

Here “both active orientations” means the actual antisymmetric evaluation
`F_q(a_e,b_e)-F_q(b_e,a_e)` of each natural marked response term.  It does
not silently adjoin the missing fully transported term `hatsigma q` as a
second response monomial with equal coefficient.  Doing the latter would
assume (2.3) and make (2.2) zero by definition; fully marked catalogue
closure is exactly the extra property under investigation, not a
consequence of evaluating both parameter orders.

This construction is a formal finite direct sum of edge-cycle monomials
with coefficient `omega`.  It does not use arbitrary edge phases or a
non-coboundary `D`.  What it does use is row-local color selection: the
offsets in (5.5), (5.9) and (5.10) are chosen after the finite rows are
known.  Its `N_d/2` copies form a growing edge-dependent catalogue (or
require growing independent coordinate lanes), not one fixed finite list
of observables as `d` tends to infinity.

There is a further finite-packet provenance loss.  If all edge-labelled
monomials are inserted into one ordinary polynomial response and that one
response is evaluated on every graph row, the monomial designed for edge
`e` is also evaluated on every other edge `e'`.  No legal selector killing
those cross-edge evaluations, and no cancellation of them, has been
constructed.  Independent Walsh lanes separate copies but do not by
themselves supply such a selector.  Therefore (5.23) is not certified as
one actual common-response scalar even at the displayed depth.

No assertion is made that one inherited R-749 surrogate, frozen before a
cofinal graph chronology, realizes this whole catalogue for infinitely
many depths.  In particular, (5.23) refutes only an algebraic divergence
identity which treats the edge-labelled summands independently; it is not
a stress against an identity exploiting one shared finite catalogue, and
it is not a stress against the actual cofinal compiler.

---

## 6. Comparison with R-782

R-782 promotes the private-phase mirror stress to two genuine reroots of
one stationary, diagonally mixing, proper-product joining.  It keeps a
nonzero P/Q residual but deliberately uses `D=m`; it does not realize the
special R-767 divided difference or a common finite graph row.

R-783 moves in the complementary direction:

```text
R782:
  invariant joining + genuine reroot kernels, but no literal coboundary
  and no off-diagonal same-row compiler;

R783:
  literal special coboundaries + full cycle + equal finite weights +
  common finite rows, but row-local colors and no cofinal previsibility.
                                                               (6.1)
```

The tail-free identity (3.5) is the precise correction forced by the tag
which R-782 lacks.  The full-top Walsh stress then shows that the correction
does not extend through arbitrary actual-syntax tails.  The two reports
therefore meet at the same remaining tag: one previsible cofinal graph
sequence must retain the two weighted mirror retelescopes jointly.

Neither report proves that a pairwise-separated graph cluster can carry the
displayed residual.

---

## 7. Remaining gate

The exact surviving statement is a strengthened form of R-782's
same-row transfer.

### `G_literal-coboundary-global-mirror-transfer`

For one actual previsible R-767 complement packet on one cofinal nested
graph sequence, include the inherited complement selector and all actual
response weights.  After pairing common literal `00/11` insertions, the
fully weighted global residual must admit at least one of the following.

1. **Marked orbit balance.**  The selected coefficient measure is
   `hatsigma`-invariant, so (2.2) cancels it exactly.
2. **Weighted coboundary transfer.**  Summation by parts in the literal
   offset direction carries the complete tails and weights, and its
   boundary is negligible in the critical normalization.
3. **Licensed release.**  The nonzero orbit/boundary defect transfers with
   positive inherited response to an already registered proper-face,
   collision, common-root/root-lock, reader-last or typed WAP endpoint.

The bare identity (3.5) proves this gate only when every other multiplier
is absent or transported into one invariant common weight.  The finite
stress proves that no algebra using only literal coboundary syntax,
complete path closure and equal edge weights proves it in general.

This gate is sufficient and open.  Its alternatives are not claimed to be
an already proved exhaustive classification of the actual compiler.

---

## 8. Final ledger

```text
complete sorting paths
 -> different values of the same endpoint N-T;                 FALSE
                                                    all equal N-T

difference of two complete sorting paths
 -> exact zero loop;                                            PROVED

zero sorting loop
 -> cancellation of one physical endpoint;                     FALSE

fully marked active transpose
 -> coefficient-orbit divergence (2.2);                         PROVED

natural address coefficient invariance
 -> fully marked hatsigma coefficient invariance;               FALSE

same literal D with no other multiplier
 -> B(D,f-g)=0 and Re<D,f-g>=0 in the matching pairings;         PROVED

same literal D with a full-top moving tail
 -> the same cancellation;                                      FALSE
                                                        Walsh stress

sum of U^s(U^delta-I)f over complement starts
 -> negligible boundary;                                       FALSE
                                      |S_d symmetric_difference(S_d+1)|
                                      =|S_d|

literal r=5 transverse all-two cycle
 -> int N=1, int T=0;                                          PROVED

same finite marked term under active-axis reversal
 -> int N'=int T'=0;                                           PROVED

formal equal-weight designated-edge triangular sum
 -> critical normalized residual tends omega/sqrt(2);          PROVED
                                            independent finite syntax only

one actual common finite response evaluated on every packet edge
 -> realizes that triangular sum without cross-edge terms;     NOT SHOWN

one previsible fixed-function cofinal graph compiler
 -> realizes the finite stress at all depths;                   NOT SHOWN

G_literal-coboundary-global-mirror-transfer;                    OPEN.
```

No proof or counterexample to universal multiple mixing is obtained.

## Inputs

```text
r766_exact_response_cycle_transpose_attack.md
r767_corner_defect_root_cycle_attack.md
r775_same_order_origin_self_transpose_attack.md
r779_midpoint_mirror_tail_transfer_attack.md
r782_invariant_reroot_mirror_tail_attack.md
```
