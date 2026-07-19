# R-773: the critical matching atom, collective averages, and the JOINT trace firewall

## 0. Verdict

The critical atomic alternative left by R-772 is **not yet fully** excluded,
but its heavy exact-gap part does admit an origin-typed elimination which is
stronger than the first normalization audit suggested.

Write

```text
N=|W_d|=r^d,                 M=binom(N,2).                 (0.1)
```

After the R-730 thinning, every exact signed word gap has multiplicity at
most `N`.  This is exactly the critical scale, not a saving at that scale.
For the literal radix word times, one moving nonzero gap contains a disjoint
matching of

```text
J=floor(r/2)r^(d-1)=c_r N,       c_r=floor(r/2)/r,         (0.2)
```

edges.  Hence

```text
J/sqrt(M) ->sqrt(2)c_r>0.                                 (0.3)
```

The matching can therefore carry an order-one **unmarked** protected
quadratic trace while saturating, rather than violating, R-730.  It cannot,
however, carry an order-one trace against one fixed centered inherited mark
if the exact-gap edge vectors are co-translates on the actual directing
source and have a uniform `L4` bound.  Indeed, source/arm intertwining gives

```text
h_(u,v)=V^(s_u)h_g                 (s_v-s_u=g),     (0.3a)
```

and moving the translations to the fixed mark reduces the gap slice to an
R-736 average of that mark.  R-730 makes this decay uniform over every gap
fiber containing at least `delta N` edges, even though `g` and `h_g` move.

R-742 is compatible with the same example.  The one gap contributes only
`J^2/N^3=O(1/N)` to normalized additive energy, even though its linear
protected trace `J/sqrt(M)` is order one.  R-742 kills the coherent matched
polynomial

```text
sqrt(N) A_d^*f,
```

under a bounded Haar spectral-density hypothesis.  It does not turn

```text
M^(-1/2)sum_e ||h_e||^2                              (trace)
```

into

```text
||M^(-t/2)sum_(e_1,...,e_t)h_(e_1,...,e_t)||^2       (Cartesian norm). (0.4)
```

That exchange is precisely the old release gate.

More generally, there is a useful exact positive statement.  R-730's multiplicity
bound kills a moving collective average whenever its autocorrelation is
small outside a bounded number of slowly widening moving resonance windows.
Uniformly bounded finite physical orbit-monomial degree supplies such a
resonance description when mixing is already known through twice that
degree.  R-742 supplies a different sufficient description for the matched
reverse-word polynomial in a bounded-Haar-density channel.

For one heavy exact-gap slice, this positive estimate reaches the critical
trace under the registered same-row identity.  On the actual protected
directing source, all edge responses of that gap are literal co-translates

```text
h_(alpha,w)=V^(s_w)g_(d,alpha),                     (0.5)
```

and the original fixed centered mark, the vectors in (0.5), and the scalar must
have the same R-760F `JOINT` provenance.  Then

```text
M^(-1/2)sum_w <m_d,|h_(alpha,w)|^2>
 =[J_alpha/sqrt(M)]
   <m_d,A_(d,alpha)(|g_(d,alpha)|^2-||g_(d,alpha)||_2^2)>. (0.6)
```

There are two equivalent ways to estimate (0.6).  One can average the
centered response square, as displayed, if that moving square has finite
resonance complexity.  More importantly for the actual fixed mark, one can
move the average by adjunction onto `m`.  The latter uses only the ordinary
Rajchman autocorrelation of the inherited mark and a uniform `L4` bound on
`h_g`; it permits `h_g` to move arbitrarily.

This closes every **heavy gap fiber** uniformly.  For an arbitrary matching,
write `j_g` for the number of its edges having exact gap `g`.  After fixing
`delta>0`, all fibers with `j_g>=delta N` disappear.  On the remaining thin
fibers,

```text
sum_g j_g^2 <=(max_g j_g)sum_g j_g <=delta N J=O(delta N^2). (0.6a)
```

This would finish by Cauchy--Schwarz if the actual JOINT compiler supplied
one depth-uniform square-sum bound for the gap responses.  No registered
R-736/R-742 theorem gives that bound for arbitrary moving gap features.
Singleton fibers can choose mutually adaptive norming features.  Thus the
remaining critical case is now the many-thin-gap case, not a fixed-gap
matching.

The current inputs do not establish its premise.  R-767 gives a finite
continuous/polynomial surrogate catalogue only after the depth and finite
swap family have been frozen.  It gives neither a depth-uniform physical
orbit degree nor a representation of the conditional source square in
(0.6).  A polynomial in a clipped collective flat coordinate is not a
bounded-degree polynomial in the individual word variables; a binary
majority is the standard example.  Conditional squaring is also quadratic,
whereas R-767 transfers finitely many scalar marked responses.

Two exact stresses locate the missing conjunction.

1. On a Bernoulli shift, the literal one-`T` edge characters on the matching
   (0.2) are orthonormal, use one fixed pair payload, and obey all R-730/R-742
   address estimates.  Their trace stays positive while their coherent
   average vanishes.  This stress has literal graph times, but it has no
   positive marked nonproduct entrance.
2. The R-762 conditional-source construction can be placed on the same
   matching labels.  One fixed degree-one source mark and one fixed payload
   give

   ```text
   h_w=rho_m B_w,
   E[m|h_w|^2]=a>0,
   <h_w,h_z>=0                  (w!=z),              (0.7)
   ```

   so the marked trace is critical and every coherent release loses.  This
   stress has the marked conditional square, but not separated graph origin
   from powers of one transformation.  The stationary R-759 variant replaces
   the fixed mark by the bounded majority of the current matching source;
   it preserves covariance but rebuilds a high-degree mark at every depth.

No stress has both decisive properties.  Consequently the exact remaining
gate is

```text
G_critical-thin-gap-JOINT:
  the actual fixed R749/R760F same-row graph compiler either represents
  the many-thin-gap response by a joint Bessel/additive-energy/R742
  class, or releases a positive part of it to a response-retaining
  common-root/Cartesian/collision aggregate.                         (0.8)
```

The ledger is

```text
literal R730 word times
 -> a single moving exact gap contains Theta(N)=Theta(sqrt(M))
    disjoint edges;                                                PROVED

R730 multiplicity or R742 normalized additive energy
 -> decay of the critical positive quadratic trace;                FALSE
                                                        normalization error

uniform finite resonance windows + R730 multiplicity
 -> collective Koopman norm decay;                                 PROVED

fixed centered inherited mark + source intertwining + uniform L4
+ one exact gap fiber of size >=delta N
 -> decay of its marked critical trace, uniformly in the moving gap; PROVED

uniform bounded physical orbit degree q + mixing through order 2q
 -> the resonance-window premise;                                  PROVED
                                                        conditionally typed

same-row JOINT co-orbit square identity (0.6)
+ collective norm decay
 -> decay of the critical marked atom against any bounded mark;     PROVED

all heavy exact-gap fibers of a critical matching
 -> zero marked contribution after d->infinity;                     PROVED

many thin gap fibers + raw R742 additive-energy bound
 -> joint square-sum control of their adaptive responses;           NO ARROW

R767 finite-at-each-depth continuous/polynomial catalogue
 -> uniform physical degree or the JOINT square identity (0.6);     NO ARROW

fixed bounded/degree-one mark + proper conditional square
 -> critical trace release;                                        FALSE
                                             R762 conditional-source stress

literal one-T graph chronology + positive protected critical trace
 -> G_critical-thin-gap-JOINT;                                      OPEN.
```

No nonproduct graph cluster, counterexample, or proof of universal multiple
mixing is constructed.

---

## 1. One exact word gap already has the critical matching scale

Use the literal radix address model.  Let

```text
W_d=[r]^d,
s_u=sum_(j=0)^(d-1) u_j B_j,                        (1.1)
```

where the positive integer scales are recursively dominant, for example
`B_j=B^j` with `B>2r`.  This is a concrete instance of the R-730 separated
word-time geometry.  Fix the newest digit and pair its adjacent values

```text
(0,1),(2,3),...,(2floor(r/2)-2,2floor(r/2)-1).      (1.2)
```

For every lower word `w in [r]^(d-1)`, (1.2) gives one unordered word edge.
All these edges are disjoint, and every orientation from the even digit to
the odd digit has the same exact signed gap `B_(d-1)`.  Therefore their
union `S_d` is a matching of size (0.2).

Since `sqrt(M)/N->1/sqrt(2)`, equation (0.3) follows.  In particular the
R-730 estimate

```text
#{(u,v):s_v-s_u=g}<=N                              (1.3)
```

does not make the matching subcritical.  It merely prevents a gap fiber
from being larger than the exact scale already needed by R-772.

The strict R-742 gap-class deficit is also respected.  For the radix row,
the full oriented `+B_(d-1)` class contains the adjacent digit edges
`(0,1),...,(r-2,r-1)` and has `r-1` members at the newest digit.  The
matching (1.2) is a disjoint subset of that legal nonzero class.

### 1.1 Additive energy sees a different normalization

Put

```text
M_d(g)=#{(u,v):s_v-s_u=g},
E_d=sum_g M_d(g)^2.                                 (1.4)
```

The matching contribution to one gap satisfies

```text
J^2/N^3=c_r^2/N ->0.                               (1.5)
```

Thus it is fully compatible with R-742's exponential upper bound on
`E_d/N^3`.  But the protected trace is

```text
J/sqrt(M)->sqrt(2)c_r.                             (1.6)
```

Equations (1.5)--(1.6) are the simplest possible audit of the mismatch.
The energy theorem squares gap multiplicities and divides by `N^3` because
it estimates the norm of a coherent double word average.  The protected
atom sums positive diagonal energies and divides only by `sqrt(M) asymp N`.

No Cauchy--Schwarz interpolation repairs this.  Applying it to the singleton
gap support returns `J`, and after the protected normalization gives exactly
(1.6).  A density-zero subset of the full Cartesian address cube may still
have critical diagonal trace.

---

## 2. A moving-resonance Blum--Hanson lemma

The exact positive content of R-730 needed below is elementary and useful.

### Lemma 2.1 (finite moving resonance windows)

Let `S_d subset Z` have `N_d` distinct elements and signed-gap
multiplicities

```text
M_d(g)=#{(u,v) in S_d^2:v-u=g}<=N_d.               (2.1)
```

Let `U` be unitary, let `F_d` satisfy `||F_d||_2<=C`, and put

```text
A_d=N_d^(-1)sum_(s in S_d)U^s.                     (2.2)
```

Suppose there are sets `R_d subset Z`, integers `H_d>=0`, and numbers
`epsilon_d>=0` such that

```text
|R_d|<=K,                 H_d/N_d->0,
epsilon_d->0,

|<U^gF_d,F_d>|<=epsilon_d
 whenever dist(g,R_d)>H_d.                         (2.3)
```

Then

```text
||A_dF_d||_2^2
 <=C^2 K(2H_d+1)/N_d+epsilon_d ->0.                (2.4)
```

#### Proof

Expand exactly:

```text
||A_dF_d||_2^2
 =N_d^(-2)sum_g M_d(g)<U^gF_d,F_d>.                (2.5)
```

The union of the resonance windows contains at most `K(2H_d+1)` integers.
On it use `M_d(g)<=N_d` and the bound `C^2`; outside it use (2.3) and
`sum_gM_d(g)=N_d^2`.  Taking absolute values gives (2.4).  QED.

The set `R_d` may move arbitrarily.  Thus the lemma covers precisely the
moving top-digit resonances which prevent a uniform Rajchman envelope in
R-742.  What matters is that there are only finitely many resonance centers,
not that they are fixed integers.

### Corollary 2.2 (uniform finite physical orbit degree)

Fix `q` and bounded fixed functions `f_1,...,f_q`.  After the usual integer
template thinning, let

```text
F_d=product_(i=1)^q U^(a_(d,i))f_i
     -int product_(i=1)^q U^(a_(d,i))f_i.           (2.6)
```

Assume mixing is known through order `2q`.  Then one can choose
`H_d->infinity` with `H_d=o(N_d)` and a resonance set of cardinality at
most `q^2+1` for which (2.3) holds.  Hence `A_dF_d->0`.

The same conclusion holds for a fixed finite sum of such monomials with
uniformly bounded coefficient `ell1` mass.

#### Proof

Thin so that every internal offset difference is eventually constant or
escapes.  Merge the eventually constant clusters into fixed bounded
functions.  In the covariance of (2.6), a cross-copy collision can occur
only when the averaging gap is within a bounded distance of one of the at
most `q^2` differences `a_(d,j)-a_(d,i)`; include zero as well.

If uniform covariance decay failed away from widening neighborhoods of
these centers, a subsequence and one offending gap would give at most `2q`
fixed cluster functions at pairwise-separated times.  Mixing through order
`2q` would factor their joint moment and make the centered covariance zero,
a contradiction.  Choose the window radius tending to infinity slowly
enough that it remains `o(N_d)`, and apply Lemma 2.1.  Finite sums follow by
the triangle inequality.  QED.

At a hypothetical least failed order `r_0`, the corollary is available only
for `2q<r_0`.  It cannot be invoked for an unbounded physical degree.  It
also concerns degree in fixed orbit functions, not degree in a scalar
coordinate which already aggregates all `N_d` words.

### 2.1 Relation to R-736 and R-742

Lemma 2.1 extends the R-736 fixed/uniform-Rajchman estimate to a finite set
of moving resonances.  It is weaker than the exact R-742 additive-energy
calculation in one direction and stronger in another:

* R-742 allows a complete moving reverse word polynomial and uses its exact
  matched provenance, but needs a bounded Haar spectral density;
* Lemma 2.1 needs only correlation decay away from finitely many resonances,
  but gives no estimate for a generic high-degree moving reader.

Neither statement estimates a diagonal trace until the trace has first been
identified with a scalar or norm of the corresponding collective average.

### Lemma 2.3 (uniform large-subset average of one fixed mark)

Retain the full word set of size `N_d` and its gap bound (2.1).  Let
`D_d` be **any** subset of word addresses of size `J_d>=delta N_d`, where
`delta>0` is fixed, and put

```text
B_(D_d)=J_d^(-1)sum_(u in D_d)V^(s_u).              (2.7)
```

If `m` is one fixed centered vector whose `V`-autocorrelation is Rajchman,
then

```text
||B_(D_d)^*m||_2^2
 <=[(2H+1)N_d/J_d^2]||m||_2^2
   +sup_(|k|>H)|<V^k m,m>|                         (2.8)

 <=[(2H+1)/(delta^2 N_d)]||m||_2^2+omega_m(H).     (2.9)
```

Consequently

```text
sup_(D subset W_d, |D|>=delta N_d)||B_D^*m||_2 ->0. (2.10)
```

#### Proof

The signed-gap multiplicity inside `D_d` is bounded by that of the full word
set, hence by `N_d`; it need not be bounded by `J_d`.  Expand the left side
of (2.8), use that bound on the `2H+1` near gaps, and use the displayed
autocorrelation supremum on all other pairs.  This proves (2.8)--(2.9).
First choose `H`, then let `d` tend to infinity.  QED.

The subset qualification is important.  A gap fiber supplies only its set
of starting addresses, not the full word average.  Formula (2.9), rather
than an unlicensed replacement by `A_d`, is the exact reason a positive-
density fiber is still killed.

In the R-760F application, `m` is the same inherited original mark on every
selected row.  Its source translate has the same two-point coefficients as
the original mixing Koopman orbit.  Thus its autocorrelation is Rajchman.
This statement does not assert that the whole protected directing-source
action is mixing.

The same proof permits a moving `m_d` if its autocorrelation is uniformly
small outside at most `K` moving windows of radius `H_d=o(N_d)`.  The first
term in (2.8) is then multiplied by `K(2H_d+1)` and still vanishes uniformly
on `|D_d|>=delta N_d`.  In particular, Corollary 2.2 applies when `m_d` is a
uniformly bounded finite sum of physical orbit monomials of one fixed degree
`q` and mixing is already known through order `2q`.  This is the precise
positive meaning of a **fixed-degree collective mark**.  It does not apply
to a polynomial of fixed scalar degree in a clipped variable which already
contains the complete word sum.

---

## 3. The exact same-row trace reduction which would close the atom

Let `(C_d,V_d)` be the actual protected directing source on one selected
row, let `m_d in L2(C_d)` be the inherited centered mark, and let
`h_(d,e)` be the protected conditional source vector of the all-common edge
query.  Suppose a matching sector is divided into a fixed number of address
templates `alpha`, with

```text
S_(d,alpha)={e_(alpha,w):w in W_(d,alpha)},
J_(d,alpha)=|W_(d,alpha)|asymp N_d.                 (3.1)
```

### Proposition 3.1 (JOINT co-orbit square reduction)

Assume, on the same physical row and before taking the protected scalar,

```text
h_(d,e_(alpha,w))=V_d^(s_(alpha,w))g_(d,alpha),     (3.2)
```

and that the marked atom is exactly

```text
Q_d^atom=M_d^(-1/2)sum_alpha sum_w
 Re <m_d,|h_(d,e_(alpha,w))|^2>.                   (3.3)
```

Put

```text
G_(d,alpha)=|g_(d,alpha)|^2-||g_(d,alpha)||_2^2,
A_(d,alpha)=J_(d,alpha)^(-1)sum_w V_d^(s_(alpha,w)). (3.4)
```

If `int m_d=0`, then exactly

```text
Q_d^atom=sum_alpha [J_(d,alpha)/sqrt(M_d)]
 Re <m_d,A_(d,alpha)G_(d,alpha)>.                  (3.5)
```

Consequently, if the number of templates is bounded,
`sup_d||m_d||_2<infinity`, and

```text
max_alpha ||A_(d,alpha)G_(d,alpha)||_2 ->0,         (3.6)
```

then `Q_d^atom->0`.

#### Proof

Unitarity and multiplicativity of the source Koopman operator give

```text
|h_(d,e_(alpha,w))|^2
 =V_d^(s_(alpha,w))|g_(d,alpha)|^2.                (3.7)
```

Insert (3.7) into (3.3), subtract the constant squared norm using
`<m_d,1>=0`, and factor out `J_(d,alpha)`.  This proves (3.5).  Cauchy--
Schwarz, bounded `J_(d,alpha)/sqrt(M_d)`, and (3.6) prove the conclusion.
QED.

### Proposition 3.2 (heavy exact-gap slices vanish with a moving feature)

Let `S_d` be the current matching, oriented by increasing word time, and let

```text
E_(d,g)=S_d intersect {(u,v):s_u<s_v, s_v-s_u=g}
```

be its exact-gap fiber.  Let `D_(d,g)` be its starting addresses and
`j_(d,g)=|D_(d,g)|`.  At depth `d`, write `(C_d,V_d)` for the actual
directing source and its source action.  Let `m_d in L2_0(C_d)` be the copy
of one fixed inherited centered mark `m`, with the exact common envelope

```text
<V_d^k m_d,m_d>=<U^k m,m>              for every k in Z.       (3.8a)
```

Assume the actual same-row conditional source query has the exact form

```text
h_(d,u,v)=V_d^(s_u)h_(d,g),                         (3.8)
```

and

```text
sup_(d,g)||h_(d,g)||_4^2<=C_4.                     (3.9)
```

Define

```text
q_(d,g)=M_d^(-1/2)sum_((u,v) in E_(d,g))
 Re <m_d,|h_(d,u,v)|^2>.                           (3.10)
```

For every fixed `delta>0`,

```text
sup_(g:j_(d,g)>=delta N_d)|q_(d,g)| ->0.           (3.11)
```

#### Proof

By (3.8) and adjunction,

```text
q_(d,g)
 =[j_(d,g)/sqrt(M_d)]
  Re <B_(D_(d,g))^*m_d,|h_(d,g)|^2>,              (3.12)

B_(D)=j_(d,g)^(-1)sum_(u in D)V_d^(s_u).
```

The scalar prefactor is uniformly bounded because `j_(d,g)<=N_d` and
`sqrt(M_d)asymp N_d`.  Holder gives
`|||h_(d,g)|^2||_2=||h_(d,g)||_4^2<=C_4`.  Apply Lemma 2.3 uniformly over
all subsets of density at least `delta`; (3.8a) identifies its Rajchman
envelope with that of the one fixed mark.  QED.

The important quantifier is that `h_(d,g)` may depend on both `d` and the
moving gap `g`.  The average was moved onto the one fixed mark before the
moving feature was estimated.

The conclusion remains true for the uniformly bounded physical-degree
moving marks described after Lemma 2.3.  It is not asserted for the merely
finite-at-depth R-767 clipped-flat surrogate.

For a matching of total size `J_d<=N_d/2`, there are at most
`1/(2delta)` fibers with `j_(d,g)>=delta N_d`.  Hence (3.11) also kills the
sum of all heavy fibers, uniformly for fixed `delta`.

### 3.1 The exact many-thin-gap threshold

Orient an arbitrary matching by increasing word time and write `j_g` for
its exact-gap multiplicities.  Put

```text
a_g=<B_(D_g)^*m_d,|h_(d,g)|^2>.                    (3.13)
```

The remaining thin contribution is

```text
Q_d^thin=M_d^(-1/2)sum_(g:j_g<delta N_d)j_g Re a_g. (3.14)
```

Since the gap classes partition the matching,

```text
sum_g j_g=J_d<=N_d/2,
sum_(g thin)j_g^2<=delta N_d J_d.                  (3.15)
```

Therefore the exact sufficient joint estimate is

```text
sum_(g thin)|a_g|^2<=C_joint                       (3.16)
```

with `C_joint` independent of depth and `delta`.  Indeed, Cauchy--Schwarz
and (3.15) give

```text
|Q_d^thin|
 <=[delta N_d J_d/M_d]^(1/2) C_joint^(1/2)
 <=sqrt(delta C_joint)+o(1).                       (3.17)
```

First let `d` tend to infinity, killing the heavy fibers, and then let
`delta` tend to zero.

Neither R-730 nor the scalar R-742 energy bound proves (3.16).  R-742
controls one matched coherent word polynomial after placing all its terms
in one bounded-Haar-density spectral channel.  Here the test
`|h_(d,g)|^2` may change with every gap.  In the extreme singleton case it
can norm the one translate `V^(-s_u)m` separately, making the left side of
(3.16) of order `N_d`.  Excluding that adaptation requires a JOINT
origin/Bessel statement for the whole gap family, not a second application
of the one-vector Blum--Hanson bound.

Propositions 3.1--3.2 keep the three indispensable typings together:

1. the same mark occurs in the actual R-753 scalar;
2. the same conditional source vectors occur in its protected PSD square;
3. the co-translation is the physical common translation of the same
   one-`T` edge query.

If (3.6) follows from Corollary 2.2, R-742, compact feature spray, or another
licensed spectral estimate, the critical atom is eliminated without first
forming the full Cartesian flat.  This is the most economical positive
route found in R-773.

### 3.2 Why this is not already a complete intertwining proof

Source/arm intertwining does suggest (3.2) for a genuine fixed edge template.
It does not imply (3.6).  The moving conditional response
`g_(d,alpha)=Q_dv_(d,alpha)` may have unbounded physical complexity, and
the source action need not be mixing on full protected-role functions.
Establishing a uniform Rajchman envelope for `G_(d,alpha)`, placing it in the
R-742 Haar band, or giving it uniformly bounded physical orbit degree is a
new origin statement.

Nor may (3.3) be reconstructed from separate sidewise atom catalogues.  The
R-762 cross-chart audit shows that identical marginal features permit cross
responses `+1,0,-1`.  The identity must be inherited on the same row from
the actual mark and protected compiler.

---

## 4. What the R-767 surrogate catalogue does not say

At every fixed depth R-767 legitimately performs the chronology

```text
unmarked nested laws
 -> one boundary-null finite grid
 -> one frozen finite continuous list
 -> one frozen finite polynomial list
 -> later row indices.                                      (4.1)
```

This closes the hard-atom transfer for a prescribed finite swap family.  It
does not provide any of the following depth-uniform assertions:

```text
one bound on polynomial degree over all d;
one bound on the boundary-transition modulus over all d;
one bound on physical word/Walsh degree;
one representation of |Q_dv_(d,alpha)|^2 by that catalogue;
one common source chart proving (3.2)--(3.3).                  (4.2)
```

The distinction between the first and third lines of (4.2) is essential.
Let

```text
v_N=N^(-1/2)sum_(j<=N)X_j,
L_N=sign(v_N).                                      (4.3)
```

On any clipped interval, a continuous cutoff approximating `sign` can be
uniformly approximated by a finite polynomial in the **one scalar** clipped
coordinate.  For each fixed `N` this is a finite catalogue.  As a function
of the individual signs, however, `L_N` has Walsh terms of growing degree
and reads all `N` coordinates.  Boundary concentration can force the
polynomial/cutoff accuracy to deteriorate with `N`.

Even a genuinely degree-one fixed source mark does not control a conditional
square.  In (0.7), `m` is one sign, but the amplitudes of the orthogonal
vectors depend on it, so the quadratic marked energy remains positive while
all linear mark coefficients vanish.  Thus the relevant compactness is that
of the response squares in (3.4), not merely syntactic finiteness or degree
of the external mark.

---

## 5. Exact stresses at the two sides of the graph-origin conjunction

### 5.1 Literal one-`T` exact-gap matching, but no marked entrance

Let `T` be the two-sided fair Bernoulli shift, let `x_k` be its coordinate
sign, and use the literal word times (1.1).  For an edge `e={u,v}` put

```text
Y_e=x_(s_u)x_(s_v).                                 (5.1)
```

This is the same fixed pure pair payload `xi(x,y)=x_0y_0` at every depth.
Distinct unordered edges give distinct Walsh characters, so

```text
<Y_e,Y_f>=1_(e=f).                                  (5.2)
```

In particular, for the exact-gap matching `S_d`,

```text
M^(-1/2)sum_(e in S_d)||Y_e||_2^2
 =J/sqrt(M)->sqrt(2)c_r,                            (5.3)

||J^(-1)sum_(e in S_d)Y_e||_2^2=1/J->0.            (5.4)
```

For an arm length `t`, if a conditional operator retained only the
all-common tuples indexed by this matching, the full Cartesian normalization
would be

```text
J/M^t->0.                                           (5.5)
```

Equations (5.3)--(5.5) are literal same-source, same-row and compatible with
the R-730 gap multiplicity and R-742 energy bounds.  The Bernoulli shift
mixes of all orders, so there is no positive marked nonproduct graph
coefficient.  This stress blocks a word-arithmetic or fixed-payload proof of
release, not an origin-sensitive use of the nonproduct response.

### 5.2 Fixed degree-one mark and positive critical square, but no graph origin

Let `m,B_1,B_2,...` be independent fair signs and choose
`0<rho_-<rho_+<1`.  Put

```text
rho_m=rho_+  if m=1,       rho_m=rho_- if m=-1,
h_j=rho_m B_j,
c=E rho_m^2,
a=E[m rho_m^2]=(rho_+^2-rho_-^2)/2>0.              (5.6)
```

Then exactly

```text
<h_j,h_k>=c 1_(j=k),
<m,h_j>=0,
E[m|h_j|^2]=a.                                     (5.7)
```

Index the first `J` vectors by the matching (1.2).  The marked trace is

```text
M^(-1/2)sum_(j<=J)E[m|h_j|^2]
 =aJ/sqrt(M)->a sqrt(2)c_r>0,                       (5.8)
```

while

```text
||M^(-t/2)sum_(j<=J)h_j||_2^2=cJ/M^t->0.           (5.9)
```

This is the scalar core of the exact R-762 conditional-source construction,
which also supplies conditionally iid arms, a fixed pair payload, and proper
faces.  Relabelling its disjoint blocks by the literal matching does not make
its protected law an off-diagonal graph cluster of the word-time powers.
In particular, the common amplitude `rho_m` is not obtained from physical
co-translation of one moving source coefficient as in (3.2).

The model proves that all of the following are insufficient without graph
origin:

```text
fixed bounded mark;
degree-one mark;
fixed finite-projective payload;
critical positive marked quadratic trace;
R730-legal matching address labels.                         (5.10)
```

### 5.3 Stationary majority variant

In the R-759 stationary source, the matching vectors are traveling iid bits
`B_(e,n)`.  The reader

```text
m_d=sign(sum_(e in S_d)B_(e,0))                    (5.11)
```

is bounded by one and has order-one response to the unit selected diagonal.
This keeps exact source covariance, but `m_d` is rebuilt from the current
matching and has growing word degree.  It is the direct stress against
promoting "finite at each depth" to "one uniformly bounded physical
catalogue".

The fixed-mark stress and stationary-majority stress cover opposite
loopholes; neither is a target counterexample.

---

## 6. Exact handoff

The critical atom is now localized more sharply than in R-772.

1. **Counting is finished.**  A no-free atomic matching can be one literal
   moving gap fiber and has exactly the protected critical size.
2. **A heavy gap is closed under JOINT.**  Source intertwining, the fixed
   centered inherited mark, R-730 multiplicity and the uniform payload `L4`
   estimate give Proposition 3.2.  Neither the moving gap nor its moving
   conditional feature causes a loss.
3. **The remaining atom is many-thin-gap.**  Equation (3.16) is the exact
   joint Bessel/additive-energy estimate which would close it; scalar R-742
   does not supply this for independently adaptive gap features.
4. **Failure of joint control must release mass.**  If the response squares
   remain adaptive/high-complexity, graph origin must turn that adaptation
   into a common-root packet, a same-compiler Cartesian reader, or an
   origin-licensed collision aggregate.  This is the release alternative in
   (0.8), not a consequence of finite catalogue size.

The shortest next lemma is therefore:

> **Critical thin-gap JOINT Bessel/release lemma.**  On every same-row
> R-760F protected critical atomic matching with positive normalized marked
> response after its heavy exact-gap fibers have been removed, either the
> adaptive thin-gap coefficients obey the square-sum bound (3.16) (or a
> physically typed R-742 equivalent), or the same scalar releases with a
> uniform lower bound to one of the already licensed common-root/Cartesian/
> collision endpoints.

The first alternative contradicts positivity by (3.17).  The second feeds
the R-771/R-772 handoff.  Proving that dichotomy still requires
genuine graph origin; it is not established here.

The companion checker
`verify_r773_critical_matching_collective_mark_attack.py` verifies the radix
matching, exact gap multiplicities and additive energy, the protected versus
Cartesian normalizations, the resonance-window inequality on exhaustive
finite data, and the fixed-mark conditional-source moments.

**Status:** candidate R-773 primary pending independent hostile audit.  No
universal multiple-mixing conclusion is claimed.
