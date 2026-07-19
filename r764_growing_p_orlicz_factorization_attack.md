# R-764G: growing-`p` and Orlicz audit of the first-swap factorization

## 0. Verdict

Taking

```text
p_N asymp log N                                      (0.1)
```

does neutralize the **numerical** graph-restriction loss:

```text
||D_N||_(L^(p_N)(mu_N^2)->L2(mu_N))=N^(1/p_N)=O(1). (0.2)
```

It also uniformly factors every finite `N`-half-graph through the reflexive
space `ell^(p_N)_N`.  Thus the Hilbert nuclear lower bound in R-764 does
**not** forbid arbitrary growing-`p` Banach factorizations.  Its exact scope
is Hilbert factorization.

The escape neither proves nor disproves the first swap.  It pays for (0.2)
by letting `p_N->infinity`.  Every finite-dimensional space remains
reflexive, but the family approaches `L-infinity` geometry, its
uniform-convexity modulus degenerates, and finite-rectangle factors can
escape into fresh blocks.  These facts do not produce a coherent reflexive
factorization of the one infinite response table

```text
H(a_2,b_1),        a_2,b_1->infinity,                (0.3)
```

through bounded sets in one coherent weakly compact representation.  They
also do not prove that such a representation is impossible for the genuine
table.  The exact stagewise premise is weaker than any depth-uniform claim:
at each fixed depth `d`, one reflexive space `E_d` and one finite bound
`C_d<infinity` for the whole table suffice.  Both may depend arbitrarily on
`d`; no common modulus, common space, or uniform-in-depth constant is used.

This distinction is exact.  Put

```text
p_N=max(2,log N),          q_N=p_N/(p_N-1).          (0.4)
```

For the half-graph `T_N(i,j)=1_(i<=j)`, take its `i`th row in
`ell^(p_N)_N` and the `j`th coordinate functional in `ell^(q_N)_N`.  Then

```text
T_N(i,j)=<x_i^(N),y_j^(N)>,
max_i||x_i^(N)||_(p_N)<=N^(1/p_N)<=e,
max_j||y_j^(N)||_(q_N)=1                            (0.5)
```

apart from an irrelevant finite initial range already absorbed by (0.4).
All finite half-graphs therefore have a uniform growing-`p` factorization.
Nevertheless the infinite half-graph has unequal iterated limits and cannot
factor through bounded sets in any one reflexive space with one consistent
pair of parameter maps.

Even the phrase “one common reflexive space” needs a coherence clause.  The
space

```text
E=(direct_sum_(N>=2) ell^(p_N)_N)_(ell2)             (0.6)
```

is reflexive.  Placing (0.5) in its `N`th block gives one common `E` and a
uniform constant for every **finite** half-graph.  The factors move to fresh
blocks and converge weakly to zero as the rectangle size grows; they do not define a
factorization of (0.3).  Hence a common ambient reflexive space plus
sizewise finite-rectangle factorizations is still insufficient.  What R-764
Proposition 1.1 needs is a literal factorization of each entire cofinal
two-parameter table, or a projectively coherent family of finite
factorizations whose limit remains weakly compact.

A fixed Orlicz space does not remove the graph loss.  If `Phi` is a
finite-valued Young function and the Luxemburg norm is used, the graph
indicator gives the exact lower bound

```text
||D_N||_(L^Phi(mu_N^2)->L2(mu_N))
 >=Phi^(-1)(N) ->infinity.                          (0.7)
```

For the subgaussian function `Phi_2(t)=exp(t^2)-1`,

```text
||D_N||>=sqrt(log(1+N)).                            (0.8)
```

Moreover the exponential Orlicz space is not reflexive: `Phi_2` fails the
`Delta_2` condition at infinity.  A uniform subgaussian envelope on the
**product-space** mark/payload is therefore neither a uniform restriction
bound nor a reflexive factorization.  The graph indicator is itself bounded
and subgaussian, yet its product Orlicz norm tends to zero while its graph
restriction is the constant one.

If one instead assumes a literal separated subgaussian factorization after
the graph pullback, then the factors have uniformly bounded `L2` norms and
R-764's Hilbert lemma closes the swap.  That is a valid stronger hypothesis,
but it is not supplied by bounded R-733 payloads or the fixed finite R-749
mark.

Thus the exact answer is:

```text
p_N~log N removes the raw N^(1/p) norm;                       YES

it produces a coherent whole-table reflexive/WAP
factorization of the actual fixed-depth H_d(a_2,b_1);         NO ARROW

one fixed reflexive Orlicz space has uniform graph norm;      NO

one fixed separated subgaussian post-restriction envelope
would close the swap;                                        CONDITIONAL

Hilbert half-graph nuclear lower bound forbids growing-p;     FALSE
it forbids one Hilbert bound uniform over half-graph size only.
```

The primary R-764 quantifiers are corrected in parallel: only per-depth
boundedness is required.  No multiple-mixing theorem or genuine graph
counterexample is claimed.

---

## 1. Exact growing-`p` restriction ledger

R-764 Proposition 3.1 gives, on a uniform `N`-point space,

```text
||D_N||_(L^p(mu_N^2)->L2(mu_N))=N^(1/p),
                                      2<=p<=infinity. (1.1)
```

Let `p_N=c log N` once `N` is large enough that `p_N>=2`.  Then exactly

```text
N^(1/p_N)=exp(1/c).                                 (1.2)
```

Thus interpolation all the way toward `L-infinity` can keep the graph norm
bounded.  There is no arithmetic mistake in this proposal.

### Proposition 1.1 (finite half-graphs also admit the escape)

For `T_N(i,j)=1_(i<=j)`, define

```text
x_i^(N)=(T_N(i,1),...,T_N(i,N)) in ell^(p_N)_N,
y_j^(N)=e_j in ell^(q_N)_N.                         (1.3)
```

Then (0.5) holds.

#### Proof

Coordinate duality gives the entries.  The row `x_i^(N)` has `N-i+1`
ones, hence

```text
||x_i^(N)||_(p_N)=(N-i+1)^(1/p_N)<=N^(1/p_N).       (1.4)
```

Every coordinate functional has dual norm one.  QED.

This proposition explains why the R-764 Hilbert estimate

```text
gamma_2(T_N)>=||T_N||_*/N=(1/pi)log N+O(1)          (1.5)
```

cannot be quoted against (1.3).  Schatten Cauchy--Schwarz in the proof of
(1.5) is a Hilbert factorization inequality.  The Banach row-coordinate
factorization (1.3) has constant at most `e` when `p_N=log N`.

What (1.3) factors is one finite parameter rectangle.  The infinite row of
the half-graph contains infinitely many ones and belongs to no fixed
`ell^p`, `p<infinity`; more invariantly, the unequal double limits prohibit
any bounded coherent reflexive factorization of the whole table.

---

## 2. The reflexivity modulus degenerates

Every `ell^(p_N)_N` is finite-dimensional and reflexive.  This statement has
no uniform content as `p_N->infinity`.

For `p>=2` and `0<epsilon<2`, take in `ell^p_2`

```text
u=(a,epsilon/2),       v=(a,-epsilon/2),
a=[1-(epsilon/2)^p]^(1/p).                          (2.1)
```

Then `||u||=||v||=1`, `||u-v||=epsilon`, and
`||(u+v)/2||=a`.  Therefore the modulus of convexity satisfies the exact
upper stress

```text
delta_(ell^p)(epsilon)
 <=1-[1-(epsilon/2)^p]^(1/p).                       (2.2)
```

For every fixed `epsilon<2`, the right side tends to zero as `p->infinity`.
With `p_N=c log N` and `epsilon=1`,

```text
delta_(ell^(p_N))(1)
 <=1-[1-N^(-c log 2)]^(1/(c log N))->0.             (2.3)
```

The dual exponents simultaneously satisfy

```text
q_N-1=1/(p_N-1)->0,                                 (2.4)
```

so the dual geometry approaches `ell^1`.  The family has no common
superreflexive modulus from which a rectangle-size-uniform weak-compactness
argument could be extracted.  Such a modulus is not required by the
stagewise Grothendieck swap.

Failure of uniform convexity alone does not imply that no common reflexive
ambient space exists.  Indeed (0.6) is such a space.  This is why the exact
firewall is **coherence**, not the slogan “the spaces are not uniformly
reflexive.”

### Proposition 2.1 (a common reflexive block space is still vacuous)

Let `E` be (0.6), and let `E^*` be the `ell2` sum of the dual blocks
`ell^(q_N)_N`.  Embed `x_i^(N)` and `y_j^(N)` in their `N`th blocks.  Then

```text
<x_i^(N),y_j^(N)>_(E,E*)=T_N(i,j),
||x_i^(N)||_E<=e,       ||y_j^(N)||_(E*)=1.          (2.5)
```

The space `E` is reflexive because it is an `ell2` sum of finite-dimensional
reflexive spaces.  For every fixed finite set of coordinates in the direct
sum, the size-`N` factors eventually vanish on it; hence they converge
weakly to zero as `N->infinity`.  Their same-depth pairings (2.5) survive
only because both sides escape to the same fresh block.

This is the Banach analogue of the synchronized-diagonal firewall.  Weak
limits of the individual sides do not control pairings in which both sides
move together.  A Grothendieck argument applies to one fixed table with
one `a`-map and one `b`-map; it does not apply to an unrelated new pair of
maps in a fresh block at every depth.

---

## 3. Fixed Orlicz spaces: exact indicator obstruction

Let `Phi:[0,infinity)->[0,infinity)` be a finite-valued Young function and
use the Luxemburg norm on a probability space:

```text
||f||_Phi=inf{lambda>0:E Phi(|f|/lambda)<=1}.        (3.1)
```

For an event `A` of probability `t`, direct substitution gives

```text
||1_A||_Phi=1/Phi^(-1)(1/t).                        (3.2)
```

On `Omega_N^2`, the graph of a permutation has probability `1/N`, whereas
its restriction under `D_N` is the constant one on `Omega_N`.  Therefore

```text
||D_N||>=
 ||1||_(L2)/||1_graph||_Phi
 =Phi^(-1)(N).                                      (3.3)
```

For every fixed finite-valued unbounded `Phi`, the right side tends to
infinity.  A fixed reflexive Orlicz choice cannot avoid this.  Standard
Orlicz reflexivity requires both `Phi` and its complementary Young function
to satisfy suitable `Delta_2` conditions; those conditions do not stop
`Phi^(-1)(N)` from diverging.

To make (3.3) bounded, the Young function must depend on `N` and approach a
hard `L-infinity` cutoff.  The polynomial choice

```text
Phi_N(t)=t^(p_N)                                    (3.4)
```

is exactly the growing-`p` construction of Section 1.  It gives reflexive
geometry separately for each finite `N`, but supplies neither a coherent
whole-table factorization nor evidence that a genuine one cannot exist.

---

## 4. The subgaussian envelope does not survive graph pullback

For

```text
Phi_2(t)=exp(t^2)-1,                                (4.1)
```

one has

```text
Phi_2^(-1)(s)=sqrt(log(1+s)).                       (4.2)
```

Equation (3.3) becomes the exact lower bound (0.8).  More strongly,

```text
||1_graph||_(Phi_2)=1/sqrt(log(1+N))->0,
||D_N1_graph||_2=1.                                (4.3)
```

The graph indicator is bounded by one, hence it lies in every uniform
subgaussian envelope used for the retained R-749/R-733 catalogue.  Product-
law subgaussian tails therefore give no uniform absolute continuity on the
moving graph laws.

The fixed exponential Orlicz space is not reflexive.  Indeed

```text
Phi_2(2t)/Phi_2(t)->infinity,                       (4.4)
```

so `Phi_2` fails `Delta_2` at infinity.  Passing to the Orlicz heart may
improve separability, but it does not create the missing uniform graph
restriction or a reflexive common-label factorization.

There is a valid stronger route.  If after the physical graph pullback the
actual response has a separated representation

```text
H(a,b)=int F_a conjugate(G_b)dmu,
sup_a||F_a||_(Phi_2)+sup_b||G_b||_(Phi_2)<=C,        (4.5)
```

then the probability-space embedding `L^(Phi_2)->L2` gives uniform Hilbert
bounds.  R-764 Proposition 1.1 applies and commutes the first swap.  The
word **after** is essential: R-733/R-749 bound the finite mark and payload
before the jointly moving same-source restriction and do not prove (4.5).

---

## 5. Exact weak-compactness requirement

The first-swap argument needs one of the following genuinely coherent
statements.

1. For each completed depth, factor the **entire cofinal table** (0.3), not
   merely every finite rectangle, through bounded sets in one reflexive
   space, with the `a` factor independent of `b` and conversely.
2. Give projectively compatible finite-rectangle factorizations whose
   limits define such maps and remain in a relatively weakly compact set.
3. Bypass factorization and prove the response-weighted legal-band estimate
   directly.

The quantifier is stagewise.  For every fixed completed depth `d`, the space,
exponent and finite factor bound may be chosen anew as `E_d`, `p_d` and
`C_d`.  Grothendieck's criterion is exact and inserts none of them into the
later error ledger.  Only coherence across all finite rectangles of that
one infinite table is required; coherence or boundedness across different
depths is not.

The following data do not suffice:

```text
uniform bound for every finite rectangle;
reflexivity of a new finite-dimensional space at each rectangle size;
one artificial reflexive direct sum containing all depth blocks;
uniform product-law L-infinity or subgaussian envelopes;
bounded graph restriction after choosing p_N~log N.               (5.1)
```

The last line controls only operator magnitude.  It does not turn a jointly
`(a,b)`-dependent graph/mark operator into separated parameter maps.

For the infinite half-graph, any coherent bounded reflexive factorization
would contradict its iterated limits:

```text
lim_i lim_j 1_(i<=j)=1,
lim_j lim_i 1_(i<=j)=0.                             (5.2)
```

This qualitative reflexive obstruction survives growing-`p`.  The
quantitative nuclear lower bound (1.5), however, remains Hilbert-specific.
Keeping these two statements separate is mandatory.  The obstruction
applies when an infinite half-graph occurs inside one fixed-depth table.
The finite R-764 chart and fresh-block construction do not establish that
occurrence for the genuine R-749 response.

---

## 6. Consequence for the genuine R-749/R-733 first swap

The retained atom count, atom floor and R-733 projective bounds give a
uniform `L-infinity` catalogue.  Hence they also give uniform `L^(p_N)` and
subgaussian bounds before graph pullback.  Sections 1 and 4 show why neither
observation is enough:

```text
bounded catalogue
 -> bounded joint graph operator in a growing L^(p_N) scale;      POSSIBLE

bounded joint graph operator
 -> separated a_2/b_1 response factorization;                     NO ARROW

separated whole-table reflexive factorization
 -> Grothendieck commute and first legal swap;                     PROVED R764.
```

The narrow remaining stagewise lemma is

```text
G_first-stage-WAP:
for every fixed completed depth d, prove the Grothendieck double-limit
property for the actual same-source cofinal (a_2,b_1)-response table H_d.

G_first-p (sufficient form):
construct separated maps for that entire table in one reflexive E_d, with
finite cofinal sup bounds C_d for the frozen finite catalogue.            (6.1)
```

The exponent, space and bound may depend arbitrarily on depth; exact
double-limit equality at a fixed depth only needs that particular space to
be reflexive and its factor sets bounded.  What may not be substituted is a
collection of unrelated finite-rectangle factorizations.

No current theorem proves `G_first-stage-WAP` or constructs `G_first-p`.
The half-graph and block-sum
ledgers show why interpolation, Orlicz uniform integrability, or abstract
finite-dimensional reflexivity alone do not construct it.  They do not
refute the genuine stagewise lemma either.

---

## 7. Final ledger

```text
raw graph restriction in L^p, fixed p<infinity
 -> uniform norm;                                                FALSE

p_N~log N
 -> uniform raw graph norm and finite half-graph Banach factors; PROVED

p_N~log N
 -> uniform convexity/reflexivity modulus;                       FALSE

finite factors in one reflexive ell2 block sum
 -> coherent factorization of the infinite half-graph table;     FALSE

finite half-graph and fresh-block stresses
 -> failure of G_first-stage-WAP for the genuine R749 table;      NO

fixed reflexive Orlicz space
 -> uniform graph restriction;                                  FALSE

fixed subgaussian product envelope
 -> uniform graph restriction;                                  FALSE,
                                                        loss sqrt(log N)

literal separated post-restriction subgaussian envelope
 -> Hilbert factorization and first-swap closure;                 PROVED
                                                        conditionally

bounded R733/fixed finite R749 inputs
 -> that separated envelope, G_first-p or G_first-stage-WAP;     OPEN.
```

Growing `p` is a real norm optimization, not a proof of weak compactness.
The remaining issue is still separated physical provenance of the actual
response table.  No result here proves or disproves mixing of all orders.
