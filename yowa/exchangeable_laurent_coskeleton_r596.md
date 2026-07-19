# R-596: the exchangeable Laurent coskeleton and fresh face innovations

**Status:** completed/registered exact no-go with a Boolean-innovation
theorem (2026-07-15 UTC).

## 0. Verdict

Continue R-594 with one fixed stationary sign process `X` and Laurent
filters `(P_i)`.  Adjoin the common root

```text
W_empty=X,
Q_A=product_(i in A)P_i,
W_A=Phi_(Q_A)X                         (A finite, A!=empty). (0.1)
```

For every inclusion `A subset B`, every ordering of the added labels gives
the literal physical identity

```text
Phi_(Q_(B\A))W_A=W_B.                                  (0.2)
```

All squares commute and all paths with the same initial and terminal faces
have the same complete-process value.

One simultaneous marked Ramsey diagonal can retain (0.1), every path name,
and every finite subset cell.  Its exact output is a projective random
subset array `(Z_A)_(A finite subset N)`, invariant under increasing
injections of the vertex labels.  This is a contractable/order-spreadable
array.  It is **not automatically vertex-exchangeable**.  The usual
spreadable-sequence theorem applies to each rooted cone sequence, not to the
whole unbounded-arity subset array.

There is, however, a genuinely new fixed identity.  Define the Boolean
Möbius innovations

```text
R_A=product_(i in A)(1+P_i),
J_A=product_(B subset A)W_B.                           (0.3)
```

Then, exactly at every physical stage,

```text
sum_(B subset A)Q_B=R_A,
J_A=Phi_(R_A)X,
W_A=product_(B subset A)J_B.                           (0.4)
```

The last two transforms are inverse continuous, label-equivariant Boolean
zeta transforms.  Hence they pass to the limit:

```text
I_A=product_(B subset A)Z_B,
Z_A=product_(B subset A)I_B.                           (0.5)
```

Global Fourier positivity gives a nonnegative mixed Walsh table for the
`I_A`, but (0.5) is an invertible change of coordinates.  It does not say
that a higher face is determined by its proper faces, that an innovation is
independent, or that any `R_A` has bounded radius.

For every finite root `[s]`, the cone rows

```text
C_j^(s)=(Z_(A union {j}):A subset [s]),        j>s,    (0.6)
```

form a genuine exchangeable sequence relative to their repeated root.
They have an empirical directing kernel `Theta_s` on `K^(2^s)`.  These
kernels satisfy

```text
(pi_s)_*Theta_(s+1)=Theta_s,
Theta_s(Dz)=(S^(times 2^s))_*Theta_s(z).               (0.7)
```

Thus the whole directing hierarchy is projectively compatible and its
**law** is stationary.  No `Theta_s` is forced to be fixed by time, and the
hierarchy does not make the full subset array exchangeable.

The decisive all-depth stress is explicit.  Let `X` be iid signs of mean
`beta in (0,1)` and take normalized, mutually dissociated superlacunary
weight-`r` filters

```text
P_i=1+sum_(c=1)^(r-1)u^(N_(i,c)).                      (0.8)
```

The marked local limit has independent complete-process innovations
`I_B`, independent across finite `B`, with

```text
E I_B(0)=beta^((r-1)^|B|),
Z_A=product_(B subset A)I_B.                           (0.9)
```

It is actually fully vertex-exchangeable, stronger than the general legal
limit.  It realizes every path-name identity at every depth and has one
fresh nondegenerate innovation on every face:

```text
h(Z_A | Z_B:B proper subset A, Z_empty)
 =H_2((1+beta^((r-1)^|A|))/2)>0.                      (0.10)
```

The exact weights and biases are

```text
wt(Q_A)=r^|A|,             E Z_A(0)=beta^(r^|A|),
wt(R_A)=(r-1)^|A|.                                   (0.11)
```

For `k` vertices, the physical rooted catalogue has entropy rate `h(X)`,
whereas its marked limit has entropy rate

```text
sum_(j=0)^k binom(k,j)
  H_2((1+beta^((r-1)^j))/2).                          (0.12)
```

The stress uses one fixed stationary mixing-of-all-orders source, has
`phi>=0`, persistent first-level bias `beta^r`, fixed weight, and internal
separation.  It deliberately violates the fair-sign normalization.  At
`beta=0`, every nonzero Bernoulli character, including every first-level
syndrome, has mean zero.

The remaining stresses keep the scopes separate.

* A flat ideal mixture is fair, globally Fourier-nonnegative, has a fixed
  separated weight-three family, and biases every nonempty decorated face.
  Its higher cells become independent Haar rows on one component and all
  plus on the other.  The component label is a fixed invariant phase and
  the source is nonmixing.
* A positive finite-range Gibbs law realizes every finite decorated
  simplex, including all `Q_A`, with fairness, mixing, nonnegative Fourier
  transform, and positive biases.  Its law and interaction range change
  with the simplex.
* An abstract fair noisy-parity innovation hierarchy has the exact
  proper-face product law at every first-level least-order block, all
  identities (0.5), a mixing time action, and no invariant phase.  It lacks
  one-source Laurent graph and one-stream entropy provenance.

Consequently, even full vertex exchangeability plus all finite-subset cells
and all path equalities does not force a fixed vertex operation, quenched
proper-face descent, a global invariant phase, or an entropy contradiction.
The only new fixed structure is the Boolean innovation transform (0.5).
Turning its moving filters `R_A` into a bounded-radius operation or pulling
one of its time-invariant scalars back to the original source remains a
theorem-strength step.  No order descent is obtained.

---

All entropy logarithms below are natural, and

```text
H_2(p)=-p log p-(1-p)log(1-p).
```

## 1. The marked Boolean diagram at a physical stage

Let

```text
Lambda=F_2[u,u^(-1)],       Phi_pPhi_q=Phi_(pq).       (1.1)
```

For a finite label set `A`, use the conventions

```text
Q_empty=1,                  Q_A=product_(i in A)P_i,
W_A=Phi_(Q_A)X.                                      (1.2)
```

If `A subset B`, then

```text
Phi_(Q_(B\A))W_A
 =Phi_(Q_(B\A)Q_A)X
 =Phi_(Q_B)X=W_B.                                    (1.3)
```

For `A subset B subset C`, the complements are disjoint and

```text
Q_(C\B)Q_(B\A)=Q_(C\A).                             (1.4)
```

Thus the map name attached to `A->C` is the composite of the names on
`A->B->C`.  Equivalently, for distinct labels `i_1,...,i_l` outside `A`,

```text
Phi_(P_(i_sigma(l))) ... Phi_(P_(i_sigma(1)))W_A
 =W_(A union {i_1,...,i_l})                           (1.5)
```

for every permutation `sigma`.  These are type-correct identities of
complete processes.  No repeated label is allowed: applying `P_i` twice
would produce `P_i^2`, not a set face.

For each `k`, mark the random induced diagram on labels
`m_1<...<m_k` by:

1. every `W_A`, `A subset [k]`, including the common `W_empty=X`;
2. a separate name for every evaluation path in (1.5);
3. both names of every commutative square.

There are finitely many such coordinates for fixed `k`, all in a finite
power of the compact row space `K={-1,1}^Z`.  Every pair of names which
should agree lies on a closed diagonal.

## 2. One simultaneous Ramsey extraction: exact symmetry scope

Give each finite marked-diagram law space a compatible weak metric.  Apply
the metric Ramsey diagonal of R-594, now coloring a `k`-subset by the law of
its **entire** marked `k`-diagram.  There are retained physical labels
`n_1<n_2<...` and consistent limiting laws `Lambda_k` such that, for every
`k` and `epsilon>0`,

```text
d_w(Law(marked diagram on n_(j_1),...,n_(j_k)),Lambda_k)<epsilon
                                                               (2.1)
```

whenever `j_1<...<j_k` are sufficiently far in the retained tail.

Restriction to any increasing subtuple commutes with taking the limit.
Kolmogorov extension therefore gives a random marked array

```text
(Z_A:A finite subset N)                               (2.2)
```

whose law is invariant under every increasing injection of `N`.  Every
path name with terminal set `B` equals `Z_B` almost surely, because the
corresponding physical laws were supported on a closed diagonal.

This is the strongest automatic symmetry.  A subset-indexed contractable
array need not be invariant under arbitrary vertex permutations.  For an
exact counterexample, let `(U_i)` be iid continuous variables and put

```text
H_{ {i,j} }=U_min(i,j).                               (2.3)
```

It is invariant under increasing injections.  On three vertices,

```text
H_12=H_13 almost surely,
P(H_12=H_23)=0.                                       (2.4)
```

Swapping vertices `1` and `2` exchanges these events, so the law is not
vertex-exchangeable.  Projectivity and unordered subset indexing do not
remove order information.

Accordingly no Aldous--Hoover representation is invoked for (2.2).  Such a
representation requires joint vertex exchangeability, an extra hypothesis.
The Bernoulli and flat-ideal limits below have that stronger symmetry by a
direct latent construction; they still do not force operational closure.

## 3. The fixed Boolean Möbius identity

Define

```text
R_A=product_(i in A)(1+P_i).                          (3.1)
```

Distributivity in `Lambda` gives coefficient by coefficient

```text
R_A=sum_(B subset A) product_(i in B)P_i
   =sum_(B subset A)Q_B.                              (3.2)
```

Pointwise multiplication of sign processes corresponds to Laurent
addition.  Therefore

```text
J_A:=product_(B subset A)W_B
    =Phi_(sum_(B subset A)Q_B)X
    =Phi_(R_A)X.                                      (3.3)
```

Conversely,

```text
product_(B subset A)J_B
 =product_(C subset A) W_C^(#{B:C subset B subset A}). (3.4)
```

The exponent in (3.4) is `2^(|A|-|C|)`, which is odd only for `C=A`.
Since sign squares are one, (3.4) equals `W_A`.  Thus the Boolean zeta map

```text
(W_A) |->(J_A),       J_A=product_(B subset A)W_B     (3.5)
```

is its own inverse on every finite diagram.  It is continuous, commutes
with restrictions, commutes with vertex relabeling, and uses no moving time
coordinate.  Passing to (2.2) proves (0.5).

This identity is exact but not rigid: (3.5) is a bijection on the whole
finite cube of process coordinates.  An arbitrary projective law of
innovations `(I_A)` produces a projective law of cells via the second line
of (0.5).  The moving Laurent origin adds moment constraints, not a
coskeletal determination statement.

If the source has

```text
phi(q)=E chi_q(X)>=0             for every q,          (3.6)
```

then for arbitrary distinct decorated cells and time characters `a_l`,

```text
E product_l chi_(a_l)(J_(A_l))
 =phi(sum_l a_l R_(A_l))>=0.                          (3.7)
```

Hence the limiting innovation array has a globally nonnegative mixed
Walsh table.  This is still annealed.  It neither makes the innovations
independent nor makes their conditional Fourier coefficients nonnegative.

In the normalized R-566 setting, each `P_i` contains the marked monomial
`1`.  If `wt(P_i)=r`, then `R_{ {i}}=1+P_i` is the proper remote
`(r-1)`-role parity.  At a least failed order its limiting one-site mean is
zero and its complete-process marginal is the coordinatewise product of
`r-1` independent source copies.  This constrains the barycenter of the
first innovation layer.  It does not condition that proper-face law over
any directing kernel.  For `|A|>1`, cross-label collisions can also occur;
internal separation inside each `P_i` alone gives no fixed radius or exact
weight for `R_A`.

## 4. The exchangeable rooted-cone directing hierarchy

Although the full array (2.2) need not be vertex-exchangeable, it contains
canonical exchangeable sequences at every finite root.

Let `[s]={1,...,s}` and put

```text
Root_s=(Z_A:A subset [s]),
Cone_j^s=(Z_(A union {j}):A subset [s]),       j>s.   (4.1)
```

### Proposition 4.1 (relative cone de Finetti)

For every `s`, the sequence `((Root_s,Cone_j^s))_(j>s)` is spreadable and
hence exchangeable.  There is a random probability measure

```text
Theta_s in Prob(K^(2^s))                              (4.2)
```

such that, conditional on `(Root_s,Theta_s)`, the cones are iid with common
law `Theta_s`.  Canonically,

```text
Theta_s=lim_(N->infinity)N^(-1)sum_(j=s+1)^(s+N)
              delta_(Cone_j^s)                        (4.3)
```

weakly on a countable determining family.

#### Proof

An increasing injection of the tail labels which fixes `[s]` preserves the
law (2.2).  Repeating the same `Root_s` in every row, the displayed sequence
is spreadable in the standard Borel space
`K^(2^s) times K^(2^s)`.  The Ryll--Nardzewski sequence theorem makes it
exchangeable, and ordinary de Finetti gives its empirical directing
measure.  Because the first coordinate is identical in every row, that
measure is almost surely `delta_(Root_s) tensor Theta_s`.  This proves the
conditional-iid assertion and (4.3).  QED.

Let `pi_s:K^(2^(s+1))->K^(2^s)` retain cone coordinates indexed by
`A subset [s]`, omitting those which contain `s+1`.  For `j>s+1`,

```text
pi_s(Cone_j^(s+1))=Cone_j^s.                          (4.4)
```

Removing the single row `j=s+1` does not change an empirical limit, hence

```text
(pi_s)_*Theta_(s+1)=Theta_s            almost surely. (4.5)
```

Also `Cone_(s+1)^s` is, conditionally, one sample from `Theta_s`, and
`Root_(s+1)=(Root_s,Cone_(s+1)^s)`.  Thus (4.5) is a genuine projective
directing hierarchy, not a list of unrelated de Finetti measures.

Let `D` shift every complete-process coordinate by `S`, and let
`V_s(theta)=(S^(times 2^s))_*theta`.  Applying `D` inside (4.3) gives

```text
Theta_s(Dz)=V_s(Theta_s(z)).                           (4.6)
```

The joint law of `(Root_s,Theta_s)_(s>=0)` is stationary under these maps.
Equation (4.6) does not say `V_sTheta_s=Theta_s` pointwise.  Even all levels
together can carry a mixing time action.

The cone theorem does not upgrade (2.2) to vertex exchangeability.  The
order-dependent example (2.3) has exchangeable rooted cone sequences too:
at a fixed initial root they are conditionally constant or iid.  Nor does
conditional iid make a higher cell a fixed function of a lower one; fresh
top-face noise is allowed by de Finetti at every new root.

## 5. What the physical code and entropy retain

For a physical `k`-diagram, the root coordinate is `X` itself.  Therefore

```text
h(W_A:A subset [k])=h(X).                             (5.1)
```

Even if the root is omitted, the nonempty catalogue contains a singleton
syndrome and is a finite-to-one Laurent factor; R-592 again gives entropy
rate `h(X)`.  The entire exponentially large diagram is one stream.

Every path in (1.5) can be added as a separate marked coordinate.  Since it
equals its terminal cell, all such equalities pass to the limit.  What does
not pass is the graph assertion that a terminal cell is obtained from its
initial cell by a **fixed** map.  The operator names are

```text
Q_(B\A)=product_(i in B\A)P_i,                        (5.2)
```

whose radii and coefficients move with the physical vertices.  Equality of
all path names says only that many duplicate coordinates equal `Z_B`.

Likewise `J_A=Phi_(R_A)X` is a physical graph relation with moving `R_A`.
The limit retains the first equality in (0.5), because it is pointwise
multiplication of already retained cells, but not the graph of `Phi_(R_A)`
over `Z_empty`.

Entropy rate is upper semicontinuous under local convergence:

```text
h(limit)>=limsup h(physical diagram)=h(X).             (5.3)
```

There is no upper cap.  At every fixed time-window size, moving syzygies
and Bezout inverses can lie beyond the window.  Adding all subset cells
increases the number of escaped boundaries from linear to exponential; it
does not make the limit uniform.

## 6. Superlacunary biased Bernoulli at all depths

Let `X_t` be iid signs of mean `beta in (0,1)`.  Then

```text
phi(q)=beta^wt(q)>=0,
h_beta=H_2((1+beta)/2).                               (6.1)
```

Fix `r>=2`.  Choose positive integers `N_(i,c)`, `1<=c<r`, so that all
finite sums using at most one `N_(i,c)` per `i` are unique and distinct
sums in a retained tail differ by a quantity tending to infinity.  For
example, enumerate the pairs `(i,c)` and take rapidly separated powers of
two.  Put

```text
P_i=1+sum_(c=1)^(r-1)u^(N_(i,c)).                    (6.2)
```

These filters have fixed weight `r`, their internal gaps escape, and the
whole family is mutually dissociated for bounded time tests.

For a finite `A`, expanding coefficient by coefficient gives

```text
Q_A=product_(i in A)P_i
 =sum_(B subset A) sum_(c:B->[r-1])
       u^(sum_(i in B)N_(i,c(i))).                    (6.3)
```

All exponents in (6.3) are distinct.  The terms with exact nonzero-choice
set `B` number `(r-1)^|B|`; hence

```text
wt(Q_A)=sum_(B subset A)(r-1)^|B|=r^|A|.              (6.4)
```

For every partial colored set `(B,c)`, bounded windows around the source
locations in (6.3) become disjoint.  Their process limits are independent
copies `C_(B,c)` of `X`.  Define

```text
I_B=product_(c:B->[r-1]) C_(B,c).                     (6.5)
```

The empty product-index set has one choice, so `I_empty=C_empty`.  Distinct
`B` use disjoint latent families.  Thus the `I_B` are independent complete
iid-in-time sign processes and

```text
E I_B(0)=beta^((r-1)^|B|).                            (6.6)
```

Grouping (6.3) by `B` proves the all-depth limit formula

```text
Z_A=product_(B subset A)I_B.                          (6.7)
```

This is also the limit of the physical Möbius formula: expanding
`R_A=product_i(1+P_i)` leaves exactly the terms with nonzero-choice set
`A`, so

```text
wt(R_A)=(r-1)^|A|,        I_A=product_(B subset A)Z_B. (6.8)
```

Equations (6.4), (6.6), and the binomial theorem give

```text
E Z_A(0)
 =beta^(sum_(B subset A)(r-1)^|B|)
 =beta^(r^|A|)=phi(Q_A).                              (6.9)
```

More generally, let `F` be a finite set of cells `(A,t)` and put

```text
epsilon_(B,t)=#{A:(A,t) in F and B subset A} mod 2.  (6.10)
```

Then, coefficient by coefficient in the source polynomial and also from
(6.7),

```text
E product_((A,t) in F)Z_A(t)
 =beta^(sum_((B,t):epsilon_(B,t)=1)(r-1)^|B|)>=0.     (6.11)
```

This proves the complete finite label/time moment formula, including every
cancellation.

### 6.1 Symmetry, directing kernels, and time

The innovations are independent, and their laws depend only on `|B|`.
A finite vertex permutation therefore relabels identically distributed
latent families.  Formula (6.7) is equivariant, so this particular full
subset array is jointly vertex-exchangeable.  This is a direct construction;
no Aldous--Hoover theorem is needed.

For a root `[s]`, split

```text
Z_(A union {j})
 =Z_A product_(B subset A)I_(B union {j}).             (6.12)
```

Conditional on the root innovations `(I_B:B subset [s])`, the families on
the right indexed by different `j` are independent and identically
distributed.  This explicitly realizes `Theta_s`.  Every root innovation
and every fresh cone innovation is a complete Bernoulli process, so time
shifts all of them:

```text
I_B |-> S I_B.                                        (6.13)
```

The resulting action on the full directing hierarchy is Bernoulli and has
trivial invariant sigma-field.  The directing variables are nonconstant
and evolve; there is no fixed phase.

### 6.2 Fresh face entropy and absence of a fixed operation

The transform between `(I_B:B subset [k])` and
`(Z_A:A subset [k])` is bijective.  Since time coordinates are iid,

```text
h(Z_A:A subset [k])
 =sum_(B subset [k]) h(I_B)
 =sum_(j=0)^k binom(k,j)
    H_2((1+beta^((r-1)^j))/2).                        (6.14)
```

If the root is omitted, subtract
`H(Z_empty | Z_A:A nonempty)`, a number between zero and `h_beta`; the
remaining rate is still at least the sum over nonempty `B`.

From Boolean inversion,

```text
Z_A=I_A product_(B proper subset A)Z_B.               (6.15)
```

The innovation `I_A` is independent of all proper-face innovations and is
nondegenerate.  This proves (0.10).  In particular `Z_A` is not measurable
with respect to all its proper faces and the root.  A fortiori, for
`A proper subset B`, no fixed Laurent map, no bounded-radius measurable map,
and no complete-path function of `Z_A` can equal `Z_B`: the latter contains
the independent innovation `I_B`.

At every physical stage, by contrast, the rooted diagram is a deterministic
function of one path and has entropy rate `h_beta`.  Formula (6.14) is an
exponential local entropy jump.  It is the all-depth version of the R-594
moving-code wall.

### 6.3 Exact hypothesis audit

The model has:

```text
one fixed source                 yes
stationary, mixing of all orders yes
phi>=0                           yes
fixed weight/internal separation yes
persistent phi(P_i)=beta^r       yes
all subset/path decorations      yes
full vertex exchangeability      yes
source fairness                  no.                 (6.16)
```

The omission is decisive.  If `beta=0`, then (6.1) vanishes for every
nonzero Laurent polynomial, so `phi(P_i)=0`; there is no persistent biased
syndrome.  Biased Bernoulli audits compactness, operational closure, and
entropy, not the normalized fair-sign theorem.

## 7. A fair abstract proper-face hierarchy without Laurent provenance

The proper-face root ledger does not repair the abstract implication.  Let
`A` be a fair iid sign process.  For every nonempty finite label set `B`,
let `E_B` be independent iid sign processes of means `b_|B| in [0,1)`, and
put

```text
I_empty=A,                 I_B=A E_B       (B nonempty),
Z_C=product_(B subset C)I_B.                         (7.1)
```

For nonempty `C`, the factor `A` occurs `2^|C|` times, so

```text
Z_C=product_(empty!=B subset C)E_B.                   (7.2)
```

Consequently the root is fair and independent of all nonempty cells,
the singleton bias is `b_1`, every finite Walsh moment involving no odd
root occurrence is a product of nonnegative `b_j`, and an odd root
occurrence gives zero.  The entire mixed moment table is nonnegative.  The
time action is iid and mixing, so there is no invariant phase.

For a prescribed least order `r`, realize each first innovation
`I_{ {i}}=AE_{ {i}}` as a product of `r-1` remote roles.  Choose
`B_(i,1),...,B_(i,r-2)` independent fair signs and set

```text
B_(i,r-1)=A E_{ {i}} product_(l=1)^(r-2)B_(i,l).      (7.3)
```

Then

```text
(A,B_(i,1),...,B_(i,r-1))                            (7.4)
```

has the noisy-parity law

```text
2^(-r)(1+b_1 product_(l=0)^(r-1)x_l),                (7.5)
```

so every proper role marginal is exactly product fair, while the full
product has mean `b_1`.  Thus (7.1) can be equipped with the exact
first-level proper-face barycenter demanded at a least failed order.

This hierarchy is fully vertex-exchangeable when `b_j` depends only on the
level, satisfies Boolean inversion and all formal path-name equalities, and
has fresh face noises `E_B`.  It is not claimed to be generated by Laurent
filters of one fair mixing path.  Its finite diagram already contains
independent entropy at every face and lacks the physical one-stream code.
It proves that exchangeability, directing compatibility, positivity, and
proper-face laws do not yield **quenched** proper-face descent without the
one-source graph tag.

## 8. Flat ideal at all depths

Let

```text
d=1+u+u^2,             H=ker Phi_d,
nu_alpha=(1-alpha)m_Haar+alpha eta_H,       0<alpha<1. (8.1)
```

As in R-594,

```text
nu_hat(q)=alpha  for nonzero q in (d),
nu_hat(q)=0      for q notin (d),                     (8.2)
```

and the coordinate process is fair.  Retain widely separated indices
`m_i` and take

```text
P_i=d^(2^m_i)=1+u^(2^m_i)+u^(2^(m_i+1)).              (8.3)
```

The filters have weight three and internally separated supports.  Every
nonempty

```text
Q_A=d^(sum_(i in A)2^m_i)                             (8.4)
```

lies in `(d)`, so every decorated face has bias `alpha`.  By spacing the
`m_i`, the trinomial digit blocks are disjoint and `wt(Q_A)=3^|A|`.

On the Haar component, the `d`-adic valuations

```text
0,        sum_(i in A)2^m_i       (A nonempty)        (8.5)
```

are distinct and separate in every retained tail.  A bounded-window linear
combination has coefficients `a_A` whose spans are bounded.  Every nonzero
coefficient obeys

```text
v_d(a_A)<=deg(a_A)/deg(d).                            (8.5a)
```

After the valuation gaps in (8.5) exceed twice this bound, the nonzero
terms `a_AQ_A` have distinct total `d`-adic valuations and therefore a
unique least valuation.  Their sum cannot vanish.  This proves only the
needed **local-limit** statement: each fixed rooted time window becomes a
family of independent fair Haar cells.  It does not claim uniform
independence when the time window grows with the valuations.  On the `H`
component,

```text
Z_empty=X in H,             Z_A=all-plus for A nonempty. (8.6)
```

The Boolean innovations are therefore:

```text
Haar phase:    all I_A independent Haar;
H phase:       I_A=Z_empty for every A.               (8.7)
```

The second line also follows algebraically: `P_i=0 mod d`, so
`R_A=product_i(1+P_i)=1 mod d` and `Phi_(R_A)X=X` on `H`.

The component label is a nonconstant time-invariant phase.  The rooted
physical diagram has entropy rate `(1-alpha)log 2`, while its `k`-vertex
limit has

```text
(1-alpha)2^k log 2.                                  (8.8)
```

No fixed operation relates independent Haar faces on the first component.
All-depth identities therefore do not force operational closure even in a
fair, globally positive, persistently biased, fixed-weight model.  What
fails is precisely ergodicity/mixing: the invariant component label is
visible, and `(d)` contains fixed escaping binomials.

## 9. Finite Gibbs coskeleta

Fix finitely many filters `P_1,...,P_k` with a common nonunit divisor `d`
and include the whole nonempty decorated catalogue

```text
Q_A=product_(i in A)P_i,            empty!=A subset [k]. (9.1)
```

Put a positive finite-range interaction on every translate of every
`Q_A`:

```text
dmu/dm_Haar proportional
 exp(lambda sum_(empty!=A subset [k])sum_t chi_(u^tQ_A)). (9.2)
```

Finite-volume expansion uses only

```text
exp(lambda chi)=cosh(lambda)(1+tanh(lambda)chi).       (9.3)
```

Every coefficient is nonnegative.  Every polynomial produced by the
expansion remains in `(d)`, so no monomial character appears and coordinate
fairness is exact.  Positive weights on the full de Bruijn support make the
finite-range transfer matrix primitive, hence give a mixing one-dimensional
Gibbs/Markov law.  There is also an exact
pressure ledger.  Let `M=2^k-1` be the number of decorated interactions.
Haar measure on the common kernel `ker Phi_d` makes every interaction equal
to `+1`, so the variational pressure is at least `lambda M`.  For an
equilibrium law `mu_lambda`, entropy is at most `log 2`, whence

```text
lambda M
 <=h(mu_lambda)+lambda sum_A E_(mu_lambda)chi_(Q_A)
 <=log 2+lambda sum_A E_(mu_lambda)chi_(Q_A).          (9.4)
```

Consequently

```text
sum_A (1-E_(mu_lambda)chi_(Q_A))<=(log 2)/lambda.     (9.5)
```

Every expectation is already nonnegative by (9.3), and (9.5) makes all of
them simultaneously tend to one as `lambda->infinity`.

Thus every finite all-depth diagram has a fair mixing globally positive
realization, including literal physical path identities and one-stream
entropy.  The potential, interaction radius, transfer state space, and law
change with `k`.  A weak limit may keep the decorated biases and lose
mixing, exactly as the flat ideal does.  Finite-prefix realizability gives
no one fixed infinite source.

## 10. Final obstruction and redirect

All-subset decoration adds two exact pieces of information beyond R-594:

1. a projectively compatible hierarchy of exchangeable rooted-cone
   directing kernels `(Theta_s)` with the equivariant time action (4.6);
2. the fixed Boolean Möbius innovation transform (0.5), whose physical
   filters are `R_A=product_i(1+P_i)`.

Neither piece supplies the missing closure.  The all-depth Bernoulli model
has maximum fresh face entropy and no phase; the fair abstract hierarchy
has exact first-level proper-product faces and no phase; the flat model has
a hard phase but is nonmixing; and finite Gibbs laws change source.

A successful continuation must establish one genuinely new
one-transformation assertion, for example:

```text
some moving R_A stabilizes to a nonzero bounded-radius Laurent map;
some I_A has zero entropy over its proper faces uniformly before the limit;
a nonconstant invariant of the full Theta_s tower pulls back in probability
  to the original source;
or the proper-face root law holds quenched over every Theta_s.   (10.1)
```

The first statement would give a fixed operational identity, the next two
could give a fixed phase/entropy contradiction, and the last could permit
an order reduction.  None follows from Ramsey extraction, projectivity,
exchangeable cones, global positivity, or Boolean inversion.  No fixed
bounded-radius identity and no order descent are proved.

## 11. Verification artifact

`verify_r596_exchangeable_laurent_coskeleton.py` checks exact finite
versions of:

1. every Boolean path/composition identity and the involutive Möbius/zeta
   transform through four vertices;
2. `wt(Q_A)=r^|A|`, `wt(R_A)=(r-1)^|A|`, and the partition of each source
   coefficient by its exact nonzero-choice set;
3. the complete finite-cell Walsh exponent formula (6.11) on small
   all-depth diagrams;
4. full vertex exchangeability of the direct Bernoulli innovation model;
5. the rooted entropy formula (6.14) and strictly positive fresh-face
   conditional entropy;
6. the abstract fair/proper-face noisy-parity ledger;
7. the all-depth flat-ideal plateau, root action on the kernel phase, and
   Haar local rank;
8. a finite cyclic Gibbs coskeleton with stationarity, fairness, every
   Fourier coefficient nonnegative, and positive bias for every decorated
   face.

Run:

```text
python3 verify_r596_exchangeable_laurent_coskeleton.py
```

It prints

```text
R-596 exchangeable Laurent coskeleton ledgers: PASS
```

No web search was used.
