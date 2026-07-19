# R-749: The origin firewall, recursive secret sharing, and the limits of information dilution

## 0. Verdict

R-748 leaves one sharply typed question.  Can the orbit of the flat response
decode a positive fraction of the persistent word labels in an actual
same-`T` hierarchy, or must one-`T` origin dilute that information?

Two exact conclusions go in opposite directions.

First, the full-proper torus-hyperplane family of R-748 cannot itself be a
compatible recursive hierarchy.  If every proper set of depth-`d+1` leaves
is product, then every depth-`d` block is product.  The registered hierarchy
requires that block to have the previous nonproduct law.  Thus

```text
full-proper H_N stress -> recursive nonproduct hierarchy;       CLOSED NO.
```

Second, this does not produce orbit-label dilution.  The coherent affine
stress already has the previous-depth block laws, exact pairwise word
independence and maximal label leakage.  Its missing tag is precisely
off-diagonal graph origin.  Realizing its base triple as a pairwise-separated
graph limit of one twofold-mixing transformation would be a failure of
threefold mixing, hence a negative solution of the Rokhlin problem.  There is
no intermediate claim which embeds that law as a genuine graph cluster while
remaining merely an implication stress.

Arbitrary signed separation supplies no additional static obstruction.  It
forces the two-coordinate marginals of a graph limit to be product, and the
affine stress has exactly those marginals.  Ruling out its higher-order secret
would already require the missing higher-order mixing statement.

There is one genuine information-theoretic theorem.  For a fixed finite
alphabet, a full-proper vector has effective conditional diagonal
`O(log N/N)` at its one-time flat sum, and the same bound holds for every
fixed orbit window.  Thus it cannot retain a diagonal `D>=c>0`; in
particular it cannot exactly decode shares whose marginal variance stays
bounded below.  The R-748 hyperplane stress evades the theorem by using one
bounded but genuinely Borel continuum-valued decoder.  In an actual
hierarchy the complete orbit is an unbounded window;
passing from fixed windows to the whole orbit requires a uniform tail estimate
which qualitative mixing does not provide.

The recursive entropy ledger also does not force dilution.  R-372 gives an
extensive total-correlation budget of order `r^d`, large enough to support
constant average label prediction.  The coherent affine stress attains the
maximal diagonal while satisfying the corresponding linear recursion.  Thus
recursion alone gives no quantitative improvement over the universal cyclic
lower scale `||q||_2^2/N_d`.

There is nevertheless a proved positive **grouped** result.  A fixed finite
quantization of a completed orbit window retains
`||q||_2^2-epsilon^2` total energy and spends only `O(1/N_d)` on the word
diagonal.  Its exact atom formula is an unweighted marked coefficient at the
completed grouped level.  Freezing the same label through the canonical
registered prefix face destroys the response at the exact rate `r^(1-d)`.
The first missing chronology operation is already the depth-two swap
`b_1<->a_2` for
the moving nonlinear label.  The minimal remaining assertion is an averaged
finite-window swap (AFS)
inequality transporting only this finite grouped catalogue to the
interleaved row.

The surviving frontier is

```text
full-proper single-depth stress -> compatible hierarchy;       CLOSED NO
fixed finite-alphabet full-proper fixed-window D>=c>0;          CLOSED NO
decoding -> fixed proper-coalition correlation;                 FALSE
grouped fixed finite-label marked coefficient;                  PROVED
canonical frozen-prefix-face label retaining fixed response;   CLOSED NO
grouped finite label -> interleaved AFS coefficient;             G_AFS OPEN
                                      (sufficient scalar route to G_graph+chron)
one-T signed origin -> orbit-label dilution;                    G_label OPEN
orbit coefficient -> interleaved graph row;                    G_graph+chron OPEN
physical edge -> normalized pair-flat/CI entrance;             G_split OPEN.
```

No graph counterexample, no mixing-of-all-orders theorem and no unrestricted
information proof is claimed.

---

## 1. Exact recursive incompatibility of the full-proper stress

Let the depth-`d` word set be

```text
W_d=[r]^d,                    N_d=r^d,
```

and let `eta_d` be a completed hierarchy law on its leaf coordinates.  The
persistent cell ledger includes the following elementary marginal
compatibility: for every newest digit `a in [r]`, the block

```text
B_a={a} times W_d subset W_(d+1)                    (1.1)
```

has marginal law `eta_d`, after the canonical word identification.  The same
statement holds if the newest digit is written on the other side of the word.

### Proposition 1.1 (full-proper leaves cannot recurse)

Assume `eta_d` is nonproduct.  There is no law `xi_(d+1)` on `W_(d+1)` such
that

1. every proper leaf-coordinate marginal of `xi_(d+1)` is product; and
2. the marginal on one block `B_a` is `eta_d`.

#### Proof

The block `B_a` has `N_d<N_(d+1)` coordinates and is therefore a proper set
of leaves.  Condition 1 makes its marginal the product law.  Condition 2
makes the same marginal the nonproduct law `eta_d`, a contradiction.  QED.

For the R-748 torus law this can be seen directly.  If

```text
H_N={x in T^N:a^(N) dot x=0 mod 1}
```

with primitive nonzero coefficients, every proper coordinate projection of
Haar measure on `H_N` is product Haar.  Hence every proposed previous-depth
block is product.  The family may be used at any one depth as a sharp static
stress, but its `N`-law cannot be the recursive marginal of its
`rN`-law after the first nonproduct stage.

This is the exact obstruction supplied by recursive compatibility.  It does
not control a law, such as the affine stress below, which has only the
properness required at the fixed least-failed arity and has deliberately
nonproduct large blocks.

---

## 2. The affine graph-origin firewall

### 2.1 The exact base secret-sharing law

Let `(A_n,B_n)` be iid Haar symbols on `T^2`, with the shift in the time
coordinate, and at one time put

```text
Z_0=A,              Z_1=A+B,              Z_3=A+3B. (2.1)
```

Every pair is product Haar: the corresponding two-by-two integer matrix has
nonzero determinant and therefore defines a surjective torus homomorphism.
The triple is nonproduct because

```text
2Z_0-3Z_1+Z_3=0 mod 1.                              (2.2)
```

Thus (2.1) is a stationary proper-product joining of three identical circle
Bernoulli shifts.  It is the two-symbol affine secret-sharing scheme: two
latent Haar symbols generate arbitrarily many pairwise independent tracks.

With the fixed bounded Borel decoder `q` from R-748 and the nested sets

```text
D={0,1,3},
S_d={sum_(j<d) delta_j 10^j:delta_j in D},           (2.3)
```

the flat payload sum recovers `(A_n,B_n)` almost surely.  Moreover

```text
S_(d+1)=disjoint union_(c in D)(c10^d+S_d),          (2.4)
```

and the block indexed by `c` has the previous-depth law after the Haar shear

```text
(A,B) -> (A+c10^dB,B).                              (2.5)
```

Consequently this one fixed model has exact block recursion, pairwise word
orthogonality and equivariance, while

```text
D_d=N_d^(-1)sum_(s in S_d)
    ||E(q(Z_s)|orbit(flat))||_2^2=||q||_2^2.         (2.6)
```

Proposition 1.1 does not apply because large proper leaf sets in this model
need not be product.

### 2.2 Why a genuine embedding would already be the counterexample

Suppose an invertible twofold-mixing transformation `T` and pairwise
separated integer rows satisfied

```text
(T^(p_0(m)),T^(p_1(m)),T^(p_2(m)))_*mu
    -> lambda_aff,                                  (2.7)

min_(i!=j)|p_i(m)-p_j(m)| -> infinity,
```

where `lambda_aff` is a nonproduct copy of (2.1).  Every two-coordinate
marginal of the limit is product by twofold mixing, but (2.2) detects that
the full limit is not product.  Therefore (2.7) is exactly a failure of
threefold mixing.  Producing it for one mixing `T` would be a counterexample
to mixing of all orders.

For the explicit Bernoulli marginal shift used in (2.1), (2.7) is impossible
because that shift mixes of all orders.  For an arbitrary hypothetical
least-failure transformation, twofold mixing does not rule out (2.7); doing
so is the original missing theorem.  Signed gaps cause no extra contradiction:
the determinant calculation already gives product pair marginals for both
orientations of every gap.

Thus the affine model is a lawful implication stress and a model of the
registered pairwise consequences.  It is not an actual graph hierarchy.
Declaring the missing graph tag would not be a harmless representation
lemma; it would decide the problem negatively.

### 2.3 Fixed higher threshold

The absence of a fixed-coalition obstruction is not special to triples.  For
`r>=3`, take Haar coefficients `A_0,...,A_(r-2)` and set

```text
Z_t=sum_(j=0)^(r-2) A_j t^j mod 1.                  (2.8)
```

For any `r-1` distinct integer labels, the evaluation matrix is a
Vandermonde matrix with nonzero determinant.  Its torus map is surjective,
so those `r-1` tracks are product Haar.  Any `r` evaluations lie on an
`(r-1)`-dimensional subtorus and have a nontrivial integer character
relation.  This is an exact `(r,r-1)` threshold secret-sharing law.

It shows that all coalitions below the least failed order may be completely
independent while the full coalition carries a secret.  Realizing this law
as a separated graph limit would again be the corresponding failure of
`r`-fold mixing; no such realization is asserted.

---

## 3. A finite-alphabet information theorem

For a fixed nondegenerate share marginal, the Borel continuum in the R-748
stress is essential to its exact one-time scalar decoder.  There is a useful
exact theorem at a fixed finite alphabet.

Use natural logarithms.  For a finite random vector `X=(X_1,...,X_N)` write

```text
TC(X)=sum_i H(X_i)-H(X)                              (3.1)
```

for its total correlation.

### Proposition 3.1 (finite-alphabet flat-sum dilution)

Let `X_1,...,X_N` be identically distributed centered real random variables,
each taking values in one fixed set of cardinality `ell` contained in
`[-B,B]`.  Assume every proper subfamily is independent.  Put

```text
S=sum_i X_i,
D_stat=N^(-1)sum_i ||E(X_i|S)||_2^2.                (3.2)
```

Then

```text
D_stat <=(2B^2/N)
 [H(X_1)+log binom(N+ell-1,ell-1)]                  (3.3)

       =O_(B,ell)(log N/N).
```

#### Proof

For every value `s`, let `P_(i,s)` be the conditional law of `X_i` given
`S=s` and let `P_i` be its marginal law.  The expectation difference is at
most `2B` times total variation.  Pinsker's inequality gives

```text
|E(X_i|S=s)|^2
 <=2B^2 D_KL(P_(i,s)||P_i).                         (3.4)
```

Averaging and summing,

```text
sum_i ||E(X_i|S)||_2^2
 <=2B^2 sum_i I(X_i;S).                             (3.5)
```

Conditional entropy subadditivity gives the general bound

```text
sum_i I(X_i;S)<=TC(X)+I(X;S).                       (3.6)
```

Every `N-1` coordinates are independent, hence

```text
H(X)>=(N-1)H(X_1),          TC(X)<=H(X_1).          (3.7)
```

Finally `S` is determined by the count vector of its `ell` possible input
values, so

```text
I(X;S)=H(S)<=log binom(N+ell-1,ell-1).              (3.8)
```

Equations (3.5)--(3.8) prove (3.3).  QED.

The same proof permits nonidentical marginal entropies by replacing
`H(X_1)` with the largest one.  For iid copies of the whole proper-product
symbol vector over time, all other flat-sum times are independent of the
time-zero vector.  Hence conditioning on the complete flat orbit is the same
as conditioning on `S` at time zero, and (3.3) is an orbit-factor bound.

This theorem cannot be applied to the R-748 decoder: its fixed `q` is bounded
but has a `Q`-linearly independent continuum range.  Finite quantization
does not repair the argument, because sigma-algebras generated by exact
sums need not converge in the direction required for conditional
expectations.

### 3.1 Fixed orbit windows

There is a slightly more robust finite-window form.  Let

```text
G_L=sigma(S_n:|n|<=L),
D_L=N^(-1)sum_i ||E(X_i(0)|G_L)||_2^2.              (3.9)
```

Assume only that the time-zero `N`-vector has every proper marginal product
and that every `S_n` is a sum of `N` variables from the same `ell`-point
alphabet.  Then the proof above, with `G_L` in place of `S`, gives

```text
D_L <=(2B^2/N)
 [H(X_1)+(2L+1)log binom(N+ell-1,ell-1)].           (3.10)
```

Thus every fixed window, and even every window of size `o(N/log N)`, has a
vanishing diagonal.  For each fixed depth, martingale convergence gives

```text
E(.|G_L) -> E(.|G_orb)             as L->infinity.  (3.11)
```

Using (3.10) for the complete orbit would require the uniform tail estimate

```text
lim_(L->infinity) sup_d N_d^(-1)sum_w
 ||[E(.|G_(d,orb))-E(.|G_(d,L))]X_w||_2^2=0.        (3.12)
```

No registered qualitative mixing statement gives (3.12).  It is another
moving-window interchange: the decoding window may grow with depth.

---

## 4. Why recursive entropy does not force dilution

One might hope that the physical hierarchy has too much information to be
encoded by one flat orbit.  The registered entropy inequalities point in the
opposite direction for the conditional-diagonal question.

Let `alpha` be a finite base partition, put

```text
h=H_mu(alpha),
i=D(lambda_alpha||mu_alpha^r)>0,
s=r-1,
N_d=r^d,
```

and let `h_d` be the entropy of the depth-`d` leaf partition.  R-372 gives

```text
s^d h <=h_d<=r^d(h-i)+s^d i.                       (4.1)
```

The total correlation of the `N_d` leaf names is

```text
TC_d=N_dh-h_d.                                      (4.2)
```

Consequently

```text
(r^d-s^d)i <=TC_d<=(r^d-s^d)h.                     (4.3)
```

For every fixed `i>0`, this is an extensive `Theta(N_d)` correlation budget.
Inserting (4.3) into the general information inequality (3.6) permits
`sum_w I(X_w;G)` to be of order `N_d`; it gives no `o(N_d)` label bound and
hence no effective-diagonal dilution.

The conclusion is quantitative.  Recursion rules out the maximally
full-proper `H_N` family, but it simultaneously creates enough higher-order
dependence to support redundant prediction of many pairwise-orthogonal
words.  The coherent affine construction realizes the extreme Hilbert
possibility `D_d=||q||_2^2` with exact block recursion.  At the other endpoint
the linear cyclic projection always gives

```text
D_d>=||q||_2^2/N_d.                                 (4.4)
```

In particular no upper bound `o(1)` follows from block recursion and the
registered entropy ledger alone.  That ledger also computes no lower bound
separated from (4.4); no stronger categorical lower-bound claim is made here.

---

## 5. Secret sharing defeats fixed proper-correlation tests

For the full-proper hyperplane stress, on a conull set there are measurable
functions `psi_i` such that

```text
X_i=psi_i(S),               i=1,...,N.              (5.1)
```

Nevertheless, for every proper `I subsetneq [N]` and every bounded centered
one-coordinate tests `f_i`,

```text
E product_(i in I) f_i(X_i)=0.                      (5.2)
```

Thus complete label recovery does not imply a nonzero pair correlation, a
fixed proper-coalition correlation, or any finite-order moment witness below
the secret-sharing threshold.  In particular there can be no universal
inequality bounding `D_d` by a supremum of proper-coalition correlations and
vanishing when those correlations vanish.

The entropy mechanism is also transparent.  With `N-1`-wise independent
finite-alphabet shares, exact recovery requires the scalar secret to carry at
least `(N-1)H(X_1)` bits.  For a fixed nondegenerate marginal law, so that
`H(X_1)>=h_0>0`, this contradicts the `O(log N)` range of a fixed
finite-alphabet sum.  A continuum Borel scalar has no such cardinality bound.
With only pairwise or fixed `(r-1)`-wise independence, the entire vector may
be generated by two or `r-1` latent symbols, so even the entropy lower bound
stays fixed while the number of labels grows.

This is why arbitrary signed twofold separation cannot expose the leak.  It
tests exactly the pair marginals which secret sharing makes product.  A test
large enough to expose the hidden relation is already at the failed order.

---

## 6. The proved grouped finite-label coefficient and the canonical prefix-face firewall

The information no-go does not erase a genuine positive result at one
already-completed depth.  A fixed finite label can retain the flat response
and dilute the word diagonal in the **grouped marked** coefficient.

### 6.1 Fixed quantized orbit-window labels

Fix a finite orbit window `[-ell,ell]` and an error `epsilon>0`.  The
registered uniform fourth-moment bound for the completed flat permits a
fixed clipping and grid quantization of

```text
(U_d^n v_d)_(|n|<=ell)                              (6.1)
```

whose number `m=m(ell,epsilon)` of labels is independent of `d`.  Let `L_d`
be the resulting label and

```text
P_d=E(.|sigma(L_d)).                                (6.2)
```

This paragraph uses the already amplified R-438 hierarchy with current
arity `r>=5`; that is exactly the scope in which the registered fourth-moment
bound is available.  No fourth-moment input for an unamplified `r=3` or
`r=4` row is being asserted here.

The grid may be chosen so that the time-zero coordinate has an
`L2`-approximant within `epsilon`.  Since conditional expectation is the best
`L2` approximant,

```text
||(I-P_d)v_d||_2<=epsilon.                          (6.3)
```

Put

```text
T_d=<v_d,P_dv_d>=||P_dv_d||_2^2,
D_d^lab=N_d^(-1)sum_w||P_dX_w||_2^2.                (6.4)
```

Orthogonality and Pythagoras give

```text
T_d=||q||_2^2-||(I-P_d)v_d||_2^2
   >=||q||_2^2-epsilon^2.                           (6.5)
```

The normalized vectors `X_w/||q||_2` are orthonormal and `P_d` has rank at
most `m`.  The projection trace bound therefore gives

```text
D_d^lab<=m||q||_2^2/N_d.                            (6.6)
```

Thus the grouped deleted coefficient

```text
E_d^grp:=T_d-D_d^lab
 >=||q||_2^2-epsilon^2-m||q||_2^2/N_d              (6.7)
```

is positive for fixed small `epsilon` and all large depths.

There is an exact atom formula.  Write the nonnull label atoms as
`A_gamma`, their probabilities as `p_gamma`, and put

```text
a_(gamma,w)=E(X_w|A_gamma),
b_gamma=N_d^(-1/2)sum_w a_(gamma,w).                (6.8)
```

Then

```text
T_d=sum_gamma p_gamma |b_gamma|^2,

D_d^lab=N_d^(-1)sum_(gamma,w)
        p_gamma |a_(gamma,w)|^2,                    (6.9)

E_d^grp=N_d^(-1)sum_gamma p_gamma
        sum_(u!=w)a_(gamma,u) conjugate(a_(gamma,w)).
```

Finite cardinality alone does not make this a uniformly bounded moving
payload: a nonnull atom may have `p_gamma ->0`.  The same fourth-moment input
removes that defect without changing the lower frame.  If
`||v_d||_4<=C_4`, then on an atom of mass `p_gamma`, Holder gives

```text
p_gamma|b_gamma|^2
 =p_gamma^(-1)|int_(A_gamma)v_d|^2
 <=C_4^2 p_gamma^(1/2).                             (6.9a)
```

There are at most `m` atoms.  After fixing `delta>0`, deleting all atoms with
`p_gamma<delta` lowers `E_d^grp` by at most
`m C_4^2 sqrt(delta)`: indeed the deleted diagonal is nonnegative, so the
deleted part of `E_d^grp=T_d-D_d^lab` is at most its total-response part.
Choose `delta` only after `epsilon`, and retain the resulting positive lower
frame as a truncated marked coefficient.  This truncation is not asserted to
be a new conditional expectation or probability law.  Every retained
normalized atom indicator then has
`L_infinity<=delta^(-1/2)` and every factor weight has
`p_gamma^(-1)<=delta^(-1)`, uniformly in `d`.

Precisely, with `Gamma_(d,delta)={gamma:p_gamma>=delta}`, define

```text
E_(d,delta)^grp(L_d)
 :=N_d^(-1)sum_(gamma in Gamma_(d,delta))p_gamma
       sum_(u!=w)a_(gamma,u)conjugate(a_(gamma,w)).   (6.9b)
```

The retained marked-scalar lower frame is

```text
E_(d,delta)^grp(L_d)
 >=||q||_2^2-epsilon^2-m||q||_2^2/N_d
   -m C_4^2 sqrt(delta).                            (6.9c)
```

For clarity, the probability-law statement which follows uses the **full,
untruncated** label partition.  The sum runs over every nonnull atom, including
the rare atoms deleted from the marked scalar lower frame.  If the anchor
disintegration is
`lambda_d(dx,dy)=nu_d(dx)kappa_x(dy)` and

```text
bar(kappa)_gamma=p_gamma^(-1)
 int_(A_gamma) kappa_x dnu_d(x),                    (6.10)
```

then the grouped label-relative probability law

```text
rho_(d,L)=sum_gamma p_gamma
 bar(kappa)_gamma tensor bar(kappa)_gamma           (6.11)
```

has arm operator `K_d^*P_dK_d` and the coefficient (6.7).  Its proper faces
follow from the usual privacy calculation.

The rare-atom deletion above is only a retained sub-sum of (6.9), hence a
bounded marked scalar coefficient evaluated on the same underlying
probability graph row.  It is not itself a joining, it is not the probability
law (6.11), and no subprobability-law or proper-face claim is made for that
truncation.

This result has a strict provenance firewall.  Formula (6.9) is a finite sum
of ordinary coefficients on the original completed source, with the atom
indicators retained as **marked tests**.  After replacing the atoms by
continuity-set approximants, the finite list is realized by the ordinary
unweighted grouped graph rows which define the completed law.  Formula
(6.11) is the corresponding **full-label**, pre-deletion grouped
post-completion probability law.
Neither statement makes the deleted remote-only law an unweighted
interleaved proper-product graph cluster.  The labels are inside the tests;
they have not been compiled into the required physical row.

### 6.2 Exact no-go for canonical frozen-prefix-face labels

One might try to make the label physical by freezing it before later row
indices are chosen.  The recursive proper-product law kills this repair
exactly.

Write `r=s+1` and

```text
v_d=r^(-d/2)sum_(w in [r]^d)J_wq.                   (6.12)
```

Use the registered word orientation `w=(w_1,...,w_d)`, newest outer digit to
oldest inner digit.  For an innermost label `j`, put

```text
S_(d,j)=sigma{x_(u,j):u in [r]^(d-1)},
Y_(d,j)=r^(-(d-1)/2)sum_u J_(u,j)q.                 (6.13)
```

The exact oldest/innermost slab ledger says that each `S_(d,j)` has law
`eta_(d-1)` and every proper family of these `r` slabs has product law.  In
particular `S_(d,0)` and `S_(d,j)` are independent for `j!=0`.  Since every
`Y_(d,j)` is centered,

```text
E(v_d|S_(d,0))=r^(-1/2)Y_(d,0).                    (6.14)
```

This uses the innermost product slabs; it does **not** assert the false
independence of arbitrary complete newest faces.

For `k<d`, define

```text
A_(k,d)=sigma{x_(u,0^(d-k)):u in [r]^k}.            (6.15)
```

It is the canonical pullback of `eta_k`: the oldest inner suffix is frozen
at zero, while its coordinate map depends only on the first `k` outer digits
and is independent of all remaining suffix indices.  Let
`iota_(k,d)` denote that pullback.  Iterating (6.14) with the tower property
gives

```text
E(v_d|A_(k,d))
 =r^(-(d-k)/2)iota_(k,d)v_k,                        (6.16)

||E(v_d|A_(k,d))||_2^2
 =r^(-(d-k))||q||_2^2.                              (6.17)
```

The registered finite persistent-cell identity, before passage to the
completed law, identifies `(u,0^(d-k))` with the depth-`k` cell after zero is
substituted in the last `d-k` digit slots.  Its defining graph word therefore
depends only on the first `k` outer digits and not on the suffix row indices.
Thus `A_(k,d)` is the canonical frozen-prefix face in that exact ledger, not
a post-limit relabeling.  We do **not** identify it with every sigma-field
that might be physically visible before a swap; the conclusion below applies
to labels which measurably factor through this registered face.

Consequently, for every finite label factoring through the canonical frozen
prefix face, with

```text
sigma(L_d) subset A_(k,d),
```

contractivity and the tower property imply

```text
T_d(L):=||E(v_d|sigma(L_d))||_2^2
 <=r^(-(d-k))||q||_2^2.                             (6.18)
```

At the first grouped-to-interleaved exchange the first replica digit `b_1`
must pass the still-future digits `a_2,...,a_d`.  A label frozen before that
exchange **and factoring through the registered prefix face** has `k=1`, and
hence

```text
T_d(L)<=r^(1-d)||q||_2^2 ->0.                       (6.19)
```

Any sequential construction which genuinely factors through the same
first-prefix Markov bottleneck obeys the same bound by data processing.
Thus the canonical prefix-adapted repair cannot retain a response separated
from zero.  The positive labels of Section 6.1 must depend on the completed,
moving nonlinear flat.

This is not a theorem about every sigma-field which may be physically visible
before an adjacent swap.  Unless such an adapted channel is proved to factor
through `A_(k,d)` (or the same Markov bottleneck), its response retention
remains open.

At literal depth two the single swap bound is `T_2(L)<=||q||_2^2/r`.
Iterating the required swaps through all later depths is exactly the
exponential loss in (6.19).

### 6.3 The first missing swap and the minimal AFS gate

At depth two the grouped history order is

```text
(a_1,a_2);(b_1,b_2),                                (6.20)
```

whereas the physical hierarchy is levelwise interleaved,

```text
(a_1,b_1);(a_2,b_2).                                (6.21)
```

The first missing exchange is exactly `b_1 <-> a_2`.  At general depth
`b_1` must cross the whole moving suffix `a_2,...,a_d`.  The quantized
whole-depth label depends on that suffix, so it is not a fixed determining
test during the exchange.  Complete uniform scalar-grid covariance does not
commute this nonlinear marked label.

The smallest sufficient new assertion is an **averaged finite-window swap**
(AFS) inequality.  For each fixed `d`, first choose the continuity-set
cylinder representatives of the retained atom tests from Section 6.1 and
freeze their numerical weights `p_gamma`.  Define `E_(d,delta)^int(L_d)` to
be the same retained finite polarized sum as (6.9b), but evaluated in the genuine
nested order `(a_1,b_1),...,(a_d,b_d)`; denote it more precisely by
the displayed symbol.  Thus it is a concrete finite-stage marked scalar sum,
not an abstract function evaluated on two unrelated limit laws.  A polarized
interleaved graph coefficient need not be manifestly real, so only its real
part is ordered below.  No uniform-in-`d` convergence for this moving
catalogue is being assumed.

It is enough to prove, along infinitely many depths,

```text
Re E_(d,delta)^int(L_d)
 >=E_(d,delta)^grp(L_d)-o(1).                       (6.22)
```

Every summand defining `E_(d,delta)^int` must be evaluated on one common
unweighted proper-face graph row on the original invariant source.  Their
marked scalar sum is not itself a probability joining or a graph row.  By
(6.9c), AFS gives a positive physical scalar coefficient after first choosing
small fixed `epsilon,delta` and then large `d`.  It is strictly weaker than
realizing the entire factor-relative law or its Markov operator as a graph
joining: it asks only for the total flat coefficient, the averaged word
diagonal and the uniformly bounded retained marked-scalar payload catalogue.
It is stronger than the canonical
prefix-face adaptation, which is ruled out by (6.19).  It closes only a
sufficient scalar route inside
`G_graph+chron`; it does not close the separate edge-normalization gate
`G_split`.

### 6.4 Mandatory moving-label chronology stress

Finite rank, self-generation and positivity of the off-word grouped
coefficient do not by themselves prove AFS.  Here is an exact hostile model.
Let `T` be the two-sided fair Bernoulli shift, let `N` be odd, and choose
pairwise disjoint translated coordinate blocks

```text
X_(w,m),                  1<=w<=N, m in Z.
```

These signs are literal powers of one Bernoulli generator.  Put

```text
S_m=sum_w X_(w,m),
v_m=N^(-1/2)S_m,
L_m=sign(v_m),
P_m=E(.|sigma(L_m)).                                  (6.23)
```

The label is binary and self-generated, and `P_m` has rank two.  Permutation
symmetry gives

```text
P_mX_(w,m)=beta_N L_m,
beta_N=E|S_m|/N=c_N/sqrt(N),
c_N=E|S_m|/sqrt(N) ->sqrt(2/pi).                      (6.24)
```

Indeed, summing the common value of `E(X_(w,m)L_m)` over `w` gives
`E(S_m sign(S_m))=E|S_m|`.  Hence

```text
||P_mv_m||_2^2=c_N^2,
N^(-1)sum_w||P_mX_(w,m)||_2^2=c_N^2/N,
E_N^grp=c_N^2(1-1/N).                                (6.25)
```

The last term is exactly

```text
N^(-1)sum_(u!=w)<P_mX_(u,m),P_mX_(w,m)>,             (6.26)
```

so its positivity is genuinely off-word.  Now decouple only the moving label
index from the payload index:

```text
e_N(m,n)=||P_mv_n||_2^2
 -N^(-1)sum_w||P_mX_(w,n)||_2^2.                     (6.27)
```

For `m=n`, this is `E_N^grp`; for `m!=n`, independence and centering give
`P_mX_(w,n)=0`, hence `e_N(m,n)=0`.  Therefore

```text
J^(-1)sum_(m<=J)e_N(m,m)=E_N^grp,
J^(-2)sum_(m,n<=J)e_N(m,n)=E_N^grp/J ->0.            (6.28)
```

This is the mandatory local adversary for `b_1 <-> a_2`: synchronizing a
moving binary label with its flat retains a constant off-word response,
whereas rectangular exposure kills it.  It is **not** a literal counterexample
to (6.22).  The actual `E_(d,delta)^int` has not been identified with the rectangular
average (6.28), and the Bernoulli shift itself mixes of all orders.  The model
only proves that finite alphabet, rank two, self-generation and (6.7) cannot
license the swap without an additional origin-sensitive estimate.

The exact missing estimate is visible in the atom features.  With the
conditional-mean convention of (6.8), put (restricting `gamma` to
`Gamma_(d,delta)` for the AFS catalogue)

```text
z_w=(sqrt(p_gamma)a_(gamma,w))_gamma,
zbar=N^(-1)sum_w z_w,                                (6.29)
```

and let `A:C^N->C^m` have columns `z_w`, with
`e_N=N^(-1/2)(1,...,1)`.  Then

```text
T=||Ae_N||_2^2=N||zbar||_2^2,
D=N^(-1)||A||_HS^2,
E_grp=(N-1)||zbar||_2^2
      -N^(-1)sum_w||z_w-zbar||_2^2.                 (6.30)
```

Thus finite feature dimension does not itself give feature cohesion.  A
finite-stage polarization packages the grouped catalogue by `A^grp` on both
arms and an interleaved catalogue by two possibly different matrices
`A^(int,L),A^(int,R)`.  In this notation

```text
T_int=<A^(int,L)e_N,A^(int,R)e_N>,
D_int=N^(-1)<A^(int,L),A^(int,R)>_HS,
E_int=T_int-D_int.
```

A sufficient response-weighted chronology seminorm is

```text
sum_(sharp=L,R)[||(A^(int,sharp)-A^grp)e_N||_2
 +N^(-1/2)||A^(int,sharp)-A^grp||_HS]=o(1).         (6.31)
```

Indeed, polarization bounds the complex change of `T` by the response
differences times bounded response norms, and the complex change of `D` by
the Hilbert--Schmidt differences times bounded normalized
Hilbert--Schmidt norms.  Therefore (6.31) implies
`Re E_int=E_grp+o(1)`.  In the symmetric special case
`A^(int,L)=A^(int,R)=A^int`, it reduces to

```text
||(A^int-A^grp)e_N||_2
 +N^(-1/2)||A^int-A^grp||_HS=o(1).                  (6.31a)
```

Deriving (6.31), or a typed equivalent, from the actual one-`T` histories is
exactly the open AFS task; rank bounds alone give neither term.

---

## 7. The surviving origin input

The preceding audit leaves two logically separate requirements.

1. **Orbit-label secrecy.**  For

   ```text
   R_d=E(.|sigma(U_d^nv_d:n in Z)),
   ```

   prove from the actual ordered one-`T` construction that

   ```text
   N_d^(-1)sum_w||(R_d-P_(d,cyc))J_wq||_2^2=o(1).   (7.1)
   ```

   A sufficient route would combine a finite-window estimate with the
   uniform tail (3.12).  Pairwise separation, recursion, entropy and
   Rajchman spectrum do not supply that tail.

2. **Graph realization.**  Even (7.1) leaves the R-748 provenance gap:
   the factor-relative square `K_d^*R_dK_d` is invariant and proper-face, but
   is not thereby an unweighted interleaved graph cluster.  One must build
   the required total-response/small-diagonal coefficients directly through
   the same-sequence histories.

Equivalently, bypass full orbit-label secrecy: use the proved truncated
marked-scalar lower frame (6.9c) and establish only the AFS transport (6.22)
on the uniformly bounded retained marked-scalar payload catalogue.  The Bernoulli stress
(6.23)--(6.28) shows why catalogue cardinality and rank are insufficient;
one possible exact target is the chronology seminorm (6.31).  Any successful
lemma must use more than a static secret-sharing or entropy inequality; it
must distinguish actual signed graph histories from stationary recursive
models which satisfy all currently extracted lower-order identities.

```text
recursive full-proper shortcut;                    CLOSED NO
fixed finite-alphabet fixed-window D>=c>0 shortcut; CLOSED NO
fixed proper-correlation shortcut;                  CLOSED NO
grouped finite-label lower frame;                   PROVED
canonical frozen-prefix-face response retention;   CLOSED NO
moving-label grouped-to-interleaved AFS;              G_AFS OPEN
                                  (sufficient route to G_graph+chron)
origin-sensitive uniform orbit-label secrecy;       G_label OPEN
same-sequence interleaved graph coefficient;        G_graph+chron OPEN
normalized edge splitting;                          G_split OPEN.
```

R-749 constructs no off-diagonal counterexample and proves no new mixing
order.  The affine, polynomial and hyperplane laws remain implication
stresses only.
