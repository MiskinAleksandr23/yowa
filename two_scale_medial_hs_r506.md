# R-506: a two-scale small-fiber zero, the separated-suffix automaton, and a positive transverse Markov stress

## 0. Scope and verdict

Fix the physical quadratic endpoint at

```text
r=s+1>=5,                 O=[r] times {0,1},
W_d=[r]^d,                N_d=r^d.                    (0.1)
```

R-494 treats an inner all-fiber-two letter followed chronologically by an
outer letter.  The present note proves the corresponding polarized identity
for every inner fiber having fewer than `r` occurrences.  If the lower tail
addresses of the `2r` occurrences are distinct, the exact conclusion is:

```text
if one small inner fiber is outer-monochromatic with color a,
then every other small inner fiber must be monochromatic with color a,
or the completed coefficient is zero.                (0.2)
```

No two row limits are interchanged in (0.2).  The inner row is formed first,
then the R-151 face identity is applied to the next outer row.  All still
outer row parameters remain fixed payloads during this calculation.

For a surjective inner letter, (0.2) gives a finite support automaton.

* An all-two letter `A` can be followed by a nonconstant outer letter only
  if the outer letter splits every edge of the inner matching.
* A non-all-two surjection whose largest fiber is at most `r-1` can be
  followed only by constants.  It is therefore the outermost nonconstant
  letter of a surviving separated-tail history.
* The only heavy surjective profiles are

  ```text
  H_+=(r+1,1,...,1),             H_0=(r,2,1,...,1).  (0.3)
  ```

  After `H_+`, every occurrence outside its heavy fiber has one common
  outer color; after `H_0`, the pair fiber and all singleton fibers have
  one common outer color.  The heavy fiber is the only uncontrolled part.

Let

```text
d_r=sum_(j=0)^r(-1)^j binom(r,j)(2(r-j)-1)!!,
u_r=r! d_r,
v_r=r! 2^r binom(r,2),
w_r=2^r binom(r,2),
L_r=max(u_r+v_r+w_r,r^(r+2)),
gamma_r=sqrt(r+L_r)/r^(r-1).                         (0.4)
```

Here `u_r` is the exact number of outer all-two letters which split a fixed
inner all-two matching, and `v_r` is the exact number of outer `H_0`
letters which split it.  One has

```text
gamma_r<1                         for every r>=5.    (0.5)
```

There is one proper-image state which must also be retained.  If a
proper-image inner letter survives on an injective lower tail, then it has
exactly two fibers of size `r`; both fiber address sets must be physical
axis lines.  The next outer letter is constant on each of the two fibers.
Thus this state has only `r(r-1)` nonconstant self-transitions.  The number
`w_r` in (0.4) is the exact number of such two-fiber letters which split a
fixed inner all-two matching.

Consequently R-499's single-cochannel Hilbert--Schmidt budget gives the
following genuine exponential closure.  Fix `ell`.  Consider injective
histories whose innermost `ell` digits already distinguish all `2r`
occurrences.  The entire signed physical aggregate of **all** such
histories is

```text
O_(r,h,ell)(sqrt(d) gamma_r^d).                       (0.6)
```

Thus positive density of `H` letters, including proper-image letters, is
harmless on every fixed separated suffix.  This is stronger than the
small-exception result of R-499: the number of exceptional letters in
(0.6) is unrestricted.

The qualification in (0.6) is essential.  It does not cover histories
whose first globally injective suffix has length tending with `d`.
Peeling such a coordinate creates exactly the history-dependent collision
masks isolated in R-505.  The finite
same-source transpose law does not turn those masks into independently
resampled Hilbert--Schmidt entries.

Finally, positivity does not remove the remaining boundary.  Section 6
constructs an explicit finite Markov proper-product joining, and a
stationary Bernoulli lift, satisfying the forward and adjoint face
identities in every target orientation while carrying a norm-one
transverse cycle.  It violates exactly the one-`T` graph-origin equation

```text
Lambda=lim_m (Id,S^(p_1(m)),...,S^(p_s(m)))_*mu.     (0.7)
```

The stress is therefore not a counterexample to multiple mixing.  It
shows that the new support automaton genuinely uses the physical
same-source face recursion, and that an argument for late separation must
continue to retain (0.7), not only positivity and static cochannels.

---

## 1. The multi-cell polarized face projection

Let `eta_k` be the ordered depth-`k` law.  For distinct tail cells

```text
u_1,...,u_t in W_k,              1<=t<=r-1,          (1.1)
```

bounded centered base functions `f_1,...,f_t`, and outer labels
`b_1,...,b_t in [r]`, put

```text
Z=product_(x=1)^t J_((b_x,u_x)) f_x in L2(eta_(k+1)). (1.2)
```

The complete cells in (1.2) are distinct.  Let

```text
J_a:L2(eta_k)->L2(eta_(k+1))                         (1.3)
```

be the outer face-`a` embedding.

### Proposition 1.1 (small-fiber face projection)

For (1.1)--(1.2),

```text
J_a^*Z
 =1_(b_1=...=b_t=a) product_(x=1)^t J_(u_x)f_x.     (1.4)
```

The assertion holds for every fixed choice of additional outer Koopman
translates inside the `f_x`.  This is an iterated-limit statement: no
uniformity over a translate which moves with the present row parameter is
asserted or used.

#### Proof

Test `J_a^*Z` against a bounded function `F in L2(eta_k)`.  At the finite
outer graph stage `m`, translate the whole expression by
`-p_a(m)`.  The pairing is

```text
int F(z) product_(x=1)^t
 J_(u_x)(U_T^(p_(b_x)(m)-p_a(m)) f_x)(z)d eta_k(z). (1.5)
```

Condition `F` on the `t` tail cells `(z_(u_x))`.  Since `t<r` and the
cells are distinct, their law is `mu^(tensor t)`.  Approximate the
conditional test in `L2(mu^t)` by finite sums of elementary tensors.
For one elementary tensor, (1.5) factors into `t` ordinary two-point
matrix coefficients

```text
int g_x U_T^(p_(b_x)(m)-p_a(m))f_x dmu.              (1.6)
```

If `b_x!=a`, twofold mixing sends (1.6) to
`(int g_x)(int f_x)=0`.  If every `b_x=a`, (1.5) is exactly the pairing
with the product on the right of (1.4).  The contractive `L2` bound and
tensor density finish the proof.  For each fixed choice, frozen outer
translates merely replace the fixed centered functions `f_x`; the mixing
threshold is allowed to depend on that choice.  Letting such a translate
move with the present row would be an illegal moving-test use of mixing and
is not part of the assertion.  QED.

The bound `t<=r-1` is exact.  At `t=r`, the `r` tail cells can form one
physical axis line and carry the least-order top interaction.  Declaring
(1.4) at `t=r` would silently assume the desired order descent.

---

## 2. The exact two-scale fiber identity

Let

```text
alpha:O->[r]                  (inner letter),
theta:O->[r]                  (next outer letter),   (2.1)
```

and let `psi:O->W_k` be injective.  Write

```text
F_j=alpha^(-1){j}.                                   (2.2)
```

At the inner row limit, role `j` carries the cell polynomial

```text
Z_j=product_(x in F_j)
       J_((theta(x),psi(x))) f_x.                    (2.3)
```

The `f_x` may contain every still outer frozen history.  Empty inner
fibers correspond to proper-image terms and are not used in the
surjective corollaries below.

If `|F_j|<r`, then `Z_j` is centered: its distinct complete cells form a
subcritical product family.  For a heavy fiber put
`Z_j^circ=Z_j-int Z_j`; for a small fiber put `Z_j^circ=Z_j`.  Since the
root small fiber below is centered, proper role marginals give

```text
int product_j Z_j d eta_(k+2)
 =Lambda_(k+1)(Z_0^circ,...,Z_(r-1)^circ).          (2.3a)
```

### Theorem 2.1 (common color on all small fibers)

Assume `alpha` is surjective.  Suppose one fiber `F_j0` has size below
`r` and

```text
theta(x)=a                         for x in F_j0.    (2.4)
```

If the completed adjacent two-scale coefficient

```text
Lambda_(k+1)(Z_0^circ,...,Z_(r-1)^circ)             (2.5)
```

is nonzero, then every other fiber `F_j` of size below `r` satisfies

```text
theta(x)=a                         for x in F_j.     (2.6)
```

#### Proof

Reroot (2.5) at role `j0`.  By (2.4),

```text
Z_j0^circ=Z_j0=J_a z_j0                             (2.7)
```

for the corresponding lower tail polynomial.  The physical R-151 forward
identity on face `a`, in this target orientation, gives

```text
Lambda_(k+1)(Z_0^circ,...,Z_(r-1)^circ)
 =<C_k z_j0,tensor_(j!=j0)J_a^*Z_j^circ>.           (2.8)
```

For every remote fiber of size at most `r-1`, the polynomial is already
centered, and Proposition 1.1 makes its
factor in (2.8) zero unless (2.6) holds.  One zero tensor leg makes (2.8)
zero.  QED.

This is an ordered identity, not a medial exchange.  The inner `alpha`
row has already been taken when R-151 is applied to the outer `theta`
row.  Finite commutativity only says that the reversed word is the
transpose of the opposite Fubini order; it is not used to replace (2.8)
by that order.

### Corollary 2.2 (surjective profile classification)

Under the hypotheses of Theorem 2.1:

1. If every `alpha` fiber has size below `r` and one is a singleton, a
   nonzero coefficient forces `theta` to be constant.
2. If every `alpha` fiber has size two, then a nonconstant `theta` must
   split every `alpha` pair.
3. If `alpha` has profile `H_+`, all `r-1` singleton occurrences have one
   common `theta` color; only the `r+1` heavy occurrences are free.
4. If `alpha` has profile `H_0`, the pair fiber and all `r-2` singleton
   fibers have one common `theta` color; only the `r` heavy occurrences
   are free.

#### Proof

For item 1, use a singleton as `F_j0`.  Every fiber is small, so (2.6)
covers `O`.  For item 2, if one pair is monochromatic, Theorem 2.1 forces
all pairs to have the same color, making `theta` constant.  Thus every
pair must instead be split.  Items 3--4 again use any singleton as the
root small fiber.  The displayed heavy fiber is the unique fiber not
covered by Theorem 2.1.  QED.

A positive composition of `2r` into `r` parts which is not all-two has a
singleton.  If a part is at least `r`, positivity and the total sum leave
exactly the two profiles in (0.3).  Thus Corollary 2.2 exhausts all
surjective letters.

### Proposition 2.3 (the sole proper-image state)

Keep `psi` injective, but suppose that `alpha` has proper image of size at
least two.  Its adjacent two-scale coefficient is zero unless

```text
|im alpha|=2,              |F_0|=|F_1|=r,           (2.9)
```

after naming the two nonempty fibers.  In the exceptional case, a nonzero
coefficient further requires

```text
psi(F_0) and psi(F_1) are coordinate-axis lines in W_k,
theta is constant separately on F_0 and F_1.         (2.10)
```

Thus a nonconstant outer `theta` has the same unordered bipartition
`{F_0,F_1}` and merely assigns two distinct outer colors to its blocks.

#### Proof

Because `alpha` uses a proper family of innermost slabs, its row limit
factors exactly as

```text
product_(j in im alpha) int Z_j d eta_(k+1).         (2.11)
```

If `1<=|F_j|<r`, the complete cells in `Z_j` are distinct and form a
subcritical family.  Their law is product, and all payloads are centered,
so the corresponding factor in (2.11) is zero.  If every nonempty fiber
has size at least `r`, their total size `2r` and the assumption
`|im alpha|>=2` force exactly (2.9).

For one of the two `r`-element fibers, R-478's exact `r`-cell source
dichotomy says that its centered moment is zero unless its `r` complete
cell addresses

```text
{(theta(x),psi(x)):x in F_j}                         (2.12)
```

form one coordinate-axis line in `W_(k+1)`.  They cannot vary in the new
outer coordinate: that would require all `psi(x)` to be equal, contrary to
injectivity.  Therefore the line varies in a tail coordinate, which is
equivalent to `theta` being constant on `F_j` and `psi(F_j)` being the
corresponding tail axis line.  Apply this to both fibers.  If their two
outer colors agree, `theta` is constant; if they differ, its fibers are
exactly `F_0,F_1`.  QED.

Every proper-image map not covered by Proposition 2.3 is therefore zero
at its own licensed row limit.  This is not a filtered cumulant
cancellation: it is the literal proper-slab factorization (2.11) followed
by the already certified subcritical cell law.  The argument is available
only after the lower occurrence tails are distinct.

---

## 3. Exact transition counts

Fix an inner all-two matching `A` of `O`.

### Lemma 3.1 (active transitions out of `A`)

The number of outer all-two letters which split every edge of `A` is

```text
u_r=r! sum_(j=0)^r(-1)^j binom(r,j)(2(r-j)-1)!!.    (3.1)
```

The number of outer `H_0` letters which split every edge of `A` is

```text
v_r=r! 2^r binom(r,2).                              (3.2)
```

The number of outer balanced two-fiber proper-image letters which split
every edge of `A` is

```text
w_r=2^r binom(r,2).                                 (3.2a)
```

There is no outer `H_+` letter which splits every edge of `A`.

#### Proof

An outer all-two letter is a perfect matching followed by a bijective
labeling of its `r` edges.  It splits every inner edge exactly when the
two matchings have no common edge.  Inclusion--exclusion over the `r`
forbidden inner edges gives the double-factorial sum in (3.1), and `r!`
labels the new edges.

For `H_0`, its heavy fiber has size `r` and can contain at most one
endpoint of each inner edge.  It must therefore be a transversal, with
`2^r` choices.  Its two-element fiber chooses two of the remaining `r`
occurrences.  Choosing the heavy label, the pair label, and bijectively
assigning the singleton labels contributes

```text
r(r-1)(r-2)!=r!.                                    (3.3)
```

This proves (3.2).  For a balanced two-fiber letter, choose its two image
labels and then choose one endpoint of every inner pair for the first
label.  This gives `binom(r,2)2^r` maps, proving (3.2a).  An `H_+` heavy
fiber has size `r+1`, larger than a transversal of `r` pairs, so it cannot
split every inner edge.  QED.

For a fixed inner `H_+`, Corollary 2.2 gives at most

```text
r*r^(r+1)=r^(r+2)                                   (3.4)
```

outer letters of any kind which can survive: choose the common color on
the small fibers and then color the heavy fiber arbitrarily.  For `H_0`
the corresponding bound is `r^(r+1)`.

Call a surjection **light** when it is neither all-two nor heavy.  A light
letter has a singleton and every fiber has size below `r`.  Once it is the
inner member of an adjacent separated-tail pair, Corollary 2.2 permits
only constants outside it.  Thus a surviving word contains at most one
light letter after the tail has become injective, and that letter is the
outermost nonconstant letter.

Call the proper-image state of Proposition 2.3 `P`.  Once its unordered
two-block partition is fixed, an outer nonconstant successor merely gives
its two blocks distinct labels.  Hence

```text
P -> P has exactly r(r-1) choices,                   (3.5)
```

and `P` has no nonconstant transition to any other state.

---

## 4. The separated-suffix support automaton

Number address axes from outermost to innermost.  For `ell<=d`, say that a
history has an **injective innermost `ell`-suffix** when the map

```text
x |->(theta_(d-ell+1)(x),...,theta_d(x))
```

from `O` to `[r]^ell` is injective.  Adding outer digits preserves this
injectivity.  Hence Theorem 2.1 applies at every subsequent adjacent pair
of outer axes.

Let `mathcal S_(d,ell)` be all oriented histories having such a suffix.
Keep only histories whose physical coefficient is not forced to zero by
Theorem 2.1 or Proposition 2.3.  Constants may occur anywhere and do not
change the current nonconstant state.

### Proposition 4.1 (automaton entropy)

For fixed `r,ell`,

```text
|mathcal S_(d,ell)|
 <=C_(r,ell)(d+1)(r+L_r)^(d-ell),                   (4.1)
```

where `L_r` is (0.4).

#### Proof

The inner suffix and the first outer nonconstant letter have only a fixed
number of choices depending on `r,ell`.  Thereafter retain the current
state in the four classes

```text
A,       H_+ or H_0,       P,       terminal light.    (4.2)
```

From `A`, the next nonterminal active state has at most `u_r+v_r+w_r`
choices by Lemma 3.1.  From either heavy state it has at most `r^(r+2)`
choices by (3.4).  State `P` has `r(r-1)<=r^(r+2)` nonconstant
successors by (3.5).  Every other proper-image letter is zero at its own
row limit by Proposition 2.3.  A light state has no nonconstant successor.
A jump to the light state may occur once; its alphabet size is a fixed
number depending only on `r`, and its possible chronological position
costs the factor `d+1`.  At every step there are also `r` constant
letters, which leave the active state unchanged.  The path count is
therefore bounded by (4.1).  QED.

### Lemma 4.2 (strict entropy gap)

For every `r>=5`,

```text
r+L_r<r^(2r-2).                                     (4.3)
```

#### Proof

First, `r+r^(r+2)<r^(2r-2)` for `r>=5`, directly at `r=5` and then from
the exponent gap `r-4`.

Next let

```text
n_r=(2r)!/2^r,
g_r=r!2^r binom(r,2),
z_r=2^r binom(r,2).                                 (4.4)
```

Since `u_r<=n_r`, `w_r=z_r<=g_r`, it is enough to prove

```text
r+n_r+2g_r<r^(2r-2).                                (4.5)
```

At `r=5`, the left side is

```text
5+113400+2*38400=190205<390625=5^8.                (4.6)
```

Both normalized sequences `n_r/r^(2r-2)` and
`g_r/r^(2r-2)` decrease for `r>=5`.  For the first, the consecutive ratio
is

```text
[(2r+1)/(r+1)] [r/(r+1)]^(2r-2)<1.                 (4.7)
```

Indeed the first factor is below two and the second is at most
`(5/6)^8<1/2`.

For the second it is

```text
[2(r+1)^2/(r-1)] r^(2r-2)/(r+1)^(2r)<1.            (4.8)
```

After cancellation, the ratio in (4.8) is

```text
[2/(r-1)] [r/(r+1)]^(2r-2)<1.                      (4.8a)
```

Also `r/r^(2r-2)` decreases.  Thus (4.6) proves (4.5) for every `r>=5`.
Combining the two alternatives in the maximum defining `L_r` proves
(4.3).  QED.

At `r=5`, the sharper active values are

```text
u_5=65280,       v_5=38400,       w_5=320,
r^(r+2)=78125,
r+L_r=104005,    sqrt(r+L_r)/5^4<0.517.             (4.9)
```

Thus the gap is not a marginal numerical accident.

---

## 5. Hilbert--Schmidt decay on the automaton

Use the scalar pair cochannel of R-499/R-501,

```text
B_d:ell_2(E_d)->ell_2(E_d)^(tensor s),
E_d=binom(W_d,2),
sum_(e_0,...,e_s)|c_d(e_0,...,e_s)|^2<=|E_d|.       (5.1)
```

Every unordered disjoint edge tuple has exactly `2^r` oriented lifts.
The physical normalization is `N_d^(-r)`.

### Theorem 5.1 (fixed separated-suffix decay)

Let `D_(d,ell)^sep` be the signed disjoint-edge aggregate over **all**
histories whose innermost `ell`-suffix is injective.  Then

```text
|D_(d,ell)^sep|
 <=C_(r,h,ell)sqrt(d+1) gamma_r^d,                  (5.2)
```

with `gamma_r<1` from (0.4)--(0.5).

#### Proof

Histories forbidden by Theorem 2.1 have coefficient zero before any still
outer limits are taken, so only the support in Proposition 4.1 remains.
Cauchy--Schwarz, (5.1), and the orientation multiplicity give

```text
|D_(d,ell)^sep|
 <=||h||_2^(2r)N_d^(-r)
   |mathcal S_(d,ell)|^(1/2)(2^r|E_d|)^(1/2).       (5.3)
```

Since `|E_d|<=N_d^2/2`, inserting (4.1) into (5.3) gives a fixed
`r,h,ell` constant times

```text
sqrt(d+1)
 [sqrt(r+L_r)/r^(r-1)]^d.                           (5.4)
```

The finitely many suffix and first-state choices are absorbed into the
leading constant.  Lemma 4.2 makes the bracket strictly below one.  QED.

The theorem permits `Theta(d)` heavy, proper-image, or light-candidate
letters before the support zeros are imposed.  Its decay is therefore not
the small-exception estimate of R-499 in disguise.

### 5.1 Exact remaining histories

Theorem 5.1 does not cover histories for which the minimum suffix length at
which the `2r` occurrence addresses become distinct tends to infinity with
`d`.  Before that separation, deleting an outer digit creates tail
collisions.  R-485 controls the complete one-coordinate collision sum, but
an unrestricted outer history turns it into the masked `v=2r-1` and
`v=2r-2` shells of R-505.

Thus (5.2) is a strict new closure, but not a proof of the complete
quadratic endpoint.  The remaining sector is now localized entirely to
late separation of the lower occurrence tails.

### 5.2 First-separation decomposition

For a completely injective history `phi`, define its first-separation
length

```text
ell(phi)=min{ell: the innermost ell-digit suffix of phi is injective}.
                                                               (5.5)
```

At length `ell-1`, let `v(phi)` be the number of equality blocks of the
suffix map.  Thus `v<=2r-1`.  For fixed `ell,v`, the number of possible
inner suffix maps is at most

```text
C_(r,v) r^(v(ell-1)) r^(2r).                         (5.6)
```

Indeed choose one suffix word for each of the `v` equality blocks, then
choose the separating next digit on all `2r` occurrences.  This deliberately
overcounts failures of minimality and failures of separation.

Appending the outer automaton of Proposition 4.1 and applying the one
global Hilbert--Schmidt budget gives the exact exponential ledger

```text
|D_(d,ell,v)|
 <=C_(r,h,v)sqrt(d+1)
   r^((1-r)d) r^(v ell/2)(r+L_r)^((d-ell)/2).        (5.7)
```

Fixed factors caused by the `-1` in (5.6) are absorbed in the constant.
This estimate uses one completed depth-`d` matrix `B_d`; it does not sum
separate history-dependent Hilbert--Schmidt budgets.

Put

```text
b_r=r+L_r,
delta_r=log(r^(2r-2)/b_r)>0,
tau_r=delta_r/(delta_r+log r).                       (5.8)
```

For the dominant one-collision state `v=2r-1`, (5.7) is

```text
C sqrt(d+1)
 exp{-1/2[delta_r d-(delta_r+log r)ell]}.            (5.9)
```

Consequently, for every `epsilon>0`, the complete aggregate with

```text
ell(phi)<=(tau_r-epsilon)d                          (5.10)
```

decays exponentially.  The numerical thresholds begin as

```text
tau_5>0.451,   tau_6>0.580,   tau_7>0.643,
tau_8>0.684,   tau_9>0.715.                          (5.11)
```

The equality-state refinement is also useful.

* If `v<=2r-3`, both endpoint exponents (`ell=0` and `ell=d`) in
  (5.7) are strictly negative.  The whole such family decays
  exponentially, with no restriction on `ell`.
* If `v=2r-2`, writing `D=d-ell` turns (5.7) into

  ```text
  C sqrt(d+1) exp(-delta_r D/2).                    (5.12)
  ```

  Thus only separation within a sublinear (indeed, at this bound, within
  `O(log d)`) outer boundary can remain.
* If `v=2r-1`, only the late chamber `ell>tau_r d` remains after (5.9).

This is the strongest conclusion available from support entropy plus one
physical Hilbert--Schmidt budget.  It localizes the unresolved histories
to one- and two-collision suffix states which separate late.  R-505's
biregular isometry lives precisely on the `v=2r-1` shell and shows why
contractivity or a different Schatten exponent alone cannot improve
(5.9) to the whole late chamber.

One might try to multiply R-485's unmasked collision gain
`r^(-ell/2)` by the outer factor in (5.7).  That multiplication is not
licensed: after the outer histories are fixed, the collision payloads are
entries of different contractions, while (5.7) uses one budget only after
all histories have been retyped at full depth.  Treating the R-485 gain as
uniform under this moving mask would be exactly the filtered-limit step
excluded by R-495/R-505.

### 5.3 The local `r=4` extension

The small-fiber projection, R-151 rerooting, and the `r`-cell axis-line
dichotomy used above remain valid when the least failed order is `r=4`:
they use
only mixing through order three.  The orthogonal pair isometry quoted from
R-499 does not remain literally orthogonal, because two disjoint edges can
use four cells, exactly the failed arity.  In the scalar payload used here,
there is nevertheless a uniform Gram repair.

For a fixed nonzero centered scalar payload `h`, let
`k_e=K_e(h tensor h)/||h||_2^2` be the normalized pair-synthesis vector
of R-499.  If `e!=f`, then

```text
<k_e,k_f> can be nonzero only when e and f are disjoint
and e union f is one four-cell coordinate-axis line. (5.13)
```

If the edges meet, their product uses three distinct cells and factors by
lower-order mixing.  If they are disjoint but their union is not an axis
line, the four-cell source dichotomy makes that marginal product.  Finally,
every edge belongs to at most one coordinate-axis line: its endpoints must
differ in exactly one address coordinate, which determines the line.
Inside that line it has exactly one disjoint complementary edge.  Hence the
off-diagonal conflict graph in (5.13) is a matching.  The Gram matrix of
the family `(k_e)` is a direct sum of `1 by 1` and `2 by 2` positive
blocks with diagonal one.  Each such block has norm at most two, and
therefore

```text
||K:ell_2(E_d)->H_d||^2<=2.                          (5.14)
```

For the scalar coefficient matrix

```text
B_d=(K^*)^(tensor 3) C_d K,                          (5.15)
```

this gives

```text
||B_d||<=2^2,
||B_d||_HS^2<=2^4|E_d|.                              (5.16)
```

Thus the same support-entropy estimate holds at `r=4`, with only a fixed
leading constant.

The exact active transition matrix is sharper than the maximum-row bound.
Order the states as `(A,H_+,H_0,P)` and include the four constant letters
on the diagonal.  Direct use of Corollary 2.2 and Proposition 2.3 gives

```text
M_4=
 [1444,   0, 2304, 96;
     0, 244,  720, 60;
     0,  96,  148, 12;
     0,   0,    0, 16].                              (5.17)
```

Here are the counts not already covered by Lemma 3.1.

* After `H_+=(5,1,1,1)`, the three singleton occurrences have one common
  outer color.  An outer `H_+` adds two of the five heavy occurrences to
  that color, giving `4 binom(5,2)3!=240`; an outer `H_0` gives
  `4*5*binom(4,2)*3*2=720`; and an outer `P` gives `4*5*3=60`.
* After `H_0=(4,2,1,1)`, its four small-fiber occurrences have one common
  color.  The respective outer counts are
  `4*4*3!=96`, `4*3*binom(4,2)*2=144`, and `4*3=12`.
* State `P` has `4*3=12` nonconstant self-transitions.

The constants turn `240,144,12` into the diagonal entries `244,148,16`.
The eigenvalues of (5.17) are

```text
1444,   16,   (392+sqrt(285696))/2,
              (392-sqrt(285696))/2,                 (5.18)
```

so

```text
rho(M_4)=1444<4^6,
sqrt(rho(M_4))/4^3=38/64<1.                         (5.19)
```

A light surjection is still a one-time terminal jump, so it adds only a
polynomial factor.  Therefore Theorem 5.1 and the first-separation ledger
extend verbatim to the scalar disjoint-pair sector at `r=4`, with
`b_4=1444` and

```text
tau_4=log(4^6/1444)/[log(4^6/1444)+log 4]>0.429.    (5.20)
```

This is not a proof of fourfold mixing.  The upstream R-438/R-446
Gaussian moment reduction and the assertion that the first unknown
coefficient has already been reduced to this scalar disjoint-pair sector
were certified in the present branch only for `r>=5`.  At `r=4`, a
four-label top term already enters the fourth-moment recursion.  The local
two-scale/Gram mechanism survives; the earlier reduction into its scope is
the exact missing input.  At `r=3` the present proof of (5.14) fails for a
different reason.  Meeting-edge conflicts are confined to three-cell axis
lines, but disjoint pairs use four cells, above the certified order-three
source dichotomy; their Gram conflict degree is therefore not bounded by
this argument and can be as large as the ambient edge family.

---

## 6. A positive Markov transverse isometry

The R-494 finite contraction stress is not positive.  The following model
shows that positivity, proper role marginals, and both face identities in
every target orientation still permit a norm-one transverse cycle.

Let

```text
G=F_2^r,                 e_0,...,e_(r-1) standard basis,
v_i=e_i+e_(i+1 mod r).                                (6.1)
```

For `1<=i<=s`, choose `L_i in GL(G)` such that, on the dual space,

```text
L_i^*v_0=v_i.                                        (6.2)
```

Such a map exists because `GL(G)` is transitive on nonzero vectors.  Let

```text
K={z in G:<v_0,z>=0},
Z~Haar(K),
Y_1,...,Y_s~Haar(G) independently,
X_0=Z+sum_(i=1)^sL_iY_i.                             (6.3)
```

Write `Lambda` for the law of `(X_0,Y_1,...,Y_s)`.

### Proposition 6.1 (fully typed Markov stress)

The joining `Lambda` has the following properties.

1. Every proper family of its `r` roles is product Haar.
2. For every coordinate face map

   ```text
   pi_a(x)=<e_a,x> in F_2,                           (6.4)
   ```

   the induced `r`-role face joining is the product joining.
3. Relative to that product lower channel, both R-151 identities hold in
   every target orientation:

   ```text
   C_q J_a=0,
   C_q^* J_a^(tensor s)=0.                           (6.5)
   ```

4. With `chi_w(x)=(-1)^<w,x>`, the transverse characters obey

   ```text
   C_0 chi_(v_0)=tensor_(i=1)^s chi_(v_i),           (6.6)

   C_k chi_(v_k)=chi_(v_0)
      tensor_(i!=0,k)chi_(v_i),          1<=k<=s.   (6.7)
   ```

   Hence the transverse coefficient is exactly one in every rerooting.

#### Proof

If a proper role family omits `X_0`, it is a subfamily of the independent
`Y_i`.  If it contains `X_0` and omits `Y_k`, then the unused uniform
summand `L_kY_k` makes `X_0` uniform and independent of every retained
role.  This proves item 1.

The Fourier transform of Haar measure on `K` is

```text
hat nu(w)=1_(w in span{v_0}).                        (6.8)
```

Conditioning on the remote roles gives

```text
C_0 chi_w
 =hat nu(w) tensor_(i=1)^s chi_(L_i^*w).             (6.9)
```

Since no weight-one vector `e_a` belongs to `span{v_0}`, (6.9) kills every
face character.  Proper marginals plus the vanishing full face character
show that the face joining is product, proving item 2 and the forward half
of (6.5) for target zero.

For target `k`, put `u=L_k^(-*)w`.  Conditional on `X_0` and the other
`Y_i`, the variable `Z` retains its Haar law and

```text
C_k chi_w
 =hat nu(u) chi_u(X_0)
    tensor_(i!=0,k)chi_(L_i^*u)(Y_i).               (6.10)
```

If `w=e_a`, then `u=v_0` would imply
`e_a=L_k^*v_0=v_k`, impossible because the two vectors have different
Hamming weights.  Thus every rerooted forward face coefficient is zero.

For the adjoint identity, test (6.9)--(6.10) against a tensor in which
every remote leg is `chi_(e_a)`.  The only nonconstant source character
which survives (6.9) is `v_0`, whose remote characters are the weight-two
vectors `v_i`, not `e_a`.  In (6.10), the only surviving nonconstant
source is `w=v_k`; its remote characters are `v_0` and the `v_i`.
Orthogonality of distinct Haar characters gives zero.  This proves the
adjoint half of (6.5).

Finally, insert `w=v_0` in (6.9) and `w=v_k` in (6.10).  Equations
(6.2) and (6.8) give (6.6)--(6.7).  QED.

This is a positive unital conditional-expectation channel, not merely a
Hilbert contraction.  The vectors `chi_(v_i)=chi_(e_i)chi_(e_(i+1))` are
literal transverse two-face characters.

### 6.1 Stationary lift and the exact failed one-`T` equation

Take iid copies of (6.3) over `n in Z`.  Each marginal role is the
Bernoulli shift on `G^Z`; the joining is invariant and mixing under the
diagonal shift.  All proper role products and all formulas (6.5)--(6.7)
hold processwise at every time.

Let `S` be the marginal Bernoulli shift.  For every separated integer row,

```text
(Id,S^(p_1(m)),...,S^(p_s(m)))_*mu
 ->mu^(tensor r),                                   (6.11)
```

because the Bernoulli shift is mixing of all orders.  The joining in
(6.3) is nonproduct by (6.6).  Therefore it violates precisely

```text
Lambda=lim_m(Id,S^(p_1(m)),...,S^(p_s(m)))_*mu.      (6.12)
```

It consequently has no finite same-source grid maps satisfying the
dynamic recursion and transpose law used in Theorem 2.1.  The model is a
sharp implication stress for any attempt to replace graph origin by
positivity plus the face cochannel package.

---

## 7. Quantifier and circularity audit

1. Proposition 1.1 uses at most `r-1` distinct tail cells.  It never
   invokes mixing at order `r`.
2. The lower tail map `psi` is fixed and injective before the adjacent
   row limits are taken.  No collision term is silently discarded.
3. The inner row is taken before the outer row in Theorem 2.1.  The proof
   uses R-151 in its licensed direction and does not compare opposite
   Fubini orders.
4. Heavy fibers are not projected.  They are explicitly left arbitrary,
   producing the factors `r^(r+2)` and `r^(r+1)`.
5. The automaton count is a support upper bound.  It does not assume
   cancellation among allowed histories.  The signed decay comes only
   afterward from the single physical Hilbert--Schmidt budget (5.1).
6. `ell` is fixed before `d->infinity` in Theorem 5.1.  No uniform claim
   over growing separation times is made.
7. Proper-image letters are handled only after the lower suffix is
   injective.  Proposition 2.3 uses literal proper-slab factorization and
   the `r`-cell axis-line theorem; it does not promote an innermost scalar
   cumulant cancellation through a moving response.
8. The Markov stress is a genuine probability joining and its cochannels
   are genuine conditional expectations.  It is rejected exactly at
   (6.12); it is not called an off-diagonal cluster of one mixing system.

## 8. Registered status

The exact new theorem is the small-fiber two-scale zero (Theorem 2.1),
supplemented by the balanced two-axis-line classification of every
proper-image letter (Proposition 2.3).  Together with R-499 these give
exponential decay for the complete fixed separated-suffix sector, with no
bound on the density of exceptional letters.  The explicit base is
`gamma_r<1` for all `r>=5`.

The unresolved pair histories must now have a growing late-separation
core.  R-505 explains why this family cannot be discarded by an
unweighted Schatten estimate.
The positive Markov construction of Section 6 shows that static positivity
and all rerooted face identities still allow a norm-one transverse cycle;
the additional datum it lacks is the ordinary same-row graph recursion of
one transformation.

Status: completed/registered as a strict partial closure.  No unrestricted
multiple-mixing conclusion is claimed.
