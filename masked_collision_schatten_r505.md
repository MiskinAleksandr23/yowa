# R-505: Hilbert--Schmidt and Schatten budgets for masked `HA` collision sums

## 0. Scope and verdict

This note extends the independent R-501 audit of R-499 by combining its
valid one-cochannel Hilbert--Schmidt budget with R-494, R-495, and R-497.
Fix

```text
r=s+1>=5,             W_d=[r]^d,             N_d=r^d,
E_d=binom(W_d,2),     M_d=|E_d|=binom(N_d,2).          (0.1)
```

The verdict has four parts.

1. R-499's physical scalar compression is correctly typed.  In one target
   orientation it is one contraction

   ```text
   B_d:ell_2(E_d)->ell_2(E_d)^(tensor s),              (0.2)
   ```

   and every normalized R-478/R-485 disjoint-edge chronological
   coefficient at depth `d` is an entry of this matrix.  The Hilbert--
   Schmidt budget is `||B_d||_HS^2<=M_d`, the orientation multiplicity is
   exactly `2^r`, and

   ```text
   beta_r=sqrt((2r)!/2^r)/r^(r-1),
   a_r=r^(1-r)                                         (0.3)
   ```

   are the correct bases.  The literal unnormalized physical coefficient
   has the additional fixed factor `||h||_2^(2r)`, as recorded in R-501.

2. The budget is uniform for each fixed outer history whenever that history
   enters through unit payloads in the orthogonal pair blocks.  Constant-
   axis deletion is stronger: it is a finite-monomial identity, uniform
   jointly in all other row parameters and in the chronological position of
   the constant axis.  A family of separate history-dependent contractions,
   however, does not share one Hilbert--Schmidt budget.

3. The budget beats R-497's growing positive all-two mask.  More generally,
   every bounded mask supported on fewer than

   ```text
   exp(((2r-2)log r-2delta)d)                           (0.4)
   ```

   oriented histories has an `O(exp(-delta d))` signed aggregate.  This
   includes all-`A`, constant/all-`A`, a fixed number of exceptional axes,
   R-499's sufficiently small exceptional density, and the completed-order
   pure-all-`A` excluded-axis defect of R-497.

4. This does not close the unrestricted chronological `HA` commutator.
   R-494 reduces its surviving part to transverse pair shells, but an
   `H/A` swap creates a history mask on collision coefficients.  At the
   completed full depth, its nonloop part can be retyped as entries of
   `B_d`; the resulting Hilbert--Schmidt estimate is nevertheless
   nondecaying at the first collision shells.  At the intermediate
   chronological level, loop terms and tuple-dependent polarized payloads
   are not entries of one fixed scalar pair matrix.  R-495 separately
   forbids turning finite covariance into an interchange of the two filtered
   limits.

5. The actual first-leakage selector is much sharper than an arbitrary
   mask.  Its normalized fully split `H` digit kernel has the exact
   spectrum (8.5) and trace norm `h_(r,1)<1`; its tail-loop kernel has rank
   two and trace norm `Theta_r(n^(-1/2))`.  A fixed-matching run therefore
   has exact trace norm `h_(r,1)^k Theta_r(n^(-1/2))`, including the
   explicit `HHA` leakage.  But the same digit support has Schur/Haagerup
   norm `mu_r=2(1-1/binom(r,2))>1`, and all-two letters can realign the
   matching at every axis.  The resulting finite matching/equality-
   partition joint spectral radius is not bounded below one by the
   separate Schatten budgets proved here.

There is a sharp contraction countermodel.  For every large `N` one can
construct an isometry

```text
B_N:ell_2(binom([N],2))->ell_2(binom([N],2))^(tensor s) (0.5)
```

supported entirely on tuples with exactly `2r-1` distinct vertices, and a
bounded collision mask for which the `N^(-r)` normalized aggregate tends to
a positive constant.  The associated normalized mask has nuclear norm
bounded below.  Consequently no Hilbert--Schmidt or Schatten consequence of
contractivity alone beats the unrestricted mask growth.  This is an
operator implication stress, not a physical one-`T` counterexample.

---

## 1. The physical pair compression, written with all types

Put

```text
sigma^2=||h||_2^2>0,
xi=(h tensor h)/sigma^2,              ||xi||_2=1.     (1.1)
```

Let `mathcal P=H_0 tensor H_0`.  R-457 supplies the orthogonal pair
isometry

```text
CalK_d:ell_2(E_d) tensor mathcal P -> H_d,
CalK_d(delta_e tensor zeta)=K_e zeta.                 (1.2)
```

In one fixed target orientation the pair-sector compression of the
physical cochannel is

```text
CalC_d=(CalK_d^*)^(tensor s) C_d CalK_d.              (1.3)
```

Define the insertion isometry and its remote tensor power by

```text
J_d delta_e=delta_e tensor xi,
B_d=(J_d^*)^(tensor s) CalC_d J_d.                    (1.4)
```

Thus (0.2) is literal, not an identification of two spaces of different
types.  All maps surrounding `C_d` are contractions, so

```text
||B_d||<=1.                                           (1.5)
```

Its scalar entries are

```text
c_d(e_0,...,e_s)
 =<C_d K_(e_0)xi,
      K_(e_1)xi tensor ... tensor K_(e_s)xi>.         (1.6)
```

The joining defining `C_d` is the actual ordered depth-`d` joining.
Therefore its chronology is already present in (1.6).  Varying an address
history varies the complete word edges `e_i`; it does not select a
coefficient from a differently ordered limit.  Conversely, every
R-478/R-485 coefficient with `2r` distinct endpoints and the fixed target
orientation has exactly the form (1.6).  The physical unnormalized payload
is

```text
Gamma_d(e_0,...,e_s)=sigma^(2r)c_d(e_0,...,e_s).      (1.7)
```

Since the domain of `B_d` has dimension `M_d`, its column norms give

```text
sum_(e_0,...,e_s)|c_d(e_0,...,e_s)|^2
 =||B_d||_HS^2<=M_d.                                  (1.8)
```

This includes overlapping nonloop edge tuples as well as disjoint tuples.
Only a tuple in which the two endpoints of one role have collapsed to the
same cell lies outside `E_d` and hence outside (1.8).

Let `O=[r] times {0,1}`.  On the disjoint sector, forgetting the orientation
of the two endpoints in each labeled role has exactly `2^r` fibers.  The
flips preserve injectivity and every address-letter fiber size, and the
symmetric payload `h tensor h` makes all lifts have the same coefficient.
An all-fiber-two letter is a map `O->[r]` with labeled fibers of size two,
so its exact number is

```text
n_r=(2r)!/(2!)^r=(2r)!/2^r.                           (1.9)
```

Consequently the R-499 Cauchy--Schwarz calculation is

```text
|D_d^A|
 <=sigma^(2r)N_d^(-r)n_r^(d/2)(2^rM_d)^(1/2)
 <=2^((r-1)/2)sigma^(2r)
      [sqrt(n_r)/r^(r-1)]^d.                         (1.10)
```

There is no contraction countermodel to (1.10): it is exactly Cauchy--
Schwarz plus (1.8) and the `2^r` multiplicity.  A rank-one flat matrix, an
isometry with orthogonal columns, and the diffuse R-485 assignment all obey
(1.10) if they obey (1.8).  The diffuse assignment fails (1.8), since its
required squared raw entry mass has base `r^(2r)/n_r`, whereas `M_d` has
base `r^2` and

```text
r^(2r-2)/n_r=beta_r^(-2)>1.                           (1.11)
```

---

## 2. What ``uniform under outer histories'' means

The contraction statement has a useful polarized form.  Let `omega` be a
fixed collection of older row parameters and occurrence histories.  Suppose
that in role `i` and pair block `e` the resulting normalized payload is a
unit vector

```text
xi_(i,e)^omega in mathcal P.                          (2.1)
```

The vectors may vary with `omega`, the role, and the edge.  Orthogonality of
the pair blocks makes

```text
J_i^omega delta_e=delta_e tensor xi_(i,e)^omega       (2.2)
```

an isometry.  Hence

```text
B_d^omega
 =((J_1^omega)^* tensor ... tensor (J_s^omega)^*)
      CalC_d J_0^omega                                (2.3)
```

satisfies

```text
sup_omega ||B_d^omega||<=1,
sup_omega ||B_d^omega||_HS^2<=M_d.                   (2.4)
```

This is the precise uniformity used when older frozen translates merely
change the payload in each persistent pair block.  Koopman translates
preserve the payload norms, so the constant in (2.4) is independent of the
outer history.

Two qualifications are essential.

First, (2.4) is one budget for each fixed `omega`, not the stronger false
statement

```text
sum_omega ||B_d^omega||_HS^2<=M_d.                   (2.5)
```

If a history mask makes the remote test in one block depend jointly on the
input edge and on the other remote edges, it cannot be represented by the
rolewise insertions (2.2).  Splitting into histories then produces many
different contractions and pays their multiplicity.  One may instead
encode the entire history in the complete word address and return to one
full-depth matrix `B_D`; its domain dimension has then grown to `M_D`.

Second, the cochannel contraction uses the proper-product law of the remote
roles after the licensed row limit has been taken.  A finite graph stage
before that limit need not have remote product law and is not automatically
a contraction into `H_d^(tensor s)`.  Thus (2.4) does not by itself prove a
supremum over an un-taken row parameter or commute that limit with a moving
history filter.

Constant-axis deletion has no such qualification.  If one address letter
`theta_a` is constant with value `j`, then at the finite unfolded stage the
time `p_j(m_a)` is added to all `2r` occurrence times.  Diagonal
`T`-invariance removes it before any limit.  This equality is simultaneous
in every other row parameter and works in every chronological position.
The `r` possible constant labels and the row normalization `r^(-r)` give

```text
a_r=r*r^(-r)=r^(1-r).                                 (2.6)
```

Deleting the coordinate preserves complete-word injectivity, because a
constant digit distinguished no two occurrences.  Therefore the mixed
constant/all-two binomial sum has the exact base `a_r+beta_r`.

Finally,

```text
beta_5=sqrt(113400)/625<0.539,        a_5=1/625,

beta_(r+1)/beta_r
 =sqrt((2r+1)/(r+1))(r/(r+1))^(r-1)<1                (2.7)
```

for `r>=5`.  Both `beta_r<1` and `a_r+beta_r<0.541` are therefore correct.

---

## 3. A sparse typed-mask closure lemma

### Lemma 3.1

Let `mathcal F_d` be a family of oriented occurrence maps whose role pairs
are nonloops, and assume that no unordered edge tuple has more than `m_r`
preimages in `mathcal F_d`.  Let `|w_phi|<=1`.  Then

```text
|N_d^(-r)sum_(phi in mathcal F_d)
       w_phi c_d(e(phi))|
 <=N_d^(-r)|mathcal F_d|^(1/2)(m_rM_d)^(1/2).         (3.1)
```

In particular, if for some `delta>0`,

```text
limsup_d d^(-1)log|mathcal F_d|
 <=(2r-2)log r-2delta,                                (3.2)
```

then the left side of (3.1) is `O(exp(-delta d))`.

#### Proof

Cauchy--Schwarz gives the first factor on the right of (3.1).  After the
oriented maps are collected into unordered edge tuples, (1.8) and the
multiplicity hypothesis give

```text
sum_(phi in mathcal F_d)|c_d(e(phi))|^2<=m_rM_d.      (3.3)
```

Now use `M_d<=N_d^2/2` and `N_d=r^d`.  QED.

For the physical disjoint family `m_r=2^r`.  Lemma 3.1 immediately recovers
the following cases.

1. For all-`A` histories, `|mathcal F_d|<=n_r^d` and
   `n_r<r^(2r-2)`, giving R-499's `beta_r^d`.
2. Constants delete exactly, and the binomial count gives
   `(a_r+beta_r)^d`.
3. A fixed number of arbitrary axes gives only a polynomial loss.  The
   binomial type argument in R-499 gives the same conclusion for at most
   `epsilon_r d` exceptional axes, for a sufficiently small `epsilon_r>0`.
4. Any additional bounded history mask supported inside one of these
   families costs nothing beyond its support count.  Cancellation in the
   mask is not required.

This explains exactly why R-497's positive mask norm does not challenge the
physical all-`A` decay.  Its one-common-edge path has positive normalized
`ell_1` base

```text
a_1/r^r>1,               a_1=n_r/(2r-1),             (3.4)
```

but the corresponding Hilbert--Schmidt base is at most

```text
sqrt(a_1)/r^(r-1)<1/sqrt(2r-1)<1.                    (3.5)
```

The square root of the mask count, together with the `M_d^(1/2)` column
budget, beats the growing absolute occurrence norm.

At the completed ordered-limit level, each excluded-axis scalar `D_j` of
R-497 is an all-`A` physical scalar in its own licensed axis order.  Applying
(1.10) in that order and using the triangle inequality gives

```text
|D_0-(d+1)^(-1)sum_(j=0)^dD_j|
 <=2^(1+(r-1)/2)sigma^(2r)beta_r^d.                  (3.6)
```

Equation (3.6) does not assert `D_0=D_j`, and it does not interchange their
chronological limits.  Nor does it automatically imply the stronger
finite-stage supremum in R-497 (6.1), for the reason stated after (2.5).
It says only that every completed pure-all-`A` order tends to zero, so this
particular excluded-axis defect is harmless in the final depth limit.

---

## 4. What R-494 leaves after an `H/A` exchange

Let `A` be an inner all-fiber-two matching and `theta:O->[r]` the outer
letter.  R-494 proves the exact polarized pair-face identity

```text
J_(d+1,a)^*K_((b,u),(c,v))^(d+1)(f,g)
 =1_(a=b=c)K_(u,v)^d(f,g),             u!=v.          (4.1)
```

If one `A`-edge is monochromatic under `theta`, rerooting at that role and
using (4.1) forces every remote `A`-edge to have the same color.  Therefore
a nonconstant `theta` contributes zero unless

```text
theta(x)!=theta(y)             for every {x,y} in A. (4.2)
```

The surviving pair vectors are transverse to every complete outer face.
Their response is the corner

```text
mathfrak X
 =(P_pitchfork^(tensor s))(CalK^*)^(tensor s)
       C CalK P_pitchfork,             ||mathfrak X||<=1. (4.3)
```

Face naturality annihilates its projection into a tensor power of one
complete face, but it does not annihilate the transverse-to-transverse
corner (4.3).

Swapping the adjacent letters in `HA` and `AH` changes the complete-word
injectivity filter.  The difference is a masked collision sum of exactly
the kind isolated in R-497.  Its terms split into three typed classes.

1. If two occurrences in different role pairs acquire the same source
   address but each role pair still has two distinct endpoints, the term is
   an overlapping-edge entry of the full-depth matrix `B_d`.  Thus it has a
   global Hilbert--Schmidt budget.
2. If the two endpoints of one role pair collapse, that role is a one-cell
   Hoeffding term, not an index in `E_d`.  It belongs to the lower-sector
   reductions of R-478/R-485, not to (1.8).
3. At the intermediate chronological level, the two endpoints produced by
   the inner `A` carry older polarized histories.  For each frozen history
   they give (2.3), but after the mask is summed the payload in a fixed edge
   block can depend on the whole tuple and on the matching.  Those scalar
   values are entries of different `B_d^omega`, not one matrix with one
   shared Hilbert--Schmidt budget.  Retyping them globally requires adding
   the outer history to the complete word address, which enlarges `M_d`.

R-478 proves decay for the complete collision aggregate.  Multiplication by
the mask destroys precisely the canonical source-address summation used in
that proof, so its estimate cannot simply be inserted termwise.  R-495 adds
an independent boundary: covariance of the two finite word orders does not
commute their filtered iterated limits.  The strict-order scalar array in
R-495 remains a countermodel to any such limit interchange, regardless of
the Hilbert--Schmidt estimate at each completed order.

---

## 5. The global Hilbert--Schmidt estimate at collision order `v`

Suppose a bounded mask has been retyped at the full depth and is supported
on a fixed nonloop incidence class with

```text
v=|union_(i=0)^s e_i|.                                (5.1)
```

There are `O_r(N_d^v)` such ordered edge tuples.  Equation (1.8) therefore
gives only

```text
|masked v-sector|
 <=C_(r,h)N_d^(-r)N_d^(v/2)M_d^(1/2)
 <=C_(r,h)N_d^(1+v/2-r).                              (5.2)
```

Thus the global pair typing by itself gives

```text
v<=2r-3:       O(N_d^(-1/2)) or better,
v=2r-2:        O(1),
v=2r-1:        O(N_d^(1/2)).                          (5.3)
```

The first collision shell is therefore beyond the Hilbert--Schmidt
counting threshold.  R-478 controls it only as a complete, canonically
regrouped aggregate; it supplies no bound for an arbitrary history mask.

The support count already shows why an unrestricted `H` prefix is
different from the R-497 all-`A` path.  Fix a pair of occurrences.  The
number of maps `O->[r]` identifying that pair is `r^(2r-1)`.  Of these,
exactly

```text
a_1=n_r/(2r-1)                                        (5.4)
```

are all-fiber-two and contain that edge, and `r` are constant.  Hence the
number of exceptional equality-preserving letters is

```text
p_r=r^(2r-1)-a_1-r>r^(2r-2),             r>=5.       (5.5)
```

So even the square-root support threshold in Lemma 3.1 is exceeded.

The conclusion persists after R-494's transverse condition.  Let the
identified pair join two different edges of a fixed matching `A`.  The
number of maps which identify that pair and split every `A`-edge is

```text
r^(r-1)(r-1)^r.                                      (5.6)
```

At most `a_1` of them are all-fiber-two.  Since, for `r>=5`,

```text
r(1-1/r)^r-1/(2r-1)>1,                               (5.7)
```

the exceptional part of (5.6) is still larger than `r^(2r-2)`.  Hence the
monochromatic-pair zero in R-494 is substantial but does not force the
one-collision history mask below the Hilbert--Schmidt entropy threshold.

---

## 6. A contraction countermodel on the first collision shell

The failure in (5.3) is not merely a loose use of Cauchy--Schwarz.  We now
construct a contraction which keeps a normalized masked sum nonzero.

Let `V=[N]`, `E=binom(V,2)`, and let `mathcal R_N` be the ordered
`s`-tuples of pairwise disjoint edges.  Thus

```text
|mathcal R_N|=(N)_(2s)/2^s.                           (6.1)
```

Form a bipartite graph with left vertices `e in E` and right vertices
`mathbf f=(f_1,...,f_s) in mathcal R_N`.  Join `e` to `mathbf f` when

```text
|e intersection union_j f_j|=1.                      (6.2)
```

Every joined `r`-tuple `(e,f_1,...,f_s)` has exactly

```text
2s+1=2r-1                                             (6.3)
```

distinct vertices, and every individual role edge is a genuine nonloop.
The graph is biregular.  Its right degree is

```text
d_R=2s(N-2s),                                         (6.4)
```

and its left degree is

```text
d_L=2 binom(N-2,2s-1)(2s)!/2^s.                      (6.5)
```

Put

```text
K_N=floor(|mathcal R_N|/|E|)
    asymp_r N^(2r-4).                                 (6.6)
```

For every set `S` of left vertices, biregularity gives

```text
|Gamma(S)|>=|S|d_L/d_R
             =|S||mathcal R_N|/|E|>=K_N|S|.          (6.7)
```

Hall's theorem, applied to `K_N` copies of every left vertex, therefore
chooses pairwise disjoint sets

```text
R(e) subset mathcal R_N,           |R(e)|=K_N,       (6.8)
```

with every `mathbf f in R(e)` adjacent to `e`.

Define

```text
B_N delta_e
 =K_N^(-1/2)sum_(mathbf f in R(e))delta_(mathbf f).   (6.9)
```

The supports of the columns are disjoint and every column has norm one.
Hence `B_N` is an isometry and

```text
||B_N||=1,                 ||B_N||_HS^2=|E|.          (6.10)
```

Nevertheless its masked collision aggregate is

```text
N^(-r)sum_(e in E)sum_(mathbf f in R(e))
   <B_N delta_e,delta_(mathbf f)>
 =N^(-r)|E|sqrt(K_N)
 ->c_r>0.                                             (6.11)
```

The endpoint-orientation factor changes only `c_r`.  Thus (6.9) satisfies
exactly the contraction and Hilbert--Schmidt hypotheses of R-499 while a
bounded mask inside the first collision shell violates the desired `o(1)`
aggregate estimate.  It does not violate R-499's all-`A` estimate, because
its support is colliding rather than injective all-`A`.

The same example rules out a rescue by changing the Schatten exponent.  Let
`W_N` be the rectangular mask matrix which is `N^(-r)` on the selected
positions `(mathbf f,e)` and zero elsewhere.  Its columns are orthogonal,
and all its nonzero singular values equal

```text
alpha_N=N^(-r)sqrt(K_N) asymp_r N^(-2),              (6.12)
```

with multiplicity `|E| asymp N^2`.  Therefore

```text
||W_N||_(S_1)=|E|alpha_N ->c_r>0.                    (6.13)
```

For conjugate exponents `p,q`,

```text
||B_N||_(S_p)=|E|^(1/p),
||W_N||_(S_q)=|E|^(1/q)alpha_N,

||B_N||_(S_p)||W_N||_(S_q)=|E|alpha_N asymp 1.       (6.14)
```

The dual pairing in (6.11) attains this scale.  Hence no universal Schatten
bound deduced only from `||B_N||<=1` and the domain dimension makes the
masked collision sum vanish.

This construction is not a conditional expectation of a mixing hierarchy
and is not a physical nondecay example.  Its exact force is narrower: any
proposed proof using only the typed contraction, its Hilbert--Schmidt or
Schatten consequences, and membership in the `v=2r-1` collision shell is
false.

---

## 7. Closure obtained and defect remaining

The valid closure lemma is Lemma 3.1.  It handles every pair-typed mask with
subcritical support entropy, including the R-497 all-`A` excluded-axis
mask and every R-499 sparse-exception family.  For these families one may
take each chronological order separately; both orders tend to zero, and no
limit interchange is needed.

The unrestricted `HA` commutator has neither required property.  Its
intermediate coefficients include mixed one-cell/pair types and
history-dependent transverse payloads, while its full-depth nonloop
retyping has a supercritical one-collision mask.  The isometry (6.9) shows
that contractivity supplies no missing nuclear-norm decay.  R-494's face
identities do not control the transverse corner, R-478 controls only the
unmasked complete collision aggregate, and R-495 forbids silently swapping
the filtered limits.

A theorem closing this route must add at least one genuinely new input:

```text
1. a physical signed estimate making the normalized HA mask nuclear norm
   o(1), or an equivalent multiplier bound;
2. filtered adjacent double-limit commutation uniform under the moving
   transverse payloads; or
3. a one-generator dynamic identity which cancels the masked collision
   shell before absolute values are taken.                         (7.1)
```

No theorem-strength limit interchange follows from the present audit.
R-499 remains valid exactly on the constant/all-two and small-exception
families stated there; the positive-density fully transverse chronological
sector remains open.

---

## 8. Exact one-axis mask, not an arbitrary multiplier

The preceding Hall stress proves a general boundary, but the physical
first-leakage mask has substantially more structure.  We now compute it.
Fix a current perfect matching `P` of the occurrence set and orient each of
its `r` edges.  Put

```text
D_neq={(a,b) in [r]^2:a!=b},
m=|D_neq|=r(r-1),             q=m/2=binom(r,2),
K=m^(r-1).                                           (8.1)
```

Flatten a digit tensor at one target `P`-edge.  Its rows are the `m`
ordered target pairs and its columns are the `(r-1)` remote ordered pairs.
Let `R_r` be the all-split zero-one matrix.  It is the all-ones matrix on
these row and column sets and has rank one.  Let `A_r^split` retain the
all-fiber-two digit maps.  Their exact number is

```text
z_r=r! sum_(j=0)^r(-1)^j binom(r,j)(2(r-j)-1)!!,    (8.2)
L=z_r/m.                                             (8.3)
```

The `H`-only fully split mask is

```text
S_r=R_r-A_r^split.                                   (8.4)
```

Constants do not occur in `R_r`, so (8.4) is an exact disjoint support
difference, not inclusion--exclusion with signs.

### Proposition 8.1 (exact Schatten spectrum)

The nonzero singular values of `S_r` are

```text
sigma_0={2[qK-(2q-1)L]}^(1/2),          once,
sigma_1=(2L)^(1/2),                     q-1 times.   (8.5)
```

Consequently, for `1<=p<infinity`,

```text
h_(r,p):=||r^(-r)S_r||_(S_p)
 =r^(-r)[sigma_0^p+(q-1)sigma_1^p]^(1/p),           (8.6)

h_(r,infinity)=r^(-r)sigma_0.                       (8.7)
```

In particular

```text
h_(r,1)<1                         for every r>=5,   (8.8)

h_(5,1)=0.793922602956...,
h_(5,2)=0.566564495887...,
h_(5,infinity)=0.561230009176....                   (8.9)
```

#### Proof

For a fixed unordered target pair `{a,b}`, the two oriented target rows
have the same balanced-completion columns.  That column set has size `L`.
Column sets belonging to different unordered target pairs are disjoint,
because the remote digit counts determine the missing target multiset.
Antisymmetric differences of the two orientations are therefore in the
kernel.  On the `q` normalized symmetric row vectors, the Gram matrix is

```text
2[(K-2L)1_q1_q^*+L I_q].                            (8.10)
```

Its constant eigenvector has eigenvalue
`2[qK-(2q-1)L]`; its orthogonal complement has eigenvalue `2L`.
This proves (8.5)--(8.7).  Direct substitution gives (8.9).  The expression
in (8.6), or the elementary bound in R-494 (2.17), proves (8.8).  QED.

The distinction between kernel and multiplier norms is decisive.  Let
`mathsf M_(S_r)` denote entrywise multiplication by the zero-one matrix
`S_r`.  On Hilbert--Schmidt class its norm is one.  On operator class, trace
class, and completely bounded level its norm is the Haagerup factorization
norm

```text
mu_r:=||mathsf M_(S_r)||_cb
     =2(1-1/q),                         q=binom(r,2). (8.11)
```

Indeed, after duplicate orientations and duplicate columns are removed,
the support pattern is

```text
[1_q | 1_q1_q^*-I_q].                                (8.12)
```

Permutation averaging reduces the Haagerup factorization problem to a row
Gram matrix `(1-c)I+c1_q1_q^*`.  For `q>=4` the optimum is
`c=(q-2)/(2(q-1))`, and the squared largest column norm is
`4(q-1)^2/q^2`.  This proves (8.11); the reverse inequality is obtained by
restricting to the reduced pattern.  Since `q>=10` here, no small-`q`
exception occurs.

Tensor products retain all constants exactly:

```text
||(r^(-r)S_r)^(tensor k)||_(S_p)=h_(r,p)^k,
||mathsf M_(S_r^(tensor k))||_cb=mu_r^k.             (8.13)
```

The first identity is multiplicativity of Schatten norms.  For the second,
the upper bound is cb submultiplicativity and the lower bound is obtained
by tensoring finite-dimensional extremizers.  Thus the same physical digit
mask is trace-contracting but Schur-expanding.

---

## 9. Exact first leakage and the explicit `HHA` word

Let `U` be a tail address set of size `n>=2`.  On the ordered tail-pair
space `U^2`, put

```text
P=n^2,                 Q=n(n-1),              V=n.  (9.1)
```

For an `r`-tuple of tail pairs, define

```text
F_(r,n)=1_((U^2)^r)-1_((U^2 minus diagonal)^r).      (9.2)
```

Thus every digit pair has split, but after that digit is deleted at least
one role pair becomes a tail loop.  Flattening at one target role and
grouping rows according as all remote pairs are nonloops gives the literal
two-by-two support pattern

```text
             target nonloop     target loop
remote all nonloop       0             1
remote has a loop        1             1.           (9.3)
```

Put

```text
X=P^r-Q^r,
Y={Q^r V(P^(r-1)-Q^(r-1))}^(1/2),                   (9.4)

tau_+/-^2={X +/- (X^2-4Y^2)^(1/2)}/2.              (9.5)
```

### Proposition 9.1 (rank-two leakage norms)

The only nonzero singular values of `F_(r,n)` are `tau_+,tau_-`.  Hence

```text
ell_(r,n,infinity)=n^(-r)tau_+,
ell_(r,n,2)=n^(-r)sqrt(X),
ell_(r,n,1)=n^(-r)sqrt(X+2Y).                        (9.6)
```

As `n->infinity`,

```text
ell_(r,n,infinity)~sqrt(r-1)n^(-1/2),
ell_(r,n,2)       ~sqrt(r)n^(-1/2),
ell_(r,n,1)       ~(sqrt(r-1)+1)n^(-1/2).            (9.7)
```

The Schur multiplier of the unweighted support (9.3) has the exact norm

```text
||mathsf M_(F_(r,n))||_cb=2/sqrt(3).                 (9.8)
```

#### Proof

Let `A=Q^(r-1)` and `B=P^(r-1)-Q^(r-1)`.  On normalized block-constant
row and column vectors the matrix is

```text
[[0,sqrt(AV)],[sqrt(BQ),sqrt(BV)]].                  (9.9)
```

Its squared Hilbert--Schmidt norm is `X` and the product of its singular
values is `Y`.  This proves (9.5)--(9.6); expansion of `P,Q,V` proves
(9.7).  Pattern (9.3) is the minimal three-corner Schur idempotent.  The
Gram optimization with two unit row vectors of inner product `1/2` gives
the upper bound `2/sqrt(3)`, and the same two-by-two section gives equality.
QED.

Before the final complete-word injectivity filter is imposed, the one-`H`
first-leakage selector factors exactly into its digit and tail parts:

```text
W_(r,n)=r^(-r)n^(-r) S_r tensor F_(r,n).             (9.10)
```

The tensor product is aligned with the same target-versus-remote
flattening.  Therefore its exact norms are

```text
||W_(r,n)||_(S_p)=h_(r,p)ell_(r,n,p),                (9.11)

||mathsf M_(supp W_(r,n))||_cb
 =mu_r 2/sqrt(3).                                    (9.12)
```

For `r=n=5`, the exact numerical audit is

```text
||W_(5,5)||_(S_1)=0.819598858805...,
||W_(5,5)||_(S_2)=0.464555248512...,
||W_(5,5)||_(S_infinity)=0.437889121106...,
||mathsf M_(supp W_(5,5))||_cb=2.07846096908....    (9.13)
```

The maps `alpha,theta` in R-494 (2.18)--(2.19) give a literal nonzero
entry of (9.10): `alpha` belongs to `S_r`, while the target-tail tuple
defined by `theta` lies in (9.3), with several vertical pairs and at least
one nonvertical pair.

The physical mask is

```text
W_(r,n)^phys=Delta_inj Schur W_(r,n),                (9.13a)
```

where `Delta_inj` requires the `2r` complete digit-tail vertices to be
distinct.  Trace norm is not monotone under this support restriction, so it
must not be dropped.  The partition-lattice formula gives the required
uniform control:

```text
Delta_inj
 =sum_(rho in Part(O))mu(hat 0,rho)1_(rho<=ker phi), (9.13b)

sum_rho|mu(hat 0,rho)|=(2r)!.                       (9.13c)
```

For every `rho`, its equality selector is a row projection, a column
projection, or a union of disjoint common-label rectangles across the
target cut.  Its Schur/Haagerup norm is one.  Consequently

```text
||mathsf M_(Delta_inj)||_cb<=(2r)!,
||W_(r,n)^phys||_(S_p)<=(2r)!||W_(r,n)||_(S_p),
                                      p in {1,infinity}. (9.13d)
```

for `p=1,infinity`, with the `S_2` statement following directly.  The
identity in (9.13c) is the cycle decomposition of permutations: a block of
size `b` contributes `(b-1)!`.  Thus (9.10) is the exact digit-product
`HHA` leakage kernel, and (9.13a)--(9.13d) insert physical injectivity with
a depth-independent constant.  The displayed R-494 word is an injective
entry, so the mask is nonempty.

If `k` consecutive `H` axes preserve the same matching before the first
leak, the completed fixed-flattening mask is

```text
(r^(-r)S_r)^(tensor k) tensor n^(-r)F_(r,n),        (9.14)
```

and consequently

```text
S_p norm =h_(r,p)^k ell_(r,n,p),
Schur-cb norm =mu_r^k 2/sqrt(3).                     (9.15)
```

After (9.13d), the first line gives the rigorous version of the formal
stopping estimate, up to the fixed factor `(2r)!`, for a fixed matching and
a fixed flattening.  The second line explains why one cannot obtain it by
applying the history selector as a Schur multiplier to an already formed,
history-dependent cochannel.

---

## 10. Equality partitions and the realignment obstruction

R-506 closes every family with an injective suffix of fixed length.  Its
residue is indexed by the first suffix length at which the `2r` occurrence
words separate.  Equivalently, while coordinates are deleted, the tail
equality partition `pi` of `O` coarsens.  It can change at most `2r-1`
times.  This suggests that only the long partition-preserving runs need a
strict local norm.

There is an exact calculation before matching realignment.  Fix a target
role `a`, let `v=|pi|`, and let

```text
c_a(pi)=#{B in pi:B meets role a and its complement}. (10.1)
```

The normalized tensor which sums all digit maps constant on every
`pi`-block has trace norm

```text
r^((v+c_a(pi))/2-r).                                 (10.2)
```

To prove (10.2), tensor over the blocks of `pi`.  A block contained on one
side of the target cut contributes a vector of norm `sqrt(r)`; a crossing
block contributes `r` singular values equal to one.  Multiplying these
block norms gives (10.2).

Delete constants and compatible all-two maps.  The constant tensor has
trace norm `a_r=r^(1-r)`.  The compatible all-two tensor has Frobenius norm
at most `sqrt(n_r)/r^r` and rank at most `r^2`, hence trace norm at most
`beta_r=sqrt(n_r)/r^(r-1)`.  A further requirement that the letter split a
fixed role matching is a row/column compression in that matching
flattening and cannot increase trace norm.  Therefore

```text
||H_(pi,a)||_(S_1)
 <=r^((v+c_a(pi))/2-r)+a_r+beta_r.                  (10.3)
```

For every nontrivial partition chain with one fixed role pairing, one can
choose a target role which is absent from the nonsingleton blocks created
by the first two coarsenings: those blocks meet at most four roles and
`r>=5`.  At all later states `2r-v>=3` and `c_a(pi)<=2`.  Thus along the
whole chain

```text
v+c_a(pi)<=2r-1,
||H_(pi,a)||_(S_1)<=kappa_r^part<1,                 (10.4)

kappa_r^part=r^(-1/2)+a_r+beta_r,
kappa_5^part<0.988.                                 (10.5)
```

This verifies the proposed partition contraction **when the role pairing
and target flattening stay fixed**.  It also verifies directly that the
explicit `HHA` equality state is not an entropy obstruction after it has
been correctly typed.

The physical history automaton has an additional state variable: an
all-two axis replaces the current role matching `P` by a new matching
`P'`.  The permutation of the `2r` occurrence tensor taking the
`P`-flattening to the `P'`-flattening is a realignment, not in general a
row permutation times a column permutation.  Trace norm is not invariant
under that operation.  On the actual split-`H` support, the only presently
uniform realignment estimate is the Haagerup multiplier bound (8.11), and

```text
mu_r h_(r,1)>1                    for every r>=5,
mu_5 h_(5,1)=1.42906068532....                       (10.6)
```

For the uniform inequality, use `h_(r,1)>=h_(r,2)` and

```text
h_(r,2)^2={(r(r-1))^r-z_r}/r^(2r)
 >=(1-1/r)^r-n_r/r^(2r).
```

The first term increases for `r>=5`, while
`n_r/r^(2r)=beta_r^2/r^2` decreases.  At `r=5` the square root is already
larger than `5/9`, and `mu_r>=mu_5=9/5`, proving (10.6).

Thus the direct finite-state majorant obtained by multiplying local trace
norms and realignment cb norms is supercritical.  The number of equality-
partition changes is finite, but the number of matching realignments need
not be: an all-two letter can rematch at every address axis.  This is why
(10.4) does not yet combine with `kappa_r<1` or R-506's `gamma_r<1` to
close the late-separation residue.

The exact remaining finite computation is now well posed.  Its states are
pairs `(P,pi)` of a perfect matching and an equality partition of `O`; an
edge carries the concrete digit tensor for `C,A`, or `H`, followed by the
realignment from `P` to `P'`.  The desired conclusion is that the joint
spectral radius of these tensors, measured in the intersection of all
target-oriented cochannel norms, is below one.  Equations (8.5), (8.11),
(9.5), and (10.2) give the exact local blocks.  Neither their trace-norm
majorant nor their Haagerup majorant proves that spectral-radius statement.

### 10.1 Exact `v=2r-1` orbit quotient

The first late-separation chamber has one collision pair `c`.  Under the
full permutation group there are only two relative states for a current
perfect matching `P`:

```text
L: c is an edge of P,
X: c joins two different edges of P.                 (10.7)
```

An all-two letter surviving R-494 is a labeled perfect matching `P'`
having no edge in common with `P`.  There are `z_r` such letters.  If the
state is `L`, then `P'` cannot contain `c`, so every transition goes to
`X`.  If the state is `X`, the exact number of transitions to `L` is

```text
x_r=r! sum_(j=0)^(r-2)(-1)^j binom(r-2,j)
                         (2(r-1-j)-1)!!
   =z_r/(2r-2).                                        (10.8)
```

The equality follows either by substituting the matching recurrence or by
double-counting pairs `(P',c)` with `P'` deranged from `P`.  With rows and
columns ordered `(L,X)`, the exact labeled support transfer is

```text
T_A=[[0,x_r],[z_r,z_r-x_r]].                         (10.9)
```

Its eigenvalues are

```text
z_r,             -x_r=-z_r/(2r-2).                  (10.10)
```

After division by the row sum, the stationary orbit weights are

```text
pi_L=1/(2r-1),             pi_X=(2r-2)/(2r-1),      (10.11)
```

and the nonconstant eigenvalue is `-1/(2r-2)`.  At `r=5`,

```text
z_5=65280,             x_5=8160,
spec(T_A)={65280,-8160}.                             (10.12)
```

The corresponding `H` preservation counts are also exact.  In state `X`,
a digit map which preserves `c` and splits every `P`-edge has count

```text
r^(r-1)(r-1)^r;                                     (10.13)
```

exactly `x_r` of these maps are all-two, so the `H` count is
`r^(r-1)(r-1)^r-x_r`.  In state `L`, after the pair shell has leaked, the
number of nonconstant non-all-two maps constant on `c` is

```text
r^(2r-1)-r-n_r/(2r-1).                              (10.14)
```

Together with the `r` deleting constant letters, equations (10.9), (10.13),
and (10.14) are the complete scalar support automaton for a unique
collision at these `A/H/C` transitions.

They are not yet the Schatten transfer.  In state `X` there are `r-2`
matching edges disjoint from `c`, and in state `L` there are `r-1`.  Rerooting
at one of these edges gives the strict partition bound (10.4), but an
all-two transition changes the set of admissible anchors.  The required
operator is therefore the incidence intertwiner

```text
(P,chosen edge disjoint from c)
       ->(P',chosen edge disjoint from c),           (10.15)
```

not the scalar matrix (10.9).  Its constant vector has the Perron value in
(10.10); the physical Hilbert--Schmidt normalization sees instead the
square-root scale `sqrt(z_r)/r^(r-1)<1`.  What remains uncomputed is whether
the mixed-anchor orthogonal complement in (10.15) has a larger singular
value after the `H` Schur realignment.  The positive Markov cycle of R-506
shows that static Gram positivity does not force that complement to vanish.
Thus the two-orbit reduction is exact, but replacing (10.15) by its scalar
Perron quotient would lose precisely the cross-role information under
audit.

### 10.2 Mixed-anchor Gram block and an exact norm-one residue

There is a concrete description of the anchor part of (10.15).  For two
edge-disjoint perfect matchings `P,P'`, let

```text
I_(P,P')(e,e')=1_(e intersection e'!=empty),
                    e in P, e' in P'.               (10.16)
```

Every row and column has two ones.  The union `P union P'` is a disjoint
union of alternating even cycles.  On a component containing `k` edges of
each matching, (10.16) is, after ordering the edges,

```text
I_k=I+S_k,                                           (10.17)
```

where `S_k` is the cyclic shift.  Its singular values are exactly

```text
2|cos(pi j/k)|,                 0<=j<k.              (10.18)
```

In particular `||I_(P,P')||=2`; the normalized mixed-anchor averaging
`I_(P,P')/2` has norm one.  Deleting every old and new anchor edge which
meets the unique collision pair `c` does not necessarily make this norm
strictly smaller: any alternating component disjoint from `c` is left
unchanged.

The first relevant order already realizes equality.  Write

```text
P={{a_i,b_i}:0<=i<5},

P'={{b_0,a_1},{b_1,a_0},
    {b_2,a_3},{b_3,a_4},{b_4,a_2}},                 (10.19)

c={a_0,b_0}.                                        (10.20)
```

Then `P'` has no common edge with `P`; their union has alternating
components of sizes `2` and `3`.  The state relative to `P` is `L`, and
relative to `P'` it is `X`.  Removing anchors meeting `c` deletes the
two-edge component but leaves the three-edge component.  Hence the
restricted anchor incidence still contains `I_3` and has norm exactly two.

This is the mixed-anchor Gram interpretation of a single collision.  The
constant vector on the untouched alternating component is a norm-one mode
after the natural degree-two normalization.  It is compatible with every
individual target-oriented contraction budget: rerooting merely chooses a
different vertex of the same alternating component.  It does not itself
give a nonzero physical coefficient or a one-`T` model, but it proves that
the unique-collision quotient cannot acquire a uniform strict loss merely
by averaging all admissible target anchors.  A closing spectral-radius
argument must use the signed `H` digit tensor or same-source chronology to
remove this mode.

---

## 11. Sharp typed stresses and final verdict

The failure of the Haagerup majorant is sharp for the actual masks.  Since
the finite-dimensional norms in (8.11) and (9.8) are attained, there are
typed contractions `X_r,Y_(r,n)` such that

```text
||X_r||=||Y_(r,n)||=1,
||mathsf M_(S_r)X_r||=mu_r,
||mathsf M_(F_(r,n))Y_(r,n)||=2/sqrt(3).             (11.1)
```

Tensoring gives the fully typed contraction stress

```text
B_(k,n)=X_r^(tensor k) tensor Y_(r,n),
||B_(k,n)||=1,                                      (11.2)

||mathsf M_(S_r^(tensor k) tensor F_(r,n))B_(k,n)||
 =mu_r^k 2/sqrt(3).                                  (11.3)
```

It obeys the Hilbert--Schmidt budget associated with its target domain and
uses exactly the physical split and first-leakage supports.  Hence no proof
which treats those supports only as Schur multipliers on one contractive
pair matrix can recover the trace contraction in (9.15).

This stress is not a compatible family of one-`T` cochannels in all
rerootings.  Conversely, R-506 Section 6 gives a positive unital Markov
joining with proper role marginals, both face identities in every target
orientation, and a norm-one transverse cycle in every rerooting.  That
model fails exactly the same-source graph-origin equation.  Together the
two sharp tests show:

1. the actual fixed-matching first-leakage kernel is exponentially
   trace-contracting, with all constants in (8.5)--(9.15);
2. its Schur/Haagerup action is exponentially expanding and this bound is
   attained by typed contractions;
3. positivity and all static target-oriented budgets do not remove the
   transverse realignment; and
4. the only untested extra input is the physical one-generator graph
   recursion coupling the successive `(P,pi)` states.

Accordingly R-505 does not claim an exponential bound for the full late-
separation sector and does not claim a physical counterexample.  It closes
the fixed-matching first-leakage estimate, incorporates R-506's fixed-
injective-suffix theorem, and reduces the remaining Schatten question to
the explicit finite matching/partition joint spectral radius above.
