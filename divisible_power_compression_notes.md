# R-074: divisible power compression and the profinite residue twist

## 0. Outcome

There is a lossless power-compression statement which is worth recording
explicitly.

> If an invertible probability-preserving transformation `T` has least failed
> mixing order `r`, then every nonzero standard power `T^q` has the same least
> failed order.  On a constant-residue subsequence, the original bad
> correlation is reproduced term by term, using fixed residue-shifted
> observables and the divided, still pairwise-separated, times.

One factorial diagonal makes this true simultaneously for every standard
`q`.  Its exact arithmetic datum is a vector in the profinite completion
`Zhat`.  In an ultrapower, the residue map fits into

```text
0 -> D -> *Z -> Zhat -> 0,
D = intersection_(q>=1) q *Z.                           (0.1)
```

The kernel `D` is a uniquely divisible abelian group, hence a rational vector
space.  Thus, after removing an internal lift of the profinite residue, the
marked hyperdirections have compatible roots of every standard degree.

The qualification in the preceding sentence is decisive.  The internal lift
of a general profinite residue is a moving hyperinteger.  Applying it to a
diagonal standard observable gives a moving ultrapower observable.  For each
**fixed** `q`, the residue shift is a fixed standard integer and is harmless;
there need not be one standard shift which works for all `q` at once.  If the
profinite residues happen to come from ordinary integers, the all-root action
does retain the constant diagonal copy, but that is precisely the
constant-origin hyperpower problem already isolated in R-050.

No intrinsic infinite divisibility of the limiting joining or of its Markov
channel follows.  The compatible joining family consists only of coordinate
shifts of the same joining, and the associated channels are related by left
and right Koopman unitaries, not by channel powers.  A countable coinduced
`Q`-root extension can in fact be mixing and retain the bad correlation
exactly.  Mixing algebraic `Q^2` Ledrappier systems and rationally independent
divisible hyperintegers show that roots alone force neither a compact factor
nor entropy or spectral rigidity.

The genuinely new content beyond R-050 is therefore the exact all-power
lemma, its simultaneous profinite coherence, and the fixed-standard-residue
versus moving-profinite-lift distinction.  It does not close the
multiple-mixing problem.

## 1. Hypotheses and conventions

Let `(X,B,mu,T)` be an invertible probability-preserving system and use

```text
U f = f o T.                                             (1.1)
```

Fix `r>=3`.  A least-order bad sequence means that `T` is mixing of every
order below `r`, and that there are bounded functions `f_0,...,f_(r-1)`,
integer arrays `n_i(m)`, and `c!=0` such that

```text
d_m := min_(i!=j)|n_i(m)-n_j(m)| -> infinity,            (1.2)

C_m := int product_(i<r) U^(n_i(m)) f_i dmu -> c         (1.3)
```

after centering the witnesses and passing to a subsequence.  If one retains
uncentered witnesses, replace (1.3) by convergence of the difference from
the product of the means.  Every identity below preserves that difference
exactly.

There is no sign or ordering assumption on the times.  A common row shift
does not change (1.3), so when convenient we normalize

```text
n_0(m)=0.                                                (1.4)
```

Centering is justified by the usual multilinear expansion: every proper
centered term tends to zero by lower-order mixing, while the full centered
term retains a nonzero subsequential limit.  Nothing in the arithmetic
argument depends on centering.

## 2. The exact power-compression lemma

**Theorem 2.1 (all nonzero powers preserve every mixing order).**  Let `k` be
finite and let `q in Z\{0}`.  Then `T` is mixing of order `k` if and only if
`T^q` is mixing of order `k`.  Consequently the least failed mixing order is
unchanged by every nonzero power.

More explicitly, suppose (1.2)--(1.3) hold.  Put

```text
Q=|q|,        eps=sign(q).                              (2.1)
```

After passing to a subsequence there are fixed Euclidean residues

```text
0<=a_i<Q,       n_i(m)=Q k_i(m)+a_i                    (2.2)
```

for every `i<r`.  Define

```text
ell_i(m)=eps k_i(m),       g_i=U^(a_i) f_i.             (2.3)
```

Then the identity

```text
U_(T^q)^(ell_i(m)) g_i
 = U_T^(q ell_i(m)+a_i) f_i
 = U_T^(n_i(m)) f_i                                    (2.4)
```

holds for every `m` and every role `i`.  Hence the original correlation and
the compressed correlation are identical term by term, the `g_i` are fixed,
and their means agree with those of the `f_i`.  Moreover,

```text
|ell_i(m)-ell_j(m)|
 >= (|n_i(m)-n_j(m)|-(Q-1))/Q -> infinity.             (2.5)
```

Thus (2.3) is a bad separated sequence for `T^q` of the same order and with
the same defect `c`.

**Proof.**  There are only `Q^r` residue vectors, so (2.2) holds on an
infinite subsequence.  Formula (2.4) uses
`q ell_i=(eps Q)(eps k_i)=Q k_i`; it is valid for `q<0` as written.  Formula
(2.5) follows from `|a_i-a_j|<=Q-1`.

If `T` is mixing of order `k`, then separated times for `T^q` become
separated after multiplication by `q`, so `T^q` is mixing of order `k`.
Conversely, take any separated `T`-configuration.  If its correlation failed
to converge to the product, pass first to a bad subsequence and then to a
constant-residue subsequence.  Equations (2.2)--(2.5) contradict order-`k`
mixing of `T^q`.  This proves the equivalence.  QED.

Three quantifiers in the theorem are useful later.

1. The subsequence may depend on `q`; Section 3 produces one subsequence for
   all standard `q`.
2. The observables depend on `q` through fixed standard residue shifts, but
   never on `m`.
3. No assertion is made that one tuple of observables works for all `q`
   simultaneously.

For `q=-1`, the statement simply uses times `-n_i(m)`.  Euclidean residues,
not truncating remainders, are what make the displayed formulas correct for
arbitrary negative original times and negative powers.

## 3. One factorial diagonal for all powers

The one-`q` pigeonhole argument can be made simultaneous without sacrificing
the bad limit or separation.

**Lemma 3.1 (factorial/profinite diagonal).**  From (1.2)--(1.3) one may pass
to a subsequence, still indexed by `m`, such that for every standard `q>=1`
and every role `i`, the Euclidean residue

```text
n_i(m) mod q                                             (3.1)
```

is eventually constant.  The constants `a_i(q) in {0,...,q-1}` are coherent:
if `q|q'`, then

```text
a_i(q')=a_i(q)+q c_i(q,q'),
0<=c_i(q,q')<q'/q.                                     (3.2)
```

For each fixed `q`, the divided times

```text
k_i^(q)(m)=(n_i(m)-a_i(q))/q                           (3.3)
```

are pairwise separated and reproduce (1.3) for `T^q` with the fixed
observable

```text
g_i^(q)=U^(a_i(q))f_i.                                 (3.4)
```

When `q|q'` and `e=q'/q`, the compatibility equations are

```text
k_i^(q)=e k_i^(q')+c_i(q,q'),
g_i^(q')=U_(T^q)^(c_i(q,q')) g_i^(q).                  (3.5)
```

**Proof.**  Put `L_j=j!`.  Successively thin to an infinite set on which the
whole vector `(n_i)_(i<r)` has one residue modulo `L_j`, keeping the sets
nested.  Choose the `j`th diagonal index far enough out that

```text
d_m/L_j >= j,             |C_m-c|<=1/j.                (3.6)
```

All later diagonal terms retain the earlier residue choices.  Every fixed
`q` divides `L_j` for all large `j`, which proves (3.1) and coherence.  The
same estimate as (2.5) proves separation in (3.3).  Equations (3.5) are the
result of substituting (3.2) into `n_i=q k_i^(q)+a_i(q)`.  QED.

The compatible vector

```text
a_i=(a_i(q))_q in Zhat                                  (3.7)
```

is the exact profinite residue of the `i`th time direction.  It is not in
general an ordinary integer.  The residue vector itself has essentially no
largeness content: given arbitrary `a_i in Zhat`, one can choose integer
representatives modulo `m!` and then add sufficiently separated multiples of
`m!`.  Thus arbitrary profinite residues coexist with arbitrary prescribed
gap growth.

The strengthened choice (3.6) also gives a varying-modulus ledger.  If
`a_i^(j)` is the residue modulo `L_j`, then

```text
b_i(j)=(n_i(m_j)-a_i^(j))/L_j,
min_(i!=l)|b_i(j)-b_l(j)| -> infinity.                  (3.8)
```

At stage `j` the old correlation is a correlation for `T^(L_j)` with
observable `U^(a_i^(j))f_i`.  Both the transformation and these observables
vary with `j`; (3.8) must not be misread as a bad sequence for one fixed
standard system.

## 4. Joining-level compatibility, and what it is not

Assume, after one more diagonal extraction on a countable generating algebra,
that the off-diagonal joinings converge:

```text
Delta_(n(m))^T
 := (x -> (T^(n_0(m))x,...,T^(n_(r-1)(m))x))_*mu
 -> lambda.                                             (4.1)
```

At a least failed order, every proper marginal of `lambda` is product and
`lambda` is nonproduct.  For fixed `q>=1`, set

```text
lambda_q=(T^(-a_0(q)) x ... x T^(-a_(r-1)(q)))_*lambda. (4.2)
```

Then (3.3) gives the exact convergence

```text
Delta_(k^(q)(m))^(T^q) -> lambda_q.                    (4.3)
```

If `q|q'`, (3.2) gives

```text
lambda_(q')
 = ((T^q)^(-c_0(q,q')) x ... x
    (T^q)^(-c_(r-1)(q,q')))_* lambda_q.                (4.4)
```

All `lambda_q` therefore have the same proper-product and nonproduct status.
This is a genuine compatible family of off-diagonal cluster joinings, but it
is only a coordinate-orbit family.

It is **not** a family of roots under any joining multiplication.  In
particular, disintegration or relatively independent composition does not
appear in (4.4).  The discontinuity of those operations under singular graph
limits is untouched.

The same point is transparent for the canonical Markov channel.  Write

```text
Q_lambda:L^2(X^(r-1),mu^(r-1))->L^2(X,mu)
```

for the positive unital contraction determined by

```text
int h Q_lambda(F) dmu
 = int h(x_0)F(x_1,...,x_(r-1)) dlambda.                (4.5)
```

For `W_q= tensor_(i=1)^(r-1) U^(-a_i(q))`, direct substitution in (4.2)
gives

```text
Q_(lambda_q)=U^(a_0(q)) Q_lambda W_q.                  (4.6)
```

Thus `Q_(lambda_q)^*Q_(lambda_q)` is unitarily conjugate to
`Q_lambda^*Q_lambda`; its norm, compactness status, and spectral type do not
decay with `q`.  Equation (4.6) is not

```text
Q_(lambda_q)^q=Q_lambda.                               (4.7)
```

Indeed (4.7) is not even type-correct when `r>=3`, because the channel has an
`(r-1)`-fold input and a one-fold output.  Any claim of an infinitely
divisible Markov channel inserts an additional identification and an
additional composition law not supplied by power compression.

There is a sharp abstract no-go observation.  Given **any** diagonal
`T`-invariant proper-independent coupling `lambda` and **any** coherent
profinite residue vector, formulas (4.2) and (4.4) manufacture the same
compatible family.  Off-diagonal approximability is the special information;
the compatibility equations alone impose no further restriction on the
coupling.

## 5. The ultrapower residue exact sequence

Fix a nonprincipal ultrafilter on the factorial diagonal and put

```text
alpha_i=[n_i(m)] in *Z.                                (5.1)
```

Every hyperinteger has a canonical standard residue modulo every standard
`q`: the internal residue takes values in the finite set `{0,...,q-1}`, so
the ultrafilter selects one value.  These values define a homomorphism

```text
res:*Z -> Zhat.                                         (5.2)
```

**Lemma 5.1 (residue exact sequence).**  The map (5.2) is onto and

```text
ker(res)=D:=intersection_(q>=1)q*Z.                    (5.3)
```

The group `D` is uniquely divisible and hence is canonically a vector space
over `Q`.

**Proof.**  The kernel assertion is the transferred divisibility criterion.
For surjectivity, given `a in Zhat`, take at stage `m` its canonical integer
representative modulo `m!`; the resulting hyperinteger has residue `a`.
The group `*Z` is torsion-free.  If `delta in D` and `q>=1`, there is a unique
`eta in *Z` with `q eta=delta`.  For any `p`, write
`delta=pq zeta`; cancellation of `q` gives `eta=p zeta`, so `eta in D`.
Thus division by every standard integer stays inside `D` and is unique.  QED.

The factorial construction gives a concrete lift.  Let

```text
L=[L_m],
A_i=[a_i^(m)],
delta_i=alpha_i-A_i=L[b_i(m)].                          (5.4)
```

Then `delta_i in D`; with (3.6), all its pairwise differences are infinite.
For each fixed standard `q`, one also has

```text
beta_i(q)=(alpha_i-a_i(q))/q in *Z,
alpha_i=a_i(q)+q beta_i(q).                            (5.5)
```

When `q|q'`, `e=q'/q`, equations (3.2) become

```text
beta_i(q)=e beta_i(q')+c_i(q,q').                      (5.6)
```

For the coordinatewise ultrapower automorphism `U`, (5.5)--(5.6) say

```text
U^(alpha_i)=U^(a_i(q))(U^(beta_i(q)))^q,
U^(beta_i(q))=U^(c_i(q,q'))(U^(beta_i(q')))^e.         (5.7)
```

These are compatible roots twisted by the profinite cocycle `c_i`.

### 5.1 The fixed-diagonal obstruction

For a fixed `q`, `a_i(q)` is a standard integer.  Therefore

```text
U^(a_i(q)) Df_i = D(U^(a_i(q))f_i)                     (5.8)
```

is still a fixed diagonal observable, exactly as required in Theorem 2.1.
In contrast, the simultaneous lift `A_i` in (5.4) is normally unbounded, and

```text
U^(A_i)Df_i=[U^(a_i^(m))f_i]                           (5.9)
```

is a moving internal observable.  Although

```text
U^(alpha_i)Df_i=U^(delta_i)(U^(A_i)Df_i)               (5.10)
```

has an exactly divisible direction `delta_i`, its base observable has left
the diagonal constant copy.

There is one clean exceptional case.  A single standard exponent shift
removes the residue for all roots exactly when the profinite residue
`res(alpha_i)` is the image of some standard integer `b_i`.  Then

```text
alpha_i-b_i in D,
U^(alpha_i)Df_i=U^(alpha_i-b_i)D(U^(b_i)f_i),          (5.11)
```

and `alpha_i-b_i` has coherent roots of all degrees inside `D`.  The
existence of a nonproduct constant-diagonal cell even in this special case is
not excluded by present methods.  It is the divisible subcase of R-050's
constant-origin hyperpower gap.

### 5.2 Divisibility does not lower the rank

The group `D` is very large.  For every finite `d`, put

```text
H_j=[m! m^j],       0<=j<d.                            (5.12)
```

Every `H_j` lies in `D`.  If a fixed rational relation among the `H_j`
held, clearing denominators would give a nonzero integer polynomial in `m`
which vanished eventually.  Hence the `H_j` are `Q`-linearly independent,
and every nonzero rational combination is infinite.  Therefore

```text
tau:Q^d -> D,       tau(t_0,...,t_(d-1))=sum_j t_jH_j (5.13)
```

is an injective homomorphism.

Thus exact roots do not collapse a marked higher-rank geometry to one
standard ray.  All directions in (5.13) are still hyperinteger powers of one
internal generator, but every bounded rational diagram sees a faithful
`Q^d` lattice.

## 6. Finite-alphabet proper-independent laws

There is a complete classification of the one-cell laws, and it demonstrates
why residue compatibility alone cannot add entropy or channel rigidity.

Let `A_i` be finite alphabets and let `p_i` have full support.  Put
`p=product_i p_i`.  A coupling `lambda` of the `p_i` has every proper marginal
equal to the corresponding product if and only if

```text
dlambda/dp = 1+h,
h in tensor_(i<r)L^2_0(A_i,p_i),
1+h>=0 pointwise.                                      (6.1)
```

**Proof.**  The product-space Hoeffding decomposition is

```text
L^2(p)=direct_sum_(S subseteq [r])
       tensor_(i in S)L^2_0(p_i),                      (6.2)
```

with constants in the omitted coordinates.  If `w=dlambda/dp`, the proper
marginal conditions say `E_p(w-1|x_S)=0` for every proper `S`.  All Hoeffding
components except the full one vanish, giving (6.1).  The converse follows
by integrating `h` over any omitted coordinate.  Positivity is the only
remaining probability constraint.  QED.

The affine dimension is

```text
product_(i<r)(|supp(p_i)|-1).                           (6.3)
```

For fair binary signs this space is one-dimensional:

```text
P(Z=z)=2^(-r)(1+rho product_i z_i),       |rho|<=1.    (6.4)
```

It includes product law, noisy parity, and exact parity.  The corresponding
proper-private channel is

```text
P(Z_0=z_0 | Z_1=z_1,...,Z_(r-1)=z_(r-1))
 = (1/2)(1+rho product_i z_i).                         (6.5)
```

Averaging over any one input destroys the signal completely.

For a finite-valued bad observable, Theorem 2.1 reproduces the **same** joint
finite law for every `q`, with the shifted encoders `g_i^(q)`.  Hence all laws
in (6.1), including every `rho` in (6.4), pass the abstract compatible-root
test.  Compatibility does not attenuate the top Hoeffding tensor or force
entropy deficit to accumulate.

This is the maximal honest classification available here.  A stochastic
`q`th root of a square matrix is an entirely different notion.  The
coalition channel (6.5) is not canonically a square endomorphism, and the
off-diagonal construction supplies no semigroup law with respect to which it
could be rooted.

## 7. A mixing countable compatible-root extension

The most direct test of the proposed rigidity is to adjoin all roots.  Done
with phase suspensions, this destroys mixing.  Done by coinduction, it does
not.

Let

```text
C=Q/Z
```

and choose the section `sigma:C->Q` taking the representative in `[0,1)`.
On

```text
Y=X^C,       nu=mu^C                                   (7.1)
```

define, for `g in Q`,

```text
kappa(g,c)=sigma(c)+g-sigma(c+g) in Z,
(S_g x)_c=T^(kappa(g,c))x_(c+g).                       (7.2)
```

The cocycle identity

```text
kappa(g,c)+kappa(h,c+g)=kappa(g+h,c)                   (7.3)
```

gives an exact probability-preserving `Q`-action.  For every integer `n`,

```text
S_n=(T^n)^(x C),                                       (7.4)
```

so `S_(1/q)^q=S_1` for all `q>=1`, with all roots mutually compatible.

**Lemma 7.1.**  If `T` is mixing, every nonzero rational time map `S_g` is a
mixing transformation.  If `T` is mixing of order `k`, so is every `S_g`.

**Proof.**  Write `g=a/b` in lowest terms, `b>0`.  Then

```text
S_g^b=S_a=(T^a)^(x C).                                 (7.5)
```

The countable product in (7.5) is mixing: prove this first for pure cylinders
on finitely many coordinates and use density.  The same argument preserves
each fixed higher mixing order.  A transformation is mixing of order `k` if
and only if a nonzero power is, by Theorem 2.1, so `S_g` has the asserted
property.  QED.

The extension retains the bad correlation exactly.  Let

```text
F_i(x)=f_i(x_0).                                       (7.6)
```

For integers `n_i`, (7.4) gives

```text
int_Y product_i F_i o S_1^(n_i) dnu
 = int_X product_i f_i o T^(n_i) dmu.                  (7.7)
```

Thus `S_1` has the same least failed order as `T`.  The root `S_(1/q)` has
the same bad correlation at the separated times `q n_i(m)`.  More generally,
for `g=a/b!=0`, first apply Theorem 2.1 to `T^a`, then multiply the compressed
times by `b`; this proves that every `S_g` has the same least failed order.

This construction is countable and standard whenever `X` is standard.  It
also has a concrete factorial-root filtration.  For `L_j=j!`, let

```text
C_j=(1/L_j Z)/Z subset C,       Y_j=X^(C_j).            (7.8)
```

The spaces `Y_j` increase through coordinate factors to `Y`.  On `Y_j`,
`S_(1/L_j)` is exactly the mixing product-coordinate cyclic root

```text
(x_0,...,x_(L_j-1))
 -> (x_1,...,x_(L_j-1),T x_0),                         (7.9)
```

up to the harmless orientation of the coordinate listing.  If `L_j|L_l`,

```text
S_(1/L_l)^(L_l/L_j)=S_(1/L_j).                         (7.10)
```

Cylinder density, not a uniform inverse-limit theorem, proves mixing on the
full countable product.  The coordinate `0` is present at every level, so
(7.7) retains the bad correlation at every stage and in the limit.

For contrast, the phase root on `X x Z/qZ` has a visible cyclic rotation
factor and is not mixing.  An inverse limit of such phase roots retains an
odometer compact factor.  The product/coinduced root (7.2) removes that phase
factor by using independent coordinates, and shows that a countable mixing
root extension is not itself a contradiction.

## 8. Algebraic and cyclic adversaries

### 8.1 A mixing algebraic `Q^2` Ledrappier action

Start with the ordinary Ledrappier `H=Z^2` action `alpha` dual to

```text
M_0=F_2[u^(+-1),v^(+-1)]/(1+u+v).                     (8.1)
```

It is mixing.  Indeed, equality of two distinct translated character
correlations would give binomial torsion in `M_0`; the quotient is a domain
and contains no nonzero binomial relation.  The latter can be checked by
substituting `v=1+u`: for `(a,b)!=0`, the Laurent function
`u^a(1+u)^b` is not one, by its valuations at `u=0` and `u=1`.

Frobenius nevertheless gives

```text
1+u^(2^m)+v^(2^m)=0 in M_0.                            (8.2)
```

The three associated fair sign characters are pairwise independent and
their product is identically one.  Their directions are pairwise escaping,
so `alpha` is not threefold mixing.

Now coinduce `alpha` from `H=Z^2` to `G=Q^2`.  On the compact abelian group

```text
Y_L=X_L^(G/H)                                          (8.3)
```

use the same section/cocycle formula as (7.2), with its integer cocycle
replaced by an `H`-valued cocycle.  This is an algebraic `G`-action.  It is
mixing as a group action.  For cylinder functions, if the translated finite
sets of `G/H` coordinates are disjoint, the correlation factors exactly.  If
they overlap along an escaping sequence, pass to one of finitely many
overlap cosets; the remaining `H` displacement escapes, and mixing of the
finite Cartesian power of `alpha` gives the product limit.

Integer directions act coordinatewise, so the coordinate-zero copy retains
the bad triangles (8.2).  Because `G` is divisible, every direction has
compatible roots of all degrees.  This gives a mixing algebraic `Q^2` action
with no nontrivial compact factor and with a proper-independent bad cell.

It is not a counterexample for one standard `Z` transformation.  The bad
triangle uses two rationally independent marked directions.  Its role is to
show that passing from the one-generator origin to an abstract divisible
marked action loses decisive information.

### 8.2 Embedding the marked lattice in one hyperinteger line

Equation (5.13) embeds this entire rational marked group into `*Z`.  Thus
even the sentence

```text
every marked direction is a hyperpower of one U                         (8.4)
```

does not distinguish the Ledrappier geometry at any fixed rational
coefficient scale.  What is missing is a realization on the **diagonal
constant copy** in the ultrapower of one fixed mixing `Z` system.  An index
embedding does not provide such a realization.

### 8.3 Marked cyclic approximations

At finite stage `m`, substitute

```text
u_j -> z^(m! m^j)                                      (8.5)
```

in a marked Laurent relation.  Every rational denominator up to `m` is then
cleared, and any prescribed bounded rational diagram embeds in the cyclic
line once the ambient period is chosen sufficiently large.  The resulting
one-dimensional finite-field module has exact proper-independent circuits
and a binomial/periodic consequence, but the period and multiplier escape.

These are the factorially divisible version of R-050's finite trace/LFSR
stress models.  The finite systems are periodic rather than mixing.  Their
standard bounded windows can converge to a Bernoulli process while the marked
hyperinteger circuit survives, because the system or the coding observable
moves with `m`.  They establish no bad correlation for the diagonal copy of
one fixed standard mixing transformation.

Finite root identities and constant-origin roots must therefore be kept
separate:

```text
finite stage:   exact roots + exact circuit + moving period/coding;
fixed q:        standard residue shift + fixed observables for T^q;
all q at once:  exact divisible part + generally moving residue lift;
target origin:  one fixed T + one fixed diagonal observable family.       (8.6)
```

## 9. Entropy, spectrum, and compact factors

The preceding ledgers support only negative conclusions about generic
rigidity shortcuts.

1. **Entropy.**  Coordinate shifts in (4.2) are measure isomorphisms, so all
   finite-cell entropies and the top entropy defect are unchanged.  For
   finite entropy, `h(T^q)=|q|h(T)` is fully compatible with Theorem 2.1.
   In the coinduced extension, `S_1` has zero entropy when `T` has zero
   entropy and infinite entropy when `0<h(T)` because it is a countable
   product.  Neither case contradicts roots.

2. **Spectrum.**  Formula (4.6) gives unitary orbit equivalence, not spectral
   decay.  Coherent roots of unitaries exist abundantly, and the regular
   representation of the divisible group `Q` has continuous spectrum.
   Divisibility does not create eigenfunctions.

3. **Compact factors.**  Every nonzero time map in the coinduced action is
   mixing, and the algebraic `Q^2` example is a mixing group action.  Hence
   neither has a nontrivial compact factor.  A compact factor appears only in
   the deliberately bad phase-suspension root tower.

4. **Markov divisibility.**  The only forced operator relation is the
   left/right unitary formula (4.6).  A positive channel root, an embeddable
   stochastic semigroup, or a relatively independent joining root would be
   additional structure.

Thus power compression is an invariance principle for the obstruction, not
an amplifier of it.

## 10. Comparison with R-050 and exact gap strength

R-050 already retains a least-order configuration as hyperinteger powers of
one standard generator, proves that bounded standard diagrams may see a free
higher-rank action, and isolates the missing constant-system
error-versus-certificate estimate.  It also gives finite cyclic trace models
whose standard-time factor is Bernoulli while the internal bad circuit
survives.

The present branch adds four exact points.

1. Least failed mixing order is invariant under **every** nonzero standard
   power, with the explicit fixed-observable formula (2.3)--(2.4).
2. One factorial diagonal makes all these failures simultaneous and produces
   the coherent profinite cocycle (3.2)--(3.5).
3. The ultrapower arithmetic is the exact sequence (0.1); its kernel is a
   large rational vector space, but removing a general residue moves the
   diagonal copy.
4. The coinduced countable `Q`-root extension remains mixing and retains the
   bad correlation, so adjoining compatible roots cannot itself create a
   contradiction.

None of these points supplies R-050's missing bounded standard consequence.
There are two possible reopening hypotheses, both theorem-strength.

* Prove that a compatible root family coming specifically from the fixed
  diagonal copy has a standard lift of its profinite residue, or prove a
  uniform compactness estimate which makes the moving lift (5.9) harmless.
* In the standard-residue case, prove that a proper-independent cell on
  `Q`-divisible hyperdirections of one fixed mixing generator has a bounded
  standard two-coordinate consequence.

The first would standardize all roots simultaneously.  The second directly
excludes the divisible subcase of the original bad sequence.  Factorial
thinning supplies neither.  An assertion phrased only for abstract compatible
joinings is false by Section 4; an assertion phrased for abstract divisible
actions is defeated by Section 8.

Accordingly the gap is not a missing compactness formality.  It is the same
constant-diagonal, one-standard-system origin gap as R-050, now sharpened by
the profinite residue twist.

## 11. Negative-time, all-`r`, and objection audit

1. **Negative original times.**  Every residue is Euclidean in
   `{0,...,|q|-1}`.  Formulas (2.2)--(2.5) remain valid without ordering or
   positivity.

2. **Negative powers.**  The sign in `ell_i=sign(q)k_i` is necessary.
   Omitting it proves the claim only for positive powers.

3. **Common normalization.**  Subtracting `n_0(m)` from every role is a
   common change of integration variable and preserves all correlations.  It
   gives `a_0(q)=0`, but it does not make the other profinite residues zero.

4. **All finite orders.**  The power equivalence holds for every finite
   `k`.  Least-order applications have `r>=3` only because ordinary mixing
   already settles order two.  No parity, binary, or `r=3` assumption enters
   Sections 2--5 and 7.

5. **Whole-sequence convergence.**  Constant residues are obtained after a
   subsequence.  To prove the equivalence of mixing orders, a hypothetical
   bad subsequence is enough.  No uniform mixing rate over residue classes is
   assumed.

6. **All `q` versus one moving `q_m`.**  Lemma 3.1 controls every fixed
   standard `q`.  The varying `L_m` statement (3.8) has moving transformations
   and moving observables and cannot be substituted into qualitative mixing.

7. **Profinite residue is not a standard integer.**  The diagonal embedding
   `Z->Zhat` is not onto.  Treating `A_i` in (5.4) as a standard shift is the
   central invalid step.

8. **Roots of directions are not roots of channels.**  Equations (5.7) live
   in the abelian hyperpower group.  Equation (4.6) is the complete channel
   consequence; composition powers do not follow.

9. **A root extension changes the system.**  Section 7 is a valid mixing
   extension and preserves the obstruction as a factor.  It proves that root
   existence has no contradiction, not that the original `T` possesses
   roots on its own space.

10. **Higher-rank algebraic examples.**  Section 8 deliberately drops the
    fixed standard `Z` origin.  Embedding its index group in `*Z` restores
    only an internal label, not diagonal standardness.

11. **No hidden entropy or compactness conclusion.**  Mixing root actions,
    zero-entropy possibilities, and the full finite-alphabet family (6.1)
    survive every formal compatibility identity proved here.

The branch is therefore complete as an arithmetic and extension audit and
blocked as a route to order reduction.
