# R-035: hierarchical cube certificates and iterated mixing

The soft-cycle obstruction in R-020 is that nonzero means of individual
error signs do not control the mean of their product.  There is one exact
way to force such control from ordinary twofold mixing: arrange the error
translations as a cube and choose its directions successively, after all
earlier directions and observables have been fixed.  The cube expectation
then converges iteratively to a power of the one-edge mean.

This note proves that analytic lemma and characterizes the scalar Laurent
polynomials which can have a binomial certificate with a cube coefficient.
The algebra is highly restrictive.  Non-self-reciprocal trinomials admit no
such coefficient at all.  Even in the arithmetic-progression case, where a
one-dimensional cube certificate exists, its first direction is forced by
the bad shape and cannot be selected after the moving observable's mixing
threshold.  Thus the proposed hierarchy is a valid conditional mechanism,
but the algebra and the mixing quantifiers do not automatically align.

## 1. The exact iterated cube lemma

Let `T` be twofold mixing and let `E in L^infinity(X)` be a fixed real
observable.  For integers `h_1,...,h_j`, define

```text
Cube_j(E;h_1,...,h_j)
 =product_(epsilon in {0,1}^j)
     U^(sum_l epsilon_l h_l) E.                       (1)
```

**Lemma 1.1 (nested cube factorization).**  If `rho=integral E dmu`, then

```text
lim_(|h_1|->infinity) lim_(|h_2|->infinity) ...
 lim_(|h_j|->infinity)
 integral Cube_j(E;h_1,...,h_j) dmu
 =rho^(2^j),                                          (2)
```

where each later limit is taken after all earlier directions are fixed.
Equivalently, for every `eta>0`, one may choose `h_1`, then choose `h_2`
depending on `E,h_1`, and so on, so that

```text
|integral Cube_j-rho^(2^j)|<eta.                      (3)
```

The directions may simultaneously be required to satisfy

```text
|h_l|>2 sum_(i<l)|h_i|+R_l                            (4)
```

for any prescribed finite lower bounds `R_l`.

**Proof.**  Once `h_1,...,h_(j-1)` are fixed, put

```text
C=Cube_(j-1)(E;h_1,...,h_(j-1)).
```

Then exactly

```text
Cube_j=C U^(h_j)C.                                    (5)
```

Twofold mixing sends its integral to `(integral C)^2` as
`|h_j|->infinity`.  Induction gives (2).  At every step a mixing threshold
may be enlarged to impose (4).  QED.

Here twofold mixing for bounded functions is the standard finite-simple-
function consequence of the set formulation; the approximation error is
uniform in the translate because `U` is an isometry on every `L^p`.

Condition (4) makes all `2^j` subset sums distinct.  This is not needed for
the analytic identity (5), but it is needed when the vertices are to be the
distinct translated checks represented by a polynomial cube.

The order of limits is essential.  If `E=E_m` moves with `m`, the threshold
for `h_1` may grow arbitrarily with `m`, and every later threshold also
depends on the already selected directions.  The assertion

```text
|h_(l,m)|->infinity for every l                       (6)
```

does not imply the diagonal version of (2).

## 2. Binary error polynomials

Let `X_t in {-1,1}` be a stationary sign process.  For

```text
p(u)=sum_a p_a u^a in F_2[u,u^(-1)],
```

define the translated check

```text
E_p(t)=product_(a:p_a=1) X_(t+a).                     (7)
```

For Laurent polynomials `p,q`, the sign identity `X_t^2=1` gives

```text
product_(s:q_s=1) E_p(t+s)=E_(pq)(t).                 (8)
```

If

```text
q_H(u)=product_(l=1)^j(1+u^(h_l)),                    (9)
```

and the subset sums are distinct, (8) is exactly

```text
E_(p q_H)(t)
 =product_(epsilon in {0,1}^j)
    E_p(t+sum_l epsilon_l h_l).                       (10)
```

Consequently a certificate

```text
p(u)q_H(u)=1+u^D                                     (11)
```

turns the cube into the endpoint product

```text
X_tX_(t+D).                                           (12)
```

Combining Lemma 1.1 with (11) gives a genuine conditional contradiction.

**Proposition 2.1 (hierarchical-certificate criterion).**  Suppose a fixed
stationary fair sign process has moving shape polynomials `p_m` with

```text
|integral E_(p_m)|>=rho_0>0.                          (13)
```

Assume that for every `m` there is a solution of (11) with cube dimension
at most a fixed `J`, `|D_m|->infinity`, and enough algebraic freedom to
choose its directions successively after the thresholds in Lemma 1.1.
Then twofold mixing is impossible.

**Proof.**  Choose the directions so the endpoint expectation differs from
`rho_m^(2^j)` by less than half of `rho_0^(2^J)`.  Since `j<=J`, its modulus
is bounded below by a fixed positive constant.  Equation (12) contradicts
mixing, which sends `E X_0X_(D_m)` to zero for a fair sign.  QED.

For a biased sign, the same statement holds if the forced cube limit stays
a fixed distance from `(E X_0)^2`.  If the number of cube directions tends
to infinity and `rho_0<1`, the lower bound `rho_0^(2^j)` itself can vanish;
bounded dimension or an additional quantitative hypothesis is necessary.

## 3. Factor valuations of products of binomials

Write

```text
B_n(u)=1+u^n.
```

After a monomial rebase, suppose `p in F_2[u]` is monic with `p(0)=1`.
For an irreducible factor `f`, let `o(f)` be the multiplicative order of a
root of `f`.  It is odd.  If

```text
n=2^s l,       l odd,
```

then

```text
v_f(B_n)=2^s 1_(o(f) divides l).                      (14)
```

Indeed, `B_n=B_l^(2^s)` in characteristic two, and `B_l` is square-free;
`f` divides it exactly when the root order divides `l`.

Equation (14) immediately gives two obstructions.

1. Every product of binomials has equal valuations on all irreducibles with
   the same root order.
2. A product of binomials is self-reciprocal up to a monomial; in particular
   reciprocal irreducibles occur with equal multiplicity.

Both properties pass to a quotient `p=B_D/q` when `q` is also a product of
binomials.  Thus they are necessary for (11).

There is also a complete valuation characterization.  Fix an odd `L`
divisible by every root order occurring in `p`.  Suppose first that

```text
v_f(p)=e_(o(f))                                       (15)
```

depends only on the order.  On the divisor lattice of `L`, define the
unique integers `b_l` by

```text
e_o=sum_(l:o divides l divides L)b_l,

b_l=sum_(d:l divides d divides L) Mobius(d/l)e_d.     (16)
```

Equality of irreducible valuations is equivalent to the rational binomial
identity

```text
p=product_(l divides L) B_l^(b_l).                    (17)
```

Negative exponents in (17) cancel because `p` is a polynomial.

**Theorem 3.1 (single-shape cube-certificate criterion for a fixed odd
target part).**  Fix `S>=0`.  There are positive integers
`D=2^S L` and `h_1,...,h_j` such that

```text
p product_j B_(h_j)=B_D                              (18)
```

if and only if:

1. (15) holds; and
2. the coefficients in (16) satisfy

   ```text
   b_l<=0 for l!=L,       b_L<=2^S.                  (19)
   ```

When these conditions hold, put

```text
c_l=2^S 1_(l=L)-b_l>=0.                               (20)
```

Then the coefficient in (18) is uniquely, at the level of binomial
valuations,

```text
q=product_(l divides L)B_l^(c_l).                     (21)
```

Writing every `c_l` in binary and using

```text
B_l^(2^t)=B_(2^t l)                                  (22)
```

expresses `q` as a genuine product of distinct binomials, hence as a cube
coefficient.

**Proof.**  Formula (14) says that multiplication by binomials adds a
nonnegative integer combination of the divisor-incidence vectors
`1_(o divides l)`.  Möbius inversion gives the unique coordinates (16).
The target `B_(2^S L)=B_L^(2^S)` has binomial-basis vector zero off `L` and
`2^S` at `L`.  Subtracting the vector `(b_l)` of `p` gives (20), which is a
product of binomials exactly when every coordinate is nonnegative.  Binary
expansion proves the last assertion.  QED.

Negative cube directions do not add solutions: `B_(-h)=u^(-h)B_h`, so
replacing `h` by `|h|` merely rebases the two endpoint monomials.

Allowing a larger odd part `L'` changes both the target and the Möbius
coordinates and must be checked anew.  In particular, a solution for odd
part `L` need not extend to `L'`: for `p=B_1`, the target `B_1` is already a
solution, whereas for `L'=3` the coordinates are `b_1=1,b_3=0`, violating
(19), and `B_3/B_1=1+u+u^2` is not a product of binomials.  Conversely,
Theorem 3.1 is complete for each fixed `L'`; existence with arbitrary target
odd part means taking the disjunction of its finite tests over odd multiples
of all root orders.  No enlargement of `L` is silently licensed.

## 4. Reciprocal obstruction and trinomials

For a normalized degree-`b` polynomial, write

```text
p^*(u)=u^b p(u^(-1)).                                 (23)
```

If (18) holds, then `p=p^*`: both the target and cube coefficient are
self-reciprocal, and cancellation in the integral domain leaves `p=p^*`.
For

```text
p=1+u^a+u^b,       0<a<b,                            (24)
```

self-reciprocity is equivalent to

```text
a=b-a,       or b=2a.                                 (25)
```

Thus every non-arithmetic-progression trinomial fails the cube-certificate
criterion before any mixing estimate is attempted.

Together with (28), this proves the exact trinomial classification: after a
monomial rebase, `1+u^a+u^b` has a single-shape product-of-binomials
certificate to a binomial if and only if `b=2a`.

An explicit example is

```text
p=1+u+u^3.                                            (26)
```

It is irreducible, its reciprocal is `1+u^2+u^3`, and

```text
1+u^7=(1+u)(1+u+u^3)(1+u^2+u^3).                    (27)
```

Hence the ordinary R-020 binomial certificate exists, but its quotient by
`p` has unequal valuations on the reciprocal order-seven factors and cannot
be a product of binomials.  This is a concrete soft-cycle certificate with
no cube decomposition.

For the exceptional arithmetic-progression trinomial,

```text
p_a=1+u^a+u^(2a),
B_a p_a=B_(3a).                                       (28)
```

The one-dimensional cube direction is forced to be `h_1=a`.  More
generally,

```text
B_(2^S 3a)/p_a
 =B_a B_(3a)^(2^S-1)
 =B_a product_(t=0)^(S-1)B_(2^t 3a).                 (29)
```

The later directions in (29) grow dyadically, but the first direction `a`
is unavoidable by the uniqueness of the Möbius coordinates in Theorem 3.1.
When `a=a_m` and the check observable itself depends on
`m`, the fact `a_m->infinity` does not say that `a_m` exceeds the mixing
threshold of that moving check.  The four-bit cancellation model from
R-020 realizes exactly this failure: two soft checks at the algebraically
forced displacement can have nonzero individual means and zero product
mean.

### 4.1 A disjoint-support obstruction to genuinely hierarchical cubes

There is a stronger obstruction than the forced first direction.  It rules
out any single-shape certificate whose cube vertices really can be selected
successively beyond arbitrary lower bounds.

**Lemma 4.1 (separated translates cannot cancel).**  Let `p` be a nonzero
Laurent polynomial with finite support `S`, and put

```text
w=max S-min S.
```

Let `V` be a finite set of integers with

```text
|v-v'|>w whenever v!=v'.                             (30)
```

Then the supports `S+v`, `v in V`, are pairwise disjoint.  Consequently

```text
|supp(p sum_(v in V)u^v)|=|S||V|.                   (31)
```

In particular, if `|S|>=3`, the left side cannot be a binomial.

**Proof.**  An intersection would give `s+v=s'+v'`, hence
`|v-v'|=|s-s'|<=w`.  Disjointness prevents every coefficient cancellation,
and (31) follows.  QED.

If the cube directions are oriented so that

```text
h_1>w,   h_l>2 sum_(i<l)h_i  for l>=2,               (32)
```

all distinct subset sums are more than `w` apart.  Lemma 4.1 therefore
shows that

```text
p product_l(1+u^(h_l))
```

is not a binomial for every `p` having at least three terms.  Since the
adaptive use of Lemma 1.1 permits imposing `h_1>w` and then (32), a
cofinal hierarchical solution tree of (11) is algebraically impossible for
every non-binomial shape.  This remains true when `p=p_m` moves: at the
stage where `m` is fixed, its finite width `w_m` is already known and may be
included in the first prescribed lower bound.

Thus Proposition 2.1 is not merely unproved for the trinomials produced by
the soft-cycle argument.  Its required adaptive algebraic freedom is
incompatible with any such three-term shape.

## 5. Reciprocal pairs, several shapes, and typed observables

The reciprocal obstruction applies only to a single multiplicative
coefficient.  Sums in a multi-shape ideal can cancel it algebraically.  For
the trinomial (24),

```text
p+p^*=u^a+u^(b-a),                                    (33)
```

a Laurent binomial after rebasing.  Thus, if both the original and
reciprocal error checks were available, multiplying the two aligned errors
would give an endpoint pair identity.

This does not solve the soft problem.  Nonzero means of the two checks do
not control the mean of their aligned product.  Translating one check by a
new large `H` would let mixing factor their means, but changes (33) to

```text
p+u^H p^*,                                            (34)
```

which is generically not a binomial.  Moreover, a defect for `p` does not
automatically give the forward-time reciprocal defect: reflection replaces
`T` by `T^(-1)` and reverses the observable types, rather than merely
translating the same check.

For several scalar check types `p_i`, an exact hierarchical sufficient
certificate would have the form

```text
sum_i u^(g_i) q_(H_i) p_i=1+u^D,                      (35)
```

where each `q_(H_i)` is a cube coefficient, its directions are selectable
in the nested order of Lemma 1.1, and the packet translations `g_i` are
also selectable successively so mixing factors the packet products.  Then
the endpoint expectation is an iterated product of powers of the individual
error means.  An arbitrary Bezout representation in the ideal
`(p_1,...,p_s)` does not have these selection properties.

If different sites of a check carry genuinely different observables, the
correct algebra is not a scalar ideal.  Introduce one module basis vector
`e_alpha` per observable type and encode a check by

```text
v(u)=sum_(alpha,a) v_(alpha,a)u^a e_alpha.             (36)
```

Translated products of involutive sign observables add such vectors over
`F_2`.  A two-site endpoint is a module vector with two monomials.  With
only one check whose components
occupy distinct types, multiplication by a scalar cube duplicates every
component and cannot cancel different types against one another.  Multiple
typed checks require an explicit submodule syzygy.  Applying a scalar gcd
or reciprocal argument after forgetting the types is invalid.

There is an exact multi-shape version of Lemma 4.1.  Expand all cube
coefficients in (35), cancel duplicate translated copies with the same
label, normalize every `p_i` so that `min supp p_i=0` (absorbing the
monomial into its base), and let `V_i` be the remaining base positions
carrying shape `p_i`.
If every two remaining bases (also across different labels) are separated
by more than

```text
W=max_i diam(supp p_i),
```

then all translated supports are disjoint.  Their sum has exactly
`sum_i |V_i||supp p_i|` terms, so it cannot be a binomial when every
available shape has at least three terms.  Hence a multi-packet certificate
must retain an algebraically forced close encounter between original check
copies.  Ordinary mixing cannot factor that close encounter merely because
the other packet parameters are large.

For completeness, unrestricted scalar ideal membership itself supplies no
escape.  If `g=gcd(p_1,...,p_s)` has nonzero constant term, every root of
`g` lies in a finite multiplicative group, and a sufficiently large power
of two supplies all root multiplicities.  Thus `g` divides `B_N` for some
`N`; Bezout gives

```text
sum_i a_i p_i=g,
sum_i (a_i B_N/g)p_i=B_N.                             (37)
```

Expanding each coefficient into monomials decomposes (37) into translated
zero-dimensional cube packets.  This proves that the nontrivial issue is
not existence of an ordinary or formally cube-decomposed ideal
certificate.  It is the demand that all translations needed to factor
their moving error means remain freely and successively separable while the
cancellations in (37) are preserved.

## 6. Iterated limits versus a diagonal bad sequence

The valid selection order is

```text
fix m and E_m;
choose h_(1,m) beyond the mixing threshold of E_m;
choose h_(2,m) beyond the threshold of Cube_1(E_m);
...
only then move to m+1.                                (38)
```

A diagonal sequence chosen by this recursion satisfies the cube estimate;
this is a legitimate repeated use of ordinary mixing.  But an algebraic
certificate usually prescribes a finite set of directions before any
mixing threshold is known.  Showing that every prescribed direction tends
to infinity establishes only

```text
for every fixed observable E, correlations at that direction vanish,
```

whereas (38) needs the assertion for the moving `E_m`.

Conversely, choosing the directions by (38) first does not ensure that the
polynomial identity (11) or (35) holds.  A successful route needs a
cofinal family of algebraic solutions with enough free parameters that each
new parameter can be selected after the preceding mixing threshold.  The
factor-valuation theorem shows that single-shape solutions are often absent
and, when present, have rigid dyadic directions; Lemma 4.1 rules out the
fully cofinal version for every non-binomial shape.  No exchange of the
algebraic and mixing choices is automatic.

None of the parameters presently known from off-diagonal origin is an
adaptive parameter of the required kind.  A common monomial rebase moves
all copies together and changes no relative displacement.  Enlarging the
annihilating target or applying Frobenius appends dyadic factors but retains
the forced early factors.  Passing to the reciprocal shape is not justified
by a one-sided defect.  Finally, subsequence extraction chooses among the
already prescribed bad configurations; it does not allow a direction to be
chosen after seeing the mixing threshold of its moving check.

## 7. Exact outcome

The hierarchical cube mechanism is mathematically valid and would bypass
the arbitrary soft-error cancellation if a bounded-dimensional adaptive
certificate existed.  The exact disjoint-support audit shows that no such
fully adaptive single- or globally separated multi-packet certificate can
be built from non-binomial finite shapes.  Proposition 2.1 therefore remains
only a conditional analytic statement, not a parameter supplied by
off-diagonal origin.

The algebraic audit gives four independent obstructions:

1. non-self-reciprocal factors, such as `1+u+u^3`, forbid every
   single-shape cube coefficient;
2. equal-order factor valuations and the Möbius inequalities (19) rule out
   further self-reciprocal polynomials; and
3. admissible arithmetic-progression certificates retain a forced early
   direction tied to the moving shape, so nested mixing cannot be invoked
   from divergence alone; and
4. if every direction and packet displacement really is chosen
   hierarchically beyond the fixed support widths, the supports are
   disjoint and no cancellation to two endpoints is algebraically possible.

Multi-shape and typed-module syzygies can evade the first scalar obstruction
only by reintroducing an aligned product of moving error checks whose mean
is uncontrolled.  No hierarchical certificate with the required adaptive
freedom has been derived from an arbitrary separated bad shape.
