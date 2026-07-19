# R-049 — nonlinear correlation distillation

## 1. Scope and normalization

Assume that `r` is the least failed order.  After passing to a subsequence,
the separated off-diagonal graph joinings converge to a joining `lambda` on
`X^r` whose every proper marginal is product.  Failure can then be witnessed
by bounded centered real functions `f_i`:

```text
delta = int product_i f_i(x_i) d lambda != 0.             (1.1)
```

Indeed, expand a failed rectangle after replacing each indicator by its
mean plus its centered part.  Every proper term has the product value, so
only the term containing all `r` centered indicators remains.  Flip one
`f_i` if necessary and put

```text
a_i=f_i/||f_i||_infinity,       c=int product_i a_i d lambda in (0,1].
                                                                    (1.2)
```

The nontrivial case is nonatomic.  A mixing system is ergodic; if an
ergodic probability automorphism has an atom, it is a finite cyclic system,
and such a system is mixing only when it consists of one point.  The latter
cannot have (1.1).  We may therefore fix a uniform `[0,1]` observable on
`X`.

All constructions below use the original tuple without ordering its times.
A common translation of a tuple changes none of its pairwise differences,
and translated copies of a tuple allow negative centers and negative
endpoints.  Every final use of mixing is through an absolute endpoint lag.

## 2. Exact canonical noisy-parity reductions

### 2.1 Deterministic Walsh reduction on the original system

The Cartesian randomization in Section 2.2 is convenient when one wants to
preserve the numerical correlation of specified real witnesses.  It is not
needed merely to obtain a canonical noisy-parity law.

**Lemma 2.1 (fixed deterministic sign witnesses).**  Under (1.1), there are
fixed centered signs `chi_i:X->{-1,1}` and, after passage to a subsequence
and possibly replacing one sign by its negative, a number `c_0>0` such that

```text
lim_m int product_i U^(n_i(m)) chi_i dmu=c_0,            (2.0a)
```

while every nonempty proper subproduct tends to zero.  The limiting joint
law of these `r` signs is therefore exactly

```text
2^(-r)(1+c_0 product_i s_i).                             (2.0b)
```

**Proof.**  Identify the nonatomic probability algebra with the Lebesgue
probability algebra and let `D_k` be increasing equiprobable dyadic finite
sigma-algebras which generate it.  For the bounded centered witnesses in
(1.1), choose `k` so large that `g_i=E[f_i|D_k]` approximate the `f_i` in
`L^1` closely enough that their full correlation under `lambda` remains
nonzero.  This approximation is uniform over every coupling with coordinate
marginals `mu`: telescope the product, use the uniform bounds, and use that
the `j`th coordinate marginal is `mu`.  Each `g_i` is still centered.

Label the `2^k` equal atoms by `F_2^k`.  The nontrivial Walsh characters are
centered signs and form a basis of the mean-zero functions on `D_k`, so each
`g_i` is a finite linear combination of them.  Expand the nonzero full
correlation.  Some tuple of nontrivial characters has nonzero full
correlation; fix it, pass to a convergent subsequence, and flip one character
to make the limit positive.  Every proper character product tends to the
product of its zero means because every proper marginal of `lambda` is
product.  Fourier inversion on `{+1,-1}^r` gives (2.0b). `square`

Thus the exact parity/Laurent cancellation ledgers apply to the universal
least-order problem using fixed observables of the original transformation.
The lemma does not make `c_0` close to one.

### 2.2 Randomized rounding in one fixed Cartesian power

This second reduction is useful because it loses no quantifier and uses only a
fixed finite Cartesian power.

Take the one fixed product system

```text
Y=X^(r+1),       S=T^(x(r+1)),
```

with coordinates `(x^(0),x^(1),...,x^(r))`: coordinate `0` is the signal
copy and coordinate `i` is the private randomizer for site `i`.  Fix once
and for all one measurable uniform observable `U:X->[0,1]`, and define the
single fixed observable on `Y`

```text
sigma_i(x^(0),...,x^(r))
 = 1   if U(x^(i)) <= (1+a_i(x^(0)))/2,
 =-1   otherwise.                                        (2.1)
```

Thus `sigma_i` does not depend on the tuple index or on its time.  At site
`i` it is simply evaluated as `sigma_i o S^(n_i)`.  Conditional on the
signal coordinate it has mean `a_i`.  Crucially, a product containing the
different sites uses private factor `i` only in `sigma_i`; no second time
observation of that private factor occurs.  The calculation uses exact
independence of the distinct Cartesian factors, not independence of
`U,U o T^n` inside one dynamical copy.  Consequently, along the bad tuple,

```text
lim E product_(i in J) sigma_i
   = int product_(i in J) a_i d lambda
   = 0                         (empty != J proper subset [r]),
lim E product_(i=1)^r sigma_i = c.                        (2.2)
```

The limiting law is therefore exactly

```text
P(s_1,...,s_r)=2^(-r)(1+c product_i s_i),                 (2.3)
```

because the Fourier coefficients of a law on `{+1,-1}^r` determine it.
Thus an arbitrary least-order defect produces, in a fixed product system,
an unbiased noisy parity bit with error probability

```text
p=(1-c)/2<1/2.                                            (2.4)
```

Taking `d` independent copies of this whole construction gives, still in a
fixed finite product system, vectors `X_i in G=F_2^d` with limiting law

```text
X_1,...,X_(r-1) independent uniform,
X_r=X_1+...+X_(r-1)+Z,
Z=(Z_1,...,Z_d),       Z_j iid Bernoulli(p).               (2.5)
```

Finite Cartesian powers of a mixing automorphism are mixing: the assertion
is immediate on measurable rectangles and extends by the monotone-class
theorem.  Hence a two-point contradiction in any fixed product power would
be a contradiction to the original hypothesis.

## 3. Local nonlinear maps cannot amplify the parity correlation

Let `g_i:G->{R}` be centered.  Write `chi_S(x)=(-1)^(sum_(j in S)x_j)`
and let `hat g_i(S)` be the Fourier coefficient with respect to uniform
measure.  The density in (2.5), relative to product uniform measure, is

```text
product_(j=1)^d (1+c product_(i=1)^r (-1)^(X_(i,j)))
=sum_(S subset [d]) c^|S| product_i chi_S(X_i).           (3.1)
```

It follows exactly that

```text
E product_i g_i(X_i)
 =sum_(empty != S subset [d]) c^|S| product_i hat g_i(S). (3.2)
```

Generalized Holder and `||v||_r<=||v||_2` give

```text
|E product_i g_i(X_i)|
 <= c sum_S product_i |hat g_i(S)|
 <= c product_i (sum_S |hat g_i(S)|^r)^(1/r)
 <= c product_i ||g_i||_2.                               (3.3)
```

The bound is sharp, by taking dictators in the same product coordinate.
It covers arbitrary Boolean thresholding and arbitrary real local
postprocessing at the individual sites.  In particular, neither majority,
polarization without side information, nor a nonlinear relabelling at each
site turns the `r`-way correlation into a stronger local correlation.

There is also a bipartite explanation.  Across the split
`(X_1,...,X_(r-1)) | X_r`, the maximal correlation is `c`: all information
relevant to `X_r` is the parity of the first block followed by a BSC of
bias `c`.  Maximal correlation tensorizes.  Hence no fixed number of
independent samples permits the two sides, without communication or joint
side information, to extract a balanced common bit with error tending to
zero.

## 4. What centralized hypothesis testing really buys

Unlike sitewise postprocessing, an `r`-site likelihood test does amplify.
The likelihood ratio in (3.1) depends only on the syndrome

```text
z=X_1+...+X_r.
```

Fix `p<tau<1/2` and accept the local check when

```text
B_(d,tau)={z: wt(z)<=tau d}.                              (4.1)
```

Under the defective law and product law respectively,

```text
epsilon_d=P(Bin(d,p)>tau d)
 <= exp(-d D(tau||p)),
beta_d=2^(-d)|B_(d,tau)|
 <= exp(-d (log 2-H(tau))).                              (4.2)
```

Thus the defective check is accepted with probability at least
`1-epsilon_d`, while an independent `r`-tuple is accepted with probability
at most `beta_d`; both errors can be made arbitrarily small using one fixed
but sufficiently large `d`.  This is a genuine cross-copy nonlinear gain,
not merely a relabelling of the zero vector.

The following transfer ledger states exactly what would make that gain
useful.  At stage `m`, let `M_m` translated bad configurations carry
rejection indicators `E_(m,e)`.  Stationarity makes every translated row
have the same one-row law, so (4.2) gives

```text
E[(1/M_m) sum_e E_(m,e)] <= epsilon_d+o(1),               (4.3)
```

without any independence between rows and even when `M_m` grows.  Suppose
there are two fixed endpoint observables, with separating endpoint lag, and
a fixed logical failure event `L_m` whose independent endpoint probability
tends to `ell>0`, such that pointwise

```text
L_m <= (1/(eta M_m)) sum_e E_(m,e)                        (4.4)
```

for one `eta>0` independent of `m`.  Then

```text
limsup P(L_m)<=epsilon_d/eta.                             (4.5)
```

Choosing the fixed dimension `d` so that `epsilon_d<eta ell` contradicts
twofold mixing.  Therefore nonlinear likelihood amplification reduces the
old first-moment requirement from a large soundness constant to **any
uniform positive vector soundness**, provided (4.4) is actually proved.
It does not manufacture (4.4).

## 5. Reliability versus additive saturation

There is an exact obstruction to obtaining (4.4) by inserting a
high-probability syndrome set into a long Laurent certificate.  It is best
stated for typed rows, since the rounded signs at the `r` sites need not be
the same observable.

Let `V` be a finite set of typed time variables and let
`a_e in F_2^V`, `e in C`, be linearly independent scalar check rows.  Put

```text
(Ax)_e=a_e dot x,       x in G^V,                         (5.1)
```

where `G=F_2^d` and the same scalar row is applied in every product copy.
Row independence says exactly that `A:G^V->G^C` is surjective.  The algebraic
lemma below is valid for any independent binary typed rows.  Its direct
off-diagonal application is to one support-minimal additive certificate: such
a certificate always has independent selected rows, because a nonempty
dependence could be removed by symmetric difference to make the support
smaller.

Let the endpoint syndrome be a scalar typed binomial `Lx=x_(i,a)+x_(i,b)`.
If `L` is not in the scalar row span of `A`, then `(A,L)` is surjective and,
with all local checks accepted, `Lx` can have every value in `G`.  If it is
in the row span, row independence gives unique coefficients
`alpha_e in F_2` and

```text
Lx=sum_(e:alpha_e=1)(Ax)_e.                              (5.2)
```

Write `k=wt(alpha)`.  If every selected row accepts the same syndrome set
`B subset G`, then the set of endpoint values possible with no rejection is
exactly the `k`-fold sumset

```text
kB={b_1+...+b_k:b_j in B}.                               (5.3)
```

The biased noise measure in (2.5) will be denoted `nu_p`.  Every proper
affine subspace of `G` lies in a hyperplane `a dot z=b`, and

```text
nu_p(a dot Z=b)=(1+(-1)^b c^wt(a))/2 <= (1+c)/2=1-p.     (5.4)
```

Consequently

```text
nu_p(B)>1-p  =>  affine-span(B)=G.                        (5.5)
```

If `B` has full affine span, choose `b_0 in B` and a basis among the
differences `b+b_0`.  For every `k>=d`, selecting basis differences and
padding with `b_0` proves

```text
kB=G.                                                     (5.6)
```

Equations (5.4)-(5.6) give a sharp qualitative dichotomy for all hard
**syndrome-measurable** acceptance predicates, not only Hamming balls:

* if the local rejection probability is smaller than `p`, then the accepted
  set has full affine span;
* after at least `d` uses of that predicate in (5.2), every endpoint value
  occurs with zero rejected checks;
* if the accepted set remains in a proper affine subspace and can therefore
  preserve a quotient constraint at arbitrary certificate length, its
  rejection probability is at least the original scalar error `p`.

For this same independent row family, the conclusion survives row-dependent
syndrome predicates with an explicit,
although enormous, fixed constant.  There are

```text
N_d=2^|G|=2^(2^d)                                        (5.7)
```

possible acceptance subsets.  If more than `(d-1)N_d` selected rows have
`nu_p(B_e)>1-p`, one full-affine set occurs at least `d` times; its `d`-fold
sum is `G`, and adding the remaining nonempty sets leaves `G`.  Therefore,
whenever the endpoint sumset is not all of `G`, at most `(d-1)N_d` selected
rows can have rejection probability below `p`.

This is the reliability--saturation obstruction: likelihood thresholding
can make a local row extremely reliable only by accepting a set so
additively rich that a long endpoint certificate loses every hard logical
consequence.

## 6. Superlacunary and fixedness tests

The superincreasing typed shapes in R-038 have the following proved
property: every tail-`N` typed binomial certificate has total row-use cost
greater than `N`, while some finite certificate always exists.  Choose a
support-minimal certificate; as observed in Section 5, its selected rows
are independent.  Apply a fixed product dimension `d` and any fixed or
row-dependent family of high-reliability syndrome predicates.  Once its row
uses exceed the fixed bound in (5.7), Section 5 says either

```text
the zero-rejection endpoint set is all of G,
```

or all but a fixed number of certificate uses pay rejection probability at
least `p`.  The likelihood-test error cannot remain small while the logical
restriction remains nontrivial.

Allowing `d=d_m` to outrun the presentation cost is invalid.  The endpoint
threshold, decoder, and even its alphabet then vary with `m`; ordinary
twofold mixing tests two fixed observables.  Passing to a fast subsequence
does not fix a sequence of growing dimensions.

The same model checks the standard nonlinear proposals:

1. **Boolean majority.**  Formula (3.3) prevents unconditional local
   amplification.  A majority error estimate at network level still needs
   a uniform robust certificate.
2. **`q`-ary relabelling.**  The zero-syndrome success is
   `((1+c)/2)^d`, but a one-copy logical restriction sees the original
   binary line.  A high-probability typical syndrome set avoids that
   probabilistic bound only to encounter (5.6).
3. **Polarization.**  The good synthetic BSC uses previously decoded
   syndrome bits as joint side information.  Those bits are themselves
   `r`-site moving observables.  Without them, (3.3) applies; freezing them
   is a moving conditioning event, not a fixed two-point observable.
4. **Error correction.**  Shannon coding assumes an encoder selects a
   codeword.  Here every proper site marginal is uniform product; there is
   no chosen codeword and no communication.  Network constraints can play
   the role of a code only after a deterministic statement such as (4.4)
   has been established.
5. **Central hypothesis testing.**  Equations (4.1)-(4.2) distinguish the
   full `r`-tuple laws, but the test is an `r`-site predicate.  Factoring it
   into individual site decisions is ruled out by (3.3), and translating it
   through a long additive certificate is ruled out by Section 5.

Two limitations of the saturation lemma must be retained.  First, a
constant-distance network may deliberately contain many dependent rows from
several moving typed shapes.  Its allowed syndrome vectors need not fill
`G^C`, so the independent-row sumset calculation does not apply to the whole
network.  The lemma rules out inserting reliable syndrome tests directly
into a support-minimal additive certificate; it does **not** rule out such a
dependent multi-shape code.

Second, under (2.5),
conditional on the syndrome `z`, the `r-1` input symbols are uniform under
both the defective and product laws.  Therefore every statistical test has
an acceptance profile `alpha(z) in [0,1]`, and Neyman--Pearson optimal tests
are syndrome measurable.  Replacing a fiber-sensitive deterministic
predicate by its profile preserves its two one-row probabilities, but need
not preserve pointwise CSP soundness.  A proof might try to hide a rigid,
very sparse forbidden pattern inside each syndrome fiber.  Controlling such
fiber rigidity is part of the redundant nonlinear-code gap, not something
proved by (5.6).

The canonical noisy-XOR model used here is not an arbitrary counterexample
substituted for an off-diagonal limit: Section 2 constructs precisely this
local limiting law from any hypothesized least-order off-diagonal defect in
a fixed Cartesian power.  The superlacunary calculation tests the missing
geometric/certificate assertion; it is not claimed to construct a mixing
counterexample.

## 7. Comparison with R-048 and exact remaining gap

R-048 treats coordinatewise zero tests and threshold repetition.  Its
binary-line lemma shows that a formal `F_(2^d)` label does not import the
`q`-ary Plotkin distance, and that majority repetition retains the scalar
threshold.

The likelihood predicate (4.1) is a genuinely nonlinear cross-copy test:
its rejection probability tends to zero for every `c>0`.  Thus it does
escape the **probabilistic** inequality in R-048 if a uniform vector
soundness statement (4.4) is supplied.  The new obstruction is
deterministic and more general than the binary-line restriction:
high-reliability accepted syndrome sets have full affine span and saturate
every sufficiently long additive certificate.  Row-dependent predicates
do not avoid saturation once the fixed bound `(d-1)2^(2^d)` is exceeded.

The first assertion not proved by this route is:

```text
Every off-diagonal defect admits, in one fixed product dimension, a
uniform-positive-soundness network of translated local predicates whose
zero-rejection assignments exclude a fixed positive-measure event of two
separating endpoint observables.                                 (7.1)
```

For a direct support-minimal additive certificate, Sections 5-6 disprove
(7.1) for the natural syndrome-likelihood constructions on superlacunary
tails.  One could still try to use a highly redundant collection of
dependent rows, fiber-sensitive predicates, and a genuinely nonlinear
decoder.  That requires new compatibility among several translated
off-diagonal errors; the one-row limiting law supplies none.  Assertion
(7.1), without such a new identity, is a uniform endpoint-code statement of
theorem strength, not a consequence of tensor-power hypothesis testing.

The strongest surviving positive results of this family are therefore:

* the exact canonical noisy-parity reduction (2.1)-(2.5);
* the sharp no-local-distillation inequality (3.3);
* the exponentially accurate centralized likelihood test (4.1)-(4.2);
* the fully quantified conditional transfer lemma (4.3)-(4.5); and
* the reliability--saturation theorem (5.1)-(5.7), which explains why the
  local statistical gain does not standardize to two fixed observables.
