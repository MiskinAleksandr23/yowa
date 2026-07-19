# R-280 — Zero-entropy anchor relocation and the unavoidable moving decoder

## 0. Scope and outcome

Let `r=s+1>=3` be a least failed mixing order.  After passing to one
temporal order cone, rerooting at the earliest coordinate, and taking a
cluster joining, one may write the remote times as

```text
0<p_1(m)<...<p_s(m),
min_(0<=i<j<=s)|p_i(m)-p_j(m)| -> infinity.           (0.1)
```

The Pinsker characteristic-factor theorem permits the whole obstruction to
be studied in a mixing zero-entropy factor.  Choose centered bounded remote
tests `g_1,...,g_s` for which

```text
H_m=product_(i=1)^s U^(p_i(m))g_i ->q weakly,
q!=0.                                                  (0.2)
```

Here `U^n f=f o T^n`.  This note gives an exact answer to the proposed
remote-tail anchor relocation.

1. There is a centered finite-valued anchor test `b` with

   ```text
   <b,q>=c!=0.                                         (0.3)
   ```

   Zero entropy implies that, for every cutoff `N`, `b` is measurable from
   the `b`-name at all times at least `N`.  Hence, with
   `N_m=p_s(m)`, there are finite-window predictors

   ```text
   d_m in L^infinity(sigma(b o T^n:N_m<=n<=L_m)),
   ||d_m-b||_2 ->0.                                    (0.4)
   ```

   This is ordinary finite martingale approximation; all errors may be
   prescribed in advance and made summable.
2. Put `v_m=U^(-N_m)d_m`.  The anchor is then literally folded into the
   last temporal role:

   ```text
   <d_m,H_m>
    =int [g_s v_m]
       product_(i=1)^(s-1)U^(p_i(m)-N_m)g_i dmu
    ->c.                                               (0.5)
   ```

   Thus tail determinism really does replace the original `s+1` clusters
   by `s` displayed clusters, but the last test `g_s v_m` moves with the
   row.
3. The movement cannot be frozen by choosing better predictors.  Every
   family satisfying (0.4) obeys

   ```text
   ||v_m-U^(-N_m)b||_2 ->0.                            (0.6)
   ```

   Since `T` is mixing and `b` is centered and nonzero, `v_m ->0` weakly
   while `||v_m||_2->||b||_2>0`.  Hence `(v_m)` has no norm-precompact
   subsequence.  This conclusion is independent of the window radii, the
   decoder algorithm, or the rate at which its error tends to zero.
4. More sharply, both factors in the pairing (0.5) are weakly null:

   ```text
   phi_m=g_s v_m ->0 weakly,
   k_m=product_(i=1)^(s-1)U^(p_i(m)-N_m)g_i ->0 weakly,
   <phi_m,k_m> ->c!=0.                                 (0.7)
   ```

   The second weak convergence uses precisely the already known order-`s`
   mixing.  Consequently neither sequence in (0.7) is norm precompact.
   Anchor relocation has converted the least-order defect into a matched
   pairing of two escaping weakly-null sequences, not into a fixed
   lower-order correlation.
5. Mixing of order `s` is uniform over a norm-precompact family of the last
   test.  Therefore any compact-template or finite-library freezing lemma
   would indeed close the induction, but (0.6) proves that no accurate
   remote decoder can satisfy its hypothesis.  Banach--Saks averaging loses
   the matched diagonal, and summable prediction errors do not alter this
   conclusion.
6. This is not merely an abstract warning.  A fixed nontrivial
   mixing-of-all-orders zero-entropy Gaussian automorphism and one fixed
   fair sign `b` have finite remote predictors satisfying (0.4) for every
   prescribed `N_m->infinity`, while their normalized templates satisfy
   (0.6).  Thus even mixing of all orders does not give uniform mixing for
   this moving decoder family.

The strongest surviving statement is therefore the exact folding identity
(0.5) together with the paired weak-null structure (0.7).  To use it, one
would need an origin-sensitive principle controlling this particular
matched pair.  Zero entropy, bilateral determinism, conditional-replica
decoding, relative Pinsker localization, finite-window martingales, compact
selection, and ordinary order-`s` mixing do not provide such a principle.
All limits below are ordinary limits, and the normalization treats arbitrary
signed and interlaced input rows.

---

## 1. Least-order normalization and a finite response symbol

Assume that `T` is mixing but is not mixing of all orders, and let `r>=3`
be the least failed order.  Put `s=r-1`.  The standard relative
Pinsker--K theorem says that the extension over the Pinsker factor is
relatively mixing of every finite order.  Therefore a failure of order `r`
persists on the Pinsker factor, while all orders at most `s` continue to
hold there.  We work on that factor.  Thus

```text
h_mu(T)=0,
T is mixing of every order 2,...,s.                   (1.1)
```

Pass to a subsequence on which the temporal order of the `r` labelled
coordinates is fixed.  Relabel the sets together with their times, subtract
the earliest time from every entry, and use invariance under a common
translation.  This gives (0.1).  Negative times in the original row have
not been discarded.

Let `lambda` be a nonproduct cluster of the graph laws

```text
(id,T^(p_1(m)),...,T^(p_s(m)))_*mu.                   (1.2)
```

Minimality of `r` gives

```text
lambda_J=mu^J for every proper coordinate set J.      (1.3)
```

For completeness, (0.2) may be obtained with every `g_i` centered.  The
signed measure `lambda-mu^(s+1)` is nonzero and rectangles determine finite
signed measures, so some bounded product test has nonzero integral against
it.  Replace every factor by its centered part.  In the multilinear
expansion every proper-coordinate term vanishes by (1.3); hence the fully
centered top term remains nonzero.  Disintegrate over coordinate zero:

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),
q(x)=int product_(i=1)^s g_i(y_i)dkappa_x(y).          (1.4)
```

Then `q!=0`, `int q dmu=0`, and the definition of the graph cluster gives
(0.2), first against a countable dense family and then in weak `L2`.

Simple bounded functions are dense in `L2(mu)`.  Choose a finite-valued
real `b_0` so close to `q` that `<b_0,q>!=0`, and center it:

```text
b=b_0-int b_0dmu,
c=<b,q>!=0.                                           (1.5)
```

Centering does not change the pairing because `q` is centered.  Let

```text
P=sigma(b)                                             (1.6)
```

be the associated finite partition.  Equation (0.2) now implies

```text
<b,H_m> ->c.                                          (1.7)
```

No assertion that all original role tests are the same observable has been
made.

---

## 2. Exact remote-future determinism at zero entropy

For a finite partition `P`, write

```text
P_n=U^nP,
B_P=join_(n in Z)P_n,
F_N=join_(n>=N)P_n,
F_(N,L)=join_(N<=n<=L)P_n.                            (2.1)
```

All sigma-algebras are completed.

### Lemma 2.1 (every remote half-line is the whole finite process factor)

If `h_mu(T,P)=0`, then for every integer `N`,

```text
F_N=B_P.                                              (2.2)
```

The analogous equality holds for every remote past half-line.

#### Proof

The entropy-rate identity for a finite stationary process gives

```text
H(P_0 | join_(n>=1)P_n)=h_mu(T,P)=0.                 (2.3)
```

Thus `P_0` is measurable with respect to the strict future.  Shifting,

```text
P_k subset join_(n>=k+1)P_n                           (2.4)
```

for every integer `k`.  Fix `N`.  Equation (2.4) first puts `P_(N-1)` in
`F_N`; downward induction then puts every `P_k`, `k<N`, in `F_N`.
The coordinates with `k>=N` are there by definition.  Hence
`B_P subset F_N`, and the opposite inclusion is immediate.  Reversing time
proves the past assertion.  QED.

Since the ambient system has entropy zero, `h_mu(T,P)=0`.  For fixed `N`,
the finite algebras in (2.1) increase to `F_N`; martingale convergence and
Lemma 2.1 give

```text
E(b|F_(N,L)) ->b in L2       as L->infinity.          (2.5)
```

Let `epsilon_m>0` be any prescribed sequence tending to zero; it may, in
particular, be summable.  Take

```text
N_m=p_s(m)                                             (2.6)
```

and choose a finite `L_m>=N_m` for which

```text
d_m=E(b|F_(N_m,L_m)),
||d_m-b||_2<=epsilon_m,
||d_m||_infinity<=||b||_infinity.                     (2.7)
```

This proves (0.4).  No comparison between `L_m-N_m` and a tuple gap has
been used or obtained.

The same proof works from the remote past.  Thus choosing the earliest
coordinate as anchor and the latest coordinate as the folding role loses
no signed configuration.

---

## 3. Exact anchor folding into the last role

Define the normalized decoder and the two factors

```text
v_m=U^(-N_m)d_m,
phi_m=g_s v_m,
k_m=product_(i=1)^(s-1)U^(p_i(m)-N_m)g_i.             (3.1)
```

By invariance of `mu`,

```text
int d_m product_(i=1)^sU^(p_i(m))g_i dmu
 =int phi_m k_m dmu.                                  (3.2)
```

The product `H_m` is uniformly bounded.  Hence (1.7) and (2.7) imply

```text
|<d_m-b,H_m>|
 <=epsilon_m product_(i=1)^s||g_i||_infinity ->0,
<phi_m,k_m> ->c.                                      (3.3)
```

This is the promised exact merge of the old anchor test with the role at
time `p_s(m)`.  It uses only one displayed cluster at that time, but its
observable is `phi_m`, not one fixed `phi`.

### Proposition 3.1 (the folded pair is weakly null on both sides)

Under (0.1), (1.1), and (2.7),

```text
v_m ->0 weakly,
phi_m ->0 weakly,
k_m ->0 weakly,                                      (3.4)
```

while (3.3) has a nonzero limit.

#### Proof

Unitarity gives the exact estimate

```text
||v_m-U^(-N_m)b||_2=||d_m-b||_2<=epsilon_m.           (3.5)
```

The numbers `N_m` tend to positive infinity.  Since `T` is mixing and `b`
is centered, `U^(-N_m)b->0` weakly, proving the first assertion.  The
multiplication operator by the fixed bounded function `g_s` is bounded on
`L2`, so the second follows.

Let `a_i(m)=p_i(m)-N_m`, `i<s`.  The `s` times

```text
0,a_1(m),...,a_(s-1)(m)                               (3.6)
```

are pairwise separated by (0.1).  For every fixed bounded `h`, order-`s`
mixing gives

```text
int h product_(i<s)U^(a_i(m))g_i dmu
 ->(int h dmu)product_(i<s)int g_i dmu=0.             (3.7)
```

Uniform boundedness of `k_m` extends (3.7) from bounded `h` to every
`h in L2`, proving `k_m->0` weakly.  Equation (3.3) supplies the nonzero
pairing.  QED.

Thus the order reduction has stopped at the elementary Hilbert-space
phenomenon of two matched weakly-null sequences with nonvanishing inner
product.

---

## 4. Compact-family mixing and the no-freezing theorem

The exact compactness statement which would have made (3.2) useful is
valid.

### Lemma 4.1 (order mixing is uniform over a compact last test)

Assume `T` is mixing of order `s`.  Let fixed bounded
`f_1,...,f_(s-1)` be centered, and suppose

```text
min_(0<=i<j<=s-1)|a_i(m)-a_j(m)|->infinity,
a_0(m)=0.                                             (4.1)
```

For

```text
L_m(phi)=int phi product_(i=1)^(s-1)U^(a_i(m))f_i dmu,
                                                              (4.2)
```

one has

```text
sup_(phi in K)|L_m(phi)|->0                            (4.3)
```

for every norm-compact `K subset L2(mu)`.

#### Proof

For each fixed bounded `phi`, (4.3) without the supremum is order-`s`
mixing.  The functionals `L_m` have operator norms on `L2` bounded by

```text
product_(i=1)^(s-1)||f_i||_infinity.                  (4.4)
```

Truncation extends pointwise convergence to every fixed `phi in L2`.
Cover `K` by a finite `L2` epsilon-net and use (4.4), first letting `m`
tend to infinity and then `epsilon` to zero.  QED.

### Proposition 4.2 (accurate relocation forces escape)

Let `b` be any nonzero centered `L2` function and `N_m` any integer
sequence with `|N_m|->infinity`.  If

```text
d_m=U^(N_m)v_m,
||d_m-b||_2->0,                                       (4.5)
```

then

```text
v_m-U^(-N_m)b ->0 strongly,
v_m ->0 weakly,
||v_m||_2->||b||_2.                                  (4.6)
```

In particular `(v_m)` has no norm-precompact subsequence.  The conclusion
holds for every construction of the `d_m`; support in a remote block is
not needed for it.

#### Proof

The first assertion is (4.5) after applying `U^(-N_m)`.  Mixing gives the
weak convergence of the translated centered `b`, and unitarity gives the
norm limit.  A norm-precompact weakly-null sequence must converge strongly
to zero: otherwise a subsequence bounded away from zero has a norm-
convergent subsubsequence, whose norm limit must also be its weak limit
zero.  This contradicts the last limit in (4.6).  QED.

Apply Lemma 4.1 to `K` containing the folded tests `phi_m`.  Equation
(3.3) shows that no such compact `K` exists.  This can also be seen directly:
the `k_m` are uniformly bounded in `L2` and weakly null, so a precompact
`(phi_m)` would force `<phi_m,k_m>->0`.  Conversely, a precompact `(k_m)`
would force the same conclusion because `phi_m` is weakly null and uniformly
bounded.  Thus both sides escape.

Proposition 4.2 is a no-selection statement.  Replacing the conditional
expectations in (2.7) by Bayes rules, replica averages, threshold decoders,
or any other bounded predictors does not help if their `L2` error tends to
zero.  Making the errors summable does not help.  Every normalized predictor
still converges strongly to the escaping backward translate
`U^(-N_m)b`.

There is also no finite-library version.  If `K={w_1,...,w_M}` is fixed,
mixing gives

```text
max_(j<=M)|<b,U^(N_m)w_j>|->0.                        (4.7)
```

But (4.5) gives `<b,U^(N_m)v_m>->||b||_2^2`.  More
generally (4.7) holds uniformly over every norm-precompact library by the
same finite-net argument.

---

## 5. Why martingale telescoping and replica hardening do not freeze the row

### 5.1 Fixed local predictors versus a remote cutoff

For each fixed window width `L`, twofold mixing gives

```text
Law(b,(b o T^(N),...,b o T^(N+L)))
 ->Law(b) tensor Law(b_0,...,b_L)                     (5.1)
```

as `|N|->infinity`.  Thus a fixed-width decoder at an escaping cutoff has
only the trivial asymptotic prediction power.  Accurate predictors in
(2.7) must have a changing rule or an unbounded normalized window.  Zero
entropy supplies no relation between that growth and the gaps in (0.1).

One may approximate the one-step infinite-future rule very accurately and
iterate it from time `N_m` back to time zero, choosing the one-step error so
small that the sum of all iteration errors tends to zero.  The final output
still satisfies (4.5), so its normalized template still satisfies (4.6).
The telescope improves the error ledger but cannot change the orbit
geometry.

### 5.2 Banach--Saks loses the matched diagonal

After thinning, weakly-null bounded sequences admit convex blocks tending
strongly to zero.  If the same uniform weights are placed on both sides of
(0.7), their pairing contains diagonal and off-diagonal terms.  Under a
standard hierarchical thinning the off-diagonal terms tend to zero, while
the total diagonal weight is

```text
sum_j alpha_j^2.                                      (5.2)
```

For diffuse Cesaro weights this tends to zero.  Keeping (5.2) bounded below
prevents the convex blocks from tending strongly to zero.  Thus convex
averaging cannot simultaneously retain the bad matched pairing and create
a fixed compact template.

### 5.3 Conditional replicas

R-272 proves much more than abstract zero-entropy tail measurability for the
response: after a nondegenerate full-rank memoryless observation, the
response is an exact common process factor, and finite outside-face
replicas approximate it with error `O(d^(-1/2))`.  A fixed finite replica
cloud at anchor `n` predicts the response at anchor `n`; translating that
cloud to `p_s(m)` predicts the response at `p_s(m)`, not the response at
zero.  To predict the latter one must still propagate backward across the
cutoff `p_s(m)`.  Any successful final output again satisfies (4.5), and
Proposition 4.2 applies unchanged.

The two conditional replicas of R-272 produce a nonproduct proper-product
`s`-joining of role pairs, but the two physical exponent rows have different
shapes.  Tail prediction changes observables inside one row; it does not
make those exponent columns congruent.  Thus it supplies neither the common
power row missing in R-272/R-277 nor a compact last-role test.

### 5.4 Pinsker and relative decompositions

The relative Pinsker--K theorem has already been used in the only licensed
direction: it moves the obstruction into the zero-entropy Pinsker factor.
On that factor the global Pinsker algebra is the entire algebra, so relative
mixing over it is the tautology `f=f`.  A response subfactor need not have a
relatively K extension; the whole extension still has zero entropy.  Hence
no further conditional factorization follows from the same theorem.

---

## 6. A one-fixed-system stress with a fixed response

The escaping normalized decoder is present even in systems already known
to mix of all orders.

### Proposition 6.1 (Gaussian zero-entropy stress)

There exist a standard invertible probability automorphism `T` and a fair
sign `b` such that

```text
T is mixing of all orders,
h_mu(T)=0,                                             (6.1)
```

and, for every prescribed `N_m->infinity` and `epsilon_m->0`, there are
finite Boolean-name windows and bounded predictors

```text
d_m in L^infinity(sigma(b o T^n:N_m<=n<=L_m)),
||d_m-b||_2<=epsilon_m.                               (6.2)
```

For `v_m=U^(-N_m)d_m`,

```text
v_m->0 weakly,
||v_m||_2->1,
<b,U^(N_m)v_m>->1.                                   (6.3)
```

Thus no conclusion uniform over the moving `v_m` follows even from mixing
of all orders.

#### Construction and proof

Choose a symmetric continuous singular Rajchman probability measure
`sigma` on the circle; such measures are classical.  Let `(Z_n)_(n in Z)`
be the real stationary Gaussian process with spectral measure `sigma`, and
let `T` be the shift on its canonical path space.  Since
`hat sigma(n)->0`, cross-covariance matrices of finitely many Gaussian
blocks tend to zero under pairwise-separated translations.  Gaussian joint
laws are determined by their covariance matrices, so the shift is mixing
of every finite order.  The standard Gaussian entropy criterion says that
a Gaussian automorphism with singular first-chaos spectral type has zero
Kolmogorov--Sinai entropy.  The path space is standard and the shift is
invertible.

Put

```text
b=sign(Z_0).                                          (6.4)
```

It is a nonconstant fair sign.  Its finite-partition factor has zero entropy
and remains mixing of all orders.  Lemma 2.1 and finite martingale
approximation give (6.2) for every chosen cutoff and error.  Proposition
4.2 gives (6.3).  QED.

This construction is not a counterexample to multiple mixing; it is
already multiple mixing.  It is an exact one-fixed-transformation
counterexample to the proposed inference

```text
remote finite decodability + arbitrary accuracy
   => a fixed or precompact normalized decoder family.                (6.5)
```

The same stress may be positioned beyond the maximum of any prescribed
finite separated tuple by choosing `N_m` after that maximum.  It may also
be folded at the last role by taking `N_m` equal to that role time.  The
decoder radii remain uncontrolled in either placement.

---

## 7. Exact strength classification

The branch establishes the following fully quantified lemma peculiar to a
least-order obstruction:

> For arbitrary signed pairwise-separated bad rows, after ordering and
> rerooting, one can relocate a finite anchor witness into the last temporal
> role using a finite zero-entropy future decoder.  The resulting order-`s`
> formula is a nonzero pairing of two uniformly bounded weakly-null
> sequences, displayed in (0.7).

This is stronger than the statement that the anchor lies in both remote
tails, because it gives honest finite decoders, an arbitrary prescribed
error schedule, and the exact folded correlation.  It is weaker than the
desired induction step because the last-role observable moves.

The exact unresolved assertion in this route would have to force

```text
<g_s v_m,
 product_(i<s)U^(p_i(m)-p_s(m))g_i> ->0               (7.1)
```

from additional properties special to the off-diagonal origin.  Equation
(7.1), for the `v_m` constructed above, contradicts precisely the assumed
least-order defect.  Hence merely restating (7.1) as a moving-decoder
uniformity estimate is equivalent to closing this branch of the original
problem.  Compactness cannot prove it, because (0.6) rules compactness out;
general remote-tail decoding cannot prove it, by Proposition 6.1.

Any reopening must add a new constraint relating the particular backward
orbit `U^(-p_s(m))b` to the particular remote coalition product `k_m`.
Neither one sequence by itself has such a constraint: each is weakly null,
and their nonzero matched pairing is exactly the remaining information.

