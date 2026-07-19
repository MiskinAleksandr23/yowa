# R-856: hostile audit of abstract attainment exposure R-852

## 0. Verdict

**ACCEPTED / NO SUBSTANTIVE REPAIR / ONE HARMLESS FEJER-INDEXING
QUALIFIER.**

The frozen R-852 bundle survives the requested independent hostile audit.
The weak equality vector inherited from R-817 really has one fixed
`L-infinity` cap in both the linear and quadratic branches.  Norm equality
for the conditional-expectation channel is literal almost-sure equality, and
the all-proper-face hypotheses put every centered bounded Borel function of
that equality vector back in the pure-top sector.  Thus the fixed bounded
finite-valued perfect secret asserted by R-852 is genuine.

The finite-rank positive subcase is also exact.  A bounded finite-Schmidt-rank
kernel has bounded left and right singular factors; pure-top centering makes
the nonzero singular spaces centered.  Rank at most `R` is weakly closed in
the Hilbert tensor product, so a uniform cap on the actual R-817 modes passes
to their attained weak limit.  Conversely, the R-788/R-826 projective tensor
is across two endpoint copies of `R=X^(r-1)`, not across the roles inside
`R`.  Even endpoint rank one can contain arbitrary rolewise Schmidt rank.
R-852's endpoint-versus-role warning is therefore necessary.

Both abstract firewalls pass.  In the compact circle model every pair is
product, the common source/remote sigma-field is exactly the binary secret,
and its sole centered generator has infinite Schmidt rank.  In the iid path
lift the common space is the full binary-secret path space.  Fourier/Walsh
blocks show that every nonconstant member has infinite rolewise rank.  The
countable discrete variant has entropy exactly three bits per site and the
same no-finite-rank conclusion.  These path joinings are mixing
self-joinings, but they are positive-entropy independent-row constructions,
not separated scalar-power graph clusters.

Fejer approximation, the singular graph calculation, and the compact
finite-valued positive subcase also pass.  With the convention
`F_1=1`, the first Fejer convolution of the mean-zero sign is the zero
function and hence has zero defect.  This is a trivial zero vector, not an
exact nonzero decoder.  Thus the sentence "No fixed `H_N` has zero defect"
should be read as "No nonzero `H_N` has zero defect" (or with the sequence
started at its first nonzero order).  The claimed firewall and every
deduction from it are unchanged.

The accepted boundary is consequently

```text
R-817 marked saturation
 -> fixed bounded pure-top perfect secret                         PROVED;

uniform rolewise Schmidt-rank cap on the selected modes
 -> fixed bounded algebraic graph decoder                        PROVED;

finite endpoint-projective payload
 -> uniform rolewise Schmidt-rank cap                            FALSE AS A TYPING STEP;

abstract pairwise-independent mixing joining + binary secret
 -> finite-rank common secret                                    FALSE;

product-L2 finite-tensor approximation
 -> singular graph-norm approximation                            FALSE;

zero entropy + literal scalar-power graph origin
 -> algebraic exposure or infinite-rank exclusion                OPEN.
```

R-852/R-856 does not prove threefold mixing, multiple mixing, or a
graph-origin counterexample.

---

## 1. Frozen provenance

The primary manifest `abstract_attainment_exposure_r852.sha256` has SHA-256

```text
35cb0b3109b2b03311c6933df3e70951a6bc1c97f2c45d6a17df8f1803653a6a.
```

It freezes

```text
1bcb90028c9b351c213aa851adc75ba87866a5fc904b40a42fa6da3f98058393
  r852_abstract_attainment_exposure_attack.md

6670043da8000960344d72c75132121b5e919a60ad6a129c720764905899b966
  verify_r852_abstract_attainment_exposure_attack.py
```

and pins the audited R-817 and R-823 bundles and the R-850 theorem-wide
dependency audit.  The primary manifest and primary checker pass unchanged.
R-856 did not edit any R-852 primary artifact.

The independent checker in this audit initially has SHA-256

```text
816ac8f83d8919816bb52433aae05a06f7b2ca7f9b059ea4a2a25b1c5bdbe893
  verify_audit_r852_abstract_attainment_exposure_hostile.py
```

and uses independent enumerations rather than importing the primary checker.

---

## 2. The R-817 equality vector is uniformly bounded

R-817 selects one of two families in a fixed remote pure-top Hilbert space.
In the linear branch its inputs are

```text
u_n=2 Re(conjugate(c_n) h_n).                            (2.1)
```

The R-791 leaf catalogue gives one bound for `|c_n|` and `||h_n||_infinity`,
so (2.1) has one depth-independent cap.  In the quadratic branch R-817 uses

```text
k_n=P_top(|h_n|^2),
||k_n||_infinity<=2^s C^2.                              (2.2)
```

Thus the weakly attained sequence in either branch lies in

```text
B_C={g in L2: |g|<=C a.e.}.                             (2.3)
```

This set is norm closed: an `L2`-convergent sequence has an almost-everywhere
convergent subsequence.  It is convex, so the Hilbert-space separation theorem
makes it weakly closed.  The pure-top sector is a closed linear subspace and
is weakly closed as well.  Therefore the R-817 weak limit `h` remains
pure-top and satisfies the inherited `L-infinity` cap.  R-852 does not infer
boundedness from an arbitrary `L2` equality vector; it uses the actual
uniformly bounded R-817 sequence.

---

## 3. Equality and pure-top functional calculus

Let `Qv=E[v(Y)|X]` for the limiting coupling.  Orthogonality of conditional
expectation gives, for complex as well as real `v`,

```text
E|v(Y)-Qv(X)|^2=||v||_2^2-||Qv||_2^2.                  (3.1)
```

Consequently `||Qh||_2=||h||_2` is equivalent to

```text
h(Y)=f(X),                  f=Qh,                       (3.2)
```

almost surely.  Since `h` is bounded, either (3.2) or the Markov
`L-infinity` contraction gives the same bound for `f`.

Now let `Phi` be bounded Borel and center it:

```text
w=Phi(h)-E Phi(h).                                    (3.3)
```

For every proper remote coalition `Y_I`, the limiting face hypotheses make
`X` independent of `Y_I`.  Using (3.2),

```text
E[w(Y)|Y_I]
 =E[Phi(f(X))-E Phi(f)|Y_I]=0.                        (3.4)
```

All proper Hoeffding projections therefore vanish.  Also

```text
w(Y)=Phi(f(X))-E Phi(f),                              (3.5)
```

so `Q` remains isometric on `w`.  A nonconstant complex `h` has a real or
imaginary part with a threshold event of probability strictly between zero
and one.  Applying (3.3) to that event gives a nonzero centered two-valued
equality vector.  This proves the finite-valued secret claim without any
rank conclusion.

The multiplicative-domain wording is also correct.  In this commutative
Markov setting Kadison equality is exactly the conditional variance

```text
Q(|v|^2)-|Qv|^2=E[|v(Y)-Qv(X)|^2|X].                  (3.6)
```

It vanishes precisely for common functions.  Multiplicative-domain closure
therefore supplies functional calculus, but no factorization across the
remote roles.

---

## 4. The finite-rank positive subcase

Identify `v in L2(Y x Z)` with its Hilbert--Schmidt operator `A_v`.  If
`v` is essentially bounded, then for every `u in L2(Z)` and almost every
`y`,

```text
|(A_vu)(y)|
 <=||v(y,.)||_2 ||u||_2
 <=||v||_infinity ||u||_2.                            (4.1)
```

For a nonzero singular value `sigma_r`, the corresponding left singular
vector is `sigma_r^(-1) A_v psi_r` and is therefore bounded.  Applying the
same estimate to `A_v^*` bounds the right singular vector.  If `v` is pure
top, integration in either role is zero, so

```text
A_v 1=0,                    A_v^* 1=0.                (4.2)
```

Every nonzero left and right singular vector is consequently centered.  A
bounded finite-rank pure-top equality vector is thus an admissible bounded
algebraic tensor of the exact kind required by R-823.

The weak-rank statement is not a compactness heuristic.  For fixed domain
vectors `u_0,...,u_R` and range vectors `w_0,...,w_R`, form

```text
det [ <A_v u_i,w_j> ]_(i,j=0)^R.                       (4.3)
```

Every entry in (4.3) is a weakly continuous Hilbert--Schmidt coordinate.
If `rank(A_v)<=R`, every such determinant vanishes.  Hence a weak limit of
rank-at-most-`R` tensors has all these minors zero.  Conversely, an operator
of rank at least `R+1` admits `u_i` with independent images and dual `w_j`
making one minor nonzero.  Therefore

```text
{v: Schmidt-rank(v)<=R}                                (4.4)
```

is weakly closed.

If the actual R-817 selected modes share one rank cap, their bounded weak
limit is a fixed bounded finite tensor.  With `f=Qh`, the limiting joining
has `h(Y,Z)=f(X)`.  The squared error is a fixed finite expansion because
`h`, its factors, and `f` are bounded.  Convergence of the original graph
cluster then yields

```text
||h(T^(a_j)x,T^(b_j)x)-f(x)||_2 ->0,                   (4.5)
```

which is the literal R-823 hypothesis.  This validates the positive subcase
and does not silently evaluate an arbitrary product-`L2` class on a graph.

---

## 5. Endpoint tensors do not bound rolewise rank

For `r=3`, R-788/R-826 use

```text
R=X^2,
xi=sum_l F_l tensor G_l in L-infinity(R) tensor_alg L-infinity(R). (5.1)
```

The two tensor factors in (5.1) are two endpoint copies of the whole space
`R`.  A factor `F_l(y,z)` may have arbitrary Schmidt rank across the two
roles `y|z`.

There is an exact finite witness.  On two `N`-point role spaces put

```text
F(y,z)=1_(y=z),                     G(y,z)=1.            (5.2)
```

Then `xi=F tensor G` has endpoint rank one, while `F`, and hence the leaf
input obtained by multiplying by the shifted constant `G`, has rolewise
matrix rank `N`.  Letting `N` grow proves that no uniform rolewise cap can
be read from endpoint projective finiteness.  The hostile checker verifies
this witness for several `N`.

---

## 6. Static compact circle firewall

Let `A,B,R` be independent Haar circle variables and `E,D` independent fair
signs.  With the balanced half-circle sign `q`, set

```text
Y=(A,E),          Z=(B,D),
S=q(A+B),         X=(R,S).                            (6.1)
```

For fixed `A=a`, the variable `a+B` is Haar, so `S` is fair and independent
of `Y`; the same argument works for `Z`.  The fresh `R` then gives product
laws for `X,Y` and `X,Z`, while `Y,Z` are independent by construction.
Thus all pair marginals are product and

```text
H(Y,Z)=q(A+B)=S=f(X)                                  (6.2)
```

is a centered binary equality.

Conditional on `S`, `R` is independent of the remote pair.  If
`F(X)=G(Y,Z)`, the two sides are conditionally independent given `S` and
equal.  The conditional variance decomposition forces both variances to
zero, so both sides are functions of `S`.  Hence the centered common space
is exactly `C H`.

The Fourier coefficients of `q` vanish at zero and every nonzero even
integer, and are nonzero at every odd integer.  Consequently

```text
q(a+b)=sum_(n odd) qhat(n)e_n(a)e_n(b)                (6.3)
```

in `L2`.  This coefficient matrix is diagonal (up to the harmless sign
choice in the operator convention) and has infinitely many nonzero
entries.  Therefore `H` has infinite Schmidt rank.  The unused fair signs
only tensor the kernel with constants.  This proves both the one-dimensional
intersection and the infinite-rank assertion.

---

## 7. Iid path lift and the no-finite-rank theorem

Take iid copies of (6.1) over all integer times.  Each coordinate marginal
is the same Bernoulli shift.  Pairwise independence at one site gives
independence of each pair of complete paths.  The triple path law is itself
an iid shift, so the diagonal action is invariant and mixing.

Conditioning on the whole secret path `S=(S_t)`, the source Haar path
`(R_t)` is independent of both remote paths.  The same conditional-variance
argument as in Section 6 gives the exact common space

```text
L2(S_t:t in Z).                                        (7.1)
```

Let a nonconstant `F` in (7.1) have Walsh expansion

```text
F(S)=sum_(A finite) c_A product_(t in A)S_t.            (7.2)
```

Choose nonempty `A` with `c_A!=0`.  On substituting
`S_t=q(a_t+b_t)`, every Fourier coefficient is zero unless the left and
right frequency vectors agree.  At a vector `alpha` supported exactly on
`A` with every `alpha_t` odd, the diagonal coefficient is

```text
c_A product_(t in A) qhat(alpha_t),                     (7.3)
```

which is nonzero.  No other Walsh support contributes: a missing time cannot
produce the nonzero frequency, and an extra time would require the zero
Fourier coefficient of `q`.  Varying one odd `alpha_t` gives infinitely many
nonzero entries of a genuinely diagonal Fourier matrix.  Its operator rank
is infinite.

The word "diagonal" is important: arbitrary nonzero entries at distinct
row/column positions would not alone exclude finite rank.  Formula (6.3)
forces all off-diagonal frequency coefficients to vanish, so R-852's rank
conclusion is valid.

Because the marginal Bernoulli shift is mixing of all orders, separated
scalar shifts of cylinder windows eventually use disjoint sites and converge
to product.  The nonproduct joining above cannot be a separated off-diagonal
graph cluster of that marginal.  Independent replica labels are the missing
provenance.

---

## 8. Finite-entropy discrete variant

Let `p_n=2^(-n)` and give one role the state `(N,A)`, with `N` distributed
as `p` and `A` a fair sign.  For independent roles define

```text
kappa(n,m)=1_(n=m)-1_(n!=m),
S=A B kappa(N,M),
X=(R,S).                                               (8.1)
```

The fresh sign in the opposite role makes `S` fair conditional on either
one role, so every pair is product.  If a finite linear combination of the
sections of `kappa` vanishes, testing at an index outside its finite support
first gives `sum c_n=0`; testing at an index inside then gives `2c_n=0`.
All finite families of sections are independent.  The signed kernel in
(8.1) therefore has infinite Schmidt rank and zero row and column means.

The entropy calculation is exact:

```text
H(p)=sum_(n>=1) 2^(-n) log_2(2^n)
    =sum_(n>=1)n2^(-n)=2,
H(N,A)=3 bits.                                         (8.2)
```

In the iid path lift, different finite time supports are orthogonal
Hoeffding blocks on both remote sides.  Compress a purported finite-rank
kernel `F(S)` to any nonzero Walsh block `A`.  The compression is

```text
c_A K^(tensor |A|),                                    (8.3)
```

where the one-site operator `K` has infinite rank.  Equation (8.3) has
infinite rank, whereas a compression of a finite-rank operator cannot.
Thus every nonconstant common path observable again has infinite rolewise
rank.  This verifies the discrete theorem, not just the one-site example.

---

## 9. Fejer approximation and its exact scope

For the positive normalized Fejer kernel `F_N`, convolution gives

```text
q_N=q*F_N,
H_N(a,b)=q_N(a+b).                                     (9.1)
```

Positivity and normalization give `||q_N||_infinity<=1`; the mean remains
zero.  Each `q_N` is a finite Fourier polynomial, so `H_N` is a bounded
finite pure-top tensor, and the Fejer theorem gives

```text
||H_N-H||_2 ->0.                                       (9.2)
```

If `D=(I-Q^*Q)^(1/2)`, then `DH=0` and `||D||<=1`, hence

```text
||DH_N||_2<=||H_N-H||_2 ->0.                           (9.3)
```

Every nonzero `H_N` has finite Fourier support and cannot be a multiple of
the discontinuous half-circle sign.  Since the centered equality space is
`C H`, it has positive defect.  Weak closedness of bounded rank classes
then forces the ranks of any strongly convergent finite-rank approximation
to be unbounded.

There is one convention-only edge.  Some authors define `F_N` with
frequencies `|n|<N`; then `F_1=1`, and the mean-zero `q_1` is zero.  This
trivial approximant has zero defect but is not a nonzero decoder.  Starting
at `N=2`, or saying "every nonzero `H_N`", makes the literal sentence exact.
No substantive R-852 conclusion uses the exceptional zero term.

---

## 10. Product norm versus a singular graph

For an equal-mass partition `P_1,...,P_N` and `d=b-a`, define

```text
w_(N,d)(y,z)=sum_i 1_(P_i)(y)1_(T^d P_i)(z).           (10.1)
```

The `N` rectangles are disjoint and each has product measure `N^(-2)`, so

```text
||w_(N,d)||_(L2(mu^2))^2=1/N.                          (10.2)
```

If `y=T^a x` belongs to `P_i`, then `z=T^b x=T^d y` belongs to
`T^dP_i`.  Exactly one summand in (10.1) is one, hence

```text
w_(N,d)(T^a x,T^b x)=1,
||w_(N,d) o (T^a,T^b)||_2=1.                           (10.3)
```

This is an exact `0/1` bounded algebraic sequence converging to zero in
product `L2` whose graph pullbacks stay at norm one.  On an atomless space
the graph itself is product-null, so an arbitrary product-`L2` equivalence
class has no canonical graph value at all.

For one fixed finite approximant `v_m`, graph-cluster convergence is legal
and its limiting squared decoder error equals the product-`L2` error to the
common secret.  It is small but generally nonzero.  Sending `m` with the row
index changes the test and is not licensed by weak joining convergence or
twofold mixing.  R-852 therefore correctly distinguishes soft approximation
from one fixed exact decoder.

---

## 11. Compact finite-valued positive subcase

Let `Y,Z` be compact and let a nonconstant common decoder

```text
D:Y x Z -> F                                            (11.1)
```

be continuous, with `F` finite discrete.  Each fiber is clopen.  Every point
of a fiber has an open product rectangle contained in that fiber; compactness
extracts a finite cover.  Thus each fiber is a finite union of rectangles.
Inclusion-exclusion expresses its indicator as a finite linear combination
of rectangle indicators, and summing over the finitely many output values
expresses `D` as a bounded algebraic tensor.

Choose a nonconstant scalar function of `D` and center it.  Section 3 makes
it pure top; applying the two-role Hoeffding projection to the finite
rectangle expansion centers all factors without losing finiteness.  The
result is a fixed admissible tensor and the R-823 route applies.

For a general continuous infinite-valued decoder, Stone--Weierstrass gives
uniform finite-tensor approximants but does not make the decoder itself
finite rank.  It may give a well-defined fixed graph function in a chosen
compact model, yet the finite Schmidt cycle still has no finite catalogue.
R-852 states exactly this distinction.

---

## 12. Scope and final ledger

The circle and discrete path constructions are invariant mixing
self-joinings with pairwise-product marginals, but their row labels are
independent coordinates.  The circle marginal has infinite Bernoulli
entropy; the discrete marginal has entropy three bits.  Neither is a
zero-entropy construction, and neither supplies the cofinal same-one-`T`
scalar-power graph certificate required by the theorem.

The positive compact subcase and uniform-rank subcase add hypotheses absent
from the frozen compiler.  The static and path firewalls refute only an
abstract Markov/joining inference.  The singular graph example refutes only
continuity of graph restriction in product `L2`.  None is a counterexample
to the universal mixing implication.

The remaining gate is exactly the primary's

### `G_graph-origin-equality-algebraic-exposure`

Use zero entropy and literal scalar-power graph origin to find a nonconstant
finite-rank element in the bounded common equality algebra, or exclude the
bounded infinite-rank common secret directly.  This gate remains open after
the audit.

The audit verdict is therefore **ACCEPTED** with only the harmless
Fejer-indexing qualifier in Section 9.
