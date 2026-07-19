# Independent audit of R-688: crossed-product alternating words

## 0. Audit verdict

I reconstructed the crossed-product calculations in
`crossed_product_alternating_r688.md` independently.  The core package is
correct, with two scope qualifications recorded below:

1. the statement that a discarded component has asymptotically full
   `L2` norm is an exact statement for the unitary two-letter family in
   (3.5), not a uniform assertion for arbitrary letters or arbitrary
   conditional-expectation kernels;
2. the explicit multiplier conclusions are proved for the Poisson
   multipliers `q^|n|` and the Fejer multipliers.  For a general normalized
   scalar positive-definite multiplier `phi`, the exact scalar is
   `1-product_j phi(g_j)`; it need not tend to one without an additional
   hypothesis on `phi`.

Neither qualification changes the strongest lemma or the frontier.  In
particular, the operator-valued top cumulant is an `A`-valued density, not
the scalar correlation itself.  Taking its trace recovers the scalar
correlation, so the cumulant identity is exact but supplies no order
descent.

No use of hyperfiniteness, Popa mixing, asymptotic freeness, a finite
section, or a multiplier in R-688 proves multiple mixing.  The only actual
descent in the report assumes `L2`-norm precompactness of a moving reader;
that assumption is additional and can fail in a Bernoulli shift.

## 1. Crossed-product conventions and signed-time word

Let

```text
A=L^infinity(X,mu),
alpha_n(a)=a o T^(-n),
M=A rtimes_alpha Z,
u^n a u^(-n)=alpha_n(a).
```

On the algebraic crossed product,

```text
tau(sum_n a_nu^n)=tau_A(a_0),
E_A(sum_n a_nu^n)=a_0,
E_B(sum_n a_nu^n)=sum_n tau_A(a_n)u^n,
B=W^*(u).
```

These are respectively the canonical trace and the trace-preserving
expectations onto the Cartan algebra and the group algebra.  The formula
for `E_B` follows either from Fourier orthogonality in `L2(M)` or from the
regular representation; it does not require freeness or ergodicity of the
action.

For distinct signed times, sort the time-letter pairs as

```text
t_0<...<t_(r-1),        b_j=a_(pi(j)).
```

Put

```text
g_j=t_(j+1)-t_j > 0          (j<r-1),
G=t_(r-1)-t_0=sum_(j<r-1)g_j,
g_(r-1)=-G.
```

Repeated use of `(a u^n)(b u^m)=a alpha_n(b)u^(n+m)` gives

```text
b_0u^(g_0)b_1u^(g_1)...b_(r-1)u^(-G)
 =b_0 alpha_(g_0)(b_1)...alpha_(g_0+...+g_(r-2))(b_(r-1))
 =product_j alpha_(t_j-t_0)(b_j).                       (1.1)
```

Applying `alpha_(t_0)` to the last member and using trace invariance gives

```text
tau(W_s)=int product_i alpha_(s_i)(a_i)dmu.              (1.2)
```

This proves the formula row by row for arbitrary negative and interlaced
times.  Sorting does not reorder a pre-existing noncommutative word: it
first reorders the commuting target factors in `A` and then constructs the
crossed-product word.  A row-dependent permutation causes no error.  For
a limiting contradiction one may also pass to one of finitely many fixed
permutation classes.

After sorting, full pairwise separation is equivalent to

```text
min_(j<r-1) g_j -> infinity.                             (1.3)
```

Indeed, adjacent differences are among the pairwise differences, while
every other positive difference is a sum of adjacent gaps.  No assumption
that any individual physical time tends to `+infinity` has been inserted.

The centering sentence in R-688 is correct when read with its global
quantifier: proving vanishing of every all-centered correlation at every
finite arity implies the general assertion by one finite expansion.  For a
single fixed arity, the expansion also uses lower arities, so it must be
placed in an induction or least-failed-order argument.

## 2. Minimal zero-sum grading

The exponent list is

```text
(g_0,...,g_(r-2),-G),       G=sum_(j<r-1)g_j,
```

with every `g_j>0`.  If a subset omits the negative exponent, its sum is
positive.  If it contains the negative exponent, its sum is the negative
of the sum of the omitted positive exponents.  Therefore

```text
sum_(j in J)g_j=0
 iff J={0,...,r-1}                                      (2.1)
```

for every nonempty `J`.  This proof includes `r=2` and is independent of
the sizes or signs of the original physical times.

Let `x_j=b_ju^(g_j)`.  Any ordered product whose arguments are indexed by
a nonempty proper subset `J` has total Fourier degree
`sum_(j in J)g_j`, even after arbitrary `A` coefficients have been
inserted between its factors.  Hence

```text
E_A(x_(j_1)c_1x_(j_2)c_2...c_(k-1)x_(j_k))=0            (2.2)
```

for `c_i in A` and every nonempty proper subtuple.  This is an algebraic
Fourier-grading identity.  It neither uses nor encodes mixing.

It is also important not to identify (2.2) with a proper coordinate
correlation.  If roles in `J` are retained, their actual correlation is

```text
tau_A(product_(j in J)alpha_(t_j)(b_j)),
```

and its crossed-product representation must be closed again by changing
or adding a final exponent.  Simply deleting the complementary `x_j` from
the full edge word leaves nonzero Fourier degree, so `E_A` and its scalar
trace vanish for the tautological grading reason.  Therefore:

```text
proper unclosed x-submoments:       zero algebraically for every T;
proper coordinate correlations:    only asymptotic under the relevant
                                    lower-order mixing hypothesis.       (2.3)
```

This distinction is why the minimal zero-sum observation does not prove an
induction step.

For `r=3` the degrees are `(p,q,-p-q)`.  For `r=4` they are
`(p,q,h,-p-q-h)`.  Exhaustion of the `2^r-2` nonempty proper subsets gives
no zero sum, including subsets containing the negative edge.  The
executable audit checks these cases and arbitrary larger positive-edge
lists.

## 3. Operator-valued cumulants

Let `kappa_n^A` denote Speicher's `A`-valued free cumulants for `E_A`.
The operator-valued moment-cumulant recursion evaluates a noncrossing
partition from inner blocks.  Every block of a non-one-block partition of
`{0,...,r-1}` is a proper subset.  Any `A`-valued output inserted by a
deeper block has Fourier degree zero.  Equation (2.2), followed by induction
on block size, therefore kills every non-one-block partition term.  Thus

```text
kappa_k^A(x_(j_1),...,x_(j_k))=0     for k<r,
kappa_r^A(x_0,...,x_(r-1))=E_A(W_s)=W_s.                (3.1)
```

The same recursion over interval partitions proves the uninserted
`A`-valued Boolean statement.  No freeness or Boolean independence has
been assumed; these are cumulant identities caused solely by the grading.

The type distinction is essential:

```text
W_s in A                     is a generally nonconstant density,
tau_A(W_s) in C              is the scalar correlation.                (3.2)
```

Therefore the top cumulant is not equal as an object to the scalar
correlation.  Its trace is exactly that correlation.  The primary report
states this correctly in the body; any short summary should retain the
word `density`.

For `r=3`, direct multiplication gives

```text
kappa_3^A(x_0,x_1,x_2)
 =b_0 alpha_p(b_1)alpha_(p+q)(b_2),                    (3.3)
```

and the analogous four-letter density contains all four roles.  The
cumulant collapse deletes lower partition terms, not physical roles, so
there is no induction from order three to order four.

## 4. What twofold mixing gives at `B=L(Z)`

For `x=a u^p` and `y=c u^q`, the exact identity is

```text
E_B(xu^ny)-E_B(x)u^nE_B(y)
 =[tau_A(a alpha_(p+n)(c))-tau_A(a)tau_A(c)]u^(p+n+q). (4.1)
```

Thus twofold mixing is equivalent to convergence of (4.1) in `L2(B)` for
all fixed monomials, and hence for all fixed bounded `x,y in M`.  The
extension is legitimate: first approximate `x` in `L2` by a fixed bounded
algebraic `x_0`, using

```text
||E_B((x-x_0)u^ny)||_2 <= ||x-x_0||_2||y||_infinity,
```

and then approximate `y`, with the fixed constant `||x_0||_infinity`.
The corresponding product-of-expectations term is controlled by
contractivity of `E_B`.  Nothing is uniform over row-dependent `x_m` or
`y_m`.

If `a,c` are unitaries and `y_n=a u^n c`, orthogonal projection onto
`L2(B)` gives

```text
E_B(y_n)=gamma_nu^n,
||y_n-E_B(y_n)||_2^2=1-|gamma_n|^2,
gamma_n=tau_A(a alpha_n(c)).                            (4.2)
```

For centered fixed `a,c`, mixing gives `gamma_n->0`.  Hence this particular
element of `ker E_B` has norm tending to one.  Its moving adjoint reads it
with the exact pairing

```text
tau_M(y_n^*(y_n-E_B(y_n)))=1-|gamma_n|^2.               (4.3)
```

Thus the readout tends to one, and it equals one exactly in the Bernoulli
coordinate test where `gamma_n=0`.  Merely writing
`tau(y_n^*y_n)=1`, as in primary equation (3.6), records the original-word
side of this replacement; (4.3) is the precise discarded-kernel statement.
This is the exact scope of the full-norm claim.  The repeated inverse word
is not a legal separated higher-order configuration, as R-688 explicitly
notes.

The implementing unitaries normalize `A`; consequently the regular Cartan
inclusion cannot provide a Popa-mixing estimate that treats those
normalizers as asymptotically orthogonal.  The valid estimate is the one
for `B` in (4.1), with fixed outer coefficients.  R-688 invokes no
asymptotic-freeness theorem, and none follows from (4.1).

## 5. Radial and Fejer multipliers

For `0<q<1`, `phi_q(n)=q^|n|` is positive definite on `Z`, normalized at
zero.  Concretely, these are the Fourier coefficients of the positive
Poisson probability density

```text
(1-q^2)/|1-q exp(i theta)|^2.
```

If `gamma_z` is the gauge automorphism fixing `A` and sending `u` to
`zu`, integration of `gamma_z` against that probability measure proves,
without a domain argument, that the crossed-product Fourier multiplier

```text
Phi_q(a u^n)=q^|n|a u^n
```

is normal, unital, completely positive, trace preserving and
`A`-bimodular.  All statements apply on `M`; no unbounded-domain issue is
present.  Since `W_s` has degree zero and `sum_j|g_j|=2G`,

```text
Phi_q(W_s)-product_j Phi_q(x_j)=(1-q^(2G))W_s.          (5.1)
```

For a separated row, `G->infinity`, and the precise moving-vector
statement is

```text
||(1-q^(2G_m))W_(s,m)-W_(s,m)||_2
 <=q^(2G_m) product_j||b_j||_infinity ->0.              (5.2)
```

Thus the defect is asymptotic in `L2` to the full word.  It has
asymptotically full norm relative to `W_(s,m)`; its absolute norm need not
tend to one unless, for example, the letters are unitaries.

For integer `H`, the Fejer coefficient `(1-|n|/H)_+` is positive definite.
It is the Fourier coefficient of the normalized nonnegative kernel
`H^(-1)|sum_(k=0)^(H-1)exp(ik theta)|^2`, so the same gauge-integration
argument proves complete positivity.
If every positive adjacent gap exceeds `H`, it kills every edge factor,
including the closing edge because `G>H`, while fixing `W_s in A`.

More generally, a normalized scalar positive-definite multiplier gives

```text
Phi_phi(W_s)-product_j Phi_phi(x_j)
 =(1-product_j phi(g_j))W_s.                            (5.3)
```

Formula (5.3) is exact, but its coefficient need not approach one for an
arbitrary `phi`.  Equations (5.1) and the Fejer cutoff are the certified
asymptotic statements.  The unknown top correlation lies in the trace of
this multiplicativity defect, so positivity alone has not reduced it.

## 6. Hyperfiniteness and finite sections

Because `A` and `Z` are amenable and the standard-space crossed product has
separable predual, `M` is injective/hyperfinite.  This gives approximation
of each fixed finite set, not one stage uniform over all powers `u^n`.
Indeed, the `u^n` form an orthonormal set in `L2(M)`.  For a fixed
finite-dimensional subspace `V`, Bessel's inequality gives

```text
sum_n||P_Vu^n||_2^2 <= dim(V),
dist_2(u^n,V)^2=1-||P_Vu^n||_2^2 ->1.                  (6.1)
```

This exactly blocks the exchange of a frozen matrix stage with a moving
separated row.

In the regular representation

```text
(pi(a)xi)_k=alpha_(-k)(a)xi_k,       (Uxi)_k=xi_(k-1),
```

compress every factor to `F_H={0,...,H-1}`.  A diagonal path survives iff
`k-p_j in F_H` for all partial sums

```text
p_j=t_j-t_0 (0<=j<r),       p_r=0.
```

Their range is `[0,D]`, where `D=t_(r-1)-t_0`.  There are exactly
`(H-D)_+` surviving starting coordinates.  On each one, the diagonal
coefficient is `alpha_(-k)(W_s)`, whose trace is `tau(W_s)`.  Hence

```text
tr_H(P_Hpi(b_0)P_HU^(g_0)P_H...pi(b_(r-1))P_HU^(-G)P_H)
 =(1-D/H)_+tau(W_s).                                   (6.2)
```

This proves the primary formula with all representations and trace
normalizations explicit.  The tower estimate `eta+D/H` is the analogous
boundary-measure estimate for contraction letters.  It requires choosing
the tower height after knowing `D`; it is not a uniform approximation.

## 7. Fixed-reader descent and its exact quantifiers

Let `a,b in L^infinity(X)` with `tau_A(b)=0`, let `|d_m|->infinity`, and let
`C subset L2(A)` be norm precompact.  Multiplication by fixed `a` maps `C`
to a norm-precompact set.  Given `epsilon>0`, select one finite net
`h_1,...,h_N` for `aC`, independent of `m`.  For fixed `h_k in L2`, choose
a bounded approximation `h_k'`.  Twofold mixing and the uniform estimate

```text
|tau_A((h_k-h_k')alpha_(d_m)(b))|
 <=||h_k-h_k'||_2||b||_2
```

give

```text
tau_A(h_k alpha_(d_m)(b))->tau_A(h_k)tau_A(b)=0.
```

The maximum over the finite net tends to zero, while replacing `ac` by a
net point costs at most `epsilon||b||_2`, uniformly in both `c in C` and
`m`.  Therefore

```text
sup_(c in C)|tau_A(ca alpha_(d_m)(b))| ->0.             (7.1)
```

This proves Lemma 7.1 with the required fixed-reader quantifiers.  Applied
to a centered correlation, set

```text
c_m=product_(k notin {i,j})alpha_(n_k-n_i)(a_k),
d_m=n_j-n_i.
```

If the set `{c_m:m>=1}` is norm precompact, (7.1) applies.  The
precompactness is sequence-specific but must hold for the entire reader
set before taking the limit; choosing a finite net after each row would be
invalid.

This additional hypothesis is false in general.  In a Bernoulli shift,
take a centered coordinate sign `w`.  Distinct translates satisfy

```text
<alpha_m(w),alpha_n(w)>=0,
||alpha_m(w)-alpha_n(w)||_2^2=2          (m!=n).         (7.2)
```

Thus even a one-role remaining context can have no norm-convergent
subsequence.  A row-dependent reader can also defeat the fixed-reader
limit: choosing `c_m=alpha_(d_m)(b)^*` gives
`tau(c_m alpha_(d_m)(b))=||b||_2^2`.  This does not contradict (7.1)
because that reader set is not norm precompact.

## 8. Stress tests and frontier

The parity systems in R-688 correctly test `r=3`, `r=4`, arbitrary larger
`r`, negative slopes and interlaced time orders.  They are finite and
nonmixing.  They refute only static inferences from proper moments,
minimal zero-sum grading, positivity or one-generator provenance; they do
not refute a theorem specific to one fixed mixing automorphism.

The strongest certified content of R-688 is the following exact chain:

```text
arbitrary signed separated correlation
 -> closed crossed-product word with one minimal zero-sum edge sequence
 -> every proper E_A moment is algebraically zero
 -> the full A-valued free/Boolean cumulant is precisely the correlation density;

twofold mixing
 -> fixed-outer-coefficient E_B estimate
 -> uniform decay only when the remaining L2 reader set is norm precompact;

Poisson/Fejer deformation
 -> exact full-word multiplicativity defect.
```

The surviving frontier is an origin-sensitive theorem forcing the trace
of the top `A`-valued density to vanish for words arising from fixed
letters in one fixed mixing automorphism.  R-688 supplies no such theorem.
The missing assertion is not hidden in a cumulant convention, a finite
section, hyperfiniteness, Popa mixing, or an asymptotic-freeness result.

## 9. Executable audit scope

`verify_audit_r688_crossed_product_alternating.py` independently checks:

1. signed/interlaced normalization for all permutations in several rows;
2. the minimal zero-sum property through arity eight;
3. noncrossing and interval-partition block grading;
4. that the top `A`-valued density can be nonconstant while its trace is a
   scalar;
5. the `E_B` monomial identity and the unitary kernel norm formula;
6. Poisson positive-definiteness and exact radial/Fejer defects;
7. the regular-representation finite-section formula by explicit block
   matrix multiplication;
8. parity stresses and Bernoulli reader nonprecompactness.

These are exact finite algebraic checks and sanity tests.  They are not
used to infer an infinite multiple-mixing limit.
