# Independent hostile audit of R-761 coercive anchored fusion

## 0. Verdict

**ACCEPT, with two terminology/scope clarifications and no material defect.**

The frozen note correctly separates unanchored legal moment transport
(`LM`) from anchored fusion (`AF`).  On countable discrete prefix spaces,
uniform tightness of every fixed-prefix marginal is equivalent to the
existence of one proper cost per prefix with a uniform first-moment bound.
The response-and-cost Farkas dual has the correct signs and constants.  The
base-`B` escape stress, its literal majority realization, and the paired
order firewall all check exactly.  The rank-one PSD statements are properly
limited to artificial kernels on index configurations, and Proposition 7.1
is a valid conditional compact-reader lemma rather than a claim about the
actual R-749 readers.

The first clarification is terminology.  Proposition 1.1 needs only
`sup_n int V_k dmu_n<infinity`.  The particular cost constructed from
exponentially tight finite sets is in fact uniformly integrable, but a
uniform first-moment bound for an arbitrary prescribed cost is not itself
the standard uniform-integrability condition.  The final ledger's phrase
“uniformly integrable proper cost” should be read as existence of the
constructed coercive cost, not as an extra theorem about every cost.

The second clarification concerns the finite-dimensional dual.  “Closure
of the feasible barycentres” means intersection of the closed convex hull
of the point vectors `(R_n(p),W_n(p))` with the response box and lower cost
orthant.  It does not assert that the actual R-749 point set satisfies the
dual inequalities.  Properness of the top cost prevents loss of mass when
an approximating convex sequence has uniformly bounded cost.

No primary edit is required.  The verified route ledger is

```text
LM alone -> AF;                                                   FALSE
                                      exact base-B escape stress

uniform prefix tightness
 <-> existence of bounded proper prefix moments;                 PROVED

LM + AF + positive current means
 -> response-triangular branch fusion;                            PROVED

grouped positivity + level symmetry + bare PSD
 -> current legal moment CLM;                                    FALSE
                                      paired-order firewall

compact actual future-reader envelope + typed exposure ledger
 -> CLM;                                                         PROVED
                                      conditionally

actual LM, actual AF, actual CLM, and the compact-reader premise; OPEN
```

The stresses are not completed R-749 countermodels and do not give a
multiple-mixing counterexample.

---

## 1. Coercivity is exactly the missing compactness

Let `nu_n=(pi_k)_*mu_n` be the fixed-`k` marginals on a countable discrete
space.  If `V_k` has finite sublevel sets and
`sup_n int V_k dnu_n<=C_k`, then

```text
nu_n{V_k>A}<=C_k/A.
```

The complementary sublevel set is finite, so the family is uniformly
tight.

Conversely, uniform tightness permits nested finite sets `F_s`, exhausting
the space, with

```text
sup_n nu_n(F_s^c)<=2^(-s).
```

For `V_k(x)=min{s:x in F_s}`, the sublevel sets are finite and the tail-sum
formula gives

```text
sup_n E_n V_k<=1+sum_(s>=1)2^(-s)<infinity.
```

Indeed the exponential tail also makes this chosen `V_k` uniformly
integrable.  This proves the claimed equivalence without assuming
projective consistency of the original laws.

When the response laws also satisfy the common target estimates, for
`n>=j`

```text
a_(j,j)-a_(n,j)
 <=|a_(j,j)-G_j|+|a_(n,j)-G_j|
 <=epsilon_j+epsilon_n<=2epsilon_j.
```

Thus the one-sided response-triangular losses tend to zero.  Tightness gives
compatible countably additive marginal limits, and R-758 applies.  This
uses both clauses: the escape stress below has zero response defect and no
tight subsequence.

---

## 2. Farkas dual and the escape separator

At fixed depth put `S={(R_n(p),W_n(p)):p in L_n}` and

```text
A=product_j[g_j-epsilon,g_j+epsilon]
  times product_k(-infinity,C_k].
```

For a separating functional to have finite infimum on the lower cost
orthant, its cost coefficient must be `-lambda` with `lambda>=0`.  Its
infimum over `A` is exactly

```text
c dot g-epsilon||c||_1-lambda dot C.
```

Its supremum over `S` is the right side of (2.4).  Hence the displayed dual
criterion has the correct inequality direction, the correct `l1` response
error, and no missing normalization.  The slice `lambda=0` is precisely the
ordinary legal-moment test.

For the escape response `H_n=1_(m_1>=n)`, let `V_1` be any proper cost and
`A_n=inf_(m>=n)V_1(m)`.  Properness implies `A_n->infinity`.  Taking current
response coefficient one and `lambda_1=1/A_n` gives pointwise

```text
H_n(m)-V_1(m_1)/A_n<=0,
```

while the target side is `1-epsilon_n-C/A_n>0` eventually.  This is an
exact penalized separator although the unpenalized target vector is attained
by one legal point.  It proves `LM` does not contain `AF` even in its
tail-uniform zero-defect form.

---

## 3. Base-`B` dominance and maximal prefix escape

For digits `0,...,r-1` at exponent `m`, distinct persistent gap classes
differ by at least `B^m`.  If `m_1<...<m_d`, the full spread accumulated
before level `j` is at most

```text
2(r-1)sum_(i<j)B^(m_i)
 <[2(r-1)/(B-1)]B^(m_j)<B^(m_j)
```

when `B>2r-1`.  Thus every increasing exponent tuple satisfies the R-730
interclass dominance rule.

Balanced base-`B` uniqueness recovers the digit-difference vector from a
word gap because all digits lie in `[-(r-1),r-1]` and `B>2r-1`.  For a fixed
difference vector the number of ordered role pairs is
`product_i(r-|delta_i|)<=r^d`, including equality `r^d` for zero.  Hence the
claimed signed-gap capacity is exact.

For

```text
H_d(m_1,...,m_d)=1_(min_i m_i>=d),
```

choosing `m_1>=max(H,n)` makes every old coordinate through depth `n` equal
to its target one.  Along any natural branch, however, the first exponent
is fixed and the response vanishes once `d>m_1`.  Laws whose current means
tend to one put asymptotically all first-coordinate mass beyond `d`, so
every fixed finite prefix set loses all mass.  This independently confirms
the zero-`LM`/maximal-`AF` separation.

The Bernoulli-majority formula is also exact.  For odd `N`,

```text
beta_N=E|S_N|/N,
||P_tv_t||_2^2=(E|S_N|)^2/N,
N^(-1)sum_w||P_tX_(w,t)||_2^2=beta_N^2,
```

and both terms vanish when the payload time differs from the label time.
Therefore the deleted kernel is `gamma_N 1_(t=s)` with the positive
`gamma_N` stated in the primary.  Choosing the second time after seeing the
completed tuple is exactly why this is only a moving-reader implication
stress.

---

## 4. Paired-order firewall and PSD scope

At a new paired level `(a_j,b_j)`, the gap between the zero class and the
within-first-arm class is `B^(a_j)`.  The previous signed-gap spread contains
both `+(s-1)B^(b_i)` and `-(s-1)B^(b_i)`.  Exact dominance therefore forces

```text
B^(a_j)>2(s-1)B^(b_i),
```

and hence `a_j>b_i`.  The factor `1_(a_j<b_i)` in the symmetric order
indicator vanishes.  In the grouped chronology, after all `a` indices are
fixed, every `b` can instead be taken beyond all of them, so every factor is
one.  The grouped-one/legal-zero conclusion is exact and invariant under a
simultaneous permutation of paired levels.

Both `H_d` and the order indicator are diagonals of rank-one kernels
`Q(p,p')=f(p)f(p')`; their Gram quadratic forms are literal squares.  This
PSD statement lives on the abstract index-configuration set.  It supplies
neither a protected arm Gram nor common-anchor graph provenance.  The
primary states this limitation explicitly and does not use the artificial
PSD kernel as an actual R-749 identification.

---

## 5. Conditional compact-reader lemma

For each fixed cylinder `h`, WOT convergence gives
`<Q_mh-Qh,psi>->0` for every fixed reader.  Conditional expectations are
uniform contractions, so the vectors `Q_mh-Qh` are uniformly norm bounded.
A finite net of a relatively norm-compact reader family therefore upgrades
pointwise convergence to uniform convergence over that family.

At fixed completed depth there are finitely many cylinder tests and
exposures.  Under the explicitly assumed prefix-before-suffix defect ledger,
one may recursively take each next coupled index beyond both its dominance
threshold and all uniform reader thresholds.  Allocating a sufficiently
small portion of `eta` according to the finite total coefficient variation
then bounds the full grouped-to-physical loss by `eta`.

Relative compactness and the typed defect ledger are assumptions, not
consequences of the moving finite rank of individual conditional
expectations.  In an infinite Hilbert space the orthogonal family `(e_m)`
is bounded but not relatively compact; rank-one projections can converge
WOT on every fixed reader while their pairing with the moving reader `e_m`
remains one.  This is precisely the firewall retained by Proposition 7.1.

