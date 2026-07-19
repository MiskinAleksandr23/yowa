# R-759B: response-only polynomial readers and the synchronization firewall

## 0. Verdict

Finite-label, polynomial, and Hermite exposure does not by itself solve the
marked graph lower-frame gate.

There are four exact conclusions.

1. A response-only reader is seen only through its projection onto the span
   of the word responses.  In an exchangeable Bernoulli word model, every
   reader of the common flat has exactly the same response coefficients as a
   scalar multiple of the degree-one flat.  Higher Hermite/Krawtchouk chaos is
   invisible to the deleted response scalar.
2. On one stationary Bernoulli shift the degree-one reader already gives the
   exact kernel

   ```text
   E_N(j,k)=(1-1/N)1_(j=k).                         (0.1)
   ```

   Hence an order-one grouped response may be locked completely to a
   synchronized time collision.  Every distinct, and therefore every
   separated, time has zero response.  Polynomial approximation changes the
   size of the diagonal coefficient but cannot spread its support.
3. The formal degree-one square has the exact unit-edge normalization

   ```text
   v tensor v-N^(-1)sum_w X_w tensor X_w
      =sqrt((N-1)/N) z_E.                          (0.2)
   ```

   Thus counting causes no loss.  What is missing is the origin-sensitive
   identification of this external grouped square with the protected
   complete-injective coefficient on the same unweighted interleaved row.
4. If such an identification is supplied with `o(1)` scalar error, an R-733
   payload, and a nonvanishing response, then R-734 forces exponential Schur
   complexity:

   ```text
   Lambda_S(w_d)
      >=[rho/(2C)](d+1)^(-1/2)exp(kappa_R d).       (0.3)
   ```

   Thus a bounded or subcritical R-734 realization is impossible.  This is a
   conditional no-go, not a proof that every response-only physical
   realization is impossible.

The canonical frozen-prefix realization is also closed: its retained energy
is exactly `R^(-(d-k))||q||_2^2`, so at fixed `k` it cannot approximate the
word flat or retain order-one response.  A realization not factoring through
that registered prefix channel remains outside this no-go.

The surviving gate is therefore precise:

```text
actual separated one-T graph origin
 -> same-row, source-adapted response reader
 -> protected CI coefficient with controlled R-733/R-734 type.          OPEN
```

The stationary stress below is not a separated off-diagonal graph cluster
and is not a counterexample to multiple mixing.  No proof or counterexample
for the Rokhlin multiple-mixing problem is claimed.

---

## 1. The exact response-only reduction

Let `X_1,...,X_N` be orthonormal vectors in a real or complex Hilbert space,
and put

```text
v=N^(-1/2)sum_(w=1)^N X_w.                         (1.1)
```

For a reader `g`, define its external deleted scalar by

```text
E_N(g)
 =|<g,v>|^2-N^(-1)sum_w|<g,X_w>|^2
 =N^(-1)sum_(u!=w)<g,X_u>conjugate(<g,X_w>).       (1.2)
```

This is the grouped rank-one response scalar.  It is deliberately not
identified here with an R-425 bare square or an R-733 complete-injective
physical endpoint.

### Proposition 1.1 (first-word-span sufficiency)

Let `P_1` be the orthogonal projection onto `span{X_1,...,X_N}`.  Then

```text
<g,X_w>=<P_1g,X_w>,       <g,v>=<P_1g,v>,
E_N(g)=E_N(P_1g).                                  (1.3)
```

Thus no nonlinear feature orthogonal to the first word span can affect the
response-only scalar.

If the `X_w` are exchangeable Rademacher coordinates and `g=phi(v)` for any
square-integrable Borel function `phi`, symmetry gives

```text
P_1g=<g,v>v,
E_N(g)=(1-1/N)|<g,v>|^2.                           (1.4)
```

Indeed, all coefficients `<g,X_w>` are equal; their common value is
`N^(-1/2)<g,v>`.  This argument applies to a finite-label reader measurable
with respect to `v`, to a polynomial reader, and to an `L2` Hermite or
Krawtchouk expansion.  All chaos degrees other than the collected first
word chaos disappear from (1.2).

For `phi(z)=z`, one obtains the exact order-one response

```text
E_N(v)=1-1/N.                                      (1.5)
```

This proves that approximation by a high-degree polynomial is not needed at
the grouped Hilbert level.  It says nothing yet about physical chronology.

There is also a uniformly bounded finite-label version.  With
`phi(z)=sgn(z)`, `sgn(0)=0`, one has `||g||_infinity<=1` and

```text
<g,v>=E|v|>=1/sqrt(3),
E_N(g)>=(1-1/N)/3.                                (1.5a)
```

For odd `N`, the reader takes only the two values `{-1,1}`.  The bound follows
from `E S_N^2=N`, `E S_N^4=3N^2-2N`, and interpolation, where
`S_N=sum_wX_w`.  Thus neither boundedness nor a finite reader alphabet
repairs the chronology gap.

### Proposition 1.2 (approximation changes amplitude, not support)

Suppose `g=phi(v)` and `p(v)` is a polynomial approximation with

```text
||p(v)-g||_2<=epsilon.                              (1.6)
```

Write `a=<g,v>` and `b=<p(v),v>`.  Then

```text
|a-b|<=epsilon,
|E_N(g)-E_N(p(v))|
 <=(1-1/N)(2|a|epsilon+epsilon^2).                 (1.7)
```

Constants may be subtracted from `g` and `p(v)` without changing any word
coefficient.  The estimate is useful only for the grouped scalar; it does
not create an adapted or separated physical row.

---

## 2. A same-`T` stationary synchronization firewall

Let `(X_(w,n))_(w in[N],n in Z)` be independent fair signs, and let `T` be
the time shift.  This is one stationary Bernoulli system.  Put

```text
v_n=N^(-1/2)sum_w X_(w,n),
g_n=phi(v_n)-E phi(v_n).                            (2.1)
```

For reader time `j` and payload time `k`, define

```text
E_N^phi(j,k)
 =|<g_j,v_k>|^2-N^(-1)sum_w|<g_j,X_(w,k)>|^2.      (2.2)
```

### Proposition 2.1 (exact diagonal-time kernel)

For every `j,k`,

```text
E_N^phi(j,k)
 =(1-1/N)|<g_0,v_0>|^2 1_(j=k).                   (2.3)
```

If `j!=k`, the two time slabs are independent and every coefficient in
(2.2) is zero.  If `j=k`, Proposition 1.1 applies.  In particular, for the
degree-one, norm-one reader `g_j=v_j`,

```text
E_N(j,k)=(1-1/N)1_(j=k).                           (2.4)
```

For `g_j=sgn(v_j)` the reader is uniformly bounded and finite-label, its
diagonal response is at least `(1-1/N)/3`, and its off-diagonal response is
still exactly zero.  In both examples the local payload is the same
one-coordinate sign for every word and every `N`; only the word catalogue
grows.

This model is literal same-`T` and stationary.  It is also maximally hostile
to a soft triangular-transfer claim: the synchronized grouped response tends
to one, while every nonzero time gap has response exactly zero.

The example is not an R-734 endpoint.  Its positive support is the collision
`j=k`, whereas R-734 retains a globally complete-injective occurrence
selector.  Nor is it a pairwise-separated graph cluster of powers of a
non-multiple-mixing transformation; the ambient Bernoulli shift mixes of all
orders.  It refutes only the implication

```text
same-T stationarity + finite polynomial complexity + grouped response
 -> separated triangular response.                              FALSE    (2.5)
```

It does not refute a stronger theorem using the actual fixed marked graph
origin.  Such an origin might impose compatibility absent from this stress.

---

## 3. Exact degree-one vertex-to-edge normalization

Return to orthonormal `X_1,...,X_N`.  For an unordered edge `e={u,w}`, put

```text
s_e=2^(-1/2)(X_u tensor X_w+X_w tensor X_u),
M=binom(N,2),
z_E=M^(-1/2)sum_(e in E_N)s_e.                     (3.1)
```

The `s_e` are orthonormal.  Direct expansion gives

```text
v tensor v-N^(-1)sum_w X_w tensor X_w
 =N^(-1)sum_(u!=w)X_u tensor X_w
 =(sqrt(2)/N)sum_e s_e
 =[sqrt(2M)/N]z_E
 =sqrt((N-1)/N)z_E.                                (3.2)
```

The squared norm is exactly `1-1/N`.  If one independently performs this
off-diagonal conversion in `t` tensor factors, the coefficient is the
tensor power `((N-1)/N)^(t/2)`; that rolewise tensor operation must not be
confused with the single common-vertex square used in R-746.

Therefore degree one has no polynomial normalization loss.  Algebraically
it produces the canonical unweighted symmetric edge flat with a bounded
local two-cell payload.  Physically, however, the grouped rank-one operator
`K^*|g><g|K` is not the bare deleted square `K^*K`, and (3.2) does not prove
that its histories are the protected interleaved complete-injective
histories.  The missing statement is the anchor/chronology compiler, not an
edge-count estimate.

The degree-one stress of Section 2 illustrates the distinction exactly:
(3.2) is valid at the synchronized time, but the positive coefficient is
collision-locked and its separated CI part is zero.

---

## 4. What fixed polynomial degree costs

The following ledger separates an uncollected polynomial coefficient norm
from the R-733 and R-734 norms.

Let

```text
V_l=N^(-1/2)sum_(w=1)^N X_(l,w),       l in[L],    (4.1)
P(V)=sum_alpha c_alpha V^alpha,
D=max{|alpha|:c_alpha!=0},
A=sum_alpha|c_alpha|.                              (4.2)
```

Before any cancellations or Walsh reductions, a monomial of total degree
`k` has `N^k` address terms, each of modulus `|c_alpha|N^(-k/2)`.  Hence its
raw address-coefficient `l1` mass is `|c_alpha|N^(k/2)`, and

```text
Lambda_raw(P)
 <=sum_alpha|c_alpha|N^(|alpha|/2)
 <=A max(1,N^(D/2)).                               (4.3)
```

For `N=R^d`, a fixed nonzero degree already permits exponential raw mass
`exp((D/2)log(R)d)`.  This is an upper accounting identity, not a lower
bound and not an estimate of `Lambda_S`.

There is one precise lower statement.  Assume the `X_w` are orthogonal with
`||X_w||_2^2=sigma^2`, put `v=N^(-1/2)sum_wX_w`, and write the collected
first-word projection as

```text
P_1g=sum_w b_wX_w.                                 (4.4)
```

If `|<g,v>|>=rho`, then

```text
sum_w|b_w|>=rho sqrt(N)/sigma^2.                   (4.5)
```

This is just

```text
rho<=sigma^2 N^(-1/2)|sum_wb_w|
    <=sigma^2 N^(-1/2)sum_w|b_w|.                 (4.6)
```

In an iid Rademacher/Walsh model, the `l1` mass of any raw polynomial
expansion is at least the `l1` mass of its collected first-Walsh-chaos
coefficients, because collecting equal Walsh characters can only decrease
`l1`.  Thus an order-one first-chaos response costs at least
`Omega(sqrt(N))` in that precise raw coefficient representation.

There are three scope restrictions.

1. Equation (4.5) is about coefficients in a fixed orthogonal word basis.
   It is not a lower bound for the R-733 local-payload projective norm.
2. It is not a lower bound for the full-cut Schur multiplier norm
   `Lambda_S` of R-734.  The canonical flat normalization can absorb a large
   word-basis `l1` mass.
3. Cancellations can make (4.3) very nonsharp.  It cannot be used as a lower
   bound or as proof that R-734 applies.

Consequently there is a typed dichotomy.

- If the global polynomial is absorbed into the payload, its moving word
  sums and growing raw catalogue are not the fixed finite centered
  cell-projective R-733 class.
- If the sums remain in the address mask, degree greater than one introduces
  multi-cell occurrences rather than a pure symmetric two-cell payload,
  unless a new physical compiler reduces them.
- Degree one admits the exact algebraic edge regrouping (3.2), but the
  protected CI provenance and chronology are still missing.

---

## 5. The exact R-734 conditional obstruction

This section assumes, rather than proves, the missing physical
identification.

### Proposition 5.1 (subcritical CI realization is impossible)

Fix the R-734 role number `R>=5`, an R-733 uniformly bounded moving local
payload `h_d`, and occurrence weights `w_d` controlled in every target cut.
Suppose a grouped response scalar `c_d` and its same-row physical surrogate
satisfy, on an infinite depth set `J`,

```text
|c_d|>=rho>0,
D_d^inj[w_d;h_d]=c_d+o(1).                         (5.1)
```

Then for all sufficiently large `d in J`,

```text
|D_d^inj[w_d;h_d]|>=rho/2.                         (5.2)
```

R-734 therefore gives

```text
Lambda_S(w_d)
 >=[rho/(2C_(R,payload))](d+1)^(-1/2)
       exp(kappa_R d).                             (5.3)
```

In particular, no bounded or `o(exp(kappa_R d)/sqrt(d+1))` Schur-complexity
realization can satisfy (5.1).

The hypotheses in (5.1) are essential.  R-734 is an upper estimate on a
typed complete-injective endpoint; it is not a lower-frame theorem.  One may
not use the closed trace upper bound as a lower bound, and one may not call a
collision-supported response or a direct Hilbert weight an R-734 endpoint
without checking its physical normalization.  A surviving realization may
use exponential `Lambda_S`, retain non-CI support, or require a new compiler.

---

## 6. Canonical prefix adaptation is closed

The R-749 canonical word flat satisfies, for the registered frozen-prefix
face `A_(k,d)`,

```text
E(v_d|A_(k,d))
 =R^(-(d-k)/2)iota_(k,d)v_k,
||E(v_d|A_(k,d))||_2^2
 =R^(-(d-k))||q||_2^2.                             (6.1)
```

Hence every `A_(k,d)`-measurable reader `y_d` with
`||y_d||_2^2<=B` obeys

```text
|<y_d,v_d>|
 <=sqrt(B)R^(-(d-k)/2)||q||_2.                    (6.2)
```

The best `L2` approximation from that face has error

```text
inf_(y in L2(A_(k,d)))||v_d-y||_2^2
 =||q||_2^2[1-R^(-(d-k))].                         (6.3)
```

For fixed `k`, the response tends to zero and the approximation error tends
to `||q||_2^2`.  In particular, the first-prefix Markov channel required by
the registered sequential exchange cannot provide an `o(1)` normalized
surrogate.

This is a no-go only for labels proved to factor through that canonical
prefix face or the same Markov bottleneck.  It is not a theorem that every
source-adapted or response-only physical reader must factor there.

---

## 7. Final route-B ledger

```text
arbitrary reader -> its word-span projection for response;       PROVED

higher Hermite chaos needed for grouped response;                 FALSE

degree-one external square -> normalized symmetric edge flat;     PROVED

finite polynomial approximation -> separated triangular row;     FALSE
                                                        as a soft implication

canonical frozen-prefix o(1) reader;                              CLOSED NO

subcritical R-734 CI surrogate with positive o(1)-matched response;
                                                                 CLOSED NO
                                                                 conditionally

actual fixed marked separated one-T graph origin
 -> response-only same-row protected CI compiler;                 OPEN

impossibility of every response-only physical realization;        NOT PROVED
```

The remaining obstruction is origin and chronology, not polynomial
approximation and not the vertex-to-edge normalization.  No unrestricted
marked lower frame, multiple-mixing theorem, or counterexample is claimed.
