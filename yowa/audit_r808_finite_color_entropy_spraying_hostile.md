# Hostile audit of R-808: finite-color spraying and cluster-atom equivalence pass

## 0. Audit verdict

**PASS.**  The frozen R-808 bundle is internally consistent and its five
substantive claims survive independent audit:

1. fixed Bernoulli cylinders have a uniform `O(1/M)` Fejer bound with the
   stated support-count constant;
2. the alpha-mixing extension has the correct bad-lag count and a harmless
   standard covariance constant;
3. one binary orbit palette has infinite VC dimension and fixed-scale
   infinite `L2` packing;
4. fixed-color Fejer failure along a cofinal graph sequence is equivalent
   to a nonzero invariant atom in an ordinary cluster joining;
5. the structured `g_i=c_iq^i` Riesz product can survive only on torsion,
   while proper-face productness merely types an invariant cluster atom as
   full-top and does not kill it.

The portmanteau step in Lemma 3.1 has the correct direction.  For every
fixed closed arc `K` around `1`, the shrinking bad-frequency arc is
eventually contained in `K`.  Its uniform lower mass bound gives

```text
limsup_j sigma_j(K)>=L_R,
L_R=delta^2-pi^2B^2/R^2.                           (0.1)
```

Weak convergence and the closed-set portmanteau inequality give

```text
limsup_j sigma_j(K)<=sigma_lambda(K),              (0.2)
```

so `sigma_lambda(K)>=L_R`.  Decreasing `K` to `{1}` and then sending
`R->infinity` proves the claimed atom at least `delta^2`.  No moving test is
passed through weak convergence: the tensor `F` is fixed and only its
finite lag correlations are used.

The converse diagonal selection is also correctly quantified.  A nonzero
invariant projection in a cofinal cluster makes the cluster Cesaro norm
large for all sufficiently large lengths; one then chooses a literal row
late enough to approximate that one finite correlation catalogue.  The row
can simultaneously exceed every prescribed cutoff.

No material or checker-scope defect was found.  R-808 remains a partial
positive reduction, not a proof of the graph-cluster ergodicity gate, a
fixed-color graph counterexample, or multiple mixing.  The primary files
are left unchanged.

---

## 1. Frozen-bundle integrity

The audited primary hashes are

```text
41552d73f30987f32a685ddabe24e6de6447765e258f2f6332ade6f47a47882b
  r808_finite_color_entropy_spraying_attack.md

79049b3ed16b78a3031f732fde476e9e7d385de3d69ee2fe88edd160af4de06a
  verify_r808_finite_color_entropy_spraying_attack.py

a9fe58db09a9c88d6dfee01253f21a651cea69bc46f58eed7b32756d1f1fc595
  finite_color_entropy_spraying_attack_r808.sha256
```

The manifest verifies the frozen R-798, R-803, and R-806 inputs and the
R-806 manifest.  The audit checker pins all of them independently.

---

## 2. Bernoulli and alpha-mixing spraying constants

Let one moving product have coordinate support `S`, with

```text
|S|<=L,
||H^0||_2<=B.                                      (2.1)
```

In a Bernoulli shift, `H^0` and `T^kH^0` are independent whenever
`k notin S-S`, hence their correlation is zero.  There are at most `L^2`
positive lags in `S-S`.  The exact Fejer identity is

```text
||A_MH^0||_2^2
 =||H^0||_2^2/M
  +2/M^2 sum_(k=1)^(M-1)(M-k)
       Re<T^kH^0,H^0>.                             (2.2)
```

Every exceptional coefficient has absolute value at most `B^2`, and
`M-k<=M`.  Therefore

```text
||A_MH^0||_2^2<=B^2(1+2L^2)/M.                    (2.3)
```

This is exactly R-808 (1.5).  Overlaps or cancellations among the frozen
supports can only reduce `|S|` and the difference set.

For alpha mixing, a lag is `R`-bad only if it lies in one of the integer
intervals

```text
[s-t-R,s-t+R],             s,t in S.              (2.4)
```

Thus there are at most `L^2(2R+1)` bad positive lags.  With the standard
bounded covariance estimate

```text
|Cov(f,g)|<=4||f||_infinity||g||_infinity alpha(R), (2.5)
```

the factor `2` in (2.2) gives the reported `8B^2 alpha(R)` good-lag term.
The bad lags give

```text
B^2[1+2L^2(2R+1)]/M.                              (2.6)
```

First `M->infinity` at fixed `R`, then `R->infinity`, proves the uniform
claim.  R-808 explicitly assumes the required uniform alpha coefficient
for the frozen process; it does not infer it from qualitative two-fold
mixing.

---

## 3. Structured Riesz torsion lemma

Write `z=e^(2 pi i theta)`.  Each multiplier is

```text
|(1+z^(c_iq^i))/2|=|cos(pi c_iq^i theta)|.         (3.1)
```

If the infinite product has a positive limit, every factor tends to one,
so

```text
dist(c_iq^i theta,Z)->0.                           (3.2)
```

For `c_i` in a fixed finite nonzero set `C`, equation (3.2) says that
`x_i=q^i theta mod 1` approaches the finite rational set

```text
D_C={a/|c| mod 1:c in C, 0<=a<|c|}.               (3.3)
```

Choose the unique nearest `d_i in D_C` once the error is smaller than half
the separation of this finite set.  Since `x_(i+1)=q x_i`, finiteness gives
a positive separation between every false transition `d_i -> d_(i+1)` and
the true map `d -> qd mod 1`.  Hence, eventually,

```text
d_(i+1)=q d_i mod 1.                              (3.4)
```

Choose small signed lifts `x_i=d_i+e_i`.  Equations (3.4) and the smallness
of the errors give the ordinary real equality

```text
e_(i+1)=q e_i.                                     (3.5)
```

Because `q>=2` and `e_i->0`, (3.5) forces `e_i=0` from some point onward.
Thus one `q^i theta` lies in the rational set `D_C`, and `theta` is rational.
This proves the torsion conclusion, including negative coefficients.

Torsion is only a necessary condition for survival.  Some torsion points
are killed by a zero factor, while others survive; for example `q=3`,
`c_i=1`, `theta=1/3` gives one factor `1/2` followed by factors one.  Since
the torsion set is countable, dominated convergence contracts every
spectral measure with no torsion atoms.  It does not remove the invariant
atom at `z=1` isolated by the graph-cluster argument.

---

## 4. VC and metric-entropy firewall

For any `m`, assign one time coordinate `n_b` to each sign pattern
`b in {-1,1}^m`.  Construct sample sequences `x^(1),...,x^(m)` by

```text
x^(i)(n_b)=b_i.                                    (4.1)
```

The coordinate projection class realizes all `2^m` traces on those sample
points, so its VC dimension is infinite despite using one binary color.

For distinct Bernoulli coordinates,

```text
||X_n-X_m||_2^2=E(X_n-X_m)^2=2.                   (4.2)
```

Thus the orbit is an infinite `sqrt(2)`-separated set and has no finite
`epsilon`-net for `epsilon<sqrt(2)/2`.  The primary correctly attributes
the positive Bernoulli estimate to independence plus finite support, not
to finite palette entropy.

---

## 5. Fixed-color Fourier convergence and portmanteau

For the fixed finite-algebra tensor `F`, convergence of the graph joinings
gives, for every fixed lag `k`, convergence of

```text
int (F-c_j)o(T^[q])^k conjugate(F-c_j) dlambda_j.  (5.1)
```

The integrand is a fixed finite sum of rectangle functions; `c_j->c`.
Hence every Fourier coefficient of the spectral measure `sigma_j`
converges to the corresponding coefficient of `sigma_lambda`.  The zeroth
coefficients are uniformly bounded.  Density of trigonometric polynomials
in `C(T)` therefore gives ordinary weak convergence

```text
sigma_j => sigma_lambda.                           (5.2)
```

Let

```text
D_M(z)=1/M sum_(a=1)^M z^a.                       (5.3)
```

On the principal angular coordinate `|t|<=pi`,

```text
|D_M(e^(it))|<=1/[M|sin(t/2)|]<=pi/(M|t|).        (5.4)
```

Outside `|t|<R/M_j`, (5.4) is at most `pi/R`.  If the Fejer norm is at
least `delta`, then

```text
sigma_j({|t|<R/M_j})
 >=delta^2-pi^2B^2/R^2=L_R.                       (5.5)
```

For a fixed closed arc `K_epsilon={|t|<=epsilon}`, the set in (5.5) is
eventually contained in `K_epsilon`.  Therefore

```text
L_R<=limsup_j sigma_j(K_epsilon)
    <=sigma_lambda(K_epsilon),                    (5.6)
```

where the second inequality is exactly the closed-set portmanteau
inequality.  Continuity from above for the finite measure gives

```text
sigma_lambda({1})
 =lim_(epsilon downarrow 0)sigma_lambda(K_epsilon)
 >=L_R.                                            (5.7)
```

Finally `R->infinity` yields the atom at least `delta^2`.  This argument
does not use portmanteau on a moving closed set and has no reversed
inequality.

Conversely, if the invariant projection has norm `beta`, the mean ergodic
theorem in `L2(lambda)` makes the cluster Cesaro norm tend to `beta`.
For each selected length `M_l`, its squared norm is a finite weighted sum
of correlations with `|k|<M_l`.  Cofinal convergence supplies a literal
row `j_l` beyond any prescribed cutoff on which all those correlations,
and hence the norm, are close enough to retain a lower bound `beta/2`.
This proves the converse with the correct triangular order.

---

## 6. Proper-face and parity typing

Let

```text
V=P_inv^lambda(F-int F dlambda).                  (6.1)
```

For every strict original-role face `E`, conditional expectation onto the
face commutes with the diagonal action.  Therefore `E(V|E)` is invariant
on that face.  The inherited face joining is product and the finite product
of a mixing transformation is mixing, hence ergodic.  Thus `E(V|E)` is
constant; since `V` is centered, it is zero.  Any surviving atom is
orthogonal to every strict-face subspace and is correctly typed as full
top.

The dynamic parity joining shows that this typing does not imply absence.
Let `C` be a global fair sign, take `q-1` independent Bernoulli sign lanes,
and set

```text
X_t^(q)=C product_(i<q)X_t^(i).                    (6.2)
```

Every strict coordinate subcollection is a product of Bernoulli processes,
while

```text
product_(i=1)^q X_0^(i)=C                         (6.3)
```

is centered and invariant under the diagonal shift.  This is an exact
fixed-color full-top secret.  Bernoulli cylinder spraying prevents this
particular joining from being a separated off-diagonal graph cluster of
the Bernoulli shift, so it is an algebraic firewall, not the graph
counterexample excluded by the verdict.

---

## 7. Scope ledger

```text
Bernoulli finite-cylinder spraying constant;                      PASS
uniform alpha bad-lag/covariance estimate;                        PASS
structured Riesz survival implies torsion;                        PASS
finite-palette VC and metric compactness failure;                 PASS
fixed-color Fejer failure -> ordinary cluster invariant atom;     PASS
cluster invariant atom -> cofinal fixed-color Fejer failure;      PASS
proper-face productness types the atom as full top;               PASS
dynamic fixed-color parity firewall;                              PASS

finite colors alone -> uniform graph-row Fejer decay;             FALSE
proper-face productness -> no invariant full-top atom;            FALSE
dynamic parity joining -> literal graph cluster counterexample;   NOT CLAIMED

G_finite-color-off-diagonal-cluster-ergodicity;                    OPEN
G_centered-four-row-cofinal-Fejer-fusion;                          OPEN R-803

global theorem or graph-origin counterexample;                    NOT OBTAINED.
```

The audit proves no universal multiple-mixing theorem.

