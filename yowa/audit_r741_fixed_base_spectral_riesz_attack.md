# Independent hostile audit of R-741

## 0. Verdict

**ACCEPT THE FINITE-PRELIMIT RIESZ NO-ARROW, WITH ONE MATERIAL TYPING
CORRECTION.**  The frozen R-741 calculations for one fixed Koopman vector,
the legal arithmetic row, the lacunary Fejer products, the moving digit
correlation, norm noncompactness, the fourth law, and fixed clipping are
correct.  The Bernoulli example is also correctly firewalled from the
nonzero marked cochannel: its row cluster is product and its R-445 payload is
`y=0`.

One displayed assertion in the verdict and one item in the final ledger are
false as written.  The multiplier identity

```text
d sigma_(P_d(V)y)=|P_d|^2 d sigma_y                 (0.1)
```

holds for the **finite prelimit polynomial** `Y_(d,m)=P_d(V)y`.  It does not
hold for the completed hierarchy vector

```text
Y_d=B_[d]y in L2(eta_d^(tensor s)).                  (0.2)
```

In fact R-438 gives a stronger, opposite spectral statement.  If `W_d` is
the coordinatewise Koopman unitary in the depth-`d` completed hierarchy and

```text
I_d y=A_[d]^S y=B_[d]y,
```

then `I_d` is an isometry on the centered `L2` space and intertwines `V`
with `W_d`.  Therefore

```text
<W_d^h B_[d]y,B_[d]y>=<V^h y,y>,
d sigma_(B_[d]y)=d sigma_y                           (0.3)
```

for every integer `h`.  Thus the completed common direction itself has the
same Rajchman tail at every depth.  This does **not** give a spectral formula
or a common compact realization for the nonlinear R-445 regression
`H_(d,K)`, whose Doob--Dynkin function and ambient hierarchy space move with
`d`.

The binding corrected ledger is consequently

```text
fixed finite-scale P_d(U)f Riesz stress;                         PROVED
uniform Rajchman from formal finite polynomial data alone;      FALSE
finite-prelimit Y_(d,m)=P_d(V)y multiplier formula;              PROVED
completed Y_d=B_[d]y has the same multiplier formula;            FALSE
completed Y_d has sigma_(Y_d)=sigma_y in its depth action;       PROVED
corresponding formula or uniform tail for nonlinear H_(d,K);     OPEN
nonzero marked origin supplies compactness/local CI typing;      OPEN
counterexample to multiple mixing;                              NOT CLAIMED
```

Accordingly the main Riesz calculation survives unchanged, but frozen lines
81--83, 394--397, and ledger line 502 must not be cited as a theorem about
the completed typed common direction.  No frozen primary file was edited.

---

## 1. Frozen snapshot and audit boundary

The audited primary snapshot is

```text
6b442386aa5f01bbefd6fbf0df29e6d6105a1f096e862a0eca6a4c2eb06ee17c
  fixed_base_spectral_riesz_attack_r741.md

492688fd86626f736fe6c726d51ab587f10633e1c9d1137976436fb6269d52c2
  verify_r741_fixed_base_spectral_riesz_attack.py

14c92dc5ef244976cdff1dea0ad3caf59cf0c61cdd9cc72f110a06e98bcf32ba
  fixed_base_spectral_riesz_attack_r741.sha256
```

The frozen manifest and primary checker pass.  The audit checker pins the
R-438 and R-445 reports because they determine the completed-vector type,
and it pins R-736 because the normalization and uniform-Rajchman boundary
are part of the claimed no-arrow.

The audit separates three objects which must never be identified:

```text
F_(d,m)=P_(d,m)(U)f             in L2(mu),
Y_(d,m)=P_(d,m)(V)y             in L2(mu^s),
Y_d=B_[d]y and H_(d,K)          in L2(eta_d^(tensor s)). (1.1)
```

The first two are finite polynomials in fixed Koopman representations.  The
last two are completed hierarchy variables.  Only `Y_d`, not `H_(d,K)`, is
the value of the R-438 isometric complete-grid embedding.

---

## 2. Multiplier and autocorrelation normalization

Let

```text
P_d(z)=N^(-1/2)sum_u z^(s_u),        N=r^d,
F_d=P_d(U)f.                                         (2.1)
```

Functional calculus gives, with the primary's convention
`rho_f(n)=<U^n f,f>`:

```text
<U^hF_d,F_d>
 =int z^h|P_d(z)|^2 d sigma_f(z)
 =N^(-1)sum_(u,v)rho_f(h+s_u-s_v).                  (2.2)
```

At `h=0`, the mass is

```text
Z_d=||F_d||_2^2=int |P_d|^2 d sigma_f.              (2.3)
```

Hence `|P_d|^2 sigma_f` is generally a finite spectral measure, not a
probability.  Division by `Z_d` is mandatory when a probability spectral
measure is requested.  R-741 states this firewall correctly.  In the
Bernoulli coordinate cyclic subspace, `rho_f(n)=1_(n=0)` and distinct word
times give `Z_d=1`; then

```text
<U^hF_d,F_d>
 =N^(-1)#{(u,v):s_v-s_u=h}.                         (2.4)
```

The sign in (2.4) agrees with (2.2).  The independent checker verifies the
identity both by Laurent-polynomial multiplication and by an exact cyclic
unitary model.

The normalization distinction from R-736 is also exact:

```text
A_d=N^(-1)sum_u U^(s_u),
A_df=N^(-1/2)F_d                                    (2.5)
```

in the Bernoulli stress.  Thus `||A_df||_2^2=N^(-1)` while
`||F_d||_2^2=1`.  The R-736 convex-average theorem is not contradicted.

---

## 3. The row `p_a(m)=am` and lacunary dissociation

The arithmetic row is legal for the R-438/R-730 framework:

```text
p_0(m)=0,
min_(a!=b)|p_a(m)-p_b(m)|=m ->infinity.              (3.1)
```

For `m_q=L^q` and `0<=u_q<r`,

```text
s_u=sum_(q=1)^d u_qL^q.                              (3.2)
```

Since `r<L`, ordinary base-`L` uniqueness makes the `r^d` word times
distinct.  At the digit lag `L^q`, precisely the words with `u_q<r-1`
remain in the address set after adding the lag.  There are
`(r-1)r^(d-1)` of them, so

```text
<U^(L^q)F_d,F_d>=(r-1)/r.                           (3.3)
```

The stronger assumption `L>4r` licenses every Fourier factorization used
later.  If

```text
sum_(q<=d)c_qL^q=0,       |c_q|<=4(r-1),            (3.4)
```

then the largest nonzero digit has magnitude at least `L^Q`, while the
sum of all lower magnitudes is at most

```text
4(r-1)(L^Q-L)/(L-1)<L^Q.                            (3.5)
```

This is impossible.  In particular, digit representations with
coefficients in `[-2(r-1),2(r-1)]` are injective, and the constant term of a
product of squared Fejer factors splits digitwise.  No unlicensed generic
mixed-radix assertion is used outside this explicit arithmetic row.

---

## 4. Fejer product and the exact `L2` ledger

For the Bernoulli coordinate sign, `sigma_f=m` is normalized Haar measure.
The single factor is

```text
K_r(z)=r^(-1)|sum_(a=0)^(r-1)z^a|^2
      =sum_(|k|<r)(1-|k|/r)z^k.                    (4.1)
```

Consequently

```text
d sigma_(F_d)/dm=product_(q=1)^d K_r(z^(L^q)).      (4.2)
```

Dissociation gives the coefficient at each digit frequency directly:

```text
hat sigma_(F_d)(L^q)=1-1/r=(r-1)/r.                (4.3)
```

It also gives the exact Parseval factorization

```text
||d sigma_(F_d)/dm||_2^2
 =Big[sum_(|k|<r)(1-|k|/r)^2Big]^d
 =c_r^d,
c_r=(2r^2+1)/(3r)>1.                                (4.4)
```

Thus the density family is unbounded, hence nonprecompact, in `L2(m)`.  The
weak-* Riesz-product limit is not Rajchman because its coefficients along
`L^q` stay equal to `(r-1)/r`, even though every finite density is a
trigonometric polynomial and hence Rajchman.

There is also exact vector noncompactness, independent of the growing
density norm.  If `e>d`, then `A_d` is the zero-new-digit slice of `A_e`, so

```text
<F_d,F_e>=r^(-(e-d)/2),
||F_d-F_e||_2^2=2-2r^(-(e-d)/2).                    (4.5)
```

Depth gaps in every infinite subsequence are unbounded; hence no infinite
subsequence is norm Cauchy.

---

## 5. Fourth law and fixed clipping

`F_d` is the normalized sum of `N=r^d` independent fair signs.  Therefore

```text
E F_d^4=N^(-2)[N+6 binom(N,2)]
         =3-2/N=3-2/r^d.                            (5.1)
```

This is exactly the R-438 scalar fourth recursion for a Rademacher input.
It is compatible with (3.3), because (5.1) is a one-time marginal identity
whereas (3.3) tests a lag moving with the newest digit.

For `h_d=L^d`, the two address sets have an intersection of size
`(r-1)N/r`.  Thus the pair

```text
(F_d,U^(h_d)F_d)                                    (5.2)
```

is a triangular array consisting of a shared Rademacher sum of that size
and two private sums of size `N/r`.  Every vector coefficient is
`O(N^(-1/2))`, its two variances are one, and its covariance is
`rho=(r-1)/r`.  The bivariate Lindeberg theorem therefore gives the claimed
Gaussian limit.

For fixed `K>0`, `q_K(t)=max(-K,min(t,K))` is bounded, continuous, odd, and
nonzero.  If

```text
q_K(G)=sum_(n>=0)a_n H_n(G),
```

then only odd indices occur and

```text
E[q_K(G_0)q_K(G_1)]
 =sum_(n>=1)n! a_n^2 rho^n>0,                       (5.3)
```

because `a_1=E[q_K(G)G]>0`.  Bounded convergence through the bivariate CLT
proves the positive clipped moving spike.  Symmetry centers every
`q_K(F_d)`, and its norms converge to the positive Gaussian norm, so unit
normalization retains a uniform `L-infinity` bound after absorbing the
finite initial depths.

---

## 6. The completed common direction is not the finite multiplier

This is the material correction.  Put

```text
Y=X^s,       nu=mu^s,       S=T^(times s),
V=U_S.                                               (6.1)
```

At fixed finite scales `m_1,...,m_d`, unfolding on the original product
system gives exactly

```text
Y_(d,m)=P_(d,m)(V)y,
d sigma_(Y_(d,m))=|P_(d,m)|^2d sigma_y.             (6.2)
```

This part of R-741 is correct.

After the ordered hierarchy limits are taken, however, the ambient law is
`eta_d^(tensor s)`, not `mu^s`, and the finite graph polynomial has become
the cell sum

```text
I_dy=A_[d]^S y=B_[d]y.                               (6.3)
```

R-438 Theorem 3.1 gives `||I_dz||_2=||z||_2` for every centered `z`.
Polarization makes `I_d` an isometry.  If `W_d` is the coordinatewise
action on the completed depth space, the definition of the cell pullbacks
gives

```text
W_d I_d=I_d V.                                      (6.4)
```

Combining isometry and equivariance yields, for every integer `h`,

```text
<W_d^hY_d,Y_d>
 =<I_dV^hy,I_dy>
 =<V^hy,y>.                                         (6.5)
```

Thus (0.3) follows.  The moving Riesz multipliers are a prelimit object;
they do not survive as the spectral density of the completed `B_[d]y`.
In particular, because `V` is mixing and `y` is centered,

```text
sup_d sup_(|h|>H)|<W_d^hY_d,Y_d>|
 =sup_(|h|>H)|<V^hy,y>| ->0.                        (6.6)
```

Equation (6.6) is a common autocorrelation tail across the depth-indexed
actions.  It does not by itself supply the canonical inductive-limit
embedding, norm precompactness, complete-injective address typing, or local
projective tightness required by R-736/R-733.

The frozen sentence that (0.3)--(0.4) holds for the “actual common-word
direction” and the frozen final-ledger entry claiming the same formula for
`B_[d]y` must therefore be replaced by (6.2)--(6.6).

---

## 7. Why the correction does not solve the nonlinear response

R-445 constructs, at fixed clipping level,

```text
H_(d,K)=E(Z_(d,K)|Y_d).                              (7.1)
```

It proves a uniform norm lower bound and a positive coefficient in the
direction `Y_d`.  Although (7.1) is a measurable function of the scalar
`Y_d`, Doob--Dynkin only gives

```text
H_(d,K)=g_d(Y_d)                                    (7.2)
```

for a Borel function `g_d` which may depend on `d`.  Nonlinear functional
calculus of the random variable `Y_d` is not Koopman functional calculus in
the unitary `W_d`.  Neither (6.2) nor (6.5) therefore determines
`<W_d^hH_(d,K),H_(d,K)>`.

The exact conclusion is asymmetric:

```text
the diagonal direction Y_d has a common Rajchman autocorrelation; PROVED
the actual nonlinear response H_(d,K) has one;                  OPEN
positive overlap with Y_d transfers its spectral tail to H_d;   FALSE
```

Cross terms and the orthogonal component of `H_d` are uncontrolled.  The
material correction narrows the open entrance to the genuinely nonlinear,
physically typed response; it does not close it.

---

## 8. Origin and off-diagonal firewall

For the Bernoulli shift and row `p_a(m)=am`, every fixed separated graph row
converges to the product joining.  If `f` is centered, its product
cochannel is

```text
Cf=E(f(X_0)|X_1,...,X_s)=Ef=0.                      (8.1)
```

Therefore the Riesz stress does not instantiate the R-445 hypothesis
`tau=||Cf||_2>0`, produces no marked nonproduct PI coefficient, and is not a
counterexample to multiple mixing.  Fixedness of the observable, legal row
geometry, proper product cluster, scalar fourth laws, and clipping alone do
not force finite-prelimit spectral compactness; an origin-sensitive theorem
may still exploit `Cf!=0`.

The safe final boundary is

```text
formal finite complete-grid polynomial algebra
  -/-> uniform Riesz/Rajchman control;                         PROVED

completed common direction B_[d]y
  -> the fixed spectrum sigma_y;                              PROVED

nonzero off-diagonal cochannel origin
  -> uniform tail/compact CI localization for H_(d,K);        OPEN
```

**Final audit status:** finite-prelimit core accepted; completed-vector
multiplier claim rejected and replaced by the isometric-intertwiner formula
(6.5).
