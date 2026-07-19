# R-741: fixed-base spectral/Riesz attack on the direct entrance

## 0. Verdict

The fixed-base restriction does not supply the uniform spectral compactness
missing in R-730/R-736.

Let `U` be the Koopman unitary of one mixing transformation, let `f` be one
fixed centered payload, and let

```text
R_m=r^(-1/2) sum_(a<r) U^(p_a(m)).                   (0.1)
```

For completed hierarchy scales `m_1,...,m_d`, put

```text
F_d=R_(m_d)...R_(m_1)f,
N=r^d,
s_u=sum_(q=1)^d p_(u_q)(m_q).                       (0.2)
```

The exact spectral multiplier is

```text
P_d(z)=N^(-1/2)sum_(u in [r]^d)z^(s_u)
      =product_(q=1)^d
         [r^(-1/2)sum_(a<r)z^(p_a(m_q))],           (0.3)

d sigma_(F_d)=|P_d|^2 d sigma_f.                    (0.4)
```

Thus each fixed `F_d` has Rajchman spectrum when `T` is mixing, but the
family need not have a common Rajchman envelope.

There is an exact same-`T` stress using one fixed observable.  Take the
two-sided Bernoulli shift, `f(x)=x_0`, the single legal separated row

```text
p_a(m)=a m,                 0<=a<r,                  (0.5)
```

and hierarchy scales `m_q=L^q` for one integer `L>4r`.  Then every word time
is distinct, `||F_d||_2=1`, and

```text
E F_d^4=3-2/r^d.                                    (0.6)
```

This is exactly the R-438 Gaussian fourth-law recursion.  Nevertheless the
newest digit gap `h_d=L^d` gives

```text
<U^(h_d)F_d,F_d>=(r-1)/r,             h_d->infinity. (0.7)
```

In spectral language,

```text
d sigma_(F_d)
 =product_(q=1)^d K_r(z^(L^q)) dm(z),                (0.8)
K_r(z)=r^(-1)|1+z+...+z^(r-1)|^2.                   (0.9)
```

These are finite generalized Riesz products.  Their Fourier coefficient at
every digit frequency is `(r-1)/r`, their density `L2` norm grows
exponentially, and the vectors have no norm-precompact subsequence.  A fixed
bounded clipping of the same `F_d` still has a positive moving-lag
correlation by the bivariate central limit theorem.

The stress is deliberately scoped.  Its Bernoulli row has product cluster,
so the centered cochannel payload in R-445 is `y=Cf=0`.  It refutes

```text
fixed base + legal complete-grid polynomials
  + proper faces + exact fourth law
    -> uniform Rajchman/compact family,                         (0.10)
```

but it does not refute a new origin-sensitive theorem using the nonzero
R-445 cochannel.  For the actual common-word direction `Y_d=B_[d]y`, the
same multiplier formula (0.3)--(0.4) holds with the diagonal Koopman unitary
on the remote product system.  The full bounded nonlinear regression
`H_(d,L)` is not a polynomial of one fixed payload, and R-445 supplies no
spectral formula or common compact envelope for it.

Accordingly the surviving entrance problem is sharper:

```text
nonzero marked cochannel origin
 -> an origin-specific common Rajchman convolution factor,
    norm-precompact response family, or an equivalent uniform tail;
                                                               OPEN
uniform Rajchman + typed compact/local lower frame
 -> R-736/R-733 conditional closure;                           PROVED
```

This is separate from the pair-diagonal P0/P1 route in R-737/R-738.  No
multiple-mixing conclusion or counterexample is claimed.

---

## 1. Exact spectral and autocorrelation formulas

Let the spectral measure of `f` be defined by

```text
rho_f(n)=<U^n f,f>=int z^n d sigma_f(z).             (1.1)
```

Because the operators in (0.1) are polynomials in the same unitary, they
commute and their product is (0.3).  Functional calculus immediately gives,
for every bounded Borel `Phi`,

```text
<Phi(U)F_d,F_d>
 =int Phi(z)|P_d(z)|^2 d sigma_f(z).                 (1.2)
```

This proves (0.4).  Expanding the multiplier gives the exact coefficient
formula

```text
<U^hF_d,F_d>
 =N^(-1)sum_(u,v in [r]^d)
      rho_f(h+s_u-s_v).                              (1.3)
```

In particular,

```text
Z_d:=||F_d||_2^2
 =N^(-1)sum_(u,v)rho_f(s_u-s_v).                    (1.4)
```

Only when `Z_d>0`, the unit-normalized spectral probability is

```text
d nu_d=Z_d^(-1)|P_d|^2 d sigma_f.                   (1.5)
```

The factor `Z_d` must not be silently set to one.  It is exactly one in the
Bernoulli orthogonal stress below; for a general mixing payload it is only a
moving norm, although the R-438 nested hierarchy limit preserves the second
moment.

If `sigma_f` is Rajchman, then every fixed measure in (0.4) is Rajchman:
`|P_d|^2` is one fixed trigonometric polynomial, so each Fourier coefficient
is a finite linear combination of translates of `hat sigma_f`.  Uniformity
in `d` does not follow because the number and location of those translates
move.

### 1.1 Exact word-gap form in a Lebesgue cyclic subspace

Suppose the shifts `(U^n f)_(n in Z)` are orthonormal, as for the Bernoulli
coordinate sign.  If the word times are distinct, then `Z_d=1`, and (1.3)
reduces to

```text
<U^hF_d,F_d>
 =N^(-1) #{(u,v):s_v-s_u=h}
 =M_d(h)/N.                                         (1.6)
```

For a general separated row and R-730's recursively selected distinct word
times, fix two newest digit labels `a!=b` and put

```text
g_d=p_b(m_d)-p_a(m_d).                               (1.7)
```

Every lower word `w in[r]^(d-1)` gives one pair

```text
(a,w) -> (b,w),                                     (1.8)
```

with gap `g_d`.  Hence

```text
M_d(g_d)>=r^(d-1)=N/r,
<U^(g_d)F_d,F_d> >=1/r.                             (1.9)
```

Row separation makes `|g_d|->infinity` after the hierarchy scales are
chosen cofinally.  Extra gap collisions only increase the Bernoulli
correlation; no mixed-radix uniqueness is needed for (1.9).

Consequently

```text
lim_(H->infinity)
 sup_(d,|h|>H)|<U^hF_d,F_d>| >=1/r.                 (1.10)
```

This is the direct failure of a common Rajchman envelope for actual
fixed-base complete-grid vectors.

---

## 2. One literal row and its Fejer--Riesz product

Take

```text
Omega={-1,1}^Z,
(Tx)_k=x_(k+1),
f(x)=x_0.                                            (2.1)
```

This is one mixing, indeed mixing-of-all-orders, transformation and one
fixed bounded centered observable.  Use the single row (0.5).  Its graph
joinings converge to the product joining, so every proper-face hypothesis is
satisfied (trivially more is true in the limit).  Choose once and for all an
integer `L>4r` and let

```text
m_q=L^q,
s_u=sum_(q=1)^d u_q L^q,
A_d={s_u:u in[r]^d}.                                 (2.2)
```

Base-`L` uniqueness makes `|A_d|=N=r^d`.  Thus

```text
F_d=N^(-1/2)sum_(n in A_d)x_n                       (2.3)
```

is a normalized sum of `N` independent fair signs.

Adding `L^q` changes digit `u_q` from `a` to `a+1` whenever `0<=a<r-1`.
There are `(r-1)r^(d-1)` such words and no others, so for every `q<=d`,

```text
<U^(L^q)F_d,F_d>=(r-1)/r.                           (2.4)
```

Equation (0.7) is the case `q=d`.

The spectral measure of `f` is Haar measure `m` on the circle.  Define the
Fejer factor

```text
K_r(z)
 =r^(-1)|sum_(a=0)^(r-1)z^a|^2
 =sum_(k=-(r-1))^(r-1)(1-|k|/r)z^k.                (2.5)
```

Equations (0.3)--(0.4) now give (0.8).  The choice `L>4r` makes every
balanced representation using coefficients `|k|<=2(r-1)` unique at its
largest nonzero digit.  It follows that

```text
hat sigma_(F_d)(L^q)=(r-1)/r,                       (2.6)

||d sigma_(F_d)/dm||_2^2
 =c_r^d,
c_r=sum_(|k|<r)(1-|k|/r)^2
    =(2r^2+1)/(3r)>1.                               (2.7)
```

The finite Riesz products converge weak-* to a generalized Riesz product
whose coefficients at `L^q` remain `(r-1)/r`.  The limit is not Rajchman,
even though every finite measure (0.8) is absolutely continuous and
Rajchman.  Rajchman measures are not closed under this moving weak-* limit.

The vectors themselves are also exactly noncompact.  If `e>d`, then
`A_d` is the slice of `A_e` whose last `e-d` digits are zero, and

```text
<F_d,F_e>=r^(-(e-d)/2).                              (2.8)
```

Every infinite subsequence therefore contains pairs with inner product
arbitrarily small and cannot be norm Cauchy.

### 2.1 A fixed bounded clipping still has the moving spike

Let `q_K(t)=max(-K,min(t,K))` for one fixed `K>0`.  The pair

```text
(F_d,U^(L^d)F_d)                                    (2.9)
```

is a triangular array of normalized independent signs with covariance
`(r-1)/r` and maximum coefficient `N^(-1/2)`.  The bivariate Lindeberg
theorem gives convergence to standard Gaussians `(G_0,G_1)` with that
correlation.  Since clipping is bounded and continuous,

```text
<U^(L^d)q_K(F_d),q_K(F_d)>
 ->E[q_K(G_0)q_K(G_1)]>0.                           (2.10)
```

The last inequality follows, for example, from the Hermite expansion of
the nonzero odd increasing function `q_K`: its covariance is a sum of
nonnegative terms `q! a_q^2 ((r-1)/r)^q` with a nonzero linear term.
Symmetry centers `q_K(F_d)`, and its norms converge to a positive constant.
After unit normalization this is a uniformly bounded family with no common
Rajchman tail.

This bounded corollary does not turn the example into the R-445 conditional
regression.  It shows only that applying one fixed clipping nonlinearity to
the fixed-base hierarchy vectors does not create spectral compactness.

---

## 3. The fourth law is exactly compatible with the failure

For `N` independent fair signs,

```text
E(sum_(j=1)^N X_j)^4=N+6 binom(N,2)=3N^2-2N.        (3.1)
```

Dividing by `N^2` proves (0.6).  Equivalently, if `M_(4,d)=E F_d^4`, then

```text
M_(4,d)=r^(-1)M_(4,d-1)+3(r-1)/r,
M_(4,0)=1,                                          (3.2)
```

and hence `M_(4,d)=3-2r^(-d)`.  This is precisely R-438 (3.3) for a
Rademacher base observable.

There is no tension between (0.6) and (0.7).  The fourth law is a scalar
same-time distributional statement.  Uniform Rajchman decay asks for
two-time correlations at a lag selected from the moving digit geometry.
Gaussianization of each scalar marginal through fourth order gives no
uniformity over such lags.

The same point holds for the higher fixed moments certified in R-446.
In the Bernoulli construction, the ordinary CLT gives convergence of every
fixed moment and of the full scalar distribution, while (0.7) remains exact.
Even a scalar CLT is therefore insufficient for a common spectral envelope.

---

## 4. Normalization firewalls

R-736 uses the convex word average

```text
A_d=N^(-1)sum_u U^(s_u).                             (4.1)
```

In the Bernoulli stress,

```text
A_df=N^(-1/2)F_d,
||A_df||_2=N^(-1/2)->0.                              (4.2)
```

Thus the R-736 Blum--Hanson theorem works perfectly.  The hierarchy vector
uses the CLT normalization `N^(-1/2)`, larger by `sqrt(N)`, and stays unit.
No estimate for (4.1) can be transferred to `F_d` after dropping this factor.

There is a second normalization distinction.  R-730's flat unordered-pair
vector has `M=N(N-1)/2` coordinates.  One signed gap orbit contains only
`O(N)` pairs and hence has `O(1/N)` pair-flat squared mass.  The vertex-flat
autocorrelation (1.6), however, divides the same multiplicity by `N`, not by
`M`, and a top digit gap contributes order one.  R-730's gap-orbit no-go and
R-741's spectral spike are compatible statements in different Hilbert
normalizations.

---

## 5. What can be said for the typed R-445 objects

Let `s=r-1`, let `V=U_T^(tensor s)` be the diagonal Koopman unitary on
`L2(mu^s)`, and let the fixed R-445 cochannel payload be

```text
y=Cf,                  tau=||y||_2>0.                (5.1)
```

At finite hierarchy scales the common-word statistic is exactly

```text
Y_(d,m)=P_d(V)y.                                     (5.2)
```

Therefore

```text
d sigma_(Y_(d,m))=|P_d|^2 d sigma_y,

<V^hY_(d,m),Y_(d,m)>
 =N^(-1)sum_(u,v)rho_y(h+s_u-s_v).                  (5.3)
```

Since `T` is mixing, `V` is mixing and `sigma_y` is Rajchman.  Thus every
fixed finite-scale vector in (5.2) is Rajchman.  Nothing in the spectral
identity makes the family uniform.  R-438 turns its nested limits into the
literal hierarchy vector `B_[d]y` and proves its norm and fourth law; those
facts do not bound the moving multipliers `|P_d|^2` in a compact spectral
class.

For a fixed clipping level, R-445 instead constructs

```text
H_(d,K)=E(Z_(d,K)|Y_d),                              (5.4)
```

with a uniform norm lower bound and positive coefficient along `Y_d`.
Although `H_(d,K)` is measurable with respect to the scalar `Y_d`, its
Doob--Dynkin function may depend on `d`.  It is not identified with
`P_d(V)h` for one fixed `h`, and the conditional expectations live in the
completed hierarchy spaces.  Hence (5.3) is not a spectral formula for
`H_(d,K)`.  An equivariant compact realization or a uniform cross-spectral
tail for these actual responses would be new origin-sensitive input.

The Bernoulli stress has product row cluster.  For every centered `f`, its
product cochannel is zero, so it does not satisfy (5.1).  Accordingly it
does not prove that the nonzero marked R-445 response lacks a special
uniform envelope.  It proves that such an envelope cannot be justified by
fixedness of the payload, commuting-polynomial form, proper faces, scalar
Gaussian moments, or bounded clipping alone.

---

## 6. Exact positive replacements and the R-476 comparison

The required positive input can be stated spectrally.  For unit-normalized
responses `G_d`, one needs

```text
omega(H)=sup_(d,|h|>H)|<U^hG_d,G_d>| ->0.            (6.1)
```

Norm precompactness in one fixed Koopman representation implies (6.1), as
proved in R-736.  Another sufficient condition is a fixed Rajchman
convolution factor:

```text
sigma_(G_d)=kappa * eta_d,
kappa Rajchman,             eta_d probability.      (6.2)
```

Indeed,

```text
|hat sigma_(G_d)(h)|
 =|hat kappa(h)hat eta_d(h)|<=|hat kappa(h)|.        (6.3)
```

The Riesz family (0.8) rules out deriving either (6.1) or (6.2) from the
formal complete-grid structure alone.

R-476 supplies a complementary, stronger spectral warning.  It constructs
one fixed mixing Gaussian automorphism with a Rajchman cyclic measure, one
fixed first-chaos vector, and literal complete-grid polynomials `p_N(U)` for
which a fresh lag `H_N` lies beyond the entire polynomial support but

```text
<p_N(U)h,U^(H_N)p_N(U)h> ->c/3>0.                   (6.4)
```

R-741 does not need that bespoke base spectrum: Haar spectrum and the
internal top-digit gap already defeat uniformity.  R-476 shows that merely
requiring the tested lag to be fresh beyond the word support would not repair
the argument either.

Neither stress is a bad off-diagonal cluster.  Both are implication stresses
inside one mixing transformation.

---

## 7. Route separation and surviving frontier

R-741 concerns the direct R-730/R-736 entrance:

```text
marked origin
 -> uniformly Rajchman/compact physically typed response family
 -> collective decay/local extraction.                         (7.1)
```

The first arrow remains open and must exploit the nonzero origin tag, not
only the complete-grid polynomial algebra.

R-737/R-738 study a different conditional route:

```text
positive normalized pi_pair coefficient (P0)
 -> normalized adjacent rematching (P1)
 -> discrete CI contradiction.                                (7.2)
```

The spectral failure here neither proves nor refutes P0 or P1.  Conversely,
the partition-rematching calculus supplies no common Rajchman factor for
(7.1).  The two routes are not globally ordered.

Final ledger:

```text
exact fixed-base spectral multiplier/autocorrelation;          PROVED
general top-digit moving spike in Bernoulli spectrum;          PROVED
literal-row Fejer--Riesz product and exact (r-1)/r spike;       PROVED
exact Gaussian fourth law with the spike;                      PROVED
fixed bounded clipping retains a moving spike;                 PROVED
same formula for the typed common direction B_[d]y;            PROVED
same formula for the nonlinear R-445 regression H_(d,K);       NOT PROVED
nonzero R-445 origin -> common Rajchman/compact envelope;       OPEN
counterexample to multiple mixing;                             NOT CLAIMED
```

**Status:** exact fixed-base no-arrow completed; the origin-sensitive
uniform spectral theorem remains open.
