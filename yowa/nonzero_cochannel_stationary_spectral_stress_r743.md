# R-743: a nonzero-cochannel stationary spectral stress

## 0. Verdict

The `y=0` firewall in the Bernoulli example of R-741 can be removed at the
level of stationary **finite word-polynomial** proper-product self-joinings.
This construction does not remove it at the completed
off-diagonal-hierarchy level.

Fix `r=s+1>=5` and `0<alpha<1`.  There is an invariant proper-product
self-joining `lambda_alpha` of `r` copies of the two-sided Bernoulli shift
such that, for the fixed target coordinate sign `f`,

```text
Cf=alpha y,          ||Cf||_2=alpha>0,               (0.1)
```

where `y` is the product of the `s` remote coordinate signs.  The diagonal
remote orbit of `y` is an orthonormal Bernoulli orbit and has Haar spectral
measure.

Use the one legal row and finite prelimit scales from R-741,

```text
p_a(m)=a m,          m_q=L^q,          L>4r.         (0.2)
```

For the normalized finite-prelimit common-word polynomial direction

```text
G_d=N^(-1/2)sum_(n in A_d)V^n y,       N=r^d,       (0.3)
```

one has

```text
||G_d||_2=1,
E G_d^4=3-2/N,
<V^(L^d)G_d,G_d>=(r-1)/r.                           (0.4)
```

Thus a fixed nonzero cochannel, stationarity, proper role faces, fixed-base
commuting word polynomials and the exact Gaussian fourth law still do not
give a common Rajchman envelope.

The failure persists for the finite stationary analogue of the bounded
nonlinear regression used by R-445.  If

```text
X_d=N^(-1/2)sum_(n in A_d) B_n y_n,
Y_d=alpha G_d,
H_(d,K)=E[q_K(X_d)|Y_d],                             (0.5)
```

where `q_K` is one fixed odd clipping, then `H_(d,K)` is already the
conditional response given all remote roles, is centered and full remote
Hoeffding-top, and

```text
liminf_d <V^(L^d)H_(d,K),H_(d,K)> >0.               (0.6)
```

Its norms also stay bounded below, so the unit-normalized regressions have no
uniform Rajchman tail.  A fixed sign response gives the same conclusion.

This is a stronger finite-prelimit implication stress than R-741, but it is
not a counterexample.  The joining `lambda_alpha` is not an off-diagonal
graph cluster of the Bernoulli shift: that shift is mixing of all orders, so
every pairwise-separated graph row converges to product.  Moreover the
vectors in (0.3)--(0.5) are finite word polynomials in one stationary
representation, not the completed R-438/R-445 hierarchy vectors.  R-743
therefore proves that a successful spectral compactness theorem must use
genuine completed-hierarchy/off-diagonal provenance, not merely stationarity,
proper faces, a nonzero cochannel and the finite polynomial formulas.  It
proves neither a bad one-`T` row nor multiple mixing.

---

## 1. The stationary noisy-parity joining

Let

```text
X={-1,1}^Z,          mu=(1/2,1/2)^(tensor Z),       (1.1)
```

with the left Bernoulli shift.  Independently for every `n in Z`, sample

```text
R_(1,n),...,R_(s,n)       iid fair signs,
B_n                       independent signs with E B_n=alpha, (1.2)
```

and set

```text
S_n=product_(j=1)^s R_(j,n),
T_n=B_n S_n.                                           (1.3)
```

The target process is `(T_n)_n`; the remote role processes are
`(R_(j,n))_n`.  Every role is an iid fair-sign process.  The joint process is
iid over `n`, hence its law `lambda_alpha` is invariant under the common
shift.

Deleting the target leaves the remote signs independent.  Deleting any
remote role makes its missing fair sign randomize `S_n`, and hence `T_n`,
independently of every retained role.  This holds independently at every
time coordinate.  Therefore every proper role marginal of `lambda_alpha` is
the corresponding product Bernoulli law.  On the full role set,

```text
E[T_0 product_j R_(j,0)]=E B_0=alpha,               (1.4)
```

so the joining is nonproduct.

For `f(x)=x_0` on the target copy and

```text
y(x_1,...,x_s)=product_j (x_j)_0,                   (1.5)
```

the cochannel is exactly

```text
Cf=E[T_0|all remote processes]=alpha y.             (1.6)
```

The diagonal remote Koopman unitary `V=U^(tensor s)` satisfies
`V^n y=S_n`.  These are iid fair signs, so `(V^n y)_(n in Z)` is orthonormal
and `sigma_y` is Haar measure.

This is an invariant self-joining of copies of the same transformation, but
not an off-diagonal graph cluster.  The distinction is the entire firewall
of the stress.

---

## 2. Exact finite-prelimit common-word spike with `Cf!=0`

Let

```text
A_d={sum_(q=1)^d u_q L^q:0<=u_q<r},
N=|A_d|=r^d.                                        (2.1)
```

Equation (0.3) is a normalized sum of `N` independent signs.  The moment
identity in (0.4) follows exactly as in R-741.  Base-`L` dissociation also
gives

```text
|A_d intersection (A_d+L^q)|=(r-1)N/r,
1<=q<=d.                                            (2.2)
```

Since the orbit of `y` is orthonormal, (2.2) proves the correlation formula
in (0.4).  The spectral density is the same finite Fejer--Riesz product

```text
d sigma_(G_d)
 =product_(q=1)^d K_r(z^(L^q))dm(z),                (2.3)
K_r(z)=r^(-1)|1+z+...+z^(r-1)|^2.                  (2.4)
```

The finite-scale cochannel direction is `Y_d=alpha G_d`; after unit
normalization it has exactly (2.3).  Hence the nonzero size
`||Cf||_2=alpha` does not attenuate the finite-prelimit moving spike.

This statement must not be transferred to the completed hierarchy.  In
R-438 the completed common-word map `I_d=A_[d]^S` is an isometric
intertwiner.  Therefore, under the depth-diagonal Koopman action,

```text
sigma_(B_[d]y)=sigma_y                               (2.5)
```

exactly.  The polynomial vector `P_d(V)y` before the nested limits and the
completed vector `B_[d]y` live in different representations.  R-743 uses
only the former stationary finite-scale model.

---

## 3. The bounded finite-prelimit R-445-type regression retains the spike

For the same address set define

```text
X_d=N^(-1/2)sum_(n in A_d)T_n
   =N^(-1/2)sum_(n in A_d)B_nS_n.                   (3.1)
```

Then

```text
E[X_d|all remote processes]=alpha G_d=Y_d.          (3.2)
```

Fix `K>0` and let `q_K(t)=max(-K,min(t,K))`.  Conditional on the vector
`(S_n)_(n in A_d)`, the variables `B_n` remain independent.  The law of
`X_d` depends on this sign vector only through its sum `sqrt(N)G_d`.
Therefore there is a deterministic odd function `psi_(N,K)` such that

```text
Z_(d,K):=E[q_K(X_d)|all remotes]
         =psi_(N,K)(G_d).                           (3.3)
```

Since `alpha!=0`, `sigma(Y_d)=sigma(G_d)`, so

```text
H_(d,K)=E[Z_(d,K)|Y_d]=Z_(d,K).                     (3.4)
```

Conditioning on any `s-1` complete remote role arrays leaves the missing
role signs fair and makes `(S_n)_(n in A_d)` an iid fair vector independent
of that coalition.  Thus every centered function of `G_d`, in particular
`H_(d,K)`, is full remote Hoeffding-top.

### Lemma 3.1 (uniform conditional Gaussian kernel)

Put

```text
psi_K(g)=E q_K(alpha g+sqrt(1-alpha^2)Z),
Z standard normal.                                  (3.5)
```

Then, uniformly over every attainable value of `G_d`,

```text
|psi_(N,K)(g)-psi_K(g)|<=C_alpha N^(-1/2).           (3.6)
```

#### Proof

Given the remote signs,

```text
X_d=alpha G_d
    +N^(-1/2)sum_(n in A_d)S_n(B_n-alpha).          (3.7)
```

The summands after the mean are independent, centered, uniformly bounded,
and their total variance is exactly `1-alpha^2`, independently of the sign
vector.  The Wasserstein Berry--Esseen estimate is `O_alpha(N^(-1/2))`.
Since `q_K` is one-Lipschitz, it gives (3.6).  QED.

Now put `h_d=L^d` and

```text
c=(r-1)/r.                                          (3.8)
```

The pair `(G_d,V^(h_d)G_d)` is a normalized triangular array of iid signs.
Its covariance is exactly `c`, by (2.2), and its largest coefficient tends
to zero.  Hence it converges to a centered standard Gaussian pair
`(G_0,G_1)` with correlation `c`.  Equations (3.3)--(3.6), boundedness and
the bivariate CLT give

```text
<V^(h_d)H_(d,K),H_(d,K)>
 ->E[psi_K(G_0)psi_K(G_1)].                          (3.9)
```

The function `psi_K` is odd, increasing and nonzero.  Its first Gaussian
Hermite coefficient is positive; Gaussian integration by parts gives

```text
E[G psi_K(G)]
 =alpha P(|Z|<K)>0.                                 (3.10)
```

Here the `Z` on the right is a standard normal, because
`alpha G+sqrt(1-alpha^2)Z` is standard normal.  Expanding `psi_K` in Hermite
chaos therefore gives

```text
E[psi_K(G_0)psi_K(G_1)]
 =sum_(q>=1) q! a_q^2 c^q>0.                        (3.11)
```

This proves (0.6).  The same limit with `h_d=0` shows
`||H_(d,K)||_2^2->E psi_K(G)^2>0`, so normalization cannot remove the spike.

For the fixed bounded Borel response `sign`, the conditional binomial kernel
is exact and converges to

```text
g ->2 Phi(alpha g/sqrt(1-alpha^2))-1.                (3.12)
```

The same Hermite argument gives another bounded moving-spike family.

---

## 4. What this stress does and does not exclude

R-741 used a genuine one-`T` Bernoulli row but had zero cochannel.  R-743
has a nonzero cochannel and an exact finite stationary proper-product
regression, but neither graph-row provenance nor the completed hierarchy.
Together they show

```text
fixed one-T word geometry without a defect                       [R741]
or
stationary proper faces + fixed nonzero cochannel without
completed off-diagonal graph origin                              [R743]
  -/-> uniform Rajchman/compact nonlinear response.              (4.1)
```

The result does not say that the missing origin-sensitive theorem is false.
An off-diagonal cluster carries ordinary-limit chronology and a single-source
graph tag absent from `lambda_alpha`; after completion, the common-word
embedding also has the isometric spectral identity (2.5).  A successful
proof may still use exactly that additional information.  No claim is made
about the spectral measure of the completed nonlinear response `H_(d,K)`.

Nor does (0.6) create a counterexample: the Bernoulli shift is mixing of all
orders, and its separated graph joinings converge to product.  The
nonproduct law `lambda_alpha` is an invariant self-joining which cannot be
obtained by the forbidden row.

The surviving spectral entrance is therefore

```text
genuine marked completed off-diagonal hierarchy
 -> a uniform spectral tail or a structured additive-energy class
    retaining the R445 lower frame;                              OPEN

uniform tail / R742 structured class + physical local/CI typing
 -> terminal decay;                                      PROVED conditionally
```

The companion checker `verify_r743_nonzero_cochannel_stationary_spectral.py`
verifies the finite joining, every proper marginal, exact cochannel, word-gap
spike, fourth moment and finite bounded sign-regression kernels.  It does not
model an ordinary-limit completion.

**Status:** primary candidate accepted in independent pre-freeze hostile
review; formal audit artifacts remain pending.  No bad one-transformation
row, multiple-mixing proof or counterexample is claimed.
