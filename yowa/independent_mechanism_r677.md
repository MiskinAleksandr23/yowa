# R677 — chronological Hellinger jump of a moving graph row

Status: **completed narrow no-go / duplicate-operation audit**.

## 0. Chosen operation

Chronologically reveal the role variables of one separated graph row and
apply the square-root likelihood (Hellinger) martingale relative to the
product of its one-role marginals.  The hoped-for mechanism is a finite
Hellinger-energy/variation argument after anchoring the last physical time.
It is not an entropy-rate saturation argument and uses no replicas, matrix
clock, spectral polymeasure, Pinsker factor, or joining classification.

The immediate overlap audit is as follows.  Merely saying that a pure-top
law has one last martingale jump overlaps the finite-partition deletion and
maximal-level paraproduct families.  R677 will count as distinct only if the
**square-root likelihood compensator** supplies a new fixed-reader or
laminar-history estimate peculiar to actual chronologically ordered graph
rows.  Otherwise this route must be registered as a Hellinger reformulation,
not a new proof mechanism.

## 1. Exact pure-top likelihood formula

Let `pi` be fair product measure on `{-1,+1}^r`.  For `|c|<=1`, put

```text
nu_c(y)=2^(-r)(1+c product_(i<r)y_i).
```

Every proper marginal of `nu_c` is `pi`, and its top moment is `c`.  If
`F_k=sigma(y_0,...,y_(k-1))` and

```text
L=dnu_c/dpi=1+c product_(i<r)y_i,
L_k=E_pi(L|F_k),
```

then the likelihood martingale is exactly

```text
L_k=1                    (0<=k<r),
L_r=1+c product_(i<r)y_i.                            (1.1)
```

Thus all Hellinger energy sits in the last chronological reveal.  Its exact
square-root jump is

```text
J(c):=E_pi (sqrt(L_r)-sqrt(L_(r-1)))^2
    =2-sqrt(1+c)-sqrt(1-c).                          (1.2)
```

In particular `J(c)>0` for `c!=0`, `J(c)=c^2/4+O(c^4)`, and
`J(c)<=2-sqrt(2)`.

## 2. Exact moving-graph origin formula

For one actual row, order its signed times

```text
t_(0,m)<...<t_(r-1,m)
```

and translate the last time to zero.  Write

```text
Y_(i,m)=f_i o T^(t_(i,m)-t_(r-1,m)),
C_m=product_(i<r-1)Y_(i,m),
Z_m=Y_(r-1,m).
```

For any finite sign factor on which the row law has density `L_m` relative
to the product reference, chronological disintegration gives the exact
last-step identity

```text
L_m/L_(r-1,m)
 = d Law(Z_m | Y_(0,m),...,Y_(r-2,m))
     / d Law(Z_m),                                    (2.1)
```

where defined.  In the pure-top limit `nu_c`, this ratio is exactly

```text
1+c C_m Z_m.                                         (2.2)
```

The actual graph information is that every `Y_(i,m)` is a translate of one
fixed role reader and all signed gaps to the anchored last role escape.
The desired new step would have to turn the moving square-root score in
(2.1) into one fixed `L^2` reader along an ordinary subsequence without a
uniform mixing rate.

## 3. First abstract stress: noisy parity

The law `nu_c` itself satisfies every proper-product marginal and retains
the full Hellinger jump `J(c)`.  Therefore no inequality using only proper
marginals, chronological order, likelihood-martingale positivity, or total
Hellinger energy can force `c=0`.  In particular, the tempting bound

```text
sum_m J(c_m)<infinity
```

is false without an additional laminar/nested relation between the row
histories: separate noisy-parity rows may each place the same positive
energy in their own last jump.

## 4. First literal graph stress in a Bernoulli shift

Take a Bernoulli shift whose site alphabet has three independent layers
`(A_n,B_n,C_n)`, with `A_n,B_n` fair and `E C_n=rho`.  For one chosen
signed row `t_0<t_1<t_2`, choose three cylinder readers (fixed for this
finite model) whose translated outputs are

```text
Y_0=A,
Y_1=B,
Y_2=ABC.
```

Then every pair is product fair and

```text
E Y_0Y_1Y_2=E C=rho.
```

For example, after setting `t_0=0`, use the appropriate coordinate offsets
so that `f_0 o T^t_0=A_0`, `f_1 o T^t_1=B_0`, and
`f_2 o T^t_2=A_0B_0C_0`.  The row law is exactly `nu_rho`, so its
chronological Hellinger jump is `J(rho)`.  This is a literal finite cylinder
construction inside an all-orders-mixing Bernoulli automorphism.  The
cylinder readers and chosen row depend on this one finite catalogue; it is
not a persistent bad family.  It nevertheless proves that finite graph
origin does not reduce the jump.

## 5. The square-jump budget is false

The natural proposed laminar estimate

```text
sum_(k<=N) E(sqrt(L_k)-sqrt(L_(k-1)))^2 <=1           (5.1 false)
```

fails even for independent likelihood increments.  Let
`epsilon_1,epsilon_2,...` be iid fair signs, fix `0<|c|<1`, and put

```text
Z_k=1+c epsilon_k,
L_k=product_(j<=k)Z_j.                               (5.2)
```

Then `(L_k)` is a positive mean-one likelihood martingale and

```text
E(sqrt(L_k)-sqrt(L_(k-1)))^2
 =E L_(k-1) E(sqrt(Z_k)-1)^2
 =J(c).                                              (5.3)
```

Consequently the left side of (5.1) is `N J(c)` and is unbounded.  The
mistake is to treat square-root likelihood increments as orthogonal
martingale differences; `sqrt(L_k)` is a supermartingale, not a martingale.

There is one exact bounded compensator, but it is only affinity telescoping.

**Lemma 5.1 (affinity-drop budget).**  Let
`F_0 subset ... subset F_N`, assume `F_0` is trivial (equivalently here,
`E(L_N|F_0)=1` almost surely), let `L_N>=0`, `E L_N=1`, and put
`L_k=E(L_N|F_k)`.  Then

```text
A_k:=E sqrt(L_k) is decreasing,
sum_(k=1)^N (A_(k-1)-A_k)=1-E sqrt(L_N)<=1.           (5.4)
```

On `{L_(k-1)>0}`, put `R_k=L_k/L_(k-1)`.  The individual drop is exactly

```text
A_(k-1)-A_k
 =E[sqrt(L_(k-1))
      (1-E(sqrt(R_k)|F_(k-1)))].                     (5.5)
```

**Proof.**  Conditional Jensen gives
`E(sqrt(L_k)|F_(k-1))<=sqrt(L_(k-1))`, so `(sqrt(L_k))`
is a supermartingale and `A_k` decreases.  Summing consecutive differences
telescopes to (5.4).  Factoring
`sqrt(L_k)=sqrt(L_(k-1))sqrt(R_k)` conditionally gives (5.5); the zero set
causes no term because a nonnegative martingale stays zero there.  QED.

For one pure-top last reveal, `L_(r-1)=1` and the affinity drop is

```text
1-(sqrt(1+c)+sqrt(1-c))/2=J(c)/2.                    (5.6)
```

For the independent-increment stress (5.2), however,
`A_k=a(c)^k`, where
`a(c)=(sqrt(1+c)+sqrt(1-c))/2`; the drops shrink geometrically and their
sum remains at most one even though the square jumps stay equal to `J(c)`.
Thus the valid compensator does not count a persistent collection of row
jumps unless those rows enter one filtration with uniformly unattenuated
pre-jump affinity.  Actual rowwise chronological histories supply no such
nested terminal likelihood.

## 6. Direct comparison with registered mechanisms

The surviving content does not define a new family.

* **R117 (Hellinger rigidity).**  R117 already proves monotonicity of
  finite-partition Hellinger affinities, their limiting formulas, and the
  product-plus-singular decomposition.  Lemma 5.1 is the sequential
  likelihood version of the same concavity/affinity monotonicity; it adds no
  origin-sensitive compactness for the singular residual.
* **R183 (adjacent coupled-noise entropy/KL no-go).**  R183 tracks an entire
  soft parity defect through a coupled noise family and shows that its
  entropy/KL curve is a scalar tautology with one sublinear budget.  It is
  adjacent evidence rather than direct Hellinger provenance; the exact
  affinity comparison comes from R117/R189.
* **R189 (orthogonal-face information).**  Under much stronger recursive
  face identities, R189 obtains affinity squaring and exponential
  chi-square/relative-entropy growth.  Even those estimates do not force
  the coefficient to vanish because ambient information grows.  A single
  chronological row has less structure.
* **R224 (deletion martingales).**  R224 already proves that a least failed
  row is one pure highest-order conditional-prediction jump after all proper
  deletions vanish.  Equations (1.1)--(2.2) are its square-root-likelihood
  reparameterization.  The fixed remote-tail envelope there is stronger
  than the present moving Hellinger score.
* **R669 (maximal-level paraproducts).**  R669 already identifies the escape
  of a pure top jump to moving filtration levels and shows why fixed-shell
  energy estimates do not give tightness.  Replacing quadratic/paraproduct
  energy by Hellinger affinity leaves exactly the same moving-level loss.

## 7. Final verdict

The pure-top likelihood and last-jump formulas, the arbitrary signed
chronological anchoring, and both stresses are exact.  The proposed
square-jump budget is explicitly false by (5.2)--(5.3).  The corrected
affinity-drop budget (5.4)--(5.5) is already contained in the registered
Hellinger/deletion mechanisms and attenuates under repeated likelihood
increments.  Finite Bernoulli graph origin does not improve it.

Therefore R677 is frozen as a **duplicate no-go**, not left open as a
laminarization program.  Reopening would require a new graph-origin
identity that places infinitely many row scores into one fixed likelihood
filtration while preserving a uniform pre-jump affinity; asserting that
identity without a construction would be the same fixed-reader uniformity
gap, not progress toward the target.
