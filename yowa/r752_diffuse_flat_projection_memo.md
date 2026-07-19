# R-752 memo: diffuse flat projection, sharp trace, and the graph-origin firewall

## 0. Verdict

The surviving noncompact escape is spectrally feasible at the best possible
scale.  On the persistent word space

```text
L2(sigma_q;C^N),             e_N=N^(-1/2)(1,...,1), (0.1)
```

an invariant positive contraction is a measurable field
`A_N(z)`.  If it retains flat energy `tau`, then

```text
D_N:=N^(-1)int tr A_N(z)d sigma_q(z) >=tau/N.        (0.2)
```

Equality is attained by

```text
A_N(z)=P_(e_N)                                      (0.3)
```

for almost every `z`.  If the flat is fixed exactly, every admissible field
has the block form

```text
A_N(z)=P_(e_N) direct-sum B_N(z),
0<=B_N(z)<=I_(e_N^perp),                            (0.4)
```

and

```text
D_N=N^(-1)[1+int tr B_N(z)d sigma_q(z)].            (0.5)
```

Thus the sharp condition is only an `o(N)` residual fiber trace.  No growing
fiber rank is necessary: rank one is optimal.  The required growth is in a
different sense.  Since `sigma_q` is nonatomic, every nonzero decomposable
operator is globally infinite-rank and noncompact.  Any finite-rank
approximants which recover the invariant operator must therefore have ranks
tending to infinity, but there is no lower rate comparable to `N`; abstractly
one may take that rank `o(N)`.

There is also no obstruction from conditional expectations, Markov
positivity, invariance, or proper faces.  An exact Bernoulli construction
below has

```text
R_NF_w=v_N/sqrt(N),
R_Nv_N=v_N,
D_N=1/N,                                             (0.6)
```

where `R_N` is conditional expectation onto the invariant factor generated
by the flat orbit.  Its factor-relative square is an invariant nonproduct
joining with product law on every proper physical-role marginal.  Hence it
attains (0.3) inside an actual probability/conditional-expectation model,
not merely in abstract Hilbert space.

The construction deliberately uses an all-orders-mixing Bernoulli marginal.
Its nonproduct relative square is therefore **not** an off-diagonal graph
cluster of that marginal transformation.  This is the exact provenance
firewall:

```text
abstract invariant spectral field at sharp trace;        FEASIBLE
invariant conditional expectation at sharp trace;        FEASIBLE
invariant proper-product Markov joining at sharp trace;   FEASIBLE
graph origin for this Bernoulli marginal;                 CLOSED NO
analogous origin in the actual least-failure hierarchy;   OPEN.          (0.7)
```

Consequently no rank, trace, compactness, conditional-expectation, or
proper-face argument can close the surviving route.  A successful theorem
must use the actual ordered graph histories.  No multiple-mixing theorem or
counterexample is proved here.

---

## 1. Spectral trace theorem

Normalize `||q||_2=1`, so `sigma_q` is a probability measure.  The general
case is obtained by multiplying every displayed energy by `||q||_2^2`.
On the persistent word subspace, the Koopman unitary is

```text
(Uf)(z)=z f(z),             f in L2(sigma_q;C^N).    (1.1)
```

Every bounded operator commuting with `U` is decomposable.  Let

```text
0<=A_N(z)<=I_N                                                 (1.2)
```

be the field of an invariant positive contraction.  Define

```text
T_N(A)=int <e_N,A_N(z)e_N>d sigma_q(z),

D_N(A)=N^(-1)int tr A_N(z)d sigma_q(z).              (1.3)
```

These are respectively the flat response and the averaged word diagonal.

### Proposition 1.1 (sharp response/trace inequality)

For every field (1.2),

```text
0<=T_N(A)<=N D_N(A).                                 (1.4)
```

Consequently `T_N(A)>=tau` implies `D_N(A)>=tau/N`.
The bound is sharp for every `0<=tau<=1`.

#### Proof

For a positive `N by N` matrix,

```text
<e_N,A_N(z)e_N><=tr A_N(z).                         (1.5)
```

Integrating gives (1.4).  If `a(z)` is any measurable function with
`0<=a<=1` and `int a d sigma_q=tau`, then

```text
A_N(z)=a(z)P_(e_N)                                  (1.6)
```

has `T_N=tau`, integrated trace `tau`, and
`D_N=tau/N`.  QED.

### Proposition 1.2 (classification at exact retention)

If `T_N(A)=1`, then for almost every `z`,

```text
A_N(z)e_N=e_N                                       (1.7)
```

and (0.4) holds.  Conversely every field of the form (0.4) fixes the flat.
In particular, (0.5) is exact, and

```text
D_N(A)=o(1)
 iff int tr B_N(z)d sigma_q(z)=o(N).                (1.8)
```

The minimal integrated trace is one.  Equality holds if and only if
`B_N(z)=0` almost everywhere, equivalently
`A_N(z)=P_(e_N)` almost everywhere.

#### Proof

The integrand in `T_N` lies in `[0,1]`.  Equality of its integral to one
forces `<e_N,A_N(z)e_N>=1` almost everywhere.  Since `I-A_N(z)>=0`, zero
quadratic form of `I-A_N(z)` on `e_N` implies (1.7).  Self-adjointness then
makes `C e_N` and `e_N^perp` reducing subspaces, which gives (0.4).  Taking
the trace proves (0.5) and (1.8).  QED.

The two extremal fields are therefore

```text
P_(e_N):       D_N=1/N,       no nonlinear leakage;
I_N:           D_N=1,         maximal leakage.       (1.9)
```

R-748's nonlinear leakage is exactly the integrated residual trace in
(0.5).  Spectral positivity alone permits every value between these
endpoints and gives no reason for the residual to be `o(N)`.

---

## 2. Global rank and finite approximants

### Proposition 2.1 (positive response forces noncompactness)

Assume `sigma_q` is nonatomic.  If `T_N(A)>0`, then the decomposable
operator associated with `A_N(z)` has infinite rank and is noncompact.

#### Proof

There are `epsilon>0` and a measurable set `E` of positive measure on which
`<e_N,A_N(z)e_N>>=epsilon`.  Split `E` into infinitely many disjoint sets
of positive measure and normalize the vectors `1_(E_j)e_N`.  They form an
orthonormal sequence, while their images have norms bounded below by
`epsilon`.  A compact operator cannot have this property.  Its range is
therefore also infinite dimensional.  QED.

This is the exact reconciliation of R-747 with (0.3).  The fiber rank of
`P_(e_N)` is one, but its global range is

```text
L2(sigma_q)e_N,                                     (2.1)
```

which is infinite dimensional.  The relevant requirement is diffuse global
rank, not fiber trace growth.

### 2.1 Sharp finite-window approximants

Let

```text
H_L=span{z^n:-L<=n<=L} subset L2(sigma_q),
Q_L=orthogonal projection onto H_L.                 (2.2)
```

Because `sigma_q` is continuous, the `2L+1` Laurent monomials are linearly
independent.  Put

```text
C_(N,L)=P_(e_N) tensor Q_L.                         (2.3)
```

Then `C_(N,L)` is a positive contraction of global rank `2L+1`, it fixes

```text
z^n e_N,                     |n|<=L,                (2.4)
```

and `C_(N,L)->P_(e_N) tensor I` strongly as `L->infinity`.  Any operator
which fixes every vector in (2.4) has rank at least `2L+1`, so this window
rank is sharp.

The approximants (2.3) are not invariant: finite-dimensional invariant
subspaces are forbidden by the continuous spectrum.  They show, however,
that no `N`-scale rank lower bound follows from finite-window retention.
One may choose

```text
L_N->infinity,               L_N=o(N),              (2.5)
```

and obtain growing global rank together with the desired effective scale.
If finite-rank operators converge weakly or strongly to the noncompact flat
projection, their ranks must be unbounded; a uniformly rank-`m` family has
all `(m+1)`-minors zero, and so does every weak operator limit.  No stronger
rate is forced without a quantitative orbit-window requirement.

Thus a growing finite bundle has an abstractly consistent regime:

```text
rank ->infinity,             rank=o(N).              (2.6)
```

What it cannot do is remain finite-rank after the invariant graph limit.

---

## 3. A conditional expectation attaining the minimum

Let `(X,mu,T)` be one fixed two-sided Bernoulli shift whose time-`n`
alphabet consists of countably many independent fair signs.  Fix
`N>=2,t>=2`, use the first `N` sign tracks, and on one complete arm `X^t`
write

```text
xi_(j,w,n) in {-1,1},
1<=j<=t, 1<=w<=N, n in Z.                           (3.1)
```

The arrays are independent over all indices.  Define the full-role top
words and their flat by

```text
F_(w,n)=product_(j=1)^t xi_(j,w,n),
v_n=N^(-1/2)sum_(w=1)^N F_(w,n).                    (3.2)
```

The `F_(w,n)` are iid fair signs.  Let

```text
G_N=sigma(v_n:n in Z),
R_N=E(.|G_N).                                       (3.3)
```

The factor `G_N` is invariant and `R_N` commutes with the diagonal shift.

### Proposition 3.1 (exact flat regression)

For every `w,n`,

```text
R_NF_(w,n)=v_n/sqrt(N).                             (3.4)
```

Consequently, on the cyclic word space generated by
`F_(1,0),...,F_(N,0)`, the spectral field of `R_N` is exactly
`P_(e_N)`, and

```text
R_Nv_0=v_0,

N^(-1)sum_w||R_NF_(w,0)||_2^2=1/N.                 (3.5)
```

#### Proof

At one time put `S_n=sum_wF_(w,n)`.  Permutation symmetry makes
`E(F_(w,n)|S_n)` independent of `w`; summing over `w` gives

```text
E(F_(w,n)|S_n)=S_n/N=v_n/sqrt(N).                  (3.6)
```

All other times are independent of the time-`n` word vector, so conditioning
on the complete orbit `(v_k)_k` does not change (3.6).  Equations (3.4)--
(3.5) follow.  QED.

This is an actual conditional expectation, not merely a Hilbert-positive
operator.  Its range contains the Bernoulli process `(v_n)_n`, hence is
infinite dimensional and noncompact, exactly as Proposition 2.1 requires.

### 3.2 Finite labels versus the orbit factor

The one-time variable `v_0` has only `N+1` values.  Conditional expectation
onto `sigma(v_0)` already gives (3.4) for the time-zero words, but it is not
invariant.  Closing that finite label under the shift produces the whole
process factor `G_N`, which has infinite rank.  Thus the minimal diffuse
escape can be read as

```text
finite label at one time + all of its translates
 -> noncompact invariant factor with fiber trace one.             (3.7)
```

For a finite window `[-L,L]`, the conditional expectation onto
`sigma(v_n:|n|<=L)` has finite rank at most `(N+1)^(2L+1)` and still obeys
(3.4) at time zero.  It is a lawful finite-window approximation but is not
invariant.  Letting `L->infinity` necessarily makes the global rank diverge.

---

## 4. The factor-relative square has exact proper faces

Disintegrate the complete-arm product law over `G_N`:

```text
mu^t(dy)=int kappa_z(dy)dnu_N(z),                   (4.1)
```

and form the factor-relative square

```text
rho_N(dy^0,dy^1)
 =int kappa_z(dy^0)kappa_z(dy^1)dnu_N(z).           (4.2)
```

Its complete-arm Markov operator is `R_N`.  It is invariant, positive,
unital, noncompact and nonproduct; for example

```text
int v_0(y^0)v_0(y^1)d rho_N=||v_0||_2^2=1.          (4.3)
```

### Proposition 4.1 (proper-role privacy)

Every proper marginal among the `2t` individual physical roles of
`rho_N` is the corresponding product Bernoulli law.

#### Proof

Let `I subsetneq[t]`.  Choose one omitted role `j_0`.  Conditional on all
coordinates in `I`, the missing independent signs
`xi_(j_0,w,n)` randomize every product `F_(w,n)` independently.  Hence the
entire flat process `(v_n)_n`, and therefore `G_N`, is independent of the
roles in `I`.  Equivalently,

```text
(kappa_z)^I=mu^I                      for a.e. z.    (4.4)
```

A proper subset of the two arms leaves at least one arm incomplete.  Apply
(4.4) to that arm and integrate the other conditional marginal over `z`,
exactly as in the R-425 privacy calculation.  The result is product.  QED.

Thus even the conjunction

```text
invariance + conditional expectation + Markov positivity
+ exact flat retention + minimal effective trace + all proper faces       (4.5)
```

does not force a contradiction.

---

## 5. Graph-cluster provenance remains separate

The marginal transformation in Section 3 is a Bernoulli shift and mixes of
all finite orders.  Therefore every pairwise-separated `2t`-coordinate row
of its powers converges to the product law.  The nonproduct joining
`rho_N` in (4.2) is not an off-diagonal graph cluster of this transformation.

This is not a counterexample.  It is an implication stress showing that no
argument based only on the spectral field, conditional expectation,
stationarity, Markov positivity or proper faces can establish graph origin
or rule out the sharp flat projector.

The source system may be fixed for every `N`, and the word family
`(F_w)_(w>=1)` is one nested countable family of orthogonal cyclic copies.
Nevertheless these copies are independent alphabet tracks.  They are not
the registered persistent embeddings of one fixed payload produced by the
R-730/R-749 graph hierarchy, and no claim identifies `F_w` with distinct
physical time translates of one `q`.  Forcing such an identification would
change the orbit-overlap and conditional-regression ledger.  Thus (3.4) is
a sharp multiplicity/proper-face stress, not a recursive one-`T` origin
construction.

For a hypothetical least-failure transformation, complete arms are moving
multi-coordinate blocks.  Twofold mixing controls fixed individual-role
tests but does not make their complete-arm Markov operator a two-coordinate
graph limit to which ordinary mixing can be applied.  Excluding a joining
with the structure of (4.2) from those moving graph histories requires the
same origin-sensitive input as `G_feat/G_graph+chron`.

The graph constraint also cannot be read from the field `A_N(z)` alone.
The sharp Bernoulli stress and the desired physical operator have identical
word-sector field `P_(e_N)`; their difference lies in the multiplication
algebra, address histories and nonconvex graph-cluster tag outside that
compression.

---

## 6. Exact handoff

The necessary analytic scale is now completely sharp:

```text
positive flat response tau  -> integrated fiber trace >=tau;
exact flat retention        -> trace =1+residual trace;
small effective diagonal    -> residual trace=o(N);
Rajchman invariance          -> every nonzero solution is noncompact;
finite approximants         -> global ranks must diverge, with no N-rate;
abstract feasible regime    -> rank grows but remains o(N).              (6.1)
```

Actual invariant conditional expectations and invariant proper-product
Markov joinings attain the optimum `D_N=1/N`.  Therefore the next lemma
cannot be a stronger trace inequality or a universal nonlinear-leakage
lower bound.

One surviving factorized target is:

> Along infinitely many hierarchy depths, factor the **actual entrywise
> interleaved word kernel** through a diffuse common coupling space whose
> residual fiber trace is `o(N_d)` and whose left-right flat response is
> positive, while retaining one unweighted pairwise-separated row of the
> original source.

This is R-750 `G_feat + cross-FER`.  Alternatively, one may bypass
`G_feat` with a direct R-749 AFS proof.
The Bernoulli construction proves that probability, invariance and proper
faces do not supply the missing graph tag.  Even after that tag is obtained,
the separate normalized pair-flat gate `G_split` remains.

```text
fiber-rank/trace obstruction;                       CLOSED NO
conditional-expectation obstruction;               CLOSED NO
invariant proper-face Markov obstruction;           CLOSED NO
same-one-T interleaved graph provenance;            OPEN
normalized pair-flat entrance;                      OPEN.                (6.2)
```

The classical Rokhlin multiple-mixing problem remains open.
