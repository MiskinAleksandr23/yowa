# R-650: stationary priority fields and Palm localization of coalition flux

## Status and conclusion

This report tests the following operation on a least-order bad row.  Add an
independent iid continuous priority at every physical orbit site.  For every
common translate of one bad shape, reveal the roles in priority order and
send the last martingale increment to the physical site with maximal
priority.  Then root the resulting marked incidence process at a typical
terminal site.

The operation has an exact stationary content.  For a role-labelled shape
`D={d_1,...,d_r}`, let `S` be the **one global hypothesis label** in the
balanced mixture of the source name process and its iid-site comparison.  If

\[
 \delta_{a,i}=E(S\mid X_{a+D})-E(S\mid X_{a+D\setminus\{a+d_i\}})
\]

is the increment when role `i` is last, put

\[
 q_D={1\over r}\sum_i\|\delta_{0,i}\|_2^2.
\]

The incoming scalar energy `H_0`, signed flux `F_0`, and priority-fibre
average `G_0` constructed below satisfy

\[
 EH_0=q_D,\qquad E(SF_0)=E(SG_0)=q_D,                 \tag{0.1}
\]

and

\[
 E_{\mathbb P}G_0-E_{\mathbb P_0}G_0=2q_D.          \tag{0.2}
\]

Here `G_0` is a fixed bounded base observable for this one shape, but it is
measurable on the whole moving difference bouquet `D-D`.  It is not a
proper-role reader.  Under the terminal Palm law the role is uniform, the
terminal priority has the `Beta(r,1)` law, and the data law is unchanged.
The Palm terminal increment has energy `q_D`, but its conditional expectation
on the entire preterminal coalition is zero.  In the pure-top limit its
conditional expectation on the terminal coordinate is also zero.  Thus
Palm rooting locates a scalar and a full-context vector at a site; it does not
make the vector site-measurable.

There is one further genuine positive lemma.  Conditional on the data,

\[
 E_U(F_0^2\mid X)=\sum_{i,j}K_D(i,j)c_i(X)c_j(X),
 \qquad
 K_D(i,j)={1\over |(D-d_i)\cup(D-d_j)|},              \tag{0.3}
\]

where `c_i=delta_(-d_i,i)`.  The matrix is the Gram matrix of the terminal
priority indicators.  For distinct role sites it is strictly positive
definite.  If `D` is Sidon, then

\[
 \|F_0\|_2^2\ge {r-1\over 2r-1}q_D.                 \tag{0.4}
\]

So priority merging need not cancel the signed flux.  Nevertheless `F_0` is
only certified measurable on the full `D-D` bouquet, and hard parity, soft
quasigroup laws, and a primitive Markov recurrence make all proper-role
projections vanish while (0.1)--(0.4) remain positive.

Several shapes do not close the gap.  Pooling `M` shapes has Palm intensity
`M`; after normalization a typical shape has mass `1/M`.  Positive
nonsummable weights preserve a common rank-one `S` component, so even
square-summable weights need not give an `L2`-convergent signed series.
Independent mean-zero signs restore the diagonal square function but erase
the hypothesis covariance on fibre averaging.  Normalized positive averages
remain bounded and keep a fixed `S` covariance, but every fixed shape is
attenuated to zero and weak limits may simply recover the full-path component
label.  An exact stationary independent-lane model realizes precisely this
behavior.

The first missing assertion is therefore an origin-sensitive
**difference-bouquet deletion/compactness theorem**: from the bounded moving
readers `G_(D_m)` for one fixed finite name and a pairwise-escaping bad row,
with a persistent gap (0.2), extract fixed bounded readers on fewer than `r`
separated orbit roles.  Such a theorem immediately contradicts least-order
minimality and is target-sufficient.  Mass transport, Palm conditioning,
bounded load, optional stopping, truncation, and square functions prove no
such deletion.  No unrestricted theorem or counterexample is claimed.

## 1. One global stationary experiment and its local posteriors

Let `r>=3`.  Let `T` be an invertible probability-preserving transformation,
mixing through order `r-1`, and let a least bad row have fixed finite role readers.
Bundle all of them into one finite stationary name

\[
             Z_n=Z_0\circ T^n\in A,
\]

and retain fixed maps `phi_i:A -> A_i`.  A role-labelled finite shape is an
injective tuple

\[
       D=(d_1,\ldots,d_r)\in\mathbb Z^r.              \tag{1.1}
\]

At start `a`, write

\[
       Y_{a,i}=\phi_i(Z_{a+d_i}),\qquad
       Y_{a,A}=(Y_{a,i})_{i\in A}.                    \tag{1.2}
\]

Let `mathbb P` be the stationary law of the full `A^Z` name process.  Let
`kappa` be its one-site law and let

\[
                    \mathbb P_0=\kappa^{\mathbb Z}   \tag{1.3}
\]

be the iid-site comparison.  This choice preserves every same-site relation
among the bundled role names; selected roles at distinct physical sites are
independent under `mathbb P_0` and have the correct marginals.

Form the stationary balanced experiment

\[
 \widehat{\mathbb P}(S=+1,\,dZ)={1\over2}\mathbb P(dZ),\qquad
 \widehat{\mathbb P}(S=-1,\,dZ)={1\over2}\mathbb P_0(dZ).              \tag{1.4}
\]

The label `S` is fixed by the shift and is shared by **all** starts and all
shapes.  It must not be confused with an independently resampled label for
each local occurrence.  The full-path posterior `E(S | sigma(Z_n:n in Z))`
is also different from every finite-shape posterior below.  When the two
stationary ergodic component laws are distinct, their mutual singularity
makes the full-path posterior equal to `S`; this fact is global and is not a
role deletion.

For `A subset [r]`, set

\[
 {\cal F}_{a,A}=\sigma(Y_{a,i}:i\in A),\qquad
 \eta_{a,A}=E(S\mid {\cal F}_{a,A}),\qquad
 \eta_a=\eta_{a,[r]}.                                 \tag{1.5}
\]

If `lambda_D` and `pi_D` are the `Y_(0,[r])` laws under `mathbb P` and
`mathbb P_0`, and `nu_D=(lambda_D+pi_D)/2`, then

\[
 \eta_0(y)={d\lambda_D-d\pi_D\over d\lambda_D+d\pi_D}(y),             \tag{1.6}
\]

and the analogous marginal formula holds for every `eta_(0,A)`.  All norms
in the local experiment are under `nu_D`, equivalently under
`widehat mathbb P`.

For role `i`, define the terminal edge

\[
        \delta_{a,i}=\eta_a-\eta_{a,-i}.              \tag{1.7}
\]

This is exactly the last martingale increment when role `i` is revealed
last.  Nested-projection orthogonality gives

\[
 E(\delta_{a,i}\mid{\cal F}_{a,-i})=0,
 \qquad
 \|\delta_{a,i}\|_2^2=\|\eta_a\|_2^2-\|\eta_{a,-i}\|_2^2,            \tag{1.8}
\]

and, since `delta_(a,i)` is `F_(a,[r])`-measurable,

\[
             E(S\delta_{a,i})=\|\delta_{a,i}\|_2^2.                  \tag{1.9}
\]

The last identity is the terminal energy/covariance identity; it uses the
one global label in (1.4).

Define

\[
 q_D={1\over r}\sum_{i=1}^r\|\delta_{0,i}\|_2^2
     =\|\eta_0\|_2^2-{1\over r}\sum_i\|\eta_{0,-i}\|_2^2.            \tag{1.10}
\]

For total variation in the convention
`d_TV(alpha,beta)=(1/2)||alpha-beta||_1`, put

\[
 \tau_D=d_{\rm TV}(\lambda_D,\pi_D),\qquad
 \epsilon_{D,i}=d_{\rm TV}((\lambda_D)_{-i},(\pi_D)_{-i}).            \tag{1.11}
\]

The posterior inequalities `||eta||_2^2 >= d_TV^2` and
`||eta_A||_2^2 <= d_TV(lambda_A,pi_A)` yield

\[
 q_D\ge \tau_D^2-{1\over r}\sum_i\epsilon_{D,i}.      \tag{1.12}
\]

Consequently, along a least bad finite-name row with an indicator defect
`rho>0`,

\[
                  \liminf_m q_{D_m}\ge\rho^2.         \tag{1.13}
\]

For a general test bounded by one, replace `rho^2` by `rho^2/4`.

## 2. Priority transport and exact finite identities

Adjoin iid `U_n ~ Uniform(0,1)`, independent of `(S,Z)`.  Continuity makes

\[
 I_a=\mathop{\rm argmax}_{1\le i\le r}U_{a+d_i},
 \qquad J_a=a+d_{I_a}                                  \tag{2.1}
\]

unique.  The occurrence rooted at `a` sends its terminal increment and its
square to `J_a`.

At a physical site `n`, keep the terminal-role channels separate:

\[
 V_{n,i}=1_{\{I_{n-d_i}=i\}}\delta_{n-d_i,i},\qquad
 V_n=(V_{n,1},\ldots,V_{n,r}).                         \tag{2.2}
\]

The scalar energy and signed merged flux are

\[
 H_n=\sum_i V_{n,i}^2,\qquad F_n=\sum_iV_{n,i}.        \tag{2.3}
\]

The distinction is essential:

\[
              H_n=\|V_n\|_{\ell^2}^2
\]

is a scalar allocation, while `V_n` is a vector of full-context functions.
Attaching a component to a physical site does not put that component in the
one-site sigma-algebra.

### Theorem 2.1 (finite mass transport and covariance preservation)

For every fixed shape,

\[
 EH_0=q_D,qquad E(SF_0)=q_D,qquad EF_0=0.            \tag{2.4}
\]

Moreover the priority-fibre average

\[
 G_0:=E_U(F_0\mid Z)
     ={1\over r}\sum_{i=1}^r\delta_{-d_i,i}           \tag{2.5}
\]

satisfies

\[
 \|G_0\|_\infty\le2,\qquad E(SG_0)=q_D,qquad
 E_{\mathbb P}G_0-E_{\mathbb P_0}G_0=2q_D.            \tag{2.6}
\]

#### Proof

Each priority role is maximal with probability `1/r`, independently of the
data.  Stationarity and (1.9) therefore give

\[
 EH_0={1\over r}\sum_iE\delta_{-d_i,i}^2=q_D,
\]

and the identical calculation with `S delta` gives `E(SF_0)=q_D`.
Every conditional expectation in (1.7) has mean zero, hence `EF_0=0`.
Fibre averaging replaces each terminal indicator by `1/r`, proving (2.5).
The bound follows from `|delta|<=2`; its covariance is unchanged.  Finally,
from (1.4),

\[
 E(SG_0)={1\over2}(E_{\mathbb P}G_0-E_{\mathbb P_0}G_0),
\]

which proves (2.6).  `square`

The support of (2.5) is contained in

\[
     \bigcup_i(D-d_i)=D-D.                            \tag{2.7}
\]

Thus (2.6) is a fixed bounded **difference-bouquet separator for one fixed
shape**.  When `D=D_m` moves, so does `D_m-D_m`.  A difference of expectations
between two stationary process laws is not a correlation among fewer than
`r` fixed readers in the original process.

### Exact many-translate ledger

For every finite start set `A subset Z`, pathwise,

\[
 \sum_{a\in A}\delta_{a,I_a}^2
 =\sum_{n\in\mathbb Z}\sum_{a\in A}1_{\{J_a=n\}}
          \delta_{a,I_a}^2,                           \tag{2.8}
\]

and the same identity holds without the squares.  This is finite
conservation, not merely conservation in expectation.

Translate `D` so that `min D=0`, put `K=max D`, and take
`A_N={0,...,N-1}`.  Since `J_a in [a,a+K]`, at most `2K` starts cross the two
boundaries.  Hence

\[
 \left|\sum_{n\in A_N}H_n-
       \sum_{a\in A_N}\delta_{a,I_a}^2\right|\le8K,   \tag{2.9}
\]

and

\[
 \left|\sum_{n\in A_N}F_n-
       \sum_{a\in A_N}\delta_{a,I_a}\right|\le4K.    \tag{2.10}
\]

No ergodic theorem is used.  Dividing by `N` and taking expectations gives
the usual mass-transport identity.  Birkhoff averages may converge to a
component-dependent quantity because the mixture (1.4) retains `S`.

## 3. The exact terminal Palm law

Let the terminal point process count multiplicity:

\[
             N(n)=\sum_i1_{\{I_{n-d_i}=i\}}.          \tag{3.1}
\]

It has bounded load `N(n)<=r` and intensity

\[
                         EN(0)=1.                     \tag{3.2}
\]

Its Palm expectation, including the terminal role as a mark, is

\[
 E^\circ f
   =E\sum_{i=1}^r1_{\{I_{-d_i}=i\}}
       f(i,\hbox{the occurrence }-d_i+D\hbox{ rooted at }0).           \tag{3.3}
\]

There is no denominator because the intensity is one.

### Proposition 3.1 (Palm disintegration)

Under `P^circ`:

\[
 P^\circ(I=i)={1\over r},\qquad
 P^\circ(U_0\le u\mid I=i)=u^r,                       \tag{3.4}
\]

so `U_0 | I=i` has density `r u^(r-1)`.  Conditional on `I=i`, the
occurrence data still have law `nu_D` and are independent of all priority
inequalities.  If `Delta` denotes the transported terminal increment, then

\[
 E^\circ\Delta^2=q_D,                                  \tag{3.5}
\]

and, for every `i`,

\[
 E^\circ(\Delta\mid I=i,{\cal F}_{-i},U)=0.            \tag{3.6}
\]

For the terminal coordinate,

\[
 E^\circ(\Delta\mid I=i,Y_i,U)
       =\eta_i-E(\eta_{-i}\mid Y_i).                  \tag{3.7}
\]

Consequently

\[
 \|E^\circ(\Delta\mid I=i,Y_i,U)\|_2
 \le \sqrt{d_{\rm TV}(\lambda_i,\pi_i)}
      +\sqrt{d_{\rm TV}(\lambda_{-i},\pi_{-i})}.      \tag{3.8}
\]

If every proper marginal is product, both (3.6) and (3.7) are identically
zero while (3.5) can be positive.

#### Proof

The event in the `i`th Palm summand says that `U_0` is the largest of `r`
iid continuous variables, so it has probability `1/r`.  Also

\[
 P(U_0\le u,\ U_0\hbox{ is maximal})=
       \int_0^u t^{r-1}dt={u^r\over r},
\]

which proves (3.4).  Terminal events use only the independent priority
field, so they do not change the data law.  Equations (3.5) and (3.6) now
follow from (1.8), averaged uniformly over `i`.  Projection of (1.7) onto
`Y_i` gives (3.7).  Conditional expectation is a contraction, and the local
posterior bounds give (3.8).  `square`

Palm conditioning therefore does not reveal the increment.  It only says
where an increment, still requiring all roles, has been deposited.

### Energy-biased Palm is circular

If `q_D>0`, one can define

\[
        {d\mathbb P^{\circ,E}\over d\mathbb P^\circ}
                  ={\Delta^2\over q_D}.              \tag{3.9}
\]

This is not a Palm law of the independent terminal process.  Its selection
weight is the full-coalition random variable one is trying to delete.
Pulling a reader back to the original law reintroduces `Delta^2`.

The distinction is not cosmetic.  In every hard or soft quasigroup law of
Section 7, the density in (3.9) is a function only of whether the full
quasigroup relation holds.  Every proper assignment has exactly the same
number of relation completions.  Hence every proper marginal under
`P^(circ,E)` is still product, and every proper conditional expectation of a
centered score depending only on the quasigroup-relation indicator is zero.
Data-dependent Palm bias has encoded a full relation, not produced a
proper-role signal.

## 4. A signed square survives merging, but remains a bouquet

For the occurrence ending at zero in role `i`, define its physical context

\[
 E_i=D-d_i,\qquad B_i=E_i\setminus\{0\},              \tag{4.1}
\]

and set `c_i=delta_(-d_i,i)`.  Its terminal event is

\[
 A_i=\{U_0>\max_{v\in B_i}U_v\}.                      \tag{4.2}
\]

Thus `F_0=sum_i 1_(A_i)c_i`.

### Theorem 4.1 (priority Gram kernel)

Conditional on the data,

\[
 E_U(H_0\mid Z)={1\over r}\sum_i c_i^2,               \tag{4.3}
\]

and

\[
 E_U(F_0^2\mid Z)=c^T K_Dc,\qquad
 K_D(i,j)=P(A_i\cap A_j)
          ={1\over|E_i\cup E_j|}.                     \tag{4.4}
\]

The matrix `K_D` is always positive semidefinite because it is the Gram
matrix of `(1_(A_i))`.  If the contexts `E_i` are distinct, it is positive
definite.  In particular this holds for an injective finite shape `D`: an
equality `D-d_i=D-d_j` would make a nonempty finite set invariant under the
nonzero translation `d_i-d_j`.
Writing `k_D=lambda_min(K_D)>0`,

\[
             \|F_0\|_2^2\ge r k_D q_D.               \tag{4.5}
\]

For a family of several shapes, the same Gram formula holds after indexing
all terminal contexts.  It is positive definite after duplicate contexts
are merged; no uniform lower eigenvalue is asserted for an arbitrary growing
family.

#### Proof

The diagonal probability is `1/r`.  Both `A_i` and `A_j` occur exactly when
`U_0` is largest on `E_i union E_j`, proving (4.4).  For strict positivity,
suppose `sum_i a_i1_(A_i)=0` almost surely.  Conditional on `U_0=u in (0,1)`,

\[
       1_{A_i}=\prod_{v\in B_i}1_{\{U_v<u\}}.          \tag{4.6}
\]

The bits on the finite union of the `B_i` are independent Bernoulli(`u`)
and have full support on their Boolean cube.  Distinct Boolean monomials are
linearly independent as functions on that cube.  Thus all `a_i=0` whenever
the `B_i`, equivalently the `E_i`, are distinct.  This proves positive
definiteness.  Integrating its pointwise quadratic lower bound and using
(4.3) gives (4.5).  `square`

### Corollary 4.2 (Sidon shape)

Suppose all nonzero ordered differences in `D` are distinct.  Then for
`i != j`, `E_i intersection E_j={0}`, and

\[
 K_D(i,i)={1\over r},\qquad K_D(i,j)={1\over2r-1}.     \tag{4.7}
\]

The eigenvalue perpendicular to the all-ones vector is

\[
 {1\over r}-{1\over2r-1}={r-1\over r(2r-1)}.
\]

Therefore

\[
             \|F_0\|_2^2\ge {r-1\over2r-1}q_D.       \tag{4.8}
\]

This is a real signed-vector conclusion, stronger than the scalar identity
`EH_0=q_D`.  It still has no order-lowering content: `F_0` is only known to
be measurable on `D-D`, whose Sidon cardinality is `r(r-1)+1`.

## 5. Bounded load and optional stopping do not delete a role

### 5.1 Independent or preterminal thinning

A fixed shape already has load at most `r`.  Suppose a selector `C_(a,i)`
keeps a subfamily and enforces any smaller deterministic load bound.  If
`C_(a,i)` is bounded and measurable with respect to
`F_(a,-i) join sigma(U)`--so it uses priorities and only the preterminal
roles of that occurrence--then

\[
 E(C_{a,i}\delta_{a,i}\mid {\cal F}_{a,-i},U)=0       \tag{5.1}
\]

by (1.8).  This conclusion applies to each fixed occurrence and terminal
type.  A finite or `L2`-convergent sum inherits it only when every summand is
orthogonal to the same target sigma-algebra.  Arbitrary sums over translates
or terminal types need not inherit an occurrence-specific conditional-zero
identity; for them (5.1) supplies only the individual orthogonalities and the
unconditional energy ledger.  Thus tag-only or own-preterminal thinning can
discard scalar energy without making an individual retained increment a
proper reader, but (5.1) alone does not settle whether a merged sum has a
proper projection.  If the selector for an occurrence examines its terminal
value or `delta` itself, it has used the full coalition; energy-proportional
selection is exactly (3.9).

### 5.2 Optional stopping

Expose the priority order at time zero and let

\[
 {\cal H}_k=\sigma(U,\hbox{the first }k\hbox{ revealed role values}),
 \qquad M_k=E(S\mid{\cal H}_k).                       \tag{5.2}
\]

Independence of the priorities gives `M_k=eta_(A_k)`.  If every proper
marginal is product, then

\[
                  M_k=0\quad(k<r),\qquad M_r=\eta.    \tag{5.3}
\]

Consequently every stopping time `tau<=r-1` satisfies `M_tau=0`.  More
quantitatively, if

\[
 \epsilon=\max_{A\subsetneq[r]}d_{\rm TV}(\lambda_A,\pi_A),
\]

then any such stopping time obeys

\[
 \|M_\tau\|_2^2
 \le\sum_{A\subsetneq[r]}\|\eta_A\|_2^2
 \le(2^r-1)\epsilon.                                  \tag{5.4}
\]

Indeed the disjoint events on which stopping occurs with revealed set `A`
multiply `eta_A`; dropping each event gives the displayed bound.  Stopping
at `r` retains the full context.  Also the last increment is orthogonal to
every bounded preterminal test:

\[
          E(\delta_{a,i}B)=0
 \quad(B\in L^\infty({\cal F}_{a,-i}\vee\sigma(U))).  \tag{5.5}
\]

Optional stopping therefore localizes the time at which the secret appears,
not the sigma-algebra in which it is measurable.

### 5.3 Truncation

For one shape `F_0` is already bounded by `2r`.  Truncating a many-shape
series can give a bounded full-bouquet function, but truncation supplies no
projection identity.  The stationary Walsh model in Section 8 is sharper:
there `F_0=X_0R`, with `R` conditionally symmetric and independent of
`X_0`.  For every odd clipping function `psi`,

\[
 E(\psi(F_0)\mid X_0,U)=0,
 \qquad
 E(\psi(F_0)\mid (X_n)_{n\ne0},U)=0.                 \tag{5.6}
\]

Thus even nonlinear bounded odd clipping retains no central or complementary
reader.  Absolute-value truncations retain scalar magnitude and erase the
sign.

## 6. Several shapes, Palm intensity, and weights

Let `D_m`, `1<=m<=M`, be fixed role-labelled shapes in the same global
experiment (1.4).  Define `q_m,F_(m,0),G_(m,0)` by the preceding sections.
Every identity uses the same `S`.

### 6.1 Pooled Palm laws

The unweighted union of the `M` terminal incidence processes has intensity
`M`.  Its normalized Palm law satisfies

\[
 P_M^\circ(\hbox{shape}=m)={1\over M},\qquad
 E_M^\circ\Delta^2={1\over M}\sum_{m=1}^Mq_m.         \tag{6.1}
\]

Thus a persistent lower bound on the `q_m` is not attenuated as a scalar
average, but every fixed shape mark has Palm probability `1/M` and vanishes
as `M -> infinity`.

More generally, for nonnegative incidence weights `a_m` and
`A_M=sum_(m<=M)a_m>0`,

\[
 P_{M,a}^\circ(\hbox{shape}=m)={a_m\over A_M},\qquad
 E_{M,a}^\circ\Delta^2={\sum_{m\le M} a_mq_m\over A_M}.\tag{6.2}
\]

If `A_M -> infinity`, every fixed finite set of shape marks has Palm mass
tending to zero.  If additionally
`max_(m<=M)a_m/A_M -> 0`, no moving shape atom dominates either.  Infinite
total intensity does not by itself decide almost-sure local finiteness, but
it does preclude normalizing the raw infinite Campbell measure to a Palm
probability without a further finite-intensity weighting.

### 6.2 Coherent signed sums

For arbitrary finite real weights,

\[
 B_M=\sum_{m=1}^Mw_mG_{m,0}
\]

obeys the exact common-label identity

\[
 E(SB_M)=\sum_{m=1}^Mw_mq_m,qquad
 \|B_M\|_2\ge\left|\sum_{m=1}^Mw_mq_m\right|.         \tag{6.3}
\]

This is the cross-shape term which a diagonal square function misses.  If
`q_m>=q_*>0` and `w_m>=0`, then

\[
                  \|B_M\|_2\ge q_*\sum_{m=1}^Mw_m.   \tag{6.4}
\]

Hence `sum w_m^2<infinity` does **not** imply convergence when
`sum w_m=infinity`: all shape fluxes share a coherent rank-one `S` mode.

If instead `w in ell^1`, then `sum w_mG_m` converges in `L-infinity`, but it
is simply one bounded infinite-difference-bouquet composite; it is a
separator exactly when `sum_m w_mq_m` is nonzero.  It has not become a
proper-role correlation.  If `w_m>=0`, `A_M=sum_(m<=M)w_m -> infinity`, the
convex averages

\[
             \overline G_M={1\over A_M}\sum_{m\le M}w_mG_m             \tag{6.5}
\]

satisfy

\[
 \|\overline G_M\|_\infty\le2,qquad
 E(S\overline G_M)\ge q_*.                            \tag{6.6}
\]

Weak-star compactness gives a bounded separator, but not finite-role
support.  Section 8 gives an exact stationary model in which the equal-weight
averages converge to a multiple of the full component label `S`.

### 6.3 Diagonal square functions and independent signs

For vector coefficients `w_m`, the natural diagonal energy is

\[
       {\cal Q}_M=\sum_{m\le M}w_m^2H_{m,0},\qquad
       E{\cal Q}_M=\sum_{m\le M}w_m^2q_m.             \tag{6.7}
\]

It is finite in `L1` for `w in ell^2` and bounded `q_m`.  But it omits all
cross terms in `|sum w_mF_m|^2`; (6.3) proves that those terms can dominate.

Adjoin independent mean-zero Rademacher shape signs `epsilon_m`.  For every
finite `M`,

\[
 E_\epsilon\left\|\sum_{m\le M}w_m\epsilon_mF_m\right\|_2^2
       =\sum_{m\le M}w_m^2\|F_m\|_2^2.               \tag{6.8}
\]

This supplies `L2` convergence under the corresponding square summability.
It simultaneously gives

\[
 E_{\epsilon,U}(\epsilon_mF_m\mid Z)=0,
 \qquad E(S\epsilon_mF_m)=0.                          \tag{6.9}
\]

The orthogonalized series is auxiliary tag noise.  Fixing one sign
realization may leave a bounded-after-truncation infinite-context separator,
but no proper-role measurability or ordinary lower-order row follows.

These formulas isolate the weight trichotomy.

* `ell^1`: a bounded full-context composite exists, with no deletion.
* `ell^2 minus ell^1`: diagonal/randomized energy can converge, while the
  nonnegative coherent series diverges because of (6.4).
* Outside `ell^2`: the natural diagonal square-function partial sums have
  means tending to infinity when `inf q_m>0`.  Separately, any positive
  averaging normalization with `A_M -> infinity` dilutes every fixed shape.

## 7. Exact parity and quasigroup audit

Let `G=Z/qZ`, `q>=2`, and let `R subset G^r` be an `r`-ary quasigroup
relation: after any `r-1` coordinates are fixed, there is exactly one
completion in the missing coordinate.  Put

\[
 \pi(x)=q^{-r},\qquad K(x)=q1_R(x)-1,
\]

and, for `-1/(q-1)<=theta<=1`,

\[
                  \lambda_\theta(x)=\pi(x)(1+\theta K(x)).             \tag{7.1}
\]

Every proper marginal is exactly product.  The balanced-experiment
posterior is

\[
 \eta(x)={\theta K(x)\over2+\theta K(x)}
 =\begin{cases}
 {\theta(q-1)\over2+\theta(q-1)},&x\in R,\\[1mm]
 {-\theta\over2-\theta},&x\notin R,
 \end{cases}                                           \tag{7.2}
\]

and

\[
 d_{\rm TV}(\lambda_\theta,\pi)={|\theta|(q-1)\over q},
 \qquad
 \|\eta\|_2^2={\theta^2(q-1)\over
      (2-\theta)(2+\theta(q-1))}.                     \tag{7.3}
\]

Since every proper posterior is zero,

\[
       \delta_i=\eta,qquad q_D=\|\eta\|_2^2>0
       \quad(\theta\ne0),                             \tag{7.4}
\]

but all terminal-site, preterminal, and other proper-coalition Palm
projections vanish.  At `theta=1` this is the hard quasigroup; `q=2` is hard
parity.  Interior `theta` gives full-support soft parity/quasigroup laws.
They saturate the all-at-last-role mechanism rather than merely making an
inequality non-sharp.

The energy-Palm claim after (3.9) follows directly here.  Relative to `pi`,

\[
 \eta^2d\nu={\theta^2K^2\over2(2+\theta K)}d\pi.       \tag{7.5}
\]

For a fixed proper assignment, the missing coordinates contain a proportion
`1/q` of relation completions, independently of that assignment.  Summing
(7.5) is therefore constant on every proper marginal.

## 8. Exact stationary countermodels for false localization lemmas

### 8.1 A primitive one-shape recurrence

Normalize one arbitrary signed shape by common translation and sorting:

\[
                 D=\{0=d_1<\cdots<d_r=K\}.            \tag{8.1}
\]

Let iid innovations `E_a in Z/qZ` have law

\[
 P(E_a=0)={1+\theta(q-1)\over q},\qquad
 P(E_a=e)={1-\theta\over q}\quad(e\ne0),              \tag{8.2}
\]

where `-1/(q-1)<theta<1`.  Starting from a uniform `K`-block, append the
unique symbol satisfying

\[
           X_{a+K}+\sum_{d\in D\setminus\{K\}}X_{a+d}=E_a
           \pmod q.                                   \tag{8.3}
\]

The `K`-block chain is stationary and primitive.  Indeed every appended
symbol has positive probability; in `K` steps any target block can be
appended.  For a fixed target state, summing over the `q` predecessors makes
the innovation in (8.3) run through every group value, so the transition is
doubly stochastic and the uniform state is stationary.

For every common translate `a+D`, the selected tuple has exactly the law
(7.1) for the additive relation `sum_i x_i=0`, and the translated syndromes
in (8.3) are iid.  A finite primitive
chain is mixing of all orders.  After adding priorities, it satisfies every
one-shape mass-transport, Palm, bounded-load, and square identity above with
`q_D>0`, while it has no escaping lower-order obstruction.  Therefore no
universal implication based on one shape and all of its common translates
can perform the desired descent.  The memory `K` is allowed to grow with a
moving shape; this is a finite-horizon countermodel, not a Rokhlin
counterexample.

### 8.2 A stationary local-label Walsh model

Take iid fair signs `(X_n)` and iid priorities.  For any shape `D_m`, define

\[
                   W_{m,a}=\prod_{d\in D_m}X_{a+d}.    \tag{8.4}
\]

Adjoin occurrence labels `L_(m,a)` which, conditional on `X`, are independent
and satisfy

\[
             P(L_{m,a}=s\mid X)={1+s\gamma W_{m,a}\over2},
             \qquad 0<|\gamma|<1.                    \tag{8.5}
\]

This marked hypergraph process is stationary and

\[
 E(L_{m,a}\mid X_{a+D_m})=\gamma W_{m,a},             \tag{8.6}
\]

whose projection on every proper subset of the edge is zero.  Terminal
energy is `gamma^2` for every occurrence.

Choose positive integers `Q_m` and superlacunary Sidon shapes

\[
 D_m=Q_m\{2^j-1:0\le j<r\},\qquad
 Q_{m+1}>(2^{r-1}-1)Q_m.                              \tag{8.7}
\]

Unique ordered differences and disjoint difference-magnitude intervals imply

\[
 |(a+D_m)\cap(b+D_\ell)|\le1
 \quad\hbox{unless }(m,a)=(\ell,b).                   \tag{8.8}
\]

All terminal contexts rooted at zero consequently share only `0`; their
leaf sets are disjoint.  The incoming Walsh vectors are orthogonal in the
data variables.  For finitely supported deterministic coefficients `w_m`,

\[
 E_{X,U}\left(\sum_{m,i}w_m1_{A_{m,i}}W_{m,-d_{m,i}}\right)^2
             =\sum_mw_m^2.                            \tag{8.9}
\]

The same identity extends by `L2` convergence to `w in ell^2`; outside that
class the displayed infinite sum is understood only through its finite
partial sums.

Conditional on `X_0` and the priorities the sum is `X_0` times a symmetric
random variable, proving the clipping wall (5.6).

If nonnegative `a_m` satisfy `sum a_m=infinity`, then even the weighted
terminal load diverges almost surely.  Conditional on `U_0=u>0`, the
variables `B_(m,i)=1_(A_(m,i))` are independent Bernoulli(`u^(r-1)`) because
their leaf-priority sets are disjoint.  For `p=u^(r-1)`,

\[
 E\exp\left(-\sum_{m,i}a_mB_{m,i}\right)
 =\prod_{m,i}(1-p+pe^{-a_m})=0,                       \tag{8.10}
\]

since `sum_(m,i) min(a_m,1)=r sum_m min(a_m,1)=infinity`.  Thus the sum is
infinite almost surely.
This gives an exact nonsummable-intensity obstruction.

The labels in this model are occurrence-specific, not the one global `S` of
(1.4).  Accordingly (8.9) shows what local Palm axioms plus orthogonality can
do after genuine one-source coherence has been discarded.  It is an exact
stationary countermodel to false abstract localization lemmas, not to the
graph-origin conjecture.

### 8.3 A stationary global-label independent-lane model

There is also an exact stress retaining one global label.  For every `m`,
take an independent copy of the primitive process in Section 8.1 with shape
`D_m`.  Conditional on `S=+1`, use the soft recurrence in lane `m`;
conditional on `S=-1`, use an iid uniform lane.  Lanes are conditionally
independent, and all share the same balanced `S`.

This is a stationary process on a countable product alphabet.  Its one-site
law is identical in the two components, so even the entire one-site lane
vector does not reveal `S`.  Shape `D_m` in lane `m` has the same pure-top
posterior and a common value `q_m=q_*>0`.  The fibre-averaged bouquet readers
`G_m` are conditionally independent across lanes and

\[
                 E(G_m\mid S)=Sq_*.                   \tag{8.11}
\]

The conditional strong law gives

\[
                    {1\over M}\sum_{m=1}^MG_m\longrightarrow Sq_*
                    \quad\hbox{a.s. and in }L^2.       \tag{8.12}
\]

Thus normalized Palm/shape averaging can converge exactly to the global
component label while every single-site projection is trivial.  This model
uses a fresh lane for each shape rather than one fixed finite name, so it is
not a counterexample to the one-source finite-name problem.  It exactly
refutes claims that stationarity, one global `S`, bounded per-shape load, and
positive Palm energy alone force a proper physical reader.

## 9. Independent-tag, zero-entropy, and signed-time audits

### 9.1 Independent tags

For every integrable tagged reader `R(Z,U)`, independence gives

\[
              E(SR)=E\bigl(S E_U(R\mid Z)\bigr).       \tag{9.1}
\]

Thus every part of a tagged flux that distinguishes `mathbb P` from
`mathbb P_0` is already present in its base fibre average.  In the present
construction that average is exactly `G_0`.  Centered priority fluctuations
may supply orthogonal energy but have zero base covariance.  Auxiliary tags
cannot certify a role deletion that their fibre average does not possess.

### 9.2 Zero entropy

All finite and Palm identities are law-theoretic and remain valid after a
least-order defect is localized to a mixing zero-entropy factor.  The
priority extension itself has Bernoulli entropy, but (9.1) removes it without
changing the only useful covariance, so tag entropy cannot furnish a
contradiction.

For a zero-entropy finite name, `Z_0` is measurable from the remote past
`sigma(Z_n:n<=-L)` for every fixed `L`, and finite cylinders approximate that
prediction with a radius depending on `(L,epsilon)`.  Consequently a moving
`D_m-D_m` bouquet may store its terminal response in ever more remote
contexts.  Zero entropy supplies no common cylinder radius, norm
precompactness, or fixed proper-role projection.  In the global comparison
with an iid process, a weak limit may merely classify the zero-entropy versus
iid path laws, i.e. recover `S`; that is not lower-order mixing failure inside
the source component.

### 9.3 Superlacunarity

The family (8.7) has pairwise escaping internal gaps and collision-free
translated occurrences in the precise sense (8.8).  Hence no proof may
assume that two late terminal contexts literally share `r-1` roles.  For one
shape, the difference bouquet has bounded cardinality but diameter tending
to infinity; across shapes its noncentral leaves are disjoint.  This is the
regime in which Palm location is strongest and context reuse is weakest.

### 9.4 Arbitrary signed normalization

No positivity or chronological ordering is used.  If `D'=D-c`, then the
occurrence with start `a+c` for `D'` is the identical physical set

\[
                   (a+c)+(D-c)=a+D.                   \tag{9.2}
\]

Thus the entire terminal point process, not just its distribution, is
unchanged after reindexing starts.  Also

\[
                         D'-D'=D-D.                   \tag{9.3}
\]

Sorting a normalized finite shape only permutes role types, which must be
carried with the permutation.  Priorities order sites, not signed times.

## 10. Strongest implication, first gap, and theorem strength

The route separates into five levels.

1. **Stationary terminal transport (proved; strictly subtarget).**  Equations
   (2.4)--(2.6), the exact finite ledger (2.8)--(2.10), and Palm
   disintegration (3.4)--(3.8) localize terminal scalar energy and global
   hypothesis covariance at physical sites.

2. **Signed merging (proved; strictly subtarget).**  The Gram formula
   (4.4), strict positivity for distinct terminal contexts, and the Sidon
   estimate (4.8) produce a nonzero signed incoming vector.  Its measurable
   support is only certified to lie in the full difference bouquet.

3. **Proper-role projection (false).**  Equations (3.6)--(3.8), parity and
   quasigroup laws, and the Walsh clipping model show that terminal-site,
   preterminal, complementary, and bounded odd-clipping projections can all
   be zero while scalar and signed flux energy stay positive.

4. **One-shape stationary recycling (false as a closing principle).**  The
   primitive recurrence realizes the exact local law at every common
   translate and is mixing of all orders.  Bounded load, stationarity, Palm
   theory, and even full mixing of that fixed process do not make the local
   top interaction lower-order.

5. **Infinite same-finite-name bouquet deletion (unresolved and
   target-sufficient).**  What is missing is a theorem which, from one fixed
   finite scalar orbit name and an injective shape row
   `D_m=(d_(m,1),...,d_(m,r))` satisfying

   \[
    \min_{i\ne j}|d_{m,i}-d_{m,j}|\longrightarrow\infty,
    \qquad \inf_m q_{D_m}>0,                          \tag{10.0}
   \]

   produces `2<=s<r`, fixed bounded source observables `h_1,...,h_s`, and
   signed times `u_(j,k)` with
   `min_(j ne ell)|u_(j,k)-u_(ell,k)| -> infinity` such that

   \[
    \limsup_k\left|
      E_{\mathbb P}\prod_{j=1}^s h_j\circ T^{u_{j,k}}
       -\prod_{j=1}^sE_{\mathbb P}h_j\right|>0.        \tag{10.1}
   \]

   At a least failed order, (10.1) contradicts lower-order mixing.  Thus a
   universal bouquet-deletion/compactness theorem with this conclusion
   settles the target by minimality.  It is theorem-strength, not a missing
   estimate inside mass transport.

The strongest new implication is therefore precisely quantified:

\[
 \boxed{\text{bad shape }D
   \Longrightarrow
   \text{bounded }(D-D)\text{-bouquet }G_D,
   \quad E_{\mathbb P}G_D-E_{\mathbb P_0}G_D=2q_D,
   \quad q_D\ge\tau_D^2-{1\over r}\sum_i\epsilon_{D,i}.}              \tag{10.2}
\]

For Sidon `D` there is additionally the signed augmented-reader bound
(4.8).  The first gap is the word `D-D` in (10.2): neither Palm rooting nor
priority allocation replaces it by a proper coalition of fixed orbit
readers.

## 11. Executable finite audit

`verify_r650_priority_palm_flux.py` checks with exact rational arithmetic:

* hard and soft quasigroup proper marginals, posteriors, and terminal energy;
* the one-shape mass-transport and global-label covariance identities;
* the Palm role distribution and priority maximum law;
* pooled and weighted multi-shape Palm normalization;
* the terminal-indicator Gram formula for non-Sidon and Sidon shapes;
* strict positivity and the exact Sidon eigenvalues;
* vanishing proper-role and optional-stopping posteriors;
* the primitive arbitrary-shape recurrence local law and positivity; and
* finite Walsh orthogonality for a Sidon difference bouquet.

Run

```text
python3 verify_r650_priority_palm_flux.py
```

The expected final line is

```text
R-650 priority/Palm flux checks: PASS
```
