# R-558: triangular Hoeffding moments and the payload wall

## 0. Scope and verdict

Fix an even integer `p>=4` and, as `R->infinity`, put

```text
s=R-1,
k=floor((3R-3)/p),
n=kp<=3R-3,
N=R^d,
d=(C+o(1))R/log R.                                  (0.1)
```

R-554 asked whether the physical squarefree statistic can satisfy

```text
||C_(N,k)^phys||_p <= K_R A_(k,p),
A_(k,p)=||H_k(g)/sqrt(k!)||_p,
log K_R=o(R^2),                                      (0.2)
```

at the Gaussian repeated-subset threshold

```text
C=C_p^G=(2p/(p-2))log ||g||_p.                       (0.3)
```

The answer under the hypotheses actually proved in R-539/R-544 is
**no**.  More precisely:

1. The occurrence window is correctly typed: the `p`th power of the
   order-`k` top-payload statistic has `n=kp<=3R-3` complete-address
   occurrences.  The `s` tensor coordinates inside one top payload are
   payload data, not `s` additional occurrences in the R-539 induction.

2. The apparent coefficient explosion is not real.  If

   ```text
   C_(N,k)=binom(N,k)^(-1/2)e_k(Y_1,...,Y_N),        (0.4)
   ```

   then its ordered-injection form is exactly

   ```text
   C_(N,k)=[k!(N)_k]^(-1/2)
      sum_(psi:[k] hookrightarrow [N]) product_i Y_(psi(i)). (0.5)
   ```

   Hence `p` groups carry `[k!(N)_k]^(-p/2)`.  Squarefree restriction is
   a diagonal orthogonal projection in coefficient space.  There is no
   legitimate triangle factor `binom(N,k)^p`.

3. The structural cross-arity ledgers which are explicit do have the
   right size.  The low-load syntheses and ordered lifts cost at most
   `exp(O_p(R log R))`; the early raw gap is `delta>=cR`; and R-552 makes
   the complete late partition sum geometric from the fixed suffix
   length `31`.  The target is chosen once per suffix partition and no
   weak limits are multiplied.

4. Those facts do **not** quantify the fixed-arity constants hidden in
   the Wick remainder, canonical-injection induction, and moving top
   payload.  R-539 explicitly fixes `R` and a bounded finite payload list
   before `d->infinity`.  In the amplified problem the top payload itself
   changes with `R` and may have `L^p` norm exponential in `R`.

5. This is a genuine obstruction, not merely an absent proof.  A single
   bilateral Bernoulli shift with bounded asymmetric two-point coordinate
   functions gives, at (0.3),

   ```text
   log ||C_(N,k)^phys||_p - log A_(k,p)
      >= (3/p)log(b_p/||g||_p) R^2+o(R^2),          (0.6)
   ```

   where `b_p` is the one-role `L^p` norm and can be chosen arbitrarily
   large.  Thus any `K_R` in (0.2) has `log K_R>=cR^2`.  The example has
   exact independence at all distinct positive or negative times, so
   neither hierarchy errors nor chronology cause the failure.

The strongest licensed conclusion is therefore a split one.  The
coefficient, early-history, late-history, synthesis, and chronology
parts pass the triangular audit.  The full physical moment estimate
(0.2) is refuted without a new cross-arity payload/collision hypothesis.
Consequently R-554's exact no-crossing theorem remains a valid
*conditional* theorem, but its premise cannot be imported from the
qualitative finite-arity Gaussian moment theorem.

---

## 1. Exact coefficient and occurrence bookkeeping

Let `Y_w` be centered, variance-one complete-address variables and set

```text
M=binom(N,k)=(N)_k/k!.
```

Every `k`-subset has `k!` orderings.  Therefore

```text
sum_(psi:[k] hookrightarrow[N]) product_i Y_(psi(i))
 =k! sum_(|S|=k) product_(w in S)Y_w,                (1.1)
```

and

```text
M^(-1/2)/k!=[k!(N)_k]^(-1/2).                       (1.2)
```

Equations (1.1)--(1.2) prove (0.5).  On taking a `p`th power, use a
separate injection `psi_j:[k] hookrightarrow[N]` in each group.  The
coefficient is

```text
[k!(N)_k]^(-p/2),                                   (1.3)
```

and the occurrence set is `[p] times [k]`, of size `n=kp`.

### 1.1 Relation to the ordered Wick coefficient

The coefficient of an unrestricted ordered `k`-tuple in the normalized
power of `N^(-1/2)sum_wY_w` is `N^(-k/2)`.  Per group, (0.5) has relative
coefficient

```text
rho_(N,k)=N^(k/2)/sqrt(k!(N)_k)
         =[N^k/(k!(N)_k)]^(1/2).                    (1.4)
```

Since `k=O(R)` and `log N=Theta(R)`,

```text
log rho_(N,k)=-1/2 log(k!)+O(k^2/N),                (1.5)
```

so even the inverse normalization costs only `exp(O(R log R))`.  A
factor `M^p` would be `exp(Theta(R^2))` and is an artifact of summing the
subset coefficients in `ell_1` instead of retaining their orthogonal
coefficient norm.

Equivalently, for independent standard Gaussian address variables,

```text
Pi_sf[H_k(N^(-1/2)sum_wY_w)/sqrt(k!)]
 =alpha_(N,k) C_(N,k),
alpha_(N,k)^2=(N)_k/N^k=1+O(k^2/N).                 (1.6)
```

Thus the normalized Hermite squarefree sector and (0.4) differ by
`1+o(1)`, not by an exponential binomial coefficient.

### 1.2 What the projection does and does not give

On the ordered coefficient tensor, retaining injective tuples is a
diagonal orthogonal projection and has `ell_2` norm one.  This is the
correct operation in the Hilbert--Schmidt and trace-class occurrence
ledgers.  It is not a positive Markov operator on the underlying random
variables, and its `L^p` norm is not asserted to be one.  If one starts
from a Wick polynomial rather than defining (0.4) directly, every
Hoeffding remainder and centering multiplier must still be estimated.
R-539 Lemma 2.1 provides such an estimate for each fixed `R,k` and fixed
bounded payload, but its constant is only `O_(R,k,h)(1)`.

---

## 2. The explicit triangular constants which do close

This section separates constants genuinely supplied by R-539/R-544 and
R-552 from constants which those reports deliberately leave fixed.

### 2.1 Low-load syntheses `K_(lambda,d)`

For `2<=lambda<=R-2`, R-539 (2.7) gives, for arbitrary polarized
payload tensors,

```text
||K_(lambda,d)||^2<=1+3^lambda.                     (2.1)
```

At the only new endpoint,

```text
||K_(R-1,d)||^2<=d+D_R,
D_R<=3^(R-1).                                       (2.2)
```

In a no-singleton profile of total load `n<=3R-3`, at most one load can
equal `R-1`.  Since `sum_i lambda_i=n`, (2.1)--(2.2) imply

```text
log product_i ||K_(lambda_i,d)||=O(R)               (2.3)
```

at `d=Theta(R/log R)`.  Passing from unordered cell sets to ordered
occurrences contributes at most

```text
product_i sqrt(lambda_i!),
log product_i sqrt(lambda_i!)<=1/2 n log R=O(R log R). (2.4)
```

The separate squarefree ordered normalization (1.3) has the same or
smaller structural scale.  Thus the displayed synthesis and lift costs
are `exp(O(R log R))`, hence have logarithm `o(R^2)`.

### 2.2 Early raw histories

Let `L_(R,n)` be the R-539 raw recurrent alphabet and

```text
delta_(R,n)=log(R^(n-2)/L_(R,n)).                  (2.5)
```

R-549 (6.4c)--(6.4g), using the exponential generating function for
all-small surjections and the three remaining active classes, proves

```text
delta_(R,n)>=cR                                     (2.6)
```

uniformly for `2R<=n<=3R-3` and all sufficiently large `R`, with one
absolute `c>0`.  Smaller degrees have more room and are not the endpoint
obstruction.

If a suffix partition first separates at length `ell`, R-539 (3.12)
gives

```text
|D_(d,ell,pi)|
 <=P_R(d) exp{-1/2[delta d-(delta+log R)ell]}.       (2.7)
```

For the fixed early chamber `ell<=30` and (0.1), its explicit exponential
part is

```text
exp{-Omega(R^2/log R)}.                             (2.8)
```

The factors (2.3)--(2.4) are absorbed by (2.8).  What cannot be absorbed
without a new theorem is the coefficient of `P_R`: in R-539 it includes
fixed-`R` lower-moment, canonical-injection, Wick, and payload constants.
No bound on that coefficient as `R->infinity` was claimed.

### 2.3 Late deficit sum

For a suffix partition `pi`, put

```text
q=n-|pi|,
c_a(pi)=number of blocks crossing a chosen pair-target cut. (2.9)
```

At degree at most `3R-3` there are at least three pair roles.  Choosing
one target once from the completed partition gives

```text
q-c_a(pi)>=ceil(q/3).                               (2.10)
```

R-552 replaces the factorial exact-kernel multiplier by

```text
(1+sqrt(|pi|))^2<=2(|pi|+1)<=2(n+1).                (2.11)
```

The number of deficit-`q` partitions is at most `n^(2q)`.  Therefore,
for one fixed first-separation length,

```text
sum_(pi:deficit q)||W_(d,ell,pi)||_1
 <=2R(n+1)n^(2q)R^(-q(ell-1)/6).                   (2.12)
```

Take

```text
ell_0=31.
```

Since `n<=3R`, the geometric base in (2.12) obeys

```text
n^2 R^(-(ell_0-1)/6)<=9R^(-3).                     (2.13)
```

Thus the entire late partition sum is controlled without a Bell number
or factorial.  The separator factor, (2.3), and (2.4) leave at most an
`exp(O(R log R))` structural multiplier.  Summing the suffix length from
`31` through `d` adds only the polynomial factor `d`.  Alternatively, at
`ell` proportional to `d` the geometric base is
`exp[-(C/6+o(1))R]`.

There are two chronology requirements in this statement.  The pair
target is selected from `pi` once, before any suffix digit is summed; it
is not realigned digit by digit.  The exactness multiplier acts on the
completed suffix alphabet and is paired once against the completed
cochannel.  Hence (2.12) neither exchanges nested weak limits nor
multiplies weak-operator limits.

### 2.4 Why these estimates are not yet (0.2)

R-539's quantifier order is

```text
fix R, the physical hierarchy, the finite bounded payload list,
the polarization, and the degree; then let d->infinity.     (2.14)
```

The top payload in the amplified problem changes with `R`.  For a pure
tensor `F_R=f_1 tensor ... tensor f_s`, even uniformly bounded one-role
functions can give

```text
||F_R||_p=product_(a<=s)||f_a||_p=exp(Theta(R)).     (2.15)
```

A term containing `k` such payloads in each of `p` copies can therefore
have scale `exp(Theta(R^2))`.  Neither (2.1), the raw gap, nor the exact
kernel multiplier bounds this payload collision.  The next section shows
that this worst scale is attained in an exact one-transformation model.

---

## 3. Exact asymmetric Bernoulli refutation

Fix `0<theta<1/2`.  Let `xi_theta` be the centered variance-one
two-point variable

```text
xi_theta=sqrt((1-theta)/theta)       with probability theta,
         -sqrt(theta/(1-theta))      with probability 1-theta. (3.1)
```

For every integer `j>=2`,

```text
mu_j=E xi_theta^j
 =theta^((2-j)/2)(1-theta)^(j/2)
  +(-1)^j theta^(j/2)(1-theta)^((2-j)/2)>=0,        (3.2)
```

because the first term dominates the second when `j` is odd.  Also
`mu_1=0`, `mu_2=1`, and

```text
b_p=||xi_theta||_p=mu_p^(1/p)->infinity
                                      as theta downarrow 0. (3.3)
```

### 3.1 One bilateral shift, all arities and both time signs

Take the product probability space with coordinates

```text
(xi_(t,a))_(t in Z, a in N)
```

distributed as iid copies of (3.1), and let the bilateral Bernoulli shift
move the `t` coordinate.  For each `R`, use channels `a=1,...,s` and any
injective list of integer word times `(tau_w)_(w<=N)`.  The times may be
positive, zero, or negative.  Put

```text
X_(a,w)=xi_(tau_w,a),
Y_w=product_(a=1)^s X_(a,w).                        (3.4)
```

Then `(Y_w)_(w<=N)` are iid, centered, variance one, bounded, and

```text
E Y_w^j=mu_j^s>=0,
||Y_w||_p=b_p^s.                                    (3.5)
```

This is already a literal one-`T` system.  Distinct word times have exact
independence, so every hierarchy or mixing error is zero.  Replacing all
times by their negatives only applies the inverse unitary and changes no
joint law.

Define the physical squarefree statistic by (0.4).  Its exact incidence
formula is

```text
E C_(N,k)^p
 =M^(-p/2) sum_(S_1,...,S_p)
   product_(w<=N)(E Y_w^(nu_w)),                    (3.6)
```

where `nu_w=|{j:w in S_j}|`.  Every summand is nonnegative by (3.2) and
(3.5).  Keeping the `M` tuples

```text
S_1=...=S_p=S
```

gives the exact lower bound

```text
||C_(N,k)||_p
 >=M^(1/p-1/2)b_p^(ks).                             (3.7)
```

For each fixed `R,k,p`, this example still has the standard canonical
U-statistic limit

```text
C_(N,k) -> H_k(g)/sqrt(k!)
```

in moments as `N->infinity`.  Thus it does not contradict the fixed-arity
physical theorem.  It refutes only the unproved triangular uniformization
of that theorem.

### 3.2 Sharp triangular exponent

Because `log N=CR+o(R)` and `k=3R/p+O(1)`,

```text
log M=k log N-log(k!)+O(k^2/N),                    (3.8)
```

and Gaussian hypercontractivity gives

```text
log A_(k,p)<=k/2 log(p-1)=O_p(R).                   (3.9)
```

If (0.2) held, (3.7)--(3.9) would imply

```text
liminf_(R->infinity) log K_R/R^2
 >=(3/p)[log b_p-(p-2)C/(2p)].                     (3.10)
```

At the Gaussian threshold (0.3), with `m_p=||g||_p`, this becomes

```text
liminf log K_R/R^2 >=(3/p)log(b_p/m_p).             (3.11)
```

Choose `theta` so that `b_p>m_p`.  Then (3.11) is strictly positive,
contradicting `log K_R=o(R^2)`.  In fact, for every fixed proposed depth
constant `C`, (3.3) permits a choice

```text
b_p>exp((p-2)C/(2p)),                               (3.12)
```

which defeats that constant.  The necessary collision threshold for
this family is

```text
C_p(theta)=(2p/(p-2))log b_p,                       (3.13)
```

not the Gaussian constant (0.3).

This identifies exactly where a putative `K_R` hides.  It is not in the
binomial coefficient, low-load synthesis, early entropy, or late
exact-kernel factor.  It is the repeated-source payload moment.

---

## 4. Repeated sources and the false `q>=n/2` shortcut

There are three different notions of a singleton in the relevant
proofs, and they cannot be interchanged.

1. **Squarefree within one group:** each injection `psi_j` uses distinct
   addresses.  This does not prevent different groups from sharing an
   address, nor does it require them to share one.

2. **Full-word source occupancy:** after all `p` groups are expanded,
   let `v` be the number of distinct source words and `q_full=n-v`.  If
   the cells were iid and centered, a nonzero moment would indeed have no
   degree-one address, hence `v<=n/2` and `q_full>=n/2`.

3. **Physical-role load:** R-539 Sections 4.1--4.3 call a role singleton
   when its Wick load `lambda_i` is one.  The Bessel/adjoint argument
   eliminates such role profiles.  It says nothing combinatorial about
   the occupancies of full source words in a no-singleton role profile.

The squarefree coefficient support contains `p` pairwise disjoint
`k`-subsets.  For such a tuple all `n` source words occur once, so

```text
q_full=0.                                           (4.1)
```

In an iid centered model its expectation vanishes.  In a physical
hierarchy the distinct cells need not be independent; the fully disjoint
sector is precisely why R-539 Sections 3.3--3.5 perform the early/late
first-separation argument.  If role-singleton elimination already forced
`q_full>=n/2`, that entire sector would be unnecessary.

There is a further deficit in the late proof.  Even when full words are
all distinct, two or more words may share an inner suffix before their
first separating digit.  For the suffix partition

```text
q_suffix=n-|pi|                                    (4.2)
```

can be one.  R-552's estimate must therefore sum every `q_suffix>=1`;
one may not replace its geometric series by `q_suffix>=n/2`.

Hard parity gives the standard stress on the iid inference: `R` centered
signs may have every proper subfamily independent and still have product
one.  Axis-line parity blocks are exactly the support allowed by the
physical low-cell classification.  Thus source-address centering cannot
be applied before the physical cochannel/chronological mask has actually
separated the cells.

---

## 5. Wick, Hoeffding, signed projections, and payload constants

R-539 Lemma 2.1 proves, for `1<=k<=R-1` and fixed bounded payloads,

```text
||W_k(S)-W_k^[k](S)||_2=O_(R,k,h)(N^(-1/2)).        (5.1)
```

Our `k=floor((3R-3)/p)` is within that range.  The proof has three useful
triangular features:

* scalar one-cell corrections begin at degree three;
* every nonleading centered support has an explicit `N^(-1/2)` loss;
* only `K_lambda` with `lambda<=k-1<=R-2` are needed for the remainder.

The degree-pattern count and ordered lifts are at most
`exp(O_p(R log R))`.  But (5.1) deliberately retains the payload in its
implicit constant.  For the top tensor (3.4), the `p`-moment collision in
(3.7) shows that this dependence can be `exp(Theta(R^2))` after `k`
copies are formed.

The address-Hoeffding deletion is also signed.  For example, at degree
two it retains the cross term and subtracts the one-cell diagonal.  It is
an orthogonal projection in `L^2`, not a positive state-preserving map and
not automatically contractive in `L^p`.  The safe alternatives are:

1. define the canonical statistic directly by (0.4)--(0.5); or
2. use the exact coefficient projection in Hilbert space and pay the
   R-552 Schur multiplier bounds wherever an exact chronological kernel
   is imposed.

Neither alternative permits cancellation to be discarded in a lower
bound or signed projection to be inserted into a positive Markov chain.
The counterexample uses the direct positive incidence formula (3.6), so
it is unaffected by this issue.

---

## 6. Chronology, ordered lifts, and negative times

The triangular audit preserves the following order of operations.

1. Expand the `p` ordered injections with coefficient (1.3).
2. Fix one completed occurrence-incidence pattern.
3. In a fully distinct pattern, fix its first-separation suffix
   partition `pi`.
4. Choose one physical pair target from that fixed `pi`.
5. Apply the equality-digit trace norms and the single exact-suffix Schur
   multiplier in that fixed cut.
6. Pair the completed chronological mask once against the completed
   physical cochannel.

No target depends on the current digit.  No product of WOT limits is
formed.  Ordered occurrence lifts are performed after a load profile is
fixed and cost (2.4), not a free permutation at every depth.

A common time shift may normalize one selected time to zero, but it does
not make every remaining time nonnegative.  The physical identities must
therefore be used with their adjoint orientation when a gap is negative.
In an invertible system `U_T^{-m}=U_T^{*m}`, so this changes neither the
norm nor the coefficient estimates.  The model in Section 3 is bilateral
and has exact independence for any distinct integers; it verifies that
the refutation survives arbitrary negative configurations and does not
exploit a one-sided time convention.

---

## 7. Corrected theorem and consequence for R-554

### Theorem 7.1 (triangular physical estimate is false as stated)

Let `p>=4` be fixed and even, and choose `k,s,N` as in (0.1) with
`C=C_p^G`.  Among bounded centered variance-one pure-tensor payloads in a
single bilateral Bernoulli transformation, there is no estimate

```text
||C_(N,k)^phys||_p<=K_R A_(k,p)
```

with `log K_R=o(R^2)` uniformly in `R`.  Indeed, for every such `p` one
may choose a fixed asymmetric two-point coordinate law for which every
admissible `K_R` satisfies

```text
liminf R^(-2)log K_R>0.
```

#### Proof

Use (3.1)--(3.7), choose `theta` with `b_p>m_p`, and apply
(3.8)--(3.11).  The construction is one fixed invertible Bernoulli shift
and all chosen payload functions are bounded.  QED.

### Corollary 7.2 (what additional input is necessary)

A valid positive triangular theorem must state an `R`-uniform collision
envelope.  Already for nonnegative-moment pure tensors, depth constant
`C` necessarily satisfies

```text
C>=(2p/(p-2))limsup_R
   (1/s)sum_(a<=s)log ||f_(a,R)||_p                 (7.1)
```

if a subquadratic `K_R` is required.  A sufficient theorem would also
have to quantify the lower-moment canonical-injection and Wick constants;
R-539/R-544 do not presently provide that cross-arity bound.  Equation
(7.1) is necessary, not claimed sufficient.

Conditionally, if every source-incidence profile of degrees `2,...,p`
is supplied with a triangular atomic/payload majorant after its exact
`N` normalization, and the canonical-injection constants in that
majorant have logarithm `o(R^2)`, the audited structural ledgers above
leave at worst

```text
K_R=exp(O_p(R log R)+O_p(R^2/log R)).               (7.2)
```

Thus the desired logarithmic scale is compatible with the explicit
R-539/R-552 combinatorics.  The atomic majorant is the missing new input;
calling (7.2) unconditional would simply assume the point at issue.

R-554 Theorem 4.1 assumed (0.2) and then proved an exact response/moment
no-crossing inequality.  That implication is unchanged.  R-558 shows
that the physical finite-window theorem does not furnish its premise on
the proposed Gaussian diagonal.  This only strengthens the negative
verdict on the route: before the response coefficient is compared with
the Markov ceiling, a lawful physical payload can already require
`K_R=exp(Omega(R^2))`.

---

## 8. Reproducibility and status

Run

```text
python3 verify_r558_triangular_hoeffding.py
```

from this directory.  The checker verifies the ordered-injection and
Hermite squarefree normalizations, the fixed suffix-31 base, exact
asymmetric two-point moments, finite incidence lower bounds, disjoint
squarefree support with `q_full=0`, and the positive limiting constants
in (3.11) for `p=4,6`.

**Status.**  Completed as a refutation of the unqualified triangular
physical moment estimate, together with a positive audit of the explicit
coefficient/early/late/synthesis/chronology constants.  No unrestricted
multiple-mixing or order-descent conclusion is claimed.
