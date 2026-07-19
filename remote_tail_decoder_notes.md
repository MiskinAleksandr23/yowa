# R-057: remote-tail shadows of pro-common decoders

This branch asks for the strongest conclusion obtainable from one fixed
anchor observable which is predicted, or has a common syndrome, in
arbitrarily remote coalitions.  The answer has a clean positive half and a
sharp negative half.

The positive half is a rate-free localization theorem.  Once all decoder
functions are carried by one finite symbolic partition and their times escape
on one side, every weak standard shadow of the decoders belongs to the remote
future of that process.  By the Rokhlin--Sinai theorem this remote future is
the Pinsker algebra of the finite symbolic factor.  The same statement applies
to finite-cylinder transfers of a pro-common decoder: fixed anchor covariance
prevents the weak shadow from vanishing.  No finite entropy assumption on the
whole automorphism, finite rank, mixing rate, or uniform block estimate is
used.

This does **not** finish the mixing problem.  A mixing zero-entropy factor may
be nontrivial, and for a finite generator of such a factor both one-sided
remote tails are the whole algebra.  Thus a nonzero standard Pinsker decoder
is compatible with mixing.  If remote shares occur on both sides of the
anchor, the natural limit is the double/exterior tail, not the join of the two
one-sided tails.  The exterior tail need not lie in Pinsker: even a Bernoulli
automorphism has a finite bilaterally deterministic generator whose exterior
tail is the whole algebra while both one-sided tails are trivial.

Finally, the common variable in a pro-row lives at the end of an **increasing**
martingale on a new limit law.  A sparse tail on the original system is an
**intersection of decreasing** algebras.  Weak compactness, Mazur/Komlos
averaging, and conditional expectation can produce a standard tail shadow,
but they do not preserve the norm-one/common-decoder identity or put the
shadow on one fixed orbit template.  That missing graph-origin statement, not
tail localization, is the surviving frontier.

## 1. Least bad order and the one-sided normalization

Let `(X,B,mu,T)` be an invertible mixing standard probability system and let
`U f=f o T`.  Suppose `r>=3` is the least failed mixing order.  After replacing
the finitely many witnesses by bounded simple functions, there are one finite
partition `alpha`, centered functions

```text
f_0,...,f_(r-1) in L^infinity(sigma(alpha)),
```

and time vectors `k^(m)` such that

```text
sep(k^(m)):=min_(i!=j)|k_i^m-k_j^m| -> infinity,
integral product_i U^(k_i^m) f_i dmu -> delta !=0.       (1.1)
```

The simple-function replacement is legitimate uniformly in the time vector:
for uniformly bounded factors, a telescoping product bounds the correlation
error by the sum of the `L^1` approximation errors.

There are only `r!` possible orders of the entries of `k^(m)`.  Pass to a
subsequence on which one permutation `pi` orders them, and translate the whole
configuration by `-k_(pi(0))^m`.  Put

```text
t_i^m=k_(pi(i))^m-k_(pi(0))^m,       1<=i<=r-1.
```

Then

```text
0<t_1^m<...<t_(r-1)^m,
min(t_1^m,t_(i+1)^m-t_i^m) -> infinity.                (1.2)
```

This finite-permutation step is essential.  If a preassigned anchor remains
in the middle of the configuration, only an exterior-tail conclusion is
available; Sections 5 and 8 show that it is strictly weaker.

Write

```text
alpha_n=T^(-n)alpha,
B_alpha=join_(n in Z) alpha_n,                          (1.3)
F_N^+=join_(n>=N) alpha_n,
F_N^-=join_(n<=-N) alpha_n,
T_alpha^+=intersection_(N>=1) F_N^+,
T_alpha^-=intersection_(N>=1) F_N^-.                   (1.4)
```

All sigma-algebras are completed.  With

```text
H_m=product_(i=1)^(r-1) U^(t_i^m)f_(pi(i)),            (1.5)
```

we have `H_m in L^2(F_(t_1^m)^+)`.  The sequence is bounded in `L^2`.

## 2. Three exact localization lemmas

### Lemma 2.1 (weak escape lands in the standard tail)

Let `a_m->infinity` and let `g_m` be bounded in `L^2` with

```text
g_m in L^2(F_(a_m)^+).                                 (2.1)
```

Every weak `L^2` cluster point `g` belongs to
`L^2(T_alpha^+)`.  If a fixed `q in L^2` satisfies

```text
<q,g_m> -> c !=0,                                      (2.2)
```

then `g` is nonzero.  Centering also passes to `g`.

**Proof.**  Fix `N`.  Eventually `a_m>=N`, hence
`g_m in L^2(F_N^+)`.  A closed linear subspace of a Hilbert space is weakly
closed, so every weak cluster point lies in `L^2(F_N^+)`.  Intersect over
`N`.  Equation (2.2) passes to the weak limit.  QED.

Applied to (1.5), this gives a centered

```text
h in L^2(T_alpha^+),       <f_(pi(0)),h>=delta.         (2.3)
```

The centering uses the least-order hypothesis: the `(r-1)` remote factors in
(1.5) mix to the product of their zero means.  Minimality is not otherwise
needed for tail localization.

### Lemma 2.2 (conditional prediction localizes without a subsequence)

Let `q in L^2`, let `a_m->infinity`, and put

```text
q_N=E(q|F_N^+),       q_infinity=E(q|T_alpha^+).        (2.4)
```

If `G_m subset F_(a_m)^+`, then

```text
E(q|G_m)=E(q_(a_m)|G_m),                               (2.5)

||E(q|G_m)-E(q_infinity|G_m)||_2
   <=||q_(a_m)-q_infinity||_2 ->0.                     (2.6)
```

In particular, if `d_m in L^2(G_m)`, `||d_m||_2<=1`, and

```text
Re <q,d_m> >=c>0,                                      (2.7)
```

then `||q_infinity||_2>=c`.

**Proof.**  Equation (2.5) is the tower property.  Conditional expectation is
an `L^2` contraction, giving (2.6), while the decreasing reverse-martingale
theorem gives `q_N->q_infinity`.  Finally
`<q,d_m>=<q_(a_m),d_m>` in (2.7).  QED.

This is the exact rate-free form of the fixed-symbolic predictor localization.
The threshold `a_m` can grow in an arbitrary prescribed way and the decoder
algebras `G_m` may have unbounded cardinality.

### Lemma 2.3 (sparse-row tail)

For finite time sets `F_j subset Z`, put

```text
A(F_j)=join_(n in F_j) alpha_n,
R_J=join_(j>=J) A(F_j),
R_infinity=intersection_(J>=1) R_J.                   (2.8)
```

If `g_j in L^2(A(F_j))` and `g_j ->g` weakly, then
`g in L^2(R_infinity)`.  The same conclusion holds if the `g_j` are strongly
Cauchy, in which case their strong limit is in `R_infinity`.  If

```text
min F_j ->+infinity,                                   (2.9)
```

then `R_infinity subset T_alpha^+`.  If only
`min{|n|:n in F_j}->infinity`, then the conclusion is merely

```text
R_infinity subset D_alpha,
D_alpha=intersection_(N>=1)(F_N^- join F_N^+),         (2.10)
```

the exterior or double tail.

**Proof.**  For fixed `J`, every `g_j` with `j>=J` belongs to the weakly closed
space `L^2(R_J)`.  Intersect over `J`.  The last two inclusions follow directly
from eventual containment of the supports.  QED.

## 3. The arbitrary pairwise-separated quantifier

The row selection needed here is stronger than saying only that each row is
far from the anchor.  For a sequence of finite coalitions define

```text
L_J={(0,0)} union {(j,u):j>=J and u in F_j},
Delta_J=inf{|u-v|:(j,u)!=(k,v),
             (j,u),(k,v) in L_J}.                     (3.1)
```

The union is deliberately **labeled**: if two different rows use the same
integer time, their distance in (3.1) is zero.  An ordinary set union would
erase this collision and state the wrong quantifier.

The fully sparse-tail quantifier is

```text
Delta_J ->infinity.                                    (3.2)
```

It simultaneously says that late rows escape the anchor, each late row is
internally separated, and every two late rows are separated from each other.

### Lemma 3.1 (recursive fully sparse selection)

Suppose, for each `j`, `(F_(j,m))_m` is a representing sequence of a finite
remote coalition law and

```text
min_(u in F_(j,m))|u| ->infinity,
min_(u!=v in {0} union F_(j,m))|u-v| ->infinity.       (3.3)
```

There are indices `m(j)` for which `F_j=F_(j,m(j))` satisfies
`Delta_J>=J` for every `J`.  Arbitrarily prescribed lower bounds may replace
`J`.

**Proof.**  Having chosen the first `j-1` finite sets, take `m(j)` so late that
the new set has internal gap at least `j`, distance at least `j` from zero,
and distance at least `j` from the finite union of the old sets.  Every new
coordinate escapes every fixed integer by (3.3).  If `k>j`, the choice at
stage `k` puts `F_k` at distance at least `k` from `F_j`.  Hence all distances
appearing in the tail beginning at `J` are at least `J`.  Negative times cause
no change.  QED.

Condition (3.2) does not by itself authorize an application of ordinary
mixing to the moving row algebras.  Ordinary mixing controls two **fixed**
events at a moving lag; the number of atoms and the decoder rule in
`A(F_j)` may grow with `j`.  No uniform estimate over the fully sparse
one-orbit algebras is proved here.  The dense-block and abstract-row tests in
Section 8 refute sigma-algebra-only shortcuts, not a possible additional
graph-origin theorem for (3.2).

## 4. Pinsker identification and its exact scope

For a finite partition `alpha`, the Rokhlin--Sinai theorem identifies the
remote future of the generated process:

```text
T_alpha^+=T_alpha^-=Pi(B_alpha,T),                    (4.1)
```

where the right side is the Pinsker algebra of the factor
`(B_alpha,T)`.  The exact hypothesis is that the finite partition `alpha` is
used as the two-sided generator of **its own factor**
`B_alpha=join_(n in Z)alpha_n`; (4.1) does not identify its tail with the
global Pinsker algebra unless `alpha` generates all of `B`.  Thus

```text
T_alpha^+ subset Pi(T).                               (4.2)
```

If `alpha` generates `B`, equality holds in (4.2).  Importantly, (4.1) needs
only `H(alpha)<infinity`; the entropy of the whole automorphism may be infinite.

Combining (2.3) and (4.2) proves the standard least-order statement

```text
least bad order
  => a nonzero centered weak limit h in L^2(Pi(T)).    (4.3)
```

It also gives

```text
delta=<E(f_(pi(0))|Pi(T)),h>,                         (4.4)
```

so the anchor has a nonzero Pinsker projection.  If `T` has completely
positive entropy, (4.3) is impossible.  This is the rate-free tail proof of
the familiar K/CPE case.  For an arbitrary mixing transformation, (4.3) is a
localization, not a contradiction.

The finite-entropy carrier cannot be silently discarded.  If pro-cylinder
decoders use partitions `alpha_M` of increasing complexity, their countable
join can have infinite static entropy.  Its one-sided tail is standard, but
need not be a zero-entropy factor; the finite-entropy hypothesis in
Rokhlin--Sinai is essential.  Separability gives a countable carrier, not a
finite-entropy one.

There are therefore two distinct statements.

1. Products of a fixed finite list of remote observables, or decoders built
   from one fixed finite symbolic alphabet, have a Pinsker shadow by (4.3).
2. An unrestricted decoder on full `X`-valued graph coordinates has no tail
   meaning at all: `sigma(T^n x)=B` for every `n`, and a time-dependent decoder
   can pull any anchor variable back from one remote full state.  Concretely,
   for arbitrary `n_m->infinity` and any bounded `q`,

   ```text
   u_m(y)=q(T^(-n_m)y)
   => u_m(T^(n_m)x)=q(x)                               (4.5)
   ```

   exactly; the singleton times may be chosen fully pairwise separated.  A
   pro-row with growing cylinder partitions lies between these cases and
   needs a proved common finite-entropy carrier before (4.1) applies.

## 5. A symbol-restricted pro theorem

The global explained-variance construction can be made one-sided and
symbol-restricted.  This yields the strongest genuine positive result of this
branch.

Fix a centered bounded finite-valued anchor
`q in L^2(sigma(alpha))`.  Let
`C_d^+(alpha)` be the cluster laws of

```text
(Q,alpha(T^(n_1)x),...,alpha(T^(n_d)x)),
Q=q(x),                                                (5.1)
```

along sequences satisfying

```text
0<n_1<...<n_d,
min(n_1,n_(i+1)-n_i)->infinity.                       (5.2)
```

Define

```text
D_alpha^+(q)=sup_(d>=1) sup_(nu in C_d^+(alpha))
 ||E_nu[Q|Y_1,...,Y_d]||_2^2.                        (5.3)
```

Choosing the earliest coordinate in a least bad symbolic block gives a fixed
`q` with `D_alpha^+(q)>0`.

### Proposition 5.0 (one-sided symbolic pro-attainment and replication)

There is an infinite pro-row `Z`, all of whose finite truncations lie in a
class `C_d^+(alpha)`, and an exchangeable replication
`Z_1,Z_2,...` with directing variable `Theta`, such that the nonconstant
common syndrome

```text
C=E[Q|Z_i]=E[Q|Theta]                 for every i,
||C||_2^2=D_alpha^+(q)>0.                              (5.4)
```

is defined on the pro/replicated limit space.

**Proof.**  For fixed `d`, all variables in (5.1) have finite alphabets, so
`C_d^+(alpha)` is a compact intersection of closures of the graph laws with
gap at least `N`.  The explained variance is the continuous finite-simplex
formula

```text
E_q(nu)=sum_y (sum_a a nu(Q=a,Y=y))^2/nu(Y=y),         (5.4a)
```

with the zero-mass summand defined as zero.  It is also convex in the channel
law.  Continuity at a zero-mass atom follows from
`|sum_a a nu(a,y)|<=||q||_infinity nu(y)`.

The class has anchored future amalgamation.  Given finitely many laws
`nu_j in C_(d_j)^+(alpha)`, choose graph representatives recursively.  At
accuracy stage `m`, choose the next block so late that its law is within
`1/m` of `nu_j` and its least time lies at least `m` to the right of the
largest previously selected time.  A cluster law of the ordered union belongs
to `C_(sum_j d_j)^+(alpha)` and has exactly the prescribed block marginals.
Applying this first to `nu_1,nu_2`, then to the resulting law and `nu_3`, and
so on gives compatible laws.

Choose `nu_M` with `E_q(nu_M)>=D_alpha^+(q)-2^(-M)` and use compatible
amalgamation to obtain a law of

```text
(Q,Y^(1),Y^(2),...),
H_M^pro=sigma(Y^(1),...,Y^(M)).                        (5.4b)
```

Every finite truncation is in a class `C_d^+(alpha)`.  Therefore

```text
D_alpha^+(q)-2^(-M)
 <=||E(Q|H_M^pro)||_2^2<=D_alpha^+(q).                 (5.4c)
```

The increasing martingale converges to `E(Q|Z)` and its norm squared tends
to `D_alpha^+(q)`.

For replication, at accuracy stage `m` take increasingly many mutually
separated positive graph representatives of the first `m` blocks, randomly
permute their row labels, and pass to a diagonal limit.  Sampling without
replacement differs from conditional iid sampling by at most
`K(K-1)/(2K_m)` on every fixed `K` rows.  Hence the limit rows are
exchangeable and conditionally iid over their de Finetti variable `Theta`,
and `Q` is conditionally independent of them given `Theta`.  Every fixed
finite collection of row truncations is in the closed convex hull of a class
`C_d^+(alpha)`; convexity and continuity of (5.4a) keep its explained variance
at most `D_alpha^+(q)`.  Increasing first the truncation length and then the
number of rows gives

```text
||E(Q|Theta)||_2^2<=D_alpha^+(q).                      (5.4d)
```

Conditional independence gives
`E(Q|Z_i)=E(E(Q|Theta)|Z_i)`.  Its left side has squared norm
`D_alpha^+(q)`, so contraction and (5.4d) force equality of both projection
norms.  Equality in orthogonal projection yields
`E(Q|Z_i)=E(Q|Theta)` almost surely.  QED.

### Proposition 5.1 (nonzero standard Pinsker shadow of the pro syndrome)

The pro syndrome in (5.4) has a nonzero centered standard weak shadow

```text
h in L^2_0(T_alpha^+) subset L^2_0(Pi(T))             (5.5)
```

such that

```text
<q,h>=D_alpha^+(q).                                   (5.6)
```

**Proof.**  Take the centered bounded martingale cylinders
`c_M=E(C|H_M^pro)`, which depend on finitely many `alpha`-symbols and converge
to `C` in `L^2`.  Transfer the finitely many distributional
tests for `c_M`, `c_M^2`, and `q c_M` to a sufficiently late positive graph
representative.  By Lemma 3.1 the representing time sets `F_M` can be chosen
fully pairwise separated, with `min F_M->infinity`.  Put

```text
g_M(x)=c_M((alpha(T^n x))_(n in F_M)).                (5.7)
```

Choose the representative accurately enough that

```text
<q,g_M> ->||C||_2^2=D_alpha^+(q),
sup_M ||g_M||_2<infinity.                             (5.8)
```

Take a weakly convergent subsequence.  Lemma 2.1 puts its limit in
`T_alpha^+`, and (5.8) proves (5.6).  With the fully sparse selection just
made, Lemma 2.3 gives the sharper membership
`h in L^2(R_infinity) subset L^2(T_alpha^+)`.  QED.

No mixing rate and no uniform relation between the accuracy, `|F_M|`, and
the gaps is used.  What is lost is just as important as what is retained:
weak convergence can lower the norm, so (5.5) is not asserted to have the
law of `C`, to be a deterministic common statistic, or to be strongly
approximated by a single row decoder.

For the unrestricted pro-supremum over full `X`-valued row decoders, the same
argument gives a standard weak shadow only in the tail of the countable join
of all cylinder partitions.  Without a finite-entropy bound on that join,
the last inclusion in (5.5) is unavailable.

## 6. What separability, Mazur, Komlos, and conditional expectation give

Suppose finite transfer produces a bounded sequence `g_m` on the original
standard space and `g_m ->h` weakly.  Hilbert-space separability is enough to
make subsequence extraction sequential; it supplies no norm compactness.

Mazur's lemma gives convex blocks

```text
a_k in conv{g_m:m>=k},       ||a_k-h||_2->0.           (6.1)
```

If `g_m in A(F_m)`, then

```text
a_k in L^2(join_(m>=k)A(F_m))=L^2(R_k),               (6.2)
```

so (6.1) is a strong standard approximation of the tail shadow.  Banach--Saks
or Komlos variants give Cesaro or almost-sure versions of the same fact.  But
`a_k` queries a union of an increasing number of coalitions; it is not one
row decoder and its presentation cost is uncontrolled.

The norm loss is real even when every finite stage has arbitrarily many
identical replicas.  In a Hilbert space take a nonzero `h` and an orthonormal
sequence `e_m perpendicular h`, and set

```text
g_(m,j)=h+e_m             for every 1<=j<=K_m.         (6.3)
```

The within-stage decoder diameter is zero and every selection has the same
fixed covariance with `h`, but

```text
g_(m,j) ->h weakly,
||g_(m,j)||_2^2=||h||_2^2+1>||h||_2^2.                (6.4)
```

Thus projection from a pro/ultrapower common vector to the constant standard
copy can discard a positive residual norm.  Conditional expectation onto the
standard tail merely performs this projection; it does not recover the
discarded common-decoder identity.

There is a useful triangular version.  If for each `m` there are `K_m`
future row functions `g_(m,j)` with a common finite alphabet,

```text
sup_(m,j)||g_(m,j)||_2<infinity,
max_(j,k<=K_m)||g_(m,j)-g_(m,k)||_2->0,               (6.5)
Re<q,g_(m,j)>=c+o(1),                                 (6.6)
```

then, after choosing one row at each stage and passing to a subsequence, all
diagonal row choices have the same nonzero weak tail shadow.  Equations
(6.5)--(6.6) still do not give strong convergence because they compare rows
only **within** one stage, not across stages.  Model (6.3) is exact.

## 7. Increasing pro martingales versus decreasing original tails

The two limiting operations which are most easily confused are as follows.

On the pro-row probability space,

```text
H_M^pro=sigma(the first M pro blocks),
H_M^pro increases,
E[q(A)|H_M^pro] -> C strongly.                         (7.1)
```

On the original system, for a selected sequence of remote rows,

```text
R_J=join_(j>=J)A(F_j),
R_J decreases,
E[q|R_J] ->E[q|R_infinity] strongly.                  (7.2)
```

The finite-dimensional laws in (7.1) are compatible, but their graph
representatives at successive `M` need not be nested functions on `X`.
Taking a later graph stage after increasing `M` is a triangular diagonal,
not the martingale (7.2).  The equality in (5.4) therefore cannot be inserted
into (7.2) without Proposition 5.1 or another standardization argument.

For reference, the four martingale directions are:

```text
N increases: F_N^+ decreases       (reverse martingale to T_alpha^+);
J increases: R_J decreases         (reverse martingale to sparse tail);
M increases: H_M^pro increases     (ordinary martingale to pro decoder);
L increases with N fixed:
  join_(n=N)^L alpha_n increases    (ordinary martingale to F_N^+).       (7.3)
```

Zero-entropy reconstruction uses first `L->infinity` at fixed `N`, and only
then `N->infinity`.  Choosing a diagonal `L=L(N)` creates growing moving
blocks.  Ordinary mixing gives no uniform estimate on those blocks.

In ultrapower language, `[g_m]` is a pro-object.  Its orthogonal projection
onto the constant copy of `L^2(X)` is the weak ultralimit.  Equality of two
ultrapower decoder vectors survives in their residual part, whereas the
constant projection retains only their common weak shadow.  This is exactly
the loss displayed in (6.3)--(6.4).

## 8. Why the tail shadow does not contradict mixing

### 8.1 Mixing zero entropy: both one-sided tails are full

Let `T` be a nontrivial mixing zero-entropy automorphism and let `alpha` be a
finite generator.  Mixing rank-one transformations supply such systems.  By
(4.1),

```text
T_alpha^+=T_alpha^-=Pi(T)=B.                          (8.1)
```

This also follows directly from the entropy-rate identity
`H(alpha_0|F_1^+)=h(T,alpha)=0`: `alpha_0` is determined by the future, and
shifting and iterating makes the remote future generate every coordinate.

Consequently, for every bounded `q`, errors `epsilon_j->0`, and prescribed
block gaps `R_j->infinity`, one may recursively choose disjoint future
intervals

```text
I_j=[N_j,L_j],       N_(j+1)-L_j>=R_j,                (8.2)
```

and

```text
c_j=E(q|join_(n in I_j)alpha_n),
||c_j-q||_2<epsilon_j.                                (8.3)
```

Indeed `q in F_(N_j)^+`, and finite windows increase to `F_(N_j)^+` as
`L_j->infinity`.  Hence

```text
||c_j-c_k||_2<=epsilon_j+epsilon_k,
<c_j,c_k> ->||q||_2^2.                                (8.4)
```

The same construction works in the past.  It is a genuine mixing system with
one fixed standard variable reconstructed from arbitrarily remote, mutually
separated **blocks**.  It does not assert that the individual sites inside
each block are pairwise separated.  That internal sparse-share property is
extra graph-origin information; it cannot be replaced by the statement
`q in Pi(T)`.

These examples may themselves be mixing of all orders.  Their role is to
refute the proposed terminal implication

```text
nonzero standard tail/Pinsker decoder + mixing => contradiction.         (8.5)
```

### 8.2 Canonical Bernoulli: the tail argument is sharp

For the canonical coordinate partition of a Bernoulli shift,

```text
T_alpha^+=T_alpha^-=D_alpha=constants.                (8.6)
```

Thus every centered bounded sequence supported farther and farther in one
direction has only zero weak standard shadows.  More strongly, functions of
disjoint coordinate sets are exactly independent.  If centered row decoders
`g_(m,j)` live on disjoint sets, then for `j!=k`

```text
||g_(m,j)-g_(m,k)||_2^2
 =||g_(m,j)||_2^2+||g_(m,k)||_2^2.                    (8.7)
```

Nonzero common rows are therefore impossible even when their support size and
decoder complexity grow.  This uses product independence of entire moving
algebras, much more than ordinary twofold mixing.

### 8.3 Bilateral determinism: exterior tail is not Pinsker

The algebraic inclusion one might hope for is false:

```text
(intersection_N F_N^-)
 join (intersection_N F_N^+)
   subset D_alpha,                                    (8.8)
```

and the inclusion can be strict.  Intersection does not commute with join.

Ornstein and Weiss proved that every ergodic transformation with a finite
generator has another finite generator `beta` for which

```text
D_beta=B.                                             (8.9)
```

In particular, the same Bernoulli automorphism has its canonical generator
with (8.6) and a bilaterally deterministic generator with full exterior tail.
Because the Bernoulli Pinsker algebra is trivial, both one-sided tails for
`beta` are still trivial by (4.1).  Bradley also constructed a
bilaterally deterministic rho-mixing stationary sequence, showing that even
strong quantitative half-line decorrelation does not force the exterior tail
to be trivial.

For `q in D_beta`, finite exterior windows give approximants

```text
c_(N,L) in sigma(beta_n: -L<=n<=-N or N<=n<=L),
c_(N,L)->q as L->infinity                              (8.10)
```

at every fixed `N`.  Choosing disjoint expanding shells produces arbitrarily
remote block coalitions in a Bernoulli system.  Again, the sites within one
shell need not be pairwise separated.  The decisive conclusion is that a
mixed past/future decoder localizes only to `D_alpha`; no Pinsker conclusion
is available from sigma-algebra calculus alone.  The Ornstein--Weiss and
Bradley systems are used only as countertests to that exterior-tail
sigma-algebra claim.  They are not countermodels to the fully sparse
one-generator hypothesis (3.2), and of course are not asserted to violate
multiple mixing.

### 8.4 XOR and MDS rows: exact common syndromes survive all proper tests

Let `H,A_1,A_2,...` be independent fair signs and put

```text
W_j=(A_j,H A_j).                                      (8.11)
```

Every row reconstructs the same hidden sign:

```text
A_j(H A_j)=H.                                         (8.12)
```

If `Q=HE` for an independent sign with `E E=rho`, then

```text
E[Q|W_j]=rho H                                        (8.13)
```

for every `j`.  All scalar pairs among `Q,A_j,H A_j` are independent.  The
decreasing row tail satisfies

```text
intersection_J sigma(W_j:j>=J)=sigma(H),              (8.14)
```

because the pads have trivial conditional tail given `H`.  Thus the pro
common syndrome can already be a perfectly standard nonzero tail variable;
pairwise independence does not remove it.

For an `s`-out-of-`s` MDS version, take `H` uniform in `F_q`, choose `s-1`
independent pads in each row, and choose the last share so that the row sum is
`H`.  Every proper subrow is product uniform and independent of `H`, the full
row reconstructs `H`, and different rows are conditionally iid over `H`.
With a noisy anchor `Q=H+E` and a nontrivial character `chi`,

```text
E[chi(Q)|W_j]=rho chi(H).                              (8.15)
```

This realizes the exact least-order/top-Hoeffding secret-sharing ledger and
arbitrarily many common rows.  Finite cyclic/LFSR realizations can place the
same parity checks on many separated finite shapes, but are periodic rather
than mixing.  These models do not have the singular one-generator
off-diagonal graph origin; they show precisely what no generic tail,
martingale, separability, or proper-marginal argument can exclude.

## 9. Exact status and the stronger origin identity needed

The following implications are proved:

```text
fixed finite symbolic remote products
  -> nonzero weak shadow in one-sided remote tail
  -> nonzero Pinsker component;                        (9.1)

symbol-restricted one-sided pro-common syndrome
  -> finite graph transfers with fixed anchor covariance
  -> nonzero standard Pinsker weak shadow.             (9.2)
```

They require neither a global finite-entropy assumption, finite rank, a
uniform mixing coefficient, nor a rate coupling decoder accuracy to gaps.

The following proposed promotions are false:

1. `mixing => Pi(T) is trivial` (mixing zero-entropy systems refute it);
2. `D_alpha subset Pi(T)` (bilaterally deterministic Bernoulli generators
   refute it);
3. weak/ultrapower standardization preserves decoder norm or deterministic
   commonness (the Hilbert model (6.3) refutes it);
4. remoteness and mutual separation of growing **block algebras** lets
   ordinary mixing compare them uniformly (zero-entropy block
   reconstructions and XOR/MDS rows refute this sigma-algebra-only version).
   These tests do not refute an additional internally sparse,
   one-generator graph identity; that is precisely the information still
   available for R-057-M.

To contradict mixing, the origin tag must yield more than membership in a
zero-entropy factor.  A sufficient exact target is the following.

> **Missing lemma R-057-M (graph-origin tail-to-rigidity).**  From a nonzero
> one-sided pro-common syndrome arising from finite off-diagonal graphs of one
> automorphism, extract either a nonzero `h in L^2_0(Pi(T))` and integer pairs
> `(b_m,c_m)` with `|b_m-c_m|->infinity` such that
> ```text
> ||U^(b_m)h-U^(c_m)h||_2->0,                          (9.3)
> ```
> or directly extract a nonzero fixed finite-template observable `phi` and two
> common row decoders `g_m,g'_m` for which
> ```text
> ||g_m-g'_m||_2->0,
> ||g_m-U^(b_m)phi||_2+||g'_m-U^(c_m)phi||_2->0.        (9.4)
> ```
> No identification `phi=h` is asserted in the second alternative.

Then mixing gives

```text
<U^(b_m-c_m)v,v> ->0,       v=h or phi,
```

along separated pairs.  Equation (9.3) forces the limit `||h||_2^2>0`; in
the second alternative (9.4) first gives
`||U^(b_m)phi-U^(c_m)phi||_2->0` and forces `||phi||_2^2>0` instead.  No rate
is needed after the fixed template is obtained.

Lemma R-057-M is not a tail theorem.  It is exactly a norm-preserving,
single-template standardization of the singular graph origin.  Zero-entropy
mixing shows it cannot follow from Pinsker membership; XOR/MDS shows it cannot
follow from common-row/proper-marginal structure; and (6.3) shows it cannot
follow from Hilbert compactness.  Proving it, or an alternative identity which
puts the standard shadow simultaneously in Pinsker and an orthogonal
graph-origin sector, would be a theorem-strength advance.

## 10. Audit references

- D. S. Ornstein and B. Weiss, *Every transformation is bilaterally
  deterministic*, Israel J. Math. 21 (1975), 154--158,
  <https://doi.org/10.1007/BF02760793>.
- R. C. Bradley, *A bilaterally deterministic rho-mixing stationary random
  sequence*, Trans. Amer. Math. Soc. 294 (1986), 233--241.
- The process form of the Rokhlin--Sinai theorem, including equality of the
  finite-process remote future and Pinsker algebra, is Theorem 3.2.2 in
  T. Downarowicz, *Entropy in Dynamical Systems*.

These references are used only for the named tail facts and exterior-tail
countertests.  All Hilbert-space, martingale, sparse-selection, and
finite-transfer claims above are proved directly.
