# R-244: rate-free replica decoding versus one-generator relation length

## 0. Scope and verdict

Work after the homogeneous least-order reduction.  Thus `r>=3`, put
`s=r-1`, normalize the anchor time to zero, and let

```text
v_m=(h_1(m),...,h_s(m)) in Z^s,
min_(0<=i<j<=s)|h_i(m)-h_j(m)| -> infinity,          (0.1)
```

where `h_0(m)=0`.  The graph joinings have a nonproduct cluster
`lambda`, every proper marginal of `lambda` is product, and R-235/R-237
realize every fixed finite number of conditional replicas by one honest
fully separated collection of powers of the same transformation.

This note tests the following quantitative proposal.

```text
q conditional replicas
    -> exponentially accurate decoder of the anchor response;

all physical directions lie in one copy of Z
    -> a finite integer/Smith/Bezout relation;

choose q so that decoder error beats the relation word
    -> a fixed lower-order boundary.                         (0.2)
```

The conclusion is negative at the rate-free level.

1. In the binary BSC star the ideal classification error is at most
   `exp(-q rho^2/2)`.  For two fixed product-plus-singular response
   hypotheses, the exact equal-prior error is `c^q/2`.  Thus the proposed
   exponential gain is genuine; the negative conclusion below grants it
   in its strongest useful form.
2. If a relation uses `L` decoder occurrences and each occurrence has
   error `p`, the best dependence-free ledger is

   ```text
   P(some substitution fails)<=Lp.                    (0.3)
   ```

   Preserving a nonzero boundary coefficient therefore requires
   `L p ->0`.  Conditional independence between different occurrences is
   not needed for this bound and is not assumed.
3. For `N` integer directions of size at most `H`, pigeonhole gives a
   relation of length

   ```text
   L <= C N (NH)^(1/(N-1)).                            (0.4)
   ```

   With `N=sq`, exponential decoding could beat this if, in addition to a
   relation-compatible channel law, one knew roughly
   `log H=o(q^2)` and a physical approximation error `o(1/L)`.  No such
   growth or approximation modulus follows from mixing.
4. The bound is sharp in the relevant sense.  The directions
   `M,MQ,...,MQ^(N-1)` have shortest nonzero integer relation of `l1`
   length `Q+1`.  Primitive vectors can likewise be chosen so that every
   Bezout word for `1` has arbitrarily prescribed length.  Superexponential
   physical times can therefore outrun every fixed exponential decoder.
5. More decisively, the two available clocks have no rate relation.  For
   any ideal errors `p_q->0`, there is an abstract table of finite candidate
   records with discrepancies `delta_(q,k)->0` and finite primitive Smith
   words of lengths `L_(q,k)` such that

   ```text
   L_(q,k)(p_q+delta_(q,k))>=1                 for every q,k. (0.5)
   ```

   The schedule can use positive pairwise-separated exponents and can make
   their growth arbitrarily superexponential.  It defeats an adaptive
   choice of `q`, a requested-accuracy diagonal, minimax, and randomization.
   It is a countermodel to a **selection principle from the proved
   qualitative inputs**, not a mixing counterexample.
6. Freezing an old word and adding arbitrarily many fresh arms does not
   evade the obstruction.  The R-235 star decodes the random central state;
   it does not turn a soft parity check into a hard satisfied constraint.
   An explicit finite syndrome model has biased checks, an unbiased exact
   boundary, and exponentially accurate fresh BSC decoders at every
   vertex.  If the fresh arms are instead inserted into the exact Laurent
   word, the active certificate changes and its length clock restarts.
7. Every useful Laurent cancellation is at an aligned shift equal to a
   difference of marked sites.  Those are precisely the self-dependent
   shifts outside the fresh-replica law of R-235/R-237.  Short commutator
   and telescoping loops have formally zero exponent vector and give only
   the identity.

This quantitatively reinforces, rather than bypasses, R-157, R-167, and
R-173.  Exponential testing does not standardize an internal character,
bound a tail-gcd chart, or delete one of the `r` residual clusters in the
stabilized inverse cycle.  A successful continuation needs a new
**relation-compatible bounded-error lemma**, not a faster choice of replica
depth.

All times below are signed.  The adverse arithmetic examples use positive
times, so allowing negative or interlaced rows cannot improve a universal
claim.  Laurent monomial normalization handles common shifts.

---

## 1. Exact finite-replica testing rates

### 1.1 BSC response

Let `X` be a fair sign and, conditional on `X`, let `O_1,...,O_q` be iid
signs with

```text
E(O_j|X)=rho X,                 0<|rho|<1.             (1.1)
```

For odd `q`, put

```text
D_q=sgn(rho) sgn(sum_(j=1)^q O_j).                    (1.2)
```

Hoeffding's inequality gives

```text
p_q:=P(D_q!=X)<=exp(-q rho^2/2).                      (1.3)
```

In the binary R-235 star one may take
`O_j=product_(i=1)^s G(Y_i^j)` when the conditional response is the
scalar `rho G(X)`.  More generally R-235 gives an empirical `L2` decoder
at the rate `q^(-1/2)`; (1.3) uses the additional BSC form and is therefore
strictly more favorable to the proposed arithmetic route.

### 1.2 Product plus singular

Let

```text
K_x=c nu+(1-c)zeta_x,                    0<=c<1,       (1.4)
```

and fix two typical response parameters `x,x'` for which

```text
zeta_x perpendicular nu,
zeta_x' perpendicular nu,
zeta_x perpendicular zeta_x'.                          (1.5)
```

The summands in the product expansions of `K_x^tensor q` and
`K_x'^tensor q` are mutually singular according to which coordinates use
`nu`, `zeta_x`, or `zeta_x'`.  Their only common summand is the all-`nu`
one.  Hence their measure-theoretic meet and total variation distance are

```text
K_x^tensor q meet K_x'^tensor q=c^q nu^tensor q,
d_TV(K_x^tensor q,K_x'^tensor q)=1-c^q.               (1.6)
```

The optimal equal-prior error for these two simple hypotheses is therefore

```text
p_q=c^q/2.                                            (1.7)
```

Decoding a continuum-valued response parameter uniformly is a different
multi-hypothesis problem and need not have the simple rate (1.7).  This
distinction only strengthens the audit: from now on we grant an ideal
binary response statistic with

```text
p_q<=A exp(-kappa q)                                  (1.8)
```

for fixed `A,kappa>0`.  Thus failure below is not caused by using the
`q^(-1/2)` empirical rate.

### 1.3 Honest physical clouds

Fix `q` and a finite simple version of the ideal decoder.  R-235/R-237 let
one choose graph stages so that

* the anchor and all `sq` remote physical times are pairwise separated;
* the required finite decoder tests differ from their ideal conditional-iid
  values by at most an arbitrarily prescribed `delta>0`.

Consequently the physical classification error can be made

```text
p_(q,m)<=p_q+delta_(q,m),
delta_(q,m)->0                     (m->infinity, q fixed). (1.9)
```

Here `m` abbreviates the finite nested list of graph stages.  Equation
(1.9) records the exact quantifier: `q` and the finite test are fixed before
the stages are sent out.  It supplies no function bounding the stages, the
largest exponent, or a certificate subsequently computed from them.

---

## 2. The bounded-error word ledger

Suppose an exact algebraic word uses `L` local decoder substitutions.  Let
`E_l` be the event that substitution `l` is wrong under the actual joint
physical law.  No independence between the `E_l` is available at aligned
shifts, but none is needed for

```text
P(union_(l<=L)E_l)<=sum_l P(E_l)<=L(p_q+delta).       (2.1)
```

If `B` and `B_tilde` are the exact and decoded boundary signs, then

```text
|E B-E B_tilde|<=2L(p_q+delta),                       (2.2)
||B-B_tilde||_2<=2 sqrt(L(p_q+delta)).                (2.3)
```

These estimates remain valid with arbitrarily dependent errors.  They are
also best possible at the level of marginal error information: disjoint
error events attain equality in (2.1).  Thus even under the most favorable
Boolean formulation a coefficient of fixed size can survive only if

```text
L(p_q+delta)->0.                                      (2.4)
```

For a linear `L2` telescoping argument the loss can be worse, of order
`L sqrt(p_q+delta)`.  We use only the sharper Boolean union bound.

There are two additional compatibility requirements which (2.1) does not
create.

1. The exact word must have a nontrivial fixed boundary, for example

   ```text
   partial W=(1+u^N)b                                 (2.5)
   ```

   with `b` a fixed finite character and `|N|->infinity`.  A homogeneous
   integer loop with zero boundary is a tautology.
2. The decoded response must be of the same character type as the entries
   in the exact word.  Recovering an arbitrary response-factor function in
   `L2` does not allow its insertion into an `F_2` Laurent identity.  The
   scalar BSC case, where the response is the original sign, is the most
   favorable case and will be granted whenever needed below.

If (2.5), character compatibility, and a decoded deterministic boundary
prediction were all proved, (2.2) would indeed be a new bounded-error
relation lemma.  The rest of the note shows that neither its quantitative
condition (2.4) nor its aligned compatibility follows from the existing
inputs.

---

## 3. Quantitative integer relations

For signed nonzero integers `a=(a_1,...,a_N)`, call

```text
z.a=0,       z in Z^N\{0},                             (3.1)
```

a reduced integer relation and call `||z||_1` its word length.  Formal
commutator paths whose expansion has coefficient vector zero are not
relations in this sense; they traverse a word and its inverse and carry no
boundary information.

### Lemma 3.1 (pigeonhole relation bound)

If `N>=2` and `0<|a_i|<=H`, then there is a reduced relation with

```text
||z||_1<=N B,
B=ceil((2NH+1)^(1/(N-1)))+1.                          (3.2)
```

In particular

```text
||z||_1<=C N (NH)^(1/(N-1))                           (3.3)
```

for an absolute constant `C`.

#### Proof

Consider the `(B+1)^N` coefficient vectors
`c in {0,...,B}^N`.  The signed sums `c.a` lie in an integer interval of
length at most `2BNH`.  The choice of `B` makes the number of coefficient
vectors larger than the number of possible sums.  Two vectors have the
same sum.  Their difference is a nonzero relation, every coordinate has
modulus at most `B`, and its `l1` norm is at most `NB`.  QED.

For a `q`-replica cloud, `N=sq`.  If a relation-compatible boundary lemma
were already available and if `H=H_q` satisfied

```text
log H_q=o(q^2),
delta_q=o(1/[q H_q^(1/(sq-1))]),                     (3.4)
```

then (1.8), (2.4), and (3.3) would make the accumulated error tend to
zero.  This is the strongest elementary quantitative reason to hope that
replica depth might beat arithmetic.  Condition (3.4) is a growth theorem,
not a consequence of qualitative mixing.

### Lemma 3.2 (sharp superlacunary lower bound)

Let

```text
a_i=M Q^(i-1),             1<=i<=N,                  (3.5)
```

where `M>=1` and `Q>=2`.  The shortest reduced relation has length exactly
`Q+1`.

#### Proof

The relation `Qe_i-e_(i+1)` has length `Q+1`.  Conversely, suppose
`z.a=0` and `||z||_1<=Q`.  Let `k` be the largest index with `z_k!=0`.
The case `k=1` is impossible immediately, so assume `k>=2`.
Then the magnitude of the leading term is at least `M Q^(k-1)`, while all
earlier terms have total magnitude at most

```text
M(Q-|z_k|)Q^(k-2)<=M(Q-1)Q^(k-2)<M Q^(k-1),          (3.6)
```

a contradiction.  QED.

The minimum pair gap in (3.5) is `M(Q-1)`, and all times are positive.
Taking, for example, `Q_q=exp(q^2)` makes the shortest relation much longer
than the gain `exp(kappa q)` in (1.8).  The largest time is then
`M Q_q^(sq-1)`, which is allowed because no mixing-rate hypothesis bounds
it.

Kernel relations alone are not enough: a Smith descent often asks for a
Bezout word producing the gcd.  There is no rate-free rescue there either.

### Lemma 3.3 (finite avoidance for primitive Bezout vectors)

For every `N>=2`, `B`, and separation request `R`, there are positive,
pairwise `R`-separated integers `a_1,...,a_N` with gcd one such that

```text
z.a notin {0,1}
whenever 0<||z||_1<=B.                                (3.7)
```

Thus every reduced kernel relation and every Bezout representation of one
has length greater than `B`.

#### Proof

Choose primes/integers `P,Q` much larger than `B+R`.  For `i<N`, first put
`a_i=P Q^(i-1)`, enlarging the common scale if necessary to obtain the
requested gaps.  Lemma 3.2 excludes a nonzero relation of length at most
`B` among these entries, and every one of their integer combinations is
divisible by `P`, so it cannot equal one.

Choose `a_N` in the congruence class `1 mod P`, positive and farther than
`R` from the preceding entries.  For each of the finitely many coefficient
vectors `z` with `0<||z||_1<=B` and `z_N!=0`, either equation
`z.a=0` or `z.a=1` excludes at most one value of `a_N`.  Infinitely many
values remain in the chosen congruence class.  The resulting vector has
gcd one because the first `N-1` entries are divisible by `P` and the last
is congruent to one.  QED.

Lemma 3.3 concerns the ordinary Smith map
`Z^N -> Z`.  A Laurent certificate uses translated row filters and its
complexity is the total Hamming weight of the multipliers.  These two word
metrics must not be silently identified.  The superlacunary Laurent result
of R-039/R-157 gives the analogous warning: for every prescribed `B`, an
`r`-term separated scalar row can be chosen so that no two-ended Laurent
certificate uses at most `B` translated checks.  With several rows Smith
solvability may improve, but the existing theorem gives no bound on the
multiplier weights or a fixed boundary.  The rate-free argument below
allows `L` to mean whichever **active occurrence count** a proposed exact
relation lemma actually pays.

---

## 4. The no-diagonal growth schedule

The next statement isolates the quantifiers.  It applies even if one grants
that every physical cloud comes with a character-compatible exact word.

### Theorem 4.1 (no rate-free domination of revealed complexity)

Let `(p_q)` be any positive sequence tending to zero, including
`p_q=A exp(-kappa q)` or `p_q=c^q/2`.  There is an abstract two-parameter
schedule `(delta_(q,k),L_(q,k))` such that

```text
delta_(q,k)->0                         for every fixed q,
L_(q,k)<infinity                       for every q,k,  (4.1)
L_(q,k)(p_q+delta_(q,k))>=1            for every q,k.  (4.2)
```

The `L_(q,k)` may be the minimum length of a primitive integer Smith/Bezout
word on positive pairwise-separated exponents; the maximum exponent may
grow at any prescribed superexponential rate.

#### Proof

Choose integers `B_(q,k)->infinity` in `k`, as rapidly as desired, and put

```text
delta_(q,k)=B_(q,k)^(-1/2).                            (4.3)
```

Use Lemma 3.3 with `N=sq`, word threshold `B_(q,k)`, and separation request
`q+k`.  Let `L_(q,k)` be the minimum length of a kernel relation or a Bezout
word for one, according to the proposed Smith mechanism.  Such words exist
because the vector is finite and primitive, while Lemma 3.3 gives

```text
L_(q,k)>B_(q,k).                                      (4.4)
```

Therefore

```text
L_(q,k)(p_q+delta_(q,k))
 >=B_(q,k)^(1/2)>=1.                                  (4.5)
```

The exponents in Lemma 3.3 can be chosen beyond every previously used
integer.  Enumerating the pairs `(q,k)` embeds all finite arithmetic
challenges in one increasing positive schedule.  The discrepancy values in
(4.3) satisfy the only abstract convergence condition used here: for each
fixed `q` they tend to zero.  No theorem cited here imposes a lower or upper
relation between that accuracy and the newly selected exponents.  QED.

The last construction is deliberately an abstract growth schedule.  It
does not construct candidate cloud laws, does not verify their projective
consistency, and does not assert that one transformation -- mixing or
otherwise -- realizes the adverse discrepancy modulus.  It is a
countermodel to the bare numerical implication

```text
delta_(q,k)->0 for fixed q + every L_(q,k) finite
       => some diagonal has L_(q,k)(p_q+delta_(q,k))->0.       (4.6)
```

Thus it proves that compactness or diagonal selection cannot derive (2.4)
from the **presently proved quantitative statements alone**.  A dynamical
theorem could rule out the schedule, but doing so would be exactly a new
uniform cyclic-origin result and must be stated as such.

### 4.1 Exact minimax formulation

Let `mathcal A(p)` be the class of all numerical tables
`S=(delta^S_(q,k),L^S_(q,k))` satisfying (4.1), and give entry `(q,k)` the
payoff

```text
Pi_S(q,k)=L^S_(q,k)(p_q+delta^S_(q,k)).                (4.7)
```

Theorem 4.1 constructs one `S_* in mathcal A(p)` for which

```text
inf_(q,k) Pi_(S_*)(q,k)>=1.                           (4.8)
```

Consequently the exact worst-schedule value obeys

```text
sup_(S in mathcal A(p)) inf_(q,k) Pi_S(q,k)>=1.       (4.9)
```

If the selector randomizes with any probability law `sigma` on the entries,
then for this same table

```text
inf_sigma E_sigma Pi_(S_*)>=1.                       (4.10)
```

This is the only minimax claim: the adversary ranges over abstract numerical
tables allowed by the qualitative bounds, not over dynamically realizable
mixing systems.  No exchange of `sup` and `inf`, no compactness of
`mathcal A(p)`, and no claim about the value for the actual off-diagonal
system is made.

### 4.2 Accuracy buckets and a two-parameter diagonal

The same obstruction can be written in the usual requested-accuracy form.
In the abstract table, assign accuracy bucket `2^(-j)` only after a
primitive exponent block whose word length is larger than

```text
2^(2j) exp(2 kappa q).                                (4.11)
```

The fixed-`q` qualitative statement contains no bound forbidding such a
late threshold.  Every diagonal through this numerical table then pays

```text
L_(q_j,m_j)[exp(-kappa q_j)+2^(-j)]>=1.              (4.12)
```

Making the requested accuracy depend on the word just returned moves to a
new bucket with a later and longer word in the table.  This is exactly the
numerical certificate-times-error circularity in R-173, now with
exponential rather than merely martingale decoder error.  Again, ruling
out this table for the actual graph sequence would be new dynamical input.

---

## 5. Minimax, compactness, adaptation, and refresh

### 5.1 Minimax and compactness do not exchange the clocks

The available quantifiers are

```text
for every fixed q and delta>0
there exists a sufficiently late physical q-cloud.    (5.1)
```

The desired conclusion would choose that cloud while controlling a
complexity visible only after its exponents are known.  Theorem 4.1 is a
single payoff table for which every entry loses.  Equations (4.8)--(4.10)
are the precise sense in which randomized selection and minimax averaging
do not help at the level of the available numerical information.

Compactness of finite joining laws also does not control `L`.  Relation
length is integer-valued, unbounded, and is not determined by the weak
joining law: the physical exponent tuple and its arithmetic presentation
remain extra provenance.  No upper-semicontinuity statement for `L` on the
compact law space has been proved.  A finite subcover argument would need a
common modulus for graph convergence or a compact family of bounded-word
certificates.  Neither is present.  Slow Markov/rare-reset approximations
already show why finite law neighborhoods cannot supply such a modulus.

### 5.2 Adaptive amplification

An adaptive strategy may:

1. choose `q` and an accuracy;
2. realize a physical cloud;
3. compute its word length `L`;
4. increase `q` or request a smaller error.

If it regenerates the active relation after step 4, it simply moves to a
new entry of the table (4.2).  The schedule can make the next arithmetic
block longer than every quantity observed so far.  This is not an online
diagonal against one algorithm: the pointwise table defeats all choices
simultaneously.

If the strategy keeps the old word fixed, the issue changes from rate to
compatibility.  Fresh replicas not occurring in the word do not alter its
exact boundary.  They decode the random states at its vertices, but they
do not say that its soft checks are simultaneously satisfied.  The
following stress makes that distinction exact.

### Proposition 5.1 (fresh decoding does not harden a parity certificate)

For `r>=3` and sufficiently small fixed `rho!=0`, there is a finite
`r`-uniform parity network with vertex signs `(X_v)`, edge checks

```text
C_e=product_(v in e)X_v,                              (5.2)
```

and an edge family `F` such that

```text
E C_e=rho                  for every e in F,
product_(e in F)C_e=B,
E B=0,                                                   (5.3)
```

where `B` is a singleton boundary sign for odd `r` and a two-vertex
boundary sign for even `r`.  Moreover one may attach to every vertex
conditionally iid BSC arms which decode that vertex with error
`exp(-q alpha^2/2)` for every `q`, without changing (5.3).

#### Proof

Use the degree-two soft Bezout network of R-157, Proposition 6.1.  It has
all sub-`r` vertex marginals product, every edge mean `rho`, and boundary
mean zero.  For every vertex `v` and arm `j`, independently conditional on
the vertex field choose fair `Y_(v,j)`, choose an independent sign
`E_(v,j)` of mean `alpha`, and put

```text
Z_(v,j)=X_v Y_(v,j)E_(v,j).                           (5.4)
```

Then `Y_(v,j)Z_(v,j)=X_vE_(v,j)`, so majority over `j` decodes `X_v`
with the BSC bound (1.3).  The added variables do not alter the original
vertex law or any identity in (5.3).  QED.

Proposition 5.1 is not a cyclic mixing counterexample.  It refutes the
abstract inference

```text
exact soft relation + arbitrarily accurate fresh vertex decoders
        => biased boundary.                            (5.5)
```

The decoders recover the actual random vertices, including their unbiased
boundary.  To make amplification relevant, one must prove an additional
one-orbit statement coupling the fresh arms to the **check noises** along
the aligned word.

### 5.3 Repeated refresh dichotomy

Repeated refresh therefore has only two cases.

* If a finite old word is frozen and new arms merely estimate its old
  vertex states, Proposition 5.1 shows that no boundary bias follows.
* If new arms are inserted as new exact checks so that their majority has
  an algebraic boundary, the incidence matrix and Laurent word have
  changed.  Its active occurrence count must be recomputed, and Theorem
  4.1 applies to the new word.

Repeating an identical old check is neither case: it repeats one random
variable, so it supplies no conditional independence or exponential
testing gain.

---

## 6. Fresh replicas versus aligned cancellation

For a row shape `A` and multiplier support `Q`, two translated occurrences
cancel at a physical site exactly when

```text
t-t'=a'-a,            t,t' in Q, a,a' in A.           (6.1)
```

This is R-157's collision equation.  If the multiplier differences avoid
the nonzero marked differences, every cell remains fresh and

```text
wt(p_A p_Q)=|A||Q|.                                   (6.2)
```

Thus the two mechanisms use opposite geometries.

```text
R-235/R-237 exponential test:
    distinct graph stages and a fully separated remote cloud;

Laurent/Bezout support reduction:
    shifts forced to equal marked-site differences.             (6.3)
```

At an aligned shift the two checks share source variables.  Their error
signs may have any coupling compatible with the finite syndrome law; the
Frobenius two-check law in R-157 already permits both means to equal `rho`
while their product has mean zero for `|rho|<=1/2`.  Exponential testing at
one fresh star supplies no estimate for this aligned product.

There are short integer identities such as

```text
(a-b)+(b-c)=(a-c)                                     (6.4)
```

and short commutator squares.  After expansion in the original physical
directions their coefficient vector is zero.  They merely say that powers
of one transformation commute and that a translated center is the same
translated center.  Composing a decoder around such a loop returns the
same central function and gives no escaping boundary.

### 6.1 Fixed observables after hardening

Let physical cloud decoders `D_q` converge strongly to one fixed centered
response `g`.  For every escaping signed sequence `n_q`,

```text
|<D_q,U^(n_q)D_q>|
 <=||D_q-g||_2(||D_q||_2+||g||_2)
   +|<g,U^(n_q)g>| ->0.                               (6.5)
```

The last term vanishes by ordinary twofold mixing.  Hence hardening first
and then using an escaping translation produces the correct product limit.
To retain an arithmetic identity one must keep the growing decoder support
or use aligned moving shifts; then the observables are not fixed and (6.5)
cannot be reversed.  This is the fixed-observable boundary also isolated in
R-235, R-241, and R-245.

---

## 7. Direct comparison with R-157, R-167, and R-173

### 7.1 R-157: internal Euclid and standard-prefix escape

R-157 proves the quantitative conditional-independent split: if an
`N`-factor Smith product is within `epsilon` of a diagonal unit and the
factors lie in conditionally independent **standard** row algebras, each
factor has conditional variance at most `2epsilon`.  The hypothesis fails
for internal Bezout factors because useful cancellations use the aligned
shifts (6.1).

Exponential replica testing does not move an internal factor into a
standard row algebra.  It only approximates a response-factor statistic on
a fresh finite star.  Theorem 4.1 supplies a quantitative version of
R-157's hyperfinite parity warning: every standard decoder depth can be
accurate while the first character-compatible word lies beyond a still
larger standard complexity.  Proposition 5.1 further shows that even
perfectly decoding every standard vertex of a fixed finite prefix does not
bias the prefix boundary.

The Frobenius identity with two checks is not contradicted.  Its word count
is bounded, but its one useful shift is the moving aligned value `H`; the
joint two-check BSC noise is not fresh.  Thus “bounded count” and “bounded
error under the required alignment” remain different assertions.

### 7.2 R-167: stabilized factor, unbounded chart

R-167 proves that one fixed nonzero Fourier coefficient forces the actual
tail fiber groups and tail factor sigma-algebras to stabilize.  It does not
bound the degrees or weights of the cellular charts

```text
Z_(M+1)=Phi_(e_M)Z_M.                                 (7.1)
```

Replica testing may recover the state of that fixed factor very accurately.
It still does not make two chart laws equal, create a low-weight CA cycle,
or bound a Bezout presentation.  The strict-degree Frobenius branch and the
stabilized-nonunit branch both allow word complexity to escape.  Theorem
4.1 is fully compatible with exact factor stabilization because its adverse
clock is the presentation complexity, not the factor sigma-algebra.

The low-weight CA fixed-point theorem of R-167 would close the argument if
a genuine fixed cycle of weight below `r` were obtained.  A kernel loop of
physical exponents, a fresh empirical decoder, and equality of generated
sigma-algebras do not produce such a cycle.

### 7.3 R-173: inverse decoder and certificate-times-error

R-173's finite inverse decoder has Walsh mass `Lambda_M`; scalar extraction
loses `Lambda_M^(-1)` and an `r`-sector extraction loses
`Lambda_M^(-r)`.  Replacing a decoder at `C_M` word occurrences costs at
least the certificate-times-error ledger.  Choosing a more accurate inverse
decoder changes its window, `Lambda_M`, and the newly computed cycle.

Theorem 4.1 proves that no abstract diagonal repairs this circularity even
when the classification part improves exponentially in a separate replica
parameter.  There is no bound relating `Lambda_M`, relation length, graph
stage, and `q`.  In the binary majority model the exact separation rank of
the successful joint decoder is already `2^(q-1)`, so exponential
classification accuracy does not mean bounded role-local algebraic
complexity.

More importantly, R-173's exact nonunit cycle has local residuals

```text
1+d_Ma_i !=0                    for every one of the r roles. (7.2)
```

Every fixed Fourier term therefore retains `r` escaping clusters.  Adding
replicas estimates the associated full response but does not turn one
residual in (7.2) into zero.  The unit branch remains the tautological chart.

---

## 8. What a genuinely stronger lemma would have to say

The arithmetic-replica route would close under the following new package.
For infinitely many escaping signed gaps `N_j`, it would have to produce:

1. one fixed finite centered character `F=chi_b`;
2. a physical `q_j`-replica decoder of the same character type;
3. an exact translated-check word `W_j` with

   ```text
   partial W_j=(1+u^(N_j))b;                          (8.1)
   ```

4. an error estimate for the **actual aligned law** of every occurrence in
   `W_j`, not merely for fresh stars;
5. the quantitative domination

   ```text
   |W_j|[A exp(-kappa q_j)+delta_j]->0.               (8.2)
   ```

If the decoded word predicts the trivial boundary, (2.2) gives

```text
E[F U^(N_j)F] ->1                                    (8.3)
```

up to the prescribed sign normalization, contradicting mixing because
`F` is fixed and centered.  Thus (8.1)--(8.2) are a sufficient
bounded-error relation lemma.

No part of this note claims such a package is impossible for the actual
one-generator least-order obstruction.  The conclusion is that it is
genuinely stronger than:

```text
finite conditional-iid replica realization,
exponential simple-hypothesis testing,
existence of an integer kernel or a finite Bezout word,
tail-factor stabilization,
and measurable inverse decoding.                     (8.4)
```

Any proof of (8.2) rules out the abstract schedule of Theorem 4.1 and must
therefore contain a new uniform relation between cyclic graph convergence
and arithmetic presentation length.  Any proof of item 4 must overcome the
aligned-shift fork (6.3).  These are separate requirements.

---

## 9. Quantifier and signed-time audit

1. `q` and the finite ideal classifier are fixed before R-235/R-237 choose
   physical graph stages.  No simultaneous `q,m->infinity` assertion is
   inserted.
2. The ideal testing error `p_q` and the physical finite-law discrepancy
   `delta_(q,m)` are distinct.  Both are paid in (2.1).
3. The active word length counts actual decoder/check occurrences.  Writing
   a huge Smith coefficient in binary or as one formal matrix entry does
   not remove the corresponding substitutions unless a new exact shortcut
   identity is proved.
4. Integer kernel relations, Bezout identities, and Laurent filter
   certificates are not conflated.  A useful proof must specify its word
   metric and its fixed boundary.  The no-diagonal theorem applies after
   that active metric is specified.
5. Fresh replica independence is used only at a common anchor.  No
   independence is asserted for decoder errors at aligned relation shifts.
6. Union bounds require no error independence, so the negative result is
   not an artifact of a pessimistic covariance estimate.
7. A common translation normalizes one marked site to zero.  All relation
   formulas admit negative coefficients and signed physical times.  The
   lower-bound schedules already use positive times with arbitrarily large
   absolute gaps.
8. A short telescoping identity whose expanded coefficient vector is zero
   is classified as a tautology, not as a lower-order boundary.
9. After strong replacement by a fixed response, every escaping two-point
   coefficient vanishes by (6.5).  No moving decoder is called a fixed
   observable.
10. Theorem 4.1 is a logical counter-schedule to a rate-free selection
    principle.  Proposition 5.1 is a finite syndrome stress.  Neither is
    claimed to be a mixing `Z`-counterexample.

## 10. Final status

The one-generator arithmetic does provide finite relations, and the
replica channel can provide exponentially reliable finite decisions.  The
missing bridge is not the existence of either object.  It is a uniform
bound on their **coupled aligned realization**.

Without a mixing rate or a new cyclic-origin modulus, physical exponents
may grow so quickly that every active Smith/Bezout word outruns the decoder,
as in Theorem 4.1.  Freezing a word and refreshing its vertices changes the
problem rather than solving it: exact soft checks can have an unbiased
boundary even when every vertex is decoded with arbitrarily small error.
Useful cancellations then force the self-dependent alignments excluded
from the fresh-replica hypothesis.

Accordingly replica depth cannot presently be chosen rate-free to beat
certificate length.  Reopen this route only with a proof of the aligned
bounded-error package (8.1)--(8.2), or with a uniform theorem bounding
physical exponent/certificate growth strongly enough to make (3.4)
applicable.  Compactness, minimax, adaptive amplification, repeated refresh,
and a two-parameter diagonal do not supply either theorem.
