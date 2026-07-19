# R-039 — robust constraint amplification from a moving bad shape

## Status and conclusion

This branch was developed independently, without consulting the current favored
approach.  The proposed amplification mechanism can be made completely rigorous
in a binary parity model, but the same analysis gives a sharp obstruction to
obtaining it from one fixed bad shape, or from any fixed finite family of bad
shapes, by taking more and more translated copies.

The strongest positive statement is the **robust error-ledger lemma** below.
With no stochastic input beyond the one-check bias `c`, relative coset
soundness `delta>1-c` produces a fixed two-point correlation.  If, in addition,
the *checks inside the same logical template* have average pair covariance
tending to zero, the sharp concentration threshold improves to
`delta>(1-c)/2`.  Either conclusion contradicts ordinary twofold mixing when
the endpoints separate.

The strongest negative statement is the **translation-degree obstruction**:
for a fixed finite family of translated shapes, every space-time coordinate has
degree at most a constant `Delta`, so the relevant coset distance is at most
`Delta`, the relative soundness is at most `Delta/|E|`, and at most `Delta`
edge-disjoint certificates can share a fixed boundary.  Thus no growing
expander/LDPC/repetition construction of this form can amplify an arbitrary
fixed nonzero bias.  In addition, for every `r >= 3` there are pairwise-separated
superlacunary shapes for which the length of even one scalar two-ended parity
certificate tends to infinity.

Consequently R-039 does **not** prove multiple mixing.  Its exact remaining
escape hatch is to exploit a growing collection of genuinely different bad
shapes, or extra structural information about the limiting joining, in a way
that simultaneously:

1. supplies an exact fixed-endpoint boundary relation;
2. has soundness exceeding `1-c`;
3. controls the local error count without triangular-array mixing; and
4. keeps the decoded endpoint observables fixed as the endpoint gap tends to
   infinity.

No such step follows from ordinary twofold mixing and a nonzero moving
`r`-correlation alone.

---

## 1. Setup and the fixedness requirement

Let `(X, mu, T)` be an invertible probability-preserving `Z`-system.  Ordinary
twofold mixing means

```
<f, U^n g> -> (integral f)(integral g)                 (|n| -> infinity)
```

for every fixed `f,g in L^2(mu)`, where `Ug = g o T`.

Suppose an `r`-fold mixing limit fails along pairwise-separated arrays

```
n_1(m), ..., n_r(m),
min_{i != j} |n_i(m)-n_j(m)| -> infinity.
```

After passing to a subsequence and, if necessary, first taking the least order
at which multiple mixing fails, one obtains bounded centered observables
`f_1,...,f_r` and `c_0 > 0` such that

```
| integral product_j U^{n_j(m)} f_j dmu | >= c_0.       (1.1)
```

The usual centering expansion justifies this only after all lower-order terms
are known to converge.  In particular, twofold mixing alone directly removes
only the terms of order at most two.  At a minimal bad order this is harmless.

The moving-shape observable

```
H_m := product_j U^{n_j(m)} f_j
```

is a different `L^2` function for every `m`.  A contradiction to mixing must
eventually have the form

```
| <F, U^{N_m} G> - (integral F)(integral G) | >= eta,
N_m -> infinity,                                       (1.2)
```

with **fixed** `F` and `G`.  Replacing either endpoint by `H_m`, by a block whose
support grows with `m`, or by a majority decoder whose query set grows with `m`
does not contradict ordinary mixing.  This fixedness ledger is indispensable.

There is a second reduction issue.  An arbitrary correlation (1.1) is not an
exact parity constraint.  Exact `F_2` cancellation is available, for example,
when the process has binary coordinates and

```
C_m(x) = (-1)^{sum_j Z_{n_j(m)}(x)},
integral C_m dmu = c != 0.                              (1.3)
```

It is also available for involutive character observables, with cancellation
allowed only between identical character types.  Thresholding a general
bounded product does not preserve an exact boundary identity.  Thus all parity
lemmas below are a deliberately favorable special case; a general proof would
also need a valid reduction to that case.

---

## 2. Exactly what pair mixing gives: variance, and no more

### Lemma 2.1 (pair-mixing variance bound)

Let `h in L^2(mu)` and put `h_0 = h - integral h`.  Define

```
rho_h(M) := sup_{|n| >= M} |<h_0,U^n h_0>|.
```

If `T` is mixing, then `rho_h(M) -> 0`.  If integers
`a_1,...,a_K` satisfy `|a_i-a_j| >= M` for `i != j`, then

```
Var( K^{-1} sum_i U^{a_i}h )
 <= ||h_0||_2^2/K + (K-1)rho_h(M)/K.                    (2.1)
```

#### Proof

Expand the variance.  The `K` diagonal terms total
`K ||h_0||_2^2`; each of the `K(K-1)` ordered off-diagonal terms has absolute
value at most `rho_h(M)`.  Divide by `K^2`.  Mixing gives convergence of the
single scalar correlation sequence, hence convergence of its tail supremum.
`square`

### Corollary 2.2 (Chebyshev majority)

If `|h| <= 1`, `integral h = c > 0`, and the `a_i` are as above, then

```
P( K^{-1} sum_i U^{a_i}h <= c/2 )
 <= 4(1/K + rho_h(M))/c^2.                              (2.2)
```

For every fixed `h,c` and `epsilon > 0`, first choosing `K` large and then `M`
large makes this probability less than `epsilon`.  A finite list of fixed
observables can be handled by a union bound.

The same lemma applies to the total error density of a whole fixed finite
template: regard that density as one `[0,1]`-valued function `h` and place
distant translated copies of the template.

### The triangular-array obstruction

There is no consequence of mixing of the form

```
rho_{h_m}(M_m) -> 0 whenever M_m -> infinity.            (2.3)
```

For the Bernoulli Rademacher shift, let `X_i` be the coordinate signs and let

```
h_m = (X_0 + X_{M_m})/2.
```

Then `h_m` is bounded and

```
Cov(h_m, U^{M_m}h_m) = 1/4
```

for every `m`.  Thus Lemma 2.1 can decorrelate copies of `H_m` only by first
fixing `m` and then choosing outer translation gaps depending on `m`, often far
beyond the diameter of the bad shape.

This has a joining interpretation.  A subsequential limit of the off-diagonal
joinings associated with `(n_1(m),...,n_r(m))` is pairwise independent, but the
diagonal action on that joining need not be mixing.  Fixed outer translates of
`H_m` probe correlations for that diagonal action.  Hence the two iterated
limits

```
lim_m lim_{t -> infinity} Cov(H_m,U^t H_m)
and
lim_{t -> infinity} lim_m Cov(H_m,U^t H_m)
```

cannot be interchanged from twofold mixing alone.

This is the first exact missing step in a concentration-based amplifier:
freely chosen very distant replicas concentrate, but they do not overlap and
therefore do not form a connected algebraic certificate; translations forced
to overlap are a triangular array for which pair mixing gives no covariance
control.

---

## 3. Exact robust amplification and its error ledger

Work first in the binary parity model.  A finite constraint template has
variables `x_v in F_2`, checks `e in E`, and incidence matrix `B`.  Write

```
C_e(x) = (-1)^{(Bx)_e},
epsilon_e(x) = 1_{C_e(x)=-1}.
```

Let the desired logical pair be a parity

```
L(x) = (-1)^{<b,x>},                                   (3.1)
```

where `b` is a fixed finite left block plus a far translate of a fixed finite
right block.  Usually `b = b_0 + z^N b_0`.

Define the logical coset distance

```
d_b(B) := min{ |Bx| : <b,x>=1 },
delta_b(B) := d_b(B)/|E|.                              (3.2)
```

Equivalently, every assignment with `L=-1` violates at least `d_b(B)` checks.

### Lemma 3.1 (robust error ledger)

Assume all checks are translated copies of biased parity shapes, oriented so
that

```
E C_e >= c > 0.
```

Put `p=(1-c)/2`.  If `delta_b(B)>0`, then

```
P(L=-1) <= p/delta_b(B),
E L >= 1 - 2p/delta_b(B).                              (3.3)
```

In particular, if along a sequence of templates

```
delta_b(B) >= delta > 1-c = 2p,                        (3.4)
```

and the two blocks in `b` are fixed while their separation tends to infinity,
then the resulting fixed pair correlation is bounded below by
`1-2p/delta>0`, contradicting twofold mixing whenever the endpoint parities
are centered.

#### Proof

Pointwise,

```
d_b(B) 1_{L=-1} <= sum_{e in E} epsilon_e.
```

Take expectations.  Every check has expected error at most `p`, so the right
side has expectation at most `p|E|`.  This proves the probability bound; use
`E L=1-2P(L=-1)` for the second assertion.  No independence is used. `square`

The threshold `delta>2p`, rather than merely `delta>p`, is the exact cost of
forcing the endpoint sign to have a positive expectation rather than only
showing it is not always negative.

### Lemma 3.2 (pair-concentrated error ledger)

In the setting of Lemma 3.1, put

```
Q=|E|^{-1}sum_e epsilon_e,  E Q<=p.
```

If `Var(Q)<=v` and `delta_b(B)>p`, then

```
P(L=-1) <= v/(delta_b(B)-p)^2,
E L >= 1-2v/(delta_b(B)-p)^2.                          (3.5)
```

In particular, if the template has `K=|E|` checks and

```
|Cov(epsilon_e,epsilon_f)| <= eta_K  (e != f),
```

then

```
v <= 1/(4K)+(K-1)eta_K/K.                             (3.6)
```

Thus `eta_K->0` and any uniform `delta_b(B)>p` force `E L->1`.

#### Proof

Logical failure implies `Q>=delta_b(B)`.  Chebyshev applied above the mean
`E Q<=p` gives (3.5).  Expanding the variance of `Q`, bounding each diagonal
variance by `1/4` and each off-diagonal covariance in absolute value by
`eta_K`, gives (3.6). `square`

This is the exact point at which pair mixing would amplify an arbitrarily
small positive bias: `p<1/2`, so a code with distance just above `1/2` would
suffice.  But ordinary pair mixing does not bound these within-template
covariances.  Boundary cancellation forces overlap translation differences
depending on the moving shape, so the check observable and the tested shift
both vary with `m`.  This is precisely the triangular-array gap in Section 2.

### Lemma 3.3 (replicated-template ledger from pair mixing)

Let `Q(x)=|E|^{-1}sum_e epsilon_e(x)`, so `E Q <= p`.  For each fixed template,
choose outer translates `a_1,...,a_K` far enough apart for Lemma 2.1.  Then

```
K^{-1}sum_i Q(T^{a_i}x) -> p' <= p
```

in probability as first `K` and then the separation scale tend to infinity.
If `L_i` denotes the separately translated logical bit, then pointwise

```
K^{-1}sum_i 1_{L_i=-1}
 <= (delta_b(B))^{-1} K^{-1}sum_i Q(T^{a_i}x).          (3.7)
```

Thus pair mixing rigorously supplies concentration of the total error ledger.
It does not improve the expectation estimate (3.3), and each replica has
different endpoints.  Converting the majority of these moving logical bits
back into one fixed endpoint pair is precisely the geometry problem.

The same first-moment proof works for a nonlinear CSP if one is given a
pointwise soundness implication

```
logical failure => at least delta |E| local failures.   (3.8)
```

The parity formulation is valuable because this implication and its obstruction can
be computed exactly by linear algebra.

---

## 4. Boundary algebra over `F_2[z,z^{-1}]`

Let

```
R = F_2[z,z^{-1}].
```

### 4.1 One untyped shape

For a finite shape `S subset Z`, put

```
p_S(z)=sum_{s in S} z^s.
```

A finite set `A` of translations has selector
`q_A(z)=sum_{a in A}z^a`, and the parity boundary of those checks is exactly

```
partial A = p_S q_A.                                   (4.1)
```

Hence `A` is a two-ended certificate with endpoints `u,v` iff

```
p_S q_A = z^u+z^v.                                    (4.2)
```

For a prescribed gap `N=v-u`, such a certificate exists iff
`p_S` divides `1+z^N`, and then `q_A` is unique.

### Proposition 4.1 (a scalar certificate always exists, but need not be short)

For every nonempty finite scalar shape `S`, there is some `N>0` for which
`p_S | (1+z^N)`.

#### Proof

If `S` is a singleton, `p_S` is a unit in `R` and the assertion is immediate.
Otherwise translate `S` so that its minimum is zero.  Then `p_S` has constant term one.
In the finite ring `F_2[z]/(p_S)`, multiplication by `z` is invertible.  Its
orbit is finite, so some positive power of `z` equals one.  This is exactly the
claimed divisibility. `square`

If `d=diam(S)`, one can take the order of `z` in this finite ring, which is at
most the number of its units and hence at most `2^d-1`.  This is only an upper
bound on the endpoint gap, not a useful bound on the Hamming weight of the
quotient.

For `|S|=2`, the check itself is already a two-ended certificate.  For
`|S|>=3`, the quotient may be extremely long.  Proposition 5.4 below proves
that no length bound depending only on `r=|S|` is possible along arbitrary
separated shapes.

### 4.2 Typed shapes

Cancellation is legal only between identical variable/observable types.  If
the type set is `Tau`, a shape is a vector

```
v(z)=sum_j z^{s_j} e_{tau_j} in R^Tau.                 (4.3)
```

A scalar selector of its translates has boundary `qv`.

### Lemma 4.2 (one typed shape: collinearity obstruction)

There is a certificate

```
qv=(1+z^N)b, q != 0,                                  (4.4)
```

for a fixed typed block `b` only if `v` and `b` are collinear over the fraction
field `F_2(z)`.  Equivalently, all minors

```
v_tau b_sigma - v_sigma b_tau
```

vanish.  If some type occurs in `v` but not in `b`, (4.4) is impossible.

#### Proof

Equation (4.4) is an equality of two nonzero scalar multiples of vectors over
the integral domain `R`; cross-multiplication gives the minors.  A missing
component would give `qv_tau=0`, forcing `q=0`. `square`

In particular, if all `r` roles have distinct types, then
`v_tau=z^{s_tau}`.  A fixed `b` can be collinear with `v` only when all relative
offsets of the typed shape agree with the fixed relative offsets of `b`.
Moving pairwise-separated shapes fail this condition.  The trivial boundary
`(1+z^N)v` always exists, but its endpoint block is the moving shape `v=v_m`,
so it violates the fixedness requirement in Section 1.

### 4.3 Several typed shapes

For shapes `v^(1),...,v^(q)`, form the matrix

```
A:R^q -> R^Tau,
A(q_1,...,q_q)=sum_a q_a v^(a).                        (4.5)
```

Because `R` is a PID, Smith normal form gives unimodular matrices `U,V` with

```
UAV=diag(d_1,...,d_s,0,...,0),  d_i | d_{i+1}.         (4.6)
```

### Lemma 4.3 (exact typed solvability criterion)

The fixed pair boundary `(1+z^N)b` lies in `im A` iff, writing `b'=Ub`,

```
b'_i=0 for i>s,
d_i divides (1+z^N)b'_i for 1<=i<=s.                   (4.7)
```

If `A` has full row rank, then some `N` makes (4.7) hold for every fixed `b`.

#### Proof

The first statement is coordinate-wise solvability in Smith form.  Under full
row rank there are no zero rows.  Remove monomial factors from the finitely
many nonzero invariant factors and apply Proposition 4.1 to their least common
multiple; one common `N` makes every invariant factor divide `1+z^N`. `square`

Thus several algebraically independent bad shapes can remove the typed
collinearity obstruction.  This is only existence of a possibly enormous
certificate.  It supplies neither a correlation rule for all those shape
types nor robust soundness.

---

## 5. Translation geometry: the decisive robustness obstruction

Fix a finite collection of typed shapes

```
S^(1),...,S^(q).
```

First reduce every row modulo two and identify identical translated rows.
Thus occurrences of the same type at the same offset cancel in pairs, and
each distinct translated check is used at most once.  Literal repetitions are
the same random variable and do not create independent evidence.  For a
variable type `tau`, define

```
Delta_tau = sum_{a=1}^q #{mod-2 surviving occurrences of type tau in S^(a)},
Delta = max_tau Delta_tau.                             (5.1)
```

### Lemma 5.1 (bounded coordinate degree)

Every coordinate `(n,tau)` belongs to at most `Delta_tau` distinct translated
checks.

#### Proof

For a fixed occurrence `(s,tau)` in shape `a`, exactly one translate of that
shape places the occurrence at `n`, namely the translate by `n-s`.  Sum over
the finitely many occurrences and shapes. `square`

This elementary fact is unaffected by how large or irregular the offsets are.
If two nominal shape types give the same translated row, identifying them can
only lower the degree.

If a decoder insists on querying an identical row several times, Theorems 5.2
and 5.3 apply to its distinct-row support.  Counting multiplicity as separate
penalties changes `Delta` to the corresponding weighted degree, but every
copy has covariance `Var(epsilon_e)` with every other copy.  Hence it supplies
neither edge-disjoint certificates nor the `eta_K->0` hypothesis of Lemma 3.2;
it is repetition of a datum, not amplification.

### Theorem 5.2 (no many edge-disjoint shared-endpoint certificates)

Let `b != 0` be any fixed finite boundary.  Any family of pairwise edge-disjoint
certificates `F_1,...,F_K`, all satisfying `partial F_i=b`, has

```
K <= min_{v in supp(b)} deg(v) <= Delta.                (5.2)
```

This holds with no restriction on certificate length.

#### Proof

For every `v in supp(b)`, each certificate contains an odd, hence nonzero,
number of checks incident to `v`.  Edge-disjoint certificates must use
distinct incident checks there.  Apply Lemma 5.1. `square`

Allowing paths to share their first or last check does not help: that shared
check is a common one-error cut which flips every certificate.  Thus the same
local bottleneck remains in a robust decoder ledger.

### Theorem 5.3 (absolute coset-distance bound)

For every parity-check system made from these translated shapes and every
nonzero logical parity `b`, the distance (3.2) satisfies

```
d_b(B) <= min_{v in supp(b)} deg(v) <= Delta,
delta_b(B) <= Delta/|E|.                               (5.3)
```

#### Proof

Choose any `v in supp(b)` and use the assignment `x=1_{v}`.  Then
`<b,x>=1`, while `Bx` is supported exactly on the checks incident to `v`.
This is an admissible competitor in (3.2). `square`

Combining Lemma 3.1 and Theorem 5.3 shows the problem quantitatively.  A local
bias `c` has error rate `p=(1-c)/2>0`.  A growing system would require
`delta>2p`, while `delta<=Delta/|E|->0`.  Equivalently, flipping one fixed
endpoint symbol changes only `Delta` local tests, so no fixed-endpoint CSP
whose soundness is based only on these tests can have a positive asymptotic
relative gap.

An expander can evade this bound only by encoding one logical endpoint into a
growing block of physical variables or by letting the number of genuinely
different shape types grow.  The first makes the endpoint observable move
with the construction and therefore fails (1.2); the second is not an
amplification from one fixed shape or a fixed finite family and requires a new
simultaneous-correlation argument.

### Proposition 5.4 (superlacunary shapes have no uniformly short certificate)

Fix `r>=3` and `L>=1`.  Let

```
S={s_1,...,s_r},  d_i=s_i-s_1 (i=2,...,r).
```

Assume the following bounded dissociation condition:

```
sum_{i=2}^r c_i d_i = 0 and sum_i |c_i| <= 4L+2
implies every c_i=0.                                   (5.4)
```

Then there is no polynomial `q in R` of Hamming weight at most `L` for which

```
p_S q = z^u+z^v, u != v.                               (5.5)
```

#### Proof

Write `q=sum_{a in A}z^{t_a}`, `|A|<=L`.  Join two translation vertices
`a,b` when occurrences in `S+t_a` and `S+t_b` coincide.  The overlap graph is
connected.  Indeed, each connected component contributes a nonzero summand
`p_S q_C`; a nonzero product by the nonmonomial `p_S` cannot be a monomial,
because its lowest and highest terms are distinct and cannot cancel.  Since
the total product has only two terms, there can be only one component.

Normalize `s_1=0` and let `e_1=0,e_2,...,e_r` be the standard points in
`Z^{r-1}`.  Along an overlap edge

```
t_b-t_a=d_i-d_j,
```

lift this difference formally to `e_i-e_j`.  A simple path has at most
`L-1` edges.  Condition (5.4) implies that the formal lift from a fixed root to
each vertex is independent of the chosen path: the difference of two such
paths is a relation of `l^1` norm at most `4L-4`.  Call the lift `c_a`.

The same condition shows that two actual occurrences coincide iff their
formal monomials coincide:

```
t_a+d_i=t_b+d_j  iff  c_a+e_i=c_b+e_j.                 (5.6)
```

The relevant difference has `l^1` norm at most `4L-2`.  Therefore the
cancellation pattern in (5.5) lifts exactly to the multivariate Laurent
polynomial identity

```
(1+y_2+...+y_r) (sum_{a in A} y^{c_a})
   = two monomials.                                    (5.7)
```

But the Newton polytope of the first factor has dimension `r-1>=2`, and the
Newton polytope of a nonzero product is the Minkowski sum of the Newton
polytopes of its factors.  It therefore has dimension at least two, whereas a
two-monomial polynomial has a line-segment Newton polytope.  Contradiction.
`square`

For every fixed `r>=3` there is a single separated sequence defeating every
fixed length.  For example, take

```
S_m={0, M_m, M_m B_m, ..., M_m B_m^{r-2}},
M_m -> infinity, B_m -> infinity.                      (5.8)
```

For each fixed `L`, eventually `B_m>4L+2`; highest-digit domination verifies
(5.4), and all pair gaps tend to infinity.  Proposition 4.1 still gives a
certificate for each individual `m`, so (5.8) separates algebraic existence
from any uniform length or robust signal.

This proposition covers arbitrary `r>=3`.  For `r=2` it is false for the right
reason: one edge is itself a two-ended certificate, and the original issue is
already ordinary pair correlation.

---

## 6. Paths, cycles, LDPCs, and local decoding

### 6.1 A single path loses signal exponentially

If a length-`ell` certificate has boundary `b`, then algebraically

```
L = product_{e in F} C_e.                              (6.1)
```

Even in the best stochastic case in which the checks are genuinely
independent and all have mean `c`,

```
E L = c^ell.                                           (6.2)
```

Thus any argument which merely multiplies a long chain has exponentially
vanishing signal.  Pair mixing does not improve (6.2), because it supplies
less than full independence and generally does not apply at the forced
within-certificate offsets.

### 6.2 Many paths require an unavailable endpoint cut

If `K` edge-disjoint certificates share the same boundary, then a bad logical
bit forces at least one negative check on every certificate, hence at least
`K` negative checks.  This is the desired robust mechanism.  Theorem 5.2 says
`K<=Delta` for a fixed finite shape family.  Repetition after the endpoint cut
cannot improve adversarial soundness.

### 6.3 Why a standard expander/LDPC theorem cannot simply be imported

A valid use of an expander-code or local-decoding theorem would require, at a
minimum:

1. a fixed code and a specified word/codeword relation;
2. a Hamming error bound, either adversarial or from an explicitly justified
   channel model;
3. the theorem's exact degree, distance, rate, query, and randomness
   hypotheses;
4. a decoder whose output is the fixed endpoint observable in (1.2); and
5. uniform control as the moving shape changes.

Here the check vector is the exact syndrome `Bx` of the same random process,
not an independent channel corruption of a known codeword.  Local bias is
unconditional, not conditional on a message.  Pair mixing can concentrate a
fixed template's total error only after using freely separated outer copies.
Finally, Theorem 5.3 directly rules out the needed fixed-endpoint relative
distance for a growing system from finitely many translated shapes.  Hence no
standard LDC statement applies without a new construction satisfying all of
these hypotheses.

---

## 7. Adversarial audit tests

These are finite or triangular-array tests of a proposed proof.  Except where
explicitly stated, they are not claimed to be mixing `Z`-process
counterexamples.

### Test A: iid noisy parity

Let `C_1,...,C_ell` be independent signs with `E C_i=c`.  Each check has the
required bias and every pair is independent, but the path boundary
`L=product_i C_i` has mean `c^ell`.  Any purported long-path amplifier must
explain exactly where it gets more information than this model.

### Test B: vanishing common noise

Let `H` be an unbiased hidden sign.  Conditional on `H`, let
`Y_1,...,Y_N` be independent with

```
E(Y_i | H)=c+delta_N H,
delta_N=N^{-1/4}, |c|+delta_N<1.
```

Then

```
E Y_i=c,
Cov(Y_i,Y_j)=delta_N^2=N^{-1/2} -> 0                  (i != j),
```

yet the sample mean recovers `H` with probability tending to one because its
conditional displacement `delta_N` dominates its `N^{-1/2}` sampling scale.
Thus vanishing pair covariances do not control collective decoder tails.  This
is the finite triangular analogue of the nonuniformity in Section 2.

### Test C: common-noise secret sharing

Let `H,U_1,...,U_{ell-1}` be independent unbiased signs and set

```
Y_i=U_i (i<ell),
Y_ell=H product_{i<ell}U_i.
```

Every proper set of shares of size at most `ell-1` contains no information
about `H`; in particular the shares are pairwise independent.  Nevertheless
`product_iY_i=H`.  Pairwise independence never licenses multiplying a cycle or
path as if all errors were independent.

### Test D: biased, exactly pairwise-independent checks with forced bad parity

Let `q=2^d`, let `W` be uniform on `F_q^2`, and index `q+1` checks by the
projective classes of nonzero linear functionals `lambda:F_q^2->F_q`.  Put

```
C_lambda=(-1)^{1_{lambda(W)=0}}.
```

For distinct projective classes `lambda,mu`, the map
`W -> (lambda(W),mu(W))` is invertible.  Hence the checks are pairwise
independent and

```
E C_lambda=1-2/q >0.
```

If `W!=0`, exactly one projective kernel contains `W`; if `W=0`, all `q+1`
kernels contain it.  Since `q+1` is odd,

```
product_lambda C_lambda=-1 identically.               (7.1)
```

This example even passes exact pairwise independence and positive local bias,
while the global parity is deterministically the opposite sign.  Its expected
error fraction is `1/q`, whereas the one-error logical distance fraction is
`1/(q+1)`; it sits exactly on the wrong side of the ledger in Lemma 3.1.

### Test E: LFSR finite models

Let `p` be a primitive polynomial of degree `d` over `F_2`, let `A` be its
companion matrix of order `N=2^d-1`, let `W` be uniform on `F_2^d`, and put

```
X_t=lambda(A^t W)
```

for a nonzero linear functional `lambda`.  Distinct `X_s,X_t`, modulo the
period, are independent unbiased bits because their defining nonzero
functionals are distinct and hence linearly independent over `F_2`.  At the
same time `p(A)=0` gives an exact translated parity recurrence with shape equal
to the support of `p`.

The stationary process so obtained is periodic, hence not mixing.  Letting
`d->infinity` produces finite models which pass every fixed pair test while
retaining a moving long recurrence.  Therefore an argument based only on
finite pair marginals cannot work; it must use consistency inside one
stationary mixing process across all scales.  No assertion about the existence
of primitive polynomials of a prescribed sparse weight is needed for this
test; it applies whenever such a polynomial is proposed.

### Test F: superlacunary moving shapes

The shapes (5.8) pass ordinary separation but, by Proposition 5.4, defeat every
fixed certificate length.  Any universal path/cycle construction for arbitrary
separated `r`-tuples must therefore either use lengths tending to infinity or
use several genuinely different shapes.  In the first case Test A applies; in
the second case one must supply a simultaneous typed-module and error-distance
analysis rather than assuming the shapes are compatible.

---

## 8. Arbitrary `r` and ordinary tuple convergence audit

All purely algebraic and degree statements above hold for every finite
`r`.  The points which change with `r` are the following.

1. A failure of `r`-fold convergence yields a centered `r`-correlation only
   after lower orders have been disposed of, most cleanly by choosing minimal
   bad `r`.  One must not use the desired all-orders conclusion in that
   reduction.

2. For a minimal bad `r`, the limiting off-diagonal joining is pairwise
   independent, but it need not be jointly independent and its diagonal action
   need not be mixing.  This is exactly why fixed outer translations of the
   moving `H_m` need not decorrelate.

3. The covariance of two overlapping translated bad checks is a `2r`-fold
   moment.  Twofold mixing gives no bound on it.  Grouping the `2r` positions
   into `r` far-separated clusters does not help: it asks for an `r`-fold
   limit of new cluster observables and is potentially the same bad joining
   again.

4. For odd `r`, a scalar selection with a two-point boundary necessarily uses
   an even number of checks, since total incidence parity is `r|E| mod 2`.
   This minor necessary condition supplies no robustness.

5. Proposition 5.4 is valid uniformly for every fixed `r>=3` and gives an
   explicit adversarial separated sequence.  The degree bounds use only the
   total number of occurrences and are likewise independent of any ordering or
   arithmetic regularity of the shape.

6. A finite set of several moving typed shapes may have full row rank, in which
   case Lemma 4.3 guarantees some exact pair boundary.  Ordinary tuple
   convergence supplies a bias for each shape separately, but not pairwise
   decorrelation of the checks at their forced overlaps, and the certificate
   may have arbitrarily small relative distance.  Algebraic solvability is not
   the missing probabilistic theorem.

---

## 9. Strongest rigorous route and exact missing step

The following conditional route is complete:

1. Reduce a bad correlation to exact involutive typed parity checks with
   uniform bias `c>0`.
2. For infinitely many endpoint gaps `N_m`, construct finite translated check
   matrices `B_m` with boundary `(1+z^{N_m})b_0`, where `b_0` is fixed and
   centered.
3. Prove the pointwise coset bound

   ```
   min{ |B_mx| : <(1+z^{N_m})b_0,x>=1 }
      > (1-c)|E_m|.                                    (9.1)
   ```

4. Apply Lemma 3.1 to get a fixed pair correlation bounded away from zero,
   contradicting mixing.

No independence, decoder theorem, or concentration theorem is needed after
(9.1).  If a construction establishes a slightly different pointwise
soundness statement, Lemma 3.2 gives the precise way pair mixing may be used
to concentrate replicated total error.

For one fixed shape or any fixed finite family, Theorem 5.3 makes (9.1)
impossible once `|E_m|` grows: its left side is at most the fixed constant
`Delta`.  Proposition 5.4 forces growth for arbitrary superlacunary shapes.
Therefore the proposed robust finite amplification route is rigorously closed
at exactly this scope.

The only presently visible escape is a **growing-shape amplifier**: use more
and more distinct members of the bad sequence so that the endpoint degree
itself grows proportionally to the number of checks.  To become a proof this
would require all of the following new lemmas, none supplied by ordinary
mixing:

* a uniform typed Smith/boundary construction for arbitrary separated shapes;
* a relative coset distance greater than `1-c`, not just nonzero rank;
* a legal passage from the original general correlation to parity checks;
* control of the joint error ledger at forced overlaps, or a purely
  first-moment pointwise soundness proof; and
* a fixed finite endpoint block independent of how many shapes are used.

Superlacunary and LFSR tests should be applied to any candidate for these
lemmas.  Without such a new cross-scale mechanism, pairwise variance plus
expander/LDPC/path/cycle geometry cannot turn a nonzero moving
`r`-correlation into a fixed pair correlation.

---

## 10. Literature boundary

This note uses only the elementary arguments proved above.  For context, the
joining formulation and the special rigidity of continuously determined
pairwise-independent joinings are discussed by E. Janvresse and T. de la Rue,
*A Class of Pairwise-Independent Joinings* (2007), and the obstruction to a
literal one-dimensional 3-dot adaptation is discussed by T. de la Rue,
*2-fold and 3-fold mixing: why 3-dot-type counterexamples are impossible in
one dimension* (2006).  No theorem from those papers, and no standard LDC
theorem, is used as a black box here.
