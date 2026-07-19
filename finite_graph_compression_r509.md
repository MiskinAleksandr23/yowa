# R-509: finite-resolution literal graph matrices, refinement leakage, and a triangular complexity stress

## 0. Scope and verdict

Fix one invertible mixing probability-preserving transformation `T` and
write `U f=f o T` for its Koopman unitary.  This note tests the following
route at the bounded quadratic endpoint supplied by R-493 and R-504:

```text
clip first, compress literal graph rows to finite partitions,
use exact inverse/commutation identities there, and refine last.       (0.1)
```

The audit has four positive conclusions and one exact boundary.

1. At one fixed finite partition, literal two-coordinate graph rows give
   honest finite matrices.  Their adjoints are the matrices of the inverse
   rows, and every matrix entry has the ordinary fixed-test mixing limit.
   The refinement error for a clipped `r`-fold correlation is uniform in
   all row times:

   ```text
   error <= r (2B)^(r-1) max_i ||f_i-E_k f_i||_2.     (0.2)
   ```

2. Compression does **not** inherit the full inverse or the one-generator
   multiplication law.  If `P` is the finite conditional expectation and

   ```text
   K_t=P U^t P,
   ```

   then exactly

   ```text
   K_t^*=K_(-t),
   K_aK_b-K_(a+b)=-P U^a(I-P)U^bP.                  (0.3)
   ```

   The right side is the unresolved intermediate-resolution leakage.  The
   full graph maps do satisfy all inverse and commutation identities, but
   as typed unitaries between **moving translated partition spaces**.

3. A word of `h` compressed graph maps differs from the uncompressed word
   by the sum of the `h-1` intermediate leakage norms.  Thus a finite
   resolution can compare `HA` and `AH` only if it approximates every
   row-dependent intermediate translate occurring in both chronological
   orders.  R-493's clipping bounds amplitudes and tails; it does not give
   this collective compactness.

4. The refinement-versus-row ledger is explicit.  If fixed-resolution
   matrices of dimensions `D_k,E_k` converge entrywise with maximal error
   `delta_(m,k)`, then

   ```text
   ||M_(m,k)-M_(infinity,k)||
      <=sqrt(D_kE_k) delta_(m,k).                    (0.4)
   ```

   Mixing says only `delta_(m,k)->0` for each fixed `k`.  It gives no
   conclusion when `k=k(m)` is the resolution needed to retain an inverse
   graph leg or a transverse history.

5. This gap is sharp even for the two-sided Bernoulli shift, hence even in
   an all-orders-mixing system and for bounded signs on which clipping is
   the identity.  Its finite cylinder matrices are partial permutation
   matrices.  Every fixed resolution eventually sees zero, whereas the
   diagonal resolution has an inverse product and a commutator of norm one.
   A two-index version is exactly the triangular array

   ```text
   1_(n<=m)  versus  1_(m<=n).                       (0.5)
   ```

   Retaining `h` distinct intermediate Bernoulli translates exactly needs
   `2^h` atoms.  Even `L2` error at most `epsilon` for every translate forces
   partition entropy at least

   ```text
   h [1-h_2(epsilon^2/2)].                           (0.6)
   ```

Consequently a carefully ordered finite refinement rigorously recovers the
already licensed fixed-face identities, but it does not annihilate the
R-494 transverse `HA` corner or establish R-498 Boolean union-support
preservation.  The missing statement would be a uniform finite-rank
tightness, a support-complexity bound separated from the row scales, or an
operator-valued uniform mixing estimate for the actual physical transverse
family.  None follows from clipping or ordinary twofold mixing.

The Bernoulli construction below is an implication stress for the proposed
finite-resolution argument.  It is not a counterexample to multiple
mixing.  No singular full graph pullback is used as an operator from a
product-reference `L2` space.

---

## 1. Fixed finite Koopman compressions

Let `cal P` be a finite measurable partition of `X`, let

```text
V_calP=L2(sigma(cal P)),       P_calP=E(.|sigma(cal P)).       (1.1)
```

Constants may either be retained or removed.  Define

```text
K_t^calP=P_calP U^t P_calP:V_calP->V_calP.           (1.2)
```

These are the finite matrices of the literal graph joining

```text
x |-> (x,T^t x).                                    (1.3)
```

Indeed, for `f,g in V_calP`,

```text
<K_t^calP f,g>=int f(T^t x) conjugate(g(x)) dmu(x). (1.4)
```

### Proposition 1.1 (exact compression ledger)

For all integers `a,b,t`,

```text
(K_t^calP)^*=K_(-t)^calP,                            (1.5)

K_a^calP K_b^calP-K_(a+b)^calP
 =-P_calP U^a(I-P_calP)U^bP_calP,                   (1.6)

[K_a^calP,K_b^calP]
 =P_calP U^b(I-P_calP)U^aP_calP
  -P_calP U^a(I-P_calP)U^bP_calP.                   (1.7)
```

For `f in V_calP`,

```text
||f||_2^2-||K_t^calP f||_2^2
 =||(I-P_calP)U^t f||_2^2.                          (1.8)
```

#### Proof

Equation (1.5) follows from `P_calP=P_calP^*` and
`(U^t)^*=U^(-t)`.  Insert `P_calP=I-(I-P_calP)` between `U^a` and `U^b`
to obtain (1.6); subtract the same formula with `a,b` interchanged to get
(1.7).  Finally `P_calP` is an orthogonal projection and `U^t` is unitary,
so Pythagoras gives (1.8).  QED.

Thus the adjoint is exact at fixed resolution.  The stronger assertion

```text
K_(-t)^calP K_t^calP=I                              (1.9)
```

is false unless the translated finite space has no leakage.  Formula (1.8)
is precisely the finite-partition conditional variance which appears in
R-489.

### 1.1 Where the exact graph identities live

Put

```text
cal P_t=T^(-t)cal P.                                 (1.10)
```

The full `U^t` is a unitary permutation of atoms, with the exact typing

```text
U^t:V_calP -> V_(cal P_t),
U^(-t)U^t=I.                                        (1.11)
```

For a word `t_1,...,t_h`, the maps between the successive translated
partition spaces compose exactly and, because all are powers of one `U`,
all correctly typed diagrams commute.  These spaces move with the row.
Projecting every one of them back to `V_calP` produces (1.6)--(1.8).

There is no nontrivial fixed finite-dimensional repair in a mixing system.
If a finite-dimensional subspace `V subset L2_0(mu)` is invariant under
both `U^t` and `U^(-t)` for one `t!=0`, then the unitary `U^t|V` has an
eigenvector `v!=0`.  But

```text
|<U^(nt)v,v>|=||v||_2^2                             (1.12)
```

for every `n`, contradicting mixing.  Hence an exact fixed finite graph
category contains only constants.  Nonconstant inverse information must be
carried by moving spaces or lost through (1.8).

---

## 2. A finite word and all intermediate leakage terms

Let `P` be any orthogonal projection, put `Q=I-P`, and suppose
`f in ran(P)`.  For integers `t_1,...,t_h`, set

```text
s_j=t_1+...+t_j.                                    (2.1)
```

### Proposition 2.1 (word leakage)

One has

```text
||P U^(t_h)P ... P U^(t_1)P f-P U^(s_h)f||_2
 <=sum_(j=1)^(h-1)||Q U^(s_j)f||_2.                 (2.2)
```

#### Proof

Replace, from right to left, each of the `h-1` internal copies of `P` by
`I`.  The difference created at the cut following the exact prefix
`U^(s_j)f` is a product of contractions applied to `Q U^(s_j)f`.  Sum the
resulting norms.  QED.

For two orderings of the same one-generator word, the full uncompressed
products agree.  Applying (2.2) to both orderings gives

```text
||W_P(t_1,...,t_h)f-W_P(t_(pi(1)),...,t_(pi(h)))f||_2
 <=sum_(j<h)||Q U^(s_j)f||_2
   +sum_(j<h)||Q U^(s_j^pi)f||_2.                   (2.3)
```

This is the exact finite-resolution requirement behind an `HA/AH`
exchange.  A fixed partition works only when it sees all partial translates
in both histories.  The outer history in R-494 makes those intermediate
vectors depend on the older row parameters and on the transverse
rematching.  Fixed-test mixing does not make the right side of (2.3)
uniformly small.

---

## 3. What clipping and finite approximation do give

Let `f_0,...,f_(r-1)` be centered measurable functions with

```text
||f_i||_infinity<=R,
g_i=P_k f_i,
epsilon_i=||f_i-g_i||_2.                            (3.1)
```

Conditional expectation preserves the bound `R`.  At every literal graph
row, with arbitrary integer times `p_i`, telescoping the product gives

```text
|int product_i f_i(T^(p_i)x)dmu
   -int product_i g_i(T^(p_i)x)dmu|
 <=R^(r-1)sum_i||f_i-g_i||_1
 <=R^(r-1)sum_i epsilon_i.                          (3.2)
```

No mixing rate enters (3.2).  In the R-493 notation,

```text
f_i=q_(d,B)^circ,       R<=2B,                       (3.3)
```

so a common error `epsilon` gives exactly (0.2).  Combining this with
R-493's clipping estimate yields the legitimate ledger

```text
|K_d-K_(d,B,k)^step|
 <=C_(r,h)B^(-gamma)+C_(r,h)B^(-r(r-2))
   +r(2B)^(r-1)epsilon_(d,B,k),                     (3.4)

gamma=r-2-1/(r-1),
epsilon_(d,B,k)=||q_(d,B)^circ-P_kq_(d,B)^circ||_2. (3.5)
```

For each fixed `d,B`, martingale convergence gives
`epsilon_(d,B,k)->0`.  The quantifier is not uniform in `d`.

### Proposition 3.1 (clipping does not create collective compactness)

In the physical quadratic direct limit, choose `B` sufficiently large.
Then the family

```text
{q_(d,B)^circ:d>=d_0}                               (3.6)
```

is not relatively compact in `L2`.

#### Proof

R-468's exact nested regression gives, for `d>e`,

```text
<q_d,q_e>=r^(-(d-e))||q_e||_2^2,                    (3.7)
```

and `||q_d||_2^2->V=2sigma^4>0`.  Pass to a subsequence whose depth gaps
are so large that the cross terms in (3.7) are at most `V/8`.  Its members
are separated by a fixed positive `L2` distance.  R-504 Lemma 1.1 gives

```text
sup_d||q_d-q_(d,B)^circ||_2->0       as B->infinity. (3.8)
```

For one sufficiently large fixed `B`, the clipped subsequence remains
separated.  QED.

For a bounded set in a Hilbert space, uniform approximation by finite-rank
projections is equivalent to relative compactness.  Hence no fixed
increasing sequence of finite partitions can make

```text
sup_d epsilon_(d,B,k)->0.                            (3.9)
```

The clip is a bounded range condition, not a bound on measurable or orbit
complexity.

---

## 4. Fixed-resolution row convergence and its dimension cost

Let `M_(m,k):C^(D_k)->C^(E_k)` be the matrix of a finite-partition graph
kernel in fixed orthonormal bases, and let `M_(infinity,k)` be its licensed
fixed-resolution limit.  Define

```text
delta_(m,k)=max_(i,j)
 |(M_(m,k)-M_(infinity,k))_(j,i)|.                  (4.1)
```

### Lemma 4.1 (entry-to-operator ledger)

```text
||M_(m,k)-M_(infinity,k)||
 <=||M_(m,k)-M_(infinity,k)||_HS
 <=sqrt(D_kE_k)delta_(m,k).                         (4.2)
```

If a word of `h` such matrices has every factor bounded by `C`, replacing
all factors by their limits costs at most

```text
h C^(h-1) max_j sqrt(D_(j,k)E_(j,k))delta_(j,m,k).  (4.3)
```

#### Proof

The first assertion is the elementary Hilbert--Schmidt estimate.  The
second follows by telescoping the product.  QED.

For a fixed finite partition, ordinary mixing or an already known proper
mixing order makes every relevant matrix coefficient converge, hence

```text
delta_(m,k)->0              for each fixed k.        (4.4)
```

To make (4.3) at most `epsilon`, one must take the row beyond a threshold

```text
N(k,epsilon,h)
 =min{N: sup_(m>=N)delta_(m,k)
       <=epsilon/[hC^(h-1)sqrt(D_kE_k)]}.            (4.5)
```

Twofold mixing asserts that (4.5) is finite for fixed `k`; it gives no
upper bound as `k->infinity`.  In an adjacent-axis exchange the partition
which controls (2.3) depends on the other row index.  The required limit is
therefore diagonal in `(m,k)`, whereas (4.4) is only vertical.

This also identifies the legal use of finite partitions in the ordered
hierarchy.  Fix the lower-depth test first, choose `k`, and only then send
the newest graph row past (4.5).  This recovers the forward and adjoint
face identities.  It cannot reverse two already nested row limits, because
the partition needed for the first limit then moves with the second.

---

## 5. A literal Bernoulli triangular finite-matrix stress

Let

```text
X={-1,1}^Z,          mu=(one-half,one-half)^Z,       (5.1)
```

and let `T` be the two-sided Bernoulli shift.  Put

```text
chi_j(x)=x_j,        U chi_j=chi_(j+1).              (5.2)
```

For `L>=0`, let `cal P_L` be the finite cylinder partition generated by
`chi_0,...,chi_L`, let `P_L` be conditional expectation onto it, and put

```text
H_L=L2_0(cal P_L),       K_(t,L)=P_LU^tP_L|H_L.     (5.3)
```

The Walsh characters

```text
chi_S=product_(j in S)chi_j,
empty!=S subset {0,...,L},                           (5.4)
```

are an orthonormal basis of `H_L`.  Directly,

```text
K_(t,L)chi_S=
  chi_(S+t),   if S+t subset {0,...,L},
  0,           otherwise.                           (5.5)
```

Thus every `K_(t,L)` is a finite partial permutation matrix and

```text
K_(t,L)^*=K_(-t,L).                                  (5.6)
```

For fixed `L`,

```text
K_(t,L)=0 on H_L       whenever |t|>L.              (5.7)
```

Nevertheless, at the diagonal resolution `L=n`,

```text
K_(n,n)chi_0=chi_n,
K_(-n,n)chi_n=chi_0,
K_(-n,n)chi_0=0.                                    (5.8)
```

Consequently

```text
K_(-n,n)K_(n,n)chi_0=chi_0,
K_(n,n)K_(-n,n)chi_0=0,                             (5.9)

||[K_(-n,n),K_(n,n)]||=1.                           (5.10)
```

The full operators satisfy `U^(-n)U^n=U^nU^(-n)=I`; the norm-one defect is
entirely the intermediate projection in (1.7).

There is also an exact two-index version.  For positive `m,n`, define

```text
F_L(m,n)=||K_(-n,L)K_(m,L)chi_0||_2^2.              (5.11)
```

Equation (5.5) gives

```text
F_L(m,n)=1_(0<=n<=m<=L).                            (5.12)
```

Therefore

```text
F_(max(m,n))(m,n)=1_(n<=m),                         (5.13)

F_(max(m,n))(n,m)=1_(m<=n).                         (5.14)
```

For every fixed `L`, both expressions are eventually zero as the row
indices escape.  Along the necessary moving resolution they give the two
opposite triangular sectors.  This is the finite-matrix realization of the
ordered-limit obstruction audited abstractly in R-495.

Every vector in (5.8)--(5.14) takes only the values `-1,+1`.  For every
clipping level `B>=1`, clipping and recentering leave it unchanged.  The
stress therefore survives uniform `L^p` bounds of every order and the
strongest possible tail control.

The Bernoulli shift is mixing of all orders.  Hence this construction does
not give a bad off-diagonal joining; it proves that fixed-resolution
matrix convergence plus exact full Koopman commutation does not justify a
diagonal refinement or a filtered limit exchange.

---

## 6. Exact and approximate refinement complexity

Let `s_1,...,s_h` be distinct integers.  The Bernoulli signs

```text
chi_(s_1),...,chi_(s_h)                              (6.1)
```

are independent.  A partition making all of them measurable has at least
`2^h` positive atoms.  This is the exact common refinement required to
retain every intermediate translate in (2.2).

There is a quantitative approximate version.  Let `cal Q` be any finite
partition and suppose

```text
||chi_(s_j)-E(chi_(s_j)|cal Q)||_2<=epsilon<1
                 for every j.                       (6.2)
```

Let `Z` be the atom label of `cal Q`, and put
`m_j(Z)=E(chi_(s_j)|Z)`.  The Bayes predictor `sgn(m_j)` has error

```text
p_j=(1/2)E(1-|m_j|)
 <=(1/2)E(1-m_j^2)
 <=epsilon^2/2.                                     (6.3)
```

Writing `h_2` for binary entropy, Fano's binary inequality gives

```text
I(chi_(s_j);Z)>=1-h_2(epsilon^2/2).                 (6.4)
```

Since the signs are independent,

```text
sum_j I(chi_(s_j);Z)
 <=I((chi_(s_1),...,chi_(s_h));Z)
 <=H(Z).                                            (6.5)
```

Hence

```text
H(cal Q)>=h[1-h_2(epsilon^2/2)],                    (6.6)

#atoms(cal Q)>=2^(h[1-h_2(epsilon^2/2)]).           (6.7)
```

Thus approximate preservation of a positive-density history already has
exponential finite-partition complexity.  Formula (4.5) then asks for
matrix-coefficient control at accuracy exponentially small in the history
length.  Ordinary mixing supplies no such uniform estimate.

---

## 7. Multi-coordinate graph matrices and the singular-adjoint warning

Let

```text
G_p(x)=(T^(p_1)x,...,T^(p_s)x)                      (7.1)
```

and fix finite partitions `cal A` of the anchor and `cal B` of `X^s`.
The finite joint table

```text
lambda_p(A_i times B_j)
 =mu{x:x in A_i, G_p(x) in B_j}                     (7.2)
```

defines a genuine finite conditional-expectation matrix.  Using the actual
finite remote marginal makes it a contraction; after diagonal
identification with a fixed limiting marginal, its adjoint is the ordinary
transpose matrix and all fixed-resolution entries converge whenever the
corresponding proper mixing order is licensed.

This finite statement must not be promoted to a bounded full-resolution
adjoint on `L2(mu^s)`.  The graph pullback

```text
F |-> F o G_p                                         (7.3)
```

is defined for bounded representatives, but is generally unbounded from
`L2(mu^s)` to `L2(mu)`, because the graph law is singular relative to
product measure.  Already for the diagonal map on an atomless space, take
an equal partition `A_1,...,A_N` and

```text
F_N=1_(union_i A_i times A_i).                       (7.4)
```

Then

```text
||F_N||_(L2(mu^2))=N^(-1/2),
||F_N(x,x)||_(L2(mu))=1.                             (7.5)
```

The norm ratio tends to infinity.  Exact same-index inversion at full
graph resolution therefore cannot be passed through a fictitious bounded
product-space adjoint.

At finite resolution, exact inversion is recovered only by choosing a
row-adapted remote partition whose graph pullback resolves the anchor
partition.  That remote partition moves with `p`; comparing it with another
row requires the common refinements quantified in Section 6.  The two
descriptions are therefore:

```text
fixed rectangular partitions:
  fixed matrices and convergent adjoints, but leakage (1.8);

moving graph-adapted partitions:
  exact inverse/commutation diagrams, but growing complexity and no
  fixed-test mixing limit.                           (7.6)
```

---

## 8. Consequence for the transverse `HA` frontier

R-494 places the only surviving adjacent `HA` coefficient in a transverse
pair-shell corner.  R-498 would kill it if all coordinate-face projections
formed one commuting Boolean support grading.  Finite graph compression
does not supply either assertion.

At fixed resolution it inserts the intermediate conditional expectation
`P` and leaves precisely the leakage terms (1.7) and (2.3).  Refining until
those terms are small requires a partition which tracks the row-dependent
transverse payloads in both chronological orders.  R-493 and R-504 give
one fixed bounded core and excellent uniform tail estimates, but
Proposition 3.1 shows that these cores are not collectively finite-rank.
Section 6 quantifies the possible exponential history complexity.

Taking the graph row first at fixed resolution is legal and reproduces the
known face identities.  Taking the refinement first restores the finite
graph inverse but makes the tests move with the row.  The triangular
Bernoulli matrices show that the two limit orders can differ by one even
when the underlying transformation is Bernoulli and every full Koopman
word commutes exactly.

Accordingly the finite-resolution route does not prove the desired
transverse commutator or Boolean union-support leakage estimate.  A valid
continuation would have to prove, from the **actual ordered physical graph
recursion**, at least one of the following new statements:

```text
(i) uniform finite-rank tightness of the clipped transverse family;
(ii) a subexponential support-complexity bound tied to the graph scales;
(iii) an operator-valued mixing estimate uniform on the growing
      graph-adapted partitions;
(iv) a signed cancellation estimate which controls (1.7) without making
     every intermediate translate measurable.                       (8.1)
```

None of (i)--(iv) is a consequence of ordinary twofold mixing, clipping,
finite-dimensional compactness at each fixed resolution, or the formal
commutativity of the powers of one Koopman unitary.  This marks R-509 as a
completed finite-resolution audit and an exact implication stress, not as
a proof or a physical counterexample.

