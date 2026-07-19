# R-865: every bad triple cluster has one bounded rank-one scalar return tree

## 0. Verdict

**DIRECT ORDER-THREE REDUCTION / R-813 AND COMPILER C1--C4 BYPASSED /
RANK-ONE EDGE CLOSED AFTER PINSKER-FIRST LOCALIZATION / STRICT SCALAR
GRAPH DECOHERENCE OPEN.**

Let `T` be an invertible mixing automorphism of a standard probability
space, let `U f=f o T`, and suppose a pairwise-separated triple row has a
nonproduct cluster:

```text
lambda_j=(Id,T^(a_j),T^(b_j))_*mu ->lambda,
|a_j|, |b_j|, |a_j-b_j| ->infinity.                       (0.1)
```

For a theorem-level failure of threefold mixing, first use the standard
relative-Pinsker theorem to replace `T` by the nonproduct Pinsker-factor
image of this row.  The new base is still mixing and now satisfies

```text
h_mu(T)=0.                                                (0.2)
```

This order is essential: all functions below are chosen **after** this
localization.

Let

```text
K:L2(mu^2)->L2(mu),       Kv=E_lambda[v(y,z)|x],
H=L2_0(mu),               K_0=K|_(H tensor H).             (0.3)
```

Pairwise product marginals imply

```text
lambda!=mu^3  iff  K_0!=0.                               (0.4)
```

No ergodicity or weak mixing of `lambda` is used in (0.3)--(0.4).  Since
bounded centered simple tensors span a dense subspace of `H tensor H`,
`K_0!=0` gives fixed bounded centered functions `phi,psi` such that

```text
v=phi tensor psi,              Kv!=0.                     (0.5)
```

For the literal graph pullbacks put

```text
L_jv=(U^(a_j)phi)(U^(b_j)psi),
xi_j=L_jv/||v||_2,
eta=Kv/||v||_2,
theta=||eta||_2^2=||Kv||_2^2/||v||_2^2.                   (0.6)
```

R-819's elementary graph ledger gives

```text
xi_j ->eta weakly,            ||xi_j||_2^2 ->1,
0<theta<=1.                                                   (0.7)
```

One recursively chosen subsequence, with all physical times in different
rows mutually escaping, has the tail-uniform scalar Gram law

```text
||xi_i||_2^2 ->1,
<xi_i,xi_k> ->theta             uniformly on late i<k.      (0.8)
```

This yields an exhaustive dichotomy.

1. If `theta=1`, conditional variance gives the exact cluster equality

   ```text
   v(y,z)=Kv(x)                    lambda-a.s.,              (0.9)
   ```

   and weak convergence plus convergence of norms gives

   ```text
   L_jv ->Kv strongly in L2(mu).                            (0.10)
   ```

   The decoder in (0.9)--(0.10) is already the fixed bounded Schmidt-rank-
   one decoder required by R-823.  Under (0.2), R-823's exact rank-one
   theorem gives a contradiction.
2. If `0<theta<1`, the rank-one projections onto the selected `xi_j` give
   the exact scalar `P/Q` tree

   ```text
   W_epsilon ->theta^(p+1)(1-theta)^q,                     (0.11)
   sum_epsilon W_epsilon ->theta,
   sum_epsilon |W_epsilon|^2
      ->theta^2[theta^2+(1-theta)^2]^(m-1)->0.             (0.12)
   ```

   Thus the fixed endpoint mass `theta^2` survives only through aggregate
   cross coherence between different projection histories.  The exact
   remaining task is the direct strict-tail-Gram exclusion

   ### `G_graph-origin-scalar-return-decoherence`

   for fixed nonzero bounded centered `phi,psi` on one mixing zero-entropy
   transformation.  Namely, their fully separated literal packet vectors
   cannot have a weak common component whose squared norm lies strictly
   between zero and one.  The `P/Q` tree is an algebraic contradiction
   certificate for that exclusion, not a separately available physical
   independence theorem.

The second branch has the same two-packet syntax and scalar tree as R-860,
but it does **not** inherit R-860's upstream equality secret, singular-value
operator, or full-process privacy.  The common gate is therefore stated
only from centered zero-entropy literal packet chronology and scalar Gram
data.  A release which uses those extra equality/privacy hypotheses would
not close R-865.

This direct reduction never invokes the R-813 cluster weak-mixing gate and
never enters compiler C1, response-minimal payload C2, saturation C3, or
abstract-attainment exposure C4.  It bypasses all four for order three,
conditional on the scalar gate.  It does not bypass the initial
Pinsker/nonproduct-cluster reduction, does not prove the scalar gate, and
does not supply the arbitrary-arity bridge C5.  In particular, it proves
neither threefold mixing nor universal multiple mixing.

The gain is a sharp normal form, not a smaller already-solved theorem.
After the rank-one edge is removed at zero entropy, proving this centered
zero-entropy scalar gate is essentially the remaining order-three problem
in scalar coherent-return language.

---

## 1. The theorem-level entrance must be Pinsker first

Assume an arbitrary mixing `T` fails threefold mixing.  Then there are
fixed bounded centered functions `f_0,f_1,f_2`, a row satisfying (0.1),
and, after one phase choice and subsequence,

```text
|int f_0 (U^(a_j)f_1)(U^(b_j)f_2)dmu| >=delta>0.           (1.1)
```

Let `Pi(T)` be the completed Pinsker factor and put

```text
g_i=E(f_i|Pi(T)).                                          (1.2)
```

The standard fixed-arity relative-`K` theorem says, for every fixed
bounded triple on every signed pairwise-separated row,

```text
E[product_i U^(n_(i,j))f_i | Pi(T)]
 -product_i U^(n_(i,j))E[f_i|Pi(T)] ->0 in L2.             (1.3)
```

Integrating (1.3) shows that the `g_i` retain (1.1).  Therefore the Pinsker
factor is nontrivial, is mixing because it is a factor of a mixing system,
has entropy zero by definition, and still fails threefold mixing along the
same signed integer row.

Replace the original system by this factor and take a cluster `lambda` of
its graph joinings.  The retained correlation makes `lambda` nonproduct.
Ordinary twofold mixing and (0.1) make all three pair marginals equal to
`mu^2`.  This gives (0.2)--(0.4).

The chronology cannot be reversed.  Selecting `phi,psi` for the ambient
channel and later saying that their decoder lies in the Pinsker factor is
not licensed.  The channel, its simple tensor, and its rank-one equality
case must all be constructed on the already localized factor.

No finite generator, entropy rate, mixing rate, weak mixing of the cluster,
or compiler normal form is used.

---

## 2. A nonzero top channel exposes one bounded simple tensor

Put

```text
B=L_infinity(mu) intersect H.                              (2.1)
```

`B` is dense in `H`, so `B algebraic-tensor B` is dense in
`H tensor H`.  Suppose `K(phi tensor psi)=0` for every `phi,psi in B`.
Finite linearity would make `K` zero on `B algebraic-tensor B`, and
continuity would make `K_0=0` on `H tensor H`.  The contrapositive proves
(0.5).

The chosen tensor has all required types:

```text
v in (L_infinity intersect H) algebraic-tensor
      (L_infinity intersect H),
||v||_2=||phi||_2||psi||_2>0.                             (2.2)
```

Its graph pullback in (0.6) is a literal bounded function, with the one
uniform estimate

```text
||xi_j||_infinity
 <=||phi||_infinity||psi||_infinity
     /(||phi||_2||psi||_2).                               (2.3)
```

Since the `(y,z)` marginal of `lambda` is `mu^2`, conditional expectation
makes `K` a contraction.  Hence `theta<=1`; (0.5) gives `theta>0`.  Pair
productness also puts `Kv` in `H`, because

```text
int Kv dmu=int phi dmu int psi dmu=0.                     (2.4)
```

This fixed rank-one exposure is not C4.  C4 starts with an abstract
attained vector and asks for a graph-admissible finite tensor.  Here the
finite tensor is selected directly from the nonzero channel before any
attainment assertion.

---

## 3. One legal tail-uniform scalar Gram selector

For bounded tests `r`, graph convergence gives

```text
<r,L_jv> -><r,Kv>,                                       (3.1)
```

so `xi_j->eta` weakly.  Twofold mixing gives the same-row norm:

```text
||L_jv||_2^2
 =int (U^(a_j)|phi|^2)(U^(b_j)|psi|^2)dmu
 ->||phi||_2^2||psi||_2^2=||v||_2^2.                    (3.2)
```

For fixed `i`, put

```text
ell_i=lim_(k->infinity)<xi_i,xi_k>=<xi_i,eta>.           (3.3)
```

Sending `i` late in (3.3) gives

```text
ell_i -><eta,eta>=theta.                                 (3.4)
```

Choose `delta_n downarrow 0`.  Recursively select indices `k_n` so that

```text
| ||xi_(k_n)||_2^2-1 |<delta_n,
|ell_(k_n)-theta|<delta_n,
|<xi_(k_t),xi_(k_n)>-ell_(k_t)|<delta_n,    t<n.        (3.5)
```

At the same recursive step require each new physical time
`a_(k_n),b_(k_n)` to lie at distance at least `n` from every old selected
physical time and from each other.  This is possible because all three
quantities in (0.1) escape and only finitely many old times have been
chosen.

For `t<n`, (3.5) gives

```text
|<xi_(k_t),xi_(k_n)>-theta|<delta_t+delta_n.             (3.6)
```

Equations (3.5)--(3.6) are the tail-uniform ideal Gram (0.8) on **one
selected subsequence**.  They do not assert uniformity on the original
unthinned sequence.  A block length and its required error are frozen
first; the block is then placed sufficiently far down this one selector.
Thus arbitrarily slowly growing blocks are legal without a quantitative
mixing rate.

The same-row limit in (3.2) is `1`; the crossed triangular limit in
(3.6) is `theta`.  Equating them is exactly the forbidden same-index versus
crossed-index exchange.

---

## 4. The norm-one edge is already a forbidden rank-one decoder

Suppose `theta=1`.  Conditional variance under `lambda` gives

```text
||v(y,z)-Kv(x)||_(L2(lambda))^2
 =||v||_2^2-||Kv||_2^2=0,                              (4.1)
```

which proves (0.9).  Also (3.1)--(3.2) say

```text
L_jv ->Kv weakly,
||L_jv||_2 ->||v||_2=||Kv||_2.                          (4.2)
```

Uniform convexity of Hilbert space proves the strong convergence (0.10).
The exact equality is in the cluster; the finite graph statement is
asymptotic in `L2`.

Now `v=phi tensor psi` is one fixed bounded centered Schmidt-rank-one
tensor and `f=Kv` is fixed, bounded, centered and nonzero.  Thus (0.9)--
(0.10) are exactly the hypotheses of R-823's rank-one exclusion.  Because
the Pinsker-first step supplied a mixing zero-entropy base, that theorem
gives a contradiction.

Zero entropy is used here and nowhere in Sections 2--3.  Without the
Pinsker-first reduction, R-823 does not exclude this edge; positive-entropy
pairwise-independent phase/XOR joinings show why an entropy-free abstract
argument would be false.  Those ambient joinings are not graph
counterexamples, but they prevent deleting hypothesis (0.2) from the
imported rank-one theorem.

No weak mixing or ergodicity of `lambda` is required in this branch.

---

## 5. The strict case is the scalar coherent-return tree

Assume `0<theta<1` and relabel the selected subsequence as `xi_0,xi_1,...`.
Put

```text
G_j=||xi_j||_2^2,
P_j=|xi_j><xi_j|/G_j,
Q_j=I-P_j.                                                (5.1)
```

These are genuine Hilbert-space rank-one projections.  For endpoints
`0,m` and a word `epsilon in {P,Q}^(m-1)`, let

```text
W_epsilon=<xi_0,X_1...X_(m-1)xi_m>,                       (5.2)
```

where `X_t=P_t` or `Q_t` according to the word.

If projections are retained at `t_1<...<t_l`, exact rank-one
multiplication gives

```text
<xi_0,P_(t_1)...P_(t_l)xi_m>
 =C_(0,t_1)G_(t_1)^(-1)C_(t_1,t_2)...
   G_(t_l)^(-1)C_(t_l,m),                                (5.3)
```

where `C_(i,j)=<xi_i,xi_j>`.  On an ideal late block, (5.3) tends to
`theta^(l+1)`.  Expanding every `Q=I-P` only in the exact finite identity
(5.3) proves that a word with `p` letters `P` and `q` letters `Q` has

```text
W_epsilon ->theta^(p+1)(1-theta)^q.                       (5.4)
```

Before taking any limit, distributivity gives

```text
sum_epsilon W_epsilon=<xi_0,xi_m>.                        (5.5)
```

Summing the ideal limits and their squares proves (0.11)--(0.12).  Since

```text
0<theta^2+(1-theta)^2<1,                                 (5.6)
```

the sum of individual path energies vanishes with the length while the
coherent endpoint energy tends to `theta^2`.

The simultaneous old-range ledger is the same scalar obstruction.  The
ideal Gram of `N` old rows and the new-row cross vector are

```text
G_N=(1-theta)I_N+theta 11^*,       c=theta 1.             (5.7)
```

Thus the old span captures

```text
d_N(theta)=c^*G_N^(-1)c
          =N theta^2/[1+(N-1)theta] ->theta,              (5.8)
```

and leaves residual

```text
1-d_N(theta)
 =(1-theta)(1+N theta)/[1+(N-1)theta] ->1-theta.          (5.9)
```

Because the least eigenvalue in (5.7) is `1-theta>0`, place the growing
block after its entry error is chosen `o(1/N)`; inversion is then legal.

### 5.1 Exact remaining gate

The chronology-only form needed here is:

> Let `T` be an invertible mixing transformation with `h_mu(T)=0`, and let
> `phi,psi in L_infinity(mu) intersect L2_0(mu)` be fixed and nonzero.  For
> a fully separated signed packet selector put
> `xi_j=(U^(a_j)phi)(U^(b_j)psi)/||phi tensor psi||`.  If
> `xi_j ->eta` weakly and `||xi_j||_2^2 ->1`, then graph origin forces
> `||eta||_2^2 notin (0,1)`.

The endpoint `||eta||_2=1` is already excluded by Section 4 and R-823, so
this gate would force `eta=0` and contradict the original nonproduct
cluster.  Centering is essential: without it, independent packet rows in a
Bernoulli shift can have a nonzero constant weak component and a strict
tail Gram parameter.  Zero entropy is the exact theorem-level scope because
the Pinsker-first reduction supplies it before `phi,psi` are chosen.

The obstruction is already visible on three late rows.  With
`C_(i,k)=<xi_i,xi_k>` and `G_j=||xi_j||_2^2`,

```text
R_(i,j,k)=<xi_i,(I-P_j)xi_k>
         =C_(i,k)-C_(i,j)G_j^(-1)C_(j,k)
         ->theta(1-theta)>0.                               (5.10)
```

Thus a graph-origin theorem forcing this fixed three-row Schur return to
zero would prove the gate.  No such theorem is currently available.

The growing tree gives an equivalent diagnostic.  If graph origin
independently supplied cross-history decoherence, it would say

```text
sum_(epsilon!=zeta)
 Re[conjugate(W_epsilon)W_zeta] ->0.                      (5.11)
```

But (5.5)--(5.6) algebraically force the left side to tend to `theta^2`.
Hence (5.11) is a sufficient contradiction certificate, not an independent
consequence of the Hilbert projection calculus.

Neither ordinary twofold mixing nor pairwise separation proves (5.10) or
(5.11).
Each `P_j` is a global Hilbert projection, not a physical event or a
conditional expectation supplied by the graph.  The persistence of the
cross terms is the same four-time/same-sequence discontinuity seen in
R-819.  Calling different histories independent would simply assume the
missing higher-order conclusion.

After cyclic rerooting

```text
(a'_j,b'_j)=(b_j-a_j,-a_j),                              (5.12)
```

the two packet times in R-860's notation become

```text
-b'_j=a_j,              -(b'_j-a'_j)=b_j.                (5.13)
```

Thus the packet chronology and scalar tree are literally the same as the
audited core of R-860.  What is not transported are R-860's equality-secret
and full-process privacy hypotheses.  The gate in this report deliberately
does not use them.

---

## 6. What this bypasses, and what it does not

### 6.1 R-813 is bypassed for order three

R-813 asks first to prove that every qualifying graph cluster is weakly
mixing.  None of Sections 1--5 uses that assertion:

```text
nonproduct cluster
 ->K_0!=0
 ->one bounded simple v with Kv!=0
 ->theta=1 or 0<theta<1.                                 (6.1)
```

This applies to nonergodic, ergodic and weakly mixing clusters alike.
Therefore a proof of the chronology-only scalar gate, combined with the
Pinsker-first R-823 rank-one exclusion, would prove productness directly
without passing through R-813.

### 6.2 Compiler C1--C4 are bypassed for order three

```text
C1 compiler/exhaustiveness:
  avoided; K is defined directly from the bad triple cluster.

C2 one fixed response-minimal payload:
  avoided; v=phi tensor psi is one fixed literal bounded tensor.

C3 average Gamma saturation / strict-channel elimination:
  replaced by the exhaustive scalar split theta=1 versus 0<theta<1.

C4 abstract equality ->finite graph decoder:
  avoided; when theta=1 the already fixed v itself is the rank-one decoder.
                                                               (6.2)
```

This is a conditional bypass, not a proof of any of C1--C4.  The strict
branch has merely been routed to a new theorem-strength scalar gate.

### 6.3 Arbitrary arity is not bypassed

For a least failed order `r>3`, the canonical remote space has `r-1`
roles.  Choosing one simple pure-top tensor gives a product of `r-1`
shifted functions, not the two-packet triple syntax above.  Grouping roles
changes the base to a Cartesian product and loses the literal three-reroot
chronology.  No frozen implication says that threefold mixing implies all
finite orders.

Thus compiler bridge C5, or another arbitrary-arity terminal, remains
open.  Even a proof of the scalar gate in Section 5 would at most close the
order-three step by this route.

### 6.4 Exact global assumptions

The reduction uses:

1. an invertible mixing automorphism of a standard probability space;
2. one fixed pairwise-separated signed triple row and a nonproduct cluster;
3. the fixed-arity relative-Pinsker theorem, applied before selecting `v`;
4. the zero-entropy rank-one theorem of R-823 for `theta=1`; and
5. the still-open centered zero-entropy same-one-`T` strict-tail-Gram
   exclusion for `0<theta<1`.

It does not use cluster weak mixing, finite entropy of the ambient system,
a finite generator, a mixing rate, a response mark, response-minimality,
R-817 attainment, a Moore--Penrose limit, or compiler C1--C4.

---

## 7. Final ledger

```text
failure of threefold mixing
 ->nonproduct mixing zero-entropy Pinsker-factor graph cluster; PROVED

nonproduct triple cluster
 ->K_0!=0 without cluster weak mixing;                       PROVED

K_0!=0
 ->bounded centered rank-one v with Kv!=0;                  PROVED

literal xi_j=L_jv/||v||
 ->one fully separated tail-uniform scalar Gram theta;       PROVED

theta=1
 ->exact cluster equality + strong graph convergence;        PROVED

theta=1 + zero entropy
 ->contradiction by R-823 rank-one exclusion;                 PROVED

0<theta<1
 ->exact scalar P/Q coherent-return tree and residual;        PROVED

centered zero-entropy literal graph origin
 ->exclusion of a strict common component;                    OPEN
                                  G_graph-origin-scalar-return-decoherence

R-813 cluster weak-mixing gate for order three;               BYPASSED
compiler C1--C4 for order three;                              BYPASSED
arbitrary-arity compiler/terminal C5;                         OPEN

threefold mixing from presently proved inputs;                OPEN
universal multiple mixing;                                    OPEN
same-one-T graph counterexample;                               NONE.
```

The strict scalar gate must not be advertised as a proved consequence of
the current hypotheses.  Its centered zero-entropy scope is essential.
Together with the already closed rank-one edge, it is a scalar normal form
of the remaining order-three Rokhlin problem.
