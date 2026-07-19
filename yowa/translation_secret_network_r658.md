# R-658: translation-stationary secret networks and entropy capacity

## 0. Scope and verdict

Let `r>=3` be a least failed mixing order for an invertible
probability-preserving transformation `T`.  After a common translation of
each row, a permutation, and a subsequence, there are signed rows

```text
p(m)=(p_0(m),...,p_(r-1)(m)),
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,               (0.1)
```

whose graph joinings converge to a nonproduct joining with every proper
marginal product.  The point tested here is genuinely stronger than the law
of one isolated edge: for every fixed row `m` and every integer anchor `a`,

```text
Law((P(T^(a+p_i(m))x))_(i<r))
 =Law((P(T^(p_i(m))x))_(i<r)).                       (0.2)
```

Thus one bad shape is present at every anchor of the stationary name of a
single finite partition `P`.  Finitely many rows give a sliding family of
threshold-like access sets sharing the same physical sites.

The all-anchor observation is real, but it does not close the least-order
problem.  The exact conclusions are as follows.

1. A single finite partition detects the defect.  If `X_n=P(T^n x)`,
   `h=H(X_0)`, `S={0=d_0<...<d_(r-1)=D}`, and

   ```text
   delta(S)=TC(X_S),
   e(S)=TC(X_(S\{D})),                               (0.3)
   ```

   then every anchor has the exact endpoint identity

   ```text
   I(X_(a+D);X_(a+S\{D}))=delta(S)-e(S).             (0.4)
   ```

   Along the bad row, `delta(S_m)` stays bounded below while every proper
   total correlation, including `e(S_m)`, tends to zero.  Strictly smaller
   coalitions learn asymptotically nothing.  This is an approximate sliding
   `(r-1)`-out-of-`r` secret-sharing network.

2. Stationarity converts (0.4) into the exact entropy-rate capacity bound

   ```text
   h_mu(T,P)<=h-delta(S)+e(S).                        (0.5)
   ```

   The chain-rule estimate does not add the losses of several shapes.  For
   endpoint-aligned coalitions `C_1,...,C_K` and secret `Z=X_0`,

   ```text
   sum_j I(Z;C_j|C_1,...,C_(j-1))
     =I(Z;C_1,...,C_K)<=h.                           (0.6)
   ```

   Hence one conditional innovation is at most `h/K`.  The resulting
   redundancy forces dependence only between one complete coalition and a
   union of earlier complete coalitions, an object with up to `K(r-1)`
   readers.  It does not force dependence on fewer than `r` readers.

3. Weighted Shearer gives, on `V_N={0,...,N-1}` with
   `N>=max_j D_j` and for weights `w_j>=0`,

   ```text
   sum_j w_j(N-D_j)delta(S_j)
       <=r(sum_j w_j)(Nh-H(X_(V_N))).                (0.7)
   ```

   Consequently

   ```text
   h-h_mu(T,P)
     >=[sum_j w_j delta(S_j)]/[r sum_j w_j].         (0.8)
   ```

   In this fractional-cover estimate, adding shape types multiplies the
   number of edges and the cover multiplicity by the same factor.  The
   resulting lower bound is only a weighted average.  This does **not** say
   that the actual global total correlation is nonadditive.  The boundary
   loss in (0.7) is exactly `sum_j w_j D_j delta(S_j)`.

4. Every finite all-anchor catalogue has an exact benign completion.  If
   all selected shapes have diameter at most `D`, the canonical `D`-step
   Markovization of the original finite name matches its complete interval
   law on `[0,D]`.  By stationarity it therefore matches every selected
   shape at **every** integer anchor, with literal shared sites and the same
   finite partition; every overlap diagram contained in one length-`D+1`
   interval is matched exactly.  Because the original name is mixing, the block chain
   is primitive and its two-sided shift mixes of every finite order.  It has
   at most `|P|^D` states and entropy rate

   ```text
   H(X_D|X_0,...,X_(D-1)).                            (0.9)
   ```

   In a zero-entropy source these rates decrease to zero while the memory,
   state count, transition floor, and mixing threshold may escape.

5. Hard capacity is rigid, but only at the exact endpoint.  If all proper
   edge marginals are product and `delta(S)=h`, every coordinate is a
   deterministic quasigroup function of the other `r-1`.  Repeating one
   such finite-alphabet equation at every anchor makes the whole name a
   finite recurrence with at most `|P|^D` paths.  Its shift is a finite
   permutation and cannot be a nontrivial mixing factor.  If
   `delta(S)<h`, this conclusion disappears.  Binary soft parity has full
   support, no deterministic root secret, and a primitive Markov realization
   saturating (0.5) for every `0<|rho|<1`.

6. The universal entropy and information-complexity inequalities used here
   do not supply an inverse theorem.  An explicit **unrestricted finite entropic
   access structure** has arbitrarily many soft-parity authorized
   coalitions, every set of fewer than `r` named variables is independent,
   and every coalition carries the same noisy syndrome.  It is not a scalar
   one-orbit construction.  All later innovations in (0.6) are exactly
   zero.  Separately, one de-Bruijn Markov chain completes one scalar edge,
   and a finite-range Gibbs inverse-function construction completes the
   local pure-top marginal laws of any sufficiently small finite catalogue.
   Neither scalar completion realizes the repeated-syndrome joint law.

7. Hard algebraic stresses show why zero entropy alone has the wrong sign.
   A primitive LFSR gives, at every anchor, the superlacunary relations

   ```text
   X_a X_(a+3*2^k) X_(a+31*2^k)=1                  (k>=0), (0.10)
   ```

   while every selected pair is independent.  More generally, sparse
   irreducible polynomials over a finite field give the analogous hard
   threshold family for arbitrary `r`.  These systems have zero entropy and
   a compact algebraic recurrence, but are periodic rather than mixing.

The exact surviving datum is therefore not a finite sliding network.  It is
the **uniform infinite-catalogue coherence in one fixed mixing zero-entropy
source**, with one fixed finite reader and ordinary escaping shapes.  A
successful theorem would have to turn vanishing conditional innovation in
(0.6) into either a bounded proper-row witness or a coherent exact
quasigroup/compact-abelian factor.  The finite Markov and Gibbs completions,
the unrestricted entropic soft-parity network, and the periodic LFSR model
rule out only the corresponding finite-window, law-theoretic, or entropy-only
inferences.  Such an infinite inverse theorem would rule out every least failed
order and is therefore exactly conjecture-strength.  No such theorem is
proved here.

All logarithms are natural.  Total variation is one half of the `l1`
distance, and

```text
TC(Y_1,...,Y_k)=sum_i H(Y_i)-H(Y_1,...,Y_k).          (0.11)
```

The companion `verify_r658_translation_secret_network.py` checks the finite
identities and countermodels exactly where rational arithmetic is possible.

---

## 1. From a least failed signed row to one finite stationary name

### 1.1 Signed normalization and the cluster joining

Choose the least failed order `r`.  There are bounded tests and integer rows
`n_i(m)` for which

```text
Delta_m=min_(i!=j)|n_i(m)-n_j(m)| -> infinity        (1.1)
```

and the `r`-fold product correlation does not converge to the product of the
means.  Subtracting `min_i n_i(m)` from every entry is a common orbit
translation and changes no correlation.  Sorting the resulting times uses
one of finitely many permutations; pass to a subsequence on which it is
fixed.  Thus

```text
0=p_0(m)<p_1(m)<...<p_(r-1)(m)=D_m,                 (1.2)
min_i(p_(i+1)(m)-p_i(m))->infinity.
```

The original role labels may be permuted by this operation.  Below all
role partitions are joined into one common partition, so this causes no
loss.  Negative and interlaced original rows are fully covered by (1.2);
no positive-time hypothesis has been inserted.

Pass to a weak cluster point

```text
lambda_m=(x |->(T^(p_i(m))x)_(i<r))_*mu ->lambda.    (1.3)
```

Minimality of `r` gives

```text
(pi_J)_*lambda=mu^J       for every proper J subset [r],
lambda!=mu^r.                                                (1.4)
```

Every use of (1.4) concerns a fixed proper set of roles before the limit;
it is exactly mixing of an already known lower order.

### 1.2 Exact relative-Pinsker localization before coding

Let `Pi=Pi(T)` be the completed Pinsker algebra and use
`Uf=f o T`.  The standard relative-Pinsker/relative-K theorem is used in
the following exact fixed-arity form.  For every fixed `k>=2`, fixed bounded
`f_1,...,f_k`, and every signed integer array whose pairwise differences
escape,

```text
|| E(product_(i=1)^k U^(n_i(m))f_i | Pi)
    -product_(i=1)^k U^(n_i(m))E(f_i|Pi) ||_2 ->0.   (1.4a)
```

This is an identity for the completed Pinsker factor of an invertible
standard probability system.  It assumes neither finite ambient entropy nor
a finite generator.

Apply (1.4a) at the fixed arity `k=r` to the original bad readers and put

```text
g_i=E(f_i|Pi).                                       (1.4b)
```

After integration, the original correlation and the correlation of the
fixed `g_i` differ by `o(1)`.  Hence the same signed rows retain the full
defect on the Pinsker factor.  That factor has zero entropy, is mixing
through every order below `r` because it is a factor of `T`, and fails at
order `r` by (1.4a).  Thus its least failed order is again `r`.

Let `pi_Pi:X->Y` be the factor map and push the graph joinings and their
cluster to `Y^r`.  The pushed cluster is nonproduct and all its proper
marginals are product.  From this point onward, `T,mu,lambda` denote this
localized zero-entropy factor and its cluster.  In particular, the finite
partition below is selected **afresh on `Y` after localization**.  No
partition chosen in the ambient system is silently transported through
conditional expectation.

### 1.3 A common finite partition and a quantitative defect

Because `lambda!=mu^r`, some measurable rectangle has discrepancy.  Choose
sets `A_0,...,A_(r-1)` and `c>0` such that

```text
|lambda(A_0 times...times A_(r-1))
       -product_i mu(A_i)|=c.                         (1.5)
```

Let `P` be the common refinement of the `r` binary partitions generated by
the `A_i`, discard null atoms, and write

```text
A=atoms(P),       q=|A|<=2^r,
X_n(x)=P(T^n x),  pi=Law_mu(X_0),  h=H(pi).           (1.6)
```

Let `Q_m` be the law of `(X_(p_i(m)))_(i<r)` and `Q_infty` its law under
`lambda`.  All one-coordinate marginals are `pi`, and

```text
delta_m=TC(Q_m)=D(Q_m||pi^r),
delta_infty=TC(Q_infty)=D(Q_infty||pi^r).             (1.7)
```

The rectangle in (1.5) is measurable for `P^r`; hence, by Pinsker's
inequality in nats,

```text
TV(Q_infty,pi^r)>=c,
delta_infty>=2c^2>0.                                  (1.8)
```

This post-localization reduction uses one finite partition only.  It assumes
neither a finite generator nor a finite alphabet for the original system.

For explicit approximation errors, put

```text
h_2(t)=-t log t-(1-t)log(1-t),
omega_N(t)=h_2(t)+t log(N-1)                          (1.9)
```

for `0<=t<=1-1/N`.  If two laws on `N` points are at total variation at
most `t`, Fannes--Audenaert gives entropy difference at most `omega_N(t)`.
For larger `t` use the harmless bound `log N`.

If

```text
t_m=TV(Q_m,Q_infty),
t_(m,J)=TV((Q_m)_J,pi^J),                             (1.10)
```

then `t_m->0`, `t_(m,J)->0` for each proper `J`, and

```text
|delta_m-delta_infty|<=omega_(q^r)(t_m),
TC((Q_m)_J)<=omega_(q^|J|)(t_(m,J)).                 (1.11)
```

The second inequality uses the exact one-site marginals:
`H(pi^J)=|J|h`, so its entropy difference from `(Q_m)_J` is precisely the
proper total correlation.

Consequently, for every `eta>0`, all sufficiently large `m` satisfy

```text
delta_m>=delta_infty/2>=c^2,
max_(proper J) TC((Q_m)_J)<=eta.                     (1.12)
```

There are only finitely many proper `J`, so the maximum is legitimate.

### 1.4 Every integer anchor, exactly

For every `a in Z`, invariance of `mu` gives

```text
Law_mu((X_(a+p_i(m)))_(i<r))=Q_m.                    (1.13)
```

This is an exact identity at the physical finite row, not a cluster-limit
claim.  If the endpoint is to be the secret, translate the shape once more:

```text
S_m^-={p_i(m)-D_m:i<r} subset [-D_m,0],
0 in S_m^-.                                           (1.14)
```

At every anchor `a`, the secret is `Z_a=X_a` and the complete remote
coalition is

```text
C_(m,a)=(X_(a+s))_(s in S_m^-\{0}).                  (1.15)
```

Equations (1.12)--(1.15) are the precise all-anchor network supplied by a
least failed row.

### 1.5 Zero entropy is handled partition by partition

Localization has already been performed by the fixed-arity identity
(1.4a), and `P` has then been reselected on that factor.  Nothing below needs
a finite generator there.  For this single detecting partition, zero
Kolmogorov--Sinai entropy says exactly

```text
h_mu(T,P)=lim_(N->infinity) H(X_0,...,X_(N-1))/N=0.  (1.16)
```

All subsequent entropy calculations concern this finite name.  Thus an
infinite global alphabet, infinite generating entropy, or absence of a
finite generator never enters the argument.

---

## 2. Exact sliding threshold identities

Fix one finite shape

```text
S={0=d_0<...<d_(r-1)=D}.                             (2.1)
```

Write

```text
Z=X_D,
C=(X_(d_0),...,X_(d_(r-2))),
delta=TC(X_S),
e=TC(C).                                              (2.2)
```

Every variable has entropy `h` by stationarity.

### Proposition 2.1 (endpoint total-correlation identity)

Exactly,

```text
I(Z;C)=delta-e,
H(Z|C)=h-delta+e.                                    (2.3)
```

#### Proof

Expand

```text
I(Z;C)=H(Z)+H(C)-H(Z,C)
      =h+[(r-1)h-e]-[rh-delta]
      =delta-e.                                      (2.4)
```

The conditional-entropy identity follows by subtracting from `H(Z)=h`.
QED.

For a physical bad shape in (1.12), `delta>=c^2` and `0<=e<=eta`.

The exact general bounds are

```text
0<=delta-e=I(Z;C)<=h,
delta<=h+e,
TC(X_S)=delta<=(r-1)h.                               (2.4a)
```

The last inequality follows from `H(X_S)>=H(Z)=h`.  Along a least-order row
with `e_m->0`, (2.4a) gives

```text
limsup_m delta_m<=h.                                 (2.4b)
```

It is generally false that an arbitrary `r`-variable total correlation is
bounded by one marginal entropy; only the endpoint information `delta-e`
has that bound.

### Proposition 2.2 (approximate threshold access structure)

Assume every proper subtuple of `X_S` has total correlation at most `eta`.
Then

```text
I(Z;C)>=delta-eta,                                   (2.5)
I(Z;X_B)<=eta          for every B proper subset S\{D}. (2.6)
```

Moreover, every share `Y=X_b` in `C` is indispensable in the quantified
sense

```text
I(Z;Y|C\{Y})>=delta-2eta.                            (2.7)
```

#### Proof

Equation (2.5) is (2.3).  For a strict coalition `B`,

```text
TC(Z,X_B)=I(Z;X_B)+TC(X_B),                          (2.8)
```

so (2.6) follows from nonnegativity.  Finally,

```text
I(Z;Y|C\{Y})=I(Z;C)-I(Z;C\{Y})
            >=(delta-eta)-eta.                       (2.9)
```

QED.

The same statements hold after any common anchor translation.  Thus the
physical row gives an `(eta,delta-eta)` sliding threshold scheme at every
integer anchor.  This terminology records mutual information only; it does
not assert independent dealer randomness or a coding protocol external to
the orbit process.

### Proposition 2.3 (entropy-rate capacity)

For every stationary finite-alphabet process and every shape (2.1),

```text
h_mu(T,P)<=h-delta+e,
delta-e<=h-h_mu(T,P).                                (2.10)
```

#### Proof

After shifting the endpoint to zero, `C` is a finite subcollection of the
strict past.  Conditional entropy decreases when the whole past is added:

```text
h_mu(T,P)=H(X_0|X_(-1),X_(-2),...)
          <=H(X_0|C)=h-delta+e.                      (2.11)
```

QED.

This is stronger than the raw Shearer bound below when `e` is small.  It is
also the end of what one shape can give.  In the zero-entropy reduction,
(2.10) becomes only `delta-e<=h`, equivalently `delta<=h+e`; along the bad
row it gives `limsup delta_m<=h`.  This is the ordinary one-symbol endpoint
capacity bound.
Zero entropy already means that the entire past can predict the symbol, so
a remote threshold decoder consumes no new entropy rate.

---

## 3. Many endpoint-aligned shapes: innovation and redundancy

Choose `K` finite bad shapes and align all their maximal sites at zero.
Let

```text
Z=X_0,
C_j=(X_s)_(s in S_j^-\{0}),
a_j=I(Z;C_j)=delta_j-e_j.                            (3.1)
```

No disjointness is assumed.  Superlacunary selection can make all named
offsets distinct, but that does not change the following identities.

### Proposition 3.1 (one-secret innovation budget)

For every ordering of the coalitions, put

```text
zeta_j=I(Z;C_j|C_1,...,C_(j-1)).                     (3.2)
```

Then

```text
sum_(j=1)^K zeta_j=I(Z;C_1,...,C_K)<=h.              (3.3)
```

Consequently some `j` satisfies

```text
zeta_j<=h/K,                                         (3.4)
I(C_j;C_1,...,C_(j-1))>=a_j-h/K.                    (3.5)
```

If every `delta_j>=delta_0` and `e_j<=eta`, the right side of (3.5) is at
least `delta_0-eta-h/K`.

#### Proof

Equation (3.3) is the chain rule and the entropy bound on mutual
information.  For an index satisfying (3.4), the interaction-information
identity is

```text
I(Z;C_j)-I(Z;C_j|C_<j)
 =I(C_j;C_<j)-I(C_j;C_<j|Z).                         (3.6)
```

Discard the last nonnegative term to obtain (3.5).  QED.

This is a genuine amplification statement: sufficiently many informative
coalitions force a large redundancy dependence.  Its arity is wrong for
order descent.  `C_j` already contains `r-1` variables and `C_<j` can
contain `(j-1)(r-1)` more.  Minimality of `r` says nothing about this union.

Equation (3.3) caps only the information which the union carries about the
one endpoint symbol `Z`.  It is not a statement that the edge total
correlations or the global network total correlation fail to add.  The
unrestricted repeated-syndrome law below has zero later endpoint innovations
while its global total correlation grows linearly with `K`.

Nor can (3.5) be localized to a strict subset of `C_j`.  Parity makes every
strict subset independent of the earlier union while the complete parity of
`C_j` is fully dependent.  Replacing conditional mutual informations in
(3.3) by pairwise mutual informations is therefore invalid.

### 3.2 Exact strength of a hypothetical innovation theorem

If one could prove, from scalar one-orbit overlap alone, a number
`gamma=gamma(r,q,delta_0)>0` such that

```text
I(Z;C_j|C_<j)>=gamma                                 (3.7)
```

for arbitrarily many selected shapes in one fixed source, then (3.3) would
give `K<=h/gamma`, a contradiction.  This would close the least-order
problem after finite-partition extraction.

For **unrestricted finite entropic networks**, the best universal value in
(3.7) is exactly zero.  Section 5 constructs, for every strict soft-parity
level and every `K`, such a network with `zeta_1>0` and `zeta_j=0` for all
`j>=2`.  This does not prove a zero lower bound for scalar mixing one-orbit
networks.  Sections 6 and 7 give, respectively, a scalar completion of one
soft edge and an all-orders-mixing completion of an actually observed finite
window; neither realizes the common-syndrome joint network of Section 5.
Thus a positive `gamma` in scalar one-orbit geometry would have to use
uniform infinite-scale coherence peculiar to the one fixed source, not the
finite entropy ledger alone.

---

## 4. Fractional covers: exact normalization of the available estimate

The endpoint argument uses the order on `Z`.  The all-anchor hypergraph has
an independent exact ledger which makes the same obstruction visible
without choosing an endpoint.

### Proposition 4.1 (weighted total-correlation Shearer inequality)

Let `(Y_v)_(v in V)` be finite random variables, let `E` be a finite
hypergraph, and give edge `e` weight `w_e>=0`.  If

```text
d>=max_(v in V) sum_(e contains v)w_e,               (4.1)
```

then

```text
sum_(e in E) w_e TC(Y_e)<=d TC(Y_V).                 (4.2)
```

#### Proof

For rational weights, clear denominators and regard weights as edge
multiplicities.  Add singleton copies at each vertex until every vertex has
weighted degree `d`.  Shearer's inequality says

```text
d H(Y_V)
 <=sum_e w_e H(Y_e)
   +sum_v(d-sum_(e contains v)w_e)H(Y_v).            (4.3)
```

Rearrangement gives (4.2).  Real weights follow by continuity.  QED.

### Corollary 4.2 (fully quantified Følner bound)

Fix normalized shapes

```text
S_j subset {0,...,D_j},
|S_j|=r,   0,D_j in S_j,       j=1,...,K,            (4.4)
```

and weights `w_j>=0`, not all zero.  Require

```text
N>=max_j D_j.                                        (4.4a)
```

On `V_N={0,...,N-1}`, use every edge `a+S_j` with
`0<=a<=N-1-D_j`.  Each vertex has weighted degree at most

```text
d=rW,       W=sum_j w_j.                             (4.5)
```

Stationarity and (4.2) give the exact finite-volume inequality

```text
sum_j w_j(N-D_j)delta_j
 <=rW[Nh-H(X_0,...,X_(N-1))].                        (4.6)
```

Equivalently,

```text
h-H(X_0,...,X_(N-1))/N
 >=[sum_j w_j(1-D_j/N)delta_j]/(rW).                 (4.7)
```

Taking `N->infinity` after the finite catalogue is fixed yields

```text
h-h_mu(T,P)>=[sum_j w_j delta_j]/(rW).               (4.8)
```

The omitted-boundary charge in the numerator of (4.6) is exactly

```text
sum_j w_j D_j delta_j.                               (4.9)
```

There is no uniform passage in which `K`, `D_j`, and `N` all move.  For a
fixed catalogue, (4.8) is valid; for a growing superlacunary catalogue the
Følner length needed to suppress (4.9) may grow arbitrarily fast.

With unit weights,

```text
h-h_mu(T,P)>=(delta_1+...+delta_K)/(Kr).             (4.10)
```

Thus the bound furnished by this argument is `delta/r`, not
`K delta/r`, for `K` equal defects.  Optimizing this particular lower bound
over nonnegative weights gives `max_j delta_j/r`.  The same factor `K` which
counts edges also counts how often each physical share is charged.  None of
these statements asserts that the actual global total correlation, or some
other inequality not derived from this cover, fails to add across shapes.

Conditioning alone has no automatic favorable sign in this ledger.  For an
edge `e` and a previous network sigma-field `G`,

```text
TC(Y_e)-TC(Y_e|G)
 =sum_(v in e) I(G;Y_v)-I(G;Y_e),                   (4.11)
```

which has no fixed sign.  In a repeated parity syndrome, conditioning on
the first complete coalition deletes the secret information in every later
edge exactly.

---

## 5. Hard and soft parity: exact information countermodels

### 5.1 One soft-parity edge

For fair signs and `|rho|<=1`, define

```text
nu_(r,rho)(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i).                       (5.1)
```

Every proper marginal is uniform product.  Its total correlation is

```text
d(rho)=((1+rho)/2)log(1+rho)
      +((1-rho)/2)log(1-rho).                        (5.2)
```

For any coordinate as secret and the other `r-1` signs as coalition,

```text
I(secret;coalition)=d(rho),
H(secret|coalition)=log 2-d(rho)
                   =h_2((1+|rho|)/2),               (5.3)
```

and the optimal reconstruction error is

```text
p_error=(1-|rho|)/2.                                 (5.4)
```

At `|rho|=1` this is hard parity.  For `0<|rho|<1` the law has full support;
the support graph between secret and coalition is connected, so there is no
nonconstant deterministic common factor between them.  In particular, no
positive soft threshold, however close to one, forces an exact quasigroup
factor.

The small-signal expansion

```text
d(rho)=rho^2/2+O(rho^4)                              (5.5)
```

makes Pinsker asymptotically tight, since
`TV(nu_(r,rho),uniform)=|rho|/2`.

### 5.2 An unrestricted entropic network repeating one noisy syndrome

Put `s=r-1`.  Let `S` be a fair sign, let `N` be independent with
`E N=rho`, and set `Z=SN`.  For each `j=1,...,K`, take independent fair pads
`R_(j,1),...,R_(j,s-1)` and define the `s` shares

```text
Y_(j,l)=R_(j,l)                         (l<s),
Y_(j,s)=Z product_(l<s)R_(j,l).                       (5.6)
```

Let `C_j=(Y_(j,1),...,Y_(j,s))`.  Then

```text
product_(l<=s)Y_(j,l)=Z                 for every j, (5.7)
Law(S,C_j)=nu_(r,rho),
I(S;C_j)=I(S;Z)=d(rho).                              (5.8)
```

Every set of fewer than `r` named variables among `S` and all shares is
jointly independent fair.  Indeed, a group not fully present has an unused
one-time pad, while a complete group uses `r-1` variables and leaves no room
for `S` in a set of size `<r`.

Nevertheless all complete coalitions reveal the same `Z`.  Given an
ordering,

```text
I(S;C_1)=d(rho),
I(S;C_j|C_1,...,C_(j-1))=0             (j>=2),       (5.9)
I(C_j;C_l)=log 2                       (j!=l).        (5.10)
```

For strict soft parity, `S` is not a deterministic function of the common
syndrome `Z`.  The exact global entropy is

```text
H(S,C_1,...,C_K)
 =log 2+h_2((1+rho)/2)+K(s-1)log 2.                  (5.11)
```

Since all `1+Ks` named variables are fair, its global total correlation is

```text
TC(S,C_1,...,C_K)=K log 2-h_2((1+rho)/2).            (5.12)
```

This grows linearly even though every innovation after the first in (5.9)
is zero.  Thus the chain-rule budget concerns repeated information about
`S`; it proves no global nonadditivity.

This is an honest finite entropic polymatroid and therefore satisfies every
universal information inequality.  It proves that such inequalities, applied
only to this access-structure entropy vector, cannot force dependence on
fewer than `r` named variables or turn redundant soft information into a
deterministic root secret.

Independent copies of this gadget at integer anchors form a Bernoulli typed
network.  That typed model does not identify shares with one scalar orbit at
prescribed offsets and is not claimed as a dynamical counterexample.  Its
role is limited to the unrestricted entropy-vector inference.  Section 6
provides a literal scalar completion of **one** soft edge, and Section 7
provides an exact completion of an actually observed bounded window plus a
Gibbs completion of finite local pure-top marginal data.  Neither section
realizes the common-syndrome joint law (5.6)--(5.10) in scalar one-orbit
geometry.

### 5.3 A general finite-alphabet stability bound

For a finite-alphabet edge, Proposition 2.1 gives

```text
epsilon_cond=H(Z|C)=h-delta+e.                       (5.13)
```

Let `p_MAP` be the error probability of the maximum-posterior decoder.
For every conditional law `p(.|c)`,

```text
H(p(.|c))>=-log max_z p(z|c).                        (5.14)
```

Convexity of the exponential and averaging therefore give

```text
p_MAP<=1-exp(-epsilon_cond)<=epsilon_cond.           (5.15)
```

This is the available quantitative near-hard statement.  A fixed positive
`epsilon_cond` produces a positive error density at the anchors, not an
exact recurrence.  No compact or quasigroup factor follows.  Only
`epsilon_cond=0` reaches the rigid endpoint in Section 8.

---

## 6. A literal primitive all-anchor completion of one soft edge

Fix a binary shape

```text
0=d_0<d_1<...<d_(r-2)<D                              (6.1)
```

and `-1<rho<1`.  On a length-`D` past state
`x=(x_0,...,x_(D-1)) in {+1,-1}^D`, append `z` with probability

```text
P(z|x)=1/2[1+rho z product_(i=0)^(r-2)x_(d_i)].      (6.2)
```

The state shifts left and appends `z`.

### Proposition 6.1 (exact one-edge primitive realization)

The uniform law on the `2^D` states is stationary.  Every transition is at
least

```text
alpha=(1-|rho|)/2>0,                                 (6.3)
```

and every state reaches every target state in exactly `D` append steps, so

```text
(P^D)(u,v)>=alpha^D.                                 (6.4)
```

The chain is primitive.  Its scalar output process is mixing of all orders,
and at every integer anchor

```text
Law(X_a,X_(a+d_1),...,X_(a+d_(r-2)),X_(a+D))
 =nu_(r,rho).                                         (6.5)
```

Its entropy rate is

```text
h_chain=h_2((1+rho)/2)=log 2-d(rho).                 (6.6)
```

Thus the endpoint capacity inequality (2.10) is an equality.

#### Proof

For a fixed successor state, sum the incoming probabilities over the two
possible dropped values `x_0`.  The interaction term cancels because
`d_0=0`, so the column sum is one.  This proves uniform stationarity.
Strict positivity and the unique path obtained by appending a target word
give (6.4).  Under the uniform past, the selected old symbols are independent
fair signs and (6.2) is exactly (5.1).  Finally the conditional entropy in
(6.2) is independent of the past parity and equals (6.6).  QED.

At `|rho|=1`, the update is deterministic.  Because the oldest bit occurs
in the parity, the update is invertible: the dropped bit is recovered from
the successor state.  The state map is a finite permutation, the entropy
rate is zero, and primitivity is lost.  The hard/soft boundary is exact;
there is no positive-error stability jump to a rigid factor.

The state graph in Proposition 6.1 is the weighted binary de Bruijn graph.
A deterministic de Bruijn cycle can make every word of a prescribed length
occur once under a random phase, while remaining periodic.  Such words are
another finite-window stress: their recurrence period, like the memory `D`
above, escapes with the catalogue.

---

## 7. Every finite physical catalogue has a primitive completion

The previous chain handles one pure soft shape explicitly.  There are two
stronger finite-catalogue facts.

### 7.1 Canonical exact Markovization

Let `(X_n)` be the finite name of a mixing transformation on alphabet `A`.
For `D>=1`, let

```text
S_D={u in A^D:Pr(X_[0,D-1]=u)>0}.                    (7.1)
```

For overlapping words

```text
u=a_0...a_(D-1),
v=a_1...a_(D-1)b,                                    (7.2)
```

set

```text
P_D(u,v)=Pr(X_[0,D]=a_0...a_(D-1)b)
          /Pr(X_[0,D-1]=u),                          (7.3)
pi_D(u)=Pr(X_[0,D-1]=u),                             (7.4)
```

and put `P_D(u,v)=0` for nonoverlapping states.

### Theorem 7.1 (exact all-anchor finite-catalogue completion)

The support `S_D` consists only of positive-probability words; no full-word
support is assumed.  On this support the finite chain
`(S_D,pi_D,P_D)` is irreducible and aperiodic.  Its **two-sided path-space
shift** is invertible and mixing of every finite order.  This does not say
that the one-step state update is an invertible map.  With the scalar reader
`z(u)=u_0`, its output law `hat mu_D` satisfies

```text
(hat mu_D)_[0,J]=mu_[0,J]             for every J<=D. (7.5)
```

It has at most `q^D` states and entropy rate

```text
h(hat mu_D)=H_mu(X_D|X_0,...,X_(D-1)).               (7.6)
```

Consequently, for every finite family of scalar shapes of diameter at most
`D`, `hat mu_D` matches their entire laws at every integer anchor.  It also
matches every joint overlap diagram contained in one translated interval of
length `D+1`.

#### Proof

For an allowed overlap, stationarity gives

```text
pi_D(u)P_D(u,v)=Pr(X_[0,D]=a_0...a_(D-1)b),          (7.7)
```

Summing (7.7) over predecessors proves `pi_DP_D=pi_D`.  It also proves the
length-`D+1` output law, and marginalization plus stationarity gives (7.5).

Every state in `S_D` has strictly positive `pi_D` mass.  In a finite
stationary chain a transient state has zero mass under every stationary
law, so every state in `S_D` is recurrent.  Hence the support is a disjoint
union of closed communicating classes, with no transient residue.  If there
were two such classes, the class of the current `D`-block along the original
name would be a nonconstant shift-invariant random variable: every
positive-probability length-`D+1` transition stays in its class by (7.3).
Ergodicity of the mixing source excludes this.  Thus the support chain is
irreducible.

If its period were `l>1`, write its cyclic classes as
`C_0,...,C_(l-1)` with allowed transitions from `C_j` to `C_(j+1 mod l)`.
For `omega=exp(2 pi i/l)`, the fixed block function

```text
Phi(x)=omega^j  when X_[0,D-1](x) belongs to C_j     (7.7a)
```

would satisfy `Phi o T=omega Phi` almost surely.  Mixing has no nonconstant
unit-modulus eigenfunction, so `l=1`.  The support transition matrix is
therefore primitive.  Its two-sided Markov path shift mixes of every finite
order, first on state cylinders and then by approximation; the scalar
output, being a factor, does too.

Finally, overlap forces the state at time `t` to equal the output block
`(Z_t,...,Z_(t+D-1))`.  The two-sided state path and scalar output path
therefore determine one another.  Their entropy rates agree, and the state
chain rule gives

```text
h(hat mu_D)=H(state_1|state_0)
           =H_mu(X_D|X_0,...,X_(D-1)),               (7.7b)
```

which is (7.6).  QED.

If the source has zero entropy, the quantities in (7.6) decrease to zero:

```text
H(X_D|X_0,...,X_(D-1)) downarrow h_mu(T,P)=0.        (7.8)
```

There is no uniform positive lower bound on nonzero transition probabilities,
stationary atoms, or spectral gaps as `D->infinity`.  There is no uniform upper bound on the primitivity exponent or mixing time.  This is the exact
escape which lets every finite bad catalogue have a benign completion while
one fixed infinite catalogue remains unresolved.

In particular, bounded-window laws alone cannot imply a conclusion
**incompatible with an all-orders-mixing completion**, such as a
span-uniform proper-order escaping witness or a coherent algebraic factor
retaining an unbounded bad catalogue: Theorem 7.1 transfers the bounded data
to an all-orders-mixing Markov shift.  The theorem does not say that fixed
nearby subwindows in that completion are independent, and it does not refute
arbitrary local structural conclusions compatible with all-orders mixing.

### 7.2 A positive Gibbs compiler for prescribed pure-top moments

There is also a completion which does not start from a hypothetical bad
source.  Let `C={A_1,...,A_M}` be a finite list of nonempty finite subsets of
`Z`, one representative from each translation class.  On binary signs use
the finite-range interaction

```text
Phi_theta(x)=sum_(j=1)^M theta_j sum_(n in Z)
                 product_(a in A_j)x_(n+a).          (7.9)
```

This is notation for a one-dimensional DLR/transfer-matrix interaction, not
an infinite Radon--Nikodym density.  Let `m_i(theta)` be the expectation of
the `A_i` character in its stationary Gibbs state.  Near `theta=0`, the
moment map is analytic and

```text
partial m_i/partial theta_j |_(theta=0)
 =sum_(n in Z) E_0[chi_(A_i)chi_(A_j+n)]
 =1_(i=j).                                            (7.10)
```

The last equality is binary character orthogonality and the choice of one
translation representative.  The inverse function theorem gives a number
`epsilon_C>0` such that every target vector with norm below `epsilon_C` is
realized exactly.  The Gibbs state is strictly positive, is a finite-memory
Markov chain on the full de Bruijn graph, and hence is primitive and mixing
of all orders.

To compile a finite list of non-translation-equivalent `r`-shapes, include
in `C` every normalized nonempty subset of every shape.  Prescribe zero for
all proper-subset characters and prescribe a sufficiently small nonzero
`rho_j` for each full shape.  Then at every anchor the selected shape has
exactly the pure soft-parity law (5.1), simultaneously for the whole finite
catalogue.  This statement matches those finitely many local marginal laws;
it does not prescribe their full joint law across different anchors or
realize the repeated common syndrome of Section 5.2.

The radius `epsilon_C` depends on the number and diameter of the shapes and
need not have any uniform positive lower bound.  More importantly, even a
hypothetical catalogue-independent lower bound for `epsilon_C` would not by
itself solve the problem: the Gibbs measures produced for different finite
catalogues may be incompatible.  One would still need projective coherence
in one stationary law and uniform control preserving mixing (or its ordinary
tail limits) as the interaction range grows.  The actual missing package is
therefore uniform radius **plus** coherent single-source realization and
uniform dynamical control; none is supplied by (7.10).

---

## 8. The hard endpoint and quasigroup rigidity

### Proposition 8.1 (perfect finite edge implies a Latin recurrence)

Let the alphabet `A` be finite with full-support marginal `pi`.  Suppose a
stationary process has, at the shape (2.1), every proper marginal product
and

```text
delta(S)=h=H(pi).                                    (8.1)
```

Then every coordinate of the edge is a deterministic function of the other
`r-1`.  On the support this is a `pi`-preserving `(r-1)`-ary quasigroup
relation: after fixing any `r-2` entries, the remaining input and output are
related by a `pi`-preserving bijection.

If the same edge law occurs at every anchor, the two-sided scalar name is
determined by any consecutive block of length `D`.  Hence its support has at
most `|A|^D` paths and the shift acts as a finite permutation.  A mixing
invariant measure on that finite permutation is supported on one fixed
path.  Thus a nondegenerate perfect edge cannot occur at one finite physical
shape in a mixing finite name.

#### Proof

For any coordinate `i`, its complementary `(r-1)`-tuple is product and has
total correlation zero.  Proposition 2.1, applied with `i` as endpoint,
gives

```text
H(X_i|X_([r]\{i}))=h-delta=0.                        (8.2)
```

Every complementary tuple has positive product probability, so the
decoder is defined everywhere on the positive support.  Applying (8.2) in
each coordinate gives unique division and the Latin property.  At the
ordered scalar shape, the last symbol is determined by the preceding
length-`D` block.  Unique division in the first coordinate recovers the
oldest symbol from the successor block.  Thus a length-`D` block determines
the whole two-sided path.  The mixing claim for a finite permutation is
immediate.  QED.

This proposition explains how a hard cluster law may still occur: the
physical spans `D_m` tend to infinity, the conditional errors may tend to
zero without ever being zero, and the finite-state models change with `m`.
Proposition 6.1 realizes exactly this degeneration as `|rho|->1`.

### 8.2 What a compact-algebraic inverse theorem would buy

Suppose, far beyond the entropy identities above, one extracted a compact
metrizable abelian Haar factor `K`, made the factor action affine, and
retained the nonzero escaping top coefficient.  A classical one-generator
theorem says that a mixing affine automorphism of a compact metrizable
abelian group is Bernoulli and hence mixing of every finite order.  The
retained bad row would then be impossible.  In the Pinsker reduction one may
also use the Rokhlin--Yuzvinskii positive-entropy theorem for a nontrivial
mixing compact-group automorphism.

The scope is important.  Entropy equality supplies a finite measurable
Latin operation, not associativity, mediality, a topology, Haar measure, or
an affine action.  Finite nonaffine quasigroups exist.  Strict soft parity
does not even supply a deterministic operation.  None of the identities in
Sections 2--4 produces the hypotheses of the compact theorem.

Higher-rank Ledrappier-type hard parity is also irrelevant: mixing algebraic
`Z^d` actions for `d>=2` may have persistent parity shapes, whereas the
automatic all-orders statement invoked here is the one-generator `Z`
theorem.

---

## 9. LFSR, superlacunary, and arbitrary-arity hard stresses

### 9.1 A concrete binary LFSR

The polynomial

```text
q(u)=u^31+u^3+1 in F_2[u]                            (9.1)
```

is primitive.  Let `alpha` be a root in `F_(2^31)`, let `V` be uniform in
that field, and define

```text
X_n=(-1)^(Tr(V alpha^n)).                             (9.2)
```

Multiplication of `V` by `alpha` implements the shift, so the process is
stationary.  Raising `q(alpha)=0` to the `2^k` power gives

```text
1+alpha^(3*2^k)+alpha^(31*2^k)=0.                   (9.3)
```

Therefore, for every `a in Z` and `k>=0`,

```text
X_a X_(a+3*2^k) X_(a+31*2^k)=1.                    (9.4)
```

The three nonzero linear functionals are distinct; any selected pair is
independent fair.  Thus every shape is a hard three-party threshold edge,
at every anchor, with minimum ordinary gap `3*2^k`.  The process has zero
entropy.  It is periodic with period `2^31-1`, not mixing.  The example
simultaneously stresses all-anchor translation, superlacunarity, hard
parity, same-reader scalar geometry, and the failure of entropy alone.

Fixing a nonzero `V` produces the usual maximal LFSR word.  Randomizing the
phase gives pair correlations `-1/(2^31-1)` away from a return, while (9.4)
remains pointwise.  Like de Bruijn words, this is a finite cyclic stress;
periodic returns prevent it from being pasted unchanged into a mixing tail.

### 9.2 Finite-field construction for arbitrary `r`

Put `s=r-1`.  After enlarging a finite field `F_q` if necessary, choose a
monic irreducible polynomial

```text
g(u)=c_0+c_1u+...+c_su^s,
c_i!=0 for every i.                                  (9.5)
```

Such a choice exists for sufficiently large `q`: monic irreducibles of
degree `s` number asymptotically `q^s/s`, whereas the union of the `s`
coefficient-zero hyperplanes has `O(s q^(s-1))` members.

Let `alpha` be a root in `F_(q^s)`, let `V` be uniform there, and use the
`F_q`-valued process

```text
X_n=Tr_(F_(q^s)/F_q)(V alpha^n).                     (9.6)
```

For every `k>=0`, Frobenius gives

```text
sum_(i=0)^s c_i X_(a+i q^k)=0          for every a. (9.7)
```

The only linear relation among the `r` displayed functionals is (9.7).
Indeed, inverse Frobenius turns a relation at scale `q^k` into a polynomial
relation among `1,alpha,...,alpha^s`; irreducibility and the nonzero
coefficients force a scalar multiple of `g`, using all `r` terms.  Hence
every proper selected subtuple is independent uniform, while the full tuple
is uniform on one codimension-one hyperplane.  Its total correlation is
exactly `log q`.

This supplies the all-anchor, superlacunary hard threshold stress for every
finite `r`.  Again the state space is the finite compact group
`F_(q^s)` and multiplication by `alpha` is periodic, so the system is not a
mixing counterexample.  It demonstrates precisely the algebraic redundancy
which a successful inverse theorem would have to extract from an unknown
mixing source, rather than assume.

---

## 10. Why finite catalogues cannot force either proposed alternative

The proposed dichotomy was:

```text
(A) a nonzero dependence on a fixed proper coalition, or
(B) a rigid quasigroup/compact-algebraic factor whose mixing Z-action
    is automatically all-orders.                            (10.1)
```

Here is the exact audit.

1. **One edge.**  Proposition 2.2 gives the threshold access structure, but
   all strict coalitions have information at most `eta`.  Soft parity makes
   this exact with `eta=0` and no deterministic factor at the static-law
   level; Proposition 6.1 realizes that one edge in scalar stationary
   geometry.

2. **Many edges at one anchor.**  Proposition 3.1 forces redundancy of a
   complete coalition against a large previous union.  The unrestricted
   repeated-syndrome entropy vector has every `<r` marginal product and makes
   every later innovation zero.  This refutes localization from the entropy
   vector alone; it is not a scalar one-orbit countermodel.

3. **Every translated anchor.**  Proposition 4.1 charges a site once for
   every translated edge containing it.  Shape count cancels in the
   **particular lower bound** (4.8), leaving a weighted average.  This is not
   a theorem that actual global deficits cannot add.  Endpoint conditioning
   gives the stronger one-shape maximum estimate (2.10), not a summed
   estimate.

4. **A finite physical catalogue with overlaps.**  Theorem 7.1 matches the
   entire bounded-window law, and hence all translated local edge laws, in a
   primitive all-orders-mixing chain.  The Gibbs compiler independently
   matches finite local pure-top marginal catalogues.  These facts rule out
   only a bounded-window inference to a span-uniform proper-order escaping
   witness or to a coherent factor retaining an unbounded bad catalogue.
   They do not rule out fixed nearby dependence or other conclusions
   compatible with an all-orders-mixing completion.

5. **Hard equality.**  Proposition 8.1 does give a finite quasigroup
   recurrence, already incompatible with nontrivial mixing.  This endpoint
   is not reached at any finite physical shape of a mixing source.  Noisy
   parity shows that arbitrarily small positive error does not by itself give
   an exact factor; (5.15) is only a MAP-error upper bound and is not claimed
   sharp.

6. **Infinitely many shapes.**  LFSR systems show that the entropy ledger can
   be absorbed by one algebraic syndrome at every scale.  Their failure is
   dynamical, not entropic: the compact action is not mixing.  Turning the
   unknown source's soft, approximate constraints into the corresponding
   coherent factor is exactly the missing infinite inverse theorem.  The
   periodic examples refute entropy-only implications, not mixing
   one-orbit implications.

The finite Markov completion also rules out a common hidden shortcut.  One
cannot first freeze `K`, derive a structural object depending on `K`, and
then pass `K->infinity` without proving projective coherence or compactness
of the objects and uniformity of their mixing/decoding moduli.  The Markov
memory `D`, Gibbs radius, Gibbs law, transition floor, decoder, and state
algebra may all change with `K`.  A uniform Gibbs radius alone would not
repair the missing coherence or dynamical control.

---

## 11. Signed, superlacunary, zero-entropy, and induction audit

1. **Arbitrary signs.**  The only normalization is subtraction of the least
   time in a row.  This is a common power of an invertible transformation.
   No negative exponent is discarded.

2. **Interlaced role order.**  There are finitely many time-order
   permutations.  A subsequence fixes one.  Taking a common refinement `P`
   of all role partitions makes the entropy name homogeneous; no
   tuple-dependent reader is introduced.

3. **Every anchor versus every joint anchor catalogue.**  Equation (1.13)
   gives each edge law at every anchor.  It does not say that distant edge
   families are independent.  Theorem 7.1 matches all local overlap diagrams
   of bounded span, not the infinite joint law of all anchors.

4. **Superlacunarity.**  All finite inequalities freeze the shapes first.
   The boundary in (4.9), Markov memory `D`, and decoder horizon are explicit.
   No density or mixing-rate estimate is inferred from gaps tending to
   infinity.

5. **Zero entropy.**  Only the finite detecting partition is used.  Its
   entropy rate is zero in the Pinsker factor, but its one-symbol entropy `h`
   may be positive.  The valid bounds are `delta-e<=h`, `delta<=h+e`, and
   generically `delta<=(r-1)h`; along the least-order row `e_m->0`, so
   `limsup delta_m<=h`.  These are compatible with every displayed defect.

6. **Hard versus soft.**  Exact zero conditional entropy gives the finite
   Latin recurrence.  Every positive conditional entropy permits full
   support in the soft-parity model.  Passing from errors tending to zero to
   an exact equivariant factor requires a new stability/compactness theorem.

7. **Primitive completions.**  Primitivity is qualitative.  Neither
   Theorem 7.1 nor the Gibbs construction supplies a transition floor,
   spectral gap, or mixing threshold uniform over a growing catalogue.  The
   Gibbs construction also supplies no projectively coherent choice of laws.

8. **Arbitrary `r`.**  Least-order minimality gives every proper marginal in
   (1.4) for the chosen `r`; Propositions 2--4 use no special feature of
   triples.  The unrestricted repeated-syndrome entropy vector and the
   periodic finite-field stress work for every `r>=3`, within their stated
   static and nonmixing scopes.

9. **All-order induction.**  If alternative (A) produced, along an ordinary
   separated subsequence, a fixed finite partition and a coalition of size
   `<r` with a defect bounded below, it would contradict the already known
   lower mixing order.  This statement must be proved anew at each least
   failed `r`; the triple case is not an induction step.

10. **No global finite alphabet.**  The alphabet `A` is a finite observation
    selected afresh after the exact relative-Pinsker localization and the
    localized cluster joining.  All errors are controlled by (1.9)--(1.12).
    Nothing asserts that `P` generates the original system.

---

## 12. Exact frontier and gap strength

The strongest valid finite statements are:

```text
authorized information:       I(Z;C_j)=delta_j-e_j;
entropy-rate capacity:         delta_j-e_j<=h-h_mu(T,P);
K-coalition innovation:        sum_j zeta_j<=h;
forced redundancy:             I(C_j;C_<j)>=delta_j-e_j-h/K;
weighted-cover lower bound:    weighted average(delta_j)/r;
finite completion size:        at most q^D states;
finite completion rate:        H(X_D|X_[0,D-1]);
near-hard MAP error:            <=1-exp[-(h-delta_j+e_j)].     (12.1)
```

Only the following proved cases are asserted optimal: Proposition 6.1 makes
the one-edge entropy-rate inequality an equality, soft parity makes Pinsker
asymptotically tight at `rho=0`, and the unrestricted repeated-syndrome
entropy vector makes every innovation after the first zero.  No sharpness is
claimed for the weighted-cover bound (4.8) or for the MAP upper bound (5.15).
The exact scope conclusions are:

```text
unrestricted entropy-vector lower bound on a later innovation =0;
one finite edge becomes rigid at exact hard conditional entropy 0;
the proved fractional-cover estimate yields only a weighted average;
no actual nonadditivity theorem is claimed.                         (12.2)
```

This entropy route can reopen only with a theorem of the following genuinely infinite
form.  For one fixed mixing zero-entropy finite name and an infinite ordinary
sequence of endpoint-aligned shapes satisfying

```text
inf_m delta_m>0,
max_(proper J)TC((Q_m)_J)->0,                         (12.3)
```

prove a span-independent inverse-stability alternative:

```text
(A) some bounded collection of fewer than r physical readers has a
    nonvanishing separated ordinary-limit dependence; or
(B) the coalition redundancies converge coherently to one nontrivial
    equivariant Latin/compact-abelian factor retaining the bad coefficient.
                                                               (12.4)
```

The word `bounded` in (A), the equivariance and fixed factor in (B), and a
modulus independent of `D_m`, Markov memory, Gibbs radius, and decoder
horizon are essential.  In a Gibbs approach one additionally needs
projective coherence in one law and uniform control preserving mixing or the
required ordinary tail limits.  Alternative (A) contradicts minimality.  Under the
compact-abelian affine hypotheses, (B) contradicts the classical
one-generator all-orders theorem (and, in the Pinsker factor, the positive
entropy theorem).

Conversely, every hypothetical least failed order supplies (12.3).  Hence a
universal theorem (12.4) would exclude every least failed order.  Its exact
gap strength is the original multiple-mixing problem, not a consequence of
Shearer, conditional entropy, ordinary information complexity, or finite
stability.  The present mechanism gives an exact capacity ledger and no
unrestricted order descent.
