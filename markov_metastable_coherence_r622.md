# R-622: canonical Markovizations, metastable modes, and the coherence wall

**Status:** completed structural theorem and adversarial no-go audit.  No
order descent and no counterexample to multiple mixing is claimed.

## 0. Verdict

Fix a finite stationary coding `(X_t)_(t in Z)` of a hypothetical
least-order bad mixing automorphism.  Let `M_K` be its canonical `K`-step
Markov approximation and let `P_K` be the transition operator on positive
`K`-words.  The exact conclusions are as follows.

1. `M_K` is primitive and all-orders mixing, and it has exactly the same
   interval laws as the source through length `K+1`.  Therefore a bad
   `r`-tuple contained in `[0,K]` survives exactly in `M_K`.

2. If centered contractions at

   ```text
   0=n_0<n_1<...<n_(r-1)=K
   ```

   have top correlation of modulus at least `rho`, then

   ```text
   ||P_K^K-Pi_K||_(L2_0->L2_0)>=rho,                 (0.1)
   ```

   where `Pi_K` is stationary projection.  Every adjacent cut gives the
   analogous lower bound at its gap, up to the product of the two proper
   subcorrelations.  Equivalently, the positive conditional square
   `(P_K^K-Pi_K)^*(P_K^K-Pi_K)` has an eigenvalue at least `rho^2`.

3. The one-step second singular value is not informative: for every
   nontrivial canonical block chain with `K>=2`, it is exactly one because
   `K-1` symbols are copied deterministically.  Under the additional
   hypothesis that `P_K` is normal, (0.1) would force a nontrivial
   eigenvalue of modulus at least `rho^(1/K)`.  Canonical chains are not
   normal in general, and no such eigenvalue bound follows from one large
   finite power.

4. The Bernoulli `K`-block chain is the exact obstruction.  On centered
   functions

   ```text
   (P_K-Pi_K)^K=0,
   ||(P_K-Pi_K)^t||=1                 (0<=t<K).       (0.2)
   ```

   Thus every nontrivial eigenvalue is zero although long singular
   transients are isometric.  For odd `K=2m+1`, its majority set has exact
   conductance

   ```text
   Phi_K=binom(2m+1,m)2^(-(2m+1))(m+1)/(2m+1)
        =binom(2m,m)/(2*4^m)
        ~1/sqrt(2 pi K).                              (0.3)
   ```

   Small conductance and near-invariant singular vectors therefore occur
   even when the source is iid and the original transition spectrum is
   `{1,0}`.

5. More generally, every nontrivial aperiodic finite-alphabet process has
   canonical block chains with conductance tending to zero along a
   subsequence.  This follows by approximating half of a Rokhlin tower by
   one finite cylinder.  Conductance detects overlapping-window tower
   geometry, not failure of multiple mixing.

6. The same source does impose an exact cross-memory identity.  If
   `J_K` embeds a `K`-word function as a function of the last `K` symbols of
   a `(K+1)`-word, then

   ```text
   J_K^* P_(K+1) J_K=P_K.                            (0.4)
   ```

   The defect `D_K=P_(K+1)J_K-J_KP_K` is orthogonal to the old space.
   Fixed one-letter prediction innovations are square summable.  Powers do
   not satisfy (0.4): an exact Duhamel sum has `t` moving defect terms, and
   the relevant time is `t=K` while the top-test vector also changes with
   `K`.

7. There is a sharp positive coherence theorem.  Embed every block space
   in the `L2` space of the one source.  If normalized centered vectors
   `f_K` satisfy

   ```text
   ||P_K f_K-z_K f_K||_2->0,       |z_K|->1,          (0.5)
   ```

   then `f_K->0` weakly.  Otherwise a nonzero weak limit would be a
   unit-modulus Koopman eigenfunction of the mixing source.  Hence every
   near-unit Perron--Frobenius or pseudospectral mode must escape every fixed
   detector.  Exact martingale-compatible modes with nonvanishing norm are
   impossible.

8. The primitive remote-spike chain of R-618 makes the escape explicit.
   Its Walsh operator is a weighted permutation.  For memory `2N` and
   noise `0<rho<1`, the full nontrivial spectral radius is exactly

   ```text
   r(P_N|1^perp)=rho^(2/(3N)).                        (0.6)
   ```

   The one-letter Walsh character lies on a `3N`-cycle with exactly two
   `rho` edges, so `P_N^(3N)chi=rho^2 chi`.  There is a positive eigenvalue
   tending to one as `N->infinity`, but every normalized eigenvector on
   that cycle has overlap `O_rho(N^(-1/2))` with a fixed local character.
   The process itself changes with `N`.  In a generic canonical completion,
   the induced two-point return at time `3N` lies beyond the matched
   `2N+1` source block and cannot be transferred back.

Zero-entropy names, slow mixing, and rank-one towers make the finite
Markovizations more metastable, not more coherent.  Conditional entropy
zero forces the one-step Bayes error to vanish, but near-deterministic
finite maps can have long cycles or transients whose modes escape.  The
remaining theorem-strength assertion is therefore precise: a bad row would
have to force a near-unit mode with nonvanishing projection on one fixed
source observable, or a projectively compatible mode.  Singular values,
conductance, Perron--Frobenius eigenvalues without eigenvector control, and
the marginal compression law do not provide it.

---

## 1. Canonical finite-memory Markovization

Let `A` be a finite alphabet and `mu` a stationary mixing law on `A^Z`.
For `K>=1`, set

```text
S_K={w in A^K:mu[w]>0},       pi_K(w)=mu[w].          (1.1)
```

For `w=a_(-K+1)...a_0` and
`w'=a_(-K+2)...a_0 b`, define

```text
P_K(w,w')=mu[a_(-K+1)...a_0 b]/mu[a_(-K+1)...a_0],  (1.2)
```

and set the transition to zero when the words do not overlap.  The
stationary state at time `t` is read as

```text
W_t=(X_(t-K+1),...,X_t).                             (1.3)
```

The output of the Markov chain is the last letter of `W_t`.

### Proposition 1.1 (exact completion and primitivity)

`pi_K P_K=pi_K`.  The output law `mu^(K)` of the two-sided stationary
chain satisfies

```text
mu^(K)_[0,j]=mu_[0,j]                    (0<=j<=K).  (1.4)
```

The finite chain `P_K` is primitive, and its two-sided Markov shift mixes
of every finite order.

#### Proof

Stationarity follows by summing the `(K+1)`-block law over its first
letter.  Multiplying the initial mass (1.1) by (1.2) recovers the exact
`(K+1)`-block law, which proves (1.4).

If `u,v in S_K`, mixing of the source gives

```text
mu([u] intersect shift^(-n)[v])->mu[u]mu[v]>0.        (1.5)
```

Thus for every sufficiently large `n` there is a positive source word
which supplies a positive `n`-step path from `u` to `v` in `P_K`.
Therefore one common power of the finite matrix is strictly positive:
`P_K` is primitive.  Perron--Frobenius convergence to stationary projection
and repeated conditioning between cylinder blocks prove all-order mixing
of the Markov shift.  QED.

The completion is exact only through (1.4).  Its longer path laws multiply
successive `K`-past conditionals and need not agree with the source.

### 1.2 Hilbert-space realization

On the original source put

```text
F_K=sigma(X_(-K+1),...,X_0),
H_K=L2(F_K),
E_K=orthogonal projection onto H_K.                  (1.6)
```

Let `U f=f compose shift`.  Under the state identification,

```text
P_K=E_K U restricted to H_K.                         (1.7)
```

Constants are fixed, and stationarity makes `P_K` a contraction.  Write
`Pi_K` for projection onto constants and

```text
A_K=P_K-Pi_K                                         (1.8)
```

on centered functions.  Since `P_K Pi_K=Pi_K P_K=Pi_K`,

```text
A_K^t=P_K^t-Pi_K.                                    (1.9)
```

---

## 2. What one bad finite window forces

At a least failed order, approximate the bounded witnesses **once** by
functions of one common finite partition and then center them.  The
partition and the resulting readers `f_i` are fixed for the whole bad
subsequence.  Expanding the product, every term missing a role is a
lower-order separated correlation and converges to its product value.  Thus
a subsequence retains a centered top coefficient bounded below by some
`rho>0` for these same readers.

For arbitrary signed rows, pass to one of the finitely many fixed role
orders and subtract the row minimum from every time.  Invariance of `mu`
leaves the correlation unchanged, the role permutation is fixed on the
subsequence, and the row becomes (2.1) with
`K=max_i n_i-min_i n_i`.  No original time is assumed positive before this
row-dependent common translation.  Fixed finite-cylinder readers are
handled by enlarging `K` by their one common support diameter.

Assume, after translating and ordering a row, that

```text
0=n_0<n_1<...<n_(r-1)=K.                             (2.1)
```

Let `f_i:A->R` satisfy `int f_i dmu=0` and
`||f_i||_infinity<=1`, and put

```text
c=int product_(i<r) f_i(X_(n_i)) dmu.                (2.2)
```

By (1.4), exactly the same value occurs in `M_K`.

Across a bad sequence, all `f_i` in this display remain the fixed source
readers selected above.  Only their prescribed row positions, and hence the
remote product `Psi_K` below, move with `K`; no `K`-dependent replacement
observable is introduced.

### Theorem 2.1 (block-turnover singular-value bound)

If `|c|>=rho`, then

```text
||A_K^K||_(2->2)>=rho.                               (2.3)
```

Consequently

```text
||A_K||_(2->2)>=rho^(1/K),                           (2.4)
```

and the positive operator `(A_K^K)^*A_K^K` has an
eigenvalue at least `rho^2`.

#### Proof

Let

```text
phi(W_0)=f_0(X_0),
Psi(W_K)=product_(i=1)^(r-1) f_i(X_(n_i)).            (2.5)
```

The final state `W_K=(X_1,...,X_K)` contains every remote role.  Center
`Psi`; this does not change its pairing with the centered `phi`.  Both
centered functions have `L2` norm at most one.  The Markov property and
(1.4) give

```text
c=<phi,A_K^K Psi>_(L2(pi_K)).                         (2.6)
```

Cauchy--Schwarz proves (2.3), submultiplicativity gives (2.4), and the last
claim is the variational characterization of the largest eigenvalue of
`(A_K^K)^*A_K^K`.  QED.

The bound (2.3) occurs after complete turnover of the `K`-word state; it
is not merely the deterministic overlap of adjacent states.

There are also exact cut bounds.  At an adjacent cut `j`, put

```text
F=product_(i<=j) f_i(X_(n_i)),
G=product_(i>j) f_i(X_(n_i)),
g_j=n_(j+1)-n_j.                                     (2.7)
```

Condition `G` on the state at `n_(j+1)` and use the Markov property across
the gap.  Centering both sides gives

```text
||A_K^(g_j)||>=|c-(E F)(E G)|.                       (2.8)
```

Along a least-order separated bad sequence, both expectations on the
right are proper subrow correlations and tend to zero.  Hence every cut
has a singular-value obstruction of size `|c|-o(1)`.  For `g_j<K`, this is
usually hidden inside deterministic state overlap.

### Proposition 2.2 (one-step singular values are automatically one)

If `K>=2` and the letter law is nontrivial, then

```text
||A_K||_(2->2)=1.                                    (2.9)
```

#### Proof

Take a nonconstant centered function of the first coordinate of the next
state.  Conditional on the current state, that coordinate is the current
second coordinate, with no randomness.  Stationarity preserves its norm,
so `P_K` is isometric on this nonconstant vector.  QED.

Thus (2.4) adds no information for canonical overlapping states.  The
genuine finite conclusion is the block-time value (2.3).

### 2.3 The conditional normal/reversible conclusion

If `A_K` is normal on `L2_0(pi_K)`, then

```text
max{|lambda|:lambda in spectrum(A_K)}^K=||A_K^K||,   (2.10)
```

so (2.3) gives a nontrivial eigenvalue with

```text
|lambda|>=rho^(1/K)
 >=1-log(1/rho)/K.                                   (2.11)
```

The final inequality uses `exp(-x)>=1-x`.  If the chain is also lazy and
reversible, Cheeger's lower inequality gives

```text
Phi(P_K)<=sqrt(2(1-rho^(1/K)))
         <=sqrt(2 log(1/rho)/K).                     (2.12)
```

These are valid conditional theorems.  Canonical block chains are normally
neither reversible nor normal.  For a nonnormal contraction, one large
finite power supplies no lower bound on spectral radius: nilpotent shifts
are the exact obstruction.

---

## 3. Bernoulli: zero eigenvalues, unit singular transients, small conductance

Let the source be a fair iid sign process.  Then `S_K={-1,1}^K`, `pi_K`
is uniform, and `P_K` drops the oldest sign and appends a new fair sign.

### Theorem 3.1 (exact Bernoulli block spectrum)

```text
P_K^K=Pi_K,
||A_K^t||=1                         (0<=t<K).         (3.1)
```

Every nontrivial eigenvalue of `P_K` is zero.

#### Proof

After `K` steps every symbol of the state has been independently refreshed,
which gives the first equality.  Before `K` steps, at least one old symbol
is copied deterministically; a centered function of it has its norm
preserved.  Equation (1.9) then proves (3.1).  The centered operator is
nilpotent, so its spectrum is `{0}`.  QED.

This is a primitive, all-orders-mixing chain with maximally nonnormal
finite transients.

For odd `K=2m+1`, define

```text
B_K={x:sum_(j<K)x_j>0}.                              (3.2)
```

It has stationary mass `1/2`.  It can exit in one step only when the
current sum is one, the deleted sign is `+1`, and the appended sign is
`-1`.  Therefore its conductance is exactly

```text
Phi(B_K)
 =P(sum x_j=1)(m+1)/(2m+1)
 =binom(2m,m)/(2*4^m)
 ~1/sqrt(2 pi K).                                    (3.3)
```

Let `b_K=1_(B_K)-1/2`.  Stationarity and Jensen give

```text
||P_K b_K-b_K||_2^2
 <=E|b_K(W_1)-b_K(W_0)|^2
 =2 Q(B_K,B_K^c)=Phi(B_K).                           (3.4)
```

Since `||b_K||_2=1/2`, these are normalized approximate invariant vectors.
They coexist with the zero nontrivial spectrum in Theorem 3.1.  The
additive reversiblization `(P_K+P_K^*)/2` does have eigenvalues near one,
but those are window-overlap modes of a different self-adjoint operator,
not Perron--Frobenius modes of `P_K`.

### Theorem 3.2 (conductance collapse is universal)

Let the symbolic factor be nontrivial and aperiodic.  Along some
`K_j->infinity`,

```text
Phi(P_(K_j))->0.                                     (3.5)
```

#### Proof

Choose a Rokhlin tower of height `H` whose union has mass greater than
`1-epsilon`.  Let `B` be the union of its first `floor(H/2)` levels.  Then

```text
mu(B)=(1/2)+O(epsilon+1/H),
mu(B intersect shift^(-1)B^c)<=1/H.                 (3.6)
```

Approximate `B` in measure within `delta` by one finite cylinder `C` and
reanchor its support inside a consecutive `K`-block.  The stationary edge
law of the canonical chain is the exact source `(K+1)`-block law, so

```text
|Q_K(C,C^c)-mu(B intersect shift^(-1)B^c)|<=2delta.  (3.7)
```

Use `C` or its complement to make its mass at most `1/2`; its smaller mass
still tends to `1/2`.  First take `H` large and then `epsilon,delta` small.
QED.

Thus small canonical conductance is present in Bernoulli, mixing rank-one,
zero-entropy, and all other aperiodic coded systems.  It cannot distinguish
a least-order defect.

---

## 4. What is genuinely consistent as memory grows

The spaces in (1.6) are nested.  Let

```text
J_K:H_K->H_(K+1)                                     (4.1)
```

be inclusion; in word coordinates it reads the last `K` symbols.

### Theorem 4.1 (exact compression, not intertwining)

```text
J_K^* P_(K+1)J_K=P_K.                               (4.2)
```

If

```text
D_K=P_(K+1)J_K-J_KP_K,                              (4.3)
```

then

```text
J_K^*D_K=0                                           (4.4)
```

and, for every `t>=1`,

```text
P_(K+1)^t J_K-J_KP_K^t
 =sum_(j=0)^(t-1) P_(K+1)^(t-1-j)D_KP_K^j.          (4.5)
```

#### Proof

For `h in H_K`, (1.7) and the tower property give

```text
E_K E_(K+1)U h=E_K U h.                             (4.6)
```

This is (4.2).  Equations (4.4) and (4.5) follow respectively by
subtraction and induction.  QED.

The source therefore supplies compressions of one-step predictions.  It
does not supply projective powers.  At the relevant time `t=K`, (4.5) has
`K` terms; no qualitative estimate makes their sum small.

There is a real fixed-reader martingale.  For a fixed one-letter
`psi in L2`, put

```text
m_K=E(psi(X_1)|F_K)=P_K psi(X_0).                    (4.7)
```

Then

```text
m_(K+1)-m_K=D_K psi,
sum_K ||m_(K+1)-m_K||_2^2<=Var(psi).                 (4.8)
```

This is ordinary orthogonality of martingale increments.  It controls one
fixed reader.  In a bad row, the remote product `Psi_K`, its powers
`P_K^j Psi_K`, and the putative eigenvectors all change with `K`; (4.8)
does not apply uniformly to that catalogue.

### 4.2 Why marginal consistency does not select eigenvectors

Eigenvectors do not respect compression.  Even if
`P_(K+1)f_(K+1)=lambda_(K+1)f_(K+1)`, its projection to `H_K` need not be
an eigenvector of `P_K`, because (4.2) compresses the operator on an old
input rather than the new eigenvector.  Eigenvalue multiplicity, phase,
and nonnormal pseudospectra may all change with `K`.

The next theorem is the strongest valid coherence statement.

### Theorem 4.2 (fixed-detector escape of near-unit modes)

Let `K_j->infinity`.  Embed `H_(K_j)` in the one source `L2(mu)`.  Suppose

```text
E f_j=0,       ||f_j||_2=1,
||P_(K_j)f_j-z_j f_j||_2->0,
|z_j|->1.                                             (4.9)
```

If the source is mixing, then

```text
f_j->0 weakly in L2(mu).                             (4.10)
```

Equivalently, for every fixed detector `h in L2(mu)`,
`<h,f_j>->0`.

#### Proof

Pass to a subsequence with `z_j->z`, `|z|=1`, and with `f_j` weakly
convergent to `f`.  Put

```text
H_-=closure union_K H_K,
E_-=projection onto H_-.                             (4.11)
```

The weak limit belongs to `H_-`.  For a fixed `g` in the algebraic union,
eventually `g in H_(K_j)`, and (1.7), (4.9) give

```text
<g,U f_j>-z_j<g,f_j> ->0.                            (4.12)
```

Taking weak limits and then density yields

```text
E_- U f=z f.                                         (4.13)
```

But

```text
||E_-Uf||=||f||=||Uf||.                              (4.14)
```

Equality in orthogonal projection forces `Uf in H_-` and hence
`Uf=z f`.  A mixing transformation has no nonzero centered unit-modulus
eigenfunction, so `f=0`.  Every weakly convergent subsequence has zero
limit, proving (4.10).  QED.

### Corollary 4.3 (no nontrivial martingale-coherent mode)

Suppose a centered family is projectively coherent,

```text
f_K=E_K f_(K+1),       sup_K||f_K||_2<infinity,       (4.15)
```

and satisfies

```text
||P_Kf_K-z_Kf_K||_2->0,       z_K->z, |z|=1.         (4.16)
```

Then `||f_K||_2->0`.

Indeed, (4.15) is an `L2` martingale and converges strongly.  A
nonvanishing norm would give a nonzero strong, hence weak, limit,
contradicting Theorem 4.2.  Therefore a nested nontrivial invariant/eigen
factor is not forced by source marginal consistency; if such coherence
were produced, mixing would already exclude it.

---

## 5. Exact remote-spike Perron--Frobenius modes

Fix `N>=1` and `0<rho<1`.  The R-618 process has uniform stationary
`2N`-word state and transition

```text
P_N(x,shift(x)s)=(1+rho s x_0 x_N)/2.                (5.1)
```

It is primitive.  Let `chi_S(x)=product_(j in S)x_j` be a Walsh character.

### Lemma 5.1 (weighted subset permutation)

Let `R` act on subsets of `{0,...,2N-1}` as follows.

* If `2N-1 notin S`, then `R(S)=S+1` and
  `P_N chi_S=chi_(R(S))`.
* If `2N-1 in S`, delete that index, shift the rest by one, and toggle
  `{0,N}`.  Then

  ```text
  P_N chi_S=rho chi_(R(S)).                          (5.2)
  ```

The map `R` is multiplication by `u` in

```text
F_2[u]/(1+u^N+u^(2N)).                               (5.3)
```

It is a permutation and `R^(3N)=I`.

#### Proof

The first case is deterministic shift of the state.  In the second,
conditional expectation of the appended sign is `rho x_0x_N`, which gives
(5.2).  The reduction rule in (5.3) is
`u^(2N)=1+u^N`.  Its constant term is one, so multiplication by `u` is
invertible.  Finally,

```text
u^(3N)+1=(u^N+1)(u^(2N)+u^N+1)                      (5.4)
```

over `F_2`, proving the period.  QED.

### Theorem 5.2 (exact nontrivial spectral radius)

```text
r(P_N restricted to 1^perp)=rho^(2/(3N)).            (5.5)
```

Moreover, the orbit of `chi_{0}` has length `3N`, crosses exactly two
weighted edges, and satisfies

```text
P_N^(3N)chi_{0}=rho^2 chi_{0}.                       (5.6)
```

#### Proof

On an `R`-cycle of length `L` with `w` weighted edges, the restriction is
a weighted cyclic permutation, so its eigenvalues obey

```text
lambda^L=rho^w,
|lambda|=rho^(w/L).                                  (5.7)
```

The sequence recording whether an orbit hits the top coefficient has
period `3N` and obeys

```text
b_(j+2N)+b_(j+N)+b_j=0       in F_2.                (5.8)
```

For each residue modulo `N`, its triple is `(a,b,a+b)`, of Hamming weight
zero or two.  A nonzero polynomial orbit cannot have all top coefficients
zero.  Hence, after repeating an `L`-cycle to length `3N`,

```text
(3N/L)w>=2,
w/L>=2/(3N).                                        (5.9)
```

Starting from `1,u,...`, one obtains

```text
1,u,...,u^(2N-1),1+u^N,...,u^(N-1)+u^(2N-1),1,      (5.10)
```

a `3N`-cycle with exactly two reductions.  It attains (5.9), proving
(5.5)--(5.6).  QED.

In particular, (5.7) contains the positive real eigenvalue

```text
lambda_N=rho^(2/(3N))->1.                            (5.11)
```

This does not give a fixed detector.  On the `3N`-cycle, a normalized
eigenvector has coefficients whose unnormalized moduli differ by at most
the fixed factor `rho^(-4)`.  Consequently its coefficient on any specified
cycle character, including `chi_{0}`, is bounded by

```text
rho^(-4)/sqrt(3N).                                   (5.12)
```

Thus the eigenvectors escape exactly as Theorem 4.2 requires.

The scalar process has

```text
E X_0X_NX_(2N)=rho,
E X_0X_(3N)=rho^2.                                   (5.13)
```

For each fixed `N` this is an ordinary primitive mixing process and the
correlations later decay.  Across `N`, both the process and its state space
change.  More importantly for a generic canonical approximation, `M_(2N)`
matches its source only through length `2N+1`; the pair return at `3N`
created by the PF cycle lies outside the certified window.  It cannot be
read back as a two-point correlation of the hypothetical source.

---

## 6. Zero entropy, slow mixing, rank-one towers, and noisy parity

### 6.1 Zero-entropy prediction is not eigenvector coherence

Let

```text
h_K=H(X_1|F_K),
e_K=E[1-max_a P(X_1=a|F_K)].                          (6.1)
```

For a finite alphabet, conditional entropies decrease to the entropy rate.
For each conditional distribution `q`,

```text
H(q)>=-log max_a q(a)>=1-max_aq(a).                  (6.2)
```

Hence a zero-entropy name satisfies

```text
e_K<=h_K->0.                                         (6.3)
```

Most rows of `P_K` are therefore close, in stationary average, to a
deterministic next-symbol rule.  Deterministic finite maps can consist of
long transients and cycles, and (6.3) gives no common cycle, eigenphase, or
fixed observable as `K` changes.  Mixing zero-entropy names and slow
rank-one names are compatible with (6.3); any modes supplied by their
towers must escape by Theorem 4.2.

### 6.2 Tower almost-invariants are universal

The proof of Theorem 3.2 already constructs finite-state near-invariant
sets from Rokhlin towers.  These sets move with tower height and coding
radius.  If their normalized indicators had a nonzero strong or weak limit,
Theorem 4.2 would turn that limit into an invariant function, contradicting
ergodicity.  Thus tower metastability must not be renamed a nested tail
factor.

The same warning applies to slow pair mixing.  A fixed slow system may have
arbitrarily late finite correlation thresholds, and its Markovizations may
reflect them.  Qualitative mixing provides no uniform spectral gap in `K`,
and no such gap is needed for the target problem.

### 6.3 Noisy parity has no temporal PF content

Put iid full-support noisy-parity letters

```text
p_rho(x_0,...,x_(r-1))
 =2^(-r)(1+rho product_i x_i),       |rho|<1,         (6.4)
```

along time.  Every proper role process is product Bernoulli, while the
same-time full-role correlation is `rho`.  Regarding the joint letter as
one finite alphabet, every canonical `K`-block chain is an iid de Bruijn
chain.  Theorem 3.1 applies: all nontrivial transition eigenvalues are zero.

Thus static likelihood hardening, proper-face independence, and an extreme
mixing joining do not create a temporal Perron--Frobenius mode.  A delayed
bad row adds the block-time singular bound (2.3), but converting it into a
coherent eigenmode is the unresolved step.

---

## 7. False lemmas and exact theorem-strength boundary

The following implications are false.

| Proposed implication | Exact obstruction |
|---|---|
| `||P_K^K-Pi_K||>=rho` implies an eigenvalue of modulus `>=rho^(1/K)` | true only under normality; nilpotent nonnormal shifts have long unit singular transients |
| small conductance implies a near-one eigenvalue of the original canonical chain | Bernoulli has `Phi_K~(2 pi K)^(-1/2)` and every nontrivial eigenvalue zero |
| near-unit eigenvalues have convergent eigenvectors | R-618 has `lambda_N=rho^(2/(3N))->1`, while every fixed local overlap is `O(N^(-1/2))` |
| canonical marginal consistency implies `P_(K+1)^t` compresses to `P_K^t` | only the one-step identity (4.2) holds; (4.5) contains `t` innovation terms |
| square-summable fixed-reader innovations control moving bad-row products | the vectors `Psi_K` and all their iterates change with `K` |
| zero conditional entropy yields a fixed deterministic factor | it yields only average one-step prediction error (6.3); cycles and modes may escape |
| a PF correlation of `M_K` beyond time `K` is a source correlation | `M_K` is certified only on blocks of length `K+1`; the R-618 return at `3N` illustrates the overreach |
| a nested sequence of tower almost-invariants yields a tail/invariant factor | any nonzero coherent weak limit would violate Theorem 4.2, even for Bernoulli |

The unconditional positive information from a hypothetical bad row is
therefore exactly

```text
one fixed anchor reader phi,
one moving remote product Psi_K,
<phi,A_K^K Psi_K> bounded away from zero,
and the one-step compression law J_K^*P_(K+1)J_K=P_K. (7.1)
```

Nonnormality prevents (7.1) from selecting a Perron--Frobenius eigenvector;
the growing power prevents compression coherence; and Theorem 4.2 says
that any selected near-unit mode must have vanishing overlap with every
fixed detector unless it contradicts mixing.

### Theorem 7.1 (conditional route which would suffice)

Suppose a bad sequence forced normalized centered vectors `f_K` and
`z_K`, `|z_K|->1`, such that

```text
||P_K f_K-z_Kf_K||_2->0,
limsup_K |<h,f_K>|>0                                 (7.2)
```

for one fixed nonzero source detector `h`.  Then Theorem 4.2 contradicts
mixing.  The same conclusion holds for a uniformly `L2`-bounded
martingale-compatible family of nonvanishing norm.

Neither (0.1), conductance, the eigenvalue multiset, nor (0.4) implies
(7.2).  Establishing fixed detector mass or projective vector coherence
from the same one-source bad rows is the first missing assertion.  This is
strictly stronger than a statement about arbitrary metastability and is
not supplied by qualitative twofold mixing.

The exact rational/combinatorial checks for (0.2)--(0.6), the compression
identity, and the delayed top coefficient are in
`verify_r622_markov_metastable.py`.
