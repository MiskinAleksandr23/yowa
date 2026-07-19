# R-858: hostile audit of the R-855 multirow wanderer-return bundle

## 0. Verdict

**PASS / ACCEPTED UNCHANGED.**

The frozen R-855 bundle survives the requested independent hostile audit.
The infinite selector is legal with all literal packet times separated on
tails, and its only growing-block assertion is a triangular diagonal choice,
not a hidden uniform mixing rate.  The ordered `P/Q` formula remains valid
for moving nonisometric packet maps because every retained range projection
is expanded with its actual `G_j^{-1}` before taking a limit.

The Hilbert--Schmidt ledger, the coefficient-weighted binomial law, and the
simultaneous `N`-range Schur complement are exact.  At constant modulus the
moving range projections really conjugate to one fixed `P/Pperp` pair, while
the common-plus-private model extends to ambient unitaries and supplies a
genuine abstract cocycle firewall.  At general modulus, the intermediate
carriers occur in the displayed chronological order; their product is not
silently replaced by the identity.

The accepted conclusion remains sharply negative in scope:

```text
one infinite legal packet subsequence and arbitrary finite row trees  PROVED;
fixed and triangularly growing P/Q path ledgers                       PROVED;
individual path energy dies while coherent cross energy survives     PROVED;
N old ranges leave asymptotic Schur residual I-Theta                  PROVED;
abstract unitary relative-cocycle firewall                            PROVED;
literal graph-origin aggregate path decoherence                       OPEN;
same-one-T counterexample                                             NONE;
threefold or all-orders mixing theorem                                OPEN.
```

R-855 therefore does not prove threefold mixing, multiple mixing, or a
counterexample.  It correctly isolates a sufficient new graph-origin
release estimate and proves neither version of that estimate.

---

## 1. Frozen provenance and audit boundary

The primary manifest `multirow_wanderer_return_r855.sha256` has SHA-256

```text
6a4882515fb5142180cf1efa2122b8bb33d38cb2970c451bfd950f11e182ae78.
```

It freezes

```text
69e850a4cde9fd326f3253fdf8957639f060c2f877c7d029d0ed79632e88508d
  r855_multirow_wanderer_return_attack.md

c4008ee50242f480483a52b3a126f2a1ce733398e1ff262f77275af3146c03e1
  verify_r855_multirow_wanderer_return_attack.py
```

and pins the audited R-847 input.  The manifest and primary checker pass
unchanged.  This audit edits no primary artifact.  Its independent checker
uses fresh rational matrix constructions, including genuinely nonidentity
`G_j`, explicit fixed-`P` unitary extensions, and noncommuting ordered
carriers.

The standing hypotheses are the attained finite-rank branch

```text
F_j=v(T^(a_j)x,T^(b_j)x) ->f(x) strongly in L2,
|a_j|, |b_j|, |a_j-b_j| ->infinity,

J_j=s^(-1/2)Z_j|_E,
C_(i,j)=J_i^*J_j,
G_j=C_(j,j)->I,
J_j ->J_infinity weakly,
J_infinity^*J_infinity=Theta.
```

In the branch under audit, `R>=2` and every Schmidt weight satisfies
`0<theta_r<1`.  This strict inequality is essential for every exponential
decay statement and is present in R-855.

---

## 2. Infinite selector and growing-block quantifiers

For fixed `i`, finite dimensionality of `E` upgrades entrywise weak
convergence to the matrix limit

```text
L_i=lim_(k->infinity)J_i^*J_k=J_i^*J_infinity.          (2.1)
```

Sending `i` to infinity and pairing its weak limit with the fixed finite
list `J_infinity phi_r` gives

```text
L_i ->J_infinity^*J_infinity=Theta.                     (2.2)
```

Choose a decreasing error schedule `delta_n->0`.  At stage `n`, first take
`k_n` late enough that

```text
||G_(k_n)-I||<delta_n,
||L_(k_n)-Theta||<delta_n,
||C_(k_t,k_n)-L_(k_t)||<delta_n  for every t<n.         (2.3)
```

Only finitely many conditions occur at this stage.  Hence, for `t<n`,

```text
||C_(k_t,k_n)-Theta||<delta_t+delta_n.                  (2.4)
```

Adjoints give the reverse orientation.  Consequently all diagonal blocks
are uniformly close to `I` and all distinct blocks are uniformly close to
`Theta` once both row names lie beyond a common tail.

The two packet times of row `k` are `-b_k` and `-(b_k-a_k)`.  Each escapes
every fixed integer, and their mutual difference has absolute value
`|a_k|`.  When choosing `k_n`, one may therefore also put both new times
more than `n` away from the finite list of old times and from each other.
Every pairwise scalar-time difference in a tail block then tends to
infinity.  This proves one infinite legal subsequence, not merely a new
finite selector for each tree.

There is also no illicit rate claim.  Given a block length `m` and a desired
total error `epsilon_m`, tail uniformity lets one place an `m+1` row block so
late that all of its finitely many `C`, `G^{-1}`, projection products and
path expansions meet that accuracy.  Recursively doing this for
`m->infinity`, for example with per-path error `o(8^{-m})`, makes both the
sum of `2^(m-1)` errors and its Hilbert--Schmidt polarization error vanish.
This is a triangular subsequence construction.  It neither asserts nor uses
a uniform quantitative mixing rate.

---

## 3. Moving nonisometric range projections and the ordered path formula

For every sufficiently late row, `G_j=J_j^*J_j` is positive invertible and

```text
Pi_j=J_jG_j^(-1)J_j^*                                  (3.1)
```

is exactly the orthogonal projection onto `ran J_j`; `J_j` need not be an
isometry.  If the retained projection positions are
`t_1<...<t_l`, direct multiplication gives

```text
J_0^*Pi_(t_1)...Pi_(t_l)J_m
 =C_(0,t_1)G_(t_1)^(-1)C_(t_1,t_2)...
   G_(t_l)^(-1)C_(t_l,m).                              (3.2)
```

This is an exact finite identity.  Along an idealizing block its limit is
`Theta^(l+1)`.  Expanding each `Q_t=I-Pi_t` only after (3.2), a word with
`p` letters `P` and `q` letters `Q` has limit

```text
sum_(a=0)^q (-1)^a binom(q,a)Theta^(p+a+1)
 =Theta^(p+1)(I-Theta)^q.                              (3.3)
```

No weak limits are multiplied.  The matrices commute only after all exact
finite products have been passed to their diagonal limits.

Distributivity in the original ambient space gives, before any limit,

```text
sum_epsilon W_epsilon
 =J_0^* product_t(Pi_t+(I-Pi_t)) J_m
 =J_0^*J_m=C_(0,m).                                    (3.4)
```

Thus the four-row binomial identity and its arbitrary finite-depth version
are correct.  Since

```text
rho=max_r max(theta_r,1-theta_r)<1,
```

every ideal word is at most `rho^(m-1)` in operator norm.  With the
triangular error choice from Section 2 this applies uniformly to any chosen
word at each growing depth.  It does not say that the coherent sum dies.

The independent checker builds rational moving nonisometric rows, verifies
that (3.1) is symmetric and idempotent with nontrivial `G_j^{-1}`, compares
(3.2) with direct ambient multiplication, and verifies (3.4) word by word.

---

## 4. Individual energy, coherent energy, and typical Q count

For coordinate `r`, a word with `p+q=m-1` has the nonnegative limiting
coefficient

```text
theta_r^(p+1)(1-theta_r)^q.                            (4.1)
```

Squaring first and then summing all words yields

```text
S_m
 =sum_r theta_r^2[theta_r^2+(1-theta_r)^2]^(m-1)
 ->0.                                                   (4.2)
```

Summing the unsquared matrices first yields `Theta`, so

```text
||sum_epsilon lim W_epsilon||_HS^2
 =Tr(Theta^2)=p_S>0.                                   (4.3)
```

The off-diagonal ordered cross-term sum is therefore exactly the difference
between (4.3) and (4.2), and tends to `p_S`.  R-855 consistently distinguishes
individual Hilbert--Schmidt path energy from coherent recombination.

The binomial statement uses coefficient weights, not their squares.  Grouping
by the number `q` of `Q` letters gives

```text
binom(m-1,q)theta_r^(m-q)(1-theta_r)^q
 =theta_r P(Bin(m-1,1-theta_r)=q).                     (4.4)
```

After normalization by `theta_r`, its mean is
`(m-1)(1-theta_r)` and its variance is
`(m-1)theta_r(1-theta_r)`.  Since `1-theta_r>0`, every bounded set of Q
counts has vanishing total coefficient weight, while every fixed relative
window around `1-theta_r` carries asymptotically all the weight.  The phrase
"linearly many wanderer returns" is therefore exact, with no confusion
between the coefficient and energy distributions.

The Parseval tree identity is also ordered correctly.  In
`X_epsilon^*X_epsilon`, summing the first unresolved choice produces
`Pi_t^2+(I-Pi_t)^2=I`; iterating gives

```text
sum_epsilon X_epsilon^*X_epsilon=I.                    (4.5)
```

This does not contradict the compressed cross coherence in (4.3).

---

## 5. The simultaneous N-range inverse and Schur residual

The ideal `N`-row Gram operator is

```text
G_N=I_N tensor(I-Theta)+11^* tensor Theta.             (5.1)
```

In coordinate `r` it is

```text
(1-theta_r)I_N+theta_r 11^*,                           (5.2)
```

with eigenvalues `1-theta_r` on `1^perp` and
`1+(N-1)theta_r` on `span{1}`.  Hence its inverse on the common direction
really has eigenvalue `1/[1+(N-1)theta_r]`.  A new row has cross vector
`theta_r 1`, so its squared captured compression is

```text
d_N(theta_r)=N theta_r^2/[1+(N-1)theta_r].             (5.3)
```

The exact residual is

```text
1-d_N(theta_r)
 =(1-theta_r)(1+N theta_r)/[1+(N-1)theta_r].           (5.4)
```

Thus `d_N(theta_r)->theta_r` and the residual tends to `1-theta_r`; it
does not vanish.  Notice that the finite residual in (5.4) is slightly
larger than its limit, which is consistent with adding more old ranges.

For growing `N`, entrywise Gram accuracy must be much smaller than `1/N`
to control the block operator inverse.  Section 2's triangular choice
allows precisely this: the ideal minimum eigenvalue
`min_r(1-theta_r)` is independent of `N`, and the tail can be moved until
the total block perturbation is below any prescribed fraction of it.  R-855
does not infer a growing-`N` inverse from fixed-entry convergence alone.

---

## 6. Constant modulus: fixed P/Pperp and the unitary firewall

If `|f|^2=s`, then

```text
V_j=s^(-1/2)Z_j=U^(-b_j)M_(f/sqrt(s))U^(a_j)           (6.1)
```

is unitary and `J_j=V_j|_E`.  For the fixed projection `P` onto `E`,

```text
Pi_j=V_jPV_j^*,               I-Pi_j=V_j(I-P)V_j^*.   (6.2)
```

Writing `R_(i,j)=V_i^*V_j`, conjugation of a moving path gives exactly

```text
P R_(0,1)P_(epsilon_1)R_(1,2)...
  P_(epsilon_(m-1))R_(m-1,m)P,                        (6.3)
```

where `P_P=P` and `P_Q=I-P`.  The endpoint projections and the order in
(6.3) are correct.  The relative identities
`R_(i,j)R_(j,k)=R_(i,k)` recombine all paths, but do not remove an individual
`Pperp` return.

The common-plus-private model is a genuine firewall at exactly this abstract
level.  With mutually orthogonal common and private copies, set

```text
J_jx=Theta^(1/2)x common +(I-Theta)^(1/2)x private_j.   (6.4)
```

Then `J_j` is an isometry, `J_i^*J_j=Theta` for `i!=j`, and the private
term converges weakly to zero.  Embed the common coefficient domain as a
fixed finite-dimensional subspace of a separable infinite Hilbert space.
Each isometry from this domain to `ran J_j` extends to a unitary because
the two orthogonal complements have the same infinite Hilbert dimension.
The extensions automatically satisfy the relative cocycle and (6.2)--(6.3).

The audit checker gives an exact finite rational shadow: the Schmidt weights
`9/25,16/25` admit rational square roots, and explicit plane rotations map a
fixed coefficient space to every `J_j`.  All moving and fixed-projection
words agree.  This model has no common scalar-power action, multiplication
operator, or Koopman graph origin, so it is not a dynamical counterexample.

---

## 7. General modulus and the ordered carrier product

For general bounded `f`, put

```text
V_j=s^(-1/2)Z_j,
D_j=V_jV_j^*=M_(U^(-b_j)|f|^2/s).                     (7.1)
```

Associativity, without invertibility or isometry, gives the exact ordered
identity

```text
(V_0^*V_1)(V_1^*V_2)...(V_(m-1)^*V_m)
 =V_0^*D_1D_2...D_(m-1)V_m.                           (7.2)
```

The chronological order in (7.2) matters for general operators.  In the
literal graph case every `D_j` is a multiplication operator, so the carriers
commute with one another, but they still do not commute through the moving
endpoint packets and they do not telescope away.  The independent checker
tests (7.2) with noncommuting rational `D_1,D_2` specifically to rule out a
reversed-order mistake.

At constant modulus every `D_j=I`, recovering the unitary cocycle.  At
general modulus, replacing the growing multiplier

```text
product_(t=1)^(m-1) U^(-b_(j_t))(|f|^2/s)             (7.3)
```

by `1` between the moving endpoint packets is a higher-order same-sequence
release.  Ordinary twofold mixing only controls each fixed pair of tests and
does not justify this replacement.  The range-projection calculations in
Sections 3--5 remain valid because they use `G_j^{-1}`, not (7.2).

---

## 8. Sufficient decoherence estimates and strict scope

On triangularly idealized growing blocks, (4.2)--(4.3) imply

```text
sum_(epsilon!=eta) Re Tr(W_epsilon^*W_eta) ->p_S>0.    (8.1)
```

Thus any graph-origin theorem forcing the left side to zero gives an
immediate contradiction.  For the stronger proposed frame bound, let

```text
beta=max_r[theta_r^2+(1-theta_r)^2]<1.                 (8.2)
```

Then `S_m<=p_S beta^(m-1)`.  Consequently

```text
||sum W_epsilon||_HS^2
 <=K_m sum||W_epsilon||_HS^2+o(1),
K_m beta^(m-1)->0                                     (8.3)
```

would force the left side to zero, contradicting its limit `p_S`.  Every
subexponential `K_m=exp(o(m))` satisfies the displayed condition because
`beta<1`.  Approximation errors can be chosen after `K_m` and `m` are fixed,
so they do not invalidate the contradiction.

R-855 proves neither (8.1) with zero on the right nor (8.3).  It also does
not turn the projection histories into measurable partition atoms, so zero
Kolmogorov--Sinai entropy supplies no Shannon count for them.  The residual

### `G_graph-origin-multirow-return-decoherence`

is therefore a sufficient, genuinely open graph-origin gate.  It closes only
the attained rank-at-least-two branch if proved; it does not by itself solve
the upstream attainment/compiler gates or arbitrary arity.  The primary
scope statements are accurate and require no repair.
