# R-222: empirical BSC decoders and bounded Laurent--Koszul descent

## 0. Scope and exact outcome

Work in the homogeneous order-three notation of R-217.  Thus `G` is a
fair stationary sign, the normalized escaping rows are

```text
 p_j=1+u^(a_j)+u^(b_j),
 Y_j=G_(a_j)G_(b_j),
 C_j=GY_j=Phi_(p_j)G,                                 (0.1)
```

and the BSC-star Gram identities are

```text
 E(GY_j)=rho,
 E(Y_jY_k)=rho^2                    (j!=k),            (0.2)
```

for one fixed `0<|rho|<1`.  Every pair of check processes satisfies the
pointwise Laurent--Koszul identity

```text
 Phi_(p_k)C_j=Phi_(p_j)C_k.                           (0.3)
```

This note gives two new exact conclusions.

1. The BSC majority decoder is literally the anchor multiplied by a
   symmetric function of the check noises.  It has error `O(1/N)`, but
   transporting it through a parity network with `K` translated outputs
   has only the universal bound `O(K/N)`.  Averaging (0.3) does not commute
   with the multiplicative cellular maps; it transfers the response to a
   new order-three conditional moment rather than producing a lower-order
   coefficient.
2. There is a complete bounded-expanded-weight algebraic no-go.  For every fixed
   `K`, on a sufficiently far bounded-dissociated superlacunary tail, every
   sum of at most `K` arbitrarily translated row trinomials has either zero
   odd boundary or at least three boundary sites.  Thus a product,
   resultant, Koszul aggregation, or arithmetic circuit of bounded expanded
   row-occurrence weight can only
   produce a zero syzygy or another unavailable three-or-more-point
   character.  A genuine one- or two-site boundary requires certificate
   weight tending to infinity.

The second theorem handles arbitrary signed translations and repeated row
types.  For a merely globally Sidon family it gives an exact alternative:
a bounded proper boundary forces an explicit bounded affine cycle relation
among oriented row differences.  Sidonicity excludes the two-edge case but
not universal longer Koszul cycles.  Bounded dissociation excludes every
nonformal bounded cycle; formal Koszul cycles have boundary zero.

Combining the two results yields a materially sharper reopen criterion.
An empirical-Koszul descent must construct, in one fixed system, networks
with proper escaping boundary and certificate load `K_N` for which the
actual decoder errors obey a bound stronger than the universal

```text
 K_N (1-rho^2)/(N rho^2).                             (0.4)
```

It must also retain the moving operational identities on a diagonal with
`N->infinity`.  R-217 gives only fixed-`N` graph diagonals, and R-203 shows
that an unbounded certificate with no such error-load improvement cannot
close a fixed-soft coefficient.  No bounded-expanded-weight aggregation,
nor any bounded-size bounded-degree syzygy circuit, supplies the missing
estimate.  Algebraic degree alone, with unbounded additive fan-in or
unbounded selector weight, is deliberately not claimed to be enough.

---

## 1. What the empirical BSC decoder actually decodes

At time zero put

```text
 C_j=GY_j.                                             (1.1)
```

Since signs square to one, (0.2) gives

```text
 E C_j=rho,
 E(C_jC_k)=rho^2                    (j!=k).            (1.2)
```

Consequently

```text
 ||N^(-1)sum_(j<=N)C_j-rho||_2^2=(1-rho^2)/N.        (1.3)
```

Take `N` odd and define the R-217 majority decoder

```text
 D_N=sgn(rho) sgn sum_(j<=N)Y_j.                     (1.4)
```

There is no tie for odd `N`.  The pointwise identities `Y_j=GC_j` give
the exact factorization

```text
 D_N=G R_N,
 R_N=sgn(rho) sgn sum_(j<=N)C_j.                     (1.5)
```

Thus the decoder has not made the anchor disappear: it has multiplied it
by a majority noise sign.  Equation (1.3) gives

```text
 epsilon_N:=P(D_N!=G)=P(R_N=-1)
        <=(1-rho^2)/(N rho^2).                       (1.6)
```

This is the exact BSC gain.  It is rate-free in the dynamical time gaps,
but it is not shape-free: `D_N` depends on all `2N` moving offsets.

### Lemma 1.1 (robust parity transport)

For every nonzero Laurent polynomial `q`, with `K=wt(q)`,

```text
 P(Phi_qD_N != Phi_qG)
  <=K epsilon_N
  <=K(1-rho^2)/(N rho^2).                             (1.7)
```

The same bound holds for any parity circuit whose expanded list has `K`
translated occurrences of `D_N`.

#### Proof

The two products can differ only if at least one translated decoder value
differs from the corresponding translate of `G`.  Stationarity makes each
of the `K` error probabilities equal to `epsilon_N`; the union bound proves
(1.7).  Repeated occurrences may be cancelled modulo two first.  QED.

No independence of the error events is available.  Therefore (1.7) is the
universal estimate.  To obtain asymptotically exact parity transport from
the R-217 bound alone one needs

```text
 K_N=o(N).                                             (1.8)
```

Any literal construction which applies one noncancelling syzygy operation
for each of `N` labels has `K_N>=N` and receives no convergence from
(1.7).  This does not exclude a new correlated-error argument; it records
exactly what that argument must improve.

### 1.1 Averaging the Koszul equations

Fix one label `a`.  Summing the pointwise identities gives

```text
 {1 over N}sum_(j<=N)Phi_(p_a)C_j
  ={1 over N}sum_(j<=N)Phi_(p_j)C_a.                  (1.9)
```

The left side is not `Phi_(p_a)` of the average in (1.3): `Phi_p` is a
multiplicative Boolean cellular map, not a real-linear operator.  The
one-time BSC ledger does not determine it.  For example, at the three sites
of `p_a`, iid biased signs `(E_j)` can be coupled as

```text
 (E_j,E_j,E_j),             giving triple mean rho,
```

or as three independent copies, giving triple mean `rho^3`; in both cases
each displayed time coordinate is an iid biased family with exactly the
same one-time Gram table.

There is a safe conditional-iid statement.  If complete check processes
`C_j` are conditionally iid over a directing sigma-algebra `D`, then for
every fixed Laurent polynomial `q`,

```text
 ||N^(-1)sum_(j<=N)Phi_qC_j(0)
      -E(Phi_qC_1(0)|D)||_2 <=N^(-1/2).               (1.10)
```

If (0.3) survives operationally at the same time, (1.9) says that the
average of the moving filters `Phi_(p_j)C_a` converges to the fixed
conditional response on the right of (1.10).  That response is still an
order-three process moment; it need not be constant or a translate of a
fixed lower-order observable.  In the actual graph extraction, R-217 and
R-079 retain conditional iid laws and decorated equalities for each fixed
finite family, but do not retain one operational diagonal uniform in
growing `N`.  Thus (1.10) is a response-transfer identity, not descent.

---

## 2. Formal row geometry and the two-boundary lemma

The algebraic obstruction is clearest before the one-dimensional exponent
evaluation.

Let `J` be a finite set of row types and put

```text
 Lambda_J=direct_sum_(j in J)(Z e_(j,1) direct_sum Z e_(j,2)),
 R_J=F_2[Lambda_J].                                   (2.1)
```

Write the corresponding Laurent monomials as `x_j,y_j`, and define

```text
 P_j=1+x_j+y_j.                                       (2.2)
```

### Lemma 2.1 (no formal monomial or binomial boundary)

Let `I_J=(P_j:j in J)` in `R_J`.  No nonzero element of `I_J` has Hamming
weight one or two.

#### Proof

Eliminate `y_j` using `y_j=1+x_j`.  This identifies the quotient with

```text
 R_J/I_J
  =F_2[x_j^(+-1),(1+x_j)^(-1):j in J],               (2.3)
```

a localization of a polynomial ring and hence a domain.  Thus no monomial
lies in `I_J`.

Two Laurent monomials have the same image in (2.3) only if

```text
 product_j x_j^(a_j)(1+x_j)^(b_j)=1.                 (2.4)
```

Unique factorization in `F_2[x_j:j in J]`, using the distinct prime
factors `x_j` and `1+x_j`, forces every `a_j,b_j` to be zero.  Therefore
two distinct monomials cannot have equal images.  A weight-two element is
not in the ideal either.  QED.

The lemma already includes every formal Koszul relation.  For example,

```text
 P_jP_k+P_kP_j=0                                      (2.5)
```

is a zero boundary, not a binomial boundary.

---

## 3. Lifting a bounded physical network

Return to physical trinomials

```text
 p_j(u)=1+u^(a_j)+u^(b_j),
 d_(j,0)=0, d_(j,1)=a_j, d_(j,2)=b_j.                (3.1)
```

A finite parity network of `K` translated checks has physical odd boundary

```text
 B(u)=sum_(ell=1)^K u^(t_ell)p_(j_ell)(u)             (3.2)
```

over `F_2`; duplicate occurrences may be deleted in pairs.  The integers
`t_ell` are completely arbitrary and may be negative.

Form the incidence bipartite graph whose left vertices are the `K` row
occurrences and whose right vertices are the physical sites.  An occurrence
is joined to its three sites.  Traversing an incidence cycle gives an
integer relation

```text
 sum_(h=1)^L
 [d_(j_h,c_h)-d_(j_h,c'_h)]=0,       L<=K.           (3.3)
```

The corresponding **formal** relation replaces `a_j,b_j` by
`e_(j,1),e_(j,2)`.

### Theorem 3.1 (bounded network dichotomy)

For a network of at most `K` occurrences, exactly one of the following
happens.

1. Some incidence cycle gives a nonzero formal relation in (3.3) which
   vanishes after the physical exponent evaluation.
2. Every incidence component lifts to the formal lattice (2.1), and every
   nonzero component has at least three physical boundary sites.

Consequently, if the physical boundary in (3.2) has weight one or two,
then alternative 1 must occur.

#### Proof

Assume alternative 1 does not occur.  In each incidence component choose
one row occurrence as root and give it an arbitrary formal translation.
Whenever two occurrences meet at a site, the equality

```text
 t+d_(j,c)=t'+d_(j',c')                              (3.4)
```

forces the formal translation difference

```text
 v'-v=e_(j,c)-e_(j',c'),                             (3.5)
```

where `e_(j,0)=0`.  Path independence is exactly the assertion that every
cycle relation which evaluates to zero is already formally zero.  Hence
all occurrence translations and all incident sites receive well-defined
formal labels.

The lifted component boundary is a finite sum

```text
F=sum_ell z^(v_ell)P_(j_ell) in I_J.                (3.6)
```

Two physical incidences have the same site precisely when their formal
labels agree: otherwise their two paths together would give a nonzero
formal cycle killed by evaluation.  Therefore the Hamming weight of the
formal boundary equals that of the physical component boundary.  Lemma
2.1 says a nonzero formal boundary has weight at least three.  Summing over
the disjoint physical components proves the theorem.  QED.

For a globally Sidon list of oriented row differences, alternative 1 is
impossible for a two-occurrence cycle.  It can still occur in longer
cycles: the formal word `+a-b+c-a+b-c=0` and the Koszul complexes show why
Sidonicity alone is not high girth.  Theorem 3.1 identifies the precise
extra datum needed beyond Sidon uniqueness.

---

## 4. A superlacunary family defeating every bounded aggregation

Choose positive integers `(h_n)` recursively so that

```text
 h_(n+1)>n sum_(i<=n)h_i,                             (4.1)
```

and put

```text
 a_m=h_(2m),       b_m=h_(2m+1),
 p_m=1+u^(a_m)+u^(b_m).                               (4.2)
```

The three sites of every row are pairwise separated.  After deleting
finitely many initial rows, every equality between two oriented row
differences is the corresponding formal equality (the relevant global
Sidon property).  More strongly, all bounded affine relations are
excluded on a sufficiently far tail.

### Lemma 4.1 (tail bounded dissociation)

For every `K` there is `M(K)` such that no nonzero relation

```text
 sum_n z_n h_n=0,
 sum_n |z_n|<=2K,                                    (4.3)
```

can use only indices `n>=2M(K)`.

#### Proof

Take the largest used index `N`.  For `N>2K`, (4.1) gives

```text
 h_N>(N-1)sum_(i<N)h_i
     >=2K sum_(i<N)h_i.                              (4.4)
```

The largest term, whose nonzero coefficient has modulus at least one,
cannot be cancelled by all smaller terms with total coefficient load at
most `2K`.  QED.

### Theorem 4.2 (bounded proper-boundary no-go)

For every fixed `K` there is `M(K)` such that, whenever

```text
 B=sum_(ell=1)^L u^(t_ell)p_(m_ell),
 L<=K,       m_ell>=M(K),                             (4.5)
```

with arbitrary signed translations `t_ell`, one has

```text
 wt(B)=0       or       wt(B)>=3.                     (4.6)
```

#### Proof

Every incidence cycle of a network with `L<=K` produces a relation (3.3)
whose expansion in the `h_n` has total coefficient load at most `2K`.
Lemma 4.1 says that a physically zero cycle relation is formally zero.
Alternative 1 of Theorem 3.1 is therefore impossible, and (4.6) follows.
QED.

Define the tail proper-boundary cost

```text
 kappa_M=min{L: there is a sum of L translated p_m,
                 m>=M, with boundary weight 1 or 2},  (4.7)
```

with `kappa_M=infinity` if the set is empty.  The theorem gives

```text
 kappa_M ->infinity.                                  (4.8)
```

This is stronger than saying that a particular Bezout quotient is long:
it minimizes over all row types in the tail, all resultants, all selectors,
all signed translations, and every cancellation pattern.

### 4.1 Bounded products and resultants

Any fixed-size arithmetic circuit made from additions, translations, and
multiplications of a bounded number of row polynomials expands into at
most a fixed number `K` of translated row occurrences after cancellations.
Theorem 4.2 therefore says that its physical boundary is either zero or has
at least three sites on a far tail.  Multiplying Koszul relations merely
stays in the zero alternative.

Every individual one-variable `p_m` nevertheless divides some binomial
`1+u^L`.  Hence a proper two-site certificate eventually exists.  Equation
(4.8) proves that the weight of every such certificate, including those
obtained by cross-row resultants, must diverge on this tail.  Bounded
operation degree in the row filters is therefore harmless only when its
expanded occurrence weight is bounded; a resultant which reaches a
binomial necessarily leaves that regime.

---

## 5. Combining majority gain with certificate load

Suppose a proposed descent first uses `N` BSC predictors to form `D_N` and
then uses a parity network with `K_N` translated decoder outputs to expose
a one- or two-site character of `G`.  Lemma 1.1 gives

```text
 P(network(D_N) != boundary(G))
 <= {K_N(1-rho^2) over N rho^2}.                      (5.1)
```

For the superlacunary tail, Theorem 4.2 forces `K_N->infinity`; it gives no
rate comparison with `N`.  Thus the exact viable window is

```text
 K_N->infinity,
 K_N/N->0,                                            (5.2)
```

together with a graph diagonal which controls the `N` predictors and all
`K_N` translated decoder tests simultaneously.  R-217 supplies such a
diagonal only after `N,K_N` and the test family have been fixed.  It gives
no ordinary diagonal with (5.2) growing.

The familiar direct certificate has a worse error ledger.  If the
certificate multiplies `K_N` row checks of mean `rho`, its universal error
load is `K_N(1-|rho|)`, exactly the R-203 barrier.  Majority replaces the
fixed soft line error by `O(1/N)` but introduces `N` moving shapes inside
each decoder.  Koszul compatibility has not compressed those shapes: every
bounded compression is excluded by Theorem 4.2, while an unbounded one must
pay (5.1).

There is no contradiction in choosing `N` much larger than `K_N` at the
level of abstract integers.  The missing assertion is dynamical: construct
both objects coherently from one tail of one fixed `(T,G)`, with ordinary
convergence uniform over the growing translated test family.  Assuming
that uniformity would be precisely the forbidden rate-free upgrade.

For fixed soft `rho`, (5.1) is the relevant scale.  A proof cannot restrict
to a near-hard coefficient: appending an independent biased Bernoulli sign
track attenuates any homogeneous bad coefficient to an arbitrarily small
nonzero value while preserving all lower mixing orders and the one-orbit
form.

---

## 6. Finite primitive-Markov stress

R-217 supplies the exact adversarial finite model needed to audit every
bounded proposal.  For each fixed number `N` of oriented Sidon rows and all
sufficiently small nonzero `rho`, the density

```text
 product_(j<=N)(1+rho x_0x_(a_j)x_(b_j))             (6.1)
```

is the exact marginal of a primitive finite-state Markov sign process.
Its shift is mixing of all orders.  It has the exact BSC star, exact
majority identities, and every Laurent--Koszul identity globally.  An
interleaving construction makes the selected finite gaps arbitrarily
large without changing that fixed finite law.

Consequently:

* no fixed list of syzygies or fixed-depth Boolean circuit can use
  qualitative mixing to contradict the BSC star;
* no bounded aggregate can evade Theorem 4.2 by appealing to positivity or
  stationary extension;
* a conclusion whose mixing threshold is allowed to depend on `N` is
  compatible with these mixing-of-all-orders models.

The model changes with `N` and its admissible radius may shrink with `N`,
so it is not a counterexample to the original problem.  It proves that the
surviving mechanism must use unbounded coherence in one fixed system, not a
finite resultant presented in more elaborate notation.

---

## 7. Exact reopen criterion and quantifier audit

A materially new continuation of the empirical-Koszul route must provide
all of the following.

1. A sequence of parity networks in the **same** homogeneous mixing system,
   built from a common escaping tail, whose physical odd boundaries have
   one or two sites and remain pairwise separated when two sites occur.
2. Certificate loads `K_N` and empirical decoder sizes `N` satisfying an
   actual error estimate tending to zero.  The universal sufficient
   condition is (5.2); any weaker condition requires a proved dependence
   theorem improving the union bound in (5.1).
3. One ordinary graph diagonal controlling the growing BSC-star family,
   every translated input used by the networks, and the operational
   Laurent identities.  Fixed-`N` Ramsey or relative-iid limits are not
   enough.
4. A fixed-observable conclusion.  The exposed boundary must be a product
   of one or two translates of the original fixed `G`, not a moving
   majority, moving conditional response, or decorated latent variable.

Theorem 4.2 proves that bounded-expanded-weight and bounded-size,
bounded-degree resultant or syzygy mechanisms fail item 1 on a legitimate
globally Sidon, superlacunary schedule.  Degree without a bound on selector
weight is outside the theorem and is precisely an unbounded-certificate
route.  Lemma 1.1 and R-203 quantify item 2.  R-217 and
R-079 identify the exact missing uniformity in item 3.  Thus this branch
does not end at the phrase “find a fixed shape”: it proves that every
bounded algebraic attempt is either a zero Koszul cycle or retains at least
the original unavailable arity, and it states the precise unbounded
load-versus-decoder regime a genuinely new descent must beat.

All algebra is over `F_2[u,u^(-1)]`.  Multiplying by a common monomial
handles negative times, and the proofs never order the original signed
exponents.  Every probabilistic limit used above is ordinary at fixed
finite complexity; no Cesaro or density-one substitute is used for the
target mixing limit.
