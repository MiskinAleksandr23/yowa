# R-689 — Stationary optimal couplings, block transport, and role deletion

## 0. Scope and outcome

Fix a finite orbit-name partition and, for an integer row
`t=(t_1,...,t_r)`, compare the common-source stationary process

```text
Z_i(n)=Y_(n+t_i)                                      (0.1)
```

with `r` independent copies of the `Y`-process.  This note tests whether
stationary optimal coupling, Ornstein's `bar d`, finite-block transport, or
compatible couplings of the deleted-role processes can turn convergence on
all proper role families into convergence on the full family.

The answer for these mechanisms alone is negative, for exact reasons.

1. Arbitrary optimal block transport converges to stationary `bar d` as the
   block length grows.  Deleting roles gives the sharp data-processing bound

   ```text
   (1/r) sum_i bar_d_(r-1)(alpha_(-i),beta_(-i))
       <= bar_d_r(alpha,beta),                        (0.2)
   ```

   but there is no reverse bound, even if every deleted process agrees
   exactly with the corresponding product process.
2. For a uniform Bernoulli source, the `bar d` distance from the literal
   translate graph (0.1) to independent streams is exactly the expected
   normalized distance of `r` iid symbols from their plurality symbol.  It
   is positive and independent of how far apart the `t_i` are.  Nevertheless,
   every fixed block law is *exactly* product once the translated blocks are
   disjoint.  Thus `bar d` detects the moving graph identities, not the
   fixed-window multiple-mixing question.
3. Soft parity and quasigroup processes have every proper role process
   product and positive full `bar d`.  The obstruction is the pure top
   Hoeffding component, invisible under every role deletion.  Individually
   perfect deletion couplings need not have a common full coupling with the
   required product target marginal.
4. The usual one-shape primitive Markov compiler admits a block-strengthened
   form.  For every prescribed finite window length `L` and every sufficiently
   separated finite signed shape, a finite-state primitive scalar Markov
   process can make all proper role `L`-blocks exactly independent while its
   full role `L`-block is an iid stack of nonproduct soft quasigroup laws.
   The process depends on the chosen shape and `L`; hence this is not a
   counterexample.  It proves that no finite-window coupling or gluing lemma
   can succeed without a new compatibility property tying infinitely many
   escaping rows to one fixed scalar process.

No entropy, K, Bernoulli, finite-rank, quantitative-mixing, or symbolic
assumption is put on the transformation in the reduction below.  Bernoulli
and primitive Markov laws are adversarial tests, not added hypotheses.  This
round does **not** prove unrestricted multiple mixing.  Its exact frontier is
recorded in Section 10.

All finite alphabets carry the discrete sigma algebra.  Path spaces are
standard Borel, so stationary joinings and regular conditional kernels exist.

## 1. Literal stationary row laws and the least-order input

Let `A` be finite, let `mu` be a stationary law on `A^Z`, and let `S` be the
left shift.  Such a law is obtained from any fixed finite measurable
partition of the original system.  For `t=(t_1,...,t_r)` define

```text
Phi_t(x)_i(n)=x(n+t_i),
nu_t=(Phi_t)_*mu.                                    (1.1)
```

The law `nu_t` is stationary under the diagonal shift on `(A^Z)^r` and is
supported on the exact graph identities

```text
z_i(n)=z_j(n+t_i-t_j)       for every i,j,n.          (1.2)
```

Every nonempty coordinate marginal of `nu_t` is measurably isomorphic to
the original path process: any one retained stream recovers `x`, up to a
fixed shift, and all other retained streams are fixed translates of it.  In
particular, if `h=h_mu(S)` is the entropy rate of the name process, then

```text
h((nu_t)_I)=h              for nonempty I subset [r]. (1.3)
```

Let `t^m` be pairwise separated.  Twofold mixing says exactly that every
two-role marginal of `nu_(t^m)` converges weakly to `mu tensor mu`.  At a
least failed order `r`, already established mixing of orders `<r` says more:

```text
(nu_(t^m))_I  -->  mu^(tensor I)
for every proper I subset [r].                       (1.4)
```

For a fixed finite role window `J subset Z`, (1.4) is convergence in total
variation of the corresponding finite laws.  Indeed a cylinder in role `i`
is one fixed event of the base system translated by `t_i^m`, and the role
times remain pairwise separated after adding fixed offsets.  This statement
does not permit a window `J=J_m` growing with `m`.

Signed rows cause no change.  A common translation of all `t_i` leaves
`nu_t` unchanged, up to the diagonal shift, so one may sort the roles and
subtract the largest or the smallest time.  No role is deleted and all
pairwise differences are retained.

## 2. What a realizable stationary coupling is

Put `Q_r=mu^(tensor r)`.  A stationary coupling `Gamma` of `nu_t` and `Q_r`
can be disintegrated, after identifying the first marginal with its scalar
source, as

```text
Gamma(dz,dw)=mu(dx) 1_{Phi_t(x)}(dz) K_x(dw),         (2.1)
```

where `K` is a shift-equivariant probability kernel and

```text
integral K_x(.) mu(dx)=Q_r.                           (2.2)
```

Conversely, (2.1)--(2.2) and equivariance define a stationary coupling.
Thus independently chosen couplings for different role deletions are
legitimate projections of one full coupling only if their conditional
kernels are projections of one common equivariant `K_x` whose barycenter is
the *full* product law.  Agreement of their unconditional overlap marginals
does not supply such a kernel.

This is where a tempting construction fails.  Coupling each row stream
separately and optimally can preserve its individual `mu` marginal, but the
resulting target streams need not be independent as complete processes.  If
one simply sets every target stream equal to its graph partner, the time-zero
cost is zero while the target law is `nu_t`, not `Q_r`.

## 3. Block transport and Ornstein `bar d`

For symbols `a,b in A^r`, use normalized role Hamming cost

```text
c_r(a,b)=(1/r) sum_(i=1)^r 1_{a_i != b_i}.            (3.1)
```

For stationary laws `alpha,beta` on `(A^r)^Z`, define

```text
bar_d_r(alpha,beta)
 = inf_Gamma E_Gamma c_r(Z_0,W_0),                   (3.2)
```

where the infimum is over stationary joinings.  For `L>=1`, let

```text
d_(r,L)(alpha,beta)
 = inf_kappa (1/L) E_kappa sum_(n=0)^(L-1)c_r(Z_n,W_n), (3.3)
```

where `kappa` ranges over all couplings of the two `L`-block marginals; it
need not extend to a stationary joining.

### Proposition 3.1 (exact block approximation)

For all stationary finite-alphabet `alpha,beta`,

```text
lim_(L->infinity) d_(r,L)(alpha,beta)
   =bar_d_r(alpha,beta).                              (3.4)
```

#### Proof

The restriction of any stationary joining to `[0,L)` is an admissible block
coupling with the same average cost.  Hence
`d_(r,L)<=bar_d_r` for every `L`.

Conversely, choose an optimal `L`-block coupling, concatenate iid copies of
the paired blocks in both time directions, and randomize the origin uniformly
over the `L` positions of a block.  The resulting paired process is stationary
and has one-time cost exactly `d_(r,L)`.  Its first marginal need not equal
`alpha`, but for every fixed `k` its `k`-block law differs from that of
`alpha` only when the window crosses a concatenation boundary, an event of
probability at most `(k-1)/L`.  Thus the two marginals converge weakly to
`alpha,beta` as `L->infinity`.  Along a subsequence realizing the liminf,
compactness gives a stationary coupling of `alpha,beta`, with cost the
liminf because the time-zero cost is continuous.  Therefore
`bar_d_r<=liminf_L d_(r,L)`.  Together with the first inequality this also
forces the limsup to have the same value.  `square`

For every block coupling, projection at a single time is a coupling of the
one-symbol laws.  Consequently

```text
d_(r,L)(alpha,beta)>=d_(r,1)(alpha,beta),
bar_d_r(alpha,beta)>=d_(r,1)(alpha,beta).             (3.5)
```

Weak convergence of stationary laws gives convergence of every fixed finite
block law, and hence `d_(r,L)->0` for each fixed `L`; it gives no control on
the limit in (3.4) when the law itself also varies.

## 4. Exact role-deletion data processing, and its sharp failure in reverse

Let `alpha_(-i),beta_(-i)` denote deletion of role `i`, with normalized
Hamming cost on the remaining `r-1` roles.  For any symbol pair, if `M_j` is
its mismatch indicator, then

```text
(1/r) sum_i [(1/(r-1)) sum_(j != i) M_j]
 = (1/r) sum_j M_j.                                  (4.1)
```

Projecting any full stationary joining and then taking infima gives

```text
(1/r) sum_i bar_d_(r-1)(alpha_(-i),beta_(-i))
 <=bar_d_r(alpha,beta).                              (4.2)
```

The identical inequality holds for every block distance `d_(r,L)`.  Total
variation and relative entropy also decrease under each deletion.  None has
a converse depending only on the deleted laws.

For the exact obstruction take fair signs and

```text
P_epsilon(x_1,...,x_r)
 =2^(-r)(1+epsilon product_i x_i),   |epsilon|<=1,    (4.3)
```

and let `Q` be uniform product measure.  Summing over any omitted coordinate
kills the second term, so every proper marginal of `P_epsilon` equals that
of `Q`.  Yet

```text
TV(P_epsilon,Q)=|epsilon|/2,                          (4.4)
W_(c_r)(P_epsilon,Q)=|epsilon|/(2r).                  (4.5)
```

For (4.5), the excess mass `|epsilon|/2` lies on one parity class and must
cross to the other; crossing costs at least one bit, or `1/r`.  Flipping one
fixed bit transports every excess atom bijectively to a deficit atom and
attains the bound.

Now make successive time slices iid with law `P_epsilon`; call the resulting
stationary law `Lambda_epsilon`.  Every deleted role *process* is exactly the
corresponding iid product process, while independent repetition of the
one-time optimal transport gives

```text
bar_d_r(Lambda_epsilon,Q^(tensor Z))=|epsilon|/(2r)>0. (4.6)
```

Thus (4.2) is sharp in direction and admits no reverse modulus vanishing at
zero.  `Lambda_epsilon` is an abstract stationary joining, not asserted to
be an off-diagonal limit of one scalar transformation.

There is also an exact coupling-consistency failure.  For every deletion,
the identity coupling of the equal deleted laws has zero cost.  If all these
identity couplings were projections of one full coupling, every source role
would equal its target role almost surely.  The full source and target laws
would then be equal, contradicting `P_epsilon != Q`.  The deletion hypergraph
is cyclic; overlap consistency of its proper faces does not determine a full
law.

## 5. Pure top-role defects

Let `Q=q_1 tensor ... tensor q_r` on a finite product alphabet, with all
atoms restricted to the support of `Q`.  Suppose `P` has every proper
marginal equal to the corresponding marginal of `Q`, and write

```text
dP/dQ=1+h.                                            (5.1)
```

Then

```text
E_Q(h | x_(-i))=0       for every i.                  (5.2)
```

The product Hoeffding decomposition

```text
L^2(Q)=direct_sum_(S subset [r])
       tensor_(i in S)L^2_0(q_i)                     (5.3)
```

shows that (5.2) is equivalent to

```text
h in tensor_(i=1)^r L^2_0(q_i).                      (5.4)
```

Indeed, the kernel in (5.2) consists of Hoeffding components containing
role `i`; intersecting over all `i` leaves only the full-role component.
For binary alphabets each centered factor is one-dimensional, giving exactly
the parity contrast (4.3).  For larger alphabets the top space has higher
dimension and contains quasigroup contrasts.

The same statement applies with one role alphabet equal to its entire fixed
`L`-block.  Therefore a fixed-window defect left after all proper-role laws
have converged is precisely a top-role interaction.  Calling it a transport
defect, a coupling incompatibility, or a terminal conditional information
does not create a proper-role projection.

## 6. Exact `bar d` of a Bernoulli translate graph

The strongest direct audit of stationary optimal coupling is already a
uniform iid source.  Let `mu` be the uniform Bernoulli process on an alphabet
of size `q`, let the `t_i` be arbitrary integers, and let `nu_t` be (1.1).  If
`C_1,...,C_r` are iid uniform symbols, put

```text
D_(q,r)=E[1-(1/r) max_(a in A) #{i:C_i=a}].           (6.1)
```

### Proposition 6.1 (plurality formula)

For every tuple of integer shifts (repetitions allowed),

```text
bar_d_r(nu_t,mu^(tensor r))=D_(q,r).                  (6.2)
```

#### Proof

In an arbitrary stationary coupling identify the graph source with `X` and
write the independent target streams as `W_i`.  Stationarity changes the
cost to

```text
(1/r) sum_i P[X(0) != W_i(-t_i)].                     (6.3)
```

Under the target marginal the symbols `W_i(-t_i)` are iid uniform.  Whatever
the conditional choice of `X(0)`, the pointwise number of mismatches is at
least the distance from these symbols to their plurality.  This proves the
lower bound `D_(q,r)`.

For the reverse bound, start with independent target streams and iid auxiliary
tie-breaking randomness.  At every base time `k`, choose `X(k)` to be a
plurality symbol among

```text
(W_1(k-t_1),...,W_r(k-t_r)),                          (6.4)
```

breaking ties in an alphabet-symmetric way.  Candidate vectors at different
`k` use disjoint target coordinates: the stream label prevents collisions
between different roles, and within one stream different `k` give different
times.  Thus repeated shifts, repeated gaps, and residue coincidences cause
no problem, and the candidate vectors are iid.  Symmetry makes `X(k)`
uniform; hence `X` is a uniform Bernoulli process.  The construction is
shift-equivariant and attains (6.1).  It is therefore a literal stationary
coupling of the translate graph, not merely a one-time coupling.  `square`

For `q=2`,

```text
D_(2,r)=2^(-r)/r sum_(k=0)^r binom(r,k) min(k,r-k),   (6.5)
```

so `D_(2,2)=D_(2,3)=1/4`, `D_(2,4)=D_(2,5)=5/16`, and
`D_(2,6)=11/32`.

Now let `g(t)=min_(i != j)|t_i-t_j|`.  If `L<=g(t)`, the intervals
`t_i+[0,L)` are disjoint, and the uniform iid source gives

```text
d_(r,L)(nu_t,mu^(tensor r))=0.                        (6.6)
```

Hence for any separated row sequence

```text
lim_(L->infinity) lim_(m->infinity) d_(r,L)(nu_(t^m),Q_r)=0,
lim_(m->infinity) lim_(L->infinity) d_(r,L)(nu_(t^m),Q_r)
 =D_(q,r)>0.                                          (6.7)
```

The first iterated limit is precisely the fixed-window topology relevant to
multiple mixing; the second is stationary `bar d`.  Even a Bernoulli system,
which is mixing of every order, separates the two.

There is an entropy version for every finite-alphabet source.  By (1.3),
`h(nu_t)=h`, while `h(Q_r)=rh`.  If a stationary coupling has average role
mismatch `delta`, the conditional-entropy/Fano bound gives

```text
(r-1)h <= r[H_2(delta)+delta log(q-1)].               (6.8)
```

Thus positive entropy also forces `bar d` away from zero.  At entropy zero
this bound disappears, but the direct graph-identity obstruction can still
persist; weak convergence plus equality of entropy rates is not a `bar d`
compactness theorem.

For completeness, finite-block relative entropy has the same incompatible
scales.  Since every role block has marginal `mu_[0,L)`,

```text
D((nu_t)_[0,L) || mu_[0,L)^(tensor r))
 =r H_mu(Y_[0,L))-H_mu(Y_(t_i+[0,L)),i<=r).           (6.9)
```

Dividing by `L` and fixing `t` gives `(r-1)h`; fixing `L` and sending a row
to infinity gives zero only if the desired full finite-window convergence is
already known.  For a uniform Bernoulli source (6.9) is exactly
`(rL-|union_i(t_i+[0,L))|)log q`.

## 7. A block-strengthened primitive one-shape compiler

Static parity could fail to respect the scalar graph origin.  The following
finite compiler keeps that origin and also handles a prescribed role window.

Let `G=Z/qZ`, let `r>=3`, choose `L>=1`, and choose positive distinct lags

```text
0<d_1<...<d_(r-1)=b                                  (7.1)
```

such that every `d_j>=L` and the intervals

```text
[-d_j,L-1-d_j]                                       (7.2)
```

are pairwise disjoint.  Let `F:G^(r-1)->G` be a multiary quasigroup; addition
modulo `q` is enough.  For `0<=epsilon<1`, define a `b`-step scalar Markov
process by

```text
P(X_n=z | X_(n-b),...,X_(n-1))
 =(1-epsilon)/q
   +epsilon 1_{z=F(X_(n-d_1),...,X_(n-d_(r-1)))}.     (7.3)
```

### Proposition 7.1 (literal proper-block compiler)

The uniform law on `G^b` is stationary for (7.3), the state chain is
primitive, and the `r` role blocks

```text
B_j=(X_(-d_j+k))_(0<=k<L),       j<r,
B_r=(X_k)_(0<=k<L)                              (7.4)
```

have law `P_epsilon^(tensor L)`, after grouping the variables by time `k`,
where

```text
P_epsilon(a_1,...,a_(r-1),z)
 =q^(-(r-1))[(1-epsilon)/q
              +epsilon 1_{z=F(a_1,...,a_(r-1))}].    (7.5)
```

Every proper collection of role blocks in (7.4) is therefore a family of
independent uniform `G`-blocks, while the full law is nonproduct for
`epsilon !=0`.

#### Proof

For a proposed new state, sum its incoming transition probabilities over
the `q` possible oldest predecessor symbols.  The oldest lag `b` appears
once in `F`, and the quasigroup property makes exactly one predecessor solve
the displayed equation.  The sum is
`q(1-epsilon)/q+epsilon=1`; hence the uniform `b`-block law is invariant.
Every de Bruijn edge has probability at least `(1-epsilon)/q>0`.  Appending
the symbols of any target state gives a positive path of length `b`, and
every constant state has its constant-symbol self-loop with positive
probability, regardless of `F`.  Thus the finite state chain is irreducible
and aperiodic, indeed primitive.

At time zero the entire past block `[-b,-1]` is iid uniform.  Conditions
(7.1)--(7.2) make all predictor coordinates in (7.4) distinct.  Since every
lag is at least `L`, the transitions producing `X_0,...,X_(L-1)` use only
those initial-past predictor coordinates, never an earlier output from this
same block.  Conditional transition coins at successive times factor.
Thus the selected variables are independent across `k`, with the one-time
law (7.5).

If the output role is omitted, the predictors are product uniform.  If one
predictor role is omitted, the quasigroup property makes the output uniform
after summing that predictor, independently of all retained predictors.
The same holds for every smaller proper collection.  This proves the claim.
`square`

The full one-time total variation is

```text
TV(P_epsilon,Uniform(G^r))=epsilon(1-1/q).            (7.6)
```

At `epsilon=1` the constraint becomes hard but the transition floor vanishes;
the finite recurrence need not be mixing.  Strictly soft constraints can be
arbitrarily close to hard while the chain remains primitive and hence mixing
of all orders.

Every sufficiently separated signed finite shape can be put into (7.1) by
choosing its latest time as output and subtracting it from the earlier times.
For every fixed `L`, pairwise separation eventually makes (7.2) hold.  The
compiler therefore survives arithmetic progressions, irregular and
superlacunary gaps, negative original times, `r=3`, and every finite `r`.
But its transition memory `b`, and the process itself, change with the shape.
For one fixed primitive chain, ordinary mixing eventually destroys the
defect.  This quantifier distinction is exactly why Proposition 7.1 is a
stress test and not a counterexample.

## 8. Weak Bernoulli, entropy, edit distance, and moving-window escape

The following notions cannot be interchanged.

* Ordinary twofold mixing gives convergence for each fixed pair of finite
  cylinder events.  It does not give a supremum over growing past and future
  sigma fields.
* Weak Bernoulli/absolute regularity is such a uniform past-future statement
  and is not an available consequence of qualitative mixing.
* Weak convergence of the row laws is convergence of every fixed cylinder.
  `bar d` additionally controls stationary couplings at arbitrarily long
  blocks and forces entropy-rate continuity.  Equation (6.7) shows it is too
  strong even for iid names.
* An edit or orbit-alignment metric is too weak in the opposite direction:
  all roles of `nu_t` are literal translates of the same path and can be
  aligned after a finite offset, whereas independent streams generally
  cannot.  The required offset is `t_i-t_j` and escapes with the row.
* Zero entropy removes the Fano-rate obstruction but supplies neither weak
  Bernoulli nor a uniform copying radius.  Deterministic prediction at a
  horizon depending on the row is again a moving reader.

The Bernoulli graph in Section 6 is the clean typewriter example: every
fixed window eventually sees no graph collision, while the window length
used in (3.4) eventually reaches the moving equality lags (1.2).

## 9. Mesoscopic diagonalization and why it is not a descent

Suppose `r` is a least failed order and, along a subsequence, the full
one-symbol row law stays at total variation at least `rho` from product.
For each fixed `L`, every deleted-role `L`-block law converges to product by
(1.4).  A diagonal choice gives `L_m->infinity`, with

```text
L_m=o(min_(i != j)|t_i^m-t_j^m|),                    (9.1)
```

such that all proper role `L_m`-block laws are arbitrarily close to product.
But discrete Hamming transport and (3.5) give

```text
d_(r,L_m)(nu_(t^m),Q_r) >= d_(r,1) >= rho/r.          (9.2)
```

Thus slow growing windows do package a failure into a transport gap with
asymptotically perfect proper faces.  They do not localize it to a proper
role.  The iid soft parity blocks of Section 4 and the literal compiler of
Section 7 realize exactly this finite marginal pattern.

Any assertion that (9.1), scalar graph origin, and asymptotically product
proper faces force the left side of (9.2) to vanish must use that all rows
come from one fixed process in a way stable across infinitely many scales.
After the above diagonalization, such an assertion would already rule out
every least failed order; it is theorem-strength, not a standard coupling
compactness lemma.

## 10. Exact frontier

The stationary-coupling family yields the following rigorous information.

* The prelimit row is a one-source graph with equivariant coupling kernels,
  exact moving identities, and entropy rate equal to one source copy.
* At a least failed order, every fixed proper-role window converges in total
  variation to product.
* A persistent full defect is a pure top-role Hoeffding component and creates
  a positive one-window transport gap.
* Deletion is data processing in the wrong direction.  Perfect deleted
  couplings need not glue, and `bar d` is dominated by moving graph identities
  even when every fixed full window is already product.
* Primitive scalar compilers reproduce the complete hostile finite-block
  pattern at every individual separated shape.

What remains unproved is a genuinely cross-row statement: a property peculiar
to the *same fixed scalar mixing process* that prevents pure top block defects
from recurring at infinitely many escaping shapes, or that converts their
recurrence into one fixed proper-role event.  Neither stationarity, literal
one-shape graph realizability, finite-window convergence, entropy rate,
`bar d`, nor ordinary compatibility of deleted couplings supplies that
property.  Stating that the mesoscopic gap in (9.2) must vanish is equivalent
in strength to closing the least failed order unless an independently proved
cross-scale invariant is added.

Accordingly, this route is blocked at a theorem-strength compatibility step
and makes no proof claim for unrestricted multiple mixing.

## 11. Machine-checked identities and relation to earlier families

`verify_r689_stationary_coupling_bard.py` checks with exact rational
arithmetic:

1. soft binary parity marginals, total variation, and the optimal bit-flip
   transport (4.3)--(4.5);
2. role-deletion cost averaging (4.1);
3. the Bernoulli plurality values (6.5) and a symmetric optimal source
   coupling;
4. stationary uniformity and primitivity of the quasigroup shift-register
   chain;
5. the full `L=2` block compiler, including every proper role-block marginal;
6. the fixed-window/large-window union-size and relative-entropy ledger.

After the independent derivation, comparison with the registry shows that
R-106 already proves a general graph-identity lower bound against `bar d`,
R-289 records the entropy growing-window barrier, and R-648 gives the
one-symbol primitive quasigroup completion.  The increments here are the
normalized-role data-processing ledger, the exact iid plurality formula with
a realizable optimal stationary coupling, the explicit kernel-gluing audit,
and the prescribed-`L` block extension of the primitive compiler.  None of
these increments supplies the missing cross-row fixed-process invariant.
