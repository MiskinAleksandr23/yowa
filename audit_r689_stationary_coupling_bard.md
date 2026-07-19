# Independent adversarial audit of R-689

## 1. Verdict and scope

I reconstructed every substantive claim in
`stationary_coupling_bard_r689.md` from the definitions.  The block
stationarization, deletion inequality, Bernoulli plurality formula, and
block-strengthened primitive compiler are correct.  They give obstruction
and stress-test lemmas only; none supplies the missing cross-row theorem for
one fixed mixing process.

Two local wording defects were repaired in the primary report.

1. Proposition 6.1 is valid for arbitrary integer shifts, including repeated
   shifts, not merely for distinct shifts.
2. For `epsilon<1`, a constant state has a positive self-loop for every
   quasigroup `F`; the aperiodicity proof need not assume `F(0,...,0)=0`.

No other repair was needed.  In particular, I found no passage from
fixed-block convergence to `bar d`, no gluing of incompatible deleted-role
couplings, and no attempt to reuse a row-dependent compiler as one fixed
process.

## 2. Normalizations and finite-block approximation of `bar d`

For `a,b in A^r`, set

```text
c_r(a,b)=r^(-1) sum_i 1_{a_i != b_i}.
```

For stationary laws `alpha,beta` on `(A^r)^Z`, the stationary joining
distance and unrestricted `L`-block transport distance are respectively

```text
bar_d_r(alpha,beta)=inf_Gamma E_Gamma c_r(Z_0,W_0),
d_(r,L)(alpha,beta)=inf_kappa L^(-1) sum_(n<L) E_kappa c_r(Z_n,W_n).
```

These normalizations are consistent throughout the report.  Here is a full
audit of Proposition 3.1.  Let `kappa_L` be an optimal coupling of the two
`L`-block laws.  Take iid paired blocks `(Z^j,W^j)`, `j in Z`, with law
`kappa_L`, and an independent uniform phase `U in {0,...,L-1}`.  Concatenate
the blocks and view coordinate zero at phase `U`.  Shifting the resulting
two-sided process increments the phase; at the wrap it merely reindexes the
iid block sequence.  Hence the paired process is stationary, and its
time-zero expected cost is exactly

```text
L^(-1) sum_(u<L) E_kappa_L c_r(Z_u,W_u)=d_(r,L).
```

Its first marginal is not generally `alpha`.  For a fixed `k`-window,
however, failure to remain inside one concatenated block occurs for exactly
`k-1` of the `L` phases (or at most that many if `k>L`).  Conditional on no
crossing, stationarity of `alpha` says that the subblock starting at every
admissible phase has the correct `alpha_[0,k)` law.  Therefore

```text
TV((tilde alpha_L)_[0,k),alpha_[0,k)) <= min(1,(k-1)/L),
```

and likewise for `beta`.  Along a sequence `L_j->infinity` attaining the
liminf, compactness of the finite-alphabet two-sided path space gives a weak
limit.  Stationarity is closed, the displayed cylinder bounds identify its
marginals as `alpha,beta`, and the time-zero cost is continuous.  Thus

```text
bar_d_r <= liminf_(L->infinity) d_(r,L).
```

Restriction of any stationary joining to `[0,L)` gives the reverse
pointwise inequality `d_(r,L)<=bar_d_r`.  Hence the full limit exists and is
`bar_d_r`; no monotonicity of `d_(r,L)` was assumed.

The same restriction argument also proves
`d_(r,L)>=d_(r,1)`: project any block coupling at each time, use the
one-symbol optimum, and average.  This confirms the direction used in the
mesoscopic gap.

## 3. Role deletion and exact absence of a reverse bound

For mismatch indicators `M_1,...,M_r`, direct counting gives

```text
r^(-1) sum_i [(r-1)^(-1) sum_(j != i) M_j]
 =r^(-1) sum_j M_j.
```

If `Gamma` is any full stationary joining, its deletion of role `i` is an
admissible joining of the deleted laws.  Hence each deleted `bar d` is at
most the corresponding projected cost.  Average, apply the identity, and
then take the infimum over `Gamma` to obtain exactly

```text
r^(-1) sum_i bar_d_(r-1)(alpha_(-i),beta_(-i))
 <= bar_d_r(alpha,beta).
```

The proof and the inequality direction are unchanged for block transport.

For fair signs, the report's law

```text
P_epsilon(x)=2^(-r)(1+epsilon product_i x_i)
```

has every proper marginal uniform.  Its excess mass over the product law is
`|epsilon|/2`, supported on one parity class.  Any coupling must move all
that excess across parity and therefore change at least one role, costing at
least `|epsilon|/(2r)`.  Flipping one fixed role on the excess atoms attains
the bound.  Applying this coupling independently at all times is stationary;
projection at time zero supplies the matching lower bound, so the claimed
iid-process `bar d` is exact.

The no-reverse conclusion is not an artefact of uniform marginals or of the
two-element group.  Let `G_i` be any finite sets (in particular finite
groups), let `q_i` be arbitrary nondegenerate probability laws on them, and
choose bounded nonzero `g_i` with `E_(q_i) g_i=0`.  Put

```text
Q=tensor_i q_i,
dP/dQ=1+epsilon product_i g_i,
0<|epsilon| <= ||product_i g_i||_infinity^(-1).
```

Then every proper marginal of `P` equals the corresponding marginal of `Q`,
while

```text
TV(P,Q)=|epsilon|/2 product_i E_(q_i)|g_i| > 0.
```

For iid repetition in time every proper role *process* is exactly product,
whereas

```text
bar_d_r(P^Z,Q^Z) >= W_(c_r)(P,Q) >= TV(P,Q)/r > 0.
```

The last inequality follows because normalized Hamming cost is at least
`1/r` whenever the full symbols differ.  Thus perfect deleted-role processes
do not imply a full coupling even for nonuniform group-valued marginals.

## 4. Exact Bernoulli translate-graph formula

Let `W_1,...,W_r` be the independent uniform Bernoulli target streams in an
arbitrary stationary coupling and let `X` be the scalar graph source.  For
arbitrary signed integers `t_i`, stationarity gives

```text
r^(-1) sum_i P[X(t_i) != W_i(0)]
 =r^(-1) sum_i P[X(0) != W_i(-t_i)].
```

The `r` target symbols on the right are iid uniform even when shifts or gaps
repeat, because their stream labels are distinct.  Pointwise, every possible
value of `X(0)` disagrees with at least

```text
r-max_a #{i:W_i(-t_i)=a}
```

of them.  This proves the lower bound `D_(q,r)`.

For the reverse bound, start from the independent target streams and iid
tie-breaking variables.  Define `X(k)` to be an alphabet-equivariant random
plurality choice from

```text
(W_1(k-t_1),...,W_r(k-t_r)).
```

For different `k`, the underlying coordinates are disjoint: within a fixed
stream the time indices differ, and different streams can never collide.
Thus the candidate vectors and tie variables are iid.  Alphabet symmetry
makes every `X(k)` uniform, so `X` is a uniform Bernoulli process.  The rule
commutes with the shift.  It therefore produces a genuine stationary
coupling and attains the lower bound.  This proves

```text
bar_d_r(nu_t,mu^(tensor r))
 =E[1-r^(-1) max_a N_a]
```

for all integer tuples, with repetitions, signed times, repeated gaps, and
all residue coincidences allowed.  For `q=2`, writing the number of ones as
`K` gives exactly

```text
D_(2,r)=(r 2^r)^(-1) sum_(k=0)^r binom(r,k)min(k,r-k),
```

including `D_(2,2)=D_(2,3)=1/4` and the later values in the report.  The same
plurality proof, not a binary parity argument, handles every finite `q`.

If the source intervals `t_i+[0,L)` are disjoint, the `rL` source coordinates
are distinct.  For a uniform Bernoulli source their joint law is exactly
uniform product, identical to the target `L`-block law.  Consequently the
block transport distance is exactly zero, not merely asymptotically small.
Repeated shifts are of course excluded by this disjointness hypothesis, as
they must be.

## 5. Block-strengthened quasigroup compiler

Write the state before producing `X_n` as

```text
s=(X_(n-b),...,X_(n-1)) in G^b.
```

The transition kernel is

```text
K(s,z)=(1-epsilon)/q
       +epsilon 1_{z=F(s_(b-d_1),...,s_(b-d_(r-1)))}.
```

It is stochastic.  To check uniform stationarity, fix a proposed new state
`y=(X_(n-b+1),...,X_n)` and sum over the `q` possible oldest predecessor
symbols.  The lag `d_(r-1)=b` puts that oldest symbol in one quasigroup input.
Exactly one predecessor makes `F` equal the prescribed final symbol, so the
sum of incoming transition probabilities is

```text
q(1-epsilon)/q+epsilon=1.
```

After multiplication by the uniform predecessor-state mass this is the
uniform new-state mass.  When `epsilon<1`, every de Bruijn edge has positive
probability.  The de Bruijn graph is irreducible (append the target word),
and any constant state has a positive constant-symbol self-loop.  Hence the
finite chain is primitive.

Now put

```text
I_j={-d_j,...,L-1-d_j}.
```

The hypotheses `d_j>=L`, `d_j<=b`, and pairwise disjointness of the `I_j`
place all predictor coordinates in the initial interval `[-b,-1]` and make
the `L(r-1)` coordinates pairwise distinct.  The stationary uniform state
therefore makes them iid uniform.  Moreover, for `0<=k<L`, every predictor
time `k-d_j` is negative, so none of the output symbols
`X_0,...,X_(k-1)` is read in a later transition.  The Markov chain rule then
factors the full selected-variable law over `k`, and its `k`th factor is
exactly

```text
q^(-(r-1))[(1-epsilon)/q
 +epsilon 1_{z=F(a_1,...,a_(r-1))}].
```

This proves the asserted `P_epsilon^(tensor L)` law.  Omitting the output
leaves iid predictors.  Omitting any predictor and summing it out makes the
output uniform by the quasigroup property.  Further deletions preserve that
product law.  Hence every proper collection of entire role blocks is exactly
independent and uniform.  For `epsilon!=0` the output conditional law is not
uniform, so the full law is not product; direct counting gives
`TV=epsilon(1-1/q)` at one time.

For a signed shape, choose its latest time as output and let the lags be its
positive differences from the earlier times.  Pairwise gap at least `L`
gives both `d_j>=L` and disjoint predictor intervals.  The memory is the
largest gap.  Thus the compiler covers arbitrary irregular signed shapes,
but its kernel changes when the shape changes and generally changes when
`L` changes.  It cannot be diagonalized into one fixed process by anything
proved here.

## 6. Adversarial quantifier and circularity audit

The surviving lemmas have the following exact strengths.

* Fixed `alpha,beta`: unrestricted optimal `L`-block costs converge to their
  stationary `bar d` as `L->infinity`.
* Moving separated row: every fixed proper-role block converges at a least
  failed order, but the block length cannot be sent to infinity uniformly in
  the row.
* A Bernoulli graph has exact full fixed-block product as soon as its source
  intervals are disjoint, yet its stationary `bar d` remains the positive
  plurality constant.  Hence weak blocks cannot be upgraded to `bar d`.
* For each individual shape and prescribed block length, a primitive scalar
  chain realizes exact proper-face product and a full top interaction.  The
  scalar chain is shape- and scale-dependent; it is not one fixed
  transformation along infinitely many rows.

Accordingly, the strongest new result in R-689 is the combination of the
exact plurality coupling and the prescribed-block primitive compiler.  Its
frontier is unchanged: one still needs a cross-row invariant specific to one
fixed scalar mixing process.  Asserting such an invariant without proof
would be equivalent to the missing least-order step, so the report correctly
marks this mechanism family blocked rather than claiming a solution.

## 7. Reproducibility

`verify_audit_r689_stationary_coupling_bard.py` independently checks:

1. phase-boundary counts used in block stationarization;
2. normalized deletion identities;
3. weighted nonuniform top-interaction marginals and their positive gap;
4. plurality costs for `q=2,3,4` and collision-free coordinate use for
   signed and repeated shifts;
5. uniform stationarity, primitivity, block factorization, and every proper
   block marginal for several quasigroup registers, including a translated
   quasigroup with `F(0,...,0)!=0`.

