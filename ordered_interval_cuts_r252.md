# R-252 — Ordered interval cuts, causal entropy, and the open-core boundary

## 0. Outcome

This branch uses only the linear order of `Z` and the exact quantifiers of a
least failed mixing order.  Its strongest result is an ordered finite-chart
theorem.

Let `r>=3` be the least failed order, let `alpha` be a finite partition
detecting a bad cluster law, and let

```text
delta_L=D(lambda_L || q_L^r)>0
```

be the top relative-entropy defect on length-`L` orbit blocks.  For every
fixed depth `d` and accuracy `epsilon`, one can choose `d` rows of the
original arbitrary bad tuple sequence, at successively superlacunary
scales, such that their sum grid has the following properties.

1. Its `r^d` length-`L` macrocells occur in the ordinary numerical order in
   the lexicographic digit order and are pairwise disjoint intervals.
2. Every coordinate line has conditional-entropy loss at least
   `delta_L-epsilon` at its last cell.
3. The open core obtained by deleting the last temporal role in every digit
   direction has `(r-1)^d` macrocells and entropy at least
   `(r-1)^d H_L-epsilon`, where `H_L=H(q_L)`.
4. If `N=r^d` and `K=(r-1)^d`, the whole chart satisfies

   ```text
   K H_L-epsilon <= H(full chart)
     <= N H_L-(N-K)(delta_L-epsilon).                 (0.1)
   ```

   More precisely, after putting the open core first in a compatible
   Hamming-weight order,

   ```text
   H(full chart | open core)
      <=(N-K)(H_L-delta_L+epsilon).                   (0.2)
   ```

The upper bound is stronger than the direct line-cover/Shearer bound.  It is
also sharp.  The uniform binary tensor-parity field has `delta_L=H_L=1`,
entropy exactly `(r-1)^d`, an iid open core of that size, and equality in
both sides of (0.1).  Adding independent cell noise gives a full-support
noisy tensor field with the same proper-product line and open-core laws and
with no entropy contradiction.

The interval boundary can be counted exactly.  In lexicographic order the
number `C_d(q)` of coordinate lines crossing the cut after `q` macrocells
obeys an explicit recursion, has maximum

```text
max_q C_d(q)=(r^d-1)/(r-1),                            (0.3)
```

and total cut incidence

```text
sum_(q=1)^(r^d-1) C_d(q)=r^(d-1)(r^d-1).              (0.4)
```

Every individual crossing line carries mutual information `delta_L` in the
limit.  These informations cannot be added: in the hard tensor field a cut
between complete outer slabs has `r^(d-1)` crossing lines but only
`(r-1)^(d-1)` bits of mutual information.  Thus cutwidth does not supply the
missing extensive lower bound.

Thickening the cells to intervals does not repair this.  The exact rate
ledger is

```text
0<=lim_(L->infinity) delta_L/L<=h_mu(T,alpha).         (0.5)
```

On a zero-entropy finite-generator factor both `H_L/L` and `delta_L/L`
vanish, and the remote past and future tails are the full factor.  Hence the
same information may be reused at all translated cuts.  Conversely, even a
mixing zero-entropy process admits arbitrarily superlacunary binary sum
grids whose finite-partition entropy per selected cell is arbitrarily close
to the iid value.  Sparse sequence entropy is therefore not a substitute
for ordinary interval entropy.

The exact unresolved step is now narrow: one would need a lower bound on
the entropy or cut information of the **full `r`-ary graph-origin grid**
which exceeds (0.1), while allowing the iid `(r-1)`-ary open core and while
remaining valid in bilaterally deterministic zero-entropy factors.  Line
laws, interval order, Shannon submodularity, Shearer, and past/future
martingales do not give such a bound.  The hard and noisy tensor fields show
that no bound based only on those finite-chart data can do so.

---

## 1. Least failed order with arbitrary signed times

Write `U^n f=f o T^n`.  Suppose `T` is mixing and let `r>=3` be least such
that mixing of order `r` fails.  Thus all orders at most `r-1` hold.  A
standard centering and finite-permutation argument gives fixed bounded
functions and a bad separated sequence.  For the entropy formulation it is
more convenient to retain its cluster law.

After passing to a subsequence, the temporal ordering of the labeled times
is fixed.  Relabel once and subtract the smallest time from every tuple.
This uses only invariance under a common translation and gives

```text
0=a_0(m)<a_1(m)<...<a_(r-1)(m),                       (1.1)
gamma_m=min_i(a_(i+1)(m)-a_i(m))->infinity.           (1.2)
```

Put `R_m=a_(r-1)(m)`.  Thus negative times in the original sequence have
not been discarded; they were removed by a legitimate common shift after
the order cone was fixed.

Extract a cluster self-joining `lambda` of the off-diagonal graph laws

```text
x |-> (T^(a_0(m))x,...,T^(a_(r-1)(m))x).              (1.3)
```

This can be done on a countable generating algebra of the standard space.
Minimality of `r` gives

```text
lambda_J=mu^J                 for every proper J subset [r],
lambda!=mu^r.                                               (1.4)
```

Choose one finite partition `alpha` whose common refinement detects the
nonproduct law.  If `q=Law_mu(alpha)`, then the `alpha^r`-name law `lambda_1`
satisfies

```text
(lambda_1)_J=q^J             (J proper),
delta_1=D(lambda_1||q^r)>0.                         (1.5)
```

Zero-mass letters may be deleted.  Using one common refinement is important:
all grid cells below are translates of the same finite partition.

For `L>=1`, let

```text
alpha_[0,L)=join_(t=0)^(L-1)T^(-t)alpha,
q_L=Law_mu(alpha_[0,L)),
H_L=H(q_L),                                            (1.6)
```

and let `lambda_L` be the corresponding `r`-block marginal of `lambda`.
Then

```text
(lambda_L)_J=q_L^J                   (J proper),
delta_L=D(lambda_L||q_L^r)
       =rH_L-H(lambda_L)>0.                           (1.7)
```

Projection from length `L+1` to length `L` and data processing give

```text
delta_(L+1)>=delta_L>=delta_1.                         (1.8)
```

Since any `(r-1)` coordinates of `lambda_L` have entropy `(r-1)H_L`,

```text
0<delta_L<=H_L.                                       (1.9)
```

For every nonempty proper `S subset [r]`, (1.7) gives the exact cut-secret
identity

```text
I_lambda_L(Z_S;Z_(S^c))=delta_L.                      (1.10)
```

Indeed both side marginals are product and their entropies add to `rH_L`,
whereas the full entropy is `rH_L-delta_L`.  In particular the same one
top-order deficit crosses every one of the `r-1` interval cuts of an
ordered row.  It is one synergistic secret, not `r-1` independent secrets.

---

## 2. Superlacunary embedding of the actual bad rows in `Z`

Fix `L,d`.  Rows `m_1<...<m_d` may be chosen recursively so that

```text
gamma_(m_j)>L+sum_(k<j)R_(m_k)                         (2.1)
```

and so that every finite law requested below is as close to its cluster
limit as desired.  This is possible because `gamma_m->infinity` and all
requirements at stage `j` involve only finitely many fixed partitions.

For `v=(v_1,...,v_d) in [r]^d`, define

```text
Phi(v)=sum_(j=1)^d a_(v_j)(m_j),
B_v=Phi(v)+[0,L).                                      (2.2)
```

### Lemma 2.1 (numerical order is lexicographic)

The intervals `B_v` are pairwise disjoint.  If `j` is the largest index at
which `v` and `w` differ, then the sign of `Phi(v)-Phi(w)` is the sign of
`v_j-w_j`.  Thus ordinary numerical order on the macrocells is the
lexicographic order with digit `d` most significant.

#### Proof

The contribution at the largest differing digit has absolute value at
least `gamma_(m_j)`.  All lower-digit contributions have total absolute
value at most `sum_(k<j)R_(m_k)`.  By (2.1) the former exceeds the latter by
more than `L`.  This proves both the sign claim and disjointness of the
length-`L` intervals.  QED.

For each direction `j` and each choice of the other digits, the associated
coordinate line is exactly a common translate of the actual row

```text
(a_0(m_j),...,a_(r-1)(m_j)).                          (2.3)
```

Consequently its macroblock law is the physical row law
`lambda_(m_j,L)`, independently of where that line occurs in the grid.  By
choosing `m_j` late, this law is arbitrarily close in total variation to
`lambda_L`.  This is a finite physical chart statement, not an exchange of
two infinite limiting procedures.

No arithmetic progression has been introduced.  The digits are the
original arbitrary ordered bad shapes, and their diameters `R_m` may grow
at any rate.

---

## 3. The ordered causal-entropy bound

Let `A_L` be the finite alphabet of `alpha_[0,L)`.  If two laws on an
`M`-point alphabet are at total variation at most `eps<=1-1/M`, write

```text
omega_M(eps)=h_2(eps)+eps log(M-1)                    (3.1)
```

for the Fannes continuity bound.  Hence, if a row law is `eps`-close to
`lambda_L`, its last conditional entropy is at most

```text
H(Z_(r-1)|Z_0,...,Z_(r-2))
 <=H_L-delta_L+omega_(|A_L|^r)(eps)
                    +omega_(|A_L|^(r-1))(eps).        (3.2)
```

In the limit this is the equality

```text
H_lambda_L(Z_(r-1)|Z_0,...,Z_(r-2))=H_L-delta_L.      (3.3)
```

Put

```text
V_d=[r]^d,
C_d={0,...,r-2}^d,
N=|V_d|=r^d,
K=|C_d|=(r-1)^d.                                     (3.4)
```

The set `C_d` is the open core: it omits the latest temporal role in every
axis.

### Proposition 3.1 (causal chart bound)

If every coordinate-line last conditional entropy is at most
`H_L-delta_L+eta`, then

```text
H((Z_v)_(v in V_d))
 <=N H_L-(N-K)(delta_L-eta),                          (3.5)

H((Z_v)_(v in V_d) | (Z_v)_(v in C_d))
 <=(N-K)(H_L-delta_L+eta).                            (3.6)
```

#### Proof

First expose all core cells.  Order the remaining vertices by the number
of coordinates equal to `r-1`, with arbitrary tie breaking.  If
`v notin C_d`, choose a coordinate `j` with `v_j=r-1`.  Every other vertex
of its `j`-line is obtained by changing that digit to a value below `r-1`,
so it has one fewer terminal coordinate and has already been exposed.
Conditioning on all earlier variables can only decrease entropy, and (3.2)
therefore bounds the new conditional entropy by
`H_L-delta_L+eta`.  Summing the `N-K` increments proves (3.6).  Since the
core entropy is at most `K H_L`, (3.5) follows.

There is also a genuinely causal proof of (3.5): use the physical numerical
order of Lemma 2.1.  Every vertex outside `C_d` is the temporal last vertex
of at least one coordinate line, and all other vertices of that line lie
earlier on `Z`.  Core vertices cost at most `H_L`; all other vertices cost
at most `H_L-delta_L+eta`.  QED.

The line cover and Shearer give only

```text
H(full)
 <=(1/d) sum_(coordinate lines L)H(Z_L)
 <=N H_L-r^(d-1)(delta_L-o(1)),                       (3.7)
```

because there are `d r^(d-1)` lines and every vertex lies on `d` lines.
The ordered causal bound replaces `r^(d-1)` by
`r^d-(r-1)^d`, which is strictly larger for `d>1`.

---

## 4. Minimality makes the uncovered core iid

The upper bound alone might be misleading.  The same least-order
hypothesis which creates the bad lines also makes the cells left unpaid by
the causal argument asymptotically independent.

### Proposition 4.1 (physical open-core lemma)

For every fixed `L,d` and `epsilon>0`, the rows in Section 2 can be chosen
so that

```text
H((Z_v)_(v in C_d)) >=(r-1)^d H_L-epsilon.            (4.1)
```

They may simultaneously be chosen so that every coordinate row has the
conditional loss in (3.2) within `epsilon` of `delta_L`.

#### Proof

Proceed by depth.  At depth zero the core variable is one length-`L` block
and has entropy `H_L`.  Suppose the previous physical core pattern has
been fixed and let `beta` be its finite joint partition.  At the new scale,
the new core is the union of the `r-1` translates

```text
T^(-a_0(m))beta,...,T^(-a_(r-2)(m))beta.              (4.2)
```

These times are pairwise separated as `m->infinity`.  Mixing of order
`r-1`, available by minimality, says that their joint law tends to the
`(r-1)`-fold product of the fixed law of `beta`.  Entropy is continuous on
this finite simplex, so the new core entropy tends to `(r-1)H(beta)`.

At each of the finitely many depth steps choose the error small enough that
the accumulated entropy loss is below `epsilon`.  The requirements that
the full row law approach `lambda_L` and that (2.1) hold are merely further
late-stage conditions and can be imposed simultaneously.  QED.

Combining Propositions 3.1 and 4.1 gives the sandwich (0.1).  Notice its
sharp endpoint ledger:

```text
core capacity                         K H_L,
number of causally charged cells      N-K,
charge per such cell                  delta_L,
uncharged conditional capacity        (N-K)(H_L-delta_L).  (4.3)
```

At `delta_L=H_L` the full chart is asymptotically determined by the open
core.  At a soft defect there remains exactly the kind of conditional-noise
capacity used by tensor-code stresses.

---

## 5. Exact interval-cut incidence

The superlacunary embedding makes every lexicographic macrocell cut a
literal cut of the ordered line `Z`: one can place an integer boundary in
the gap between the last left macrointerval and the first right
macrointerval.

Let `C_d(q)` be the number of coordinate lines in `[r]^d` meeting both the
first `q` lexicographic vertices and the remaining `r^d-q` vertices.  Put
`C_d(0)=C_d(r^d)=0`.  For `0<q<r^d`, write

```text
q=k r^(d-1)+s,
0<=k<=r-1,       0<=s<r^(d-1).                        (5.1)
```

### Lemma 5.1 (cut recursion)

With `n=r^(d-1)`,

```text
C_d(q)=C_(d-1)(s)+
  { s,       k=0,
    n,       1<=k<=r-2,
    n-s,     k=r-1. }                                 (5.2)
```

The base is `C_1(q)=1` for `1<=q<=r-1`.  Consequently, for `r>=3`,

```text
max_q C_d(q)=1+r+...+r^(d-1)=(r^d-1)/(r-1).           (5.3)
```

Moreover

```text
sum_(q=1)^(r^d-1)C_d(q)=r^(d-1)(r^d-1).              (5.4)
```

#### Proof

There are `n` lines parallel to the most significant axis, indexed by the
lower-digit address.  If no outer slab is complete, exactly the `s`
addresses already exposed cross.  If between one and `r-2` slabs are
complete, every such line crosses.  In the last slab, exactly the `n-s`
unfinished addresses cross.  All lower-axis lines lie wholly in one outer
slab, and only the currently exposed slab contributes a boundary, namely
`C_(d-1)(s)`.  This proves (5.2).

For `r>=3`, (5.2) gives the recurrence

```text
M_d=r^(d-1)+M_(d-1),       M_1=1,                     (5.5)
```

because an interior outer slab is available; this proves (5.3).

For (5.4), a line parallel to digit `j` crosses exactly
`(r-1)r^(j-1)` lexicographic cuts, and there are `r^(d-1)` such lines.
Summing over `j=1,...,d` gives

```text
r^(d-1)(r-1)sum_(j=1)^d r^(j-1)
 =r^(d-1)(r^d-1).                                     (5.6)
```

QED.

For the exact line law `lambda_L`, every nontrivial split of a crossing
line has mutual information `delta_L` by (1.10).  Hence a whole-grid cut
has mutual information at least `delta_L` by data processing.  The tempting
bound

```text
I(grid left;grid right) >=delta_L C_d(q)               (5.7)
```

is false: crossing-line secrets can be highly redundant.  The next section
gives an exact finite probability model witnessing the failure.

The elementary cut capacity is

```text
I(grid left;grid right)<=min(q,r^d-q)H_L,              (5.8)
```

and its sum over all cuts is exactly at most

```text
floor(r^(2d)/4)H_L.                                   (5.9)
```

Thus even the raw boundary scale is compatible with the available cell
capacity.  In arity three, summing the false additive bound (5.7) would
eventually exceed (5.9) at the hard endpoint; this is another quick way to
see that a nonredundancy assertion, not counting, would be the decisive new
input.

---

## 6. Hard and noisy tensor-field audits

### 6.1 The hard field saturates the causal theorem

Work over `F_2` and put

```text
W={x in F_2^r:sum_i x_i=0},       dim W=r-1.           (6.1)
```

Let `K=(K_v)_(v in [r]^d)` be Haar-uniform on the linear subspace

```text
W^(tensor d) subset F_2^([r]^d).                       (6.2)
```

Equivalently, every coordinate line has even parity.  The line constraints
in every direction cut out exactly this tensor subspace, whose dimension is
`(r-1)^d`.

Restriction to a coordinate line maps `W^(tensor d)` onto `W`, so each line
is uniform even parity.  Every proper line marginal is iid fair and its
defect is one bit.  Restriction to the open core
`{0,...,r-2}^d` is an isomorphism onto `F_2^((r-1)^d)`, so the core is iid
fair and determines the entire array.  Therefore

```text
H(K)=H(K_core)=(r-1)^d,                              (6.3)
```

which is equality in Propositions 3.1 and 4.1 with `H_L=delta_L=1`.

At a cut between `k` complete outer slabs and the remaining `r-k`, where
`1<=k<=r-1`, both proper slab families are uniform products of copies of
`W^(tensor(d-1))`.  Hence

```text
I(left slabs;right slabs)=(r-1)^(d-1).                (6.4)
```

There are `r^(d-1)` crossing outer-axis lines.  Formula (6.4) disproves
(5.7) by the factor `((r-1)/r)^(d-1)`.

### 6.2 Independent cell noise preserves the finite-chart obstruction

Let `Z_v` be iid signs with `E Z_v=a`, `0<a<1`, independent of the hard
field, and put

```text
Y_v=(-1)^(K_v)Z_v.                                    (6.5)
```

Every cell is fair.  On each coordinate line the only nonzero Walsh
coefficient is the full-line coefficient `a^r`, so its law is

```text
2^(-r)(1+a^r product_i y_i).                          (6.6)
```

Thus every proper line marginal is iid and the soft line defect is

```text
delta=d(a^r)=1-h_2((1+a^r)/2)>0.                      (6.7)
```

The open core is still iid fair.  The whole law has full support.  Its
entropy obeys the compatible bounds

```text
r^d h_2((1+a)/2)
 <=H(Y)
 <=r^d-[r^d-(r-1)^d]d(a^r).                          (6.8)
```

The lower bound is `H(Y)>=H(Y|K)=H(Z)`.  Compatibility follows from
`a^r<=a` and monotonicity of binary entropy on `[1/2,1]`.  This stress shows
that neither softness, full support, all proper line laws, nor the iid open
core adds the missing interval-information lower bound.

These tensor fields are finite probability models, not claimed to be the
off-diagonal limits of one mixing `Z`-automorphism.  Their role is exact:
they falsify every proposed entropy or cut lemma which has forgotten that
graph-origin tag.

---

## 7. Thick intervals, entropy rates, and bilateral determinism

Let

```text
h=lim_(L->infinity)H_L/L,
h_lambda=lim_(L->infinity)H(lambda_L)/L.              (7.1)
```

Both limits exist by stationarity and subadditivity.  From (1.7),

```text
lim_L delta_L/L=rh-h_lambda.                          (7.2)
```

The projection of the joining process onto any `r-1` roles is the product
process, so its entropy rate is `(r-1)h`; entropy cannot decrease when the
last role is added.  Therefore

```text
(r-1)h<=h_lambda<=rh,
0<=lim_L delta_L/L<=h.                                (7.3)
```

In particular, on a zero-entropy factor,

```text
H_L=o(L),                 delta_L=o(L).               (7.4)
```

The constant defect `delta_1` can be carried by sublinear temporal memory
and reused at every translated interval.  There is no linear-rate
contradiction.

The tail statement is equally exact.  Translate the last role of a bad row
to time zero.  The other `r-1` length-`L` blocks then lie in the remote past
at distance tending to infinity.  Since their mutual information with the
present block tends to `delta_L`, data processing and reverse-martingale
convergence give

```text
I(alpha_[0,L); P_infinity^- )>=delta_L,               (7.5)
```

where

```text
P_infinity^-=
 intersection_(N>=1) sigma(alpha o T^n:n<=-N).        (7.6)
```

If `alpha` is a finite generator of a zero-entropy invertible process, then
this tail is the full generated sigma-algebra.  Indeed

```text
H(alpha_0 | alpha_n,n<=-N)=0                           (7.7)
```

for every `N`: apply the zero entropy-rate identity successively to the
finite string from `-N+1` through `0`.  The same argument for `T^(-1)` makes
the remote future tail full.  Thus a mixing zero-entropy finite-generator
system is bilaterally deterministic in precisely the sense which makes
(7.5) vacuous.  Mixing zero-entropy finite-generator transformations exist,
so tail triviality cannot be imported from mixing.

For an interior role, (1.10) also gives the collider identity

```text
I(remote-left roles;remote-right roles | present role)=delta_L,
I(remote-left roles;remote-right roles)=0.             (7.8)
```

This is the conditional-mutual-information form of the same top synergy;
no Markov property follows from the linear order.

---

## 8. Superlacunary sequence entropy is allowed by twofold mixing

The sparse nature of the chart cannot be converted into an ordinary
entropy-rate contradiction.  In fact twofold mixing alone constructs
almost-iid binary sum cubes.

### Lemma 8.1 (mixing sum-cube lemma)

Let `T` be mixing, let `alpha` be finite, and fix `epsilon>0`.  There are
arbitrarily rapidly growing positive integers `b_1<b_2<...` such that, for

```text
F_d={sum_(j=1)^d e_j b_j:e_j in {0,1}},               (8.1)
```

one has for every `d`

```text
H(join_(n in F_d)T^(-n)alpha)
 >=2^d(H(alpha)-epsilon).                              (8.2)
```

The growth may satisfy any prescribed recursive lower bounds, so the
numeric order may be made lexicographic and superlacunary.

#### Proof

Suppose `F_d` has been fixed and let `beta_d` be its joint finite
partition.  Mixing says that the finite joint law of
`beta_d` and `T^(-b)beta_d` tends to the product law as `b->infinity`.
Hence

```text
H(beta_d join T^(-b)beta_d)->2H(beta_d).               (8.3)
```

Choose `b_(d+1)` beyond the prescribed geometric threshold and with
entropy loss at most `eta_(d+1)`.  Iteration gives

```text
2^(-d)H(beta_d)
 >=H(alpha)-sum_(j=1)^d eta_j/2^j.                    (8.4)
```

Choose the errors so that the last sum is below `epsilon`.  QED.

Thus even a zero-KS-entropy mixing system has maximal finite-partition
entropy per selected point on a suitable superlacunary sum sequence.  In a
least order-`r` failure, the same induction with `r-1` translates and
mixing of order `r-1` is exactly Proposition 4.1.  The full `r`-th translate
is where the bad defect lives.

---

## 9. Bernoulli and Markov audits

For a Bernoulli process, every distinct-time coordinate row is product, so
`delta_L=0` once the length-`L` blocks are disjoint.  The ordered theorem is
then an equality with no charged cells.

For a primitive finite-state Markov chain, the transition matrix has a
uniform exponential contraction on the finite state simplex.  Consequently
the law of `r` fixed-length blocks separated by a gap `g` differs from the
product block law by at most `C_(r,L)theta^g`, `theta<1`.  Hence every
`delta_L` along a separated row tends to zero.  This proves multiple mixing
in that special quantitative class, but the uniform contraction is exactly
what ordinary measure-theoretic mixing does not provide for moving block
events.

The contrast is useful.  The interval argument is not losing an available
finite-state estimate; it reaches the point where one would need a mixing
rate or uniform mixing of moving coalition events, neither of which is part
of the conjecture.

---

## 10. Exact frontier and classification of the gap

The one-dimensional order supplies genuine information not present in an
unmarked `Z^d` array:

* arbitrary signed bad rows can be put in one order cone;
* their finite sum grids can be embedded lexicographically on the actual
  line with explicit empty gaps;
* every noncore cell is causally last on a bad coordinate line;
* the whole causal entropy loss and every interval boundary can be counted
  exactly.

What survives is not a boundary-estimation error.  It is the absence of an
independence theorem for the information carried by different crossing
lines.  Four possible closing assertions have now been separated.

1. **Add crossing-line mutual informations.**  False, even for the hard
   tensor field, by (6.4).
2. **Lower-bound the entropy of the full sparse grid by the iid value.**
   This is precisely unavailable at the first failed order; it would already
   rule out the bad `r`-slab law.  Minimality proves it only on the open
   `(r-1)`-ary core.
3. **Make the remote past/future tail trivial.**  False on finite-generator
   zero-entropy factors, where both tails are full.
4. **Replace sparse entropy by KS entropy.**  False by Lemma 8.1.

The hard tensor field attains the endpoint `delta_L=H_L`; the noisy tensor
field supplies full support and every proper line/open-core law at a fixed
soft defect.  Therefore a successful reopening must use an identity which
distinguishes a simultaneous all-depth grid coming from one actual sequence
of off-diagonal graphs from these tensor fields.  In particular it must
control a joint moving-source limit, not merely line marginals,
submodularity, interval cutwidth, or one-sided predictability.

This missing assertion is theorem-strength.  The ordered causal sandwich
is rigorous progress specific to `Z`, but it does not by itself descend the
least failed order.
