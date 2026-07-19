# Independent hostile audit of R-685

## Verdict

The two principal scoped results in
`common_shift_replication_r685.md` survive the audit:

1. after a finite row partition has been frozen, twofold mixing alone lets
   one choose any prescribed finite number of common translates whose joint
   table is arbitrarily close in total variation to an iid table;
2. grouping the roles into singletons and pairs gives an exact
   `ceil(r/2)`-stream redirection under the graph law and an asymptotically
   faithful redirection under independent streams.

The first result is legal only in the displayed triangular order below.  Its
Hoeffding bound uses the full finite-table extraction, not merely small
pairwise covariances.  The second result has a carrier radius which is
exactly half the diameter of a row-dependent Minkowski sum, rounded up; in
particular, every paired carrier escapes to infinity.

No source correction is required.  Three scope conventions are made
explicit in this audit: forbidden differences are imposed in both ordered
directions, the exact radius formula refers to the entire `R`-block packet
(and is only an upper bound for a smaller query set), and the surviving
graph streams are rooted copies of the common source.  None changes a claim
in the source report.

This verdict does not certify an order drop, a fixed proper-role reader, a
uniform mixing rate, or Rokhlin's conjecture.

## 1. Exact finite-table extraction

Let `alpha={A_1,...,A_h}` be a finite measurable partition and write

```text
alpha_q(x)=alpha(T^q x),
nu=(mu(A_1),...,mu(A_h)).
```

Fix `K`, positive numbers `eps_2,...,eps_K` with
`sum_(k=2)^K eps_k<eta`, a spacing floor `L`, and a finite set
`D subset Z`.  Set `q_1=0`.  Suppose `q_1,...,q_(k-1)` have been selected.
For a word `c=(c_1,...,c_(k-1))`, put

```text
C_c=intersection_(a<k) T^(-q_a) A_(c_a).
```

This is one fixed measurable set after the previous shifts have been
chosen.  For every `c,j`, twofold mixing gives

```text
mu(C_c intersect T^(-q)A_j)-mu(C_c)mu(A_j) -> 0
                                                        as q->+infinity. (1.1)
```

There are only finitely many pairs `(c,j)`.  Hence `q_k` can be selected so
large that

```text
(1/2) sum_(c,j)
 |mu(C_c intersect T^(-q_k)A_j)-mu(C_c)mu(A_j)|<eps_k. (1.2)
```

At the same time one excludes the finite set of candidates satisfying any
of

```text
|q-q_a|<=L,
q-q_a in D,
q_a-q in D                                  (a<k).    (1.3)
```

Thus the conclusion is valid for an arbitrary, not necessarily symmetric,
forbidden set when "differences avoid `D`" is read for both ordered
differences.

Let `lambda_k` be the joint table at the selected shifts.  With total
variation normalized as half the `l1` distance, (1.2) is exactly

```text
d_TV(lambda_k,lambda_(k-1) tensor nu)<eps_k.          (1.4)
```

Tensoring with a probability law preserves total variation, so

```text
d_TV(lambda_k,nu^(tensor k))
 <=d_TV(lambda_(k-1),nu^(tensor(k-1)))+eps_k.         (1.5)
```

Since `lambda_1=nu`, induction proves the asserted error `<eta`.  Null
atoms cause no division and no difficulty.  A finite list of partitions is
handled by their finite common refinement and data processing.  This proof
uses no joint-mixing theorem: at stage `k`, (1.1) is always a two-set
correlation, with the entire previously selected table bundled into the
single fixed set `C_c`.

### 1.1 Application to one bad row

For fixed sets `A_1,...,A_r` and one already selected row
`t_m=(t_(1,m),...,t_(r,m))`, define

```text
B_m=intersection_i T^(-t_(i,m))A_i,
alpha_m=join_i T^(-t_(i,m)){A_i,A_i^c}.              (1.6)
```

This is a finite partition even when the `A_i` are arbitrary measurable
sets and the times have mixed signs.  The bit `1_(B_m) o T^q` is a function
of `(alpha_m)_q`, and invariance gives

```text
E[1_(B_m) o T^q]=mu(B_m)=p_m                         (1.7)
```

for every integer `q`.  Applying the extraction to `alpha_m` therefore
copies the whole finite row table, not only its rectangle bit.

The order of choices is indispensable:

```text
K_j, eta_j, L_j and finite accuracy targets;
then one bad row m_j;
then its finite partition alpha_(m_j);
then q_(j,1),...,q_(j,K_j) recursively.              (1.8)
```

The correlation thresholds in (1.1) depend on `alpha_(m_j)` and on all
previous shifts.  Replacing `m_j` by a later row after the shifts have been
chosen invalidates (1.1).  Conversely, choosing a row-dependent collision
difference and then treating it as a freely selectable mixing shift is also
invalid.  The source report observes both restrictions.

For collision avoidance, freeze the row first and let `F_m` be the finite
set of differences between the finitely many physical addresses occurring
inside two row packets.  Taking `D=F_m union (-F_m)` in (1.3) is the precise
meaning of excluding cross-replica collisions; `D` must not be chosen after
the `q_a`.

## 2. Concentration: exact permitted strength

Let

```text
Z_a=1_(B_m) o T^(q_a),
A_K=K^(-1)sum_a Z_a,
E Z_a=p_m.
```

If the full joint bit law is within `eta` in total variation of `K` iid
Bernoulli(`p_m`) bits, every event changes probability by at most `eta`.
Hoeffding therefore gives, exactly,

```text
P(|A_K-p_m|>=u)<=2 exp(-2K u^2)+eta.                 (2.1)
```

If `sigma(p_m-p_*)>=delta`, the event
`sigma(A_K-p_*)<delta/2` is contained in
`{|A_K-p_m|>=delta/2}`.  This proves the exponent
`2 exp(-K delta^2/2)+eta` in the source.

If one retains only

```text
|Cov(Z_a,Z_b)|<=gamma                 (a!=b),         (2.2)
```

then direct expansion, with no independence assumption, gives

```text
Var(A_K)
 =K^(-2)[K p_m(1-p_m)+2 sum_(a<b)Cov(Z_a,Z_b)]
 <=p_m(1-p_m)/K+(K-1)gamma/K.                        (2.3)
```

Chebyshev and the same event containment give the factor `4/delta^2` in
the source.  For complex readers, expanding the squared modulus uses the
conjugate covariance

```text
E[(F_a-EF_a) conjugate(F_b-EF_b)],
```

and yields the same bound.

Pairwise independence does not imply (2.1).  Let `d>=2`,
`K=2^d-1`, choose `A` uniformly in `F_2^d`, and index signs by nonzero
`v in F_2^d`:

```text
Y_v=(-1)^(A dot v).                                  (2.4)
```

Every pair of distinct signs is independent and fair.  Nevertheless,

```text
K^(-1)sum_(v!=0)Y_v
 =1       if A=0,
 =-1/K    if A!=0.                                  (2.5)
```

Thus the event that the average exceeds `1/2` has probability
`1/(K+1)`, not an exponentially small probability.  Its variance is
exactly `1/K`.  This finite model confirms both that (2.3) has the right
universal scale and that the source correctly reserves Hoeffding for the
stronger finite-algebra extraction.

## 3. Exact load-two graph redirection

Fix a finite name partition `P`, a packet radius `R`, and let

```text
X_n=P o T^n,
W_i=(X_(t_(i,m)+u))_(|u|<=R).
```

Partition the roles into groups `G_1,...,G_s`, `|G_a|<=2`, and choose
`j_a in G_a`.  Define

```text
d_(i,m)=t_(i,m)-t_(j_a,m).
```

To state the graph identity without suppressing a root, define the
surviving graph stream by

```text
X^(a)_v=X_(t_(j_a,m)+v).                             (3.1)
```

Then replacing every role-`i` query at local offset `u` by a stream-`a`
query at `d_(i,m)+u` is pointwise exact, because

```text
X^(a)_(d_(i,m)+u)=X_(t_(i,m)+u).                     (3.2)
```

This identity is insensitive to signs and to the chronological order of
the roots.

Now replace the graph streams by `s` independent stationary copies of the
whole `P`-name process.  For a singleton group, its packet has exactly the
one-role packet law.  For a pair `{i,k}`, its two packet atoms `C,D` satisfy

```text
P(W_i=C,W_k=D)
 =mu(C_0 intersect T^(-(t_k-t_i))D_0)
 ->mu(C_0)mu(D_0),                                  (3.3)
```

because the finite block atoms `C_0,D_0` are fixed and
`|t_i-t_k|->infinity`.  Since the packet alphabet is finite, entrywise
convergence is total-variation convergence.  If `e_(a,m)` denotes the
group error, independence between surviving streams and the tensor
telescoping inequality give

```text
d_TV(tensor_a Law(group a), tensor_i Law(W_i))
 <=sum_a e_(a,m)->0.                                 (3.4)
```

Any deterministic or randomized fixed-packet transcript is a Markov
kernel of this table, so data processing preserves the estimate.  This is
the complete justification of the comparison assertion; it invokes
twofold mixing once for each paired stream and no higher-order mixing.

For `r=3`, one pair and one singleton use `s=2` streams.  For `r=4`, two
pairs use `s=2` streams.  The audit checker tests both cases on mixed-sign
rows and with either sign of the paired root difference.

The theorem does not say that the `s` graph streams are independent under
the original law.  It says that redirection there is pointwise exact, and
then compares a separate experiment having `s` independent streams to the
experiment having `r` independent streams.  Keeping these two assertions
separate prevents an illicit pairwise-to-joint-independence inference.

## 4. Optimal integer radius

Let `Q` be the finite common-shift catalogue.  Relative to a representative
root, the packet centers used by one group are

```text
O=Q+{d_i:i in G}.                                    (4.1)
```

For the entire `R`-block packet, the queried integer offsets are
`O+{-R,...,R}`.  An integer recentering `c` therefore has radius

```text
max_(o in O, |u|<=R)|o+u-c|
 =R+max_(o in O)|o-c|.                               (4.2)
```

For every nonempty finite `O subset Z`, if `a=min O`, `b=max O`,

```text
min_(c in Z) max_(o in O)|o-c|=ceil((b-a)/2).         (4.3)
```

The lower bound follows from
`b-a<=|b-c|+|c-a|`; either integer nearest the midpoint attains it.  Hence

```text
Rad_R(O)=R+ceil(diam(O)/2).                           (4.4)
```

For a singleton, `diam O=diam Q`.  For a pair, translate so its two root
offsets are `{0,d}`.  Direct extrema, valid for both signs of `d`, give

```text
diam(Q+{0,d})=diam Q+|d|.                            (4.5)
```

Thus the exact full-packet radii are

```text
singleton: R+ceil(diam Q/2),
pair:      R+ceil((diam Q+|d|)/2).                   (4.6)
```

If a protocol queries only a strict subset of the `R`-block, (4.6) is a
valid carrier bound but need not be its minimal radius.  The source defines
and transports the full block `B_R`, for which the equality is exact.

Because every paired row gap tends to infinity, (4.6) diverges even with
`Q={0}`.  If the extracted replicas have pairwise spacing tending to
infinity, `diam Q` also diverges.  Recentring removes neither term.  The
redirected object is therefore a moving proper-stream carrier and not a
fixed proper-role cylinder.

## 5. Combining pairing with finite replicas

The two constructions can be combined, but only with another explicit
triangular ledger.  At stage `j`:

1. fix `R`, finite `K_j`, and the desired final error;
2. choose `m_j` so far along the bad rows that every fixed-`R` paired-block
   error is, for example, `<eta_j/(2K_j)`;
3. freeze that row and all of its finite motif partitions;
4. choose the `K_j` outer common shifts recursively so their joint finite
   table has TV error `<eta_j/2`.

Tensor telescoping charges at most `K_j` times the within-pair error, so the
total comparison error is `<eta_j`.  This order is legal because the
within-pair mixing in step 2 concerns fixed name blocks, whereas the outer
extraction in step 4 is run only after the row-dependent motifs have been
frozen.  It still leaves the radius (4.6), now with the additional
`diam Q_j` term.

## 6. Adversarial conclusions and exact frontier

The following attacks fail for the stated reasons.

* **Negative or unordered times.**  Only differences occur in (3.2)--(4.6),
  and mixing is assumed as their absolute values tend to infinity.
* **Hidden joint mixing.**  The extraction bundles all old coordinates into
  one atom and applies twofold mixing to that atom and one new atom.  The
  pairing comparison applies twofold mixing inside each disjoint pair and
  tensors genuinely independent comparison streams.
* **Later-row substitution.**  It is explicitly forbidden by (1.8); none of
  the certified estimates survives such a substitution automatically.
* **Hoeffding from pairwise independence.**  The finite-field law (2.4)
  refutes it, and the source does not make it.
* **Fixed-reader conversion.**  Formula (4.6) proves radius escape.  A
  qualitative lower-order mixing hypothesis has no uniform estimate for
  observables whose support follows that radius.

The strongest certified statement is therefore precisely

```text
frozen finite row
  -> arbitrarily accurate finite iid-like aligned replicas;
fixed finite packet and pairwise-separated row
  -> exact graph pairing into ceil(r/2) moving streams
     and asymptotically faithful independent-stream comparison.          (6.1)
```

What is not proved is a mechanism converting (6.1) into a uniformly tight
proper-role reader carrying a nonzero defect.  Such a mechanism is the
first missing step; neither total-variation extraction, pairwise
concentration, graph redirection, nor optimal recentering supplies it.

## 7. Reproducibility

Run

```bash
python3 verify_r685_common_shift_replication.py
python3 verify_audit_r685_common_shift_replication.py
python3 -m py_compile verify_r685_common_shift_replication.py \
  verify_audit_r685_common_shift_replication.py
```

The independent checker uses exact rational arithmetic.  It verifies the
finite-table TV recursion, two-sided forbidden-difference selection,
pairwise-independent polynomial tails, TV transfer of event bounds,
pointwise redirection for signed `r=3,4` rows, tensor TV comparison for
paired Markov streams, and the exact parity-sensitive integer radius.
