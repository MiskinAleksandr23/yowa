# R-761: coercive anchored fusion and the germ-at-infinity obstruction

## 0. Verdict

The full-vector legal moment lemma isolated in R-760H and the anchored
fusion needed by R-758 are two different statements.  Even the strongest
tail-uniform form of the first one does not imply the second.

There is an exact coercive formulation of the difference.  Let

```text
R_n(p)=(Re K_1(pi_1p),...,Re K_n(pi_np)),            (0.1)
g_n=(Re G_1,...,Re G_n)                              (0.2)
```

on the depth-`n` R-730 legal prefix space.  The unanchored legal-moment
condition asks for laws whose barycentres of (0.1) approach (0.2).  Anchored
fusion additionally asks for a uniform moment bound for one proper
(coercive) function on every fixed natural-prefix space.  On a countable
discrete space this extra requirement is **equivalent** to uniform prefix
tightness.  Hence it is exactly the compactness input used by R-758, not a
convenient strengthening.

At finite depth the combined response-and-anchor problem has the dual
certificate

```text
c dot g_n-epsilon||c||_1-lambda dot C
 <=sup_(p legal)[c dot R_n(p)-lambda dot V_n(p)]     (0.3)
```

for every `c in R^n` and `lambda in R_+^n`.  Setting `lambda=0` recovers the
R-760H legal-moment/Farkas test.  The nonzero `lambda` tests are new: they
detect whether the desired response can be carried without escaping every
finite old-prefix set.

The separation is sharp on literal R-730 dominance geometry.  Fix
`B>2r-1`, use the marked row

```text
p_a(m)=aB^m,                                         (0.4)
```

and let legal prefixes be strictly increasing exponent sequences.  Every
such prefix satisfies the R-730 signed-gap dominance recursion.  Put

```text
H_d(m_1,...,m_d)=1_(min_i m_i>=d).                  (0.5)
```

The current scalar is nonnegative and invariant under every permutation of
the levels.  For every depth `n` and every imposed tail `H`, one legal point
beyond `H` has

```text
H_j(pi_jp)=1,                         1<=j<=n.      (0.6)
```

Thus the complete old/current response vector has **zero** legal moment
defect, uniformly in every cofinal tail.  Nevertheless any natural branch
has fixed first exponent `m_1`, so `H_d=0` for all `d>m_1`.  More strongly,
any laws with current means tending to one put asymptotically all their
first-prefix mass in `{m_1>=d}` and are maximally non-tight.

The same scalar has an exact finite-stage realization by the self-generated
binary majority conditional-square kernel in one Bernoulli shift.  Its label
and payload times move with the completed tuple, so this is a literal
one-`T` moving-reader stress, not the actual completed least-failure
R-425/R-749 endpoint.  It shows that same-`T` powers, a finite
self-generated label, positivity, level symmetry, R-730 dominance, and even
perfect full-vector legal moments still do not furnish the anchor.

For the **actual** R-749 arrays, neither direction of the anchored estimate
is proved.  The exact canonical-face dilution theorem rules out a decoder
which factors through a fixed prefix sigma-field.  It does not rule out a
whole-depth decoder evaluated on suffixes of a fixed physical index prefix.
Conversely, completed grouped positivity and ordinary cofinal convergence
do not control such suffixes.  Those registered statements see only the
per-depth germ at infinity and are invariant under the cutoff surgery (0.5),
whereas anchored fusion is not.

The remaining **branch/fusion route** therefore has two explicitly separate
clauses:

```text
LM-R749/R730:
  actual grouped response vector -> legal response barycentres;       OPEN

AF-R749/R730:
  those legal barycentres -> uniform coercive prefix moments
  (equivalently uniform natural-prefix tightness);                    OPEN

LM + AF + uniform current lower bound
  -> direct DER branch by R-758;                                     PROVED.
```

There is a weaker current-only route which should not be conflated with
this branch route.  If, at infinitely many depths, one can find just one
actual R-730-legal physical prefix `p_d` with

```text
Re K_d(p_d)>=c_0>0,                                  (0.7)
```

then one has the direct rowwise endpoint entrance of R-751/R-753; the
prefixes `p_d` need not be compatible across depths.  Thus uniform
tightness is not logically necessary for that route.  Section 4 below gives
an exact paired-dominance stress showing that even (0.7) does not follow
from the grouped limit, level symmetry, positivity, and R-730 legality.

No multiple-mixing theorem and no graph counterexample is claimed.

---

## 1. Unanchored legal moments versus anchored fusion

Let `(L_k)` be countable discrete legal prefix spaces with the natural
prefix maps.  Fix increasing selected depths; relabel them as `1,2,...` to
avoid irrelevant notation.  Let

```text
K_j:L_j->C,                 |K_j|<=M,               (1.1)
G_j in C,                   Re G_j>=c_*>0.          (1.2)
```

For `p in L_n` and `j<=n`, write

```text
R_(n,j)(p)=Re K_j(pi_jp),
R_n(p)=(R_(n,1)(p),...,R_(n,n)(p)),
g_n=(Re G_1,...,Re G_n).                            (1.3)
```

R-760H reduces the legality part to finding probability laws `mu_n` on
`L_n` such that, for some nonincreasing `epsilon_n->0`,

```text
max_(j<=n)|int R_(n,j)dmu_n-Re G_j|<=epsilon_n.     (1.4)
```

Equation (1.4) already gives the R-758 response-triangular estimate

```text
ell_j<=2epsilon_j->0.                               (1.5)
```

It does not say that `(mu_n)` has a countably additive projective cluster
point.  The missing property is uniform tightness of every fixed prefix
marginal.

### Proposition 1.1 (coercive characterization of prefix tightness)

For probability laws `(mu_n)` on the countable prefix system, the following
are equivalent.

1. For every fixed `k`, the family
   `((pi_k)_*mu_n)_(n>=k)` is uniformly tight on `L_k`.
2. For every fixed `k`, there are a function

   ```text
   V_k:L_k->[0,infinity),                           (1.6)
   ```

   whose sublevel sets are finite, and a constant `C_k<infinity`, such that

   ```text
   sup_(n>=k)int V_k(pi_kp)dmu_n(p)<=C_k.           (1.7)
   ```

#### Proof

Condition 2 implies Condition 1 by Markov's inequality: for `A>0`, the
finite set `{V_k<=A}` carries mass at least `1-C_k/A` for every `n`.

Conversely, assume uniform tightness.  Choose nested finite sets
`F_s subset L_k`, enlarged to contain the first `s` points of one fixed
enumeration, such that

```text
sup_(n>=k)mu_n{pi_kp notin F_s}<=2^(-s),            (1.8)
```

and `union_s F_s=L_k`.  Let `V_k(x)` be the least `s` with `x in F_s`.
Its sublevel sets are finite and the tail-sum formula gives

```text
sup_n int V_k d(pi_k)_*mu_n
 <=1+sum_(s>=1)2^(-s)<infinity.                    (1.9)
```

This proves the equivalence.  QED.

### Corollary 1.2 (coercive response fusion)

If (1.4) and (1.7) hold for the same legal laws, then one legal natural
branch has uniformly positive endpoint response along an infinite
subsequence.

#### Proof

Proposition 1.1 gives the uniform prefix tightness required by R-758.
Equation (1.5) gives its one-sided response-triangular hypothesis, while
(1.2)--(1.4) give a uniform current lower bound eventually.  R-758 then
constructs a compatible countably additive branch law and a positive-measure
limsup response event.  QED.

Thus adding coercive prefix moments to the R-760H moment compiler closes the
entire **branch-based** direct fusion gate.  It does not merely make that
proof cleaner.  A current-only rowwise DER construction may bypass this
compactness package.

---

## 2. The exact finite-dimensional anchor dual

Fix one depth `n`.  Choose proper functions `V_k:L_k->[0,infinity)` and
bounds `C_k`, `1<=k<=n`, and put

```text
W_n(p)=(V_1(pi_1p),...,V_n(pi_np)).                 (2.1)
```

We seek a law `mu` on `L_n` satisfying

```text
|int R_(n,j)dmu-g_(n,j)|<=epsilon,       j<=n,     (2.2)
int V_k(pi_kp)dmu<=C_k,                  k<=n.     (2.3)
```

### Lemma 2.1 (response-and-anchor Farkas criterion)

The closure of the feasible barycentres in (2.2)--(2.3) is nonempty if and
only if, for every `c in R^n` and `lambda in R_+^n`,

```text
c dot g_n-epsilon||c||_1-lambda dot C
 <=sup_(p in L_n)
      [c dot R_n(p)-lambda dot W_n(p)].             (2.4)
```

When `V_n` is proper and the cost inequality has an arbitrarily small
slack, closure may be removed.  Finite laws with at most `2n+1` support
points approximate every feasible response-and-cost vector.

#### Proof

If `mu` is feasible, then

```text
int c dot R_n dmu>=c dot g_n-epsilon||c||_1,
-int lambda dot W_n dmu>=-lambda dot C.             (2.5)
```

Add the inequalities and bound the integral by the pointwise supremum to
obtain (2.4).

Conversely, consider the closed convex hull of

```text
{(R_n(p),W_n(p)):p in L_n}.                         (2.6)
```

and the response box times the lower cost orthant

```text
product_j[g_(n,j)-epsilon,g_(n,j)+epsilon]
 times product_k(-infinity,C_k].                   (2.7)
```

If they are disjoint, finite-dimensional separation has coefficient
`-lambda_k<=0` in every cost coordinate; otherwise the infimum on the
unbounded lower orthant is `-infinity`.  The strict separating inequality is
exactly the strict reverse of (2.4).  Properness of `V_n` makes bounded-cost
families tight on the countable space, so a weak limit loses no probability
mass; Fatou preserves the cost upper bound and boundedness preserves the
response means.  Finally Caratheodory in `R^(2n)` gives the stated
`2n+1` support bound up to arbitrary slack.  QED.

The special case `lambda=0` is precisely the unanchored Farkas test of
R-760H.  A proof of `LM-R749/R730` rules out only these separators.  A proof
of anchored fusion must additionally rule out every separator with a
nonzero coercive penalty.

It is useful to package the missing tests as

```text
D_n(epsilon,V,C)
 =sup_(||c||_1+||lambda||_1<=1, lambda>=0)
  [c dot g_n-epsilon||c||_1-lambda dot C
   -sup_(p in L_n)(c dot R_n(p)-lambda dot W_n(p))]_+ .  (2.8)
```

Then `D_n=0` is the exact closed convex feasibility condition at depth `n`.
The unanchored legal defect is only the slice `lambda=0`.

---

## 3. A symmetric R-730 dominance stress with perfect legal moments

Fix `r>=3` and an integer

```text
B>2r-1.                                             (3.1)
```

Use the literal marked row

```text
p_a(m)=aB^m,                 0<=a<r.                (3.2)
```

It is pairwise separated.  Let `L_d` consist of the strictly increasing
natural exponent tuples

```text
m_1<...<m_d.                                        (3.3)
```

### Lemma 3.1 (every increasing exponent tuple is R-730 dominant)

For the row (3.2), every tuple (3.3) satisfies the R-730 interclass
signed-gap dominance inequality.  Every exact depth-`d` word gap has
multiplicity at most `r^d`.

#### Proof

At exponent `m`, an oriented digit edge has gap

```text
Delta_(a,b)(m)=(b-a)B^m.                            (3.4)
```

The persistent gap classes are indexed by `b-a`.  Two distinct classes at
level `j` differ by at least `B^(m_j)`.  The complete spread of all earlier
signed word gaps is at most

```text
2(r-1)sum_(i<j)B^(m_i)
 <[2(r-1)/(B-1)]B^(m_j)
 <B^(m_j),                                          (3.5)
```

which is the required dominance.

Balanced base-`B` uniqueness recovers every digit-difference vector
`delta_i=v_i-u_i` from its integer sum.  For a fixed vector the number of
ordered role pairs is

```text
product_i(r-|delta_i|)<=r^d.                        (3.6)
```

This proves the multiplicity bound.  QED.

Define the binary, level-symmetric response

```text
H_d(m_1,...,m_d)=1_(min_(i<=d)m_i>=d).              (3.7)
```

On the legal increasing tuples this is simply `1_(m_1>=d)`, but (3.7)
exhibits the symmetry of the current scalar before the natural prefix is
taken.  It is the diagonal of the rank-one PSD kernel

```text
Q_d(x,y)=H_d(x)H_d(y).                              (3.8)
```

Take `G_j=1` for every `j`.

### Proposition 3.2 (zero LM defect, maximal AF defect)

For every `n` and every tail threshold `H`,

```text
g_n=(1,...,1)
 in R_n(L_n(H)),                                    (3.9)
```

where `L_n(H)` denotes legal tuples with every exponent at least `H`.
Consequently the complete full-vector legal moment defect is zero, even
uniformly over all cofinal tails.

On the other hand:

1. every infinite natural branch has `H_d=0` for all sufficiently large
   `d`;
2. if probability laws `mu_n` satisfy

   ```text
   int H_n dmu_n>=1-epsilon_n,
   epsilon_n->0,                                   (3.10)
   ```

   then their first-prefix marginals are not uniformly tight;
3. for every proper `V_1:N->[0,infinity)` and every fixed `C`, the
   response-and-anchor dual (2.4) has a strict separator for all sufficiently
   large `n`.

#### Proof

Choose

```text
m_1>=max(H,n),
m_(i+1)>m_i.                                        (3.11)
```

For every `j<=n`, the first `j` entries have minimum `m_1>=n>=j`, so
`H_j(pi_jm)=1`.  This proves (3.9).

Along an infinite branch, `m_1` is one fixed natural number.  Equation
(3.7) vanishes once `d>m_1`.  Also (3.10) is exactly

```text
mu_n{m_1>=n}>=1-epsilon_n.                          (3.12)
```

For every finite first-prefix set `F`, the right side of (3.12) lies outside
`F` for all `n>max F`; hence `limsup_n mu_n(F)<=limsup epsilon_n=0`.

Finally put

```text
A_n=inf{V_1(m):m>=n}.                               (3.13)
```

Properness gives `A_n->infinity`.  In (2.4), take `c` supported only on the
current coordinate with value one, take only `lambda_1=1/A_n`, and set all
other penalty coefficients to zero.  Pointwise,

```text
H_n(p)-V_1(m_1)/A_n<=0:                             (3.14)
```

if `m_1>=n` both terms are at most `1-1`, while if `m_1<n` the first term is
zero.  The left side of (2.4), with current error `epsilon_n` and cost bound
`C`, is

```text
1-epsilon_n-C/A_n>0                                (3.15)
```

eventually.  Equations (3.14)--(3.15) give a strict coercive separator.
QED.

This example is stronger than separate current-depth positivity.  At every
stage one legal point realizes the entire old/current target vector exactly.
What fails is only anchoring that point in a uniformly tight old-prefix
region.

---

## 4. The weaker current-only gate and an exact order-indicator firewall

The preceding stress grants perfect legal current means and destroys only
their anchoring.  The current-only route asks less:

```text
CLM-R749/R730:
limsup_d sup_(p in L_d) Re K_d(p)>0.                 (4.1)
```

Here `K_d` must be the actual finite R-749 physical scalar and `L_d` the
actual paired R-730 legal set.  A positive legal law at depth `d` selects a
point with the same lower bound.  In the direct rowwise formulation of
R-751/R-753, different depths may use different legal points; compatibility
is needed only by the stronger branch/fusion route.

Grouped positivity plus level symmetry does not prove (4.1), even on exact
base-`B` paired dominance geometry.  Write the old arity as `r=s+1`, so the
anchor-normalized row has remote roles `1<=i<=s`, with `s>=2`.  Use the old
row (3.2) and form one deleted two-star digit from a pair `(a,b)`:

```text
q_(0,i)(a,b)=iB^a,
q_(1,i)(a,b)=iB^b,                 1<=i<=s.         (4.2)
```

The common anchor role `p_0=0` has been deleted, exactly as in R-425; hence
(4.2) has no duplicated zero role.

For `d>=2`, define the paired order indicator

```text
O_d((a_1,b_1),...,(a_d,b_d))
 =product_(i!=j)1_(a_i<b_j).                        (4.3)
```

The empty depth-one product is one.

### Lemma 4.1 (grouped one, legal zero)

The scalar (4.3) is nonnegative and invariant under every simultaneous
permutation of its paired levels.  Its ordered grouped limit is one:

```text
lim_(a_1)...lim_(a_d)lim_(b_1)...lim_(b_d)O_d=1.   (4.4)
```

But every depth-`d>=2` prefix satisfying the exact R-730 interclass
dominance recursion for (4.2) has

```text
O_d=0.                                              (4.5)
```

#### Proof

Permutation invariance is immediate because (4.3) contains every ordered
pair of distinct level labels.  After all `a_i` have been fixed, sending
the finitely many `b_j` cofinally makes every inequality `a_i<b_j` true,
which proves (4.4) in the declared grouped order.

Now let level `j` follow level `i` in an R-730-legal physical prefix.  At
level `j`, compare the zero digit-gap class with the within-first-arm edge
`q_(0,2)-q_(0,1)=B^(a_j)`.  They are distinct persistent classes, so R-730
dominance gives

```text
B^(a_j)>Spread_(j-1).                               (4.6)
```

The previous spread contains the two level-`i` gaps
`+(s-1)B^(b_i)` and `-(s-1)B^(b_i)`.  Hence

```text
Spread_(j-1)>=2(s-1)B^(b_i),
a_j>b_i.                                            (4.7)
```

The factor `1_(a_j<b_i)` occurs in (4.3), so it vanishes.  Already the
pair `i=1,j=2` proves (4.5).  Repeating the comparison with the
within-second-arm edge also gives `b_j>a_i`; it is not needed for the zero
conclusion.  QED.

The phrase “rank-one PSD” must be scoped.  As a bare nonnegative scalar,
`O_d` is the diagonal of the artificial configuration kernel

```text
Q_d(p,p')=O_d(p)O_d(p').                            (4.8)
```

This is a rank-one PSD kernel on the **index configurations**.  It is not a
protected R-519 arm Gram, does not identify a common graph anchor, and does
not give the actual R-749 conditional-square provenance.  Lemma 4.1 shows
that bare Hermitian/PSD typing cannot exclude the order firewall.

For `d=2`, (4.3) is the especially transparent array

```text
O_2=1_(a_2<b_1)1_(a_1<b_2).                        (4.9)
```

It has grouped limit one and is invariant under swapping the two paired
levels, while (4.7) makes its first factor zero on every legal physical
pair.  Thus the current-coordinate legal moment defect may be maximal even
when the grouped scalar has no sign cancellation at all.

---

## 5. Literal one-`T` majority realizations of the two firewalls

The stress above can be inserted into the exact binary majority
conditional-square kernel.  This records how much same-`T` structure it
already has and, equally importantly, where it stops short of the actual
R-749 endpoint.

Let `T` be the two-sided Bernoulli shift with an odd number `N` of
independent sign tracks.  At integer time `t`, put

```text
S_t=sum_(w<=N)X_(w,t),
v_t=N^(-1/2)S_t,
L_t=sign(S_t),
P_t=E(.|sigma(L_t)).                                (5.1)
```

Permutation symmetry gives

```text
e_N(t,s)
 :=||P_tv_s||_2^2
   -N^(-1)sum_w||P_tX_(w,s)||_2^2
 =gamma_N 1_(t=s),                                  (5.2)

gamma_N=(E|S_0|)^2/N-(E|S_0|)^2/N^2>0.             (5.3)
```

For a depth tuple `m`, use the symmetric additive main-word time

```text
t_d(m)=sum_(i<=d)B^(m_i).                           (5.4)
```

and put

```text
s_d(m)=t_d(m)             if H_d(m)=1,
s_d(m)=t_d(m)+1           if H_d(m)=0.              (5.5)
```

Then all variables are powers of one transformation and

```text
e_N(t_d(m),s_d(m))=gamma_N H_d(m).                  (5.6)
```

The label is binary, self-generated from the current payload block, the
deleted response is positive, and both the time (5.4) and the cutoff (3.7)
are invariant under level permutations.  Together with Lemma 3.1 this gives
literal same-`T` powers on an R-730-dominant main-word geometry.

The scope firewall is material.  The auxiliary choice (5.5) depends on the
completed depth tuple.  It has not been derived from the fixed
R-425/R-749 constant-history catalogue of a least-failure graph cluster, and
off the positive set the `+1` payload is not claimed to be a collision-free
proper-face endpoint.  The Bernoulli shift mixes of every finite order.
Thus the displayed identity is an exact moving-reader implication stress,
not an actual
R-749 countermodel and not a counterexample to multiple mixing.

The order scalar `O_d` has the same literal realization: keep the additive
time `t_d=sum_i B^(a_i)` (or any injective symmetric coding of the completed
paired tuple), use the same time for the payload when `O_d=1`, and a distinct
time when `O_d=0`.  Equation (5.2) then gives `gamma_NO_d`.  Again the rule
choosing the second time depends on the completed tuple.  It proves that
literal same-`T` powers and a binary self-generated conditional square do
not, as soft properties, rule out Lemma 4.1; it does not identify that
indicator with the actual R-749 history.

---

## 6. The germ-at-infinity no-go and the actual-origin audit

The obstruction has a formulation independent of the particular majority
realization.  Ordinary completed limits determine each fixed-depth array
only through its cofinal germ.  The two symmetric arrays

```text
K_d^const(m)=1,
K_d^esc(m)=1_(min_i m_i>=d)                         (6.1)
```

agree on the cofinal tail `{min_i m_i>=d}`.  Therefore, at every fixed
depth, they have the same:

- ordered cofinal limit;
- arbitrarily late finite rectangle means;
- tail-uniform legal full-vector target, after choosing all old levels
  beyond the current depth;
- nonnegativity, boundedness, rank-one PSD realization, and current-level
  permutation symmetry.

The constant family has trivial anchored fusion.  The escape family has no
positive branch and violates every coercive anchor by Proposition 3.2.
Consequently no implication invariant under independent depthwise cofinal
surgery can prove `AF-R749/R730`.

This applies exactly to the presently registered **per-depth tail data**.
It is not a claim that the actual R-749 endpoint arrays may be surgically
modified while preserving their complete graph provenance.  Rather, it
identifies the additional kind of origin identity a proof must find: a
cross-depth statement which sees fixed early physical indices and is not
determined by the completed germ.

The two exact R-749 facts do not currently provide that statement.

1. The completed label satisfies

   ```text
   ||E(v_d|L_d)||_2^2>=c_0.                         (6.2)
   ```

   It is chosen after the whole depth is completed.  Equation (6.2) gives
   no lower bound after conditioning the finite endpoint array to suffixes
   of one previously frozen physical index prefix.
2. If a decoder factors through the canonical depth-`k` hierarchy face,

   ```text
   ||E(v_d|A_(k,d))||_2^2
    =r^(-(d-k))||q||_2^2.                           (6.3)
   ```

   This rules out a **prefix-measurable decoder**.  Anchored fusion does not
   ask that the moving whole-depth decoder be prefix measurable; it asks
   whether its endpoint scalar stays positive on legal suffix laws after a
   fixed **index prefix**.  The two notions cannot be identified without a
   new provenance theorem.

Thus (6.3) neither proves nor disproves the anchored finite-prefix estimate.
Using it as an impossibility theorem for `AF` would be a category error;
using (6.2) as a positive conditional-suffix theorem would reverse the
order of the completed and physical quantifiers.

---

## 7. The minimal remaining origin lemmas

The legality and anchoring tasks should remain separately named.

### `LM-R749/R730` (legal moment transport, open)

For the actual same-`T` R-749 arrays, construct legal laws `mu_n` such that

```text
max_(j<=n)
 |int Re(K_j o pi_j)dmu_n-Re G_j|<=epsilon_n,
epsilon_n->0.                                       (7.1)
```

Equivalently, rule out all unpenalized (`lambda=0`) asymptotic Farkas
separators on the actual dominance-legal sets.

### `AF-R749/R730` (anchored/coercive fusion, open)

Choose the laws in (7.1) so that, for every fixed prefix length `k`, there
are a proper `V_k` and `C_k<infinity` with

```text
sup_(n>=k)int V_k(pi_kp)dmu_n(p)<=C_k.              (7.2)
```

Equivalently, rule out the cost-penalized separators (2.4), or prove uniform
natural-prefix tightness directly.

A stronger operational version is a summable conditional compiler: after a
finite old-prefix law and all old response scalars have been frozen, extend
that same law to a later legal depth with summable prefix defect, preserve
the old means up to summable one-sided loss, and retain a uniform current
mean.  Iterating such kernels gives (7.1)--(7.2).  No registered ordinary
WOT, hierarchy-face, or completed-label estimate supplies this compiler.

Conditional on both lemmas, Corollary 1.2 and R-758 give direct DER.  The
stress of Section 3 proves that `LM`, even with zero error uniformly over
all tails, cannot replace `AF`.  The actual R-749 provenance could still
force `AF`; establishing that would be new origin information and is the
remaining task.

For the weaker rowwise route, the separate minimal lemma is

### `CLM-R749/R730` (current legal moment, open)

For infinitely many depths, prove

```text
sup_(p in L_d^actual) Re K_d(p)>=c_0>0,             (7.3)
```

with every retained polarized summand realized on the same unweighted
proper-face row.  Lemma 4.1 shows that grouped iterated convergence,
level symmetry, nonnegativity and a bare PSD kernel do not imply (7.3).
This current-only lemma bypasses `AF`; it does not by itself close the later
protected pair-entry/rematching gates.

### Proposition 7.1 (a compact future-reader envelope would prove CLM)

At a fixed completed depth `d`, expose the coupled R-425 levels in their
physical order.  For the `j`-th exposure, let `F_(d,j)^L,F_(d,j)^R` be the
normalized two-arm readers generated by every legal future suffix of the
retained R-749 polarization.  Assume these reader families are relatively
compact in `L2`, and that the actual endpoint exposure has finite total
coefficient variation `C_d`.

Then one may choose an R-730-legal depth-`d` tuple for which the physical
scalar differs from its grouped scalar by less than any prescribed
`eta>0`.  In particular, if `G_d>=c_*`, choosing `eta<c_*/2` gives (7.3) at
that depth.

#### Proof

Assume here the typed prefix-before-suffix exposure ledger: its total
grouped-to-physical defect is bounded by the sum of the following WOT
pairings.  This is an actual exposure hypothesis, not a formal path through
unregistered adjacent swaps.

For each fixed frozen cylinder test `h`, ordinary R-425 convergence says

```text
<Q_mh-Qh,psi>->0                                    (7.4)
```

for every fixed reader `psi`.  Uniform boundedness and a finite net of a
relatively compact reader family upgrade (7.4) to

```text
sup_(psi in F_(d,j)^sharp)|<Q_mh-Qh,psi>|->0,
sharp in {L,R}.                                     (7.5)
```

There are only finitely many frozen cylinder tests and finitely many
physical exposures at this fixed depth.  Allocate error
`eta/(C_d d)` to each arm/exposure.  Choose the next coupled index beyond
both the finite R-730 dominance threshold imposed by the old prefix and the
uniform threshold in (7.5).  Recursive choice gives one legal tuple, and
the polarized triangle inequality makes the total scalar loss at most
`eta`.  QED.

A common finite-dimensional ambient feature space for all suffix readers is
a stronger sufficient hypothesis for the compactness in Proposition 7.1.
The actual R-749 fact `rank(P_d)<=m` is not such a hypothesis: the rank-`m`
spaces may rotate with the suffix, as the orthogonal Bernoulli majority
readers do.  Conditional-square Hermitian positivity is also insufficient
by Lemma 4.1 and the majority realization.

The weaker response-weighted alternative is the R-749 chronology seminorm:
control, on one legal tuple, both the flat direction
`||(A^int-A^grp)e_N||_2` and the normalized Hilbert--Schmidt direction
`N^(-1/2)||A^int-A^grp||_HS` on both arms.  Its polarization estimate also
implies (7.3), and it excludes the synchronized order-indicator stress.
Deriving either that seminorm or the compact reader envelope from actual
same-`T` provenance is open.

---

## 8. Final ledger

```text
uniform prefix tightness
 <-> one uniformly integrable proper cost at every fixed prefix; PROVED

legal response moments + uniform coercive prefix moments
 -> tight response-triangular laws -> direct DER;                PROVED

unpenalized legal Farkas tests
 -> cost-penalized anchored Farkas tests;                         FALSE
                                                on exact dominance stress

tail-uniform zero full-vector LM defect
 -> compatible positive natural branch;                          FALSE
                                                on exact dominance stress

same-T powers + binary self-generated majority + level symmetry
+ R-730 dominance + perfect legal moments
 -> anchored fusion;                                             FALSE
                                                as a soft implication

actual R-749/R-730 origin
 -> LM-R749/R730;                                                 OPEN

actual R-749/R-730 origin
 -> AF-R749/R730;                                                 OPEN

actual LM + AF
 -> direct DER and the downstream contradiction route;           PROVED.

actual current legal scalar CLM
 -> rowwise DER entrance without prefix fusion;                   SUFFICIENT
                                                        (later gates remain)

grouped positivity + level symmetry + bare PSD + exact paired dominance
 -> current legal scalar CLM;                                     FALSE
                                                   as a soft implication

compact actual future-reader envelope
 -> current legal scalar CLM;                                     PROVED
                                                   conditionally
```

The dominance/majority stress is not identified with the completed
least-failure endpoint.  No full theorem and no dynamical counterexample is
claimed.
