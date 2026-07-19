# R-267 — Rooted hashing and the variable-coordinate reverse square

## 0. Scope and exact outcome

Let

```text
lambda(dx,dy)=mu(dx)kappa_x(dy)=nu(dy)K_y(dx)          (0.1)
```

be a joining of an anchor `x` and a remote coalition `y`.  In the
multiple-mixing application `Y=X^s`, `nu=mu^s`, and `lambda` is an
off-diagonal cluster joining.  Its reverse anchor square is

```text
theta(dx,dx')=int_Y K_y(dx)K_y(dx')dnu(y).             (0.2)
```

This note tests randomized partitions, collision sampling, balanced bins,
first-success amplification, Poissonization, min-hash, and exchangeable
selectors as possible ways of retaining the reverse square in an
**unweighted ordinary two-coordinate graph law**.  The exact results are:

1. There is a rate-free, rejection-free rooted collision algorithm.  From
   `q` iid copies `(X_i,Y_i)` of `lambda`, keep `X_1` and take the anchor
   of the first later copy whose `Y` lies in the same atom of a fixed
   finite partition.  Its law is within total variation

   ```text
   delta_(P,q)=sum_B nu(B)(1-nu(B))^(q-1)<=|P|/q       (0.3)
   ```

   of the finite-partition reverse square.  It works for arbitrarily
   uneven atoms, rare posterior classes, and nonatomic conditional laws.
   Refining the partition and only then sending `q` to infinity recovers
   (0.2) with full positive coefficient.  Moreover, pair consecutive
   candidates inside every hash bin and fix the odd leftover.  This is a
   measure-preserving involution of the iid candidate array, and its root
   anchor projection has the same error bound and exact `mu` marginals.
2. Any finite independent power `lambda^q` of an off-diagonal cluster is
   itself obtainable as a fully pairwise-separated off-diagonal cluster.
   The construction fixes one graph row, translates `q` copies of that
   row successively, and invokes only twofold mixing at each finite step.
   No weak-mixing hypothesis on the joining system `(X times Y,lambda)` is
   needed.
3. Combining 1 and 2 realizes `theta` as an ordinary weak limit of
   **coordinate-selector factors** of fully separated graph clouds.  The
   first anchor may be fixed and the second selected from finitely many far
   anchors.  Uniformly averaging the involutive pairing over all roots gives
   exact `mu` marginals at every physical stage and convergence on all
   measurable rectangles.  There are no density weights, acceptance
   conditioning, Cesaro averages, or infinite-complexity operations at a
   fixed graph stage.
4. The selector is nevertheless value-dependent.  It is a piecewise orbit
   map, not a fixed power of `T`, and its graph is not an ordinary
   two-coordinate off-diagonal joining.  Every selector independent of the
   cloud values gives a convex combination of fixed anchor-pair graphs;
   twofold mixing sends every such combination uniformly to `mu^2`, even
   if the number of candidate pairs grows.  Noisy parity shows sharply that
   the entire reverse-square coefficient is created by the stopping rule:
   every fixed pair has correlation zero, whereas the first matching pair
   has limiting correlation `rho^2`.
5. Unrooted collision sampling has the wrong bin weights `p_B^2`; repeated
   trials only amplify acceptance and do not repair this size bias.
   Rooting changes the weights to `p_B`, but precisely by making the chosen
   coordinate depend on the coalition values.  Random hashing adds an
   explicit false-match product term.  Poissonization, min-hash, balanced
   bins, and exchangeable matching move between these same two alternatives
   and do not produce a fixed-power graph.

Thus hashing supplies a stronger origin-sensitive approximation than the
weighted formula in R-258, but it stops at a sharply identified distinction:

```text
fixed far coordinate  versus  far coordinate chosen from remote data.   (0.4)
```

The latter distinction cannot be erased by symmetrization alone.

All graph times below are signed; only absolute pairwise differences enter.

## 1. Finite posterior squares

Let `P={B_1,...,B_M}` be a finite measurable partition of `Y`; discard
null atoms and put

```text
p_b=nu(B_b),
m_b(A)=lambda(A times B_b),
sigma_b=m_b/p_b.                                      (1.1)
```

Thus `sigma_b` is the anchor law conditioned on `Y in B_b` and

```text
sum_b p_b sigma_b=mu.                                 (1.2)
```

The reverse square conditioned only on `P` is

```text
theta_P=sum_b p_b sigma_b tensor sigma_b
       =sum_b p_b^(-1)m_b tensor m_b.                 (1.3)
```

If `C^*f(y)=int f(x)K_y(dx)`, then for bounded `f,g`,

```text
theta_P(f tensor g)
 =sum_b [int_(B_b) C^*f dnu][int_(B_b) C^*g dnu]/p_b
 =int E(C^*f|P) E(C^*g|P)dnu.                        (1.4)
```

Choose an increasing sequence `(P_l)` generating the completed sigma-field
of `Y`; in the graph application its atoms are chosen from the countable
algebra of finite unions of coalition rectangles.  Martingale convergence
gives

```text
theta_(P_l)(f tensor g) -> int C^*f C^*g dnu
                         =theta(f tensor g).          (1.5)
```

Using a countable determining algebra on a standard probability space,
(1.5) yields ordinary weak convergence `theta_(P_l)->theta`.  It does not
assume atoms, densities, entropy, or a quantitative convergence rate.

If `lambda` is nonproduct, there is a bounded real centered `f` with

```text
c=||C^*f||_2^2>0.                                    (1.6)
```

Indeed truncate any centered witness and recenter it.  Then
`theta_(P_l)(f tensor f)` increases to `c`.

## 2. The rooted first-hit lemma

Take iid candidates

```text
(X_i,Y_i), 1<=i<=q,      with joint law lambda^q.      (2.1)
```

Write `b(y)` for the atom label of `P`.  Keep the root `I=1` and define

```text
J=min{j in {2,...,q}: b(Y_j)=b(Y_1)}                  (2.2)
```

when the set is nonempty; on failure set `J=2`.  This is a deterministic,
rejection-free rule on the whole sample.  A second, involutive fallback is
given after the lemma.

### Lemma 2.1 (exact selected-anchor law)

Let `L_(P,q)=Law(X_1,X_J)`.  For `p_b<1` put

```text
tau_b=(mu-p_b sigma_b)/(1-p_b),                       (2.3)
```

the anchor law conditional on `Y notin B_b`.  Terms with `p_b=1` below
have zero failure coefficient.  Then

```text
L_(P,q)
 =sum_b p_b[1-(1-p_b)^(q-1)] sigma_b tensor sigma_b
  +sum_b p_b(1-p_b)^(q-1) sigma_b tensor tau_b,       (2.4)

L_(P,q)-theta_P
 =sum_b p_b(1-p_b)^(q-1)
       sigma_b tensor (tau_b-sigma_b).                (2.5)
```

Consequently, if total variation distance is normalized as a supremum
over measurable events,

```text
d_TV(L_(P,q),theta_P)<=delta_(P,q),
delta_(P,q)=sum_b p_b(1-p_b)^(q-1)<=M/q.              (2.6)
```

For every bounded `F`,

```text
|L_(P,q)(F)-theta_P(F)|
 <=2||F||_infinity delta_(P,q).                       (2.7)
```

If all atoms are balanced, `p_b=1/M`, then

```text
delta_(P,q)=(1-1/M)^(q-1).                            (2.8)
```

#### Proof

Condition on `Y_1 in B_b`.  The root anchor has law `sigma_b`.  A later
candidate hits `B_b` with probability `p_b`, independently at every trial,
so the probability of a hit by time `q` is
`1-(1-p_b)^(q-1)`.  Conditional on the first hit occurring, the complete
hit pair `(X_J,Y_J)` has law `lambda(.|Y in B_b)`, independently of the
root; its anchor therefore has law `sigma_b`.  On failure every later
candidate, and in particular the fallback candidate 2, is conditioned on
`Y notin B_b`, giving `tau_b`.  This proves (2.4), and subtracting (1.3)
gives (2.5).

The positive and negative parts of each difference in (2.5) have total
mass at most its coefficient, proving (2.6)--(2.7).  Finally

```text
p(1-p)^(q-1)<=1/q,       0<=p<=1,                     (2.9)
```

because the maximum is at `p=1/q`.  Summing (2.9) proves the last bound in
(2.6); direct substitution gives (2.8).  QED.

### Corollary 2.2 (full coefficient, rate-free)

With `f,c` as in (1.6), choose `l` so that

```text
theta_(P_l)(f tensor f)>=3c/4.                        (2.10)
```

Then choose finite `q` after `P_l` so that

```text
2||f||_infinity^2 delta_(P_l,q)<=c/4.                 (2.11)
```

The unweighted selected law satisfies

```text
int f(x)f(x')dL_(P_l,q)>=c/2.                         (2.12)
```

No lower bound on the least atom mass is used.  A rare class may fail to
find a match with high conditional probability, but its contribution to
the unconditional error is weighted by its own mass; (2.6) controls all
classes at once.

### Lemma 2.3 (rejection-free involutive symmetrization)

For a realized label vector `(b(Y_1),...,b(Y_q))`, list the indices in each
bin in increasing order.  In each list transpose the first two indices,
the next two, and so on, fixing the last index if the list has odd size.
Call the resulting permutation `pi_Y` and define on the complete candidate
array

```text
R_(P,q)((X_i,Y_i)_(i<=q))
   =((X_(pi_Y(i)),Y_(pi_Y(i))))_(i<=q).               (2.13)
```

Then `R_(P,q)` is a measure-preserving involution of `(lambda^q)`.  Its root
projection

```text
Ltilde_(P,q)=Law(X_1,(R_(P,q)X)_1)                   (2.14)
```

has both marginals exactly `mu`, is symmetric, and satisfies

```text
Ltilde_(P,q)
 =sum_b p_b[1-(1-p_b)^(q-1)] sigma_b tensor sigma_b
  +sum_b p_b(1-p_b)^(q-1) Delta_(sigma_b),            (2.15)

d_TV(Ltilde_(P,q),theta_P)<=delta_(P,q),              (2.16)
```

where `Delta_(sigma_b)` is the diagonal law of `(X,X)` for
`X~sigma_b`.

#### Proof

Every transposition in `pi_Y` exchanges two complete candidate records
whose labels are equal.  It therefore leaves the entire label vector
unchanged, so applying the same rule twice gives the identity.  Conditional
on the label vector, candidate records are independent and the record at
each index has the conditional law belonging to its label.  Permuting only
equal-label records preserves this conditional product law.  Hence
`R_(P,q)` preserves `lambda^q` and is an involution.

Index 1 is the first index in its bin.  It is paired with the first later
index in that bin if one exists and is fixed otherwise.  The success
calculation is therefore identical to Lemma 2.1; on failure both projected
anchors are the same root, which gives (2.15).  Subtracting (1.3) gives a
sum with coefficients `p_b(1-p_b)^(q-1)` and differences
`Delta_(sigma_b)-sigma_b tensor sigma_b`, proving (2.16).  Preservation and
involutivity make the two root marginals `mu` and the graph law symmetric.
QED.

Lemma 2.3 shows that lack of measure preservation at the abstract cloud
level is not the obstruction.  The obstruction is spatialization: the
array involution permutes several independent candidate records, whereas
one shift of the original base point translates the entire physical cloud
and cannot implement an arbitrary permutation of its blocks.

### Lemma 2.4 (uniform-root bistochastic law)

Keep the same involution `pi_Y`, but choose the displayed root index `I`
uniformly from `{1,...,q}`, independently of the array, and display
`(X_I,X_(pi_Y(I)))`.  Put

```text
u_(b,q)=q^(-1)P(Bin(q,p_b) is odd)
       =[1-(1-2p_b)^q]/(2q).                          (2.17)
```

Then its law is

```text
Lbar_(P,q)=sum_b (p_b-u_(b,q)) sigma_b tensor sigma_b
            +sum_b u_(b,q) Delta_(sigma_b),          (2.18)

d_TV(Lbar_(P,q),theta_P)<=sum_bu_(b,q)<=M/q.          (2.19)
```

Indeed, conditional on the bin count `N_b`, all but one of the `N_b`
indices are paired when `N_b` is odd, and all are paired when it is even.
A uniformly rooted paired index sees two independent `sigma_b` anchors;
the unique unpaired index sees the diagonal.  Since
`E(N_b/q)=p_b`, (2.18) follows.  Formula (2.17) is the standard parity
formula for a binomial variable.

The uniform-root presentation is valuable at a physical graph stage.  For
**every** probability law of the candidate array, not just `lambda^q`, the
empirical coupling

```text
q^(-1)sum_i delta_((X_i,X_(pi_Y(i))))                 (2.20)
```

is pointwise symmetric, and its two empirical marginals are both
`q^(-1)sum_i delta_(X_i)`, because `pi_Y` is a permutation.  Consequently,
after integrating any graph array whose individual anchor coordinates have
law `mu`, (2.20) is an exact symmetric coupling with both marginals `mu`.

## 3. Independent powers retain fully separated graph origin

The next lemma is useful independently of hashing.

### Lemma 3.1 (hierarchically translated graph blocks)

Let `T` be twofold mixing and suppose

```text
lambda_m=(T^(n_0(m)),...,T^(n_(r-1)(m)))_*mu
          ->lambda,                                  (3.1)

min_(i!=j)|n_i(m)-n_j(m)|->infinity.                  (3.2)
```

After translating each row take `n_0(m)=0`.  For every fixed finite `q`
there are row indices `m(k)` and integer block shifts

```text
a_1(k)=0,a_2(k),...,a_q(k)                            (3.3)
```

such that the `qr`-coordinate graph laws at the times

```text
{a_j(k)+n_i(m(k)): 1<=j<=q, 0<=i<r}                  (3.4)
```

converge to `lambda^q`, and the minimum absolute difference between any
two distinct times in (3.4) tends to infinity.

#### Proof

Fix a row index `m`.  For a block rectangle define the one-variable fixed
observable

```text
F_j^(m)(x)=product_(i<r) f_(j,i)(T^(n_i(m))x).        (3.5)
```

Set `a_1=0`.  Once `a_2,...,a_(j-1)` have been fixed, the product of the
first `j-1` translated block observables is one fixed bounded function
`H`.  Twofold mixing gives

```text
int H(x)F_j^(m)(T^a x)dmu
 ->int H dmu int F_j^(m)dmu       as |a|->infinity.   (3.6)
```

Choose `a_j` far enough for (3.6) simultaneously on the current finite
list of rectangle tests.  It may also be chosen outside the finitely many
intervals which would put a new time `a_j+n_i(m)` close to an earlier
time.  Induction in `j` makes the block law as close as desired to
`lambda_m^q`.

Now at stage `k`, first choose `m(k)` so late that (3.2) exceeds `k` and
`lambda_(m(k))` approximates `lambda` on the first `k` members of a
countable rectangle algebra.  With this row fixed, perform the preceding
finite induction for those tests and require every cross-block gap to
exceed `k`.  Since `lambda_m^q->lambda^q` for fixed `q`, the resulting
diagonal sequence proves the claim.  Negative original times cause no
change: the new shifts may be taken positive and larger than all finitely
many signed offsets.  QED.

This lemma asserts existence along specially chosen hierarchical block
translations.  It does not say that arbitrary translations of `lambda`
become independent, and therefore does not assume or imply mixing of the
joining system.

## 4. An unweighted variable-coordinate realization of the reverse square

Combine Lemmas 2.1 and 3.1.  Let `(P_l)` generate the coalition
sigma-field and choose `q_l` so that

```text
delta_(P_l,q_l)->0.                                   (4.1)
```

For the `q_l` blocks in a graph approximation to `lambda^(q_l)`, denote
the anchor at block `j` by

```text
X_j(x)=T^(a_j)x                                      (4.2)
```

and its remote coalition by

```text
Y_j(x)=(T^(a_j+n_1)x,...,T^(a_j+n_s)x).               (4.3)
```

At every stage `l`, the partition and the replica count are fixed and
finite.  Define `J_l(x)` by the first-hit rule (2.2), using the coalition
values (4.3), and put

```text
S_l x=T^(a_(J_l(x)))x.                                (4.4)
```

The selector preimage of an anchor rectangle is a finite sum of block
rectangles.  Explicitly, a first hit at `j` is

```text
sum_b 1_(B_b)(Y_1)1_(B_b)(Y_j)
      product_(2<=h<j)[1-1_(B_b)(Y_h)].               (4.5)
```

Thus, while choosing the graph approximation in Lemma 3.1, one may include
all selector tests needed at the current finite stage.  Also let
`pi_l(x)` be the within-bin involution from Lemma 2.3 applied to the
physical labels `(b(Y_j(x)))_(j<=q_l)`, and define

```text
eta_l(A times D)
 =q_l^(-1)sum_(i<=q_l)
   mu({x:X_i(x) in A, X_(pi_l(x)(i))(x) in D}).       (4.6)
```

For every physical graph stage, `eta_l` is symmetric and both marginals
are exactly `mu`, by the pointwise permutation identity (2.20).  A final
diagonal choice over a determining algebra gives the following theorem.

### Theorem 4.1 (selector-factor origin)

There are finite fully pairwise-separated graph clouds for which the
unweighted uniform-root couplings (4.6) satisfy

```text
eta_l(A times D)->theta(A times D)                    (4.7)
```

for every measurable `A,D`.  Indeed, the ideal product-cloud law is
`Lbar_(P_l,q_l)`, which differs from `theta_(P_l)` by at most
`|P_l|/q_l`; choose `q_l` so this tends to zero.  Graph convergence handles
the finite selector expansion at stage `l`.  Since every `eta_l` and
`theta` has the same two marginals `mu`, approximation of arbitrary sets by
the countable measure algebra extends convergence from the determining
algebra to all measurable rectangles, uniformly in `l`.

For the fixed-root rule (4.4), one can simultaneously arrange convergence
to `theta` on any prescribed countable determining family of bounded pair
tests (equivalently weak convergence in a fixed compact standard model).
With the fallback `J_l=2`, the candidate shifts may be chosen so that

```text
|a_(J_l(x))|>=l       for every x.                    (4.8)
```

The construction uses the original probability `mu` without conditioning
or a Radon--Nikodym weight.  At each stage it uses only finitely many fixed
observables and finitely many time coordinates before any mixing limit is
taken.  Approximation errors are chosen after `P_l,q_l` and then
diagonalized; no rate of mixing is required.

Alternatively, use the involutive cloud rule of Lemma 2.3.  Its abstract
selected law has exact `mu` marginals at every ideal product-cloud stage;
the selected displacement is then zero only on an event of probability at
most `delta_(P_l,q_l)->0`.  This does not make the induced physical-base
selector an involution: translating the base point by the selected block
shift translates the whole set of block positions instead of permuting it
in place.  The uniform-root coupling `eta_l` has exact marginals but is a
finite average of value-dependent selected coordinate pairs, not one
two-coordinate graph.

In either variant, `S_l` is generally not measure preserving, and even
when its second marginal is exactly or asymptotically `mu`, it is not a
fixed power of `T`.
It is the piecewise orbit map

```text
S_l x=T^(a_j)x  on the measurable event {J_l=j}.      (4.9)
```

Neither (4.7) nor the fixed-root weak realization is therefore the decisive
off-diagonal realization `(id,T^d)_*mu->theta` from R-258.

## 5. Why a data-independent selector cannot work

### Lemma 5.1 (uniform convex-mixture no-go)

Let `d_(k,i,j)=a_j(k)-a_i(k)` be any finite or growing family satisfying

```text
D_k=min_(i!=j)|d_(k,i,j)|->infinity.                  (5.1)
```

For arbitrary constants `w_(k,i,j)>=0` with total sum one, let

```text
Gamma_k=sum_(i!=j)w_(k,i,j)
              (T^(a_i(k)),T^(a_j(k)))_*mu.           (5.2)
```

Then `Gamma_k->mu^2`.  Indeed, for bounded `f,g`, invariance gives

```text
|Gamma_k(f tensor g)-mu(f)mu(g)|
 <=sup_(|d|>=D_k)|int f g o T^d dmu-mu(f)mu(g)|
 ->0.                                                (5.3)
```

The supremum tends to zero by the ordinary definition of mixing.  Hence
external randomization, a random pair chosen before seeing the graph
values, or any data-independent convex symmetrization cannot converge to a
nonproduct reverse square.  This remains true when the number of candidate
times tends to infinity.

In the ideal law `lambda^q`, every fixed pair of distinct candidate anchors
has law `mu^2`.  Therefore any selector independent of the coalition
values gives `mu^2` exactly.  If a value-dependent selected law tends to a
nonproduct `theta`, it cannot be approximated, on a determining family, by
any such data-independent selector.  The dependence is not a removable
tie-breaking artifact.

### Conditional-compensation identity

For a balanced partition, conditioning two iid candidates on a hash
collision gives exactly `theta_P`; nevertheless their unconditional anchor
law is `mu^2`.  Thus

```text
mu^2=P(collision) theta_P
     +P(no collision) Law(anchors|no collision).      (5.4)
```

The nonproduct collision component is exactly cancelled on the complement.
First-hit selection removes the compensating component by deciding which
coordinate to output.  An ordinary fixed-coordinate graph cannot perform
that decision.

### 5.2 Approximate equivariance does not force one power

One might try to spatialize the bin-pairing permutation along a long orbit
block, arrange the pairing rule to vary slowly under a one-step shift, and
then argue that the resulting full-group map is close to one power of `T`.
The last implication is false in the strongest uniform sense.

Let `T` be aperiodic and let a Rokhlin tower

```text
B_H,TB_H,...,T^(2H-1)B_H                              (5.5)
```

have union `U_H` of measure greater than `1-epsilon_H`, where
`epsilon_H->0`.  Define a measure-preserving involution `R_H` by swapping
the two halves levelwise:

```text
R_H(T^j b)=T^(j+H)b,        0<=j<H,
R_H(T^j b)=T^(j-H)b,        H<=j<2H,
R_H x=x,                    x outside U_H.            (5.6)
```

It belongs to the full group of `T`.  Away from the middle level, the top
level, and points just below the base, `R_H T=T R_H`.  Consequently, in
the uniform metric `d_u(S,R)=mu({Sx!=Rx})`,

```text
d_u(R_H T,T R_H)<=3mu(B_H)<=3/(2H).                  (5.7)
```

On `U_H` its displacement is `+H` on one half and `-H` on the other, so
the displacement magnitude tends to infinity on a set of measure tending
to one.  Nevertheless, freeness of the aperiodic action gives, for all
large `H`,

```text
inf_(n in Z)d_u(R_H,T^n)>=1/2.                        (5.8)
```

Indeed, `T^H` agrees with `R_H` only on the lower half of the tower,
`T^(-H)` only on the upper half, the identity only off the tower, and every
other power agrees on a null set.  Since `mu(U_H)->1`, none is closer than
`1/2`.

Thus even an exactly measure-preserving full-group involution with far
jumps and a commutator tending to zero need not approach a deterministic
power.  Orbit-block hashes can be made slowly varying by using the phase
of a tall tower; that phase is an asymptotically invariant variable and is
not eliminated by mixing.  Hence an asymptotically equivariant
spatialization of Lemma 2.3, were one constructed, would still not close
the fixed-power gap.  A valid closing argument would need an additional
same-graph identity excluding the Rokhlin-tower mechanism, not approximate
centralizer membership alone.

## 6. Collision and hash ledgers

### 6.1 Unrooted collision pairs

Choose two iid candidates and condition on their `P` labels agreeing.  Put

```text
S_2=sum_b p_b^2.                                      (6.1)
```

The anchor law is

```text
G_P=S_2^(-1)sum_b p_b^2 sigma_b tensor sigma_b
   =S_2^(-1)sum_b m_b tensor m_b.                     (6.2)
```

The desired law (1.3) weights bin `b` by `p_b`, whereas (6.2) weights it by
`p_b^2/S_2`.  A rare class of mass `epsilon` is diluted to order
`epsilon^2`.  Trying independent pairs until the first collision changes
only the probability that a success occurs; conditional on success the
law remains (6.2).  If `p_b=1/M` for every `b`, then (6.2) equals
`theta_P`, but choosing the successful pair remains value-dependent (or,
equivalently, conditions the base measure).

For `q` candidates with bin counts `(N_b)`, choosing uniformly from all
realized ordered collision edges selects bin `b` with conditional weight

```text
N_b(N_b-1)/sum_c N_c(N_c-1).                          (6.3)
```

As `q->infinity`, (6.3) converges to `p_b^2/S_2`, not `p_b`.  Rooting first
at a uniformly chosen candidate changes the bin weight to `N_b/q`, which
converges to `p_b`; the second endpoint is then selected from the same bin.
This is exactly the value-dependent rooted mechanism of Section 2.

### 6.2 Random hashes and false matches

Let `A={A_1,...,A_N}` be a fine partition, with masses `p_a` and anchor
subprobabilities `m_a`.  Hash the labels independently and uniformly into
`M` bins.  For a fixed hash `H`, the unnormalized collision anchor measure
is

```text
Q_H=sum_b (sum_(a:H(a)=b)m_a) tensor
            (sum_(c:H(c)=b)m_c).                     (6.4)
```

Pairwise independence of the hash values gives the exact average

```text
E_H Q_H
 =(1-1/M)sum_a m_a tensor m_a +(1/M)mu tensor mu.     (6.5)
```

The second term is the false-match term.  If the hash is sampled before
the pair and one then conditions on collision, its full averaged anchor
law is

```text
 [(1-1/M)sum_a m_a tensor m_a +(1/M)mu^2]
 --------------------------------------------------- . (6.6)
 [(1-1/M)sum_a p_a^2+1/M]
```

Neither (6.5) nor (6.6) inserts the inverse masses required by
`theta_A=sum_a p_a^(-1)m_a tensor m_a`.

For the rooted first-hit rule, let `M` first be large enough that a root
fine atom is isolated by the hash.  A union bound gives

```text
P_H(some other fine atom hashes with the root atom)
 <=(N-1)/M.                                          (6.7)
```

Conditional on isolation, coarse-bin matching is exact fine-atom matching.
The finite-candidate failure at the coarse level is at most `M/q` by
(2.6).  Hence the rooted hashed output can be coupled to `theta_A` with
error at most

```text
(N-1)/M+M/q.                                         (6.8)
```

This is rate-free by choosing `M` after `A` and `q` after `M`, but still
uses the same value-dependent coordinate selector.

### 6.3 Poissonization and min-hash

With a rooted Palm candidate and a Poisson cloud of mean `q`, the number
of partners in bin `b` is Poisson with mean `qp_b`.  The failure mass is

```text
delta_Pois(q)=sum_b p_b exp(-qp_b)<=M/(eq).           (6.9)
```

The successful partner again has law `sigma_b`, so the limit is
`theta_P`.  Without a root, a collision edge has intensity proportional to
`p_b^2`, reproducing (6.2).

Assigning iid continuous marks and taking the least marked collision edge
also chooses among bins at rates proportional to their edge counts and
retains the `p_b^2` bias.  Taking the least marked root first and only then
the least marked matching partner gives `p_b` weights, but is just a
randomly ordered version of the rooted selector.  Marks eliminate ties;
they do not turn the selected endpoint into a fixed coordinate.

### 6.4 Balanced bins

A nontrivial mixing automorphism acts on a nonatomic probability space.
Indeed, an atom would generate a finite cyclic factor under ergodicity,
and a finite cyclic transformation is mixing only in the one-point case.
Thus, apart from the trivial theorem, `nu=mu^s` admits nested dyadic
generating partitions with all atom masses equal.  For such partitions an
unrooted collision has the correct conditional law and collision
probability `2^(-l)`.  Amplifying with finitely many pairs controls the
failure after the partition is fixed.  What remains is still either
conditioning on the collision event or selecting the successful coordinate
from the observed values.  Balance removes size bias, not the graph-origin
gap.

## 7. Adversarial models

### 7.1 Noisy parity: the selector dependence is sharp

Let `X,Y_1,...,Y_s` be signs with law

```text
P(x,y)=2^(-(s+1))[1+rho x product_j y_j],
0<|rho|<1.                                            (7.1)
```

Every proper marginal is uniform product.  Writing
`Z=product_jY_j`, the posterior mean is

```text
E(X|Y)=rho Z.                                         (7.2)
```

The reverse anchor square is

```text
theta(x,x')=1/4[1+rho^2 xx'],
E_theta(XX')=rho^2.                                  (7.3)
```

The two-bin partition by `Z` already gives the full reverse square.  For
the first-hit selector, failure means every later parity is opposite the
root parity.  With fallback `J=2`,

```text
E(X_1X_J|success)=rho^2,
E(X_1X_J|failure)=-rho^2,
P(failure)=2^(-(q-1)),                               (7.4)

E(X_1X_J)=rho^2[1-2^(2-q)] ->rho^2.                  (7.5)
```

For every deterministic `j!=1`, however,

```text
E(X_1X_j)=0.                                         (7.6)
```

The same-bin contribution `rho^2/2` is cancelled by the different-bin
contribution `-rho^2/2`.  The stopping rule, and not amplification by
itself, deletes this cancellation.  This finite abstract model satisfies
all posterior and pairwise-independence identities used by the hashing
argument.  It is not asserted to be a bad cyclic cluster of a mixing
automorphism.

### 7.2 Soft channels and nonatomic coalitions

More generally, take centered bounded `f` on the anchor and a centered
top-sector bounded `G` on the coalition, and use the positive density

```text
d lambda/d(mu tensor nu)=1+rho f(x)G(y)               (7.7)
```

for sufficiently small nonzero `rho`.  Then

```text
C^*f(y)=rho ||f||_2^2 G(y),                           (7.8)
```

up to the displayed normalization, and finite partitions recover the
reverse coefficient through `||E(G|P)||_2^2`.  Exact equality of two
nonatomic coalition samples has probability zero, but Sections 1--2 still
recover the coefficient by finite hashes and martingale refinement.  No
hard/Latin posterior is created.

The calculation depends only on the one-time conditional channel.  The
coalition may include compact-convolution noise, mixing zero-entropy noise,
or arbitrarily slow posterior codes.  Neither entropy nor a decoding rate
enters (2.4)--(2.9).  Highly uneven posterior atoms also cause no uniformity
failure because the order of limits is

```text
fix P, then choose finite q, then realize the finite graph cloud.         (7.9)
```

What fails in every case is the final replacement of a data-selected orbit
coordinate by one deterministic time.

## 8. Exact frontier and reopening condition

Rooted hashing proves a genuine new origin statement:

```text
reverse square = limit of unweighted selector factors
                 of fully separated cyclic graph clouds.                (8.1)
```

It also proves that all elementary collision biases, rare-bin failures, and
finite-partition disintegration errors can be controlled without a mixing
rate and with a positive anchor coefficient.  The sole remaining operation
needed for order lowering is a theorem which, using additional identities
specific to the same-`T` off-diagonal origin, converts the variable-time
map (4.4) into one deterministic far power while preserving a nonzero part
of (1.6).  Such a theorem cannot follow from exchangeability, hashing, or
pairwise independence alone, by Lemma 5.1 and noisy parity.

Reopen this route only with one of the following genuinely new mechanisms:

* a cyclic identity forcing the first-hit selector weights to decorrelate
  from the two selected anchors while retaining the reverse coefficient;
* an origin-specific way to implement the selector by a fixed spatial
  power rather than a piecewise full-group displacement;
* a positive/capacity estimate showing that the compensating no-collision
  term in (5.4) cannot occur for same-sequence off-diagonal limits.

Without such input, more replicas, smaller bins, Poisson clocks, min-hash,
balanced hashing, or exchangeable matching only improve (0.3) and leave
the fixed-coordinate gap unchanged.
