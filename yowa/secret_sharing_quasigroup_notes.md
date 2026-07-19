# R-058: exchangeable common secrets, quasigroups, and one-dimensional entropy

## 0. Verdict

There is a precise secret-sharing theorem behind the exact equality case in
R-045.  For two-share rows it is especially rigid: if the rows are
conditionally iid over a directing variable, each share column is iid, and a
nonconstant variable is measurable both from the directing variable and from
each row, then the secret is independent of either share.  The conditional
row laws are bistochastic couplings supported on the fibers of one balanced
coloring.  This conclusion uses the whole iid-column hypothesis, not merely
the fact that one row has product marginals.

Quasigroup structure follows only at an entropy/cardinality equality case.
For finite uniform shares, if the secret has the same alphabet size, the
balanced coloring is a Latin square; otherwise it can be an arbitrary
balanced coloring with large fibers.  Neither associativity nor a group law
follows.  The same distinction persists equivariantly: the common variables
form a stationary process which is a factor of the product row system and is
independent of either entire share process, but it need not be a Haar process
or even carry an internal binary operation.

There is a useful sharp entropy theorem once a genuine finite-alphabet
quasigroup process has actually been obtained.  If two independent copies of
a stationary finite-alphabet process are combined coordinatewise by a
quasigroup operation, the output has the same law, and the output is
independent of either input, then every allowed block is equiprobable.  The
numbers of one-sided extensions form a decreasing sequence of positive
integers.  Consequently the process either has positive entropy or has finite
support; in the latter case it is not mixing unless it is trivial.  This
requires no associativity.  As a corollary, Haar measure on an infinite
one-dimensional finite-alphabet closed subgroup shift has positive entropy,
whereas a finite subgroup shift is nonmixing unless trivial.

This does not close the multiple-mixing problem.  The strict outputs of
R-045 and R-055 do not give the hypotheses of the quasigroup entropy theorem.
R-045 attains its exact common secret only on a countably infinite pro-row in
the genuine nonattainment case.  R-055 gives finite hybrid grids and a common
weak component, not a deterministic common row statistic.  Even under finite
attainment, the common statistic may be a coarse balanced coloring of two
whole system states, with residual private randomness and no operation on the
secret process.  Thus the exact missing assertion is finite, entropy-saturated
standardization; abstract secret sharing does not imply it.

## 1. The two-share exchangeable theorem

All spaces below are standard Borel.  Let `(E,mu)` and `(F,nu)` be probability
spaces.  Let

```text
W_j=(X_j,Y_j),       j>=1,                              (1.1)
```

be conditionally iid over a standard directing variable `Theta`, and write

```text
K_Theta=Law(W_j|Theta).                                 (1.1a)
```

For an exchangeable sequence one may take `Theta` to be its exchangeable
tail and `K_Theta` its canonical de Finetti measure, but the statement also
permits a finer directing variable.  Assume

```text
(X_j)_(j>=1) is iid with law mu,
(Y_j)_(j>=1) is iid with law nu.                        (1.2)
```

Suppose that a random variable `H` with values in a standard Borel space `D`
and measurable maps `a` and `phi` satisfy

```text
H=a(Theta)=phi(X_j,Y_j) almost surely for every j.       (1.3)
```

It is enough in (1.3) to impose the equality for `j=1`; conditional iid and
the fact that `H` is `Theta`-measurable then make it hold simultaneously for all
countably many rows after deleting one null set.

### Theorem 1.1 (directed perfect two-share secret)

Under (1.1)--(1.3):

1. almost every directing coupling has fixed marginals,

   ```text
   (K_Theta)_E=mu,          (K_Theta)_F=nu;              (1.4)
   ```

2. each entire share is independent of the directing variable, and hence of
   the secret,

   ```text
   X_j independent Theta,   Y_j independent Theta,
   X_j independent H,       Y_j independent H;          (1.5)
   ```

3. the directing coupling is carried by the appropriate secret fiber,

   ```text
   K_Theta({(x,y):phi(x,y)=a(Theta)})=1 almost surely;   (1.6)
   ```

4. variables taken from different rows and different columns have exact
   transversal independence.  More precisely, if `I,J` are finite disjoint
   sets of row labels, then

   ```text
   ((X_i)_(i in I),(Y_j)_(j in J),Theta)
   has law mu^I tensor nu^J tensor Law(Theta).           (1.7)
   ```

#### Proof

For a bounded real `f` on `E`, put

```text
m_f(Theta)=integral f(x) K_Theta(dx,dy).                 (1.8)
```

Conditional iid and (1.2) give

```text
E m_f(Theta)=mu(f),
E m_f(Theta)^2=E[f(X_1)f(X_2)]=mu(f)^2.                 (1.9)
```

Thus `m_f(Theta)=mu(f)` almost surely.  Apply this to a countable determining
class and a monotone-class argument to obtain `(K_Theta)_E=mu`.  The same
proof gives `(K_Theta)_F=nu`, proving (1.4).  For measurable `B` in the
directing sigma-algebra,

```text
P(X_j in A, Theta in B)
 =E[1_B (K_Theta)_E(A)]=mu(A)P(Theta in B),             (1.10)
```

and similarly for `Y_j`; this proves (1.5).  Equality (1.3), conditioned on
`Theta`, gives

```text
0=P(phi(W_j)!=a(Theta))
 =E K_Theta({w:phi(w)!=a(Theta)}),                      (1.11)
```

which is (1.6).  Finally, conditional on `Theta`, distinct rows are independent;
each row represented in (1.7) contributes only one coordinate, whose
conditional law is the fixed marginal `mu` or `nu`.  The conditional product
therefore does not depend on `Theta`, proving (1.7).  QED.

The conclusion is stronger than pairwise independence of primitive
coordinates.  What forces (1.4) is the equality of the two-row column law to
`mu tensor mu`: it turns the variance in (1.9) into zero.  Product marginals
inside one row alone do not determine the conditional marginals of `K_Theta`.

### Corollary 1.2 (balanced coloring and bistochastic fibers)

Assume in addition that one row has product law

```text
Law(X_1,Y_1)=mu tensor nu.                              (1.12)
```

Write `rho=Law(H)=phi_*(mu tensor nu)`, and let
`beta_h` be the conditional law of `(X_1,Y_1)` given `phi(X_1,Y_1)=h`.
Then:

```text
phi(x,.)_*nu=rho for mu-a.e. x,
phi(.,y)_*mu=rho for nu-a.e. y,                         (1.13)
```

every `beta_h` has marginals `mu` and `nu`, and

```text
E[K_Theta | H]=beta_H.                                 (1.14)
```

Thus the family of directing laws over a fixed value `h` is a measurable
decomposition of the bistochastic fiber coupling `beta_h` into possibly
finer bistochastic couplings, all supported on `phi^{-1}(h)`.

#### Proof

By Theorem 1.1, `H` is independent of `X_1` and of `Y_1`.  Since
`H=phi(X_1,Y_1)` and the row law is the product, disintegrating these two
independences gives (1.13).  The same independences say that both marginals
of `beta_h` are fixed.  For every bounded `g` on `E times F`,

```text
E[integral g dK_Theta | H]
 =E[g(W_1)|H]
 =integral g d beta_H,                                  (1.15)
```

which proves (1.14).  QED.

Conversely, (1.13) is exactly the static perfect-secret condition.  Given a
balanced coloring `phi`, sample `H` with law `rho` and, conditionally on `H`,
sample iid rows from `beta_H`.  Both coordinate columns are iid with their
prescribed laws, every row determines `H`, and either share alone is
independent of it.  One may refine `H` to a directing variable by decomposing
each `beta_h` into bistochastic couplings.  There is no group in this
construction.

## 2. When a balanced coloring is a quasigroup

Assume for this section that `X,Y,H` are finite, `X` and `Y` are independent,
`H=phi(X,Y)`, and `H` is independent of both shares.  Shannon entropies obey

```text
H(H)=H(H|X)=I(H;Y|X)<=H(Y|X)=H(Y),
H(H)<=H(X).                                             (2.1)
```

The equality ledger is exact:

```text
H(H)=H(Y)  iff  H(Y|X,H)=0,
H(H)=H(X)  iff  H(X|Y,H)=0.                             (2.2)
```

Indeed, the differences in (2.1) are precisely the conditional entropies on
the right of (2.2).  Hence, if both equalities hold, every two of `(X,Y,H)`
determine the third almost surely.  This is the measure-theoretic quasigroup
case.  Without equality, the secret has residual multiplicity in at least
one row or column of the coloring table.

### Corollary 2.1 (finite uniform Latin square)

Let `X` and `Y` be uniform on sets of size `q`.  If `H` is uniform on a set
of size `q`, then every row and every column of the table `phi(x,y)` contains
each secret value exactly once.  After identifying the three alphabets, the
operation

```text
x*y=phi(x,y)                                            (2.3)
```

is a quasigroup operation (a Latin square).  For every `h`, `beta_h` is the
uniform measure on the graph of the unique permutation `y=psi_h(x)`.  In
particular, a bistochastic directing coupling supported on that fiber is
forced to equal `beta_h`; there is no remaining row-law parameter beyond
`h`.

More generally, with uniform `q`-point shares and arbitrary finite secret
law, each color `h` occurs exactly `q rho(h)` times in every row and every
column.  These integers need not be one.  A binary coloring of a `4 by 4`
table may have two occurrences of each color in every row and column; it is
a perfect secret scheme but not a quasigroup.

Associativity has not appeared anywhere.  A Latin square is not thereby a
group table.  For example, on `F_3`,

```text
x*y=x+2y mod 3                                          (2.4)
```

is a quasigroup, but

```text
(x*y)*z=x+2y+2z,
x*(y*z)=x+2y+z,                                         (2.5)
```

so it is not associative.  Uniform independent `X,Y` and `H=X*Y` give the
same perfect-secret identities as group addition.

## 3. The diagonal-equivariant process structure

Let `(X,B,mu,T)` be a probability automorphism.  Suppose an exchangeable row
array

```text
W_j=(X_j,Y_j) in X times X                              (3.1)
```

has the hypotheses of Theorem 1.1 with both share laws `mu`, has product row
law `mu^2`, and its law is invariant under the diagonal map

```text
(X_j,Y_j)_(j>=1) |-> (TX_j,TY_j)_(j>=1).               (3.2)
```

Because `H` is measurable from every row, it is measurable from every row
tail and hence from the exchangeable tail.  We may therefore replace a finer
directing variable by the canonical exchangeable tail for this paragraph.
That tail is invariant under (3.2).  Realize its standard factor as
`(Omega_K,R)` so that the canonical directing measure transforms by

```text
K_(R theta)=(T times T)_*K_theta.                       (3.3)
```

If `H_0=a(K)=phi(X_j,Y_j)`, define

```text
H_n=H_0 o R^n.                                         (3.4)
```

After intersecting countably many conull sets,

```text
H_n=phi(T^n X_j,T^n Y_j) for every n in Z and j>=1.     (3.5)
```

### Theorem 3.1 (stationary secret factor)

The process `H^Z=(H_n)_(n in Z)` is:

1. a factor of every row system `(X times X,mu^2,T times T)`, through the map

   ```text
   Phi(x,y)=(phi(T^n x,T^n y))_(n in Z);                (3.6)
   ```

2. independent of either entire share state `X_j` or `Y_j`, not merely of
   its time-zero symbol;
3. stationary, and mixing whenever `T` is mixing;
4. of entropy at most `2h_mu(T)`.  In particular, if `h_mu(T)=0`, the secret
   process has entropy rate zero.

#### Proof

Equation (3.5) gives the factor statement.  Theorem 1.1 says that the random
state `X_j` is independent of the entire directing sigma-algebra.  The whole
secret process is measurable in that sigma-algebra, proving item 2.  A factor
of the product of two mixing systems is mixing.  Entropy decreases under
factors and `h(T times T)=2h(T)`, proving the last item.  QED.

There is no entropy contradiction here.  A nonconstant finite-alphabet
mixing process can have entropy rate zero; its one-symbol entropy may be
positive while its block entropy is sublinear.  A contradiction requires
additional algebraic closure which has not been obtained from bistochastic
fibers.

## 4. The legitimate Haar/quasigroup entropy theorem

The following theorem identifies exactly how much extra structure would be
enough.  It is stated independently of R-045 so that none of its hypotheses
is silently imported.

Let `A` be a finite quasigroup: for every `a,b in A`, both equations
`a*x=b` and `y*a=b` have unique solutions.  Give `A^Z` the coordinatewise
operation.  Let `eta` be a stationary probability measure on `A^Z`.  Take
independent `xi,xi'` with law `eta` and put

```text
zeta_n=xi_n * xi'_n.                                   (4.1)
```

### Theorem 4.1 (one-dimensional quasigroup dichotomy)

Assume

```text
Law(zeta)=eta,               zeta independent xi.      (4.2)
```

(Independence from `xi'` may also be imposed but is not needed.)  Then there
is an integer `d>=1` and `N` such that, for all `n>=N`,

```text
|S_(n+1)|=d |S_n|,                                     (4.3)
```

where `S_n` is the support of the length-`n` marginal of `eta`.  Every word
in `S_n` has probability `1/|S_n|`, and

```text
h(eta)=lim_n n^(-1)H_eta(xi_[0,n-1])=log d.            (4.4)
```

If `d=1`, the support of `eta` consists of finitely many bi-infinite
sequences.  If `d>=2`, the entropy is at least `log 2`.  Consequently a
nontrivial mixing process satisfying (4.1)--(4.2) has positive entropy.

#### Proof

Fix `n`.  Independence of `xi_[0,n-1]` and `xi'_[0,n-1]`, equality of the
output law, and positivity on the support show that

```text
u,v in S_n  implies  u*v in S_n.                       (4.5)
```

The coordinatewise quasigroup has cancellation.  For fixed `u`, left and
right translation send the finite set `S_n` injectively into itself, hence
bijectively onto itself.  Thus `S_n` is itself a finite quasigroup.

Let `p_n` be the length-`n` law.  Conditional on `xi_[0,n-1]=u`, the output
has law `(L_u)_*p_n`.  Independence in (4.2) says this conditional law equals
`p_n`; hence

```text
(L_u)_*p_n=p_n for every u in S_n.                      (4.6)
```

Given `v,w in S_n`, right translation by `v` is onto, so some `u in S_n`
satisfies `u*v=w`.  Equation (4.6) then gives `p_n(v)=p_n(w)`.  Therefore
`p_n` is uniform on `S_n`.

Restriction of words gives a surjective quasigroup homomorphism

```text
pi_n:S_(n+1)->S_n.                                     (4.7)
```

All its fibers have the same cardinality.  Indeed, for `a,b in S_n`, choose
`c in S_n` with `c*a=b`, lift `c` to `C in S_(n+1)`, and use left
translation by `C` to biject the fiber over `a` with the fiber over `b`.
Put

```text
d_n=|S_(n+1)|/|S_n|.                                   (4.8)
```

This is the number of right extensions of every allowed `n`-word.  If `w`
is an allowed `(n+1)`-word, every right extension of `w` is a right extension
of its length-`n` suffix.  Hence

```text
1<=d_(n+1)<=d_n<=|A|.                                  (4.9)
```

The integers `d_n` eventually stabilize at some `d`, proving (4.3).  Since
the block law is uniform,

```text
H_eta(xi_[0,n-1])=log|S_n|,                             (4.10)
```

and (4.4) follows.

If `d=1`, a sufficiently long word has a unique right extension.  The
restriction to the last `n` coordinates is another surjective homomorphism
`S_(n+1)->S_n` with the same cardinal ratio, so it also has a unique left
extension.  A sufficiently long central block therefore determines the
whole bi-infinite sequence.  There are at most `|S_N|` such sequences.  A
mixing invertible transformation on a finite probability space is trivial:
any nontrivial atom has periodic, rather than convergent, self-correlations.
QED.

The proof has not used associativity, inverses, convolution idempotence, or a
classification theorem for quasigroups.

### Corollary 4.2 (finite-alphabet closed subgroup shifts)

Let `G` be a finite group, let `K<=G^Z` be a closed shift-invariant subgroup,
and let `m_K` be Haar probability.  Write `K_n` for the projection to
`[0,n-1]`.  The prefix restriction `K_(n+1)->K_n` is onto, and its kernel has
the form

```text
{(e,...,e,g):g in R_n}                                 (4.11)
```

for a subgroup `R_n<=G`.  Shifting a word with one additional leading
identity gives

```text
R_(n+1)<=R_n.                                          (4.12)
```

Thus `R_n` stabilizes at a subgroup `R`,

```text
h_(m_K)(shift)=log|R|.                                 (4.13)
```

If `R={e}`, the same unique-extension argument in both directions makes `K`
finite.  If `K` is infinite, `|R|>=2` and Haar entropy is positive.  Hence a
nontrivial mixing Haar subgroup shift has positive entropy; a zero-entropy
Haar subgroup shift is finite and cannot be mixing unless it is the one-point
system.

This direct group proof is valid for nonabelian `G` as well.  It is the only
place where a subgroup and Haar measure are used.

### Proposition 4.3 (when compact-group Haar is legitimate)

Let `G` be a compact metrizable group and let `eta` be a probability measure
on `G`.  If independent `X,Y~eta` satisfy

```text
XY has law eta,             XY independent X,          (4.14)
```

then `eta` is Haar measure on a closed subgroup of `G`.

Indeed, conditional on `X=x`, the law of `XY` is `L_x eta`; independence
gives `L_x eta=eta` for `eta`-almost every `x`.  The equality set is closed,
so it contains `supp eta`.  The left stabilizer

```text
J={g:L_g eta=eta}                                      (4.15)
```

is a closed subgroup containing the support.  Hence `eta` is supported on
`J` and invariant under `J`, so it is Haar on `J`.

Equation (4.14) is not a consequence of Theorem 1.1: there the two shares
live in the original system and the secret may have a different state space
and law.  In particular, writing a generic bistochastic fiber as a
"convolution kernel" would be an illegitimate insertion of a group law.

## 5. What R-045 and R-055 jointly justify

Assume `r>=3` is a least failed order and put `s=r-1`.  Let
`lambda` be a pure bad cluster law on

```text
(A,X_1,...,X_s)                                        (5.1)
```

with every proper marginal product.  Its remote row has law `mu^s`.
For one fixed representing sequence, the recursive hybrid thinning of R-055
can be performed for a countable determining algebra, not only for one
correlation.  It yields arbitrarily many rows such that every selector taking
coordinate type `i` from row `alpha_i` has the following limit:

```text
Law(A,X_(1,alpha_1),...,X_(s,alpha_s)) =
  lambda,       if alpha_1=...=alpha_s,
  mu^(s+1),     otherwise.                             (5.2)
```

To check the nonconstant case, expose the largest newly chosen row label.
The coordinate types using that label form a nonempty proper subset `I`.
All older variables are one fixed bounded test, and mixing of order
`|I|+1<=s<r` gives the product.  Centered expansions and a countable
monotone-class diagonalization give the full law.  This argument starts from
an arbitrary pairwise-separated signed tuple sequence; a common translation
and a finite-permutation subsequence handle negative times and changing
orders.  No arithmetic-progression restriction is introduced.

Random row permutations and the without-replacement limit used in R-045
then produce an exchangeable, conditionally iid version while retaining
(5.2).  In particular each single coordinate column is iid with law `mu`.

There is, however, an exact common row statistic only under an additional
attainment hypothesis.  If this particular finite row `lambda` attains the
global explained-variance supremum `D(q)` of R-045, then

```text
U=E[q(A)|X_1,...,X_s]=E[q(A)|Theta]                    (5.3)
```

is nonconstant and is measurable from every row.  Theorem 1.1 (and its
`s`-share version below) applies.  For `r=3`, every nontrivial finite
quantization of `U` is a perfect two-share secret.  The diagonal-equivariant
construction of Section 3 makes it a mixing stationary factor of `T times T`.

The strict results do **not** assert the attainment premise in (5.3):

* R-055 gives a common weak component `h` and exact selector moments, but no
  deterministic variable measurable from each finite row.
* R-045 always attains `D(q)` only after amalgamating countably many finite
  coalitions into one infinite pro-row.  That pro-row is not the fixed
  `s`-share row in (5.1), and its finite truncations may have arbitrarily high
  order and nonproduct remote laws.
* There is no operation which exchanges the R-055 weak limit with the R-045
  martingale/pro limit while preserving a fixed finite decoder.  Such an
  exchange would be the missing standardization theorem, not a consequence
  of either construction.

Thus (5.3) is a sharp conditional bridge, not an unconditional conclusion.

## 6. More than two shares

Let

```text
W_j=(X_(1,j),...,X_(s,j))                              (6.1)
```

be conditionally iid over `Theta`, with conditional row law `K_Theta`, and
suppose every scalar
column `(X_(i,j))_j` is iid with law `mu_i`.  If

```text
H=a(Theta)=phi(W_j)                                    (6.2)
```

for every row, the proof of Theorem 1.1 gives

```text
(K_Theta)_i=mu_i almost surely,
H independent X_(i,j) for every individual share i.    (6.3)
```

If the row law is `tensor_i mu_i`, then `phi` is separately balanced in each
one-coordinate section.  This is only one-share privacy.

For perfect `(s,s)` threshold privacy one needs the stronger hypotheses

```text
(K_Theta)_I=tensor_(i in I)mu_i almost surely
for every proper I subsetneq {1,...,s}.                 (6.4)
```

Equivalently, every proper coalition column is iid in the two-row variance
test.  Then `H` is independent of every proper coalition and the conditional
fiber laws are `(s-1)`-wise stochastic couplings.  For finite variables,

```text
H(H)<=min_i H(X_i),                                    (6.5)
```

because

```text
H(H)=H(H|X_(-i))=I(H;X_i|X_(-i))<=H(X_i).              (6.6)
```

Equality for every `i` makes each missing share a function of the secret and
the other `s-1` shares.  With uniform `q`-point alphabets this is an
`s`-ary quasigroup (Latin hypercube/MDS) relation.  If (6.4) holds, the fiber
law is the uniform MDS coset law.

Neither (6.4) nor entropy saturation follows from scalar-column iid when
`s>=3`.  It would require control of two replicated copies of a proper
subrow, involving up to `2|I|` primitive coordinates; lower-order mixing only
reaches order `s`.  R-055's selector theorem chooses at most one variable of
each coordinate type and does not supply this duplicated-subrow law.

### A pure-marginal test showing the gap for `s=3`

Let `X_1,X_2` be independent uniform elements of `F_2^2`, let `X_3` be an
independent fair sign, and write

```text
V=X_1+X_2=(V_1,V_2),
U=X_3 (-1)^(V_1) a_(V_2),       0<a_0<a_1<1.           (6.7)
```

Then `U` is independent of every individual `X_i`, and

```text
E[U|X_I]=0 for every proper I subsetneq {1,2,3}.        (6.8)
```

For example, conditioning on `X_1,X_2` leaves the fair sign `X_3`, while
conditioning on `X_1,X_3` leaves the fair bit `V_1`.  Now choose a fair sign
`A` conditionally on the row by

```text
P(A=1|X_1,X_2,X_3)=(1+U)/2.                            (6.9)
```

Equation (6.8) makes every proper marginal of `(A,X_1,X_2,X_3)` product.
Replicate rows conditionally on `Theta=U`; their scalar columns are iid by
(6.3), and `U` is a common row statistic.  Nevertheless

```text
1_{|U|=a_1}=V_2                                       (6.10)
```

is revealed by the two-share coalition `(X_1,X_2)`.  Thus even the exact
least-order proper-marginal ledger and an exact common statistic do not turn
the higher-order problem into an MDS scheme.  This is a static probability
model, not an off-diagonal counterexample.

If an actual `s`-ary quasigroup process with identical input and output law
and full proper-coalition privacy were obtained, the proof of Theorem 4.1
extends verbatim: finite allowed block sets are finite `s`-ary quasigroups,
proper-coalition independence makes their block laws uniform, and the
right-extension numbers decrease and stabilize.  The same positive-entropy
or finite/nonmixing dichotomy follows.  The missing step is obtaining that
structure, not analyzing it once present.

## 7. Stress tests

### 7.1 Noisy XOR with exact finite attainment

Let `H,A_j` be independent fair signs and let `E` be an independent sign of
mean `rho`, `0<|rho|<1`.  Put

```text
Q=HE,             W_j=(A_j,HA_j).                     (7.1)
```

Conditionally on `H`, the rows are iid bistochastic permutation couplings.
Both columns are iid fair, every row determines `H`, and

```text
E[Q|W_j]=rho H=E[Q|H].                                 (7.2)
```

This is equality in R-045 and the Latin-square case of Theorem 1.1.  The
anchor retains residual noise `1-rho^2`, so the extremal common secret is not
the anchor.  Taking iid copies in the time direction produces the full
Bernoulli shift and positive entropy, exactly as Theorem 4.1 predicts.

### 7.2 A coarse balanced secret with no quasigroup

Let `X,Y` be independent uniform elements of `Z/4Z` and put

```text
H=(X+Y) mod 2.                                         (7.3)
```

Each share is independent of `H`, but each row and column of the coloring
table contains both secret values twice.  The conditional fiber coupling is
bistochastic with two points in each row, not a permutation graph.  Arbitrary
many conditionally iid rows preserve all transversal independences.  This
defeats the inference "exact common secret implies quasigroup" even on a
finite uniform space.

### 7.3 Nonassociative Latin pads

Use (2.4) on `F_3`.  Conditional on `H=h`, choose `X` uniformly and solve
uniquely for `Y`; repeat iid over rows.  All conclusions of Theorem 1.1 and
the Latin equality case hold, but (2.5) rules out associativity.  Replication,
exchangeability, hybrid selectors, and arbitrarily many rows do not create a
group law.

### 7.4 The finite zero-entropy branch

Let `xi_n=U+n mod 3`, with `U` uniform on `F_3`, and let `xi'` be independent.
For

```text
x*y=2x-y mod 3,
zeta=xi*xi',                                            (7.4)
```

the output has the same three-periodic law and the three processes are
pairwise independent.  The support has three sequences, entropy zero, and
the shift is not mixing.  This realizes exactly the finite branch of Theorem
4.1.

### 7.5 Genuine pro nonattainment

Let `H` be a fair sign.  For every row `j` and layer `n`, take independent
fair signs `A_(j,n)` and independent full-support noise signs `N_(j,n)` with
common mean `c`, `0<|c|<1`, and set

```text
B_(j,n)=H A_(j,n) N_(j,n),
Z_j=((A_(j,n),B_(j,n)))_(n>=1).                        (7.5)
```

Conditionally on `H`, the infinite rows are iid.  For each fixed scalar
coordinate, both the `A`-column and `B`-column are iid fair and independent
of `H`.  Yet

```text
(1/M)sum_(n<=M) A_(j,n)B_(j,n)
   =(H/M)sum_(n<=M)N_(j,n) ->cH almost surely,          (7.6)
```

so every infinite row determines `H`.

No finite prefix has a nonconstant deterministic common variable with `H`.
Indeed, conditional on either value of `H`, every finite row word has
positive probability.  A function of the row word which also equals a
function of `H` must therefore take the same value for `H=1` and `H=-1`.

Add independent anchor noise `E` of mean `rho` and put `Q=HE`.  Then

```text
E[Q|Z_j]=rho H=E[Q|H],                                 (7.7)
```

whereas every finite-prefix explained variance is strictly below `rho^2`
and increases to it.  This model has exactly the pro-attainment boundary of
R-045, together with iid scalar columns and an exact infinite-row secret.
It has no finite Latin table to which Theorem 4.1 could be applied.

### 7.6 Zero-entropy mixing audit

After the standard Pinsker reduction, the row product system has zero
entropy.  Theorem 3.1 then says only that the finite secret process is a
mixing zero-entropy factor.  Such nontrivial finite-alphabet processes exist
(for example, code a mixing zero-entropy automorphism by a finite generator),
so this statement is consistent.

If the secret and the two shares were copies of one finite-alphabet process
and the decoder were a coordinatewise quasigroup, Theorem 4.1 would rule the
configuration out.  But a generic zero-entropy mixing process need not admit
such pads, and the R-045 conclusion does not assert that it does.  Conversely,
assuming a zero-entropy mixing process has a pairwise-independent,
deterministic quasigroup self-joining would insert exactly the structure that
needs proof.  The entropy equalities alone are all `0=0` and cannot supply it.

## 8. Exact unresolved step and strength

The route would prove the least failed order impossible if it supplied, from
the singular one-generator off-diagonal origin, all of the following finite
properties:

1. an exact common statistic on one fixed finite row (not merely the R-045
   pro-row or an R-055 weak component);
2. entropy/cardinality saturation which identifies the shares and secret as
   copies of one finite alphabet process and makes the decoder invertible in
   each argument;
3. a one-block or finite-block quasigroup law whose support is closed under
   the induced coordinatewise operation.

Once these are proved, Theorem 4.1 gives positive entropy or a finite
nonmixing factor, contradicting the zero-entropy mixing reduction.  None of
the three properties follows from exchangeability, conditional iid,
bistochasticity, hybrid selector independence, or exact commonness by itself:
the coarse-coloring, nonassociative Latin, higher-share leakage, and pro
nonattainment models isolate the failures separately.

The first property is the finite-standardization gap already identified in
R-045.  The second and third are not harmless reformulations: abstract
secret-sharing laws falsify them.  A new theorem forcing them from actual
off-diagonal graph origin would imply the desired least-order conclusion and
is therefore theorem-strength.  No compact-group convolution idempotence may
be invoked before the identical-law group product (4.14) has itself been
derived.

The strongest surviving conclusion of this branch is consequently the exact
secret-sharing disintegration and the finite-quasigroup entropy dichotomy.
They delimit a potentially decisive algebraic endpoint, but do not transfer
the pro common statistic to that endpoint.
