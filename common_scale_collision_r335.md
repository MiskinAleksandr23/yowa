# R-335 — Symmetric common-scale collisions, the complete resonance ledger, and a nonmedial all-layer stress

## 0. Scope and verdict

Let `r>=3`, let

```text
p(m)=(p_0(m),...,p_(r-1)(m)) in Z^r,
min_(i!=j)|p_i(m)-p_j(m)| -> infinity,                 (0.1)
```

and put

```text
q_(ij)(m)=p_i(m)+p_j(m).                              (0.2)
```

The common-scale array is pointwise symmetric because
`q_(ij)=q_(ji)`.  If a hard typed relation holds along the marked row,
then translating that row by `p_j(m)` puts the same relation on every
star of the symmetric array.  This note tests whether the simultaneous
stars and the commutativity of the powers of `T` align the role maps at
their shared cells.

There are five exact conclusions.

1. After one subsequence, **every** integral additive resonance among the
   `p_i(m)`, and hence among the `q_(ij)(m)`, is classified by a subgroup
   of `Z^r` and an integer-valued homomorphism.  In particular, the
   bounded-difference classes of pair-sum cells are matchings: two
   different resonant cells cannot share an endpoint.  The `r` diagonal
   cells lie in `r` different classes, and every row-star meets `r`
   different classes.
2. At a least failed order `r`, every family of fewer than `r` resonance
   blocks is a product by lower-order mixing.  This does not apply to a
   star: a star is a transversal of exactly `r` blocks and its marginal is
   the original bad joining.  Thus common scale does not lower the arity.
3. The simultaneous hard relations recover `f_i` and `f_j` at the shared
   cell `{i,j}` from two different typed horns.  They do not identify
   `f_i` with `f_j`.  A finite `A_5` construction satisfies the exact star
   projections, internal and external full-Latin laws, productness of
   every family of fewer than `r` cells, and literal transpose symmetry,
   while its operation is nonmedial, its role factors have trivial
   pairwise intersection, and it has no nontrivial abelian Pexider
   quotient.
4. Every matching resonance pattern, including all eventual fixed graph
   offsets, admits an invariant Bernoulli typed stress with the same hard
   star relation and productness of every family of fewer than `r`
   resonance blocks.  It is not asserted to be an off-diagonal limit.
5. Repeating common scale through all depths does not repair the typed
   defect.  For `r=3` there is a projectively consistent count-simplex
   field in which the internal and external laws are both the same
   nonabelian group-multiplication graph, every two distinct sites on each
   layer are independent, every parent star is hard, and all path
   permutations meet at the same site.  The triangular recursion has no
   cycle obstruction.

Consequently, same-scale collision symmetry, all fixed additive
identities, all hard translated rows, internal/external equality of the
full-Latin law, and lower-order product marginals still do not force a
shared scalar rectangle, role alignment, mediality, an abelian quotient,
or a compact factor.  What these stresses deliberately omit is the
constant-`T`, constant-observable **off-diagonal graph-origin tag across
the scale parameter `m`**.  A successful use of common scale has to extract
a new fixed-test consequence of that tag; it cannot follow from the
finite or all-layer support diagrams proved here.

---

## 1. Least failed order and the symmetric graph array

Assume for the structural statements that `r` is a least failed mixing
order.  Thus `T` is mixing of every order `k<r`, and, after passing to a
subsequence of a bad row, the off-diagonal graph joinings

```text
lambda_m = (x |-> (T^(p_i(m))x)_(i<r))_*mu           (1.1)
```

converge weakly to a nonproduct `r`-fold self-joining `lambda`.  Every
proper coordinate marginal of `lambda` is the corresponding product.

Let

```text
V={0,...,r-1},
E={{i,j}: i,j in V},                                 (1.2)
```

where `{i,i}` is allowed and each nonloop is recorded only once.  Define

```text
Z_m(x)=(T^(q_e(m))x)_(e in E),
zeta_m=(Z_m)_*mu.                                    (1.3)
```

There are finitely many coordinates, so a further subsequence has a
cluster joining `zeta` on `X^E`.  For `j in V`, write

```text
Star(j)=({i,j})_(i in V),                             (1.4)
```

ordered by the free endpoint `i`.

### Proposition 1.1 (every star is the original joining)

For every `j in V`,

```text
(pr_(Star(j)))_*zeta=lambda.                          (1.5)
```

#### Proof

For every bounded tensor test `prod_i F_i`, invariance of `mu` gives

```text
int prod_i F_i(T^(p_i(m)+p_j(m))x)dmu(x)
 =int prod_i F_i(T^(p_i(m))x)dmu(x).                 (1.6)
```

Take the chosen limit.  No limit exchange and no positivity of the times
is used.  QED.

The identity (1.5) is stronger than merely putting the support relation on
every row: the complete `X^r` star law is `lambda`.  It is nevertheless a
typed identity.  At cell `{i,j}`, star `j` reads role `i`, while star `i`
reads role `j`.

---

## 2. Complete additive-resonance classification

The following diagonal extraction records all fixed integer relations,
not only pairwise cell collisions.

### Lemma 2.1 (simultaneous integer dichotomy)

After passing to a subsequence, there are a subgroup `D<=Z^r` and a group
homomorphism `b:D->Z` such that, for every `d in Z^r`, exactly one of the
following holds:

```text
d in D:      sum_i d_i p_i(m)=b(d) for all large m;
d notin D:   |sum_i d_i p_i(m)| -> infinity.          (2.1)
```

Moreover

```text
e_i-e_j notin D for i!=j.                            (2.2)
```

#### Proof

Enumerate `Z^r`.  For an integer sequence `a_m`, either one value occurs
infinitely often, in which case pass to a subsequence on which `a_m` is
constant, or every finite set is visited only finitely often after a
subsequence, in which case pass to one on which `|a_m|->infinity`.
Apply this alternative successively to `d dot p(m)` for the countable
enumeration and take the standard diagonal subsequence.  The constant
branch is closed under addition and negation, and its eventual value is
additive, giving `D` and `b`.  Equation (2.2) is (0.1).  QED.

Define the incidence homomorphism

```text
A:Z^E -> Z^V,
(Aa)_v = 2a_({v,v}) + sum_(w!=v) a_({v,w}).           (2.3)
```

Since `q_({i,j})=p_i+p_j`, one has the exact identity

```text
sum_(e in E) a_e q_e(m) = sum_(v in V)(Aa)_v p_v(m). (2.4)
```

### Corollary 2.2 (all pair-sum resonances)

The lattice of bounded integral additive combinations of the common-scale
cell times is

```text
L=A^(-1)(D).                                         (2.5)
```

For `a in L` the combination in (2.4) is eventually the fixed integer
`b(Aa)`; for `a notin L` its absolute value tends to infinity.

The universal, row-independent identities are precisely `ker A`.  They
include

```text
q_(ij)+q_(kl)=q_(ik)+q_(jl),
q_(ii)+q_(jj)=2q_(ij),                               (2.6)
```

whenever the displayed indices make sense.  More generally, every
universal identity is an integral incidence-zero combination.

The identities (2.6) are identities of **compositions of moving powers**.
They do not themselves give a fixed measurable operation combining the
random points at four coordinates.  To turn the first identity into a
coordinate identity, for example, one has to apply powers such as
`T^(q_(kl)(m))` to a coordinate; that is a moving map.  The fixed graph
information visible in an ordinary joining limit is instead described by
bounded differences of two cells.

### Proposition 2.3 (bounded-difference classes are matchings)

Put `e~f` when `q_e(m)-q_f(m)` is bounded.  After the preceding
subsequence it is eventually constant.  If `e!=f` and `e~f`, then the
supports of the two loop-edges are disjoint.  Hence every equivalence
class is a matching in the complete graph with loops, with a loop using
its vertex.

In addition:

1. the loops `{i,i}` lie in pairwise distinct classes;
2. the `r` cells of every `Star(j)` lie in pairwise distinct classes;
3. there are at least `r` classes.

#### Proof

If two different cells share endpoint `i`, write them `{i,j}` and
`{i,k}`.  Then

```text
q_({i,j})-q_({i,k})=p_j-p_k,                         (2.7)
```

whose absolute value tends to infinity by (0.1).  This proves the matching
claim and item 2.  For two loops the difference is `2(p_i-p_j)`, which
also diverges, proving items 1 and 3.  QED.

For a class `C`, choose a representative `e_C`.  There are fixed integers
`c_e`, `e in C`, such that

```text
q_e(m)=q_(e_C)(m)+c_e                                (2.8)
```

for all sufficiently large `m`, with `c_(e_C)=0`.

### Proposition 2.4 (factorization below `r` blocks)

Let `C_1,...,C_k` be different resonance classes with `k<r`.  In `zeta`,
the coordinate blocks belonging to these classes are independent, and
the law on class `C` is the fixed graph block

```text
x |-> (T^(c_e)x)_(e in C).                           (2.9)
```

#### Proof

Set

```text
Phi_C(x)=(T^(c_e)x)_(e in C).                        (2.10)
```

At stage `m`, the selected blocks have the law of

```text
(Phi_(C_l)(T^(q_(e_Cl)(m))x))_(l<=k).                (2.11)
```

Different class representatives have pairwise divergent time
differences.  Mixing of order `k`, which holds because `k<r`, applied to
fixed block observables gives the product of the `k` laws (2.9).  Finite
tensor tests determine the block joining.  QED.

Every star uses `r` different blocks by Proposition 2.3, so Proposition
2.4 stops exactly one block too early.  Proposition 1.1 says that its
`r`-block law is `lambda`, the very joining one is trying to eliminate.
This is the first precise reason that the common-scale collision does not
by itself lower the failed order.

Two representative examples are useful.

* For `p_0(m)=0` and `p_i(m)=3^(i-1)m`, `i>=1`, all unordered pair sums
  are distinct by uniqueness of the base-three digit pattern.  Thus every
  class is a singleton and all different cells separate.
* For `p_i(m)=im`, classes are the antidiagonal matchings `i+j=constant`.
  Exact collisions are abundant, but the loops still occupy `r` different
  classes and each star remains a transversal.

---

## 3. What a hard translated row says at a shared cell

Let `Q_i` be finite sets, let `f_i:X->Q_i`, and suppose `R` is a full-Latin
relation: on `R subset prod_i Q_i`, every coordinate is a deterministic
function of the other `r-1` coordinates.  Write these divisions as `D_i`.
Assume

```text
epsilon_m
 =mu{(f_i(T^(p_i(m))x))_i notin R} ->0.              (3.1)
```

### Lemma 3.1 (uniform translated-row support)

For every integer `a_m`, allowed to depend on `m`,

```text
mu{(f_i(T^(p_i(m)+a_m)x))_i notin R}=epsilon_m.       (3.2)
```

Consequently, all `r` common-scale stars satisfy their hard relation
simultaneously outside a set of measure at most `r epsilon_m`.

#### Proof

Equation (3.2) is invariance of `mu` under `T^(a_m)`.  Apply the union
bound to `a_m=p_j(m)`, `j in V`.  QED.

In the cluster joining `zeta`, at the cell `{i,j}` the two incident stars
therefore give

```text
f_i(x_({i,j}))
 =D_i((f_k(x_({k,j})))_(k!=i)),

f_j(x_({i,j}))
 =D_j((f_k(x_({k,i})))_(k!=j))                      (3.3)
```

almost surely.  The two left sides are different role functions on the
same base point; the two horns on the right are different stars.  There is
no equality between the left sides in (3.3).

More generally, choosing `a_m=t_m-p_i(m)` gives the fully quantified horn
formula

```text
f_i(T^(t_m)x)
 =D_i((f_k(T^(t_m+p_k(m)-p_i(m))x))_(k!=i))          (3.4)
```

with failure probability `epsilon_m`.  For
`t_m=p_i(m)+p_j(m)`, the horn (3.4) stays inside the pair-sum array only
for the role `i` (and, by the symmetric star, for role `j`).  For a third
role `a`, it uses the triple-minus times

```text
p_i+p_j+p_k-p_a,                                    (3.5)
```

which are not common-scale cells in general.  Thus writing the full vector
`(f_0,...,f_(r-1))` at every cell does not make all its components outputs
of one shared external rectangle.

The next construction shows that (3.3) is a genuine typed obstruction and
not a notational inconvenience.

---

## 4. A symmetric one-level stress with identical internal and external hard laws

Let `G=A_5`, or any finite nonabelian perfect group, with normalized
counting measure.  Put `s=r-1` and define

```text
M(x_0,...,x_(s-1))=x_0 x_1 ... x_(s-1).              (4.1)
```

Let `rho` be the uniform graph law on `G^r`:

```text
Z_0,...,Z_(s-1) iid uniform,
Z_s=M(Z_0,...,Z_(s-1)).                              (4.2)
```

Every proper marginal of `rho` is the corresponding product Haar law,
because any missing coordinate is uniquely recovered from the other
`r-1`.  Put

```text
A=G^r,
kappa=rho,
pi_i(a)=a_i.                                         (4.3)
```

For `z in G`, let `K_i(z,.)` be the conditional law of `kappa` given
`pi_i=z`.  Define the lifted hard joining `Lambda` on `A^r` by

```text
Z~rho; conditional on Z,
W_i independently has law K_i(Z_i,.).                (4.4)
```

Then every proper coordinate marginal of `Lambda` is `kappa`-product and

```text
(pi_i(W_i))_(i<r)=Z~rho.                             (4.5)
```

Thus the internal one-site response law under `kappa` and the external
selected response law under `Lambda` are literally the same full-Latin
law `rho`.

### Theorem 4.1 (symmetric star amalgam)

There is a probability law `Omega` on `A^E` such that:

1. every cell has law `kappa`;
2. `W_({i,j})=W_({j,i})` literally, since cells are indexed by unordered
   pairs;
3. every star, ordered by its free endpoint, has law `Lambda`;
4. every family of fewer than `r` distinct cells has product law
   `kappa^(tensor k)`;
5. every cell satisfies the internal graph relation (4.2), and every star
   satisfies the external graph relation (4.5).

#### Construction

Sample independent row secrets

```text
Z^j=(Z_i^j)_(i<r)~rho,          j in V.              (4.6)
```

Independently over cells conditional on these secrets, do the following.
For a nonloop `e={i,j}`, sample `W_e` with law `kappa` conditional on

```text
pi_i(W_e)=Z_i^j,
pi_j(W_e)=Z_j^i.                                    (4.7)
```

For a loop `e={j,j}`, condition only on

```text
pi_j(W_e)=Z_j^j.                                    (4.8)
```

The conditional laws exist and every conditioning value has positive
mass because all one- and two-coordinate marginals of `kappa` are product
Haar.

#### Proof of the assertions

Fix a star center `j` and condition on `Z^j`.  For `i!=j`, the auxiliary
pin `Z_j^i` comes from a different row secret; these pins are independent
uniform variables.  Averaging the two-coordinate conditional law (4.7)
over `Z_j^i` gives exactly `K_i(Z_i^j,.)`.  Different cells use different
auxiliary secrets and independent conditional samples.  The loop has law
`K_j(Z_j^j,.)`.  Hence the conditional star law is the product of the
kernels in (4.4), and its unconditional law is `Lambda`.

Now let `F subset E` with `|F|<r`.  For a fixed row secret `Z^j`, the cells
in `F` use the coordinates

```text
{Z_i^j: {i,j} in F}.                                (4.9)
```

This is a proper coordinate subset of `Z^j`, hence it is product Haar.
The secrets for different `j` are independent, so all pins used by `F`
are mutually independent.  Averaging the independent cellwise
conditional kernels therefore gives `kappa^(tensor |F|)`.  The remaining
claims follow directly from (4.3), (4.5), and the use of unordered cells.
QED.

### Proposition 4.2 (no role alignment, mediality, or abelian phase)

The stress in Theorem 4.1 has the following properties.

1. If measurable maps `theta_i:G->Y` and `theta_j:G->Y` satisfy

   ```text
   theta_i(pi_i(W))=theta_j(pi_j(W))     kappa-a.s.   (4.10)
   ```

   for `i!=j`, then the common random variable is almost surely constant.
2. The operation `M` is nonmedial.
3. If `H` is an abelian group and maps `alpha_0,...,alpha_s:G->H` satisfy

   ```text
   alpha_s(x_0...x_(s-1))
     =c+sum_(i<s)alpha_i(x_i)                         (4.11)
   ```

   for every input, then all `alpha_i` are constant.

#### Proof

Distinct coordinates of `kappa=rho` are independent.  Equal independent
random variables are constant, proving item 1.

Choose noncommuting `a,b in G`.  In an `s by s` input matrix put `a` at
position `(0,1)`, `b` at `(1,0)`, and the identity elsewhere.  Row-first
evaluation of `M` gives `ab`, while column-first evaluation gives `ba`.
This proves item 2.

For item 3, set all inputs but one equal to the identity.  Each `alpha_i`
is a translate of `alpha_s`.  Substitution with two nonidentity inputs
then shows that

```text
h(x)=alpha_s(x)-alpha_s(e)                           (4.12)
```

is a homomorphism from `G` to the abelian group `H`.  Since `G=A_5` is
perfect, `h` is trivial, and so are all Pexider components after their
constants are removed.  QED.

### Corollary 4.3 (invariant Bernoulli lift)

Take independent copies of the entire finite array `Omega` at times
`n in Z`.  For each cell `e`, collect its names into a process
`x_e in A^Z`, and let `T` be the shift on `(A^Z,kappa^Z)`.  The resulting
law is an invariant self-joining with:

* Bernoulli diagonal action;
* every star law equal to `Lambda^Z`;
* product law on every family of fewer than `r` cell systems;
* the internal and external `A_5` relations holding at every time.

For a resonance-free row, this invariant joining satisfies every fixed
symmetry, marginal, and lower-order constraint listed in Sections 1--3.
It is not an off-diagonal graph limit of this Bernoulli shift: that shift
is mixing of all orders.  The construction is a stress on the claimed
diagrammatic implication, not a counterexample to multiple mixing.

---

## 5. An invariant stress for every matching resonance pattern

The internal hard law in Section 4 is useful for the resonance-free case.
The next construction shows separately that arbitrary bounded graph
offsets do not align the **external** typed roles.

Let `P` be any partition of `E` into matchings.  For each class `C`, choose
integers `c_e`, `e in C`.  These are precisely the formal data supplied by
Proposition 2.3 and (2.8).  Let `rho` be the graph law of any finite
`r`-ary quasigroup relation, including the nonmedial `A_5` relation above.

Set

```text
X=G^(V times Z),
mu=(uniform product law),
(Tx)_a(n)=x_a(n+1),
f_a(x)=x_a(0).                                       (5.1)
```

### Theorem 5.1 (resonance-block realization)

There is an invariant joining of processes `(X_C)_(C in P)` such that:

1. every `X_C` has law `mu`;
2. any family of fewer than `r` different class processes is independent;
3. for a cell `e in C`, put `X_e=T^(c_e)X_C`; this gives every required
   fixed graph identity inside a resonance class;
4. for every center `j` and every `n in Z`,

   ```text
   (f_i(T^n X_({i,j})))_(i<r)~rho                   (5.2)
   ```

   and in fact lies in the hard relation almost surely;
5. the diagonal action on the complete joining is Bernoulli.

#### Construction and proof

For every `j in V,n in Z`, sample independently over `(j,n)` a row secret

```text
Z^(j,n)=(Z_i^(j,n))_(i<r)~rho.                       (5.3)
```

For every oriented incidence consisting of an endpoint `i` of the edge
`e={i,j} in C`, prescribe

```text
(X_C)_i(n+c_e)=Z_i^(j,n),       n in Z.              (5.4)
```

Because `C` is a matching, a component track `(C,i)` receives at most one
prescription.  Fill every unprescribed track by an independent iid uniform
sequence.

Within one class, different prescribed component tracks use different row
secrets, since the edges of the class have disjoint endpoints.  Hence all
component tracks of `X_C` are independent iid uniform and `X_C~mu`.

Let `D subset P`, `|D|<r`.  A fixed row secret `Z^(j,n)` contributes at
most one coordinate to each class and therefore fewer than `r` coordinates
to the processes in `D`.  Every proper marginal of `rho` is product Haar.
Thus all source tracks used by the classes in `D` are independent, proving
item 2.

By (5.4), for `e={i,j}`,

```text
f_i(T^n X_e)
 =f_i(T^(n+c_e)X_C)
 =(X_C)_i(n+c_e)
 =Z_i^(j,n).                                        (5.5)
```

This proves (5.2).  Stationarity follows by replacing every source index
`n` by `n+1`.  Across all classes every source coordinate track
`(j,i)` is used exactly once; the remaining output tracks are independent
fillers.  Up to fixed shifts of individual tracks, the complete joining is
therefore an invertible relabeling of an iid sequence of finite-alphabet
source vectors.  Its diagonal action is Bernoulli.  QED.

For the antidiagonal collision pattern `i+j=constant`, Theorem 5.1 puts
all exact collisions into one class process and still keeps the roles
typed: different incident rows read different component tracks of that
same process.  The construction has product one-site component law rather
than the internal hard law of Section 4.  It is sufficient to show that
bounded additive resonances and invariant graph blocks alone do not
create role alignment.

---

## 6. The all-depth commutative simplex: no cycle obstruction

This section audits repeated same-scale collision rather than only the
pair-sum layer.  It gives the stronger stress requested by the common-scale
mechanism: the internal and external operations are the same nonmedial
operation at **every** depth.

Take `r=3` and a finite nonabelian group `G` with Haar counting measure.
The hard law is

```text
rho=Law(A,B,C),       A,B iid Haar,       C=AB.       (6.1)
```

Index sites by triples `(i,j,k) in N^3`.  Let

```text
(A_(i,j,k))_(i,j,k>=0),
(B_(i,j,0))_(i,j>=0)                                 (6.2)
```

be mutually independent Haar variables.  For `k>=1`, define recursively

```text
B_(i,j,k)
 =A_(i,j,k)^(-1) A_(i+1,j,k-1) B_(i,j+1,k-1),
C_(i,j,k)=A_(i,j,k)B_(i,j,k).                        (6.3)
```

The recursion is triangular in `k`, so it defines one probability field
on all of `N^3`.  Iterating it gives the explicit word

```text
B_(i,j,k)
 =A_(i,j,k)^(-1)A_(i+1,j,k-1)
  A_(i,j+1,k-1)^(-1)A_(i+1,j+1,k-2)
  ...
  A_(i,j+k-1,1)^(-1)A_(i+1,j+k-1,0)
  B_(i,j+k,0),                                       (6.4)
```

with the factors in the displayed order.

### Theorem 6.1 (projectively consistent nonmedial count-simplex field)

The field (6.2)--(6.3) has all of the following properties.

1. At every site, `(A_(i,j,k),B_(i,j,k),C_(i,j,k))` has law `rho`.
2. For every parent `(i,j,k-1)`, `k>=1`, the typed child star

   ```text
   (A_(i+1,j,k-1),
    B_(i,j+1,k-1),
    C_(i,j,k))                                       (6.5)
   ```

   also has law `rho`, and its hard equation is exact.
3. On every layer

   ```text
   Delta_d={(i,j,k):i+j+k=d},                        (6.6)
   ```

   the full site states at any two different sites are independent.
4. The laws at all finite depths are marginals of this one infinite field.
   A site depends only on its count vector, so all permutations of a path
   of coordinate increments meet literally at the same site.

#### Proof

In (6.4), the terminal boundary variable `B_(i,j+k,0)` is Haar and is
independent of every displayed `A`.  Hence `B_(i,j,k)` is Haar conditional
on all the `A` variables.  In particular `A_(i,j,k)` and `B_(i,j,k)` are
independent Haar, proving item 1.

Multiplying (6.3) on the left by `A_(i,j,k)` gives

```text
C_(i,j,k)
 =A_(i+1,j,k-1)B_(i,j+1,k-1).                       (6.7)
```

The first factor in (6.7) does not occur in the word for the second: every
`A` in `B_(i,j+1,k-1)` has second index at least `j+1`.  The two factors
are therefore independent Haar.  This proves item 2.

For item 3, take distinct sites

```text
u=(i,j,k),       v=(i',j',k'),
i+j+k=i'+j'+k'=d.                                   (6.8)
```

If `i!=i'`, their words (6.4) end in the different independent boundary
keys

```text
B_(i,d-i,0),       B_(i',d-i',0).                    (6.9)
```

Conditional on the entire `A` field, `B_u` and `B_v` are therefore
independent Haar.  This remains true jointly with the observed fresh
variables `A_u,A_v`, so the two site states are independent.

Suppose `i=i'`.  Then `j+k=j'+k'`.  After interchanging `u,v`, write

```text
k'=k+delta,
j'=j-delta,             delta>=1.                    (6.10)
```

Iterating (6.3) only `delta` times expresses `B_v` as

```text
B_v=L A_(i+1,j-1,k) B_u,                             (6.11)
```

where `L` is a word in other `A` variables (and includes the observed
factor `A_v^(-1)`).  The displayed factor

```text
H=A_(i+1,j-1,k)                                      (6.12)
```

does not occur in `A_u`, `A_v`, or the word (6.4) for `B_u`: the
second indices in the latter start at `j`, while `H` has second index
`j-1`.  Hence `H` is a fresh Haar variable independent of
`(A_u,B_u,A_v)` and of all other factors in (6.11).  Conditional on
everything except `H`, equation (6.11) makes `B_v` Haar.  Since
`(A_u,B_u,A_v)` already has product Haar law, the two site states are
independent.  This completes item 3.  Item 4 is immediate from the single
triangular construction on `N^3`.  QED.

The operation in (6.1) is nonmedial whenever `G` is nonabelian: the
two-by-two matrix with off-diagonal entries `a,b` gives `ab` under
row-first evaluation and `ba` under column-first evaluation.  Thus the
complete commutative count-simplex geometry does not force mediality.

### Corollary 6.2 (invariant process lift)

Take iid copies of the entire count-simplex field at ordinary times
`n in Z` and collect each site into a `G^3`-valued process.  The diagonal
ordinary-time shift is Bernoulli, every site process has the same marginal,
every two sites on a fixed layer are independent systems, and (6.5) holds
coordinatewise at every time.  Hence invariance and even all-order mixing
of the diagonal action on this abstract hierarchy do not remove the
nonmedial typed stress.

This process hierarchy is not claimed to arise from the maps
`T^(sum_i c_i p_i(m))` of one fixed base point.  That missing graph-origin
compatibility is exactly the remaining distinction.

For comparison, if the internal hard requirement is dropped, an even
simpler all-arity construction exists.  Let `(Z^a)_(a in Z^r)` be iid with
law `rho` and define a site vector

```text
W_b=(Z_i^(b-e_i))_(i<r).                             (6.13)
```

Then for every parent `a`,

```text
(pi_i(W_(a+e_i)))_(i<r)=Z^a~rho.                    (6.14)
```

Every family of fewer than `r` distinct sites is product, because any
source `Z^a` contributes at most that many of its proper-wise independent
coordinates.  Formula (6.13) respects every axis permutation and every
common-addition collision.  The triangular field (6.3) shows that, at
arity three, one can impose the same internal hard law as well.

---

## 7. Exact surviving consequence and the remaining origin question

The common-scale route has therefore produced the following rigorous
positive package for an actual least-order off-diagonal cluster:

```text
(i)   every star projection of zeta is exactly lambda;
(ii)  bounded cell resonances are fixed graph blocks and form matchings;
(iii) every <r family of resonance blocks is product;
(iv)  all hard row errors are uniform under arbitrary moving common
      translations;
(v)   all universal additive identities are the incidence kernel ker A.
                                                               (7.1)
```

The package (7.1), even augmented by identical internal/external
nonabelian full-Latin laws and by all-depth count-simplex consistency, has
the explicit stresses of Sections 4--6.  Therefore none of the following
is a consequence of (7.1):

```text
theta_i(f_i(x))=theta_j(f_j(x)) at a shared cell;
a common external scalar rectangle;
mediality of the response operation;
a nontrivial abelian Pexider phase;
a nontrivial pairwise common role factor;
or a compact/eigen factor of the diagonal action.                  (7.2)
```

What distinguishes the actual array from every stress above is not a
further finite support identity.  It is the fact that for one fixed
transformation and one fixed observable vector,

```text
x_e^(m)=T^(p_i(m)+p_j(m))x                           (7.3)
```

for all cells and all scales, and that the scale-`m` graph measures, not
just one cluster law, are linked to the original row graph measures.
Universal identities such as (2.6) implement this link only through
moving powers.  Passing them through a weak joining limit requires a
fixed-test continuity, a diagonal-versus-iterated limit theorem, or a
strong decoder uniform in `m`; none is supplied by qualitative mixing.

Thus the precise open step for this approach is:

```text
Extract from the cross-scale graph origin (7.3) a fixed measurable
identity which is not already a consequence of the typed star support,
and which aligns two role factors at a shared cell or produces a fixed
nonmixing factor.                                                   (7.4)
```

The statement (7.4), without a new quantitative or compactness mechanism,
is an order-reduction statement of conjecture strength.  The present note
does not assume it.

---

## 8. Quantifier, convergence, and circularity audit

1. All times are arbitrary signed integers.  No ordering or positivity is
   used.  The resonance extraction applies to the original subsequence of
   the chosen cluster row.
2. Lemma 2.1 classifies countably many fixed integral coefficient vectors
   simultaneously.  Coefficients depending on `m` are not silently frozen.
3. Proposition 2.4 uses order-`k` mixing only for `k<r` fixed block
   observables.  A whole star has `r` classes and is never declared
   product.
4. The hard relation is propagated under moving translations only through
   the exact invariance identity (3.2).  No moving observable is inserted
   into a mixing limit.
5. The finite stresses have every `<r` cell marginal product; pairwise
   independence is not promoted to joint independence.
6. The `A_5` stress has the same internal and external scalar graph law,
   all divisions, and literal cell symmetry.  Its failure of mediality is
   therefore genuinely typed, not caused by different operations.
7. The all-layer recursion (6.3) is one infinite construction, so its
   finite layers are projectively consistent.  The pairwise-independence
   proof explicitly handles the shared boundary key on a layer.
8. The invariant lifts are self-joining stresses, not off-diagonal limits.
   Since their base shifts mix of all orders, no counterexample to
   Rokhlin's assertion is claimed.
9. No abelian phase is inferred from a general Latin law.  Proposition 4.2
   instead proves that the chosen perfect-group stress has no nontrivial
   coordinatewise abelian Pexider quotient.
10. No diagonal limit is exchanged with an iterated limit, and no rate of
    mixing or convergence is assumed.

---

## 9. Registry ledger

### Proposed mechanism

Use the exact symmetry
`T^(p_i(m)+p_j(m))=T^(p_j(m)+p_i(m))`, together with a hard relation on
every translated marked row, to align the two role values read at a shared
cell and force a shared rectangle, mediality, an abelian quotient, or a
fixed factor.

### Strongest rigorously proved lemmas

The complete resonance lattice is `A^(-1)(D)` (Lemma 2.1 and Corollary
2.2).  Bounded-difference cell classes are matchings; there are at least
`r`, every star is a transversal of `r`, and any `<r` classes factor at a
least failed order (Propositions 2.3--2.4).  Every common-scale star has
exactly the original joining law (Proposition 1.1), and hard errors hold
simultaneously on all translated stars (Lemma 3.1).

Theorem 6.1 gives a projectively consistent all-depth `r=3` field with the
same nonabelian internal and external full-Latin law and pairwise product
site marginals on every layer.

### Exact unresolved step

Derive from the cross-scale, one-`T`, fixed-observable graph origin a
fixed-test identity that aligns two role factors at a common cell.  The
universal additive identities act through moving powers and do not survive
as fixed coordinate maps merely by weak compactness.

### Strength classification

The resonance and all-layer support consequences are strictly weaker than
the conjecture, as witnessed by explicit finite and invariant Bernoulli
models.  The remaining origin-sensitive alignment statement would remove
the least failed order and is therefore theorem-strength unless a new
mechanism proves it.

### Concrete tests

Resonance-free Sidon rows; arithmetic-progression antidiagonal collisions;
arbitrary matching partitions with fixed graph offsets; the perfect group
`A_5`; the one-level symmetric star amalgam; the invariant resonance-block
process; and the triangular all-depth count-simplex recursion.

### Adversarial objections remaining

The stresses do not have off-diagonal graph origin from one mixing
automorphism.  Conversely, the actual graph origin has not yet yielded a
fixed map beyond bounded-difference blocks.  Exact additive identities
involving several divergent exponents require moving transformations, and
qualitative mixing gives no uniformity for those moving tests.

**Status:** completed as a common-scale resonance and all-depth typed
collision audit.  The proposed finite/all-layer route is blocked by the
explicit nonmedial stresses; reopen only with a new cross-scale
constant-`T`, constant-observable identity.
