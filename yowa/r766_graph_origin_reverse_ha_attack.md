# R-766B: literal graph-origin reverse-`HA` attack

## 0. Verdict

The literal off-diagonal graph provenance can be retained all the way to
the unresolved scalar, but it does not presently prove its decay.  The
result of this attack is a strict minimal obstruction, not a renamed gate.

Let `kappa` be a cluster of one separated matching row of the same
transformation `T`.  In the loopless surjective non-all-two sector, choose
the singleton `Q`-leaf.  After removing all proper faces, the reverse-`HA`
tail has the exact form

```text
J_n(kappa)
 =product_(a<r) int g_(a,n)dmu
  +<U^[q_w(n)]f_y, K_(kappa,f_*) h_n>,              (0.1)

K_(kappa,f_*)=P_0 M_(f_*) V_kappa P_top.            (0.2)
```

Here `f_*` is the unique leaf occurrence, `y` is its mate in the matching,
`w` is the other endpoint label, `V_kappa` is the conditional operator of
the literal graph cluster, and `h_n` is the tensor of the centered moving
quadratic payloads on the other `r-1` matching coordinates.  Both vectors
in the last pairing of (0.1) are weakly null.  The missing assertion is
exactly the decay of this synchronized weak--weak coefficient.

Five proposed shortcuts can now be decided sharply.

1. A graph row approximating `kappa` may indeed be chosen **after** `n`.
   A diagonal tracking lemma below shows that every nonzero tail would then
   give a nonzero diagonal of the original literal `2r`-occurrence graph
   moment.  This preserves provenance, but lower-order mixing still does not
   control that diagonal.
2. Compactness of the leaf-weighted operator (0.2) is not a smaller local
   consequence of graph origin.  For a mixing `T` and a pure joining with
   product proper marginals,

   ```text
   K_(kappa,f_*) compact for one nonzero bounded f_*
       iff kappa=mu^[r].                              (0.3)
   ```

   Thus this compactness route already eliminates the entire order-`r`
   graph-cluster defect.
3. Fixed finite cylinders do not make graph convergence uniform on the
   moving orbit.  A literal Bernoulli graph row below has product cluster,
   pointwise convergence on every fixed cylinder tensor, and moving
   full-top cylinder tests whose diagonal graph error is exactly one.  This
   is a quantifier stress only; its actual reverse-`HA` tail is zero.
4. The decoupled table obtained from (0.1) is automatically a separated
   Hilbert/WAP table and both of its iterated limits are zero.  The desired
   value is its diagonal.  The matrix `delta_(kn)` shows that WAP gives no
   diagonal decay.
5. The direct Cauchy--Schwarz opening replaces (0.1) by the positive form
   `<h_n,K^*K h_n>`.  It consumes the unique centered leaf into a square and
   passes to a relative-square joining with two remote copies.  Positivity
   alone does not kill a weakly-null diagonal.  The raw occurrence budget is
   larger, not smaller; this is a bookkeeping warning about that direct
   opening, not a theorem excluding a subtler cancellation argument.

Consequently `G_PG-HA` remains open.  Its exact scoped obstruction is a
nonzero synchronized coefficient in (0.1), equivalently a nonzero
cluster-tracking diagonal of the original literal graph moments.  No
positive graph-origin counterexample and no multiple-mixing theorem is
obtained.

---

## 1. Literal graph origin and the singleton chart

Fix `r>=5`.  Let `T` be mixing of every order below `r`, and let

```text
lambda_m
 =(T^[p_0(m)],...,T^[p_(r-1)(m)])_*mu              (1.1)
```

be a pairwise-separated one-`T` graph row.  Pass to one ordinary subsequence
`m_j` such that

```text
lambda_(m_j) -> kappa                              (1.2)
```

weakly on bounded tensor tests.  Every proper marginal of `kappa` is
product by the lower-order mixing hypothesis.  No arbitrary pure joining
is substituted for (1.2).

Let `O=[r] times {0,1}`, let `P=ker A` be the matching partition, and put
`Q=ker theta`.  Assume that `theta:O->[r]` is surjective, non-all-two and
loopless:

```text
P meet Q=hat 0.                                    (1.3)
```

The incidence graph has a singleton `Q`-vertex `v`.  Write

```text
theta^(-1){v}={x_*},
a_*=A(x_*),
A^(-1){a_*}={x_*,y},
w=theta(y).                                        (1.4)
```

Looplessness gives `w!=v`.  Normalize the second row by the common shift

```text
q_j(n)=p_j(n)-p_v(n).                              (1.5)
```

For the edge `a` of `P`, define

```text
g_(a,n)
 =product_(x in A^(-1){a}) U^[q_(theta(x))(n)]f_x. (1.6)
```

Then the leaf edge is

```text
g_(a_*,n)=f_* U^[q_w(n)]f_y.                       (1.7)
```

The literal two-row moment is

```text
F(m,n)
 =int_X product_(a<r)U^[p_a(m)]g_(a,n)dmu,         (1.8)
```

and the graph-cluster identity is exactly

```text
J_n(kappa)=int_(X^[r])product_(a<r)g_(a,n)(z_a)d kappa
           =lim_(j->infinity)F(m_j,n)              (1.9)
```

for every fixed `n`.  This is the reverse-`HA` order.  Formula (1.9), not
an abstract Markov surrogate, is used throughout the attack.

### Lemma 1.1 (graph approximation may be chosen after the moving test)

For every sequence `n_l->infinity`, there is a strictly increasing sequence
`j_l` such that

```text
|F(m_(j_l),n_l)-J_(n_l)(kappa)|<1/l.               (1.10)
```

For each fixed `n_l`, any finite collection of additional requirements which
is eventually valid in the matching-row variable `m` can be imposed
simultaneously.

#### Proof

For one fixed `n_l`, the integrand in (1.9) is one fixed bounded tensor
test on `X^[r]`.  Convergence (1.2) therefore supplies a tail index after
which its error is below `1/l`.  Choose that index after `j_(l-1)` and
after the finitely many legality thresholds.  QED.

It follows that

```text
limsup_n |J_n(kappa)|>0                            (1.11)
```

if and only if some subsequence has a cluster-tracking diagonal satisfying
(1.10) on which `|F(m_(j_l),n_l)|` stays bounded away from zero.  The
forward direction uses Lemma 1.1; the reverse direction is the triangle
inequality.  This is the exact literal-provenance form of the obstruction.

The lemma does not prove decay.  On the selected diagonal, (1.8) still has
`2r` occurrence lines.  The matching row is much farther out than every
fixed second-row test used to choose it, but the second row itself now
moves with the chosen test.  Mixing through order `r-1` supplies no theorem
for that synchronized `2r`-occurrence moment.

---

## 2. Exact leaf-weighted conditional form

Let

```text
V_kappa:L2(mu^[r-1])->L2(mu),
V_kappa h(z_(a_*))
 =E_kappa(h(z_(-a_*)) | z_(a_*)).                  (2.1)
```

Let `P_top` be the tensor product of the centered projections on the
remote `r-1` coordinates, and let `P_0` be the centered projection in the
leaf-edge coordinate.

Because every incidence edge is loopless and every `f_x` is centered,
twofold mixing gives

```text
int g_(a,n)dmu ->0                                 (2.2)
```

for every `a`.  If `a!=a_*`, neither endpoint of that edge has label `v`.
For every fixed bounded test `phi`, threefold mixing gives

```text
int phi g_(a,n)dmu ->0.                            (2.3)
```

Thus the centered remote tensor

```text
h_n
 =tensor_(a!=a_*)[g_(a,n)-int g_(a,n)dmu]          (2.4)
```

is bounded and weakly null in `L2(mu^[r-1])`.  Also

```text
x_n=U^[q_w(n)]f_y ->0 weakly in L2_0(mu).          (2.5)
```

Indeed, against an elementary remote tensor the pairing with (2.4)
factorizes into `r-1` scalar pairings, each tending to zero by (2.3).
The norms of all factors, hence of `h_n`, are uniformly bounded.  Finite
sums of elementary tensors are dense in the product `L2` space, so this
proves weak convergence against an arbitrary `L2` test.

Product proper marginals give the exact top decomposition

```text
int product_a g_(a,n)d kappa
 =product_a int g_(a,n)dmu
  +int product_a(g_(a,n)-int g_(a,n)dmu)d kappa.   (2.6)
```

Every mixed nonempty proper-face term is zero, not merely small.  In the
full-top term, the scalar mean subtracted from (1.7) pairs to zero against
`V_kappa h_n`.  Therefore, for real payloads,

```text
J_n(kappa)
 =product_a int g_(a,n)dmu
  +<x_n,K_(kappa,f_*)h_n>,                         (2.7)

K_(kappa,f_*)=P_0 M_(f_*)V_kappa P_top.            (2.8)
```

The complex version only inserts the appropriate conjugate in the
multiplication operator.  The first term in (2.7) tends to zero by (2.2).
Hence the conclusion of `G_PG-HA` for these fixed data is precisely

```text
<x_n,K_(kappa,f_*)h_n> ->0.                        (2.9)
```

Both sides of the pairing are weakly null.  Boundedness of the Markov
operator cannot replace either by its weak limit.

---

## 3. Leaf-weighted compactness collapses to productness

The tempting improvement over R-507 Proposition 3.1 is to ask only for
compactness after multiplication by the unique leaf factor.  It is still
too strong.

### Proposition 3.1 (compactness-collapse theorem)

Let `T` be mixing, let `kappa` be a diagonally invariant `r`-fold joining
with product proper marginals, and let `0!=f in L_infinity(mu)`.  Then

```text
P_0 M_f V_kappa P_top is compact
          iff V_kappa P_top=0
          iff kappa=mu^[r].                         (3.1)
```

This applies in particular when `kappa` has the literal graph origin
(1.2).

#### Proof

Diagonal invariance makes `V_kappa` an intertwiner.  On the full remote
top space put

```text
R=U_0^[tensor(r-1)].                               (3.2)
```

Then

```text
V_kappa R^k=U_0^k V_kappa.                         (3.3)
```

The representation `R` is mixing: this is immediate on elementary
centered tensors from mixing of `U_0`, and density gives the general case.

Suppose `K=P_0M_fV_kappa P_top` is compact.  Take `h` in the remote top
space and put `v=V_kappa h in L2_0(mu)`.  Since `R^k h->0` weakly,
compactness gives

```text
||K R^k h||_2 ->0.                                 (3.4)
```

On the other hand, (3.3) gives

```text
K R^k h=P_0(f U^k v).                              (3.5)
```

Mixing, first for bounded squares and then by truncation, yields

```text
||P_0(f U^k v)||_2^2
 =int |f|^2 U^k|v|^2dmu-|int f U^k v dmu|^2
 ->||f||_2^2||v||_2^2.                             (3.6)
```

For completeness, the only function in (3.6) not automatically in `L2`
is `|v|^2 in L1`.  Put `G_N=min(|v|^2,N)`.  Mixing applies to
`|f|^2,G_N in L2`, while the replacement error is bounded, uniformly in
`k`, by

```text
||f||_infinity^2 |||v|^2-G_N||_1.                 (3.7)
```

Letting first `k` and then `N` tend to infinity proves (3.6).  The scalar
term there tends to zero by the ordinary `L2` mixing coefficient because
`v` is centered.

Equations (3.4)--(3.6) and `f!=0` force `v=0`.  Hence
`V_kappa P_top=0`.  Conversely this equality makes `K=0`.

Finally, expand arbitrary bounded coordinate tests into their means and
centered parts.  Product proper marginals already evaluate every proper
face as under `mu^[r]`; the only possible defect is the full centered
moment.  For centered `phi_0,...,phi_(r-1)`, that moment is exactly

```text
<phi_(a_*),
  V_kappa tensor_(a!=a_*)phi_a>.                   (3.8)
```

Thus `V_kappa P_top=0` kills every full centered tensor moment.  Together
with the already-product proper faces, this makes every bounded tensor
test agree with `mu^[r]`; such tests determine the joining.  Conversely the
product joining plainly has `V_kappa P_top=0`.  QED.

Thus leaf-weighted compactness is not an origin-sensitive intermediate
lemma.  For every nonproduct pure joining, including any hypothetical
nonproduct graph cluster, (2.8) is noncompact for every nonzero leaf
payload.  The genuinely weaker target would be norm decay only on the
specific sequence `h_n`, or still more weakly the scalar decay (2.9).
Neither follows from compactness theory without already proving
productness.

---

## 4. Finite cylinders do not make graph convergence orbit-uniform

There is an exact literal graph stress for the needed quantifier.  Let `T`
be the fair two-sided Bernoulli shift and let

```text
lambda_m=(Id,T^m,T^[2m],...,T^[(r-1)m])_*mu.       (4.1)
```

Then `lambda_m->mu^[r]`.  For a finite set `S subset Z`, write

```text
chi_S(x)=product_(t in S)x_t.                       (4.2)
```

Choose nonempty finite sets `S_0,...,S_(r-1)` whose symmetric difference
is empty.  For even `r`, take every `S_a={0}`.  For odd `r>=5`, take

```text
S_0={0}, S_1={1}, S_2={0,1},
S_a={2} for 3<=a<r.                                (4.3)
```

Every character is centered.  Define the moving full-top cylinder tensor

```text
Phi_n(z_0,...,z_(r-1))
 =product_(a<r)U^[-an]chi_(S_a)(z_a).              (4.4)
```

At the diagonal graph row,

```text
int Phi_m d lambda_m
 =int product_a chi_(S_a)dmu=1.                    (4.5)
```

For each fixed `n`, once `m-n` is large the translated finite supports
`S_a+a(m-n)` are pairwise disjoint.  Bernoulli independence and centering
then give

```text
int Phi_n d lambda_m=0,
int Phi_n dmu^[r]=0.                                (4.6)
```

Consequently

```text
lambda_m ->mu^[r] on every fixed tensor test,
sup_n |int Phi_n d(lambda_m-mu^[r])|=1.             (4.7)
```

All functions in (4.4) are translates of fixed finite cylinders, and
(4.1) is a literal separated graph row of one all-orders-mixing `T`.
This proves that graph convergence plus finite-cylinder syntax has no
orbit-uniform upgrade.

The scope is essential.  The test (4.4) is not asserted to be the R-507
split-quadratic non-all-two chart, and its cluster is product.  It does not
refute (2.9).  It only blocks the step which would approximate all moving
`h_n` uniformly by first fixing a cylinder space or one graph tail.

---

## 5. Spectral and WAP factorization audits

Equation (3.3) gives the exact spectral information carried by the pure
joining.  A nonproduct `kappa` produces a nonzero intertwiner

```text
V_kappa P_top:
 U_0^[tensor(r-1)] -> U_0.                          (5.1)
```

Therefore spectral disjointness of `U_0` and
`U_0^[tensor(r-1)]` would force `kappa=mu^[r]` and prove (2.9).  Ordinary
mixing does not imply that disjointness: for a Bernoulli shift the centered
Koopman representation has Lebesgue spectral components which overlap its
tensor powers.  Literal graph origin says in addition that the joining
coefficients in (5.1) are limits of the graph moments (1.8); it does not
make the intertwiner compact or spectrally zero.

There is also an automatic WAP statement which is insufficient.  Decouple
the two synchronized occurrences in (2.9) and put

```text
B(k,n)=<U^[q_w(k)]f_y,K_(kappa,f_*)h_n>.            (5.2)
```

This is a separated Hilbert table, hence WAP.  For fixed `n`, the first
vector tends weakly to zero; for fixed `k`, `h_n->0` weakly and boundedness
of `K` gives the same conclusion.  Thus both iterated limits of (5.2) are
zero.  But

```text
J_n(kappa)=o(1)+B(n,n).                             (5.3)
```

WAP controls iterated limits, not the diagonal.  The Hilbert table

```text
<e_k,e_n>=delta_(kn)                                (5.4)
```

has both iterated limits zero and diagonal one.  Formula (5.4) is only the
exact functional-analytic warning; it is not asserted to come from the
literal graph cluster in (1.2).

Hence a spectral coefficient or reflexive factorization of the decoupled
table does not prove reverse-`HA`.  One needs an origin-specific statement
which excludes diagonal synchronization in the particular coefficient
(2.9).

---

## 6. Audit of the direct Cauchy--Schwarz opening

Applying Cauchy--Schwarz to (2.9) gives

```text
|<x_n,K h_n>|^2
 <=||x_n||_2^2 <h_n,K^*K h_n>.                     (6.1)
```

The operator `K^*K` is positive, but positivity does not send a weakly-null
sequence to zero: the identity and an orthonormal sequence are the basic
counterexample.  Compactness of `K^*K` would be equivalent to compactness
of `K`, which by Proposition 3.1 already forces `kappa` to be product.

With `K=P_0M_(f_*)V_kappa P_top` and `h=P_top h`, the exact quadratic form is

```text
<h,K^*K h>
 =int |f_*|^2|V_kappa h|^2dmu
   -|int f_* V_kappa h dmu|^2.                     (6.2)
```

The first term in (6.2) is the weighted relative-square term on two remote
copies joined over the leaf-edge coordinate; the second is the rank-one
centering correction.  For an upper bound one may drop the correction,
equivalently drop `P_0` after Cauchy--Schwarz.  Each copy of `h_n` contains
`2(r-1)` moving occurrence functions, so this raw upper-bound expansion
contains `4(r-1)` remote occurrences.  The unique centered leaf factor has
become the weight `|f_*|^2`, whose mean is nonzero.  Thus this direct
relative-square bound consumes rather than exposes the singleton, and it
is not an ordinary separated `r`-coordinate graph cluster to which
lower-order mixing applies.

Opening (1.8) by Cauchy--Schwarz before taking the cluster has the same
defect: it duplicates every nonleaf factor and loses the linear centered
leaf.  The direct inequality therefore supplies no reduction to fewer than
`r` moving groups.

This occurrence count is only a typing and bookkeeping statement about the
displayed direct opening.  It does not prove that every possible iterated
Cauchy--Schwarz, van der Corput, or cancellation argument must fail.  Any
such stronger argument would need an additional identity controlling the
relative-square term; none is supplied by (6.1) alone.

---

## 7. Exact remaining obstruction and handoff

The attack produces the following ledger.

```text
literal separated one-T graph cluster kappa
 -> representation (1.9) and after-n tracking (1.10);          PROVED

loopless singleton non-all-two chart
 -> synchronized leaf coefficient (2.7);                       PROVED

leaf-weighted top operator compact
 -> kappa product;                                              PROVED,
                                                     too strong

finite-cylinder graph convergence
 -> uniform control on moving cylinder orbit;                   FALSE,
                                            literal Bernoulli stress

spectral disjointness U_0 vs U_0^[tensor(r-1)]
 -> kappa product and reverse-HA decay;                          PROVED
                                                     conditionally

mixing below r
 -> that spectral disjointness;                                 FALSE
                                     in general (Bernoulli overlap)

decoupled Hilbert/WAP table B(k,n)
 -> diagonal B(n,n) tends to zero;                              FALSE

direct Cauchy--Schwarz at the singleton
 -> a licensed lower-order graph moment;                        NOT DERIVED,
                                  raw relative-square budget grows

literal graph origin + loopless singleton chart
 -> coefficient (2.9) tends to zero, i.e. G_PG-HA;              OPEN.
```

The strict minimal obstruction is therefore the following, without giving
it a new gate name:

```text
there exist a literal nonproduct graph cluster kappa, a loopless
singleton incidence chart, frozen centered payloads, and n_l->infinity
such that

|<U^[q_w(n_l)]f_y,
   P_0 M_(f_*)V_kappa P_top h_(n_l)>| >=epsilon.     (7.1)
```

By Lemma 1.1, (7.1) is equivalent to a nondecaying cluster-tracking
diagonal of the original physical moments, with the approximating graph
row chosen only after the current `n_l` is known.  Ruling out (7.1) is
exactly the still-open reverse-`HA` assertion.  The report neither assumes
it nor constructs it.

No claim about `G_PG-cycle-swap`, later swaps, fusion, release, or the full
multiple-mixing theorem is made here.
