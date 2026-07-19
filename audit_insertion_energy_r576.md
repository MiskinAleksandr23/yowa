# R-576: independent adversarial audit of the R-572 insertion-energy stress

## 0. Audit verdict

The mathematical claims of R-572 survive the audit with their stated
scope.  No genuine error in `insertion_energy_flow_r572.md` was found, so
that file was not patched.

The following are accepted exactly:

1. the finite high-temperature current identity and the two exact
   Edwards--Sokal/random-cluster insertion probabilities;
2. the parallel-path separation between a positive partition ratio and
   minimum certificate energy;
3. compactness of bounded-energy local currents under local finiteness and
   a positive lower edge cost;
4. local finiteness and one-endedness of the two-sided iid first-lower
   record tree;
5. stationarity and ergodicity of the phase-four suspension, measurability
   of its phase from the open-row factor, and the insertion lower bound
   after conditioning on every other **observed** row indicator;
6. unique one-endedness of the component after sprinkling;
7. simultaneous finite closure of all `P_d` on the phase-zero event;
8. the divisibility, residue-parity, and `9m log 2` energy ledgers.

The stress has six-point rows

```text
P_d=(1+u+u^2)(1+u^(4d))
```

whose support is two adjacent triples.  It is nonmixing and is not the
fixed-weight-three, pairwise-separated, exact ES object at the R-144
frontier.  Thus the audit accepts R-572 only as a no-go theorem for the
general insertion/flow inference.  It supplies no multiple-mixing order
descent and is not a counterexample to the target theorem.

---

## 1. Finite ES and free-energy identities

Let the finite spin group be `F_2^V`, let the interaction rows be `a_e`,
and set `kappa_e=tanh(lambda_e)`.  Expanding

```text
exp(lambda_e chi_(a_e))
 =cosh(lambda_e)(1+kappa_e chi_(a_e))
```

and applying character orthogonality gives, without any independence or
rank assumption on the rows,

```text
E chi_f
 = [sum_(partial C=f) product_(e in C)kappa_e]
   /[sum_(partial C=0) product_(e in C)kappa_e].              (1.1)
```

With `w_e=-log kappa_e`, this is exactly `Z(f)/Z(0)` in R-572.
Loops, repeated rows, and arbitrary dependencies cause no exception.

For the random-cluster law, fix every edge except `e`.  If adding `a_e`
does not raise rank, the open/closed weight ratio is `a_e/(1-a_e)` and the
conditional open probability is `a_e`.  If it raises rank by one, the
open weight receives one factor `1/2`, and the probability is

```text
(a_e/2)/(1-a_e+a_e/2)=a_e/(2-a_e)=tanh(lambda_e).             (1.2)
```

Thus the lower insertion parameter really is `kappa_e`, including after
conditioning on the complete other-edge configuration.

The parallel-path formula also checks exactly.  Internal parity forces a
current to use either all or none of each path.  Even and odd binomial
sums give

```text
Z(0)=((1+x)^M+(1-x)^M)/2,
Z({s,t})=((1+x)^M-(1-x)^M)/2,
x=kappa^L.                                                   (1.3)
```

Therefore the ratio is `tanh(M artanh x)`.  For
`M~x^(-1)` it stays positive while every terminal certificate has at
least one complete path and hence energy at least `L(-log kappa)`.
Neither positivity, FKG, the exact ES coupling, small effective
resistance, nor large max-flow removes the entropy term `log M`.

### Adversarial test

The independent checker exhausts every ordered three-row binary matroid on
three vertices, including zero and repeated rows, and every character.  It
then computes every random-cluster conditional directly from rank weights.
All cases agree with (1.1)--(1.2).

---

## 2. Full-other-indicator insertion

Write the open indicator of a potential row as

```text
eta_e=B_e OR xi_e,                                           (2.1)
```

where the backbone field `B` may be arbitrarily dependent and the private
sprinkles are independent with `P(xi_e=1)=kappa_e`.  For

```text
G_e=sigma(eta_h:h!=e),
```

no generator of `G_e` depends on `xi_e`.  Hence `xi_e` is independent of
`G_e`, and `xi_e<=eta_e` gives

```text
P(eta_e=1|G_e)>=P(xi_e=1|G_e)=kappa_e.                       (2.2)
```

This is not the weaker assertion obtained by conditioning only on the
latent tree.  Observing all other OR outputs can reveal much of `B`, but
it cannot reveal the unused private bit `xi_e`.

The checker enumerates an intentionally correlated latent backbone law and
all private sprinkle configurations, then verifies (2.2) for every atom of
every other-output sigma algebra.

Sequential conditioning of (2.2) yields, for each prescribed finite
current `C`,

```text
P(C subset eta)>=product_(e in C)kappa_e=exp(-E(C)).          (2.3)
```

This lower bound for one certificate has no converse for a union of many
certificates, as (1.3) demonstrates.

---

## 3. Bounded-energy compactness

Suppose the fixed open hypergraph is locally finite, every row has finite
support, and `w_*:=inf_e w_e>0`.  A current of energy at most `M` contains
at most `N=floor(M/w_*)` rows.  Delete each selected-row component which
does not meet `supp f`.  Different selected-row components share no
vertex, so on the approximation window such a component has zero boundary
and its deletion preserves the local boundary equation.

Every retained component is rooted at the finite set `supp f`.  In a
locally finite hypergraph there are only finitely many connected row sets
of size at most `N` meeting a fixed finite root set: reveal one incident
row at a time, and at every stage there are only finitely many choices.
Consequently only finitely many retained currents can occur.  One current
repeats along an unbounded sequence of radii, and its finite boundary then
equals `f` on every site.  This proves the R-572 compactness lemma.

Two tempting counterexamples identify why its hypotheses are exact:

* infinitely many one-row certificates escaping from a root violate local
  finiteness at that root;
* arbitrarily long currents of bounded total energy require edge costs
  tending to zero and violate `w_*>0`.

Neither phenomenon is present in the stated proposition.

---

## 4. The iid first-lower record tree

For iid continuous labels on `Z`, define

```text
p(i)=min{j>i:U_j<U_i}.                                       (4.1)
```

Conditioned on `U_i=u`, the probability that no lower future label occurs
in the next `N` positions is `(1-u)^N`, which tends to zero.  Thus every
parent exists almost surely, simultaneously for all `i`.

### 4.1 Local finiteness

For each `j`, the last lower label to its left,

```text
L_j=max{k<j:U_k<U_j},                                        (4.2)
```

exists almost surely.  If `p(i)=j`, then `U_j<U_i`.  Were
`L_j>=i`, the label at `L_j` would lie strictly between `i` and `j` and be
lower than `U_i`; equality `L_j=i` is also impossible because it would say
`U_i<U_j`.  Hence

```text
p(i)=j  implies  L_j<i<j.                                   (4.3)
```

So `j` has only finitely many children.  Together with its one parent,
this proves local finiteness.

### 4.2 Coalescence and absence of a backward end

Take `a<b` and let `q` be the position of the minimum label in `[a,b]`.
Let `k>b` be the first position with

```text
U_k<min_{a<=i<=b}U_i.                                       (4.4)
```

The parent chain from `a` is the sequence of successive right record
minima, so it visits `q` and then `k`.  The parent chain from `b` may visit
additional records between `b` and `k`, but it also visits `k`.  Thus all
forward parent rays coalesce.

If a descendant `h` of `j` lay at or to the left of `L_j`, its increasing
parent chain would have to cross `L_j`.  Every label on that chain before
reaching `j` is larger than `U_j`, whereas `U_(L_j)<U_j`; the first-lower
rule therefore intercepts the chain no later than `L_j`, after which its
strictly decreasing labels can never reach `j`.  This contradiction shows

```text
descendants(j) subset {L_j+1,...,j-1}.                       (4.5)
```

Every descendant cone is finite.  Increasing parent coordinates exclude
directed cycles; a finite undirected cycle is also impossible because its
largest vertex would have no outgoing cycle edge while every vertex has at
most one outgoing edge.  Coalescence makes the graph connected, and
(4.5) prevents a backward ray.  Hence the graph is a locally finite
one-ended tree.

Finally, `p(i)-i=d` precisely when the last label among
`U_i,...,U_(i+d)` is smallest and the first is second-smallest.  Its
probability is

```text
(d-1)!/(d+1)!=1/(d(d+1)).                                   (4.6)
```

### Adversarial tests

The three possible infinite failures were tested separately:

* infinitely many children are blocked by the finite interval (4.3);
* two forward ends are blocked by the common record (4.4);
* a backward end is blocked by the finite descendant cone (4.5).

The checker exhausts finite label orders with lower sentinels, verifies
the interception and descendant inequalities, tests pairwise coalescence,
and independently counts (4.6).

---

## 5. Phase-four covariance, ergodicity, and phase recovery

The unit rerooting used in R-572 is

```text
R(A,U,xi)=(A-1,U,tau xi),             A=1,2,3,
R(0,U,xi)=(3,sigma U,tau xi).                              (5.1)
```

For `A>0`, shifting every physical base down by one only changes the
phase.  At the wrap, new block `i` is old block `i+1`, which accounts for
`sigma U`.  Four applications give exactly

```text
R^4(A,U,xi)=(A,sigma U,tau^4 xi).                            (5.2)
```

On a phase fiber, group `U_i` together with all sprinkle variables whose
base lies in the four residues of macro-block `i`.  Then (5.2) is a
Bernoulli shift on a countable product alphabet and is ergodic.  An
`R`-invariant set restricts on each fiber to an `R^4`-invariant set and
therefore has fiber measure zero or one; cyclic permutation of the four
fibers makes these values equal.  Thus `R` is stationary and ergodic.

The finite phase is not lost by passing to open rows.  Put

```text
S_A={A,A+1,A+2} mod 4.                                      (5.3)
```

At every base congruent to `A`, one record-tree row is open.  At a base in
another residue, no backbone row is based there, and the probability that
all its sprinkle types are closed is

```text
q_0=product_(d>=1)(1-2^(-(d+2)))>0.                          (5.4)
```

Indeed the finite products are at least
`1-sum_d 2^(-(d+2))=3/4`.  Empty-base events at distinct bases are
independent.  In each of the three nonphase residue classes there are
therefore infinitely many empty bases almost surely, while the phase class
has none.  The open-row factor recovers `A` as the unique residue class
with no empty base.  Its fourth-root phase character is a nonconstant
eigenfunction, so this ergodic model is not mixing.

The checker verifies the suspension bookkeeping from every initial phase,
the finite-product lower bound in (5.4), and the residue attachment table.

---

## 6. Sprinkling preserves one end

The backbone vertex set is precisely

```text
H_A={n in Z:n mod 4 belongs to S_A},                         (6.1)
```

and its record-tree blow-up is locally finite and one-ended.  A vertex is
contained in at most six translated potential rows of a fixed type `d`.
Since

```text
sum_d 6 kappa_d=3/2<infinity,                                (6.2)
```

only finitely many sprinkled rows meet any fixed vertex almost surely.
The countable intersection over vertices gives local finiteness of the
whole open hypergraph.

Each triple of three consecutive residue classes meets `S_A` in at least
two residues.  Hence each of the two triples in every sprinkled row meets
the backbone, and every vertex incident to an open row belongs to the
backbone component.  Isolated vertices in the fourth residue do not form
infinite components.

Here is the formal end argument, including the exceptional rows that a
naive phrase such as "adding edges cannot add an end" might overlook.
Delete an arbitrary finite vertex set `F`.  The one-ended backbone minus
`F` consists of one infinite component `K` and a finite union `H_0` of
finite components.  Local finiteness implies that only finitely many
sprinkled rows meet `F union H_0`; let `D` be the finite union of their
vertices together with `F union H_0`.  Every remaining sprinkled row
meets the undeleted backbone outside `H_0`, hence meets `K`.  Any vertex
outside `D` that is incident to an open row is consequently in the
component of `K`.  All components outside that component are contained in
the finite set `D`.  Thus deletion of every finite set leaves exactly one
infinite component: the full component has one end.

This argument defeats the candidate counterexample in which infinitely
many new hairs attach through a finite deleted region.  Such a construction
would require infinitely many rows incident to that finite region and is
excluded by local finiteness.

The component contains (6.1), whose density is `3/4`, so its lower density
is at least `3/4`.

---

## 7. Finite closure and the Laurent energy obstruction

On `{A=0}`, block zero and block `d` are both vertices of the record tree.
For an oriented tree edge from child `i` to parent `p(i)`, cancellation of
`g=1+u+u^2` leaves

```text
u^(4i)(1+u^(4(p(i)-i)))=u^(4i)+u^(4p(i)).                    (7.1)
```

XOR-summing (7.1) along the unique finite undirected tree path from `0` to
`d` cancels every internal endpoint.  Restoring `g` gives exactly
`P_d`.  The event `{A=0}` therefore works simultaneously for all `d`, and

```text
P(P_d belongs to the finite open-row span)>=1/4.             (7.2)
```

This is finite closure, not merely wired closure.  The checker verifies
telescoping along every pairwise path in a finite nontrivial record tree,
including paths which travel up both branches to a common ancestor.

For a binomial target, `g` divides `1+u^n` exactly when `3|n`.  If
`n=3k`, exact polynomial division gives

```text
(1+u^(3k))/g=(1+u) sum_(j=0)^(k-1)u^(3j).                   (7.3)
```

Every quotient row is the graph edge
`u^t(1+u^(4d))`, and hence preserves residue modulo four.  The boundary in
(7.3) has even cardinality in every residue precisely when `4|k`.
Thus no certificate exists unless `12|n`.

For `n=12m`, the quotient boundary has `2m` distinct vertices in each
residue.  Only residue `A` contains backbone quotient edges.  In any other
residue, every selected row was opened by its sprinkle.  A set of `q`
graph edges has at most `2q` odd-degree boundary vertices, regardless of
long excursions or cancellations outside the target interval.  Therefore
at least `m` sprinkled rows are required in each of the other three
residues.  Since every such row has

```text
w_d=(d+2)log 2>=3log 2,
```

one obtains, for every realization,

```text
I_eta(12m)>=3m(3log 2)=9m log 2.                             (7.4)
```

Multiplying a Laurent boundary equation by a monomial gives the identical
residue count for negative exponents; no stationarity assertion about an
individual realization is needed.

The checker exhausts divisibility and residue ledgers through `n=240` and
constructs optimal pairings in the relaxed complete same-residue catalog.
This confirms that the counting lower bound cannot be evaded by adding
long quotient edges.

---

## 8. Scope audit and exact surviving gap

For every `d>=1`,

```text
supp P_d={0,1,2,4d,4d+1,4d+2}.                              (8.1)
```

Thus `wt(P_d)=6` and the minimum internal separation is one.  These rows
are not ternary and do not escape pairwise separation.  In addition, the
phase eigenfunction proves that the row process is nonmixing.  Its
sprinkled record-tree law is not asserted to be the exact bond marginal of
the off-diagonal mixing spin limit.

Consequently the strongest accepted R-572 lemma is:

> Homogeneous full-conditional insertion, stationarity, ergodicity, local
> finiteness, a unique positive-density one-ended component, and uniform
> positive finite-closure probability for an escaping catalog do not, in
> general, imply uniformly bounded certificate energy.  Even exact finite
> ES/FKG partition ratios do not control minimum energy because certificate
> entropy can compensate it.

The unresolved step in this approach is strictly narrower than that false
general inference: it would need an inequality using the actual
fixed-weight-three, pairwise-separated off-diagonal filter hierarchy to
control both certificate entropy and energy.  R-572 neither proves nor
refutes such an inequality.  No statement in the accepted audit implies
mixing of any higher order.

## 9. Verification artifact

`verify_r576_insertion_energy_audit.py` independently checks:

* exhaustive small-matroid ES identities and rank-conditionals;
* insertion after conditioning on all other OR outputs of a correlated
  latent backbone;
* record interception, descendant cones, coalescence, and type counts;
* all-pairs finite tree-path telescoping;
* phase-four action bookkeeping, phase-recovery probabilities, and direct
  residue attachment;
* exact filter support, polynomial division, residue parity, and paid-edge
  counts.

It passes.
