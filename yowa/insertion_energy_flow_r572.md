# R-572: insertion energy, fractional currents, and the entropy wall

## 0. Verdict

Insertion energy has an exact and useful formulation, but none of
max-flow/min-cut, effective resistance, Thomson's principle, Nash--Williams
cuts, or entropy compression turns a persistent wired/current probability
into a uniformly bounded-energy integral certificate.

For a finite binary matroid with rows `a_e`, put

```text
kappa_e=tanh(lambda_e),       w_e=-log(kappa_e),
E(C)=sum_(e in C)w_e,
Z(f)=sum_(partial C=f) exp(-E(C)).                             (0.1)
```

The ferromagnetic spin coefficient is exactly

```text
E chi_f=Z(f)/Z(0).                                            (0.2)
```

The Edwards--Sokal edge conditional probability is either
`a_e=1-exp(-2lambda_e)` or

```text
a_e/(2-a_e)=tanh(lambda_e)=kappa_e.                           (0.3)
```

Thus `w_e` is exactly the worst conditional insertion cost.  Formula
(0.2) bounds a **free energy**, not the least certificate energy.

The sharp finite counterexample consists of `M_L` edge-disjoint paths of
length `L` between two terminals, with common `kappa=exp(-w)`.  If
`x=kappa^L` and `M_L` is asymptotic to `x^(-1)`, then

```text
Z(terminal pair)/Z(0)=tanh(M_L artanh(x))->tanh(1)>0,          (0.4)
P(at least one open path)->1-exp(-1),                         (0.5)
minimum insertion energy=Lw->infinity,                        (0.6)
effective resistance=L/M_L->0.                               (0.7)
```

Max-flow and the minimum cut both grow like `M_L`.  Every randomized path
still has cost `Lw`; the path entropy `log M_L` exactly cancels that energy
in (0.4).  This is already independent percolation/ferromagnetic FKG, not
an adversarial nonpositive coupling.

There is also a stationary homogeneous-insertion stress satisfying the
geometric hypotheses.  Let

```text
g=1+u+u^2,
P_d=g(1+u^(4d)),                 d>=1,
kappa_d=2^(-(d+2)).                                           (0.8)
```

A random phase-four lift of the iid one-ended record tree opens a backbone
row `u^(A+4i)P_(p(i)-i)` at every block `i`.  Independently sprinkle every
potential row `u^tP_d` with probability `kappa_d`.  The resulting row law
is stationary and ergodic, every edge conditioned on **all other open-edge
states** has insertion probability at least `kappa_d`, and the open
hypergraph is locally finite with a unique one-ended component of density
at least `3/4`.  Moreover

```text
inf_d P(P_d in W_fin)>=1/4.                                   (0.9)
```

Nevertheless, if `I_eta(n)` is the least insertion energy of an open
current with boundary `1+u^n`, then for every realization

```text
I_eta(n)=infinity                          (12 does not divide n),
I_eta(12m)>=9m log 2,                      (m>=1).             (0.10)
```

The proof is exact.  Cancel `g`; every quotient row is the graph edge
`u^t(1+u^(4d))` and preserves `t mod 4`.  The quotient of
`1+u^(12m)` by `g` has `2m` boundary vertices in each residue class.  The
backbone lives in only the phase class, so the other three classes require
at least `3m` sprinkled rows, each of cost at least `3 log 2`.

The stationary model is an ergodic phase-four suspension and is visibly
nonmixing.  More importantly, every `P_d` has weight six and consists of
two adjacent triples.  It is therefore a counterstress to the proposed
**general energy/flow lemma**, not a model in the fixed-weight-three,
pairwise-separated least-triple Edwards--Sokal candidate of R-144.  The
parallel-path example shows independently that even exact FKG/ES
partition probabilities do not repair the energy inference.

The strongest surviving positive statement is compactness of bounded
energy sublevels: in a locally finite open hypergraph with
`inf w_e>0`, uniformly bounded-energy local approximants to a fixed finite
boundary stabilize to a finite certificate.  Hence a genuinely wired-only
charge necessarily has diverging approximation energy.  This goes in the
opposite direction from the desired extraction.

No mixing contradiction or order descent is claimed.

---

## 1. Weighted binary currents and exact insertion probabilities

Let `E` be a countable homogeneous ground set.  A potential row
`e=(t,l)` has boundary

```text
partial e=u^tP_l in F_2[u,u^(-1)].                            (1.1)
```

For a finite current `C subset E`, define

```text
partial C=sum_(e in C)partial e,
E(C)=sum_(e in C)w_e,              w_(t,l)=w_l.               (1.2)
```

For an open configuration `eta`, its integral certificate energy is

```text
I_eta(f)=inf{E(C): C finite, C subset eta, partial C=f},       (1.3)
```

with value `infinity` when no certificate exists.  If

```text
P(eta_e=1 | sigma(eta_h:h!=e))>=kappa_e=exp(-w_e)             (1.4)
```

almost surely, sequential conditioning gives, for every prescribed finite
current,

```text
P(C subset eta)>=exp(-E(C)).                                  (1.5)
```

FKG plus the same one-edge lower marginals gives the same conclusion.
There is no converse to (1.5): a union of many costly current events may
have large probability, and correlated background rows may make the union
probability one.

### Proposition 1.1 (exact finite-volume ES/current formula)

Let `V` be finite, let `a_e in F_2^V`, and put

```text
mu(x)=Z_spin^(-1) product_e exp(lambda_e (-1)^(a_e dot x)),
lambda_e>0.                                                   (1.6)
```

For `f in F_2^V`, define `Z(f)` by (0.1), with
`partial C=sum_(e in C)a_e`.  Then (0.2) holds.

#### Proof

Use

```text
exp(lambda_e chi_(a_e))
 =cosh(lambda_e)(1+kappa_e chi_(a_e)).                        (1.7)
```

After expanding the product, character orthogonality leaves precisely
currents of boundary zero in the denominator and boundary `f` after
inserting `chi_f` in the numerator.  The common powers of two and coshes
cancel.  QED.

For completeness, the associated binary-matroid random-cluster weight is

```text
nu(eta) proportional to
  2^(-rank span{a_e:eta_e=1})
  product_e a_e^(eta_e)(1-a_e)^(1-eta_e),
a_e=1-exp(-2lambda_e).                                       (1.8)
```

Condition on every other edge.  If the new row is dependent, opening it
does not change rank and its conditional probability is `a_e`.  If it is
independent, rank increases by one, so the open weight receives the factor
`1/2`; the conditional probability is

```text
(a_e/2)/(1-a_e+a_e/2)=a_e/(2-a_e)=tanh(lambda_e).             (1.9)
```

This proves (0.3) without replacing an exact ES probability by an
independent-edge heuristic.

## 2. Free energy is not minimum energy

For a finite certificate family `C_f`, the Gibbs variational identity is

```text
log Z(f)=sup_pi {H(pi)-E_pi E(C)},                             (2.1)
```

where `pi` ranges over probability laws on `C_f`.  Thus a lower bound on
`Z(f)` controls `E_pi E-H(pi)`.  It does not control either term
separately.  If there are `N` certificates,

```text
exp(-E_min)<=Z(f)<=N exp(-E_min),                             (2.2)
```

so `Z(f)>=rho` gives only

```text
E_min<=log N-log rho.                                         (2.3)
```

The entropy `log N` is precisely the uncontrolled quantity.

For an infinite family, differentiating a whole temperature curve would
give

```text
E_(pi_beta)E=-d/d beta log Z_beta(f),                         (2.4)
```

but the value at the single physical point `beta=1` supplies no derivative
bound.  This is the exact failure of entropy compression or randomized
certificate extraction.

### Proposition 2.1 (parallel-path ES stress)

Take `M` internally vertex-disjoint paths, each of length `L`, between
terminals `s,t`.  Give every row the same `kappa=exp(-w)`.  Put
`x=kappa^L`.  Then

```text
Z(0)=((1+x)^M+(1-x)^M)/2,
Z(delta_s+delta_t)=((1+x)^M-(1-x)^M)/2,                      (2.5)
```

and hence

```text
Z(delta_s+delta_t)/Z(0)=tanh(M artanh x).                     (2.6)
```

Every terminal current is an odd union of complete paths, so its minimum
energy is exactly `Lw`.

#### Proof

Every internal vertex belongs to one path and has degree two.  A current
with no internal boundary uses either all or none of the edges of each
path.  An even number of complete paths has zero terminal boundary and an
odd number has boundary `{s,t}`.  Summing the even and odd binomial terms
gives (2.5).  QED.

Choose `M_L` to be the nearest integer to `kappa^(-L)`.  Then (0.4)
follows.  In independent bond percolation the complete-path events are
independent and have probability `x`, giving (0.5).  This simultaneously
separates four ledgers:

```text
edge count of one certificate       =L,
insertion energy                    =Lw,
certificate entropy                 =log M_L asymptotic to Lw,
union probability / ES coefficient =Theta(1).                (2.7)
```

## 3. Flow, cut, and resistance audits

For graph rows, the minimum `ell^1` cost of a real unit flow is integral:
after deleting cycles, decompose the flow into terminal paths.  Therefore

```text
inf_(div theta=delta_s-delta_t) sum_e w_e|theta_e|
 =weighted shortest-path distance
 =I(delta_s+delta_t).                                        (3.1)
```

The dual consists of vertex potentials with
`|phi(x)-phi(y)|<=w_(xy)`.  Thus min-cost flow correctly computes the
certificate energy; it supplies no new upper bound on it.  Ordinary
max-flow/min-cut concerns capacities rather than the additive costs in
(3.1).

For unit electrical resistances, the parallel-path graph has

```text
R_eff(s,t)=L/M.                                               (3.2)
```

The Thomson minimizer sends `1/M` units down each path.  Its quadratic
energy is `L/M`, while every extracted path has insertion energy `Lw`.
Nash--Williams sees `L` successive cuts, each of conductance `M`, and gives
the same value.  Any Cauchy--Schwarz conversion from quadratic energy to
`ell^1` path cost contains an uncontrolled support/conductance volume,
which here is exactly the exponential path entropy.

The same diamonds can be concatenated along a ray.  Every vertex has
finite degree and the resulting deterministic graph is one-ended, although
the degrees of successive articulation vertices grow.  Hence local
finiteness and one-endedness do not repair any of these finite
inequalities.

For a general binary matroid, the parity equation
`partial C=f mod 2` is not an ordinary real-flow equation.  The honest
fractional object is a probability law on integral certificates; its
barycenter lies in their convex hull and obeys (2.1).  Replacing that convex
hull by naive real incidence constraints can only weaken the problem and
may introduce an integrality gap.  Thus general matroid fractionalization
has no stronger extraction consequence than the entropy ledger already
refuted by Proposition 2.1.

## 4. The bounded-energy compactness lemma

Let `eta` be a fixed locally finite open hypergraph, and suppose

```text
w_*:=inf_(e open) w_e>0.                                     (4.1)
```

Say that finite currents `C_R` approximate a finite boundary `f` locally
if

```text
partial C_R=f on [-R,R].                                     (4.2)
```

### Proposition 4.1 (energy-sublevel compactness)

Suppose for every `R` there is a current satisfying (4.2) and
`E(C_R)<=M`.  After deleting connected current components which do not
meet `supp f`, one may pass to a constant subsequence, obtaining a finite
current `C` with

```text
partial C=f,             E(C)<=M.                             (4.3)
```

#### Proof

Every retained current uses at most `floor(M/w_*)` rows and each of its
components contains one of the finitely many vertices in `supp f`.
Local finiteness implies that only finitely many connected row sets of that
size can meet `supp f`.  Hence some retained current is constant along an
unbounded sequence of radii.  Its boundary agrees with `f` on every fixed
window and therefore equals `f` globally.  QED.

When deleting a component, its support is disjoint from `supp f`; on a
large enough approximation window its boundary there must be zero, so the
deletion does not affect (4.2).  Equivalently one may first retain only the
components carrying the prescribed local boundary and then diagonalize.

Consequently a charge which is in the wired local closure but not the
finite row space has approximation energy tending to infinity.  Wiredness
is a feasibility statement at every radius, not a bounded-energy flow to
infinity.

## 5. A stationary homogeneous-insertion stress

This section gives the promised stress for all of the abstract
energy/flow hypotheses.  Its six-point scope is audited in Section 6.

### 5.1 The iid record tree

Let `(U_i)_(i in Z)` be iid uniform variables in `(0,1)` and define

```text
p(i)=min{j>i:U_j<U_i}.                                        (5.1)
```

The parent exists almost surely.  The undirected edges `{i,p(i)}` form a
locally finite one-ended tree on `Z`.

To see local finiteness, let

```text
L_j=max{k<j:U_k<U_j}.                                         (5.2)
```

It exists almost surely.  If `p(i)=j`, then `L_j<i<j`; otherwise the lower
label at `L_j` would intercept `i`.  Hence `j` has finitely many children.

Parent rays are the successive right record minima.  Given two starting
vertices, the first site to their right below both current record values is
visited by both rays, so the rays coalesce.  Finally every descendant of
`j` lies to the right of `L_j`: a parent-chain edge crossing `L_j` from the
left would encounter `U_(L_j)<U_j` first.  Thus every backward descendant
set is finite.  All forward rays coalesce and there is no backward ray,
which proves one-endedness.  Strictly increasing parent coordinates also
exclude cycles.

The exact type frequency is

```text
P(p(i)-i=d)=1/(d(d+1)).                                       (5.3)
```

Indeed, among the `d+1` labels from `i` through `i+d`, the last must be the
smallest and the first the second smallest.

### 5.2 Phase-four blow-up and the homogeneous ground set

Choose `A` uniformly in `{0,1,2,3}`, independently of the labels.  Put

```text
g=1+u+u^2,
P_d=g(1+u^(4d)),                    d>=1.                      (5.4)
```

At block `i`, whose three vertices are

```text
B_i={A+4i,A+4i+1,A+4i+2},                                   (5.5)
```

open the backbone row

```text
u^(A+4i)P_(p(i)-i).                                          (5.6)
```

Its six sites are exactly `B_i union B_(p(i))`.  Therefore the
backbone component is the record tree with each vertex replaced by a
three-point block.  It is locally finite, one-ended, and has deterministic
density `3/4`.

The deterministic ground set contains **every** row

```text
(t,d),       partial(t,d)=u^tP_d,       t in Z, d>=1.         (5.7)
```

Independently attach sprinkle variables

```text
xi_(t,d)~Bernoulli(kappa_d),
kappa_d=2^(-(d+2)),
w_d=(d+2)log 2,                                                 (5.8)
```

and declare `(t,d)` open when it is a backbone row or
`xi_(t,d)=1`.

### Proposition 5.1 (stationarity, ergodicity, and full conditional insertion)

The resulting open-row law is stationary and ergodic under unit
translation.  It is not mixing.  For every edge `e=(t,d)`,

```text
P(eta_e=1 | sigma(eta_h:h!=e))>=kappa_d                       (5.9)
```

almost surely.

#### Proof

Write `(sigma U)_i=U_(i+1)` and
`(tau xi)_(t,d)=xi_(t+1,d)`.  The literal unit rerooting is

```text
R(A,U,xi)=(A-1,U,tau xi)              (A=1,2,3),
R(0,U,xi)=(3,sigma U,tau xi).                              (5.9a)
```

Indeed the old bases `A+4i`, shifted by minus one, are the new bases; at
the wrap, new block `i` is old block `i+1`.  Thus
`R^4(A,U,xi)=(A,sigma U,tau^4xi)`.  This is a finite product of Bernoulli
shifts on every phase fiber and is ergodic there; `R` cyclically permutes
the four fibers.  Hence `R` is ergodic.  The phase character
`exp(2 pi i A/4)` is an eigenfunction with a nontrivial fourth-root
eigenvalue.  It is also measurable from the open-row configuration.  At
every base `t=A mod 4` at least one backbone type is open.  At a base in
any other residue, the probability that no type is open equals

```text
q_0=product_(d>=1)(1-kappa_d)>0,                              (5.9b)
```

and these empty-base events are iid down that residue class.  Almost surely
the phase class is therefore the unique residue class with no empty bases.
Thus the open-row factor itself retains the nontrivial phase eigenfunction
and is not mixing.

Let `G_e=sigma(eta_h:h!=e)`.  The variable `xi_e` is independent of the
entire record tree and of all other sprinkle variables, hence independent
of `G_e`.  Since `{xi_e=1}` is contained in `{eta_e=1}`,

```text
P(eta_e=1|G_e)>=P(xi_e=1|G_e)=kappa_d.
```

This conditions on all other **open indicators**, not merely on the latent
record labels.  QED.

### Proposition 5.2 (local finiteness, density, and one end)

Almost surely the open hypergraph has a unique infinite component.  It is
one-ended and has density at least `3/4`.

#### Proof

Backbone local finiteness and one-endedness were proved above.  For each
fixed type `d`, a vertex lies in at most six potential translated rows.
Since

```text
sum_(d>=1)kappa_d=1/4,                                       (5.10)
```

Borel--Cantelli makes the sprinkled degree of every vertex finite.

Every sprinkled row consists of two triples of three consecutive residue
classes.  Any three consecutive residues modulo four meet the backbone
residue set `{A,A+1,A+2}`.  Hence every nontrivial sprinkled row attaches
directly to the backbone component; there is no second nontrivial
component.

Adding rows cannot split the unique infinite component after deletion of
a finite set.  More explicitly, the one-ended locally finite backbone
leaves one infinite and finitely many finite components after such a
deletion.  The union of those finite components is itself finite: local
finiteness gives only finitely many components adjacent to the deleted
set, and each is finite.  Only finitely many sprinkled rows meet that
finite union or the deleted set.  Any remaining sprinkled row contains,
in each of its two triples, an undeleted vertex from the backbone residue
set; if all such backbone vertices lay in the exceptional finite union,
the row would have been among the finitely many just removed.  It therefore
attaches to the unique infinite backbone component.  No infinite
off-backbone component or additional end can remain.  Thus precisely one
infinite component survives every finite deletion, proving one-endedness.
Its backbone subset already has density `3/4`.  QED.

### Proposition 5.3 (uniform prescribed wired/finite closure)

For every `d>=1`,

```text
P(P_d in W_fin(eta))>=1/4.                                   (5.11)
```

The same phase event works simultaneously for all `d`.

#### Proof

On `{A=0}`, the blocks at indices zero and `d` belong to the record tree.
Sum the backbone rows along their unique finite tree path.  After factoring
`g`, the graph edges telescope to `1+u^(4d)`; the original row boundary is
therefore exactly `P_d`.  Since `P(A=0)=1/4`, (5.11) follows.  QED.

In particular this is stronger than a uniform wired-closure lower bound.
It still does not control the energy of the path, whose edge types depend
on all record jumps along it.

### Proposition 5.4 (remote binomial energy divergence)

For every realization, (0.10) holds.

#### Proof

Every open row is divisible by `g`.  The trinomial `g` divides
`1+u^n` exactly when `3` divides `n`.  Write `n=3k`.  Cancellation in the
Laurent domain gives the necessary quotient boundary

```text
(1+u^(3k))/g
 =(1+u) sum_(j=0)^(k-1)u^(3j).                               (5.12)
```

Every quotient row is `u^t(1+u^(4d))`, a graph edge whose two endpoints
have the same residue modulo four.  Therefore every residue class must
contain an even number of sites in (5.12).  Directly counting the cyclic
sequence `3j mod 4` shows that this happens exactly when `4` divides `k`.
Thus no certificate exists unless `12|n`.

Let `k=4m`.  The `8m` distinct sites in (5.12) are distributed equally:
there are exactly `2m` in every residue class modulo four.  The backbone
quotient edges have bases only in residue class `A`.  In each of the other
three classes, every selected quotient edge must therefore be a sprinkled
row.  A graph edge contributes at most two boundary vertices, so at least
`m` sprinkled rows are required in each of these three classes.  Since
`w_d>=3log2`,

```text
I_eta(12m)>=3m(3log2)=9m log2.                               (5.13)
```

The negative-lag statement follows after a Laurent monomial translation.
QED.

This quantitative proof does not charge the backbone at all; charging it
by (5.8) only increases the lower bound.

## 6. Exact scope relative to R-144/R-567

The stationary stress verifies all of the following, literally:

* a homogeneous potential row `u^tP_d` at every site and type;
* a conditional insertion bound given all other open rows;
* stationarity and ergodicity;
* local finiteness;
* one unique positive-density one-ended component;
* one fixed positive lower bound for the prescribed escaping family
  `(P_d)`;
* divergent, explicitly quantified remote-binomial insertion energy.

It does **not** verify the full candidate-specific package:

* the phase-four suspension is nonmixing;
* `P_d` has weight six, not three;
* its support consists of two adjacent triples and is not pairwise
  separated;
* the row law is a sprinkled record-tree factor, not the exact
  ternary Edwards--Sokal bond law of a putative mixing spin limit;
* (5.11) concerns these six-point filters and is not a least-triple top
  coefficient.

Accordingly (0.10) refutes a general theorem from homogeneous insertion,
wired persistence, local finiteness, density, and one-endedness to bounded
certificate energy.  It is not a counterexample to an additional theorem
which genuinely uses fixed ternary row weight, separated source sites, and
the exact common-divisor hierarchy of R-144.

The exact ES parallel-path calculation is complementary: it proves that
FKG and the partition-function ratio alone also fail, even though it is a
finite graphic rather than the stationary ternary candidate.

Thus reopening this route requires a new inequality special to the actual
ternary off-diagonal filters which simultaneously bounds certificate
entropy and insertion energy.  Calling that inequality max-flow,
effective resistance, or entropy compression does not prove it.  A
uniformly bounded-energy sequence would immediately give the required
positive binomial probability by (1.5), but it is an additional
candidate-specific assertion, not a consequence established here.

## 7. Finite verification

`verify_r572_insertion_energy_flow.py` checks:

* the exact ES high-temperature identity for every character of a finite
  binary matroid;
* the two possible random-cluster insertion probabilities;
* the parallel-path `Z(f)/Z(0)`, independent union probability, entropy,
  minimum energy, max-flow, and resistance ledgers;
* the exact record-parent frequency through finite permutation counts and
  finite path telescoping;
* divisibility by `g`, quotient formula (5.12), residue parity, and the
  `3m` paid-row lower bound;
* phase-residue attachment and the summable expected sprinkle degree.

The checker passes.  The infinite stationarity and one-end statements are
proved above and are not inferred from finite experiments.
