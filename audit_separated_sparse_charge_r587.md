# R-587: adversarial audit of separated sparse charge geometry

## 0. Audit verdict

This report independently audits R-585 and then tests whether its
deterministic `h=1+u+u^2` backbone can be replaced by genuinely soft,
independent, long-range trinomials.

The algebraic core of R-585 is correct:

* congruence lifting in `F_2[u,u^(-1)]/(g)` automatically preserves every
  repeated-root Hasse jet;
* for `k>=1`, the displayed adjacent row pair has exact gcd `h`, so every
  infinite tail gcd is exactly `h`;
* the bridge count and its summable failure bound are valid;
* the Bernoulli row array is stationary and strongly mixing, and its open
  incidence graph is locally finite;
* both wired-current identities are exact;
* a deterministic row orbit is incompatible with the exact ES identity and
  a centered mixing spin marginal.

Two corrections/qualifications were needed.

1. R-585 originally checked one-endedness only after deleting physical
   vertices, although ends were claimed for the bipartite incidence graph.
   The proof now dominates an arbitrary finite physical-and-row-node
   deletion by a finite incidence cut and is valid.
2. The local `h` backbone is not essential.  It can be replaced by two
   deterministic translates of arbitrarily sparse trinomials

   ```text
   h(u^a), h(u^b),       a=6C+1, b=a+6.                 (0.1)
   ```

   They connect `Z`, the same random bridges make the incidence graph
   one-ended, and `h(u^a)` wires every monomial.  This strengthens the
   stress but does not make it soft: a probability-one nonmonomial type
   creates fixed binomials at unbounded lags and is ES-hard.

There is an exact obstruction to an all-soft independent replacement.
Consider independent translate indicators with type probabilities
`0<p_j<1` and finite row weights `w_j`.  At a fixed physical vertex,

```text
local finiteness a.s.  <=>  sum_j w_j p_j<infinity.     (0.2)
```

Under (0.2),

```text
P(the vertex is isolated)=product_j(1-p_j)^(w_j)>0.    (0.3)
```

Mixing then gives a positive density of isolated vertices.  Such vertices
are not in any open row, so their monomials cannot belong even to the wired
row closure.  Consequently a genuinely all-soft independent environment
cannot simultaneously be locally finite, connected and one-ended, and
wire every monomial.  If (0.2) is violated, the degree is infinite almost
surely.  If some `p_j=1`, one has reintroduced the deterministic ES-hard
orbit.

The paired trinomials suggested after R-585 sharpen this boundary.  For
`A=1 mod 3`, set

```text
P=1+u^A+u^(2A+3),
Q=1+u^(A+3)+u^(3A+2),
L=4A+2.                                                   (0.4)
```

Both are separated weight-three `h`-multiples and

```text
P+u^A Q=1+u^L.                                           (0.5)
```

Independent openings of `u^tP` and `u^(t+A)Q` therefore induce independent
long bonds `(t,t+L)` with probability `p_Pp_Q`.  Under the probabilities
used in R-585 their expected induced degree is exactly `1/96<1`, and a
path-counting argument proves that this induced long-range graph is
subcritical.  For arbitrary soft summable schedules, percolation of a
weaker random subset is not ruled out merely by summability.  Even if a
positive-density one-ended infinite component were obtained, finite paths
would wire monomials only at vertices of that random component.  Equation
(0.3) prevents it from being all of `Z`; moreover all lengths in (0.4) are
divisible by six, so the induced bond graph alone splits into at least six
residue classes.

No spin-mixing conclusion is drawn from that soft graph.  A random path to
a random remote endpoint gives a random finite ES certificate.  It does not
give a deterministic lag with a probability bounded uniformly away from
zero.  For a single paired type the legal fixed-lag lower bound is only its
opening probability `p_Pp_Q`, which vanishes in the sparse tail schedule.

---

## 1. Quotient periods and Hasse lifting

Let `0!=g in F_2[u]` have constant term one.  In the finite quotient ring

```text
A_g=F_2[u]/(g),                                           (1.1)
```

the class of `u` is a unit.  Its finite multiplicative order supplies
`M>=1` with

```text
u^M=1 in A_g,       equivalently g | 1+u^M.             (1.2)
```

This proof is in the quotient by the full polynomial `g`; it does not pass
to the radical.  Repeated factors and all nilpotent jets are therefore
already included.

If `a_i-b_i` is divisible by `M`, including for negative Laurent
exponents, then `u^(a_i)=u^(b_i)` in `A_g`.  Summing gives R-585 Lemma 1.1.
At a root `alpha` of multiplicity `e`, equality modulo `g` is equivalent to
equality of the first `e` Hasse coefficients.  For a Laurent monomial these
are

```text
D^[j]u^n(alpha)=binom(n,j)alpha^(n-j),       0<=j<e,     (1.3)
```

where the generalized integer binomial coefficient is used when `n<0`.
Thus the Hasse formula is a consequence of the quotient identity, not an
extra squarefree assumption.  The checker evaluates (1.3) in
`F_4[epsilon]/(epsilon^4)` for `g=h^4`, period `M=12`, and both positive and
negative exponents.

The separation lift is also exact.  Starting from finitely many residues
`a_i mod M`, choose the integer lift multipliers one at a time outside the
finitely many intervals that would place a new exponent within distance
`D` of an old one.  Weight and quotient class are unchanged.  No uniform
bound on the size of the lifted exponents is asserted or needed.

---

## 2. Exact tail gcd

For `k>=1`, put

```text
A_k=3*4^k+1,
E_k=1+u^(A_k)+u^(2A_k)=h(u^(A_k)),
O_k=1+u^(A_k)+u^(2A_k+3).                                (2.1)
```

Every row has residues `0,1,2 mod 3`, and hence is divisible by `h`.  Also

```text
E_k+O_k=u^(2A_k)(1+u^3).                                 (2.2)
```

Because a monomial is a unit,

```text
gcd(E_k,O_k)=gcd(E_k,1+u^3).                             (2.3)
```

The second polynomial is squarefree and has precisely the three cubic
roots.  At `1`, `E_k(1)=1`.  At either primitive cubic root `alpha`,
`A_k=1 mod 3` gives `E_k(alpha)=h(alpha)=0`.  Therefore the gcd in (2.3) is
exactly `h`, including multiplicities.

Every tail of the interlaced list

```text
E_1,O_1,E_2,O_2,...                                      (2.4)
```

contains a later complete pair.  Since all its rows are `h`-multiples and
one contained pair has gcd `h`, the normalized gcd of every infinite tail
is exactly `h`.  This verifies the infinite-tail quantifier; a finite
checker tail ending in half a pair is not used as a substitute.

The restriction `k>=1` has been made explicit in R-585.  It matches its
row environment and keeps the report's squarefreeness wording literal;
the gcd conclusion itself also holds at `k=0` by (2.3).

---

## 3. Row law, mixing, and local finiteness

For each translation `t`, type `j`, let `eta_(t,j)` be independent
Bernoulli with parameter `p_j`.  The unit shift sends
`eta_(t,j)` to `eta_(t+1,j)`.  A cylinder and a sufficiently remote
translate depend on disjoint coordinate sets and are exactly independent.
Approximation by cylinders proves strong mixing for all measurable events.
Adding finitely many deterministic translate-orbits changes neither this
proof nor stationarity.

A physical vertex `v` belongs to exactly `wt(P_j)` potential translates of
type `j`: for each exponent `s in supp(P_j)`, the unique base is `v-s`.
These are distinct Bernoulli coordinates.  Hence the two Borel--Cantelli
lemmas give

```text
sum_j wt(P_j)p_j<infinity
  => finitely many open incident rows a.s.;
sum_j wt(P_j)p_j=infinity
  => infinitely many open incident rows a.s.            (3.1)
```

for an independent environment.  Countability makes the assertion
simultaneous for every physical vertex.  Open row vertices have the finite
degree `wt(P_j)`, so the full incidence graph is locally finite in the first
case.

For the R-585 tail schedule there are two weight-three types at level `k`
with `p_k=2^(-k-3)`, and

```text
sum_(k>=1) 2*3*2^(-k-3)=3/4.                            (3.2)
```

The deterministic backbone contributes only finitely many additional rows
at each vertex.

### Theorem 3.1 (all-soft independent no-go)

Assume every `p_j<1` and the incidence graph is locally finite.  Then

```text
P(v is isolated)=product_j(1-p_j)^(wt(P_j))>0.          (3.3)
```

**Proof.**  Local finiteness and the reverse implication in (3.1) force the
sum there to be finite.  Only finitely many parameters can be bounded away
from zero; for the tail, `-log(1-p_j)<=2p_j`.  Thus the logarithm of the
product in (3.3) is finite, and independence gives the equality.

The isolated-vertex event is shift covariant.  Ergodicity of the Bernoulli
row law makes its spatial density equal to the positive probability (3.3).
No open current has a nonzero coefficient at an isolated vertex, and this
remains true under coefficientwise local limits.  Hence

```text
u^v notin W_w                                             (3.4)
```

at every isolated `v`.  The incidence graph is disconnected, it does not
have one end in the connected-graph sense used in R-585, and its wired row
space does not contain all monomials.  QED.

This is a complete dichotomy for the proposed independent replacement.
Letting the incidence sum diverge destroys local finiteness.  Taking one
`p_j=1` removes isolation, but reintroduces a deterministic row orbit; any
normalized nonmonomial polynomial divides a binomial `1+u^M`, making that
orbit ES-hard as shown in Section 6.

---

## 4. Bridge counts and incidence-graph ends

For a row with support `{0,A,B}`, `0<A<B`, count translations all of whose
vertices avoid `[-R,R]` and which meet both sides.  There are exactly

```text
N_R(A,B)
 =(A-2R-1)_+ +(B-A-2R-1)_+.                            (4.1)
```

The first term puts the first vertex on the left and the last two on the
right; the second puts the first two on the left and the last on the right.
In particular,

```text
N_R(A,B)>=min(A,B-A)-2R-2                               (4.2)
```

whenever the right side is positive.  For (2.1), both gaps are of order
`4^k`, whereas `p_k=2^(-k-3)`.  Thus

```text
P(no open level-k bridge)
 <=(1-p_k)^(N_R)<=exp(-c 2^k),                          (4.3)
```

and the failure probabilities are summable.  Borel--Cantelli and a
countable intersection over integer `R` give bridges after every interval
cut.  Independence between different levels is not needed for this last
application.

### 4.1 The missing incidence-node quantifier

Ends of the bipartite incidence graph require deleting arbitrary finite
sets of both physical and row vertices.  Given such a set `F`, choose `R`
large enough to contain every physical vertex in `F` and every endpoint of
every row vertex in `F`.  Enlarge to the finite cut

```text
C_R={physical v:|v|<=R}
    union {open row nodes incident to [-R,R]}
    union F.                                              (4.4)
```

It is finite by local finiteness.  A bridge counted by (4.1) has all
endpoints outside the interval and its row node survives.  The deterministic
backbone has two outer infinite remnants; the bridge joins them.  Every
remaining row node is incident to a surviving physical vertex and hence
attaches to this component (or to one of finitely many finite boundary
pieces).  Thus `G\C_R` has one infinite component.

Since `C_R\F` is finite and all its vertices have finite degree, restoring
it can merge only finitely many components and cannot manufacture a new
infinite component from infinitely many finite pieces.  Therefore `G\F`
also has one infinite component.  This fills the only actual quantifier gap
in R-585 Proposition 3.2; the report has been patched.

### 4.2 A fully sparse deterministic backbone

Let `a,b` be as in (0.1), and open every translate of

```text
H_a=h(u^a),       H_b=h(u^b).                            (4.5)
```

Each has weight three and minimum gap at least the arbitrarily prescribed
`a`.  Their 1-skeleton contains edges of lengths `a` and `b`; since
`gcd(a,b)=1`, it is connected.  A finite Bezout word in `+/-a,+/-b` with
sum one has bounded partial sums.  Far translates of this word connect
successive vertices within either half-line, so deletion of a finite
interval leaves exactly two infinite deterministic remnants, up to finitely
many boundary pieces.  The bridges (4.3) join those remnants after every
finite incidence cut.  Therefore the sparse replacement remains connected,
locally finite, stationary, mixing as a row law, and one-ended.

This proves that R-585's geometric stress does not rely on short edges.  It
does rely on deterministic edges, as Theorem 3.1 and Section 6 show.

---

## 5. Wired identities

For the local backbone,

```text
h(1+u)sum_(q=0)^(K-1)u^(3q)=1+u^(3K).                  (5.1)
```

For the sparse deterministic backbone,

```text
H_a(1+u^a)sum_(q=0)^(K-1)u^(3aq)=1+u^(3aK).            (5.2)
```

Every row used on the left is an open translate.  For fixed window radius,
the second endpoint tends to infinity, so the finite boundaries converge
coefficientwise to the monomial `1`.  Translation and linearity give every
Laurent polynomial in `W_w`.  These are single explicit finite currents at
each stage; there is no exchange of separately chosen wired limits.

The paired soft identity is different.  For `A=1 mod 3`, direct cancellation
gives (0.5).  Both `P,Q` have residues `0,1,2 mod 3`; their internal gap
lists are

```text
P: A,A+3;       Q:A+3,2A-1.                            (5.3)
```

Thus they are separated `h`-multiples as `A->infinity`.  Let all their
translate indicators be independent, with probabilities `p_k,q_k`, and set

```text
zeta_(k,t)=eta^P_(k,t) eta^Q_(k,t+A_k).                 (5.4)
```

The raw coordinates used by distinct `(k,t)` are disjoint, so the `zeta`
are independent Bernoulli variables of parameter

```text
r_k=p_kq_k.                                              (5.5)
```

Whenever `zeta_(k,t)=1`, the two-row current has boundary
`u^t+u^(t+L_k)`.  It is therefore an ordinary independent long-range bond.

For the R-585 choice `p_k=q_k=2^(-k-3)`,

```text
sum_(k>=1)r_k=1/192,
expected induced degree=2sum_k r_k=1/96.                (5.6)
```

The expected number of oriented self-avoiding length-`n` bond paths from a
fixed vertex is at most `(2sum r_k)^n`.  This tends to zero, so no infinite
induced bond path, and hence no infinite induced component, exists almost
surely.

For a different schedule with larger total induced degree, summability of
the raw probabilities alone does not prove either percolation or
nonpercolation.  But it cannot restore the R-585 conclusion.  If `v` belongs
to an infinite component of the induced bond graph, choose finite paths
from `v` to endpoints leaving larger and larger windows.  XOR of the paired
currents along a path telescopes to

```text
u^v+u^(w_R),        |w_R|->infinity,                    (5.7)
```

so `u^v in W_w`.  This wires precisely the vertices of that random
component.  The isolated vertices from Theorem 3.1 remain unwired, so no
component can yield all monomials.  Also `L_k=4A_k+2` is divisible by six;
the induced bond graph alone preserves residues modulo six and cannot have
one component spanning `Z`.

This is the precise outcome of the soft paired-trinomial attempt.  It gives
a useful binomial subgraph and, conditionally on percolation, random wired
charges.  It cannot retain connected one-ended geometry plus the full wired
channel under independent softness and local finiteness.

---

## 6. Exact ES failure

The ES identity used in this branch is

```text
E(chi_f(X)|eta)=1_(f in W_fin(eta)).                    (6.1)
```

The deterministic local backbone places `1+u^(3K)` in `W_fin` for every
`K`.  The sparse backbone places `1+u^(3aK)` there for every `K`.  Therefore
(6.1) forces

```text
E X_0X_(3K)=1       or       E X_0X_(3aK)=1             (6.2)
```

along unbounded deterministic lags, contradicting centered twofold mixing.

The same conclusion holds for any deterministic translate-orbit of a
nonmonomial row `R`.  After monomial normalization, the unit `u` has finite
order in `F_2[u]/(R)`, so `R|1+u^M`.  The finite quotient current gives the
binomial at lag `M`, and concatenating its translates gives every lag `KM`.
Thus replacing `h` by a separated deterministic trinomial changes no ES
conclusion.

For a soft paired current, the legal fixed-lag statement is only

```text
E X_0X_(L_k) >= P(zeta_(k,0)=1)=p_kq_k                 (6.3)
```

in a nonnegative ES sector.  This lower bound tends to zero for every
summable soft schedule.  An infinite random path gives a binomial at a
random environment-dependent endpoint.  Neither conditioning on that path
nor choosing its first exit permits replacing the endpoint by one fixed
lag before applying mixing.  Hence no contradiction with spin mixing is
claimed from soft percolation or wired membership alone.

---

## 7. Property ledger and status

| property | local `h` backbone | sparse deterministic backbone | all-soft independent rows |
|---|---:|---:|---:|
| stationary/mixing row law | yes | yes | yes |
| locally finite | yes | yes | iff incidence sum is finite |
| all row gaps can be large | no | yes | yes |
| connected, one-ended after bridges | yes | yes | no: isolated vertices |
| every monomial wired | yes | yes | no |
| exact ES-compatible with mixing spins | no | no | not decided by geometry |

R-585 is accepted after the incidence-node correction and the explicit
`k>=1` convention.  Its stress is stronger than originally stated because
the deterministic prefix can be sparse.  The proposed fully soft independent
replacement is rigorously impossible if all the stated geometric and wired
properties are retained.  The remaining compatibility problem is narrower:
an actual ES environment may have dependent, spin-biased rows and soft
long paths, and one would need a uniform deterministic-lag extraction from
their persistent spin response.  Nothing in this audit supplies or assumes
that extraction.

Checker: `verify_r587_audit_separated_sparse_charge.py`.
