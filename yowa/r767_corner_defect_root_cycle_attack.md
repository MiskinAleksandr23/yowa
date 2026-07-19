# R-767A: corner-defect telescoping and the root-cycle weak--weak barrier

## 0. Verdict

The side-corner transpose defect has an exact additional reduction, but it
does not vanish by finite algebra and it does not literally become the
registered non-all-two singleton chart.

Write

```text
P(t)=sum_(i=1)^s U^[p_i(t)],
L=a_j,              R=b_(j+1),
a=a_(j+1),          b=b_j.                          (0.1)
```

After all other hierarchy factors are frozen into the commuting operator
`C`, the two-level flat satisfies

```text
v(a,b)-v(b,a)
 =c C [P(L)-P(R)][P(a)-P(b)]q
 =z(a)-z(b).                                        (0.2)
```

Thus the complete four-corner failure is one antisymmetric flat
coboundary, not four unrelated errors.  For a finite polynomial response,
telescoping every product sharpens this further: each term of the R-766A
defect is a cycle term with exactly one inserted fixed centered color

```text
d_(i,f)=(U^[p_i(L)]-U^[p_i(R)])f.                  (0.3)
```

The remaining incidence maps are unchanged and are still two transverse
perfect matchings.  Merely recoloring one occurrence does not delete its
edge.  Therefore the visual operation of cutting the two distinguished root
vertices into paths does **not** produce a legal R-507 singleton fiber.

There is nevertheless an exact analytic identification.  Take the matching
row first and let `kappa` be its literal graph cluster.  For every telescoped
defect summand, normalize the other active row at the incidence label of the
inserted occurrence.  After the proper-face terms are removed, the full-top
tail is

```text
D_n(kappa)
 =<U^[q_w(n)]f_y, K_(kappa,d) h_n>,

K_(kappa,d)=P_0 M_d V_kappa P_top.                 (0.4)
```

Here `y` is the mate of the inserted occurrence in its matching block,
`w` is its different incidence label, `h_n` is the tensor of the centered
quadratic payloads on the other matching blocks, and `V_kappa` is the
conditional operator of the same literal graph cluster.  Both vectors in
(0.4) are weakly null.  This is exactly the synchronized weak--weak operator
shape isolated by R-766B for reverse `HA`.

The scopes are not identical.  R-766B obtains (0.4) from a surjective
non-all-two map with a genuine singleton vertex.  Here the second occurrence
at the normalized root label remains in a remote quadratic payload.  No
time-preserving relabeling removes it.  Hence the currently stated
`G_PG-HA` does not logically imply the corner result.  One common modest
strengthening does cover both:

### `G_PG-synchronized-root`

Every literal graph-cluster coefficient of the form (0.4), with the remote
tensor supplied either by the non-all-two singleton chart or by a
telescoped transverse root cycle, tends to zero.

This gate is still open.  Compactness is not a shortcut: when `d!=0`, the
R-766B compactness equivalence says that compactness of `K_(kappa,d)` already
forces `kappa` to be product.  A finite positive soft-label stress below
also proves that complete flat summation, positivity, partition of unity,
and the off-word response do not cancel (0.2) algebraically.

The corrected frontier is

```text
four-corner flat antisymmetry
 -> one flat coboundary (0.2);                                PROVED

polynomial marked-cycle defect
 -> finite sum of one-insertion root-cycle tails;             PROVED

one-insertion root-cycle tail
 -> synchronized weak--weak coefficient (0.4);                PROVED

root-cycle coefficient
 -> registered R-507 singleton leaf;                          FALSE as a
                                                     typing inference

registered G_PG-HA alone
 -> root-cycle coefficient vanishes;                          NO CURRENT
                                                              ARROW

G_PG-synchronized-root
 -> both non-all-two reverse-HA and corner-cycle defects;      SUFFICIENT,
                                                              OPEN

hard R-749 atom -> one common previsible surrogate;           SEPARATE OPEN.
```

No graph-origin counterexample and no multiple-mixing theorem is claimed.

---

## 1. Exact two-level flat telescoping

At the two adjacent levels the four operator corners are

```text
P(L)P(a),             P(L)P(R),
P(b)P(a),             P(b)P(R).                    (1.1)
```

All powers of the same Koopman unitary commute.  Consequently

```text
v(a,b)=cC[P(L)+P(b)][P(a)+P(R)]q,
v(b,a)=cC[P(L)+P(a)][P(b)+P(R)]q.                  (1.2)
```

Subtracting (1.2), the mixed `P(a)P(b)` and fixed `P(L)P(R)` corners cancel
and the two side pairs factor:

```text
v(a,b)-v(b,a)
 =cC{P(L)[P(a)-P(b)]+[P(b)-P(a)]P(R)}q
 =cC[P(L)-P(R)][P(a)-P(b)]q.                       (1.3)
```

This proves (0.2).  It is cardinality free.  The old R-749 word
normalization and the newly adjoined R-425 replica-role alphabet remain the
two distinct address layers recorded in revised R-766A; (1.3) acts only on
the two new adjacent role digits.

Equation (1.3) is not a small error.  Unitarity gives only a fixed-stage
upper bound, while neither `P(L)-P(R)` nor `P(a)-P(b)` tends to zero in
operator norm.  Qualitative mixing makes their action weak on each fixed
linear test, but the response supplies a jointly moving nonlinear test.

---

## 2. Telescoping the exact marked response

R-766A distinguishes the natural address transpose `sigma_nat` from the
true fully marked transpose `hatsigma`.  They have equal raw flat
coefficients, but at a `00` or `11` occurrence their payload offsets differ
by `p_i(L)-p_i(R)`.

Fix one polynomial monomial/cycle datum `q`.  Order its side occurrences as
`x_1,...,x_m`.  Let `g_j` be the natural-transpose occurrence color and
`h_j` the exactly transported color, including all active translates.
The elementary product identity

```text
product_(j=1)^m g_j-product_(j=1)^m h_j
 =sum_(t=1)^m
   (product_(j<t)g_j)(g_t-h_t)(product_(j>t)h_j)    (2.1)
```

is exact in the commutative function algebra.  Take `g_t-h_t` in the
orientation natural transformed mark minus exactly transported mark, as in
`H(a,b)-H(b,a)`.  Equations (0.5)--(0.6) of R-766A give the exact signs

```text
source 00: g_t-h_t=-U^[active time+c]d_(i,f_t),
source 11: g_t-h_t=+U^[active time+c]d_(i,f_t).     (2.2)
```

The color `d_(i,f_t)` in (0.3) is fixed before `a,b` move and is centered
even when `f_t` is not:

```text
int d_(i,f_t)dmu=0.                                 (2.3)
```

Every other occurrence simply carries either its natural or transported
frozen mark.  The equality/collision partition, response arm, conjugation
flags, atom weight, and canonical Moebius/polarization coefficient are
unchanged.  Summing (2.1) over the finite response catalogue gives the exact
refinement

```text
G_corner-transpose-defect
 =finite response-weighted sum of one-d-insertion
  transverse all-two cycle tails.                  (2.4)
```

This is the minimal response-specific defect: no arbitrary coefficient
family has been introduced.

A polynomial divided-difference calculation is the same identity before
word expansion.  For a scalar monomial,

```text
x^k-y^k=(x-y)sum_(ell=0)^(k-1)x^(k-1-ell)y^ell,    (2.5)
```

and (0.2) supplies `x-y=z(a)-z(b)`.  The multiplier in (2.5) still depends
jointly on `a,b`; hence (2.5) is not a finite separated `a|b` factorization.

---

## 3. Root incidence and the false singleton cut

Let `P=ker A`, `Q=ker theta`, and let `P_0,Q_0` be their root blocks.  In a
surjective transverse all-two top term, revised R-766A proves

```text
|P_0|=|Q_0|=2,
|P_0 intersect Q_0|<=1,
n_00=n_11=2-|P_0 intersect Q_0|>=1.                (3.1)
```

Regard occurrences as edges of the bipartite `P`--`Q` incidence graph.
Deleting the two distinguished root vertices visually turns every affected
alternating cycle into paths, whose endpoints have degree one.  But the
telescoping identity (2.1) does not delete a vertex or edge.  It replaces
one edge color by `d_(i,f)` and leaves

```text
deg_P(x)=deg_Q(x)=2                                  (3.2)
```

at every incidence vertex of the original term.

R-507's leaf theorem requires an actual singleton fiber in the original
surjective occurrence map.  Marginalizing away a root coordinate would
discard the full-top term.  Conditioning on it can retain an arbitrary
full-top conditional operator and supplies no proper-marginal factorization.
Thus the visual path is useful for operator bookkeeping but is not a legal
partition change.

For every `r>=3`, the connected cycle

```text
(P_i,Q_i),              (P_i,Q_(i-1)),      i mod r (3.3)
```

contains one `01`, one `00`, one `11`, and `2r-3` `10` edges.  Recoloring
either side edge by (0.3) leaves the same connected `2r`-cycle.  This gives
the exact obstruction at every registered arity `r>=5`.

---

## 4. Reduction to a synchronized graph coefficient

Fix one one-insertion summand from (2.4), after the declared Hoeffding
expansion has put every surviving occurrence color in its centered top
component.  Take the `P` matching row first
along the literal separated graph sequence and pass to a cluster `kappa`.
Every proper marginal of `kappa` is product by mixing below order `r`.

Let the inserted occurrence be `x_*`, let `a_*=A(x_*)`, and let `y` be its
mate in the `P`-block `a_*`.  Put

```text
v=theta(x_*),             w=theta(y).               (4.1)
```

Transversality gives `w!=v`.  By diagonal invariance normalize the remaining
row at `v`:

```text
q_j(n)=p_j(n)-p_v(n).                               (4.2)
```

The distinguished matching payload is now

```text
g_(a_*,n)=d U^[q_w(n)]f_y.                          (4.3)
```

For `a!=a_*`, let `g_(a,n)` be the product of the two transported occurrence
colors on the `P`-block `a`, and let `g_(a,n)^0` be its centered part.  Put

```text
h_n=tensor_(a!=a_*) g_(a,n)^0.                      (4.4)
```

Every remote `P`-edge joins two distinct `Q` labels.  Against a fixed
bounded test, mixing of order at most three makes its centered quadratic
payload weakly null.  The same remains true for the unique remote edge
incident to the second occurrence of label `v`: after (4.2), one factor is
fixed and the other escaping occurrence color is centered.  Tensor density
gives

```text
h_n ->0 weakly.                                     (4.5)
```

Also `U^[q_w(n)]f_y->0` weakly (with `f_y` already centered).  Expand all
matching-block payloads into means and centered parts.  Product proper
marginals make every nonempty proper centered face zero.  The original
one-insertion scalar therefore has the exact decomposition

```text
J_n^Delta(kappa)
 =product_(a<r) int g_(a,n)dmu+D_n(kappa),           (4.6a)
```

and the product of means is `o(1)` by the same lower-order mixing used
above.  On the full top tensor, disintegrate `kappa` between coordinate
`a_*` and the other `r-1` coordinates.  With `V_kappa` the corresponding
conditional operator, the remaining tail is exactly

```text
D_n(kappa)
 =<U^[q_w(n)]f_y,
    P_0 M_d V_kappa P_top h_n>.                     (4.6)
```

Complex conjugations are placed according to the inherited response arm;
they do not change the operator type.  Formula (4.6) proves (0.4).

This is the same synchronized weak--weak obstruction as R-766B.  It is not
controlled by WAP of the decoupled two-parameter table: a WAP kernel may
have a nonzero diagonal.  Nor does weak convergence on both sides imply
decay through a merely bounded operator.

When `d!=0`, applying R-766B's compactness equivalence to the same
leaf-weighted operator shows

```text
K_(kappa,d) compact  iff  kappa=mu^[r].             (4.7)
```

Thus compactness would eliminate the entire order-`r` graph defect rather
than exploit a special corner cancellation.

---

## 5. Exact finite positive counterstress to algebraic cancellation

The following finite calculation is deliberately not a graph-origin
counterexample.  It proves only that complete corner summation, positivity,
partition of unity, and the literal off-word response do not make the
side defect an identity.

Take the cyclic system `X=Z/17Z` with uniform measure and shift `T`.  Let

```text
q=(43,26,-59,-59,26,-8,-42,26,-8,-25,43,-42,
   43,-25,9,43,9)/17,                               (5.1)
```

which is centered.  Use two nonroot roles and

```text
p_i(t)=(i+1)t^2+(2i+1)t,             i=1,2.         (5.2)
```

At two new role levels, sum all sixteen addresses
`(epsilon,i;eta,k)` with the exact normalization `16^(-1/2)=1/4`.  Freeze

```text
L=1,              R=4,              a=2, b=5.      (5.3)
```

Let the two soft atom functions be

```text
m_+=(1+v/5)/2,              m_-=(1-v/5)/2,
p_+=p_-=1/2.                                      (5.4)
```

For both parameter orders the checker verifies `|v|<=263/68<5`, so (5.4)
is a positive partition of unity with the stated masses.  For every word
`u`, centeredness of `X_u` gives

```text
a_(+,u)= (1/10)<v,X_u>,
a_(-,u)=-(1/10)<v,X_u>.                             (5.5)
```

The complete literal response

```text
E(a,b)=16^(-1)sum_(u!=w,gamma in {+,-})
 p_gamma^(-1)a_(gamma,u)a_(gamma,w)                (5.6)
```

has the exact values

```text
E(2,5)=46570471/133633600,
E(5,2)=133064269/267267200,
E(2,5)-E(5,2)=-138143/924800 !=0.                  (5.7)
```

The system is finite periodic, the label is soft, and no separated graph
limit is claimed.  Therefore (5.7) does not refute a graph-origin decay
theorem.  It does reject the proposed exact cancellation across the full
flat polynomial and the idea that response positivity alone pairs the
frozen side offsets.

---

## 6. What remains

The new reduction merges the *analytic shape* of the two first-swap
obstructions:

```text
non-all-two reverse HA  --R766B--> synchronized weak--weak K coefficient
corner transpose defect --R767A--> synchronized weak--weak K coefficient.
                                                               (6.1)
```

It does not merge their registered combinatorial hypotheses.  A proof of
`G_PG-synchronized-root`, retaining literal graph provenance and allowing
the one extra fixed remote root factor, would settle both.  A proof only for
the currently stated non-all-two `G_PG-HA` still needs a stability extension
before it can be invoked for the root cycle.

Separately, all of Sections 1--5 start after one finite surrogate catalogue
has been frozen.  Moving the hard R-749 continuity-set atom to that same
catalogue in both nested orders remains `G_flat-previsible-table`.  Neither
(0.2) nor the finite polynomial divided difference controls a hard boundary.

Finally, closing one fixed-depth first swap still does not supply compatible
all-swap histories, simultaneous R-730 legality, `G_row-release`, or the
terminal collision contradiction.
