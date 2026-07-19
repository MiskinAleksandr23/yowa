# R-774: two grouped orders and reader-last raw terms

## 0. Verdict

The proposed two-grouped-order closure does **not** follow from the exact
replica exchange, Hermitian symmetry, or a transpose-closed finite raw
catalogue.

Write the two grouped orders as

```text
AB: a_1,...,a_d,b_1,...,b_d,
BA: b_1,...,b_d,a_1,...,a_d.                       (0.1)
```

Grant the strongest useful finite-row exchange.  If `J` exchanges the two
completed replicas and conjugates the scalar, then for a raw term `q`

```text
(Jq)(A,B)=conjugate(q(B,A)).                        (0.2)
```

For the two ordered functionals this gives exactly

```text
Lambda_AB(Jq)=conjugate(Lambda_BA(q)),
Lambda_BA(Jq)=conjugate(Lambda_AB(q)).              (0.3)
```

Suppose `q` has only a `b`-active root-neutral free coordinate and suppose,
more strongly than R-773 guarantees, that this coordinate is reader-last in
the `BA` order.  R-773 Proposition 5.3 then proves

```text
Lambda_BA(q)=0.                                    (0.4)
```

By (0.3), this is the same statement as

```text
Lambda_AB(Jq)=0,                                   (0.5)
```

not the required `Lambda_AB(q)=0`.  Identifying (0.4) with the desired
same-order conclusion is precisely an illicit exchange of the two grouped
limits.  It is the full-block version of the R-726 identity which ties a
mixed history only to the transpose in the **opposite** nested order.

Pairing does not repair the loss.  Even if the finite telescope is closed
under `J`, the `J`-even and `J`-odd orbit aggregates satisfy

```text
Lambda_AB(q+Jq)=Lambda_AB(q),
Lambda_AB(q-Jq)=Lambda_AB(q)                       (0.6)
```

after (0.4)--(0.5); the uncontrolled component remains.  Conditional-square
positivity applies to the complete grouped self-square, not to each signed
one-insertion orbit.  Hermitian symmetry supplies (0.3), not a same-order
zero.

There are two further exact typing obstructions.

1. Global replica exchange is not R-766's active-axis transpose.  At one
   adjacent square it sends

   ```text
   (L,b;a,R) -> (b,L;R,a),                          (0.7)
   ```

   so the old active rows become the new frozen rows and the old frozen rows
   become the new active rows.  On corner bits it is simultaneous bit
   complement `10<->01`, `00<->11`; R-766's active-axis corner involution
   instead fixes `10/01` and exchanges `00/11`.  Passing between them also
   reverses the adjacent hierarchy levels and transports the side offsets.
   That is not a measure-preserving same-chart swap.
2. Reversing the two blocks in (0.1) does not reverse the internal level
   order.  A reader selected at level `k` before a sole free coordinate at
   level `ell>k` remains before it in both grouped orders.  Replica exchange
   sends this to the same `k<ell` ledger on the other track.  Therefore a
   one-sided free level is not automatically reader-last in either order.

The minimal order counterchart is

```text
q(a,b)=1_(b>a),              Jq(a,b)=1_(a>b).       (0.8)
```

It is real and exactly transpose paired, with

```text
(Lambda_AB(q),Lambda_BA(q))=(1,0),
(Lambda_AB(Jq),Lambda_BA(Jq))=(0,1).                (0.9)
```

The even pair `q+Jq=1_(a!=b)` is symmetric, pointwise nonnegative and has
both ordered limits equal to one.  The odd pair has ordered limits `1` and
`-1`.  Thus even literal exchangeability, real Hermitian symmetry and
pointwise positivity of the paired scalar do not imply termwise or two-term
vanishing.

The counterchart is an exact quantifier/typing stress, not a nonproduct graph
cluster and not a counterexample to multiple mixing.  An origin-sensitive
same-order estimate could still kill the remaining `b`-only term.  It is not
present among the registered inputs.

The resulting ledger is

```text
a-only reader-last raw term in AB
 -> Lambda_AB(q)=0;                                      PROVED by R-773

b-only reader-last raw term in BA
 -> Lambda_BA(q)=0 and Lambda_AB(Jq)=0;                  PROVED

those two zeros + replica exchange
 -> Lambda_AB(q)=0;                                      FALSE
                                                triangular counterchart

q paired with Jq in the finite telescope
 -> pair vanishes in AB;                                 FALSE
                                                even/odd counterchart

one-sided root-neutral free level
 -> reader-last in at least one block order;             FALSE
                                                late-level reader ledger

literal global replica exchange
 -> R-766 active-axis/marked cross-chart swap;            FALSE
                                                corner-bit ledger

extra marked self-transpose identity Jq=lambda q
+ reader-last decay in either order
 -> same-order decay of q;                                SUFFICIENT,
                                                          NOT GENERIC

remaining b-only/post-reader raw sector
 -> same-order decay, collision or release;               OPEN.
```

No termwise/two-term closure of the whole R-767 telescope is obtained.

---

## 1. The exact two-order algebra

Let `A=(a_1,...,a_d)` and `B=(b_1,...,b_d)`.  R-767C permits a common
extraction for a prescribed finite raw catalogue in both orders.  Whenever
the individual scalar limits have been included in that extraction, write

```text
Lambda_AB(F)=lim_(a_1)...lim_(a_d)
             lim_(b_1)...lim_(b_d) F(A,B),

Lambda_BA(F)=lim_(b_1)...lim_(b_d)
             lim_(a_1)...lim_(a_d) F(A,B).          (1.1)
```

The convention is the R-773 convention: variables are chosen from left to
right and the last displayed variable is the innermost limit.

Assume first that the completed conditional-square source has its literal
replica exchange.  Carry every atom, occurrence color, arm and conjugation
flag to its exchanged partner.  At the scalar level this gives the
antilinear involution (0.2).  A change of dummy variable names proves (0.3):

```text
Lambda_AB(JF)
 =lim_A lim_B conjugate(F(B,A))
 =conjugate(lim_B lim_A F(A,B))
 =conjugate(Lambda_BA(F)).                          (1.2)
```

No measure-preserving claim about a limiting cross chart is used in (1.2).
It is only a finite-source identity followed in the two licensed orders.
Conversely, a swap-closed atom catalogue without a literal exchangeable
source gives less than (1.2), as emphasized in R-768.  The negative result
below therefore grants more symmetry than catalogue closure alone.

### Proposition 1.1 (what a reverse-order reader-last proof really gives)

Let `q` be a bounded raw insertion term for which all relevant ordered
limits exist.  If R-773 Proposition 5.3 applies to `q` in the `BA` order,
then

```text
Lambda_BA(q)=0,              Lambda_AB(Jq)=0.       (1.3)
```

There is no conclusion about `Lambda_AB(q)` without an additional same-order
identity.

#### Proof

The first equality is Proposition 5.3 in the declared order.  The second is
(1.2).  The other identity in (1.2) reads

```text
Lambda_AB(q)=conjugate(Lambda_BA(Jq)),              (1.4)
```

and its right side is a different, uncontrolled ordered value.  QED.

This is not a technical failure of common thinning.  R-767C can place all
four values in one finite extraction.  Compactness creates the limits; it
does not identify the two Fubini orders.

### Corollary 1.2 (the exact special case which would work)

If, in addition, a raw marked term satisfies the literal identity

```text
Jq=lambda q,                 |lambda|=1,            (1.5)
```

then decay in either order gives decay in the other.  Indeed (1.2) and
(1.5) identify the two values up to conjugation and the fixed phase.

Condition (1.5) is a genuine marked self-transpose hypothesis.  Natural
address closure, equal numerical weights, conditional-square positivity and
closure of the catalogue under `J` do not imply it.  In the unresolved side
sector the partner generally has different frozen-offset and reader data.

---

## 2. Global replica exchange does not preserve the local active chart

Use R-766's adjacent-square notation

```text
L=a_j,          b=b_j,          a=a_(j+1),          R=b_(j+1). (2.1)
```

For roles `i,k`, a local corner has time

```text
t_(epsilon,eta;i,k)
 =(1-epsilon)p_i(L)+epsilon p_i(b)
 +(1-eta)p_k(a)+eta p_k(R).                         (2.2)
```

The global exchange of the two completed replicas at both levels sends

```text
a_j<->b_j,                    a_(j+1)<->b_(j+1),
(L,b;a,R)->(b,L;R,a).                               (2.3)
```

Substitution in (2.2) gives the exact identity

```text
t_(epsilon,eta;i,k)(B,A)
 =t_(1-epsilon,1-eta;i,k)(A,B).                     (2.4)
```

Thus its bit action is

```text
C: 00<->11,                  10<->01.               (2.5)
```

The R-766 active-axis involution has bit action

```text
sigma: 00<->11,              10->10, 01->01,        (2.6)
```

together with the role and frozen-offset transports recorded there.  At the
bit level `sigma` is complement followed by reversal of the two adjacent
level positions.  That reversal is binding: it exchanges the active pair
`(b_j,a_(j+1))` while keeping the outer offsets `(a_j,b_(j+1))` in their
declared roles.  Global exchange instead makes the old active pair the new
outer pair and vice versa.

The special R-767 inserted color illustrates the same point.  In the
original adjacent chart it is

```text
d_(L,R)=U^[p_i(L)]f-U^[p_i(R)]f,                   (2.7)
```

fixed before the active rows `b,a` move.  Under (2.3), the corresponding
outer difference in the exchanged adjacent chart is

```text
d_(b,a)=U^[p_i(b)]f-U^[p_i(a)]f.                   (2.8)
```

Relative to the original active chart (2.8) is moving, not the same fixed
reader color.  At the commutative flat level one may retelescope the
**mirror adjacent swap**, for which the roles of the two difference factors
are exchanged.  After separately carrying all marked partners, this is a
raw catalogue for a different swap path; it does not identify the original
raw term in the same marked chart.  Proving equality of those two
retelescopes at the required nested value would itself be the missing
same-order theorem.

The Hermitian off-word involution is different again.  It exchanges the two
response arms `u,w`, conjugates the scalar and carries their marks.  R-766
Section 2.3 already proves that it does not swap the active scales.  None of
these three operations may be silently substituted for another:

```text
global conditional replicas;       C in (2.5), opposite grouped order,
active adjacent axes;               sigma in (2.6), offset transport,
off-word ket/bra arms;               scalar conjugation, no active swap.
                                                               (2.9)
```

---

## 3. Block reversal does not imply reader-last chronology

R-773's digit calculation proves only the following incidence fact.  If a
root pair has equal full digits and a remote pair has unequal full digits,
then at least one of the one-sided `a` or `b` relative dependencies is
nonconstant.  It does not locate the graph approximation row relative to
that coordinate.

There is an exact late-level address ledger inside the canonical transverse
cycle.  Use the occurrence edges

```text
(P_i,Q_i), (P_i,Q_(i-1)),                 i mod r,  (3.1)
```

with root vertices `P_0,Q_0`.  Take the inserted `00` occurrence and its
literal `P`-mate to be

```text
x_*=(P_1,Q_0),                 y=(P_1,Q_1).         (3.2)
```

The mate is `10`, so R-771's exact typing uses the `P` matching row and its
common reader.  Let that graph/reader spatialization row be `rho=a_k` at
level `k`.  Choose a later surrounding level `ell>k`, outside the frozen
adjacent four-row chart.

At every `h<=k`, give the root pair unequal digits

```text
c_h(x_*)=alpha,                c_h(y)=beta,
alpha!=beta,                                           (3.3)
```

so none of those levels is root-neutral; lock any other earlier candidates.
At level `ell`, put

```text
c_ell(x_*)=c_ell(y)=(0,i_0),

z=(P_2,Q_2),                  z'=(P_2,Q_1),
c_ell(z)=(0,i_0),             c_ell(z')=(0,i_1),
i_0!=i_1.                                             (3.4)
```

Set the other remote matching endpoints equal at that level.  Since a digit
`(epsilon,i)` contributes

```text
(1-epsilon)p_i(a_ell)+epsilon p_i(b_ell),           (3.5)
```

level `ell` is root-neutral and remote-active only through `a_ell`.  It is
a genuine R-772 free address level and is disjoint from the no-free lock,
but its relative locations are

```text
AB: ... a_k(reader) ... a_ell(free) ... | b_1 ... b_d,
BA: b_1 ... b_d | ... a_k(reader) ... a_ell(free).  (3.6)
```

The reader precedes the free branch in both.  Even granting an idealized
`11/Q/b` partner with reader at `b_k` and free coordinate at `b_ell`, the
inequality `k<ell` persists.  The literal global replica exchange is weaker:
it first changes the active chart (the old `a_k` becomes frozen in the
exchanged local square), so it does not directly produce that same-chart
partner.  Hence

```text
one-sided free coordinate
 -/-> reader-last in AB or BA.                      (3.7)
```

This is an address/order counterledger, not an assertion that a nonzero
one-`T` graph coefficient realizes every displayed mark.  The incidence,
corner type, common-reader choice and free digit are literal; only
nonvanishing physical response is not asserted.  The ledger is enough to
refute the proposed inference from the R-772 count and the two block orders.

---

## 4. Pairing an orbit does not kill it

Let `L=Lambda_AB(q)` and assume the strongest favorable reverse-order
conclusion `Lambda_BA(q)=0`.  Equations (1.2)--(1.3) give

```text
Lambda_AB(Jq)=0,                 Lambda_BA(Jq)=conjugate(L). (4.1)
```

For any scalar coefficient `c`, the canonical Hermitian orbit combinations
have the values

```text
Lambda_AB(c q+conjugate(c)Jq)=cL,
Lambda_AB(c q-conjugate(c)Jq)=cL.                  (4.2)
```

Thus adjoining the partner merely adds a term already known to be zero in
the target order.  It cannot cancel the unknown term.  In the reverse order
the partner carries precisely the conjugate unknown.

If the orbit aggregate is `J`-even, (1.2) says its two ordered values are
conjugate.  If it is real, they are equal.  Equality is not vanishing.  If
it is `J`-odd, the two values are negative conjugates.  That also does not
make either value zero.  A zero follows only from a second independent
identity which makes the same value both even and odd, or from a direct
same-order estimate.  Neither is supplied by conditional-square symmetry.

The R-767 product telescope has signed polarization and Hoeffding
coefficients.  Positivity of the parent grouped square therefore cannot be
applied termwise to (4.2).  Conversely, even positivity of the **paired**
scalar is insufficient, as the next section shows.

---

## 5. Minimal triangular counterchart

For positive integers `a,b`, put

```text
q(a,b)=1_(b>a),                 (Jq)(a,b)=1_(a>b).  (5.1)
```

For every fixed `a`, the `b` tail of `q` is one; for every fixed `b`, the
`a` tail is zero.  Therefore

```text
Lambda_AB(q)=1,                 Lambda_BA(q)=0.     (5.2)
```

The partner has the reverse values.  This realizes exactly the algebra of
Proposition 1.1: the reader-last-style zero in the reverse order and the
transpose zero in the target order coexist with a nonzero target value of
the original component.

The even orbit is

```text
q+Jq=1_(a!=b).                                      (5.3)
```

It is pointwise real, symmetric and nonnegative, and both ordered limits
are one.  The odd orbit is

```text
q-Jq=sgn(b-a),                                      (5.4)
```

with ordered values `1,-1`.  Hence all of the following implications fail
at the exact scalar/order level:

```text
opposite-order decay of q + exact transpose partner
 -> target-order decay of q;

one target-order-small member in every transpose orbit
 -> target-order decay of the orbit sum;

real symmetric nonnegative paired table
 -> zero ordered value.                              (5.5)
```

The table is the `K=1` triangular chronology stress already compatible with
R-773's order warning.  It is not claimed to have literal separated graph
origin.  Its role is narrower and decisive: no proof using only exchange,
conjugation, pair closure, positivity and the two reader-last conclusions
can establish the missing same-order zero.

---

## 6. Exact remaining sufficient input

The two-order idea would become valid under any one of the following extra
statements for every surviving `b`-only raw orbit:

1. a literal marked self-transpose identity `Jq=lambda q`;
2. a reader-last representation of `q` itself in the target `AB` order,
   with the same scalar and reader rather than a mirror retelescope;
3. a direct origin-sensitive estimate

   ```text
   Lambda_AB(q)=0 whenever Lambda_BA(q)=0            (6.1)
   ```

   on the exact R-767 graph catalogue; or
4. an exact same-order cancellation of the bad components across a complete
   `J` orbit, including the transported offsets and polarization signs.

Item 3 is a restricted Fubini/interchange theorem.  Item 4 is not implied by
the finite product telescope: (4.2) is the general orbit algebra, and R-766's
side-corner ledger shows that natural address weights do not give the needed
marked cancellation.

Thus the accurate new frontier is not “use the other grouped order.”  It is

```text
G_two-order-same-component:
  transfer reverse-order reader-last decay of a b-only raw term to its
  target AB value without changing its fixed insertion, reader, offsets,
  or physical cross chart.                             (6.2)
```

This gate is at least as strong as the precise same-order step exposed by
R-726/R-766 and is not registered.  The original R-773 classification
therefore remains: target-order reader-last terms vanish; post-reader or
wrong-order terms still require an origin-sensitive release argument.

---

## 7. Final ledger

```text
literal finite-source replica exchange J
 -> opposite-order identities (0.3);                          PROVED

b-only q reader-last in BA
 -> Lambda_BA(q)=Lambda_AB(Jq)=0;                             PROVED

the preceding line
 -> Lambda_AB(q)=0;                                           FALSE
                                                    exact order mismatch

J-even or J-odd two-term orbit
 -> target-order vanishing;                                   FALSE
                                                    triangular stress

conditional-square/Hermitian positivity
 -> termwise sign or cancellation in the raw telescope;       NO

global replica exchange
 -> active-axis transpose in one frozen R-766 chart;           FALSE
                                                    C differs from sigma

one-sided free level + AB/BA block orders
 -> a reader-last occurrence in one order;                     FALSE
                                                    internal k<ell ledger

literal marked self-transpose term
+ reverse-order reader-last decay
 -> target-order decay;                                       PROVED,
                                                    exceptional condition

general b-only/post-reader raw term
 -> target-order decay;                                       OPEN.
```

The proposed two-order argument therefore does not close the reader-last
exhaustion, the critical matching release, the finite swap fusion, or the
universal multiple-mixing theorem.
