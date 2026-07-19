# R-774: termwise reader-last exhaustion and the late-free firewall

## 0. Verdict

The useful termwise observation of R-773 does **not** exhaust the R-767
one-insertion catalogue.

For one fixed raw insertion term, every hierarchy coordinate can be typed
relative to the matching graph row.  This gives the exact partition

```text
external root-neutral/remote-active coordinate before the matching row;
matching-row coordinate itself;
coordinate changing the root reader, side coboundary, atom or chart;
external root-neutral/remote-active coordinate after the matching row;
no root-neutral/remote-active hierarchy level at all.             (0.1)
```

The first class is killed termwise by R-773 Proposition 5.3.  Finite
linearity permits the coordinate and the common reader to depend on the raw
term; no all-catalogue fan is needed for that conclusion.  The last class
is exactly the R-772 no-free address lock, whose protected critical
matching part reaches R-773's heavy/thin-gap split.

The middle three classes do not collapse into the last one.  In particular,
there are exact canonical-cycle addresses whose **first and only** free
level is strictly later than the matching reader level.  They are disjoint
from the R-772 locked set.  If the free level is chosen one-sided, it remains
after the matching row in both block orders

```text
O_A=a_1,...,a_d,b_1,...,b_d,
O_B=b_1,...,b_d,a_1,...,a_d.                         (0.2)
```

Thus even granting both grouped arm orders does not make every free term
reader-last.  At a cut after `k` full levels the exact number of address
patterns which are locked through the cut but free later is

```text
L_(B,r)^k [B^(2r(d-k))-L_(B,r)^(d-k)],               (0.3)
```

so their fraction is

```text
theta_(B,r)^k[1-theta_(B,r)^(d-k)].                  (0.4)
```

For fixed `k`, this tends to the positive number `theta_(B,r)^k`, not to
zero.  Here `B` is the old-word alphabet size and `r` is the number of
matching blocks.  This is a bulk Cartesian address sector, not the
matching-scale all-common trace.

Ordinary fixed-test graph convergence does not remove the late-free sector.
The matching row has already been selected when the future remote tensor is
chosen.  Before taking the graph cluster, the physical Gram does not
factor over the remote matching coordinates; after taking it, WOT
convergence is available only for tests fixed before the matching row.  A
single post-reader coordinate already has the half-graph order obstruction

```text
H(m,t)=1_(t>=m),
lim_m lim_t H=1,                 lim_t lim_m H=0.    (0.5)
```

The fact that only finitely many post-reader hierarchy levels occur at a
fixed depth does not commute even this one pair of limits.

The proposed global R-425 arm exchange also does not supply the missing
termwise identity.  On the local adjacent square

```text
L=a_j,       b=b_j,       a=a_(j+1),       R=b_(j+1),
```

levelwise arm exchange acts as

```text
(L,b ; a,R) -> (b,L ; R,a).                         (0.6)
```

It sends the old active diagonal `(b,a)` to the new frozen-offset diagonal
and the old frozen pair `(L,R)` to the new active diagonal.  Its corner map
complements both replica bits, so it interchanges `10` and `01`.  This is
not the R-766 active-axis transpose, which preserves `10`, preserves `01`,
and exchanges `00` with `11`.  The latter requires an adjacent level
interchange together with offset transport.  It therefore changes the
nested order and the fixed inserted coboundary chart.  R-767C supplies one
boundary-null mark for finitely many prescribed orders; it does not assert
equality of their ordered scalar limits.

Accordingly the proposed exhaustion

```text
no reader-last free coordinate
 -> post-reader term removable by fixed-test convergence
    or R773 critical locked matching                              (0.7)
```

is **false as an inference from the registered inputs**.  The corrected
frontier is

```text
reader-last external free raw term
 -> zero ordered scalar;                                      PROVED R773

genuine no-free protected address
 -> critical matching heavy/thin-gap split;                    PROVED REDUCTION

late-free post-reader raw term
 -> zero by graph convergence or order exchange;               NO ARROW

matching-row/protected-coordinate free term
 -> locked critical trace;                                     NO ARROW

global arm exchange
 -> same fixed-d, same-reader one-insertion partner
    in the opposite block order;                                FALSE TYPING

G_post-reader-raw-WAP or a two-path arm-paired cancellation theorem
 -> elimination of the late-free sector;                        SUFFICIENT,
                                                                 OPEN.
```

The counterledger below is an exact address/order and finite-square typing
counterledger.  It is not asserted to be a nonzero literal graph coefficient
and gives neither a graph counterexample nor a proof of universal multiple
mixing.

---

## 1. The matching reader attached to a raw insertion

Fix one bounded raw term after the R-767 grid, polynomial, product and
Hoeffding telescopes have all been frozen.  Its active incidence graph is a
transverse pair of perfect matchings

```text
P=ker A,                    Q=ker theta.             (1.1)
```

Use the canonical cycle

```text
(P_i,Q_i),                 (P_i,Q_(i-1)),     i mod r. (1.2)
```

For a `00` insertion choose

```text
x_*=(P_1,Q_0),             y=(P_1,Q_1).             (1.3)
```

The second occurrence is necessarily the `10` mate of `x_*` in its `P`
block.  The matching row to be clustered is therefore the `P` row.  After
normalizing its common root shift, the surviving root reader uses the
distinct `Q` labels `Q_0,Q_1`.

For a `11` insertion use the transposed orientation

```text
x_*=(P_0,Q_(r-1)),          y=(P_(r-1),Q_(r-1)).    (1.4)
```

Now `y` is the `10` mate in the `Q` block and the matching row is the `Q`
row.  All statements below transpose with `P` and `Q` exchanged.

At hierarchy level `ell`, let `c_ell(x)` be the old-word digit attached to
occurrence `x`.  In the `00/P` orientation the level is combinatorially
free precisely when

```text
c_ell(x_*)=c_ell(y),
and c_ell(u)!=c_ell(v) for at least one remote P pair {u,v}. (1.5)
```

The first equality keeps the root reader fixed modulo one common gauge; the
second inequality supplies a remote variation.  In the `11/Q` orientation
replace remote `P` pairs by remote `Q` pairs.

An amplified digit is `(epsilon,i)` and contributes

```text
(1-epsilon)p_i(a_ell)+epsilon p_i(b_ell).           (1.6)
```

Consequently (1.5) always contains at least one one-sided active coordinate:

```text
(0,i)!=(0,j)  -> a_ell-active,
(1,i)!=(1,j)  -> b_ell-active,                     (1.7)
```

and a mixed replica-bit inequality can activate one or both sides.  Root
digit equality makes both one-sided root contributions neutral.  This is
the exact positive content of R-773 equation (6.3).  It says nothing about
where either active coordinate occurs relative to the matching row in the
nested selection order.

---

## 2. Exact positional classification

Let `rho_q` be the matching graph-approximation coordinate of the raw term:
the `P` row for a `00` insertion and the `Q` row for a `11` insertion.  Let
`O_q` be the actual nested selection order of all coordinates in the scalar
whose ordered limit is being evaluated.

For every one-sided coordinate supplied by (1.7), exactly one of the
following holds.

1. **External pre-reader.**  It occurs before `rho_q` in `O_q`, does not
   alter the insertion color, root orbit, atom, arm, phase or chart, and all
   later occurrence-window conditions are eventual tails.  This is R-773's
   reader-last external coordinate.
2. **Matching row.**  It is `rho_q` itself.  R-771's weak-limit Gram floor
   shows that varying graph approximants of one retained history cannot be
   used as the Bessel release coordinate.
3. **Protected coordinate.**  It is the other active root row, one of the
   side-offset rows defining

   ```text
   d=(U^[p_i(L)]-U^[p_i(R)])f,                     (2.1)
   ```

   or it changes the hard mark, arm, phase or reader chart.  Algebraic root
   neutrality alone does not make the reader common.
4. **External post-reader.**  It occurs after `rho_q` in `O_q`.  Its future
   branch test was not fixed when the matching graph row was selected.

If none of these one-sided coordinates exists at any level, the address is
R-772 locked.  Thus (0.1) is exhaustive by position and typing.

### Proposition 2.1 (the only automatic termwise elimination)

Every raw term in class 1 has zero ordered limit.  A finite sum of such
terms has zero ordered limit even if their free coordinates and common
readers differ.

#### Proof

This is exactly R-773 Proposition 5.3 followed by finite linearity.  For a
fixed term choose arbitrarily many values of its own pre-reader coordinate,
then choose the matching row and the remaining graph rows after the finite
packet tests have been fixed.  Product proper marginals give the common
remote Hilbert frame, and the path Gram estimate gives a square-sum bound
independent of packet size.  The ordered scalar on every branch approaches
the same raw-term limit, so that limit is zero.

Nothing in this argument requires one coordinate common to two different
raw terms.  Conversely, it uses the reader-last order before invoking graph
convergence; finite linearity does not permit changing that order term by
term.  QED.

Classes 2--4 are not class 5.  In particular, `root-neutral but
post-reader` and `root-locked at every level` are disjoint address
conditions.

---

## 3. A canonical late-free counterledger

We now give an address which is free but has no reader-last coordinate in
either order (0.2).

Use the `00/P` orientation (1.3).  Suppose the matching `P` row is the
coordinate

```text
rho_q=a_k.                                           (3.1)
```

Choose a hierarchy level

```text
ell>k                                                (3.2)
```

which is not one of the four active/side rows of the local adjacent-square
chart.  Let `alpha!=beta` be two old-word digits.  At every level
`h<=k`, put

```text
c_h(x_*)=alpha,             c_h(y)=beta.             (3.3)
```

This makes every such level root-moving, hence not free.  The remaining
digits at those levels may be chosen in either component of the R-772
locked set.

At level `ell`, choose two distinct old roles `i_0!=i_1` and put

```text
c_ell(x_*)=c_ell(y)=(0,i_0),                        (3.4)

z=(P_2,Q_2),       z'=(P_2,Q_1),
c_ell(z)=(0,i_0),  c_ell(z')=(0,i_1).               (3.5)
```

Put equal digits on the two endpoints of every other remote `P` pair.
At every level other than `ell`, finish the address with a locked pattern.

Equations (3.4)--(3.5) make level `ell` root-neutral and remote-active.
By (1.6), its only active variation is `a_ell`; there is no `b_ell`
variation in this ledger.  Since `ell>k`,

```text
pos_(O_A)(a_k)<pos_(O_A)(a_ell),
pos_(O_B)(a_k)<pos_(O_B)(a_ell).                    (3.6)
```

Thus the unique free coordinate is after the matching row in both block
orders.  Taking the earliest free level does not help: the earliest free
level is exactly `ell`.

The transposed `11/Q` ledger is obtained from (1.4) by making all levels
through the reader level root-moving, and at one later level assigning the
root `Q` pair equal digits `(1,i_0)` while one remote `Q` pair receives
`(1,i_0),(1,i_1)`.  Its only variation is `b_ell`, which lies after a
matching row `b_k` in both block orders.

These ledgers remain post-reader even under an *idealized* P/Q arm
transpose which preserves the reader level: the active side changes from
`a_ell` to `b_ell`, but the strict index inequality `ell>k` is unchanged.
No reversal of the internal hierarchy-level order is supplied by arm
exchangeability.

### 3.1 Exact count of late-free addresses

Let

```text
A=B^(2r),
F=B^(2r-1)-B^r,
L=A-F=B^(2r)-B^(2r-1)+B^r,
theta=L/A=1-1/B+B^(-r).                             (3.7)
```

Require the first `k` levels to be locked and require at least one of the
remaining `d-k` levels to be free.  Independence of hierarchy digits gives
exactly

```text
L^k(A^(d-k)-L^(d-k))                                (3.8)
```

patterns.  Dividing by `A^d` gives (0.4).  The fully locked set has size
`L^d`; therefore (3.8) is disjoint from it, not a different description of
the same addresses.

When `k` is fixed and `d-k` tends to infinity,

```text
theta^k(1-theta^(d-k)) ->theta^k>0.                 (3.9)
```

The broad late-free sector is consequently of full Cartesian scale after
a fixed reader cut.  The one-sided ledger (3.4)--(3.5) is a concrete member
which also defeats both block orders.  No claim that every pattern counted
by (3.8) defeats both block orders is needed.

R-773's critical matching gate starts from the protected no-free/all-common
trace.  The address (3.4)--(3.5) has unequal digits on a remote matching
pair and is outside that support.  Merely observing that its distinguished
root edge can be included in some matching does not put its full occurrence
address into the critical all-common matching aggregate; every word edge
can be included in a matching in that vacuous sense.

---

## 4. Why a finite post-reader suffix is not harmless

Suppose a future coordinate `t` is selected after the matching graph row
`m`.  Graph convergence has the form

```text
<phi,Z_m(h)> -> <phi,V_kappa h>                    (4.1)
```

for every `phi,h` fixed before `m` moves.  The post-reader scalar instead
uses `h=h_t` chosen after `m`.  What would be required is a uniform estimate

```text
sup_(late t)|<phi_t,[Z_m-V_kappa]h_t>| ->0,         (4.2)
```

or an order exchange which first fixes `t`.  WOT convergence never implies
(4.2).  The elementary typewriter witness

```text
z_m=U^m f ->0 weakly,
phi_m=U^m f,
<phi_m,z_m>=||f||_2^2                              (4.3)
```

already records the missing quantifier on every mixing system and every
nonzero centered `f`.

There is a second reason the R-771 packet proof cannot simply be run before
the graph limit.  In the remote product Hilbert space one has

```text
<h_i,h_j>=product_(e in remote path)<g_(e,i),g_(e,j)>. (4.4)
```

This factorization comes from the product proper marginal of the graph
cluster.  At a finite physical matching row the pullbacks of all remote
edge factors live on the same source.  Their Gram entry is one high-order
physical correlation and does not factor as (4.4).  Selecting the finite
branch packet first and the graph row afterwards repairs this by fixed-test
convergence; that is exactly the reader-last order.  Selecting `m` first
and future branches afterwards restores the moving-test problem (4.2).

The scalar half-graph makes the failure of a qualitative order exchange
literal.  Put

```text
H(m,t)=1_(t>=m).                                    (4.5)
```

For fixed `m`, every sufficiently late `t` has value one, whereas for fixed
`t`, every sufficiently late `m` has value zero.  Hence (0.5) holds.  If
R-730 makes the later scale satisfy `t>Cm`, the legal tail lies entirely in
the value-one side of (4.5), so legality does not repair the exchange.

This is a bounded quantifier stress, not a claim that (4.5) is the actual
R-767 graph coefficient.  It proves the precise no-arrow

```text
ordinary fixed-test graph convergence
+ finitely many post-reader coordinates
 -/-> equality with the reader-last order.          (4.6)
```

One post-reader coordinate is already enough.  Induction over a finite
number of them would need (4.6) at its first step.

---

## 5. Audit of the global arm-exchange proposal

The two conditional R-425 arms are exchangeable at the complete square
level.  That symmetry must not be confused with the local active-axis
transpose used by R-766/R-767.

At adjacent hierarchy levels write the four old rows as

```text
level j:       (a_j,b_j)=(L,b),
level j+1:     (a_(j+1),b_(j+1))=(a,R).            (5.1)
```

Levelwise exchange of the two complete arms sends

```text
(L,b ; a,R) -> (b,L ; R,a).                        (5.2)
```

In the new local notation this says

```text
L'=b,        b'=L,        a'=R,        R'=a.        (5.3)
```

Thus the old moving rows `(b,a)` become the new frozen side rows
`(L',R')`, while the old frozen rows `(L,R)` become the new active rows
`(b',a')`.  In particular, an inserted fixed color

```text
d=(U^[p_i(L)]-U^[p_i(R)])f                         (5.4)
```

is not carried to a one-fixed-`d` insertion in the same active table.  If
one rewrites it using the new chart, its old active/frozen provenance is
interchanged.

The same mismatch is visible on corner bits.  Complete arm exchange acts
by

```text
(epsilon,eta)->(1-epsilon,1-eta),
00<->11,                 10<->01.                  (5.5)
```

R-766's exact active-axis transpose instead acts, with the role labels
transported, by

```text
(epsilon,eta)->(1-eta,1-epsilon),
00<->11,                 10->10,       01->01.     (5.6)
```

Map (5.6) is arm exchange **plus interchange of the two adjacent hierarchy
levels**.  At fixed row names it is implemented by the offset transport

```text
t_c(b,a)=t_(sigma c)(a,b)+Delta_c                  (5.7)
```

from R-766, with nonzero `Delta_c` on the side corners.  It maps a raw
marked term to its fully transported partner, not necessarily to the
natural marked term with the same coefficient.

There are therefore three distinct facts.

1. The Hermitian response-arm involution swaps the two off-word arms and
   conjugates their coefficients.  R-766 Section 2.3 records explicitly
   that it does not swap the active scales.
2. Complete levelwise R-425 arm exchange may pair whole finite aggregates,
   but by (5.2)--(5.5) it changes which adjacent-square rows are active and
   which define the insertion color.
3. The exact active-axis transpose (5.6)--(5.7) preserves the root-cycle
   incidence type only after a level interchange and mark transport.  It
   therefore reads a different nested order/chart.

R-767C proves that one deterministic boundary-null grid and one finite
surrogate catalogue may be used for any already prescribed finite family
of these orders.  It gives convergence of the marked scalar in each order.
It does **not** say that two different ordered limits are equal.  Such an
equality is precisely the WAP/order-exchange statement still under attack.

Even if one grants an ideal termwise `00/P <-> 11/Q` partner which somehow
preserves (5.4), the late-level ledger of Section 3 remains.  An `a_ell`
free coordinate with `ell>k` becomes a `b_ell` free coordinate with the
same strict level inequality.  It is after the reader coordinate at level
`k` in both internal block orders.  Arm exchange does not reverse
`1<2<...<d`.

Thus the inference

```text
every free level has an a-active or b-active side
+ both complete arm orders
 -> one reader-last side for the same raw insertion scalar              (5.8)
```

is false.  A new theorem could still exploit cancellation between the
**complete** R-767 telescopes along two globally arm-paired swap paths.  It
would have to track the coefficient, phase, transported `d`, matching
reader and nested order simultaneously.  No registered arm symmetry or
boundary-null-grid lemma supplies that theorem termwise.

---

## 6. Exact relationship to the critical matching gate

R-772's no-free set at one level is the disjoint union

```text
C: root digits unequal;
D: root digits equal and every remote matching pair equal.    (6.1)
```

The depth-`d` lock requires membership in `C union D` at **every** level.
The critical all-common matching trace is a protected normalization inside
that depthwise lock.  R-773 then splits its distinguished word matching by
exact signed gaps and kills the heavy gap fibers, leaving
`G_critical-thin-gap-JOINT`.

The late-free ledger belongs to `C union D` through the reader cut and to
the complement at level `ell`.  Hence

```text
late-free sector intersect depth-d no-free lock =empty.        (6.2)
```

No normalization argument can identify the two supports.  R-772's
exponential estimate applies to `L^d/A^d=theta^d`; the post-reader sector
after a fixed cut has the different asymptotic (3.9).  Promoting it to the
critical matching gate would silently replace `theta^k` by `theta^d` and
discard all later digit information.

The matching-row and protected-coordinate classes of Section 2 are also
not automatically critical matching atoms.  A fixed root fiber carrying
positive protected mass, or an actual all-common self-diagonal trace, is an
additional weighted statement.  Address equality at one coordinate does
not provide it.

---

## 7. Minimal corrected gates

The reader-last route now has three genuinely different endpoints.

### `G_post-reader-raw-WAP`

For every bounded raw R-767 one-insertion term whose only external free
coordinates occur after the matching row, the active matching-row/future
coordinate table has equal existing ordered limits.  Equivalently, it has
a physically typed reflexive factorization or another graph-origin estimate
which permits moving the future coordinate before the matching row while
preserving `d`, the root reader and the marked chart.

This gate is termwise and needs no response positivity.  It is still not a
consequence of fixed-test WOT convergence or finite polynomial degree.

### `G_two-path-arm-paired-reader-release`

As an alternative, pair the complete R-767 telescopes along the two
globally arm-exchanged sorting paths and prove that every late-free term is
cancelled by, or exactly identified with, a reader-last transported term,
with the coefficients, conjugations, side coboundary and reader all
preserved.  Equations (5.2)--(5.7) are the mandatory typing test for such a
lemma.

### `G_critical-thin-gap-JOINT`

After all genuinely no-free protected addresses have been isolated, apply
the already registered R-773 heavy-fiber theorem and close the remaining
many-thin-gap marked trace.  This gate must not be invoked on the late-free
sector.

Proving either of the first two gates would eliminate the third address
class left by the present report.  It would still leave the
matching-row/protected-coordinate release and the genuine R-773 thin-gap
gate unless the same proof also types those sectors.

---

## 8. Final ledger

```text
one R772-free full level
 -> at least one root-neutral one-sided active coordinate;      PROVED

that coordinate before the matching row and chart-stable
 -> zero raw-term ordered limit;                                PROVED R773

different raw terms use different such coordinates
 -> zero finite subaggregate;                                   PROVED

earliest free level
 -> reader-last coordinate;                                     FALSE
                                                     late-level ledger

free coordinate after the matching row
 -> R772 no-free address lock;                                  FALSE

locked through a reader cut but free later
 -> count (3.8), fraction (3.9);                                PROVED

finite number of post-reader levels
+ fixed-test graph convergence
 -> legal order exchange;                                       NO
                                                     one-coordinate half-graph

global levelwise arm exchange
 -> R766 active-axis transpose in the same fixed-d chart;       FALSE
                                                     equations (5.2)--(5.6)

both grouped arm orders
 -> every one-sided free level is reader-last;                   FALSE
                                                     ell>k ledger

R767 common boundary-null grid for both orders
 -> equality of their ordered raw-term limits;                   NO

depthwise no-free protected sector
 -> R773 heavy/thin critical matching split;                     PROVED REDUCTION

late-free post-reader sector
 -> that critical matching split;                               FALSE SUPPORT

G_post-reader-raw-WAP or G_two-path-arm-paired-reader-release
 -> elimination of the late-free sector;                        SUFFICIENT,
                                                                 OPEN.
```

No literal nonproduct graph cluster, counterexample to multiple mixing, or
proof of the universal theorem is obtained.
