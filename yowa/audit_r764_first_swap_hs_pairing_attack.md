# Independent hostile audit of R-764 first-swap HS pairing attack

## 0. Verdict

**ACCEPT.  THE REVISED PRIMARY CORRECTLY USES A FROZEN-WEIGHT ATOM FRAME,
AND ITS CORE SEPARATION-RANK DIAGNOSIS IS SOUND.**

Three parts check independently.

1. The Bernoulli majority table really is the separated
   Hilbert--Schmidt pairing `Tr(P_mR_n)`.  Its binary atoms have their exact
   physical masses, so `P_m` is an orthogonal conditional-expectation
   projection and the table is WAP.
2. The depth-two history table is correct.  After freezing `a_1,b_2`, the
   `(1,0)` branch has the genuinely joint time

   ```text
   p_i(b_1)+p_j(a_2).                                  (0.1)
   ```

3. Pointwise finite rank of a jointly `(a,b)`-dependent atom reader does
   not bound separation rank across the `a|b` cut.  The rank-two half-graph
   stress proves this exact soft no-go.

The material typing point in (0.5) and Section 3 is now handled correctly.
R-749 first freezes the numerical completed-law atom masses

```text
p_gamma>0.                                             (0.2)
```

On a finite active graph pullback let

```text
A_(gamma,a,b) subset X,
q_(gamma,a,b)=mu(A_(gamma,a,b)).                       (0.3)
```

There is no registered whole-table identity
`q_(gamma,a,b)=p_gamma`.  The actual retained feature reader keeps the
frozen denominator:

```text
htilde_(gamma,a,b)=1_(A_(gamma,a,b))/sqrt(p_gamma).   (0.4)
```

Consequently the literal finite-rank positive operator is the atom frame

```text
S_(a,b)=sum_gamma
 |htilde_(gamma,a,b)><htilde_(gamma,a,b)|,            (0.5)
```

whose nonzero eigenvalues are

```text
q_(gamma,a,b)/p_gamma.                                (0.6)
```

It is an orthogonal projection only when all active masses equal their
frozen completed-law masses.  Renormalizing by `q_(gamma,a,b)` to manufacture
a conditional expectation changes the physical scalar and is not licensed.

This correction does not rescue separation.  The operator `S_(a,b)` still
has rank at most `|Gamma|`, still depends jointly on `(a,b)`, and still need
not have a representation `S_a` or a separated trace pairing `Tr(S_aR_b)`.
The rare-atom floor bounds its finite-row Hilbert--Schmidt norm, but a bound
on a joint family is not a separation theorem.

Thus the corrected outcome is

```text
majority table -> separated S_2 pairing/WAP;                    PROVED

depth-two mixed (1,0) history -> joint (a,b) reader;            PROVED

actual R749 active reader -> conditional projection P_(a,b);    FALSE
                                          without active-mass equality

actual R749 active reader -> finite-rank positive atom frame
S_(a,b) with frozen weights;                                   PROVED

pointwise finite atom-frame rank + finite R733 payload rank
 -> finite a|b separation rank;                                FALSE
                                                       as a soft implication

genuine active table -> separated HS/reflexive pairing;         OPEN

separated per-depth whole-table pairing -> first legal swap;    PROVED
                                                         conditionally.
```

The revised primary uses precisely this fixed-weight frame notation in
(0.5), (3.1)--(3.3), and the final handoff.  Its majority calculation,
history table, rank-versus-separation warning, and conditional Proposition
6.1 all survive the provenance correction.

No graph counterexample and no multiple-mixing theorem is obtained.

---

## 1. Exact frozen-weight atom ledger

For a completed grouped atom `A_gamma` of mass `p_gamma`, R-749's feature
entry is

```text
sqrt(p_gamma) E(X_w|A_gamma)
 =p_gamma^(-1/2) int_(A_gamma)X_w dmu
 =<X_w,1_(A_gamma)/sqrt(p_gamma)>.                    (1.1)
```

The number `p_gamma` is therefore part of the frozen numerical coefficient.
After choosing a continuity-set representative and pulling it to active
parameters, the same formula uses (0.4), not the reader normalized by its
new finite-row mass `q_(gamma,a,b)`.

The active atom sets are disjoint, so

```text
<htilde_gamma,htilde_delta>=0,                 gamma!=delta,
||htilde_gamma||_2^2=q_gamma/p_gamma.                 (1.2)
```

Equation (0.6) follows.  In particular

```text
S_(a,b)^2=S_(a,b)
 iff q_(gamma,a,b)=p_gamma for every active gamma.     (1.3)
```

If every retained `p_gamma>=delta`, then, uniformly over finite active
rows,

```text
||S_(a,b)||_(S_2)^2
 =sum_gamma(q_(gamma,a,b)/p_gamma)^2
 <=|Gamma|/delta^2.                                   (1.4)
```

This is a useful bound, but it places the **joint** map `(a,b)->S_(a,b)` in
a bounded Hilbert--Schmidt ball.  Grothendieck requires two separated maps,
not one jointly indexed map.  The half-graph stress in the primary already
uses the special case where (1.3) happens to hold, so it remains a valid
no-go for the soft rank implication.

---

## 2. Depth-two history audit

Let the first R-425 level choose replica bit `epsilon_1`, old role `i`, and
the second choose `epsilon_2`, old role `j`.  Persistence adds their old-row
times:

```text
tau_((epsilon_1,i),(epsilon_2,j))
 =p_i(c_(epsilon_1,1))+p_j(c_(epsilon_2,2)),
c_(0,k)=a_k,       c_(1,k)=b_k.                     (2.1)
```

After freezing `a_1,b_2`, the dependency table is exactly

```text
(0,0): p_i(a_1)+p_j(a_2);        a_2 only,
(0,1): p_i(a_1)+p_j(b_2);        frozen,
(1,0): p_i(b_1)+p_j(a_2);        joint,
(1,1): p_i(b_1)+p_j(b_2);        b_1 only.           (2.2)
```

Thus the primary correctly identifies the first mixed history.  Commutation
of the two integer summands in the `(1,0)` time does not separate a
nonlinear atom of the whole completed grid.

With the corrected reader, the schematic joint term should be written

```text
int htilde_(gamma,a,b)(x)
 f(T^[p_i(b)+p_j(a)]x)G_a(x)conjugate(H_b(x))dmu(x). (2.3)
```

This retains the primary's separation obstruction without asserting an
active conditional expectation.

---

## 3. Finite rank is not separation rank

The distinction is exact:

```text
pointwise rank:
 rank S_(a,b)<=|Gamma| for every completed pair (a,b);

separation rank:
 H(a,b)=sum_(nu<=K)<Phi_(nu,a),Psi_(nu,b)>,
 with whole-table bounded separated families.                    (3.1)
```

The first statement contains no relationship between the ranges at two
different parameter pairs.  Even rank-two conditional projections, a
strict subclass of the corrected positive frames, can be selected jointly
to give `1_(a<=b)`.  Hence replacing `P_(a,b)` by `S_(a,b)` weakens no
negative conclusion.

R-733 controls finite projective rank inside the local payload.  It does
not expand the nonlinear whole-flat indicator across the `a|b` cut.  The
two finite-rank statements live on opposite sides of the graph pullback and
cannot be multiplied into a separation-rank theorem.

---

## 4. Corrected handoff

The viable Hilbert--Schmidt route is not “prove that every active reader is
a low-rank projection.”  Low rank is already present in the corrected
frame sense.  The required statement is

```text
G_first-stage-HS:
for each fixed depth, factor the entire active response table through
bounded separated Hilbert families; all bounds may depend on that depth. (4.1)
```

The majority model satisfies (4.1) because it has the genuine separated
operator pairing `Tr(P_mR_n)`.  The genuine R-749 table remains open because
its atom frame is `S_(a,b)`, not `S_a`, and its mixed history is (2.2).

The frame/projection distinction is material to provenance but local to the
proof ledger: the revised operator typing leaves the identified open lemma
unchanged.
