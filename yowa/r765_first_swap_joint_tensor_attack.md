# R-765: first-swap mixed-history tensor and the nonlinear atom gate

## 0. Verdict

The exact depth-`d` physical flat admits a useful four-block decomposition
at every adjacent `b_j <-> a_(j+1)` exchange.  Let the old row be

```text
p(m)=(0,p_1(m),...,p_s(m))
```

and define the commuting row polynomials

```text
A_k=sum_(i=1)^s U^[p_i(a_k)],
B_k=sum_(i=1)^s U^[p_i(b_k)].                       (0.1)
```

For the R-425 row with roles `(epsilon,i)`, the unit physical word flat is

```text
v_d=(2s)^(-d/2) product_(k=1)^d(A_k+B_k)q.         (0.2)
```

Freeze every parameter except `b=b_j` and `a=a_(j+1)`, and absorb all
other commuting row polynomials into `C`.  Then exactly

```text
v_d(a,b)=c_d C[
 A_j A_(j+1)(a)       + A_j B_(j+1)
+B_j(b)A_(j+1)(a)     + B_j(b)B_(j+1)]q.           (0.3)
```

The four terms are respectively `a`-only, frozen, jointly `(a,b)`-moving,
and `b`-only.  Formula (0.3) compresses the mixed `(1,0)` address family
identified in R-764 into the single operator product

```text
z_(a,b)=C B_j(b)A_(j+1)(a)q.                       (0.4)
```

The product (0.4) is not by itself the WAP obstruction.  For every fixed
linear reader `F`, commutativity and unitarity give the separated matrix
coefficient

```text
<F,C B_j(b)A_(j+1)(a)q>
 =<B_j(b)^* C^*F,A_(j+1)(a)q>.                     (0.5)
```

Thus every single fixed linear reading of the mixed block is a Hilbert
pairing.  This does not yet cover the complete polarized response: diagonal
multipliers and products of readers can retain a transverse all-two cycle.

One further unresolved tensor is created one step later by the R-749 whole-depth
label.  If `Window` is the frozen finite orbit window, `clip` the fixed
clipping map, and `pi` the finite quantizer, then the literal pulled-back
atom reader is

```text
chi_(gamma,a,b)
 =1_( pi(clip(Window(v_d(a,b))))=gamma ).           (0.6)
```

Let `p_gamma^g` be the frozen numerical atom weight in the completed grouped
law.  The physical AFS coefficient does not renormalize it after pullback.
The associated multiplier and positive finite-rank frame are

```text
htilde_(gamma,a,b)=chi_(gamma,a,b)/sqrt(p_gamma^g),
M_(gamma,a,b)=M_[htilde_(gamma,a,b)],
S_(a,b)=sum_gamma
 |htilde_(gamma,a,b)><htilde_(gamma,a,b)|.          (0.7)
```

The finite physical atom masses may differ from `p_gamma^g`, so `S_(a,b)`
is generally not an orthogonal conditional-expectation projection.  Active
renormalization would change the frozen AFS scalar.  Idempotence is not used
below; the obstruction is the joint motion of this fixed-weight frame.

Equations (0.6)--(0.7), not the linear mixed block (0.4), give a concrete
nonlinear joint-dependence tensor.  They are not an exhaustive description
of the first-swap gate: the all-two sector described in Section 5.1 can
survive even after every individual fixed-reader linearization.  Finite
output cardinality gives finite rank at
each completed `(a,b)` but no projective or Hilbert separation of the map
over the whole active table.

The current outcome is therefore

```text
physical depth-d flat
 -> exact four-block adjacent-swap decomposition;              PROVED

mixed linear block + fixed linear reader
 -> separated Hilbert matrix coefficient;                      PROVED

R733 bounded local payload without the moving atom
 -> finite fixed-reader Hilbert pairings;                       POSSIBLE /
                                                        termwise when typed

whole-depth finite quantizer applied to the four-block flat
 -> finite a|b projective/HS separation;                        NOT IMPLIED

actual R749 atom multiplier family (0.6)
 -> WAP over the first-swap table;                              OPEN

transverse all-two cycle with its actual marks/weights
 -> equality of the two first-swap limits;                      OPEN

bounded projective/HS expansion of every complete response scalar
 -> G_first-stage-WAP;                                         PROVED
                                                           conditionally.
```

This isolates a smaller target than “separate the additive histories.”  The
additive mixed history is harmless under each fixed linear reader.  The two
remaining response-level gates are uniform control of the nonlinear
finite-label functional after singular same-source graph pullback and the
marked transverse all-two cycle.  No multiple-mixing theorem or counterexample
is claimed.

---

## 1. Exact depth-`d` operator polynomial

The R-425 output row has roles

```text
q_((0,i))(M)=p_i(a_M),
q_((1,i))(M)=p_i(b_M).                              (1.1)
```

A hierarchy word is

```text
w=((epsilon_1,i_1),...,(epsilon_d,i_d)).
```

Its persistent time is

```text
tau_w=sum_(k=1)^d p_(i_k)(c_(epsilon_k,k)),
c_(0,k)=a_k,
c_(1,k)=b_k.                                       (1.2)
```

Therefore its payload copy is

```text
U^[tau_w]q=product_(k=1)^d
 U^[p_(i_k)(c_(epsilon_k,k))]q.                    (1.3)
```

All powers of the same Koopman unitary commute.  Summing (1.3) first over
the old role indices and then over the replica bits factors the word sum as

```text
sum_w U^[tau_w]q=product_k(A_k+B_k)q.               (1.4)
```

There are `(2s)^d` words, so normalization proves (0.2).

This factorization is exact at every finite legal row.  It uses no limit,
mixing rate, or collision approximation.

---

## 2. Every adjacent swap has the same four corners

Fix `j<d`.  The factors with `k` different from `j,j+1` are frozen and
form

```text
C=product_(k notin {j,j+1})(A_k+B_k).              (2.1)
```

At the swap only `B_j=B_j(b)` and `A_(j+1)=A_(j+1)(a)` move.  The other
two factors at those levels are frozen.  Expanding

```text
(A_j+B_j(b))(A_(j+1)(a)+B_(j+1))                  (2.2)
```

gives (0.3).

In address notation, fixing every bit except `(epsilon_j,epsilon_(j+1))`
produces the four dependency types

```text
(0,0): a-only,
(0,1): frozen,
(1,0): jointly (a,b)-moving,
(1,1): b-only.                                     (2.3)
```

For every fixed choice of the other `d-2` branch bits, old roles, and word
suffix, the mixed corner contains the additive time

```text
p_i(b_j)+p_l(a_(j+1))+tau_frozen.                  (2.4)
```

Thus the first-swap obstruction is local in the two adjacent levels; later
depth only supplies the common frozen operator `C` and multiplicity.

---

## 3. The mixed linear block is a matrix coefficient

Let

```text
z_(a,b)=C B(b)A(a)q.
```

For a fixed `F in L2`,

```text
<F,z_(a,b)>
 =<C^*F,B(b)A(a)q>
 =<B(b)^*C^*F,A(a)q>.                              (3.1)
```

Put

```text
Phi_b=B(b)^*C^*F,
Psi_a=A(a)q.                                       (3.2)
```

At a frozen depth these are bounded families: each row polynomial is a sum
of the fixed finite number `s` of unitaries, so its operator norm is at
most `s`, while `C` has a finite depth-dependent norm.  Hence (3.1) is a
bounded separated Hilbert pairing.  The bound may grow with depth; the
first-swap double-limit argument does not require otherwise.

The same observation handles any finite sum of fixed linear readings.
It does not handle a reader selected as a nonlinear function of the current
`z_(a,b)` or of the full four-corner flat.  Nor may one apply (3.1)
separately and then infer the same factorization for a polarized product:
the intervening diagonal multipliers can identify occurrences according to
a second pairing and leave the all-two cycle below.

---

## 4. The nonlinear atom tensor

The R-749 label is chosen after the hierarchy flat is completed.  It reads
a finite orbit window of the clipped flat and then applies a finite
quantizer.  Substituting (0.3) into that fixed measurable map gives (0.6).

Although `gamma` ranges over a fixed finite catalogue, the functions

```text
(a,b)->chi_(gamma,a,b) in L2(X)                    (4.1)
```

may move through an infinite, nonprecompact family.  A response term then
has the form

```text
<M_(gamma,a,b)Phi_a,Psi_b>                         (4.2)
```

or a finite polarization of such terms.  Equation (4.2) is not separated
because the multiplier is current on both sides of the parameter cut.

A finite output alphabet does not control this.  Even the scalar joint
additive statistic

```text
r(a,b)=b-a
```

followed by the binary quantizer `1_(r(a,b)>=0)` produces the half-graph
`1_(a<=b)`.  Thus a two-valued nonlinear function of a jointly additive
input can have the order property and fail WAP.  This is only a parameter
stress, not a realization by the actual R-749 graph label.

---

## 5. Why continuity-set approximation does not close the gate

On the grouped limiting law, the atom indicators in (0.6) can be
approximated in `L2` by bounded continuous functions of the finite clipped
window.  That fact is used to realize each already fixed atom on suitable
finite graph rows.

The first-swap table asks for control while `(a,b)` ranges over an entire
active cofinal set.  Grouped-law `L2` approximation is not automatically
uniform after restriction to the singular same-source graphs.  The exact
graph restriction norm from R-764 grows on finite models, and the
null-graph representative chart shows that product-law equivalence classes
alone do not determine graph pullbacks.

Consequently one cannot replace the hard atom by a soft polynomial across
the whole active table without a new uniform boundary or provenance
theorem.  If such a theorem were proved, a finite projective approximation
could become a route to WAP; it is not presently registered.

---

## 5.1 The independent all-two cycle gate

There is a finite combinatorial corner not captured by the single atom
tensor (0.6).  On the occurrence set let

```text
P=ker A,
Q=ker theta.                                       (5.1)
```

In the all-two sector both `P` and `Q` are perfect matchings.  It is not
valid to infer `P=Q`.  For example, for `r>=3` and occurrences `(i,e)` with
`e in {0,1}`, take

```text
A(i,e)=i,
theta(i,0)=i,
theta(i,1)=i+1 mod r.                              (5.2)
```

Then the coefficient pairs `(A(x),theta(x))` are all distinct, the two
matchings share no edge, and `P union Q` is an alternating cycle (or, in
general, a disjoint union of alternating cycles).  R-046 covers the aligned
case `P=Q`, and R-494 deletes a nonidentical shared edge.  Neither applies
to (5.2).

R-467 proves symmetry, hence equality of the ordered limits, for the
**complete unmarked cycle-type conjugacy-class aggregate with a common
payload**.  It does not prove the same assertion for an arbitrary
individual colored/marked term with frozen response weights.  R-499 obtains
Hilbert--Schmidt decay only after summing the complete physical signed
history aggregate at that depth, not termwise.  A missing reduction must
therefore show that the actual R-749 response has exactly one of those
aggregate forms, or prove WAP/equal limits directly for its marked cycle.
Call this independent requirement `G_cycle-WAP` (equivalently the
first-swap statement `G_PG-cycle-swap`).

---

## 6. Minimal sufficient response statement

The following full-response gate is weaker than a common physical label
coupling and more specific than arbitrary first-stage WAP.

### `G_atom-cut(full)`

After freezing a depth and all other physical parameters, every complete
retained response scalar -- including terms involving (0.6), their finite
polarizations, and every transverse all-two cycle with its actual frozen
marks and weights -- admits, uniformly over the whole active cofinal
`(a,b)` table, an expansion

```text
H(a,b)=sum_(nu<=K_d)<Phi_(nu,a),Psi_(nu,b)>_(calH_(nu,d))+r(a,b), (6.1)
```

with finite depth-dependent `K_d`, bounded side families, and a remainder
whose two relevant iterated limits vanish.  A bounded infinite Hilbert
direct sum is equally sufficient.

Under `G_atom-cut(full)`, the main sum is WAP and the remainder is invisible in
the two iterated limits.  The R-764 legalization therefore closes the
adjacent swap.  A finite catalogue of response terms is handled by a finite
direct sum and intersection of tails.

R-733 supplies finite expansions of the local cell payload, not (6.1) for
the nonlinear atom multiplier.  R-749 supplies finite pointwise atom rank,
not bounded separation rank of (4.1).  R-467 and R-499 apply only to the
complete aggregates just specified, not automatically to each actual
marked response term.  Thus `G_atom-cut(full)` remains open.  An atom-only
version of (6.1) would not by itself settle `G_cycle-WAP`.

---

## 7. Handoff

One branch of the first-swap problem has now been reduced to a literal
tensor:

```text
(a,b) -> M_[1_(pi(clip(Window(v_d(a,b))))=gamma)],
```

with `v_d(a,b)` given by the four-corner operator formula (0.3).

The linear additive geometry on either side of the quantizer is already
compatible with Hilbert matrix coefficients.  Two response-level branches
remain: show that the actual whole-depth finite-label multiplier has no
order-property escape after same-source graph pullback, and handle the
transverse marked all-two cycle.  Either prove these separately through the
graph-origin gates `G_PG-HA` and `G_PG-cycle-swap`, or construct the
depth-dependent separated approximation in `G_atom-cut(full)` for every
complete response scalar.

No registered theorem currently does either.  The result is a strict
localization of `G_first-stage-WAP`, not its solution.
