# R-764: first-swap Hilbert--Schmidt pairing attack

## 0. Verdict

The Bernoulli majority table from R-749 is WAP for an exact reason which
was not used in its diagonal-versus-rectangular stress.  If

```text
e_N(m,n)=||P_mv_n||_2^2
         -N^(-1)sum_w||P_mX_(w,n)||_2^2,
```

then

```text
e_N(m,n)=Tr(P_mR_n),
R_n=|v_n><v_n|-N^(-1)sum_w|X_(w,n)><X_(w,n)|.       (0.1)
```

For fixed `N`, `P_m` has rank two and `||R_n||_(S_2)<=2`.  Thus (0.1) is a
bounded separated pairing in the Hilbert space of Hilbert--Schmidt
operators.  Its two ordered iterated limits agree.  The positive diagonal
Cesaro average in the stress is not an iterated limit and does not contradict
WAP.

The genuine depth-two R-749 table does not inherit (0.1) from finite label
rank and the R-733 payload bound alone.  Write the old row as

```text
p(m)=(0,p_1(m),...,p_s(m))
```

and its R-425 square row as

```text
q_((0,i))(M)=p_i(a_M),
q_((1,i))(M)=p_i(b_M).                              (0.2)
```

At hierarchy depth two, a physical cell indexed by
`((epsilon_1,i),(epsilon_2,j))` has time

```text
tau=p_i(c_(epsilon_1,1))+p_j(c_(epsilon_2,2)),
c_(0,k)=a_k,       c_(1,k)=b_k.                    (0.3)
```

Freeze `a_1,b_2`, put `a=a_2`, `b=b_1`, and inspect the four branch
histories:

```text
(0,0): p_i(a_1)+p_j(a);       a-only,
(0,1): p_i(a_1)+p_j(b_2);     frozen,
(1,0): p_i(b)+p_j(a);         jointly (a,b)-dependent,
(1,1): p_i(b)+p_j(b_2);       b-only.              (0.4)
```

The mixed `(1,0)` cells are part of the completed physical word grid.  The
whole-depth R-749 label is a nonlinear quantization of an orbit window of
the flat of that full grid.  Let `p_gamma^g` be the numerical atom weight in
the frozen completed grouped law.  The physical AFS scalar keeps this
weight fixed during the swap.  After graph pullback its literal atom readers
and positive finite-rank frame therefore have the type

```text
htilde_(gamma,a,b)=1_(L_(a,b)=gamma)/sqrt(p_gamma^g),
S_(a,b)=sum_gamma
 |htilde_(gamma,a,b)><htilde_(gamma,a,b)|.          (0.5)
```

In general `mu(L_(a,b)=gamma)` need not equal `p_gamma^g`, so `S_(a,b)` is
not the conditional-expectation orthoprojection for the physical pullback.
Renormalizing by the current physical atom mass would change the frozen AFS
scalar and is not licensed.  Crucially, (0.5) is still joint: it is not
`htilde_(gamma,a)` and not `S_a`.  A typical atom-feature entry contains the
joint multiplier

```text
int htilde_(gamma,a,b)(x)
    f(T^[p_i(b)+p_j(a)]x) G_a(x) conjugate(H_b(x)) dmu(x). (0.6)
```

Equation (0.6) is the minimal joint-dependence tensor exposed by this
attack.  Pointwise rank `rank(S_(a,b))<=|Gamma|` does not bound the
separation rank of the two-parameter map `(a,b)->S_(a,b)`.

R-733 does not change that conclusion.  It gives a fixed finite
cell-projective expansion of the local payload after the depth is
completed.  It neither linearizes the nonlinear atom indicator in (0.5)
nor separates the mixed additive history in (0.6) across the active
`a|b` cut.

Therefore the exact result is

```text
majority label P_m + payload operator R_n
 -> separated S_2 pairing and WAP;                         PROVED

finite rank of every completed S_(a,b)
 -> separated a-versus-b Hilbert pairing;                  FALSE
                                                     as a soft implication

R733 finite cell-projective payload
 -> separation of the whole-depth atom multiplier;         NOT IMPLIED

genuine R749 first-swap table
 -> bounded separated HS/Hilbert representation;           OPEN

such a representation on each fixed active table
 -> G_first-stage-WAP and one legal first swap;             PROVED
                                                          conditionally.
```

The obstruction is sharply scoped.  It does not prove that the actual
R-749 table is non-WAP; it identifies the exact mixed history which a
positive origin theorem must control.  No multiple-mixing theorem or
counterexample is claimed.

---

## 1. Why the majority stress is already Hilbert--Schmidt

For a finite-rank orthogonal projection `P` and a vector `z`,

```text
Tr(P|z><z|)=<z,Pz>=||Pz||_2^2.                     (1.1)
```

Applying (1.1) termwise proves (0.1).  In the majority construction,
`P_m=E(.|sigma(L_m))` has two equiprobable atoms and hence rank two.  The
block variables are orthonormal, so `||v_n||_2=||X_(w,n)||_2=1` and

```text
||P_m||_(S_2)=sqrt(2),
||R_n||_(S_2)
 <=||v_n||_2^2+N^(-1)sum_w||X_(w,n)||_2^2
 =2.                                                (1.2)
```

Consequently

```text
e_N(m,n)=<P_m,R_n>_(S_2)                            (1.3)
```

is one bounded Hilbert pairing over the entire infinite `(m,n)` table.
For the disjoint Bernoulli blocks it happens to equal

```text
e_N(m,n)=E_N^grp 1_(m=n).                           (1.4)
```

Both ordered iterated limits of (1.4) are zero.  Its diagonal average is
`E_N^grp`, while its rectangular average tends to zero; WAP never equates
those two averages.

This distinction removes the majority model as an objection to the
qualitative first-swap factorization route.  The model remains a valid
objection to replacing synchronized diagonal selection by a rectangular
average without a WAP/double-limit argument.

---

## 2. Exact depth-two additive histories

Formula (0.3) follows directly from persistence.  At the first hierarchy
level the selected R-425 row index `M_1` expands into `(a_1,b_1)`; at the
second it expands into `(a_2,b_2)`.  A word chooses one R-425 replica bit
and one old role at each level, and persistence adds the two old-row times.

The grouped constant-bit subgrids are

```text
(epsilon_1,epsilon_2)=(0,0):   history (a_1,a_2),
(epsilon_1,epsilon_2)=(1,1):   history (b_1,b_2).   (2.1)
```

The physical completed grid also contains the two mixed-bit subgrids.
After freezing `a_1,b_2`, the `(1,0)` subgrid contains every time

```text
p_i(b_1)+p_j(a_2).                                  (2.2)
```

This is the first location where the parameter order

```text
(a_1,b_1),(a_2,b_2)
```

differs from the grouped order

```text
(a_1,a_2),(b_1,b_2).
```

Finite Koopman powers commute in (2.2), but that does not split a nonlinear
function of the full completed configuration into one function of `a_2`
and one function of `b_1`.

---

## 3. The frozen-weight finite-label frame after graph pullback

On the abstract completed hierarchy, the R-749 label is finite and the
conditional expectation onto its atom field has rank at most
`m=|Gamma|`.  This rank statement is internal to each completed state.

Pull the same atom formula back to the finite one-`T` source at active
parameters `(a,b)`.  Because the atom reads an orbit-window quantization of
the full flat, (0.4) gives a family of partitions

```text
{A_(gamma,a,b):gamma in Gamma}                     (3.1)
```

and the fixed-weight frame (0.5).  Rare-atom deletion gives
`p_gamma^g>=delta`, hence bounds
`||htilde_(gamma,a,b)||_infinity<=delta^(-1/2)`, but it does not change the
joint parameter type.  The abstract completed-law conditional expectation
is an orthoprojection; its finite physical pullback with frozen grouped
weights generally is not.

Even if every local payload occurrence were already separated, the atom
multiplier produces terms of the schematic form

```text
<M_(htilde_(gamma,a,b)) Phi_a, Psi_b>.             (3.2)
```

The multiplication operator in (3.2) depends on both parameters.  Moving
it to either side leaves that side dependent on both.  Calling its range
finite dimensional at each `(a,b)` does not place all ranges in one fixed
finite-dimensional space and does not make (3.2) a separated pairing.

The obstruction can also be written in trace language.  The most one gets
formally is

```text
H(a,b)=Tr(S_(a,b) R_(a,b))                          (3.3)
```

or a finite sum of such terms.  Equation (3.3) is not of the majority type
`Tr(P_aR_b)`.  The distinction between `S_(a,b)` and a projection only
strengthens the need for literal provenance; the joint-dependence verdict
does not use idempotence.

---

## 4. Rank-two joint projections can carry the order property

Finite projection rank alone cannot repair (3.3).  On the uniform
four-point space `Omega={-1,1}^2`, let

```text
e(x,y)=x,
P^x=E(.|x),
P^y=E(.|y),
R=|e><e|.                                           (4.1)
```

Both `P^x` and `P^y` are conditional expectations onto balanced binary
labels and have rank two.  Nevertheless

```text
Tr(P^xR)=1,
Tr(P^yR)=0.                                         (4.2)
```

Define

```text
P_(a,b)=P^x if a<=b,       P_(a,b)=P^y if a>b.     (4.3)
```

Then every projection in (4.3) has rank two and the payload operator `R`
is fixed rank one, but

```text
Tr(P_(a,b)R)=1_(a<=b).                              (4.4)
```

The table has opposite ordered limits and no bounded reflexive separated
factorization.  This is an abstract joint-projection stress, not a graph
realization of (0.4).  Its role is only to prove that pointwise finite label
rank does not imply WAP without parameter provenance.

---

## 5. What R-733 separates, and what it does not

R-733 writes each symmetric pair payload as a bounded sum of elementary
cell products

```text
f(x)g(y)+g(x)f(y).                                  (5.1)
```

After restriction to a fixed graph edge, an elementary term becomes a
bounded product of Koopman translates.  This controls the number of
payload factors, their projective coefficient mass, and their
`L_infinity` norms.

It does not provide a projective expansion of the atom indicator
`1_(L_(a,b)=gamma)` across the parameter cut.  In particular, quantizing a
sum which includes

```text
f(T^[p_i(b)+p_j(a)]x)                              (5.2)
```

is nonlinear.  The finite output alphabet of that quantizer bounds the
number of values, not the separation rank of the resulting `(a,b)` table.

Thus finite cell-projective payload rank and finite atom rank are two
different notions.  Their composition through the moving graph pullback
does not have a registered finite-rank theorem.

---

## 6. Conditional closure

The following statement is immediate but exactly typed.

### Proposition 6.1 (`G_first-stage-HS`)

Freeze a depth, all other row parameters, and one finite response
catalogue.  Suppose every resulting first-swap table has a representation

```text
H_q(a,b)=sum_(nu<=K_d)<Phi_(q,nu,a),Psi_(q,nu,b)>_(calH_(q,nu,d)), (6.1)
```

where `K_d<infinity` and the two vector families are bounded over the whole
active cofinal table.  The spaces, ranks, and bounds may depend arbitrarily
on the frozen depth.  Then every `H_q` is WAP, its two existing iterated
limits agree, and the R-764 legalization selects `b_1` before `a_2` beyond
the full R-730 threshold.

The operator special case

```text
H(a,b)=Tr(S_a^*T_b),
sup_a||S_a||_(S_2)<infinity,
sup_b||T_b||_(S_2)<infinity                         (6.2)
```

is (6.1) in the Hilbert space `S_2`.

#### Proof

Take the finite Hilbert direct sum over `(q,nu)`.  Bounded Hilbert sets obey
Grothendieck's double-limit criterion.  Apply the scalar conclusion to each
member of the finite catalogue and intersect the resulting cofinal tails.
R-764 Proposition 1.1 then gives the legal point.  No constant uniform in
depth is used.  QED.

An origin proof could establish (6.1) by showing that the joint atom
multiplier in (3.2) has a finite or bounded Hilbert projective expansion
across the `a|b` cut.  R-749 and R-733 do not presently give that theorem.

---

## 7. Handoff

The majority calculation shows that diagonal/rectangular mismatch is not
the right obstruction to qualitative first-swap WAP.  The exact remaining
question is narrower:

> Does the actual R-749 whole-depth frozen-weight atom frame, after the mixed
> additive history (2.2) is pulled back to one source, belong to a bounded
> reflexive/separated family over the entire active `(a_2,b_1)` table?

A positive answer, even with arbitrarily depth-dependent finite constants,
closes the first swap.  A negative answer would require an actual
order-property realization compatible with the R-749 graph provenance;
the rank-two stress in Section 4 is not such a realization.

Thus `G_first-stage-HS` remains open, and the minimal unresolved tensor is
the jointly moving atom multiplier `M_(htilde_(gamma,a,b))` attached to the
mixed `(1,0)` history.
