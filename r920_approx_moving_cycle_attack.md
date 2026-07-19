# R-920: the two triangular moving-cycle orders do not commute

## 0. Verdict

**FIXED-WINDOW RELATIVE-IID REPLICA EXTRACTION EXTENDS TO EVERY FIXED
FINITE SET OF TIME OFFSETS / IT DOES NOT EXTEND TO THE OFFSETS WHICH
COMPLETE A MOVING LITERAL RECTANGLE / GAP-FIRST REINDEXING TURNS BOTH
SIDES OF THE RECTANGLE INTO FUNCTIONS OF THE SAME REPLICA, NOT TWO
CONDITIONALLY INDEPENDENT REPLICAS / FOR ONE FAIR SIGN READER THE
FIBREWISE TV DISTANCE TO THE DESIRED PRODUCT IS EXACTLY THE CONDITIONAL
INCREMENT VARIANCE DIVIDED BY TWO, SO ASKING THAT IT VANISH IS ALREADY
ASKING FOR THE R-915 COLLAPSE / FOR TWO DISTINCT FAIR SIGN READERS THE
RECTANGLE DEFECT IS REPLICA-MEASURABLE RATHER THAN ROOT-MEASURABLE / IN
THE OPPOSITE ORDER, TWO FROZEN PHYSICAL ROWS GIVE A FIXED RATIO READER,
AND ORDINARY MIXING MAKES ITS VALUES AT AN ESCAPING GAP INDEPENDENT,
WITH A STRICT POSITIVE DISAGREEMENT LIMIT / THE SHIFTED LATE ROW WHICH
COMPLETES THE CYCLE LITERALLY REUSES THE FROZEN ENDPOINTS, SO R-883'S
FULL-SEPARATION COMPILER CANNOT BE APPLIED / A STRICT HIDDEN-PHASE
CHANNEL SHOWS THAT EVEN ROOT-DETERMINISTIC INCREMENTS AT EVERY FIXED GAP
DO NOT REMOVE THE REPLICA NOISE IN THE ABSTRACT RELATIVE PRODUCT / NO
MOVING-CYCLE CLOSURE, `G_2`, TRIPLE-MIXING THEOREM, OR COUNTEREXAMPLE IS
CLAIMED.**

R-883 proves conditional-product convergence for any fixed finite family
of row readers.  R-915 proves that, if such a conditional product were
available on an exact literal rectangle in the original weakly mixing
system, its two-sign TV stability would collapse the conditional noise.
The present report checks the tempting idea of joining those results by
one of the two triangular orders

```text
fix a gap, then send the replicas late;
fix two replicas, then send the gap late.                 (0.1)
```

Both legal parts of (0.1) can be proved.  Neither produces the needed
moving-cycle product.  The first order gives a self-coupling on one
relative replica.  The second order gives decorrelation, not approximate
periodicity.  A simultaneous diagonal would require uniformity in exactly
the variable which each triangular order freezes, so it is not furnished
by either conclusion.

There is one modest positive result: the R-883 compiler automatically
handles any finite set of time offsets chosen before the rows.  This is
recorded as Lemma 2.1.  The report then gives exact algebraic and
quantitative obstructions to replacing "chosen before" by a row-dependent
cycle offset.

No use is made of an unproved mixing rate.  No graph counterexample is constructed.
No moving-cycle closure or `G_2` conclusion is proved.

---

## 1. Fair-sign exposure is legal, but same-reader exposure is not automatic

Let `(X,mu)` be atomless.  Denote by `S` the collection of fair signs

```text
f:X->{-1,1},                  int f dmu=0.                (1.1)
```

### Lemma 1.1 (fair signs span the centred space)

The linear span of `S` is dense in `L2_0(mu)`.

### Proof

Suppose `h in L2_0(mu)` is orthogonal to every fair sign.  For every set
`A` of measure `1/2`, orthogonality to `2 1_A-1` and `int h=0` give

```text
int_A h dmu=0.                                           (1.2)
```

If `B,C` are disjoint sets of the same sufficiently small positive
measure, atomlessness lets us choose `D` disjoint from both so that
`B union D` and `C union D` both have measure `1/2`.  Subtracting (1.2)
for those two half-sets gives `int_B h=int_C h`.  If `h` were not almost
surely constant, equal-measure subsets of two separated level sets of
`h` would violate this equality.  Thus `h` is constant, and centering
makes it zero.  The orthogonal complement of `span S` in `L2_0` is zero.
`square`

Consequently pure tensors `phi tensor psi` with `phi,psi in S` have dense
linear span in `L2_0(mu) tensor L2_0(mu)`.  If the top channel at the
least failed order is nonzero, it cannot vanish on every such pure
tensor.  Thus the strict `s=2` channel may legally be re-exposed on two
fixed fair signs.

This does **not** say that the two signs can be chosen equal.  A nonzero
operator on the nonsymmetric tensor square can vanish on every diagonal
`f tensor f` while remaining nonzero on `f tensor g`.  The distinction is
visible in the rectangle defect in Section 3.

From now on write

```text
phi_t=phi o T^t,             psi_t=psi o T^t,
h_j(t)=phi_(a_j+t) psi_(b_j+t),
d_j=b_j-a_j.                                            (1.3)
```

The selected fair-sign packet has norm one.  Its limiting channel response
`eta` has

```text
0<theta=||eta||_2^2<1.                                  (1.4)
```

The upper endpoint is excluded by the previously audited norm-one branch.

---

## 2. What R-883 really gives at process level

Let

```text
R_j(x)=(T^(a_j)x,T^(b_j)x),
(id,R_j)_*mu -> lambda(dx,dy)=mu(dx)P_x(dy).             (2.1)
```

The diagonal `T` action leaves every graph joining and its limit invariant.
For a finite set `E subset Z`, every finite-palette process cylinder

```text
F(y)=F_0((phi(T^t y_1),psi(T^t y_2))_(t in E))          (2.2)
```

is just one fixed bounded reader on the remote point `y`.

### Lemma 2.1 (fixed-window replica compiler)

Fix `m`, a finite set of offsets `E`, finitely many readers of the form
(2.2), and an error tolerance.  One may choose `m` increasingly late,
fully separated physical rows in the R-883 triangular order so that their
joint law is as close as desired to

```text
mu(dx) product_(ell=1)^m P_x(dy_ell)                    (2.3)
```

on all the chosen cylinders.  The same holds for every fixed integer gap
`d`: simply include `{0,d}` in `E` before choosing the rows.

### Proof

Feed the finitely many readers (2.2) into the determining catalogue in
R-883 Lemma 2.1.  With the earlier physical rows frozen, one-row weak
graph convergence may be tested against their product.  Iterating from
the last row backwards gives (2.3), and a finite diagonal realizes the
prescribed tolerance.  Nothing in the proof is uniform when `E` or `d`
changes after the rows have been selected.  `square`

The last sentence is the entire quantifier boundary.  A cycle offset such
as `d_j`, `a_i-a_j`, or `a_i-a_j+d_i` changes with a row which is still
being sent to infinity.  It is not a fixed member of the catalogue in
Lemma 2.1.

---

## 3. Exact rectangle algebra for two fair signs

For two row labels `i,j` and an anchor `u`, group the two opposite sides

```text
A_(i|j)(u)=h_i(u) h_i(u+d_j),                            (3.1)
C_(j|i)(u)=h_j(u+a_i-a_j)
             h_j(u+a_i-a_j+d_i).                        (3.2)
```

Put `q=phi psi`, also a sign.  Direct cancellation gives

```text
A_(i|j)(u) C_(j|i)(u)
 =q_(a_i+u+d_j) q_(b_i+u).                              (3.3)
```

When `phi=psi`, `q=1`, so `A_(i|j)=C_(j|i)` exactly.  For
distinct signs the right side of (3.3) need not be constant.

Now freeze `j` and use the remote point

```text
y=R_i(x)=(T^(a_i)x,T^(b_i)x).                           (3.4)
```

Equations (3.1)--(3.3) become the following three **fixed functions of the
same point `y`**:

```text
A_j(y)=phi(y_1)psi(y_2)
       phi(T^(d_j)y_1)psi(T^(d_j)y_2),

C_j(y)=phi(y_1)phi(y_2)
       psi(T^(d_j)y_1)psi(T^(d_j)y_2),

D_j(y)=q(T^(d_j)y_1)q(y_2),
A_j(y)C_j(y)=D_j(y).                                   (3.5)
```

This reindexing is the decisive point.  Sending `i` late does not turn
`A_(i|j)` and `C_(j|i)` into two row replicas.  It turns them into two
functions of one limiting replica `Y`.  Sending several labels `i_ell`
late by R-883 makes the triples

```text
(A_j(Y_ell),C_j(Y_ell),D_j(Y_ell))                      (3.6)
```

iid conditional on the root **across `ell`**.  It supplies no independence
between `A_j(Y_ell)` and `C_j(Y_ell)` within one triple.

There is a second loss for distinct readers.  In (3.5), `D_j(Y)` is
supplied as replica-measurable, not root-measurable by the standing
premises.  It could become root-measurable in a special channel, but no
accepted identity proves that.  Hence it does not yet have the type of the
root sign `D(S)` in the fibrewise R-915 TV lemma.  Fair-sign exposure alone
therefore does not recover the exact same-reader R-915 syntax.

---

## 4. Gap first: the TV request is the desired conclusion

Assume the maximally favourable special case `phi=psi`, so `D_j=1` and

```text
C_j(Y)=A_j(Y).                                          (4.1)
```

For a root fibre `x`, put

```text
p_j(x)=P_x[A_j(Y)=1],
m_j(x)=E[A_j(Y)|x]=2p_j(x)-1.                           (4.2)
```

Let `Q_x` be the actual diagonal law of `(A_j(Y),A_j(Y))`, and let
`Pi_x` be the product of its two marginals.  An exact binary calculation
gives

```text
TV(Q_x,Pi_x)
 =2p_j(x)(1-p_j(x))
 =(1-|m_j(x)|^2)/2.                                    (4.3)
```

Thus a fibrewise product approximation with error `delta_j(x)->0` is
equivalent to

```text
|E[A_j(Y)|x]| ->1.                                     (4.4)
```

But (4.4) is precisely the conditional-increment determinism which the
R-915 stability argument is meant to deduce.  Applying that stability
lemma after assuming (4.3) tends to zero is circular; R-883 does not bound
the right side of (4.3).

The strict one-site identity says only

```text
E Var(v(Y)|X)=1-theta>0.                                (4.5)
```

It gives no lower or upper bound for
`Var(v(Y)v(T^(d_j)Y)|X)`.  Section 6 gives an exact strict channel in
which (4.5) holds while every increment in (4.4) is already
root-deterministic.  Thus no missing estimate can be recovered from the
one-site Gram parameter alone.

This settles the first triangular order:

```text
fix d_j -> take relative replicas       LEGAL;
regard the completed sides as products  FALSE/CIRCULAR.  (4.6)
```

---

## 5. Replicas first: ordinary mixing gives the opposite limit

Freeze two actual late physical rows `i,r`.  Their ratio process

```text
Z_(i,r)(t)=h_i(t)h_r(t)=Z_(i,r)(0) o T^t                (5.1)
```

is now one fixed sign reader on the original system.  Since the row gaps
`|d_j|` escape and `T` is mixing,

```text
E[Z_(i,r)(0)Z_(i,r)(d_j)]
 ->(E Z_(i,r)(0))^2.                                   (5.2)
```

Consequently

```text
P[Z_(i,r)(0)!=Z_(i,r)(d_j)]
 ->(1-(E Z_(i,r)(0))^2)/2.                             (5.3)
```

The strict tail Gram lets `i,r` be frozen so late that
`E Z_(i,r)(0)` is arbitrarily close to `theta`.  Because
`0<theta<1`, the right side of (5.3) is bounded away from zero.  For
example, after requiring

```text
|E Z_(i,r)(0)| <=(1+theta)/2,
```

the eventual disagreement is at least

```text
c_theta=(1-((1+theta)/2)^2)/4>0                        (5.4)
```

(the extra factor `1/2` allows for convergence in (5.3)).  Thus two
frozen replicas do not become approximately periodic at later row gaps;
mixing makes their ratio at the two times asymptotically independent.

Why can R-883 not be applied to the late completing row?  The first
completion time is

```text
t_(i,j)=a_i-a_j,                                       (5.5)
```

which moves as `j` moves, and it creates the literal collision

```text
a_j+t_(i,j)=a_i.                                       (5.6)
```

The shifted `j`-row endpoint in (5.6) is exactly the frozen `i`-row
endpoint.  It is not remote from it.  The other three corners have the
same collision pattern.  A conditional-product target which treated the
two occurrences of a fair endpoint sign as fresh copies is at TV distance
at least `1/2`: the actual pair is `(U,U)`, whereas two independent fair
signs agree with probability only `1/2`.

At the grouped level, in the same-reader case the rectangle identity says

```text
Z_(i,r)(0)Z_(i,r)(d_j)
 =C_(j|i)(0)C_(j|r)(0).                                (5.7)
```

Estimating the right side as if its two moving windows of row `j` were
fresh conditional replicas would force the left side toward one, in direct
conflict with (5.3).  Controlling (5.7) is therefore not an application of
twofold mixing: it is the four-/higher-order moving correlation which the
`G_2` argument is trying to rule out.

This settles the opposite order:

```text
freeze i,r -> send d_j to infinity      gives decorrelation;
apply R-883 at shifts a_i-a_j           outside its hypotheses. (5.8)
```

---

## 6. Hidden-phase strict channel firewall

The following stationary finite-alphabet channel shows why even the best
possible fixed-gap conclusion would not finish the argument on the
abstract relative product.

Let the root `S=(S_t)_(t in Z)` be an iid fair-sign process.  Independently
choose one time-constant sign `C` with

```text
E C=rho,                       0<rho<1,                 (6.1)
```

and an iid fair pad process `A=(A_t)`.  Define the two remote processes

```text
Y_(1,t)=A_t,
Y_(2,t)=C S_t A_t.                                       (6.2)
```

The three proper faces are products:

```text
(S,Y_1), (S,Y_2), (Y_1,Y_2) are independent Bernoulli pairs. (6.3)
```

For the same fair coordinate reader on both remote roles, the packet is

```text
v_t=Y_(1,t)Y_(2,t)=C S_t,
E[v_t|S]=rho S_t,
theta=rho^2 in (0,1).                                   (6.4)
```

In the relative-iid power over `S`, replica `ell` has its own iid pair
`(C_ell,A_ell)`.  Every fixed-gap increment is already root-determined:

```text
v_(ell,t)v_(ell,t+d)=S_t S_(t+d).                       (6.5)
```

Nevertheless the ratio of two replicas is

```text
v_(ell,t)v_(k,t)=C_ell C_k,                             (6.6)
```

a nonconstant invariant sign.  The relative-product extension is not
ergodic, let alone weakly mixing.  This is exactly why the last step of
R-915 requires the replicas to be readers on the original weakly mixing
system.  R-883's abstract replica coordinates do not meet that hypothesis.

The model has positive entropy and is not claimed to be a graph-cluster
counterexample.  Its limited conclusion is exact: proper faces, strict
Gram, stationary conditional iid complete replicas, and root-deterministic
increments at every fixed gap are all compatible with nondegenerate
time-constant replica noise.

It also displays the noncommuting limits.  In the relative extension the
ratio in (6.6) agrees with every one of its shifts.  Any fixed nonconstant
sign approximation to that ratio on an original mixing system instead
satisfies (5.2)--(5.3) once the shift is sent to infinity after the
approximation is frozen.

---

## 7. The exact remaining sufficient lemma

The two failed triangular orders isolate a minimal graph-specific input.

### `G_R920-fixed-replica-moving-cycle-product`

> In the strict fair-sign packet tail, choose two physical rows `i,r`
> sufficiently late but then freeze them.  For a cofinal sequence of still
> later gap rows `j`, approximate the grouped cycle-completion law strongly
> enough, fibrewise over a fixed root factor, that the R-915 two-sign TV
> estimate gives
> >
> > ```text
> > P[Z_(i,r)(0)!=Z_(i,r)(d_j)] ->0.                    (7.1)
> > ```
> >
> The approximation must respect the literal endpoint identifications in
> (5.6); it may not replace colliding vertices by independent copies.  For
> distinct fair readers it must additionally make the defect in (3.3)
> root-measurable or control it by an equivalent signed identity.

If this lemma held, (5.3) and (7.1) would force
`|E Z_(i,r)|=1`.  Sending the frozen rows down the strict tail would give
`theta=1`, contradicting (1.4).  Thus the lemma is sufficient to close the
same-reader sign `G_2` gate.

It is deliberately phrased as a new theorem-strength statement.  The TV
conclusion is not obtained from R-883, because its compiler forbids the
collisions (5.6); it is not obtained from ordinary mixing, because ordinary
mixing gives (5.3), the opposite asymptotic behavior.  A simultaneous
diagonal with `i,r,j` all moving would also be insufficient unless it first
produced two fixed ratio readers or a uniform mixing theorem for the moving
ratio catalogue.

For the general exposed pair `phi!=psi`, an additional signed-defect step
is unavoidable.  Fair-sign density alone does not supply it.

---

## 8. Ledger

```text
fair signs span L2_0 on an atomless base                         PROVED
nonzero s=2 top channel can be exposed on two fair signs         PROVED
the two fair signs can be chosen equal                           NOT PROVED
R-883 conditional replicas on every fixed finite time window     PROVED
R-883 uniformity for a row-dependent moving window               NOT PROVED
gap-first completed rectangle is a one-replica self-coupling     PROVED
same-reader fibrewise diagonal/product TV formula                PROVED
distinct-reader defect is only known replica-measurable          PROVED
frozen-row ratio decorrelates at later escaping gaps              PROVED
cycle-completing shifted row has literal endpoint collisions      PROVED
strict hidden-phase conditional channel firewall                 CONSTRUCTED
fixed-replica moving-cycle product lemma                          OPEN
general G_2 / triple mixing                                      OPEN
all higher strict gates                                           OPEN
same-one-T graph counterexample                                  NONE.
```

The narrow conclusion is negative but useful: neither order of the known
limits can be rearranged to invoke R-915.  The missing statement is not
another fixed-window replica extraction.  It is a collision-respecting,
fixed-replica moving-cycle theorem, which would already contain the force
needed to close the strict gate.
