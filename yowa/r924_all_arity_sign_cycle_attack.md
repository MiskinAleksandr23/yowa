# R-924: fair-sign exposure and exact colored cycles at every finite arity

## 0. Verdict

**FOR EVERY FIXED `s>=2`, THE NONZERO FULL-TOP CHANNEL CAN BE LEGALLY
RE-EXPOSED, BEFORE ROW SELECTION, ON A PURE TENSOR OF `s` FAIR CENTERED
SIGNS / EVERY SUCH LITERAL SIGN-PACKET FAMILY HAS A COMPLETE LAURENT-
POLYNOMIAL CALCULUS OF FORMAL COLORED CYCLES / ANY `s+1` PACKET ROWS
HAVE A NONTRIVIAL EXACT ROOT-FREE CYCLE, WITH AT MOST `(s+1)s!` SHIFTED
PACKET FACTORS, AND IN GENERAL `s+1` ROWS ARE NECESSARY / A SHORTER
TWO-ROW FAN AND A FOUR-PACKET TWO-COLOR RECTANGLE WORK AT EVERY ARITY
BUT LEAVE EXPLICIT FIXED-READER DEFECTS / UNDER AN EXACT MOVING-DIAGRAM
CONDITIONAL-IID REALIZATION ON THE ORIGINAL WEAKLY MIXING SYSTEM, EITHER
THE DEFECT-MEASURABLE TWO-REPLICA FAN OR THE ROOT-FREE DETERMINANTAL CYCLE COLLAPSES
THE REPLICA NOISE AND FORCES `theta=1` / THE REQUIRED REALIZATION DOES
NOT FOLLOW FROM R-883: ALL CYCLE-COMPLETING SHIFTS MOVE WITH THE ROWS,
AND ABSTRACT RELATIVE REPLICAS ARE NOT READERS ON THE ORIGINAL SYSTEM /
NO STRICT GATE `G_s`, INDUCTION STEP, OR MULTIPLE-MIXING THEOREM IS
PROVED.**

R-919/R-922 showed that fair signs suffice at arity two and that the
two-reader rectangle has a fixed root defect.  This report extends the
exposure to every finite arity and replaces ad hoc rectangle searches by
an exact algebraic classification.

There are two useful answers to the question whether higher arity needs
new cubes.

1. If a replica limit retains the two-row fan with its explicit defect
   measurable in the root, the same **two-row fan closure schema** would
   finish every `s`; no `s`-dimensional cube is algebraically needed.
2. If one wants an identity with no reader defect in the root, generic
   arity `s` really needs an `s`-dependent diagram: at most `s+1`, and in
   general at least `s+1`, row labels.  One universal theorem quantified
   over all finite moving diagrams would cover these cycles, but its
   `s=2` instance alone does not cover higher arities.

Both proposed closure statements are theorem-strength and remain open.
The exact identities below sharpen their target; they do not supply the
missing interchange of limits.

---

## 1. Legal fair-sign re-exposure for every `s`

Fix a least failed order `r=s+1`, with `s>=2`, in the audited R-914/R-916
reduction.  Put

```text
H=L2_0(mu).
```

After Pinsker-first localization there is one nonzero bounded full-top
channel

```text
K_top:H^(tensor s) -> H.                                  (1.1)
```

The nontrivial weakly mixing base is nonatomic.  Indeed, an atom in an
ergodic probability system has a finite equal-mass orbit of full measure;
a nontrivial finite cyclic system is not weakly mixing, while the one-point
system has `H={0}` and cannot support (1.1).

Let

```text
F={2 1_A-1 : mu(A)=1/2}.                                  (1.2)
```

R-919/R-922 proved that the complex linear span of `F` is dense in `H`.
Consequently the algebraic span of

```text
F_1 tensor ... tensor F_s,        F_a in F,               (1.3)
```

is dense in the completed Hilbert tensor power `H^(tensor s)`.  If
`K_top` killed every pure tensor in (1.3), linearity would kill their
algebraic span and continuity would kill all of (1.1).  Therefore fixed
fair centered signs `F_1,...,F_s` exist with

```text
K_top(F_1 tensor ... tensor F_s) !=0.                     (1.4)
```

This choice is made after the top channel has been obtained but before any
graph row is selected.  It is therefore the same legal pre-row re-exposure
used for finite-valued tensors in R-914, not an approximation of an already
selected witness.

Run the audited graph-tail selector again for (1.4).  For signed integer
centres `n_(a,j)`, the normalized packet is now simply

```text
H_j(t)=product_(a=1)^s F_a(n_(a,j)+t),                    (1.5)
```

because every sign has norm one.  In fact `||H_j||_2=1` exactly for every
row.  Weak graph convergence gives a nonzero weak limit `eta`, and the
audited all-arity norm-one exclusion applies to this bounded centered pure
tensor.  Hence, after the usual Gram thinning,

```text
0<theta=||eta||_2^2<1,
<H_i,H_j> -> theta                                        (1.6)
```

uniformly on the late tail.  Mixing through order `s` gives `E H_j->0`.
No statement here is uniform as `s->infinity`; it holds separately for
each fixed finite `s`.

---

## 2. Complete Laurent-polynomial calculus of colored cycles

The next result is purely pointwise.  It uses neither mixing nor
separation, so all anchors and all shifts may be negative.

Let

```text
Lambda=F_2[z,z^(-1)]                                     (2.1)
```

be the Laurent-polynomial ring.  For a finite translation set recorded
modulo two as

```text
A_j(z)=sum_t a_(j,t) z^t,          a_(j,t) in F_2,       (2.2)
```

write

```text
[A_j]H_j(u)=product_(t:a_(j,t)=1) H_j(u+t).              (2.3)
```

Repeated factors have already cancelled because the packets are signs.
Form the `s x m` colored incidence matrix

```text
M_(a,j)(z)=z^(n_(a,j)).                                  (2.4)
```

### Theorem 2.1 (formal colored-cycle classification)

For `A=(A_1,...,A_m)^T in Lambda^m`,

```text
M A=0                                                    (2.5)
```

implies the exact identity, for every integer `u`,

```text
product_(j=1)^m [A_j]H_j(u)=1.                           (2.6)
```

Conversely, (2.5) is necessary if (2.6) is asserted as a formal identity
for arbitrary assignments of the colored signs at the finitely many sites.
Thus `ker_Lambda M` is exactly the module of universal finite root-free
colored cycles.  An actual process may of course have additional accidental
relations.

### Proof

Expanding the left side of (2.6), the parity with which the variable
`F_a(u+k)` occurs is

```text
[z^k] sum_j z^(n_(a,j)) A_j(z).                          (2.7)
```

If (2.5) holds, every parity is zero and all sign variables cancel.  For
the converse, if one coefficient in (2.7) were one, assigning `-1` only to
that formal colored site and `+1` to every other site would make (2.6)
equal `-1`.  This proves the classification.  `square`

The classification is useful because it distinguishes a genuine
root-free identity from the vacuous observation that all finite-stage
packets are functions of the same original point.

---

## 3. Every `s+1` rows have an exact determinantal cycle

### Theorem 3.1 (unconditional existence and size)

For arbitrary signed centres of any `s+1` packet rows, there is a nonzero
vector `A in Lambda^(s+1)` satisfying (2.5).  It can be chosen to use at
most `r+1<=s+1` row labels and at most

```text
(r+1) r! <=(s+1)s!                                      (3.1)
```

shifted packet factors, where `r` is the rank of `M` over the fraction
field `F_2(z)`.

If `r=s`, an explicit choice is the cofactor vector

```text
A_j(z)=det M_(delete column j),          1<=j<=s+1.      (3.2)
```

Signs of cofactors disappear in characteristic two.  Each determinant in
(3.2) has at most `s!` monomials before equal exponents cancel modulo two.

### Proof

Over `F_2(z)`, an `s x (s+1)` matrix has nonzero kernel.  Clearing a common
denominator gives a nonzero Laurent-polynomial kernel vector.  More
explicitly, choose an invertible `r x r` minor, add one further column,
and take the `r+1` maximal cofactors of that `r x (r+1)` submatrix.  The
cofactor relation vanishes on the chosen independent rows and hence on
the whole row space.  At least one cofactor is nonzero, and the expansion
of each uses at most `r!` monomials.  Theorem 2.1 converts the relation into
the exact cycle.  `square`

For `s=2`, three arbitrary edge rows give the familiar determinantal
hexagon.  If their endpoints are `(a_j,b_j)`, one component is

```text
A_1=z^(a_2+b_3)+z^(a_3+b_2),                             (3.3)
```

and cyclically for `A_2,A_3`; the resulting at-most-six packet factors
cancel without a `J=F_1F_2` defect.  Higher arity replaces the hexagon by
the cofactor cycle.

### Proposition 3.2 (the worst-case row count is sharp)

For every `m<=s` there are signed centre arrays for which the `s x m`
matrix (2.4) has column rank `m` over `F_2(z)`.  Such rows have no nonzero
formal root-free cycle.  Hence no fixed two-row, or other arity-independent
bounded-row, root-free diagram works for all generic arities.

For a graph-admissible finite example, choose any large `L` and put

```text
n_(a,j)=L 2^((a-1)m+(j-1))-C,   1<=a<=s, 1<=j<=m.       (3.4)
```

Here `C` is an arbitrary common signed translation.  In the leading
`m x m` determinant, different permutations select different subsets of
distinct powers of two.  Their exponent sums are therefore different, so
no determinant monomials cancel modulo two.  All physical centres are
distinct and their pairwise distances can be made arbitrarily large by
increasing `L`.  Thus the sharpness is not an artefact of coincident or
non-separated centres, and positivity of anchors is irrelevant.

This sharpness concerns root-free formal cycles.  The defect identities in
the next section need only two rows at every arity.

---

## 4. Short two-row defects and a genuine hybrid cube

Fix two rows `i,j` and a role `alpha`.  Put

```text
d_(a,l)^alpha=n_(a,l)-n_(alpha,l),
x=n_(alpha,i)+u,
v=u+n_(alpha,i)-n_(alpha,j).                             (4.1)
```

Aligning the `alpha` vertices gives the exact two-packet fan identity

```text
H_i(u) H_j(v)
 =product_(a!=alpha)
   F_a(x+d_(a,i)^alpha) F_a(x+d_(a,j)^alpha).           (4.2)
```

The chosen `F_alpha(x)` occurs twice and cancels.  The right side involves
only the complete fixed reader processes; its sites move with `i,j`.

Choose a second role `beta!=alpha` and abbreviate

```text
p=d_(beta,i)^alpha,             q=d_(beta,j)^alpha,
J_(alpha,beta)(t)=F_alpha(t)F_beta(t).                   (4.3)
```

Then the all-arity four-packet rectangle is

```text
H_i(u) H_i(u+q) H_j(v) H_j(v+p)
 =J_(alpha,beta)(x+p) J_(alpha,beta)(x+q)
  * product_(a notin {alpha,beta}) C_a(x;i,j),           (4.4)

C_a(x;i,j)
 =F_a(x+d_(a,i)^alpha)
  F_a(x+q+d_(a,i)^alpha)
  F_a(x+d_(a,j)^alpha)
  F_a(x+p+d_(a,j)^alpha).                               (4.5)
```

For `s=2`, the product in (4.4) is empty and this is exactly the audited
R-919 rectangle.  For `s>2`, every extra color leaves an explicit
parallelogram defect.  At the finite literal stage every defect in (4.2)
or (4.4) is a function of the original fixed-reader processes.  In a
replica limit it is a root variable only if the moving identity is
explicitly retained; adjoining fixed reader cylinders does not by itself
retain values at row-dependent moving sites.

There is also a literal Boolean cube identity, but it requires a cube of
row shapes rather than following from arbitrary rows.  Suppose rows are
indexed by `epsilon in {0,1}^s` and there are integers `r_epsilon` and
`c_a^0,c_a^1` such that

```text
n_(a,epsilon)+r_epsilon=c_a^(epsilon_a).                 (4.6)
```

Then, for every `u`,

```text
product_(epsilon in {0,1}^s) H_epsilon(u+r_epsilon)=1.   (4.7)
```

Indeed, for fixed `a` and bit `b`, the variable `F_a(u+c_a^b)` occurs
`2^(s-1)` times, which is even because `s>=2`.  Arbitrary graph rows need
not contain the `2^s` hybrid shapes (4.6).  Thus (4.7) is exact when its
combinatorial premise holds, but that premise cannot be silently added to
the graph tail.  The determinantal cycle of Section 3 needs no such premise.

Already for `s=2`, the assertion that every tail contains four distinct
hybrid rows is false.  Such a square would force its four normalized gaps
to obey

```text
d_00+d_11=d_01+d_10.                                    (4.8)
```

A tail with gaps `d_j=2^(2^j)` has unique sums of two distinct gaps, so it
has no such quartet.  Choosing its first anchors on a still faster
superlacunary scale makes all endpoints tail-fully-separated.  Thus the
failure of the hybrid premise is compatible with the signed separation
quantifiers.

---

## 5. What exact moving-cycle compatibility would force

The following two conditional theorems explain why the identities matter.
They are **not** assertions that the hypotheses can be obtained from the
known graph compactness.

### Theorem 5.1 (defect-measurable two-replica fan collapse)

Let `S` be a root sign process, and let

```text
Btilde_j=(Btilde_j(t))_(t in Z),
Htilde_j(t)=S_t Btilde_j(t)                              (5.1)
```

be new complete replica-row processes.  Suppose the `Btilde_j` are
conditionally iid over a sigma-field `R` containing `S`.  Suppose,
crucially, that the moving fan is retained on two distinct replica rows in
the typed form

```text
Btilde_i(u) Btilde_j(v)=D_(i,j,u),
D_(i,j,u) in {+1,-1} is R-measurable.                    (5.2)
```

At the finite literal stage, `D` is `S_uS_v` times the right side of
(4.2).  Under (5.1)--(5.2), every one-site conditional replica law is a
point mass and, for `i!=j`,

```text
E[Htilde_i(0)Htilde_j(0) | R]=1.                        (5.3)
```

Thus a strict normalized replica Gram parameter is impossible.  No mixing
is needed after these exact hypotheses are granted.

### Proof

The two factors in (5.2) belong to distinct complete rows and are
conditionally independent.  Hence

```text
1=|E[D Btilde_i(u)Btilde_j(v)|R]|
 =|E[Btilde_i(u)|R]| |E[Btilde_j(v)|R]|.                (5.4)
```

Each modulus equals one.  Equality of the complete-process conditional
kernels transfers the conclusion at coordinate `u` to every row.  Taking
all integer `u` on one countable full-measure set makes the kernel a Dirac
process, and iid copies agree.  Multiplication by the common `S` gives
(5.3).  `square`

The tildes are essential.  If the rows were simultaneously defined on the
original point by `H_j(t)=product_a F_a(n_(a,j)+t)` and `R` contained all
complete `F_a` processes, every row would already be `R`-measurable and
the theorem would be tautological.  The meaningful missing assertion is
that *new conditional replica coordinates* retain the moving identity with
a root-measurable defect.  R-883 supplies replicas and the finite literal
stage supplies the identity, but not both on one moving diagram.

### Theorem 5.2 (root-free determinantal-cycle collapse)

On one original weakly mixing system, let `S,B_1,B_2,...` be sign readers,
with `B_j(t)=B_j o T^t`, and suppose the complete `B_j` processes are
conditionally iid over a root `R` containing the complete `S` process.
Put

```text
Htilde_j(t)=S_t B_j(t).                                  (5.5)
```

Take a nonzero cycle vector `A` from Theorem 3.1 and assume that these same
rows retain, for every common translate `u`, its exact identity

```text
product_j [A_j]Htilde_j(u)=1.                            (5.6)
```

When the `Htilde_j` are the corresponding literal packet rows, they
automatically obey (5.6); the extra hypothesis is their coexistence with
conditional iid on this one original system.  Then the conditional row
kernel is a point mass.

### Proof

For every nonzero component `A_j`, put

```text
Q_(A_j)(B_j;u)=product_(t in supp A_j) B_j(u+t).         (5.7)
```

The root-free identity (2.6), after `H_j=S B_j`, has the form

```text
product_(j:A_j!=0) Q_(A_j)(B_j;u)=D_u(S).               (5.8)
```

Conditional independence across the nonzero row labels gives

```text
1=product_j |E[Q_(A_j)(B_j;u)|R]|.                      (5.9)
```

Every factor is therefore one.  Equality of the complete-process kernels
transfers any fixed nonzero pattern `A_j` to two replicas `q,r`.  Their
ratio reader

```text
R_t=B_q(t)B_r(t)                                        (5.10)
```

satisfies, for every integer `u`,

```text
product_(t in supp A_j) R_(u+t)=1.                      (5.11)
```

Write `R_t=(-1)^(x_t)` and shift the nonzero Laurent polynomial `A_j` so
its first and last coefficients are one at degrees `0` and `L`.  Equation
(5.11) is a two-sided linear recurrence over `F_2`.  A state of `L`
consecutive bits determines the next bit, and the nonzero constant term
determines the previous bit.  The shift is therefore a permutation of a
finite set of at most `2^L` states.  There is a common `P>=1` such that

```text
R_(t+P)=R_t                 for all t.                   (5.12)
```

For `L=0`, (5.11) already says `R_t=1`.  Otherwise (5.12) makes `R_0`
invariant under `T^P`.  Weak mixing makes every nonzero power ergodic, so
`R_0=c` is a deterministic sign.  Conditional iid excludes `c=-1` and,
for `c=1`, forces the one-site conditional law to be a point mass exactly
as in R-915/R-919.  Repeating at all coordinates gives the Dirac complete
kernel.  In particular, for distinct rows `i,j`,

```text
B_i(0)=B_j(0) a.s.,
E[Htilde_i(0)Htilde_j(0)|R]=1.                           (5.13)
```

Thus any strict Gram parameter imported from (1.6) would equal one, a
contradiction.  `square`

Equivalently, the recurrence step says that every Laurent polynomial with
nonzero endpoint coefficients divides `1+z^P` for some `P`: multiplication
by `z` is a permutation of the finite quotient `F_2[z]/(A_j)`.

The exact conditional-product step has the same quantitative shadow for
any number of row blocks.  On one root fibre, if the actual joint law of
signs `Q_1,...,Q_m`, supported on `product Q_j=D`, is within TV distance
`delta<=1/2` of the product of its marginals, then

```text
D product_j E[Q_j] >=1-2delta,
|E[Q_j]|>=1-2delta             for every j.             (5.14)
```

This gives approximate recurrences, but no usable uniform period or fixed
ratio reader when the cycle polynomial itself moves with the graph rows.

---

## 6. One common closure statement versus `s`-dependent cubes

The algebra gives a precise answer.

### Sufficient common schema with reader defects

The following single schema, quantified over every finite `s`, would close
all strict sign gates:

> **`G_all-fan-moving-replica-closure`.**  For every fixed finite family of
> fair sign readers and every strict fully separated literal packet tail,
> realize two new complete conditional replicas and retain the row-dependent
> aligned fan as an identity whose finite-stage reader defect is measurable
> in their common root.

Theorem 5.1 would then force `theta=1`, contradicting (1.6).  The diagram
always has two rows and two packet factors.  Its difficulty is not arity;
it is the moving alignment and the demand that conditional replicas and the
literal identity coexist.

### Defect-free schema

If the closure is required not to adjoin the individual reader processes,
the natural target is:

> **`G_all-determinantal-moving-cycle-closure`.**  For every fixed `s`,
> retain one nonzero Laurent-kernel cycle of `s+1` late rows under a
> conditional-product extraction, with two resulting ratio replicas
> realized in the original totally ergodic system.

Theorem 5.2 would finish the gate.  This is one universally quantified
statement, but its finite diagrams are genuinely `s`-dependent.  By
Proposition 3.2, no fixed number of root-free row labels suffices for every
generic `s`.  A proof only for the `s=2` hexagon would prove at most the
triple-mixing gate.

The root-free route is the main non-tautological all-arity target because
it avoids asking that the individual colored-reader defects survive in a
new replica root.

The hybrid Boolean cube (4.7) is optional syntax, not a necessary target.
The always-available determinantal cycles are smaller in row count and do
not require a hybrid row catalogue.

---

## 7. Why the new exact cycles do not yet prove a contradiction

At a finite graph stage, (2.6), (4.2), and (4.4) hold pointwise on the
original system.  The rows there are deterministic functions of one point,
not conditional replicas.  R-883 produces conditional iid only after a
graph-joining limit, and only on a finite cylinder catalogue fixed before
the rows are sent late.

Every useful identity above deliberately aligns physical colored vertices.
Its offsets include quantities such as

```text
n_(alpha,i)-n_(alpha,j),
n_(beta,i)-n_(alpha,i),
and sums of centres appearing in determinant monomials.   (7.1)
```

They move with the very rows whose conditional-product limit is being
taken.  They also create exact endpoint collisions, so they are outside the
fully separated fixed-window compiler.  Passing first to abstract relative
replicas loses the literal moving identities; fixing literal rows first
loses conditional independence.

The root-free cycle removes the R-919 collider/root-enlargement issue but
does not remove this quantifier mismatch.  Its periodic-ratio conclusion
also needs the ratio to be a reader on the original weakly mixing system.
An abstract relative-product extension can carry a random finite-period
phase and need not be weakly mixing.  Thus exact recurrence inside that
extension alone does not force a point mass.

The known strict Gram tail, finite-palette entropy bound, and qualitative
mixing supply no uniform approximation on (7.1).  In particular, the
Laurent cycle cannot be inserted into a fixed R-883 catalogue after its
coefficients have been chosen from later rows.

Accordingly the attempted contradiction stops at exactly the same
moving-coordinate/original-realization gate as R-919/R-920.  The new result
shows that no further all-arity sign algebra is missing.

---

## 8. Ledger

```text
fair centered signs densely span L2_0                            PROVED
all-s pure fair-sign tensors densely span H^(tensor s)           PROVED
legal pre-row strict fair-sign re-exposure for every fixed s     PROVED
Laurent-kernel classification of formal colored cycles           PROVED
nonzero root-free cycle from arbitrary s+1 rows                  PROVED
at-most (s+1)s! shifted factors                                  PROVED
generic necessity of s+1 rows for root-free cycles               PROVED
signed all-arity two-row fan identity                            PROVED
signed all-arity two-color rectangle with explicit defects       PROVED
hybrid 2^s cube under the hybrid-row premise                     PROVED
defect-measurable exact moving fan replicas -> theta=1           PROVED
root-free exact moving determinant replicas on original T
  -> finite recurrence -> theta=1                               PROVED

arbitrary graph tails contain a hybrid Boolean cube              FALSE
two generic rows have a root-free all-color cycle                FALSE
conditional iid survives arbitrary root enlargement              FALSE
an abstract replica recurrence is automatically weakly mixing    FALSE

R-883 controls row-dependent cycle coordinates                   OPEN
fan moving-replica closure for the strict graph tail             OPEN
determinantal moving-cycle/original-ratio closure                 OPEN
every strict gate G_s                                            OPEN
universal multiple mixing                                        OPEN
same-one-T mixing graph counterexample                           NONE.
```

The strongest current reduction is therefore not “find a higher cube
identity.”  Those identities now exist exactly at every arity.  What
remains is to make conditional independence survive on one of their moving,
collision-containing diagrams while retaining an original-system ratio.
