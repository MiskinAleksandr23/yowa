# R-269 — The adaptive selector, conjugation averages, and fixed powers

## 0. Scope and outcome

R-267 realizes the reverse conditional square of an off-diagonal cluster
as a limit of laws

```text
(id,S_l)_*mu,       S_l x=T^(a_(l,J_l(x)))x,          (0.1)
```

where all candidate displacements are far but the index `J_l(x)` is
chosen from the observed remote coalitions.  This note audits whether the
adaptive index can be removed by diagonal invariance, conjugation/Folner
averaging, exact or approximate bistochastic correction, symmetric
matching, or the positivity of the limiting reverse square `Q=CC*`.

The exact conclusions are as follows.

1.  If `U f=f o T` and `h_(l,j)=1_{J_l=j}`, then

    ```text
    Q_l=sum_j M_(h_(l,j)) U^(a_(l,j)),                (0.2)

    A_K(Ad U)Q_l
      =sum_j M_(K^(-1)sum_(0<=k<K)U^k h_(l,j))
                    U^(a_(l,j)).                     (0.3)
    ```

    For each fixed `l`, the inner averages converge to the constants
    `mu(h_(l,j))`.  The resulting data-independent Laurent mixture tends
    to the product operator when the candidate powers escape.  In the
    opposite order, if `(id,S_l)_*mu` tends to an invariant joining with
    operator `Q`, every fixed conjugation average still tends to `Q`.
    Thus the two iterated limits are `Pi` and `Q`; no compactness argument
    interchanges them.
2.  This is not merely a formal missing uniformity.  For every aperiodic
    ergodic `T`, every finite partition `P`, and every `L`, there is an
    exact measure-preserving full-group involution `S` which preserves
    every atom of `P` and whose orbit cocycle has absolute value at least
    `L` almost everywhere.  Along increasing generating partitions these
    involutions converge strongly to the identity.  Consequently their
    symmetric bistochastic graph joinings, supported on arbitrarily far
    orbit edges, converge to the invariant nonproduct diagonal joining.
3.  Positivity does not repair the argument.  One can partition each atom
    of a finite partition into `N`-point orbit classes and average inside
    each class.  The resulting operator is an orthogonal Markov
    projection, hence is exactly positive, self-adjoint, bistochastic, and
    of the form `C_N C_N^*`.  Its transition mass on cocycles of size less
    than `L` is at most `(2L-1)/N`.  With generating partitions and
    `N/L -> infinity`, these positive far-orbit kernels converge strongly
    to the identity, while their fixed-stage conjugation averages converge
    to Laurent mixtures and then to the product operator.
4.  There is a one-fixed-Bernoulli stress which is much closer to R-267.
    A moving secret-sharing code hides an anchor word across `r-1` remote
    roles: every proper family of the designated share variables is
    independent of the anchor word, while the complete share coalition
    recovers it; all fixed full-point proper marginals are asymptotically
    product.  A coalition-only far selector can
    be made an exact full-group involution and its graph laws converge to
    the diagonal.  All physical graph times are pairwise separated.
5.  The last stress is not a counterexample to R-267.  Its role functions
    move with the internal graph times and look back across the expanding
    gaps.  It therefore fails the decisive **frozen-test approximation**
    in R-267: a coalition partition is first fixed on the limiting joining,
    and only afterwards is a sufficiently late graph row chosen so that
    the whole finite selector algebra is close to the corresponding iid
    cloud law.  On a Bernoulli system every fixed coalition test loses the
    secret once the row is sufficiently separated.

Hence invariance, full-group spatiality, exact bistochasticity, symmetry,
positivity, proper-role independence, and large cocycles do not by
themselves convert an adaptive selector to one fixed power.  The only
unrefuted input is the frozen-test off-diagonal origin of the R-267 cloud.
A uniform theorem for precisely that moving family would be a new
multiple-mixing-strength assertion, not a consequence of the ordinary
mean ergodic theorem.

Throughout, `Pi f=mu(f)1`.  Equalities of maps and cocycles are modulo null
sets.

## 1. The operator and joining ledger

Let a finite selector be written

```text
S_l x=T^(a_(l,j))x     on H_(l,j),
h_(l,j)=1_(H_(l,j)),   sum_j h_(l,j)=1.              (1.1)
```

For bounded `g`, its composition operator is

```text
Q_l g=g o S_l=sum_j M_(h_(l,j))U^(a_(l,j))g.         (1.2)
```

If `gamma_l=(id,S_l)_*mu`, then

```text
gamma_l(f tensor g)=<f,Q_l g>.                       (1.3)
```

The first marginal is always `mu`.  The exact second-marginal density,
when written in operator form, is

```text
Q_l^*1=sum_j U^(-a_(l,j))h_(l,j).                    (1.4)
```

Thus `Q_l1=1` is automatic, whereas exact bistochasticity is the genuinely
additional identity `Q_l^*1=1`.  If `S_l` is an invertible
measure-preserving map, `Q_l` is unitary; if it is also an involution,
`Q_l=Q_l^*`.

For the R-267 cluster write

```text
lambda(dx,dy)=mu(dx)kappa_x(dy)=nu(dy)K_y(dx),       (1.5)
```

and let `C:L^2(nu)->L^2(mu)` be its Markov channel.  The reverse square
has operator

```text
Q=CC^*,
theta(f tensor g)=<f,Qg>=<C^*f,C^*g>.                (1.6)
```

It is a positive self-adjoint Markov contraction.  Diagonal invariance of
`lambda` gives the intertwining relation for the two Koopman operators and
hence

```text
UQ=QU.                                               (1.7)
```

Equivalently, `theta` is `T times T` invariant.  This positivity and
commutation concern the **limit**.  Neither property is inherited by the
deterministic finite selector operators (1.2).

## 2. Conjugation averages and the two orders of limits

For `K>=1` put

```text
A_K(Ad U)R=K^(-1)sum_(0<=k<K) U^k R U^(-k).          (2.1)
```

Since powers of `U` commute and
`U^k M_h U^(-k)=M_(U^k h)`, (0.3) follows exactly:

```text
A_K(Ad U)Q_l
 =sum_j M_(bar h_(l,j,K))U^(a_(l,j)),
bar h_(l,j,K)=K^(-1)sum_(0<=k<K)U^k h_(l,j).         (2.2)
```

Mixing implies ergodicity.  Therefore, for every fixed `l,j`,

```text
bar h_(l,j,K) -> p_(l,j):=mu(H_(l,j)) in L^2(mu).   (2.3)
```

There are finitely many terms at a fixed selector stage, so (2.2)
converges on bounded vectors, and hence in all relevant matrix
coefficients, to

```text
R_l=sum_j p_(l,j)U^(a_(l,j)).                        (2.4)
```

If

```text
D_l=min_j |a_(l,j)| -> infinity,                     (2.5)
```

then twofold mixing gives, for centered bounded `f,g`,

```text
|<f,R_l g>|
 <=sup_(|n|>=D_l)|<f,U^n g>| ->0.                   (2.6)
```

Thus `R_l -> Pi` weakly.  This remains true with a growing number of
terms because the coefficients in (2.4) are nonnegative and sum to one.

Now suppose `gamma_l->theta` and `theta` is invariant.  For every **fixed**
`K`, translating (1.3) finitely many times and using invariance gives

```text
A_K(Ad U)Q_l -> Q                                    (2.7)
```

in bounded matrix coefficients.  Consequently

```text
lim_(l->infinity) lim_(K->infinity) A_K(Ad U)Q_l=Pi,

lim_(K->infinity) lim_(l->infinity) A_K(Ad U)Q_l=Q.  (2.8)
```

When `Q!=Pi`, (2.8) is an actual disagreement.  The first order averages
each fixed selector until its coefficient functions have forgotten the
data.  The second order first takes the invariant joining limit, where
conjugation has nothing left to change.

There is no diagonal compactness repair.  On any countable list of matrix
coefficients, one can first choose `K_l` after `l` so that (2.3) is as
accurate as desired and obtain a diagonal tending to `Pi`.  Conversely,
one can first choose `l_K` after a fixed `K` so that (2.7) is as accurate
as desired and obtain a diagonal tending to `Q`.  The examples below
realize this disagreement with contractions, exact bistochastic maps, and
positive Markov projections; it is not caused by unbounded selector
operators.

## 3. Exact far full-group involutions

The following lemma is the basic obstruction to every symmetry or
bistochasticity argument.

### Lemma 3.1 (far involution preserving a finite partition)

Let `T` be an aperiodic ergodic automorphism, let
`P={A_1,...,A_M}` be a finite measurable partition, and let `L>=1`.
There is a measure-preserving involution `S` in the full group of `T` such
that

```text
Sx and x belong to the same atom of P,
Sx=T^(c(x))x,             |c(x)|>=L                 (3.1)
```

almost everywhere.

#### Proof

Fix a positive atom `A`.  The first-return transformation of `T` on `A`
is aperiodic.  On a positive residual subset `R subset A`, its induced
first-return map is again aperiodic.  Apply the Rokhlin lemma on `R` with
height `2L`, choosing a tower whose union has at least half the measure of
`R`.  In every tower column pair level `i` with level `i+L`,
`0<=i<L`, and swap the two levels.

Both levels lie in `A`.  Moving from the lower to the upper level takes
`L` positive induced-return steps, each of which is a positive power of
`T`; hence the resulting `T`-cocycle is at least `L`, and the inverse
cocycle is at most `-L`.  The swap is a measure-preserving full-group
involution on the tower union.  Remove that union and repeat on the
residual subset.  Its measure decreases by at least a factor `1/2` at
every step, so the countably many disjoint towers cover `A` modulo zero.
Perform the construction independently on every positive atom.  The
union of all swaps is the required measurable measure-preserving
involution.  QED.

Let `(P_l)` be increasing and generate the completed sigma-field, and
apply the lemma with `L=l`.  Denote the resulting involution by `S_l` and
its Koopman operator by `V_l`.  Every `P_l`-measurable function is fixed by
`V_l`.  If `g_l` is `P_l`-measurable and `g_l->f` in `L^2`, then

```text
||V_l f-f||_2
 <=||V_l(f-g_l)||_2+||f-g_l||_2
 =2||f-g_l||_2 ->0.                                  (3.2)
```

Thus

```text
V_l -> I strongly,
(id,S_l)_*mu -> Delta_mu.                             (3.3)
```

Every finite-stage graph is symmetric and has both marginals exactly
`mu`; every nonzero cocycle is already outside `[-l,l]`; and the limit is
the invariant positive nonproduct diagonal joining.  A nontrivial mixing
automorphism is aperiodic, so this applies to one fixed mixing `T`.

The maps in Lemma 3.1 may use countably many cocycle values.  This does
not hide a finite-selector issue.  Write `c_l` for the cocycle and choose
a finite symmetric set

```text
F_l subset Z \ [-l+1,l-1],
mu(c_l notin F_l)<epsilon_l.                          (3.4)
```

Because `S_l` is an involution,
`c_l(S_lx)=-c_l(x)`, so `{c_l in F_l}` is `S_l`-invariant.  Keeping `S_l`
on this set and using the identity on its complement gives an exact
finite-valued measure-preserving involution with zero cocycle mass at most
`epsilon_l`.  Alternatively, use any fixed power `T^(N_l)`, `|N_l|>=l`,
on the exceptional set.  The resulting finite selector has every
displacement far and its graph measure differs in total variation by at
most `epsilon_l` from the exact bistochastic symmetric graph.  Taking
`epsilon_l->0` retains (3.3).

This already disproves any proposed principle of the form

```text
far full-group graphs + asymptotic invariance
  + (approximate or exact) bistochasticity + symmetry
  => product.                                         (3.5)
```

## 4. A positive `CC*` stress

One might hope that Lemma 3.1 is irrelevant because its finite operators
are self-adjoint unitaries, not positive semidefinite operators.  The next
construction removes that distinction.

### Lemma 4.1 (far orbit-class Markov projections)

Let `T,P,L` be as in Lemma 3.1 and let `N>=2`.  There is a measurable
finite equivalence relation `E` subordinate to the `T`-orbit relation
such that

* every `E`-class has exactly `N` points;
* every class is contained in one atom of `P`.

The class-average operator

```text
P_(P,N)f(x)=N^(-1)sum_(y in [x]_E) f(y)              (4.1)
```

is an orthogonal Markov projection.  It has an orbit-kernel expansion

```text
P_(P,N)=sum_(n in Z) M_(w_n)U^n,
w_n(x)=N^(-1)1_{T^n x in [x]_E},                     (4.2)
```

and its near-cocycle mass satisfies pointwise

```text
sum_(|n|<L) w_n(x) <=(2L-1)/N.                       (4.3)
```

#### Proof

Inside a positive atom `A`, repeatedly apply the Rokhlin lemma to the
induced transformation on the current residual set, now with tower height
`N` and tower union covering at least half the residual measure.  Declare
the `N` levels of every tower column to be one equivalence class, remove
the tower union, and repeat.  This covers `A` modulo zero and gives the
claimed `N`-point classes.  Do this in every atom.

Conditional averaging over a finite measure-preserving equivalence
relation is the conditional expectation onto the class-constant
sigma-field.  Hence (4.1) is positive, self-adjoint, unital,
measure-preserving, and idempotent.  Formula (4.2) just records the unique
signed `T`-displacement between two points of an aperiodic orbit.

Order a tower class by its induced-return levels `0,...,N-1`.  If `x` is
at level `i` and `y` at level `j`, their absolute `T`-displacement is at
least `|i-j|`.  For fixed `i` there are at most `2L-1` indices `j` with
`|i-j|<L`.  Uniform class averaging proves (4.3).  QED.

In particular

```text
P_(P,N)=P_(P,N)P_(P,N)^*,                            (4.4)
```

so this is literally a `CC*` operator, with `C=P_(P,N)`.

Take increasing generating partitions `P_l`, integers `L_l->infinity`,
and `N_l` with `L_l/N_l->0`.  Since `P_(P_l,N_l)` fixes every
`P_l`-measurable function, the same approximation as (3.2) gives

```text
P_(P_l,N_l) -> I strongly.                           (4.5)
```

At the same time (4.3) says that its transition law is asymptotically
supported on cocycles whose absolute values tend to infinity.

For completeness, conjugation averaging of (4.2) has exactly the same
opposite limit as Section 2.  Put `p_(l,n)=int w_(l,n)dmu`.  For fixed
`l`, the mean ergodic theorem, first on finitely many `n` and then by
truncating the probability tail, gives in bounded matrix coefficients

```text
lim_(K->infinity) A_K(Ad U)P_(P_l,N_l)
   =R_l:=sum_n p_(l,n)U^n.                            (4.6)
```

By (4.3),

```text
sum_(|n|<L_l)p_(l,n)<=(2L_l-1)/N_l=:alpha_l.         (4.7)
```

For centered `f,g`,

```text
|<f,R_lg>|
 <=alpha_l||f||_2||g||_2
   +sup_(|n|>=L_l)|<f,U^n g>| ->0.                  (4.8)
```

Thus the fixed-stage invariantization tends to `Pi`, whereas (4.5) tends
to `I`.  Both operators are contractions and every finite-stage operator
is already positive, self-adjoint, bistochastic, and idempotent.  This is
the promised exact model of the two limits in (2.8).

It also shows why taking a positive square does not help.  Weak operator
convergence does not commute with multiplication.  For a deterministic
selector (1.2), one has the exact identity

```text
Q_l^*Q_l=M_(sum_j U^(-a_(l,j))h_(l,j)),              (4.9)
```

which is just its second-marginal density.  If the selector is
measure-preserving this square is `I`; it does not recover the reverse
square `CC*`.  The opposite square contains adaptive difference powers
and likewise supplies no fixed-power graph.

## 5. A finite Bernoulli first-hit stress

Here is an elementary finite-selector version of the same obstruction.
Let `T` be the two-sided fair Bernoulli shift on `{0,1}^Z`, with

```text
(T^a x)_t=x_(a+t).                                   (5.1)
```

Let `I_l=[-l,l]`, `d_l=|I_l|`, and let
`W_l(x)=x|_(I_l)`.  Choose candidate shifts

```text
a_(l,2),...,a_(l,q_l)
```

so that the windows `a_(l,j)+I_l` and `I_l` are disjoint and their mutual
distances tend to infinity.  Take, for example, an arithmetic list with
step much larger than `l`.  Let `J_l` be the first `j>=2` satisfying

```text
W_l(T^(a_(l,j))x)=W_l(x),                             (5.2)
```

with fallback `J_l=2`, and set `S_lx=T^(a_(l,J_l))x`.
The words in (5.2) are iid uniform on `2^(d_l)` labels.  Hence

```text
P(no match)=(1-2^(-d_l))^(q_l-1).                    (5.3)
```

Choose `q_l/2^(d_l)->infinity`.  On success `x` and `S_lx` agree on
`I_l`; therefore

```text
(id,S_l)_*mu -> Delta_mu.                             (5.4)
```

Every selected displacement tends to infinity, and for every deterministic
candidate `j` the pair `(x,T^(a_(l,j))x)` tends to `mu^2` (for the finite
windows here it is already independent).  The entire diagonal signal is
carried by the value-dependent first-hit event.

This example uses one fixed mixing-of-all-orders transformation.  Its
second marginals converge to `mu`, and Lemma 3.1 supplies an exactly
bistochastic involutive version.  It proves that neither asymptotic
bistochastic correction nor a pigeonhole choice among finitely many
candidate powers can delete the weights `h_(l,j)`.  A weighted term

```text
int h_(l,j) f U^(a_(l,j))f dmu                        (5.5)
```

may be large even though the unweighted fixed-power correlation is zero.

## 6. Coalition-only secret sharing on one fixed Bernoulli system

Before spatializing the stress, there is a canonical invariant abstract
model.  Let `Y_1,Y_2` be independent fair Bernoulli sign processes and put

```text
X_t=(Y_1)_t(Y_2)_t,        t in Z.                    (6.0)
```

The law of `(X,Y_1,Y_2)` is a diagonally shift-invariant threefold
self-joining of the mixing Bernoulli shift.  Every two coordinates have
product law, but the remote coalition determines `X`.  Its reverse anchor
square is exactly `Delta_mu`, so its operator is `I=CC^*`.  Matching longer
and longer finite coalition words in iid copies gives precisely the
R-267 rooted-selector picture and tends to the diagonal.  This joining is
not an off-diagonal limit of the Bernoulli shift, since that shift is
mixing of all orders.  It proves sharply that invariant pairwise-product
joining identities, even with a hard coalition secret and positive target,
do not replace the missing off-diagonal-origin condition.

The preceding finite physical example lets the matching label be read
directly from the anchor.  We now hide it across the remote coalition in
the strongest finite secret-sharing sense while keeping all graph times
separated on one fixed Bernoulli system.

Fix `s>=2` remote roles.  At stage `l`, retain the anchor word

```text
A_l(x)=x|_(I_l) in (F_2)^(d_l).                      (6.1)
```

Choose offsets `p_(l,1),...,p_(l,s-1)` so that the word blocks
`I_l` and `p_(l,i)+I_l` are disjoint, and set

```text
R_(l,i)(x)=x|_(p_(l,i)+I_l).                         (6.2)
```

These are independent fair pad words.  Choose pairwise-separated remote
times `n_(l,1),...,n_(l,s)`, all escaping to infinity, and define fixed
role functions for this stage by

```text
phi_(l,i)(z)
  =(z_(p_(l,i)-n_(l,i)+t))_(t in I_l),       i<s,

phi_(l,s)(z)
  =(z_(-n_(l,s)+t))_(t in I_l)
    + sum_(i<s)(z_(p_(l,i)-n_(l,s)+t))_(t in I_l).   (6.3)
```

Addition is coordinatewise modulo two.  At a block rooted at time `a`,
put `Y_i=T^(a+n_(l,i))x`.  Direct substitution gives

```text
phi_(l,i)(Y_i)=R_(l,i)(T^a x),                i<s,

phi_(l,s)(Y_s)=A_l(T^a x)+sum_(i<s)R_(l,i)(T^a x).
                                                               (6.4)
```

Consequently the coalition decoder

```text
b_l(Y_1,...,Y_s)=sum_(i<=s)phi_(l,i)(Y_i)             (6.5)
```

is exactly `A_l(T^a x)`.  Standard one-time-pad algebra gives the sharper
proper-role statement:

```text
A_l is independent of every proper subfamily of
{phi_(l,1)(Y_1),...,phi_(l,s)(Y_s)}.                  (6.6)
```

Indeed a subfamily omitting the last share consists only of independent
pads; a subfamily containing the last share omits at least one fair pad,
which masks `A_l`.

Choose finitely many block shifts `a_(l,j)` so that all macro word supports
used by different blocks are disjoint and all physical graph times

```text
{a_(l,j)} union {a_(l,j)+n_(l,i):i<=s}               (6.7)
```

are pairwise separated.  For instance take
`n_(l,i)=iM_l` and block spacing `D_l` much larger than `sM_l` and all
word supports.  Then the decoded labels of the blocks are iid anchor
words.  First-hit matching using only the coalition values (6.5), with
`q_l/2^(d_l)->infinity`, again gives (5.4).  Every proper share condition
(6.6) is exact at every stage.

There is also an exact measure-preserving involutive version.  Choose
`D_l` so the variables

```text
beta_l(x)_k=b_l((T^(kD_l+n_(l,i))x)_(i<=s))
             =A_l(T^(kD_l)x),        k in Z,          (6.8)
```

form an iid finite-alphabet Bernoulli factor of `T^(D_l)`.  Apply Lemma
3.1 on this factor, with its coordinate-zero partition, to obtain a
factor full-group involution

```text
z -> shift^(c_l(z))z,
|c_l(z)|>=L_l,
z_0=(shift^(c_l(z))z)_0.                             (6.9)
```

Lift it to the original Bernoulli system by

```text
S_lx=T^(D_l c_l(beta_l(x)))x.                        (6.10)
```

This lift is measure-preserving and involutive.  To see this, partition
the factor by the values of `c_l`.  The factor images of those pieces
under the corresponding shift powers are disjoint and cover the factor;
their inverse images under `beta_l` have the same property, and every
power of `T` preserves `mu`.  Equation (6.9) says that (6.10) preserves
the anchor word `A_l`, so its graph laws tend to the diagonal.  Its cocycle
is everywhere at least `D_lL_l` in absolute value and depends only on the
full sequence of coalition-decodable labels (6.8).  First truncate the
cocycle values as in (3.4).  The finitely many events `{c_l=n}` can then be
approximated simultaneously by cylinder events in the Bernoulli factor
`beta_l`; after resolving overlaps this changes the selector on
arbitrarily small measure.  The approximating selector depends on only
finitely many coalition blocks and takes only finitely many far
displacements.  Its graph is therefore a finite pairwise-separated cloud
and is arbitrarily close to the exact involutive graph.  Exact measure
preservation may be lost in this last cylinder approximation, but the loss
in both marginals and symmetry is bounded by the same small graph-measure
error.

Thus one fixed Bernoulli automorphism supports adaptive selectors having
all of the following simultaneously:

```text
coalition-only measurability,
exact proper-role secret sharing,
large orbit cocycles,
exact measure preservation and involutivity,
an invariant positive nonproduct graph limit.        (6.11)
```

This rules out any selector-removal lemma whose hypotheses consist only
of the properties in (6.11).

## 7. Why the secret-sharing stress is not R-267

The role functions in (6.3) contain the offsets
`-n_(l,i)` and `p_(l,j)-n_(l,i)`.  They move with the physical graph row
and deliberately look back across its expanding gaps.  For every fixed
cylinder test, the full-point tuple at the separated times (6.7) tends to
the product law, as it must for a Bernoulli shift.  The moving tests
(6.3) continue to detect common base coordinates and therefore do not
converge with that tuple.

R-267 has the opposite order.  Let `P={B_b}` be a fixed finite partition
of the limiting coalition space and fix a finite replica count `q`.
The first-hit selector is a fixed finite Boolean formula in the tests
`1_(B_b)(Y_j)`.  Lemma 3.1 of R-267 then chooses a sufficiently late
physical graph cloud so that its law is close to `lambda^q` on **all**
rectangles occurring in that selector formula and in the desired anchor
tests.  If `F_(P,q)` denotes the finite selector map, the exact condition is

```text
(F_(P,q))_* Gamma_k -> (F_(P,q))_* lambda^q,          (7.1)
```

where `Gamma_k` is the physical graph-cloud law.  This is the frozen-test
approximation.

In the Bernoulli stress the limiting full-point law is product.  Under
`lambda^q=product`, the anchor variables are independent of all coalition
labels, so the selected two anchors still have law `mu^2`.  The physical
selector instead tends to the diagonal.  Hence (7.1) fails by a fixed
amount on the selector-expanded tests.  The construction is a sharp
triangular-array stress, not an off-diagonal limiting joining.

This distinction can also be stated without cylinders.  For a Bernoulli
shift, approximate any fixed measurable coalition partition and fixed
anchor test by finite-coordinate sets.  Once all row gaps exceed the
finite supports, the anchor test is independent of the fixed coalition
partition.  The approximation error then proves the same assertion for
the original measurable tests.  A secret surviving arbitrary late rows
must therefore be encoded in fixed functions of a genuinely nonproduct
off-diagonal limit; moving look-back functions cannot supply it.

If `lambda` is nonproduct, R-267 can in fact freeze one finite `P` and one
finite `q` which retain a positive part of the reverse-square coefficient.
This strengthens (7.1).  The corresponding finite-partition reverse
square need not itself be invariant, however.  To use the invariant
target `theta`, one refines `P_l` and lets `q_l` grow; then the lack of a
uniform conjugation estimate is exactly the two-limit problem in Section
2.  Freezing `P,q` preserves a scalar signal but removes the proposed
invariance shortcut.  Neither choice yields a valid exchange of limits.

## 8. Audit of the proposed repairs

### 8.1 Approximate bistochastic correction

From `gamma_l->theta` one gets only weak convergence of the second
marginals to `mu`.  It gives neither total-variation convergence nor upper
and lower bounds for the density (1.4).  Sinkhorn normalization or a
Radon--Nikodym correction therefore has no uniform hypothesis.  Correcting
a finite partition matrix may preserve finitely many moments, but the new
transport edges are still chosen from the observed cells and are not one
fixed power.  More decisively, Lemma 3.1 already has exact marginals, so a
perfect correction would not imply the desired conclusion.

### 8.2 Symmetric matching

The involution in R-267 permutes independent candidate records in the
abstract product cloud.  Translating one physical base point by the chosen
displacement translates the entire time set; it does not swap two records
while fixing all other blocks.  A finite subset of `Z` is not invariant
under a nonzero translation, so no finite block permutation is implemented
by one base power.  Symmetrizing a coupling gives a randomized
self-adjoint kernel, not a graph of one power.  Lemma 3.1 shows that even a
genuine physical full-group involution with a symmetric graph can retain a
nonproduct limit.

### 8.3 Positivity of `Q=CC*`

Positivity is a closed condition on the limit but supplies no uniform
information on the coefficient averages in (2.2).  Weak limits of
unitaries can be arbitrary contractions of the appropriate type, and
products are not weak-operator continuous.  Lemma 4.1 is stronger: the
approximants themselves may be positive Markov projections with far orbit
support and still converge to `I` rather than `Pi`.

### 8.4 Choosing one candidate by positivity or pigeonhole

A positive total correlation only produces a candidate with a nonzero
**weighted** correlation (5.5).  Dropping `h_(l,j)` is precisely the
forbidden data-dependent-to-data-independent step.  The Bernoulli
first-hit example has zero correlation for every deterministic candidate
and correlation tending to one for the selected finite-resolution word.

### 8.5 Folner, Abel, and subsequence choices

Any averaging scheme which flattens each fixed coefficient family before
passing to the graph limit produces (2.4) and loses the signal by mixing.
Any scheme whose averaging scale is chosen first can be outrun by a finer
partition/full-group return construction and retains the nonproduct
limit.  Abel weights give the same two iterated limits.  A subsequence only
chooses one of the possible diagonals and supplies no identity equating
them.

## 9. Exact surviving hypothesis

The strongest surviving R-267 statement is therefore not a general
full-group rigidity lemma.  It would have to use all of the following at
once:

```text
(i)  one finite coalition partition/test is frozen before the row limit;
(ii) every selector-expanded physical cloud test approximates lambda^q;
(iii) lambda is an off-diagonal limit of one fixed T along fully
      pairwise-separated rows;
(iv) the selector weights are measurable only from the remote coalition;
(v)  the reverse-square signal is retained with a fixed positive amount.
                                                               (9.1)
```

T-invariance, pairwise product marginals, proper-role secret sharing,
positivity, exact bistochasticity, symmetric matching, and large cocycles
have all been tested independently of (i)--(iii) and do not suffice.

A reopening mechanism must prove, from the frozen off-diagonal origin in
(9.1), either

```text
* a uniform-in-row mean-ergodic estimate for the selector coefficients,
* an identity converting one coefficient fluctuation into a lower-order
  fixed-power correlation, or
* a spatial translation identity implementing the cloud matching by one
  deterministic displacement.                                (9.2)
```

None of (9.2) follows from ordinary twofold mixing or from the abstract
joining identities audited here.  Establishing one of them for the R-267
family would be the genuinely new step.
