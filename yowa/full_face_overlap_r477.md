# R-477: full-face hard contraction, time-equation rigidity, and approximate overlap load

## 0. Scope and exact outcome

Let `r=s+1>=3`, let `I={0,...,s}`, and let

```text
P_m={p_0(m),...,p_s(m)},             p_0(m)=0,        (0.1)

min_(i!=j)|p_i(m)-p_j(m)|->infinity.                 (0.2)
```

Suppose a cofinal row sequence has a proper-product limit `lambda`.  Orient
role `0` as output and write

```text
lambda(dy,dz)=mu^s(dy)K_y(dz),
y=(y_1,...,y_s).                                     (0.3)
```

Assume a nontrivial hard factor

```text
d(z)=H(y)                              lambda-a.s.   (0.4)
```

The tensor-network temptation is exact at the level of probability
kernels: contract two copies of (0.3) over all `s=r-1` input legs.  The two
remaining output legs have equal `d`-value.  This note determines whether
the contraction can be realized by powers of the same `T` without
repeating physical time coordinates.

The conclusions are:

1. The abstract full-face contraction is

   ```text
   rho_full(dy,dz,dz')
    =mu^s(dy)K_y(dz)K_y(dz'),                         (0.5)
   ```

   and it satisfies `d(z)=d(z')` almost surely.  Relative contraction over
   any proper subset of the input roles instead gives independent secrets.
   Thus the `r-1` overlap threshold is sharp for every private hard scheme,
   not only XOR.
2. Two physical row occurrences with output roles `alpha,beta` and a
   role matching `sigma` share their other `r-1` cells exactly iff

   ```text
   u+p_i(m)=v+p_(sigma(i))(n),       i!=alpha.        (0.6)
   ```

   Equivalently, the two deleted faces of `P_m,P_n` are integer translates.
   Their output gap is an explicit residual of that face congruence.
3. If all nonzero oriented row differences are globally unique, any two
   equations in (0.6) force the same stage, the same role matching, and the
   same translation.  Then `alpha=beta` and the two outputs are one physical
   time.  This remains true when `u,v` are arbitrary sums of auxiliary row
   offsets selected later.
4. More generally, even without Sidon geometry, two cofinal certified hard
   rows cannot satisfy (0.6) with escaping output gap.  Fixed rectangular
   approximations to the common decoder would make the two endpoint factor
   values agree with probability tending to one, while twofold mixing
   gives their independent collision probability, which is strictly below
   one.
5. The legal anchor-relative conditional square is the opposite
   orientation:

   ```text
   mu(dx)kappa_x(dy)kappa_x(dy').                     (0.7)
   ```

   It shares one output anchor and gives equality of two *derived* values
   `H(y)=H(y')=d(x)`.  It does not create the two physical output legs of
   (0.5).  Cartesian star packing, finite block matching, and multiscale
   additive grids do not change this incidence fact.
6. There is no topology-free notion of “nearly the same time coordinate.”
   A meaningful approximate overlap must be stated for one fixed finite
   decoder.  If two endpoint rules have errors `epsilon_1,epsilon_2` and
   the two face decoders disagree with probability `delta`, then an
   escaping output pair forces

   ```text
   liminf(epsilon_1+epsilon_2+delta)
      >=1-sum_a pi(a)^2,                              (0.8)
   ```

   for every nontrivial finite quotient with law `pi`.  A circuit using
   `C` fallible rules has the corresponding `C epsilon` load.
7. Finite-partition approximations of the face diagonal are positive but
   costly.  For partition atoms of masses `q_a`, the relative diagonal has
   density `1_(same atom)/q_a` over the product law.  Exact rejection from
   independent block proposals succeeds with probability at most
   `min_a q_a` per proposal.  The selected proposal index is value
   dependent and therefore is not a fixed off-diagonal time tuple.

The missing operation is consequently exact and narrow: an unweighted
ordinary one-`T` realization of the full-face relative square (0.5).  Such
a realization would itself close the hard sector immediately, so it cannot
be inserted as a routine relative-product, conditional-square, or grid
identity.

---

## 1. The abstract contraction and the sharp coalition threshold

Let `nu=d_*mu`.  For a finite quotient `b:Z->A`, put

```text
pi=b_*nu,
c_pi=sum_(a in A)pi(a)^2.                             (1.1)
```

Choose `b` nonconstant, so `c_pi<1`.

### Proposition 1.1 (the full-face contraction leaves a unit hard leg)

Under `rho_full` in (0.5),

```text
d(z)=d(z')=H(y)                         a.s.         (1.2)
```

Consequently

```text
P(bd(z)=bd(z'))=1,                                   (1.3)
```

whereas under `mu tensor mu` that probability is `c_pi`.  In particular,

```text
||Law_(rho_full)(z,z')-mu tensor mu||_TV>=1-c_pi.     (1.4)
```

For every centered `phi in L2(nu)`, the two-leg contraction coefficient is

```text
int phi(d(z)) conjugate(phi(d(z'))) d rho_full
 =||phi||_2^2.                                       (1.5)
```

#### Proof

Both conditional output kernels in (0.5) are supported on the fiber
`d^{-1}{H(y)}` by (0.4).  This proves (1.2), hence (1.3) and (1.5).  The
event in (1.3) has product-law probability `c_pi`; testing that event gives
(1.4).  QED.

The equality concerns the factor `d`, not necessarily the full output
states.  The kernels `K_y` may retain independent private randomness.

### Proposition 1.2 (every proper-face relative square erases the secret)

Let `C proper subsetneq {1,...,s}`.  Form the relatively independent
joining of two copies of `lambda` over their common coordinates `Y_C`.
Then

```text
Law(d(Z),d(Z'))=nu tensor nu.                         (1.6)
```

#### Proof

The coordinate set `{Z} union Y_C` is a proper subset of the `r` roles.
Proper-productness gives

```text
Law(d(Z),Y_C)=nu tensor mu^C.                         (1.7)
```

Thus the conditional law of `d(Z)` given `Y_C` is the fixed law `nu`.
In the relative product the two copies are conditionally independent over
`Y_C`, so their secret pair has law `nu^2`.  QED.

This proves a sharp, scheme-independent threshold.  Sharing one anchor,
two anchors, or even `s-1` of the `s` input shares cannot transport the
private secret under the canonical positive relative product.  Sharing
all `s` inputs changes the conditional secret law from `nu` to a point
mass and gives (1.2).

---

## 2. The minimal time-equation system

Consider two translated row occurrences

```text
E=u+P_m,                 F=v+P_n.                    (2.1)
```

Choose output roles `alpha,beta in I`.  Let

```text
A=I\{alpha},             B=I\{beta},                 (2.2)
```

and let `sigma:A->B` be a bijection recording which role-labeled inputs
are to be identified.  Exact full-face overlap is the system

```text
u+p_i(m)=v+p_(sigma(i))(n),           i in A.        (2.3)
```

Put `c=v-u`.  The two endpoint times are

```text
z_out=u+p_alpha(m),
z'_out=v+p_beta(n),                                   (2.4)
```

so their gap is

```text
z'_out-z_out=c+p_beta(n)-p_alpha(m).                 (2.5)
```

### Proposition 2.1 (classification by deleted-face congruence)

System (2.3) has a solution iff

```text
P_m\{p_alpha(m)}
  =c+[P_n\{p_beta(n)}]                               (2.6)
```

as role-matched sets, with `sigma` giving the matching.  Equivalently, for
one fixed `i_0 in A`,

```text
p_i(m)-p_(i_0)(m)
 =p_(sigma(i))(n)-p_(sigma(i_0))(n),
                         i in A.                    (2.7)
```

Once (2.7) holds, one equation determines `c` and the output gap is (2.5).

#### Proof

Equation (2.6) is (2.3) with the common translations removed.  Subtracting
the `i_0` equation from every other equation gives (2.7).  Conversely,
choose `c=p_(i_0)(m)-p_(sigma(i_0))(n)` with the sign convention of
(2.3); then (2.7) restores every equation.  Formula (2.5) is immediate.
QED.

For `r=3`, only one nonzero difference equality remains in (2.7).  For
larger `r`, the two deleted faces must have `r-2` compatible internal
differences.  This is the complete integer system; there is no hidden
probabilistic flexibility in a literal overlap.

### Definition 2.2 (globally oriented-Sidon rows)

The family `(P_m)` is globally oriented Sidon if

```text
p_i(m)-p_j(m)=p_k(n)-p_l(n)!=0

implies (m,i,j)=(n,k,l).                              (2.8)
```

The separated family

```text
P_m={2^(rm+i)-2^(rm):0<=i<r}                         (2.9)
```

has this property: the `2`-adic valuation gives `rm+j` and the odd part
gives `i-j` for every positive difference.

### Theorem 2.3 (global Sidon rigidity of the full face)

Assume (2.8).  Every solution of (2.3) satisfies

```text
m=n,       u=v,       alpha=beta,
sigma(i)=i for every i in A.                         (2.10)
```

Thus the two row occurrences and their output cells are identical.

#### Proof

Because `|A|=s>=2`, choose distinct `i,j in A`.  Subtracting their two
equations gives

```text
p_i(m)-p_j(m)
 =p_(sigma(i))(n)-p_(sigma(j))(n).                   (2.11)
```

The difference is nonzero, so (2.8) gives

```text
m=n,       sigma(i)=i,       sigma(j)=j.             (2.12)
```

For every other `k in A`, compare its equation with the `j` equation and
apply (2.8) again to get `sigma(k)=k`.  One equation in (2.3) then gives
`u=v`.  Hence `A=B`; since each omits one role, `alpha=beta`.  Formula
(2.4) gives one output time.  QED.

### Corollary 2.4 (later auxiliary rows cannot repair the equation)

Theorem 2.3 remains valid when `u,v` are arbitrary integers computed from
any finite collection of earlier or later row stages, including sums of
oriented offsets in a multiscale additive grid.

#### Proof

At the moment the two terminal constraints are compared, all auxiliary
choices merely supply the two integers `u,v`.  The proof of Theorem 2.3
allowed arbitrary translations and used only internal differences of the
two terminal rows.  QED.

Thus path commutativity can identify one intersection cell of two axes,
but cannot make two distinct globally-Sidon row faces coincide on all
`r-1` inputs.

---

## 3. A dynamic no-go without any Sidon hypothesis

Call a translated row **certified** if, after its common translation is
removed, its law converges to the same oriented joining `lambda`.  Moving
common translations preserve this certification exactly by invariance.

### Theorem 3.1 (escaping full-face overlaps are incompatible with a hard cluster)

Suppose two cofinal certified row occurrences satisfy (2.3) role by role,
and suppose

```text
|z'_out-z_out|->infinity.                             (3.1)
```

Then (0.4) cannot hold for a nontrivial factor.

#### Proof

Choose a nonconstant finite quotient `b o d` with law `pi`.  On the
product input space choose finite rectangular decoders `h_L:X^s->A` such
that

```text
alpha_L
 =P_(lambda)(h_L(Y)!=bd(Z))
 =P_(mu^s)(h_L(Y)!=bH(Y))->0.                        (3.2)
```

Fix `L` before sending the row stages to infinity.  Graph convergence for
the first certified row gives endpoint-decoder error tending to `alpha_L`;
the same is true for the second.  Because (2.3) identifies the role-labeled
input tuples literally, the two rows evaluate the same fixed function
`h_L` on the same orbit cells.  Therefore

```text
limsup P(bd(T^(z_out)x)!=bd(T^(z'_out)x))<=2alpha_L. (3.3)
```

First take the row limit and then `L->infinity`.  The left mismatch
probability tends to zero.  On the other hand, twofold mixing and (3.1)
give

```text
P(bd(T^(z_out)x)=bd(T^(z'_out)x))->c_pi<1,            (3.4)
```

a contradiction.  The rectangular choice in (3.2) avoids evaluating an
arbitrary product-space representative on singular finite graph carriers.
QED.

The theorem does not assert that repeated deleted faces never occur in an
arbitrary separated row family.  It proves that if they do occur with
escaping residual endpoints, they cannot simultaneously be cofinal hard
constraints of one mixing transformation.  For example, adjacent
Frobenius triples have the requisite two-site overlap, but a persistent
hard parity rule on both would already contradict (3.4); soft row biases do
not have this implication.

---

## 4. Audit of the proposed positive one-`T` constructions

### 4.1 Full-face relative product

The probability law (0.5) is a valid positive joining.  It is not a legal
off-diagonal-origin operation.  If its two output coordinates were placed
at escaping integer times, Proposition 1.1 and twofold mixing would
contradict each other.  The time equations required to keep its input
coordinates common are exactly (2.3).

### 4.2 Anchor-relative conditional square

Disintegrate the same joining in the opposite direction:

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),                     (4.1)
```

where `x` is the one output/anchor coordinate.  The genuine one-`T`
conditional square is

```text
rho_anchor(dx,dy,dy')
 =mu(dx)kappa_x(dy)kappa_x(dy').                     (4.2)
```

It has an ordinary realization at `1+2s` cells before the anchor is
deleted, and at `2s` pairwise-separated cells afterward.  Hardness gives

```text
H(y)=d(x)=H(y')                         a.s.         (4.3)
```

This is equality of two derived full-arm functions with one common source.
It does not place two output states `z,z'` above one common input face.
Turning (4.2) into (0.5) reverses the conditioning direction and is not a
conditional-square identity.

### 4.3 Cartesian block packing and finite matchings

Translate finitely many already constructed stars far apart.  Sequential
twofold mixing makes the finite star blocks independent.  Relabelling or
matching equal-distribution role blocks changes their addresses but does
not make their scalar orbit times equal.  Conditioning two packed faces to
have the same finite label is a value-dependent postselection, not a fixed
coordinate off-diagonal joining.

If each role is replaced by a finite Cartesian block, equality of two
role blocks implies the scalar time equations (2.3) at every chosen block
address.  Two addresses already invoke Theorem 2.3.  Replacing `T` by an
external Cartesian power instead creates independent coordinate tracks and
is not a realization by powers of the original `T` on the original space.

### 4.4 Multiscale additive grids

Every axis line of a finite additive grid is a translate of one terminal
row `P_m`; the base translation is the sum of the other axis offsets.  Two
terminal hard faces can therefore share `r-1` literal cells only by solving
(2.3), regardless of how many auxiliary axes were chosen later.  Different
axes generically intersect in one shared corner.  On a synchronized common
scale, path permutations may give repeated labels, but those labels are one
physical cell, not two separated output legs.

Algebraically contracting many XOR checks may create a two-site boundary
without any pair of rows sharing a full face.  That uses the additive group
law of XOR and is not a consequence of an arbitrary measurable hard
decoder.  It is a different certificate problem, with its own number of
row occurrences and errors.

---

## 5. Approximate overlap and the exact error ledger

For an arbitrary measure-preserving system, integers which are close but
unequal do not produce close random variables.  Hence “approximate time
overlap” has no invariant meaning.  A meaningful statement fixes a finite
observable or decoder before the moving row limit.

### Theorem 5.1 (two-rule approximate overlap bound)

Let `D_m,D'_m` be endpoint variables with common nonconstant finite law
`pi`, placed at times whose difference escapes.  Suppose fixed face
decoders `L_m,L'_m` satisfy

```text
P(D_m!=L_m)<=epsilon_(1,m),
P(D'_m!=L'_m)<=epsilon_(2,m),
P(L_m!=L'_m)<=delta_m.                                (5.1)
```

Then

```text
liminf_m [epsilon_(1,m)+epsilon_(2,m)+delta_m]
 >=1-c_pi.                                           (5.2)
```

#### Proof

The union bound gives

```text
P(D_m!=D'_m)
 <=epsilon_(1,m)+delta_m+epsilon_(2,m).              (5.3)
```

Twofold mixing makes the left side tend to `1-c_pi`.  QED.

If the two face tuples are coupled so that all their `s` role values agree
outside events of probabilities `eta_(i,m)`, and the same fixed decoder is
used on both faces, then

```text
delta_m<=sum_(i=1)^s eta_(i,m).                      (5.4)
```

No such estimate follows merely from bounded or slowly growing integer
time discrepancies.

### Corollary 5.2 (certificate-load bound)

Suppose a positive circuit uses `C_m` local hard predicates, each failing
with probability at most `epsilon_m`, and, outside an additional event of
probability `delta_m`, their logical contraction forces equality of two
endpoint quotient values at an escaping gap.  Then

```text
liminf_m [C_m epsilon_m+delta_m]>=1-c_pi.             (5.5)
```

#### Proof

The probability that at least one local predicate fails is at most
`C_m epsilon_m`.  Outside that union and the additional event, endpoint
equality holds.  Apply Theorem 5.1.  QED.

For the literal two-row contraction `C_m=2` and `delta_m=0`.  Thus a
vanishing local rule error would close the hard sector if the physical
full-face overlap existed.  For a long additive XOR contraction, (5.5)
records the full row-occurrence load rather than treating the contraction
as a free tensor identity.

### 5.1 Finite quotient diagonals and postselection cost

Let `mathcal P={A_1,...,A_M}` be a finite partition of the face space
`(X^s,mu^s)`, with atom masses `q_a>0`, and let

```text
mu_a=mu^s(.|A_a).                                    (5.6)
```

The positive relative diagonal over this quotient is

```text
rho_P(dy,dy')=sum_a q_a mu_a(dy)mu_a(dy').           (5.7)
```

Relative to `mu^s tensor mu^s`, its density is

```text
w_P(y,y')
 =1_(P(y)=P(y'))/q_(P(y)).                           (5.8)
```

### Proposition 5.3 (decoder error and rejection load)

Let `h:X^s->A` be finite-valued.  For each partition atom choose its best
prediction `a(P)` and put

```text
eta_P=sum_P q_P mu_P{h!=a(P)}.                       (5.9)
```

Under `rho_P`,

```text
P(h(Y)!=h(Y'))<=2eta_P.                              (5.10)
```

Moreover

```text
||w_P||_infinity=1/min_P q_P.                        (5.11)
```

Any accept-reject procedure whose proposals have the independent product
law and whose accepted proposal has exactly law `rho_P` has acceptance
probability at most `min_P q_P`.  In particular an equiprobable `M`-atom
partition costs at least `M` product proposals on average.

#### Proof

Given the common atom `P`, the two samples in (5.7) are iid with law
`mu_P`.  If their `h`-values differ, at least one differs from `a(P)`;
the union bound averaged over `P` gives (5.10).

Equation (5.8) gives (5.11).  If an acceptance function `A(y,y')<=1` has
overall success probability `q` and conditional accepted density `w_P`,
then `A=q w_P` almost everywhere.  Hence

```text
q<=1/||w_P||_infinity=min_P q_P.                    (5.12)
```

The reciprocal is the expected proposal count.  QED.

Combining two row errors `epsilon_1,epsilon_2` with (5.10) gives endpoint
mismatch at most

```text
epsilon_1+epsilon_2+2eta_P.                          (5.13)
```

If the endpoints are to be fixed escaping powers of `T`, Theorem 5.1
forces this quantity to stay at least `1-c_pi`.  Selecting the first
successful proposal does not evade the conclusion: its time address is a
function of the observed block values, not a predetermined off-diagonal
coordinate.

---

## 6. A non-XOR hard-secret stress

The conclusions above do not use group characters.  To make this explicit,
take the four-symbol, four-role perfect-secret law of R-133/R-455.  Its
three input shares `U,V,W` are independent uniform on
`B={0,1,2,3}`.  A line-balanced Boolean tensor `f(U,V,W)` is fair and
independent of every proper coalition, and the target is

```text
X_0=(f(U,V,W),R) in F_2^2,                           (6.1)
```

where `R` is an independent fair pad.  Put `d(X_0)` equal to the first
bit.  This scheme has no binary rolewise phase factorization and no
four-symbol Latin refinement on the same shares.

Two copies contracted over the complete face `(U,V,W)` have

```text
d(X_0)=d(X'_0)=f(U,V,W),                             (6.2)
```

while their pad bits may remain independent.  Contracting over any proper
subset of `(U,V,W)` gives independent fair secret bits by Proposition 1.2.
Thus the full-face threshold and the time-equation obstruction persist in
a hard scheme with neither XOR cancellation nor a Latin operation.  The
only conclusion forced at the two legs is the factor equality needed for
the mixing contradiction; full-state equality is neither used nor true.

---

## 7. Quantifier and provenance audit

1. **Role matching.**  Equations (2.3)--(2.7) retain the output roles and
   the input bijection.  A role permutation does not preserve a general
   decoder unless separately proved.
2. **Negative and interlaced times.**  All equations are integer difference
   identities; no positivity or temporal ordering is assumed.
3. **Auxiliary rows.**  Later choices may change `u,v` arbitrarily but do
   not change the internal deleted-face congruence.
4. **Representative safety.**  The dynamic contradiction fixes a finite
   rectangular decoder before taking either row limit.
5. **Relative products.**  The anchor square (4.2) is physical; the
   full-face square (0.5) is not called physical.  Reversing their
   conditioning directions is not a Bayes identity on off-diagonal graph
   origins.
6. **Cartesian and additive constructions.**  Relabeling equal-law blocks
   is not literal coordinate overlap.  A derived XOR boundary is not
   promoted to a general hard constraint.
7. **Approximation.**  Decoder error, face-agreement error, and circuit
   load are all explicit in (5.2)--(5.5).  No mixing rate is assumed.
8. **Postselection.**  Finite quotient diagonals have the exact density
   and rejection load (5.8)--(5.12), but their selected addresses are not
   fixed powers.
9. **Full assertion not claimed.**  The branch proves that physical
   `r-1`-overlap would close the hard sector and classifies why the known
   one-`T` operations do not create it.  It does not force such overlap
   from an arbitrary bad row sequence.

**R-477 status.**  Completed abstract full-face contraction, sharp privacy
threshold, exact time-equation and global-Sidon classification, dynamic
hard-overlap no-go, construction audit, approximate error/load theorem,
finite-partition postselection bound, and non-XOR stress.  No unrestricted
order descent is claimed.
