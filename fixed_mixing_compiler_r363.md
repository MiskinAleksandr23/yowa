# R-363 — Variable-block order reduction: nonlinear fixed compilers still need a new threefold defect

## 0. Scope and outcome

Let `r>=4` be the least failed mixing order of an invertible probability
automorphism `(X,mu,T)`.  Thus `T` is mixing of order three.  Fix a bad
`r`-row and partition its roles into three nonempty blocks.  The proposed
reduction asks for a **single** probability automorphism `(Y,nu,S)`, built
from `T` by products, factors, Markov or skew extensions, or inducing, and
three **fixed** observables `B_0,B_1,B_2`, such that the original `r`-point
defect becomes an ordinary separated triple defect for `S`.

There is a formal three-block identity, but it uses three observables which
move with the row.  At least one block has two roles, hence its formula
contains an escaping internal shift.  Neither weak convergence of graph
measures nor ordinary mixing permits that moving test to be replaced by a
fixed one.

This note gives a strict no-go considerably beyond the monomial lifts of
R-233.

1. Every system obtained from nonzero powers of `T` and independent
   Bernoulli systems by finite or countable products and arbitrary
   measurable equivariant factors is threefold mixing.  The factor may be
   nonlinear and may combine all coordinates.  The same conclusion covers
   every stochastic local or sliding-block channel realized by adjoining
   iid noise and then taking an equivariant factor.  No fixed triple defect
   can occur anywhere in this class.
2. For a general dependent extension there is an exact conditional
   operator equation.  If `P=E(.|X)`, the only possible discrepancy is

   ```text
   R_(k_0,k_1,k_2)(B_0,B_1,B_2)
    =E(product_j U_S^(k_j)B_j | X)
      -product_j U_T^(k_j)PB_j.                         (0.1)
   ```

   If this remainder tends to zero in `L1` on separated triples, the
   extension is threefold mixing.  Consequently any successful compiler
   must have a nonvanishing relative third-order remainder.  Since the base
   is already threefold mixing, this remainder is the whole new triple
   defect; it is not supplied by products, factors, or the block identity.
3. A broad genuinely nonmonomial Markov class is also closed.  If the
   transition operator `P` satisfies

   ```text
   P^n f -> integral f dmu       strongly in L2,         (0.2)
   ```

   then its two-sided stationary Markov shift is mixing of every finite
   order.  In particular, for any nondegenerate probability `q` on `Z`,

   ```text
   Pf=sum_(k in Z)q(k) U_T^k f                          (0.3)
   ```

   satisfies (0.2) when `T` is mixing.  Exact prescribed displacements are
   diluted uniformly:

   ```text
   sup_s q^(*n)(s) ->0.                                 (0.4)
   ```

   A degenerate nonzero increment has only the linear clock `s=cn` and
   preserves threefold mixing; the zero increment is not mixing.
4. Inducing and arbitrary skewing lie outside these closure theorems for a
   sharp reason: mixing of the output no longer follows from mixing of `T`.
   Inducing can introduce the eigenvalue `-1`.  A skew extension which is
   relatively threefold mixing is closed by (0.1); one which has the
   required nonzero remainder has already manufactured a mixing but not
   threefold-mixing system.  Proving that fact, plus a fixed-observable
   transfer identity from the original row, is precisely the unsolved
   ingredient rather than an order-reduction formalism.

All arguments use only pairwise escape of integer times.  Negative and
interlaced tuples are retained.  Ordering is used only after passing to one
of finitely many order-type subsequences.  No moving observable is inserted
into a mixing limit.

Thus R-363 does **not** produce a fixed compiler.  It closes arbitrary
nonlinear independent-factor compilers, relatively-three-mixing dependent
compilers, and strongly stable Markov compilers, and isolates the exact
surviving possibility: a dependent fixed extension whose relative
third-order remainder fails to vanish and whose mixing and transfer identity
are proved directly.  Merely positing such an extension is already the
twofold-versus-threefold problem.

---

## 1. The bad row and the exact three-block identity

Use `U_T^n f=f o T^n`.  After the standard multilinear centering and a
subsequence, there are bounded centered functions

```text
f_0,...,f_(r-1),
```

a number `delta>0`, and integer rows `n_i(m)` such that

```text
min_(i!=j)|n_i(m)-n_j(m)| -> infinity,                  (1.1)
| integral_X product_(i<r) U_T^(n_i(m))f_i dmu |
   >= delta.                                            (1.2)
```

Nothing below assumes that the times are positive or monotonically ordered.

Partition the role set into three nonempty blocks

```text
{0,...,r-1}=I_0 disjoint_union I_1 disjoint_union I_2. (1.3)
```

Choose an anchor `i_j in I_j` and put

```text
a_j(m)=n_(i_j)(m),
F_(j,m)=product_(i in I_j)
          U_T^(n_i(m)-a_j(m)) f_i.                      (1.4)
```

Then there is the termwise identity

```text
integral product_(i<r)U_T^(n_i(m))f_i dmu
 =integral product_(j<3)U_T^(a_j(m))F_(j,m) dmu.        (1.5)
```

Translate all three anchor times by `-a_0(m)` and write

```text
b_1(m)=a_1(m)-a_0(m),
b_2(m)=a_2(m)-a_0(m).                                   (1.6)
```

Since the anchors are distinct original roles, (1.1) gives

```text
min(|b_1(m)|,|b_2(m)|,|b_1(m)-b_2(m)|)->infinity.      (1.7)
```

Thus the times in (1.5) have exactly the geometry of an ordinary triple.
The tests do not.  Because `r>=4`, at least one block contains two roles.
For every such pair `i!=i_j`, its factor in (1.4) has

```text
|n_i(m)-a_j(m)|->infinity.                              (1.8)
```

The formula for `F_(j,m)` therefore depends on the row through an escaping
power.  Exceptional algebraic cancellation for some special functions
cannot be assumed in a universal reduction.  Threefold mixing controls
fixed triples of tests and says nothing uniform over this moving family.

### The required compiler identity

A genuine order reduction must instead supply one fixed `(Y,nu,S)`, three
fixed bounded functions `B_0,B_1,B_2`, and separated `c_1(m),c_2(m)` for
which the original centered defect has either the exact equality or the
asymptotic transfer

```text
integral_X product_i U_T^(n_i(m))f_i dmu
 =[integral_Y B_0 U_S^(c_1(m))B_1 U_S^(c_2(m))B_2 dnu
   -product_(j<3)integral_Y B_j dnu]
   +o(1)                                                (1.9)
```

holds.  In particular, `S`, `nu`, and the three `B_j` may not depend on
`m`.  Formula (1.5) is not (1.9).

### A literal moving-test stress

Let `T` be a two-sided Bernoulli shift, let `e` be a centered coordinate
sign, and let `d_m->infinity`.  On `X^2` put

```text
eta_m=Law(x,T^(d_m)x).                                  (1.10)
```

Then `eta_m` converges weakly to `mu times mu`, while

```text
integral e(T^(d_m)x)e(y) deta_m(x,y)=1,
integral e(T^(d_m)x)e(y) d(mu times mu)(x,y)=0.         (1.11)
```

The first factor in the test moves with `m`.  This is the exact logical gap
in replacing the three-block graph law by its product limit.

---

## 2. Nonlinear independent factors preserve threefold mixing

Call a system threefold mixing when, for every bounded `g_0,g_1,g_2` and
every integer triple with pairwise gaps tending to infinity,

```text
integral product_(j<3) U^(k_j(m))g_j
   -> product_(j<3) integral g_j.                       (2.1)
```

### Theorem 2.1 (safe nonlinear compiler closure)

Assume `T` is threefold mixing.  Start with any finite or countable family
of systems consisting of

* nonzero powers `T^q`, with arbitrary `q in Z\{0}`; and
* independent Bernoulli shifts.

Take their independent product and then any measurable equivariant factor,
with no coordinatewise or linear restriction on the factor map.  The
resulting system is threefold mixing.

The same conclusion holds after iterating product and factor operations
countably many times, provided each displayed product carries the product
measure.

#### Proof

Every nonzero power `T^q` is threefold mixing: multiplication of all time
gaps by the fixed nonzero integer `q` preserves escape.  Bernoulli shifts
are mixing of every finite order.

A finite product of threefold-mixing systems is threefold mixing on pure
tensors, because its correlation is the product of the coordinate
correlations.  Finite linear combinations of pure tensors are dense in
`L2` of the product.  Replacing one bounded test by an `L2` approximation
changes every correlation by at most its `L2` error times the fixed
`L-infinity` norms of the other two tests; invariance makes this bound
uniform in all times.

For a countable product, bounded cylinder functions are dense in `L2`, so
the same uniform approximation reduces to a finite product.  Finally, if
`pi` is an equivariant factor map, pull each test back through `pi` and use
threefold mixing upstairs.  No property of the factor map other than
measurability and equivariance was used.  Iteration gives the last claim.
QED.

### Corollary 2.2 (iid-randomized nonlinear channels)

Let `W` be an independent Bernoulli system and let

```text
Phi:(product_a X_a) times W -> Y                        (2.2)
```

be any equivariant measurable map, where each `X_a` carries a nonzero
power of `T`.  Then the induced system on `Y` is threefold mixing.  In
particular this covers arbitrary nonlinear memoryless, finite-window, and
countable-window stochastic encoders that are implemented by fresh iid
randomness and a fixed equivariant code.

#### Proof

The output is a factor of the threefold-mixing source in Theorem 2.1.  A
standard stochastic local rule is made deterministic by including its iid
random seeds in `W`; correlations or nonlinear interactions between source
coordinates inside `Phi` do not alter the factor argument.  QED.

This is strictly broader than the monomial coordinate-permutation closure
in R-233.  A factor may inspect every input coordinate and apply an
arbitrary nonlinear Borel rule.  What remains excluded from the corollary
is a genuinely dependent extension whose new randomness is not an
independent source followed by an equivariant factor.

### Why fixedness is decisive

For every output of Theorem 2.1 and every fixed `B_0,B_1,B_2`, condition
(1.7) forces

```text
integral B_0 U_S^(b_1(m))B_1 U_S^(b_2(m))B_2
 -> product_j integral B_j.                             (2.3)
```

One can hide (1.5) in a factor formula only by allowing the factor map or
one of its tests to depend on `m`.  That constructs a sequence of
experiments, not the single system and fixed observables required by
(1.9).

---

## 3. The exact conditional remainder for a dependent extension

Let

```text
pi:(Y,nu,S)->(X,mu,T)                                   (3.1)
```

be an arbitrary probability-preserving extension.  Identify conditional
expectations onto the base with functions on `X` and write

```text
P B=E_nu(B | pi^(-1)B_X).                               (3.2)
```

Equivariance gives

```text
P U_S^k=U_T^k P.                                        (3.3)
```

For bounded `B_0,B_1,B_2`, define the relative third-order remainder

```text
R_k(B_0,B_1,B_2)
 =E(product_(j<3)U_S^(k_j)B_j | X)
   -product_(j<3)U_T^(k_j)PB_j.                         (3.4)
```

This is an identity, not an estimate.  Integrating it gives the exact
operator equation

```text
integral_Y product_j U_S^(k_j)B_j dnu
 =integral_X product_j U_T^(k_j)PB_j dmu
   +integral_X R_k(B_0,B_1,B_2)dmu.                     (3.5)
```

### Proposition 3.1 (relative-three closure)

Suppose the extension satisfies, for every fixed bounded triple and every
pairwise-separated integer row,

```text
||R_(k(m))(B_0,B_1,B_2)||_1 ->0.                        (3.6)
```

If the base `T` is threefold mixing, then `S` is threefold mixing.

#### Proof

The first term on the right of (3.5) converges, by threefold mixing of the
base, to

```text
product_j integral_X PB_j dmu
 =product_j integral_Y B_j dnu.                         (3.7)
```

The absolute value of the second term is at most the norm in (3.6).  QED.

### Corollary 3.2 (necessary operator obstruction)

If `S` has a separated fixed-observable triple defect over the
threefold-mixing base `T`, then along that row

```text
limsup_m |integral R_(k(m))(B_0,B_1,B_2)dmu|>0,
and hence
limsup_m ||R_(k(m))(B_0,B_1,B_2)||_1>0.                 (3.8)
```

Indeed the base term in (3.5) already has the correct product limit.  Thus
all of the defect must be carried by relative conditional dependence of
third order.

Equation (3.8) is the sharp boundary for a conditional compiler.  Relative
twofold mixing is not enough to erase (3.8), while relative threefold
mixing erases it by definition.  Hence a proposal of the form “take a
mixing dependent extension and put the block information in its fibers”
must prove three independent facts:

```text
(i)   S is mixing;
(ii)  the fixed B_j satisfy (3.8);
(iii) the same correlation obeys the transfer identity (1.9).          (3.9)
```

Neither (ii) nor (iii) follows from the original moving identity (1.5).
Moreover, (i)+(ii) already exhibit a mixing transformation which is not
threefold mixing.  The extension has not formally reduced the conjecture;
it has solved the target case inside its fibers.

Independent Bernoulli extensions and their nonlinear factors fall under
Theorem 2.1 and therefore cannot satisfy (3.8).  More generally, every
extension for which the displayed relative estimate (3.6) is available is
closed, regardless of whether its fiber coordinates look monomial.

---

## 4. Strongly stable Markov compilers are mixing of all orders

The conditional obstruction can be made completely explicit for a large
Markov class.

Let `P` be a Markov operator on `L2(X,mu)`: it is positive, `P1=1`, and
`mu P=mu`.  Let `(Omega,Psi,Sigma)` be the two-sided stationary Markov path
system with state law `mu` and transition operator `P`; `Sigma` is the
invertible left shift.  Assume

```text
||P^n f-(integral f dmu)1||_2 ->0
for every f in L2(X,mu).                                (4.1)
```

### Theorem 4.1 (strong Markov stability closes every finite order)

Under (4.1), the stationary path shift `Sigma` is mixing of every finite
order.

#### Proof for one-state cylinder tests

For bounded `f_0,...,f_(q-1)` and ordered times

```text
t_0<...<t_(q-1),       d_j=t_j-t_(j-1),                 (4.2)
```

the Markov property gives

```text
E product_(j<q)f_j(Z_(t_j))
 =integral f_0 P^(d_1)(f_1 P^(d_2)(...
                  f_(q-2)P^(d_(q-1))f_(q-1))...) dmu. (4.3)
```

Suppose every `d_j->infinity`.  Starting at the right, (4.1) replaces
`P^(d_(q-1))f_(q-1)` in `L2` by the constant `integral f_(q-1)`.  Multiplication
by the fixed bounded `f_(q-2)` is continuous on `L2`.  At the next step, if
the current inner vector `h_m` tends in `L2` to a fixed `h`, then

```text
||P^(d_j(m))h_m-(integral h dmu)1||_2
 <=||h_m-h||_2
   +||P^(d_j(m))h-(integral h dmu)1||_2,                (4.4)
```

and the right side tends to zero.  Induction through (4.3) gives the
product of the means.

#### Passage to arbitrary path observables

Finite-block cylinders are dense in `L2(Omega,Psi)`.  A bounded function of
one finite block can first be approximated by finite sums of products of
single-state functions.  For several shifted fixed blocks, the Markov
formula consists of fixed bounded multiplication/finite-step operators
inside each block, separated by powers `P^(D_j(m))` with `D_j(m)->infinity`.
The same right-to-left induction as (4.4) replaces each long power by the
rank-one mean operator.  This factors the block expectations.

Finally, replacing one bounded path observable by an `L2` cylinder
approximation changes a multiple correlation by at most its `L2` error
times the fixed sup norms of the other observables.  This bound is uniform
under all shifts.  A telescoping approximation completes every finite
order.  QED.

The strength in (4.1) matters.  Ordinary mixing of a Markov shift gives at
most the weak operator limit

```text
P^n -> Pi,       Pi f=(integral f dmu)1.                (4.5)
```

For a triple, (4.3) then contains the moving inner vector

```text
f_1 P^(d_2(m))f_2.                                     (4.6)
```

Two weak limits cannot be composed against this moving vector.  The gap
between (4.5) and (4.1) is exactly where a Markov shift could fail higher
mixing.  Assuming that it does fail, while remaining mixing, is again the
desired twofold-versus-threefold phenomenon rather than a compiler theorem.

### The random-walk kernel over `T`

Let `q` be a probability on `Z` with at least two support points and put

```text
P=sum_(k in Z)q(k)U_T^k.                                (4.7)
```

This is a genuinely nonmonomial Markov transition: at every step it chooses
a random power of `T`.  Let

```text
phi(z)=sum_k q(k)z^k,        |z|=1.                     (4.8)
```

If `d` is the gcd of all differences of support points, equality in the
triangle inequality shows

```text
|phi(z)|=1  iff  z^d=1.                                 (4.9)
```

The exceptional set is finite.  Since mixing implies weak mixing, the
spectral measure `sigma_f` of every mean-zero `f` has no atoms.  The
spectral theorem and dominated convergence give

```text
||P^n f||_2^2
 =integral_|z|=1 |phi(z)|^(2n) dsigma_f(z) ->0.         (4.10)
```

Thus (4.1) holds, and Theorem 4.1 makes the stationary Markov compiler
mixing of every finite order.  Only weak mixing of `T` was needed for this
conclusion.

There is also a uniform exact-alignment obstruction.  By Plancherel on
`Z`,

```text
||q^(*n)||_2^2
 =integral_0^(2pi)|phi(e^(it))|^(2n) dt/(2pi) ->0.      (4.11)
```

Here the equality set in (4.9) has Haar measure zero.  Hence

```text
sup_(s in Z)q^(*n)(s)<=||q^(*n)||_2 ->0.                (4.12)
```

A bounded signal retained only when the random displacement equals a
prescribed target `s_n`, positive or negative, is therefore `o(1)`
uniformly in the target.  If `q` is supported at one integer `c`, the
displacement is deterministically `cn`.  For `c!=0`, the path state reduces
to the threefold-mixing power `T^c` and can encode only that one linear
clock.  For `c=0`, the state is fixed and the path shift is not mixing
unless the state space is trivial.  Neither case can track arbitrary
shapes such as `(m,m^2,m^3)`.

---

## 5. Skew products and inducing: the mixing guarantee is the fault line

### 5.1 Skew extensions

For a general skew product

```text
S(x,w)=(T^(a(w))x,Rw)                                   (5.1)
```

or for a more general dependent fiber action, mixing of `T` alone does not
prove mixing of `S`.  A visible finite role clock produces a root-of-unity
eigenfunction.  An iid clock with sufficient escape belongs to the closed
randomized/Markov regimes above and preserves the known mixing order.

If an integer cocycle is required to hit prescribed deterministic offsets
with probability tending to one along escaping lengths, the boundary
identity

```text
A_q o R-A_q=a o R^q-a                                  (5.2)
```

and mixing force the generator `a` to be constant; this is the
deterministic-sum rigidity theorem of R-358.  Hence high-probability exact
programming supplies only `A_q=cq`, including at negative times.

For an arbitrary skew extension over `T`, equation (3.5) remains decisive.
If it is relatively mixing of order three, Proposition 3.1 closes it.  If
its remainder (3.4) survives, then the skew construction itself contains
the new third-order obstruction.  Neither its twofold mixing nor the
identity (1.9) follows from the cocycle notation.

### 5.2 Inducing

Let `A` have positive measure and let `T_A` be the first-return map.  If
`r_A` is the return time, then

```text
T_A^k x=T^(R_k(x))x,
R_k(x)=sum_(j=0)^(k-1)r_A(T_A^j x).                    (5.3)
```

Thus induced triple correlations use state-dependent random exponents
`R_k(x)`, not the prescribed deterministic original row.  Turning (5.3)
into (1.9) again requires a fixed-observable transfer proof.

More basically, inducing is not a mixing-preserving operation.  For every
nontrivial mixing `T`, choose a positive-measure Rokhlin set `B` with
`B` disjoint from `TB` and put

```text
A=B union TB.                                          (5.4)
```

The first-return map `T_A` interchanges `B` and `TB` modulo null sets, so

```text
(1_B-1_(TB)) o T_A=-(1_B-1_(TB)).                      (5.5)
```

It has eigenvalue `-1` and is not weakly mixing.  A specially selected
inducing set might behave differently, but its mixing must be proved; it is
not inherited from the sole hypothesis that `T` is mixing.  If that proof
also yields a triple defect, it has again built the missing example rather
than obtained one formally.

---

## 6. Static three-block dependence is not temporal dependence

A cluster point of the bad `r`-fold graph joinings has product proper
marginals.  Grouping its coordinates according to (1.3) therefore gives a
pairwise-independent threefold joining of the three block systems.  It is
a **static invariant joining**, not an off-diagonal triple row for one
mixing action.

The finite XOR model is a sharp stress.  Let independent fair bits
`x_0,x_1,x_2` determine

```text
x_3=x_0 xor x_1 xor x_2.                               (6.1)
```

Every proper marginal of the four-bit law is product.  Group roles as
`(x_0,x_1)`, `x_2`, and `x_3`; the three block observables

```text
(-1)^(x_0+x_1),       (-1)^x_2,       (-1)^x_3         (6.2)
```

have product one at the same time.  Now take three independent two-sided
Bernoulli bit processes and impose (6.1) coordinatewise in time.  The
resulting four-track joining action is measurably a three-track Bernoulli
shift, hence mixing of every order.  The same-time identity (6.2) does not
produce a separated triple defect.  This refutes the inference from a
static pairwise-independent block joining to a temporal threefold failure,
even when the joining action itself is maximally mixing.

Combining this stress with (1.11) shows both prohibited substitutions:

```text
static block dependence  != separated temporal defect,
moving graph test         != fixed observable.          (6.3)
```

---

## 7. Signed/interlaced and fixedness audit

The preceding no-go statements retain the full tuple geometry.

1. **Common translations.**  Equations (1.5)--(1.7) subtract one anchor
   but never change pairwise differences.  Negative times remain negative
   when they should.
2. **Interlacing.**  The product and relative-extension proofs use only
   pairwise escape.  The Markov proof orders three auxiliary times only
   after passing to one of the six possible order-type subsequences.  A
   persistent defect survives on one such subsequence, and the three fixed
   observables are merely relabeled.  Forward Markov gaps are then positive
   and tend to infinity.
3. **Signed random powers.**  The law `q` in (4.7) is supported on all of
   `Z`, not only on nonnegative increments.  Its Fourier proof and the
   uniform concentration bound (4.12) are insensitive to target signs.
4. **No affine-shape assumption.**  Only the degenerate clock produces
   deterministic offsets, and those have the single linear form `cn`.
   Arbitrary bad rows are not silently replaced by affine rows.
5. **Fixed objects.**  The systems `S`, their measures, and `B_0,B_1,B_2`
   are fixed before `m` varies.  The moving `F_(j,m)` in (1.4), the graph
   measures in (1.10), state-dependent return sums in (5.3), and a
   tuple-dependent factor map are explicitly not accepted as fixed
   compilers.

---

## 8. Exact surviving frontier

For a least failed order `r>=4`, products and nonlinear factors of the
already-threefold-mixing base cannot lower the order.  Independent
randomization cannot do so.  A strongly stable Markov kernel cannot do so.
A relatively-three-mixing dependent extension cannot do so.  Inducing and
unrestricted skewing have no mixing guarantee from the stated hypothesis.

What survives is exactly the following data, none of which has been
constructed here:

```text
an extension pi:(Y,S)->(X,T),
S mixing,
fixed B_0,B_1,B_2 and pairwise-separated k_j(m),
limsup |integral R_(k(m))(B_0,B_1,B_2)dmu|>0,
and the fixed transfer identity (1.9) from the original r-row.          (8.1)
```

The mixing assertion together with the fixed separated triple and its
nonzero integrated remainder makes `S` mixing but not threefold mixing.
The transfer identity is the additional provenance constraint tying that
new defect to the original row.  A general construction of (8.1) would be
a genuine solution; no permitted formal operation currently supplies it.

Accordingly the sharp R-363 conclusion is a no-go plus an operator
boundary, not an arity-reduction theorem.
