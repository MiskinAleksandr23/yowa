# R-344 — Read-once term overlaps: Markov associators, factor capacity, and the zero-entropy abundance stress

## 0. Scope and verdict

Let `(X,B,mu,T)` be a standard invertible probability system and let

```text
F:X times X -> X
```

be an equivariant measured full Latin operation as in R-336.  Thus almost
every row and column is a measure-preserving mod-zero isomorphism and

```text
F(Tx,Ty)=T F(x,y).                                      (0.1)
```

For every read-once term `t` in `n` variables, write `Q_t:X^n->X`,

```text
C_t=sigma(Q_t),
Delta_t f=f o Q_t,
V_t=Delta_t L2_0(mu).                                  (0.2)
```

R-336 proves separately for every `t` that `Delta_t` is an isometric
Koopman intertwiner, `V_t` lies in the top Hoeffding sector, and
`Law(X_1,...,X_n,Q_t(X))` is a perfect all-proper-product secret-sharing
joining.  This note compares different terms.  The outcome is a sharp
negative audit of the proposed term-growth route.

1. Every pair of terms has a canonical bistochastic Markov overlap

   ```text
   K_(s,t)=Delta_s^* Delta_t,                            (0.3)
   ```

   commuting with the Koopman operator.  Independence is exactly
   `K_(s,t)=P_1`, equality of factor algebras is exactly unitarity of
   `K_(s,t)`, and a deterministic common factor exists exactly when the
   centered norm-one locus is attained.  Nonzero strict contractions form
   a genuine third case: correlated factors with trivial intersection.

2. A local associator rotation retains its equality mass inside every
   read-once context.  In particular, on an atomless state space, an
   associator which agrees on a positive-measure set can never give
   independent adjacent bracketing factors.  Nonmediality says nothing
   quantitative about this mass; an associative nonabelian group is
   already nonmedial.

3. If the state alphabet has `q` uniform points, at most
   `(q-1)^(n-1)` term factors can be pairwise independent and at most `n`
   can be jointly independent.  These are capacity upper bounds, not
   nonmediality lower bounds.  On an atomless space the Hilbert capacity is
   countably infinite and supplies no rate.

4. Most decisively, for any family of terms the algebra they generate is
   an invariant factor of `T^(times n)`.  Hence

   ```text
   h(T^(times n) on join_t C_t) <= n h(T).              (0.4)
   ```

   When `h(T)=0`, exponential term count, pairwise independence, or even
   joint generation cannot by itself imply positive KS entropy.

5. This is not merely a spectral-multiplicity warning.  There is an
   atomless mixing zero-entropy automorphism `R` isomorphic to
   `R^(times n)` for every finite `n`, and one copy of `R` contains
   countably many jointly independent, jointly generating invariant
   factors, each isomorphic to `R`.  Thus actual spatial factor abundance
   is compatible with zero entropy.

6. Two finite Bernoulli audits are sharp.  Coordinatewise multiplication
   on `S_3^Z` is nonmedial but associative, and every read-once term has the
   same nontrivial sign-product factor, so no two term factors are
   independent.  A second order-four quasigroup is nonassociative,
   nonmedial, and has no nontrivial quasigroup quotient.  Its three ternary
   term factors are pairwise correlated but have pairwise trivial
   intersections, and together they still do not generate the three-input
   algebra.

Consequently there is no dichotomy at the level of term number, pairwise
overlap, or invariant factor geometry which says “exponential independent
copies or compact quotient.”  A future theorem can still use the full
common multiplication, divisions, and all-depth operadic compatibility;
the spatial stress below deliberately does not realize a Latin operation.
The existence of a bare atomless mixing zero-entropy Latin system remains
the infinite-memory endpoint of R-298, R-327, and R-336.

---

## 1. The exact cross-term operator

Put `H=L2(mu)`, `H_0=L2_0(mu)`, and let `U f=f o T`.  On `H^(tensor n)`
write `U_n=U^(tensor n)`.  For a term `t`, R-336 gives

```text
Delta_t U=U_n Delta_t,
Delta_t H_0 subset H_0^(tensor n).                     (1.1)
```

The range of `Delta_t` is exactly `L2(C_t)`, and

```text
E_t=Delta_t Delta_t^*                                  (1.2)
```

is the orthogonal conditional-expectation projection onto that factor.

### Proposition 1.1 (term-overlap calculus)

For two read-once terms `s,t` on the same variables, define (0.3).  Then:

1. `K_(s,t)` is a unital integral-preserving positive contraction and

   ```text
   K_(s,t) U=U K_(s,t).                                (1.3)
   ```

2. For bounded `f,g`,

   ```text
   <K_(s,t)f,g>
    = integral f(Q_t(x)) conjugate(g(Q_s(x))) dmu^n(x). (1.4)
   ```

   Thus `K_(s,t)` is precisely the bistochastic channel associated with
   the joint law of `(Q_s,Q_t)`.

3. The following are equivalent:

   ```text
   C_s and C_t are independent;
   V_s is orthogonal to V_t;
   K_(s,t)|H_0=0;
   K_(s,t)=P_1.                                        (1.5)
   ```

4. The following are equivalent:

   ```text
   C_s=C_t modulo null sets;
   K_(s,t) is unitary.                                 (1.6)
   ```

   In that case there is a measure-preserving mod-zero automorphism
   `A_(s,t)` commuting with `T` such that

   ```text
   Q_t=A_(s,t) o Q_s                                  (1.7)
   ```

   almost everywhere.

5. For `f in H`,

   ```text
   Delta_t f belongs to L2(C_s)
       iff ||K_(s,t)f||_2=||f||_2.                    (1.8)
   ```

   Hence `C_s intersect C_t` is nontrivial exactly when the norm-one
   locus of `K_(s,t)` contains a nonconstant function.  In particular,
   a strict centered contraction has trivial factor intersection.

#### Proof

Composition with `Q_t` is a unital multiplication-preserving isometry.
Its adjoint is the conditional distribution operator relative to the
factor `C_t`; it is positive, unital, and integral preserving.  Their
composition gives the first Markov assertion.  Taking adjoints in (1.1)
gives

```text
Delta_s^* U_n=U Delta_s^*,                             (1.9)
```

which proves (1.3).  Formula (1.4) is the definition of the adjoint.

Independence of two countably generated factors is equivalent to the
factorization of all bounded rectangular tests.  After subtracting means,
(1.4) makes this exactly `K_(s,t)H_0=0`, proving (1.5).

If the two factors agree, their two standard factor maps differ by a
measure-space automorphism `A_(s,t)`, giving (1.7); invariance of both maps
makes `A_(s,t)` commute with `T`, and `K_(s,t)` is its Koopman unitary.
Conversely, if `K_(s,t)` is unitary, then for every `f`,

```text
||E_s Delta_t f||_2
 =||Delta_s K_(s,t)f||_2
 =||f||_2=||Delta_t f||_2.                             (1.10)
```

Equality for an orthogonal projection puts `Delta_t f` in the range of
`Delta_s`.  Thus `L2(C_t) subset L2(C_s)`; applying the same argument to
the unitary inverse gives equality.  A unital positive unitary between
standard probability algebras is a Koopman operator, proving (1.7).

Finally, `E_s Delta_t f=Delta_s K_(s,t)f`.  An orthogonal projection
preserves the norm exactly on its range, which proves (1.8).  `square`

The operator norm alone is insufficient in the atomless case.  A centered
contraction may have norm one without attaining it, so it may have no
nonzero common factor.  Even an attained norm-one locus supplies only a
common probability factor.  It does not say that this factor is stable
under `F` and its divisions, which is required for a quasigroup quotient.

---

## 2. Associator rotations and finite capacity

Let `X_1,X_2,X_3` be iid with law `mu` and put

```text
A=F(F(X_1,X_2),X_3),
B=F(X_1,F(X_2,X_3)),
delta_F=P{A!=B}.                                       (2.1)
```

Both `A` and `B` have law `mu`.  A **read-once context** `R[u;w]` is a
read-once term with one distinguished leaf replaced by a hole `u`; `w`
denotes all its other inputs.

### Lemma 2.1 (context invariance of associator equality mass)

If the variables in `w` are iid and independent of `(X_1,X_2,X_3)`, then

```text
P{R[A;w]=R[B;w]}=1-delta_F.                            (2.2)
```

Consequently:

- if `mu` is atomless and `delta_F<1`, the two context term factors are
  not independent;
- if `X` has `q` uniform points and `1-delta_F!=1/q`, they are not
  independent;
- nonassociativity gives only `delta_F>0`, not an orthogonality estimate.

#### Proof

For almost every fixed `w`, the hole section

```text
u |-> R[u;w]                                           (2.3)
```

is a composition of row and column sections of `F` along the unique path
from the hole to the root.  It is therefore a measure-preserving mod-zero
isomorphism, in particular injective modulo the relevant joint law.  Thus
`R[A;w]=R[B;w]` if and only if `A=B`, and integration over `w` proves
(2.2).  Independence on an atomless space gives zero mass to the diagonal;
on a uniform `q`-point space it gives diagonal mass `1/q`.  `square`

This lemma applies to every edge of the associahedron of bracketings.  It
does not control a long path by multiplying errors: consecutive contexts
use different joint couplings, and no Markov semigroup law for their
overlap operators follows from the Latin identities.

There is one useful finite-dimensional ledger.  Let the base measured
quasigroup have `q` uniform points.  Then

```text
dim H_0=q-1,
dim H_0^(tensor n)=(q-1)^n.                            (2.4)
```

### Proposition 2.2 (finite term-factor capacity)

Let `E` be a collection of read-once terms in `n` variables.

1. If the factors `(C_t)_(t in E)` are pairwise independent, then

   ```text
   |E| <= (q-1)^(n-1).                                 (2.5)
   ```

2. If they are jointly independent, then

   ```text
   |E| <= n.                                           (2.6)
   ```

#### Proof

In the first case the `(q-1)`-dimensional spaces `V_t` are mutually
orthogonal inside the top sector of dimension `(q-1)^n`, proving (2.5).
In the second case the uniform `q`-valued outputs `(Q_t)_(t in E)` are
jointly independent deterministic functions of `n` uniform `q`-valued
inputs.  Therefore

```text
|E| log q=H((Q_t)_(t in E)) <= H(X_1,...,X_n)=n log q. (2.7)
```

This proves (2.6).  `square`

There are `C_(n-1)` bracketings of a fixed ordered leaf word and
`n! C_(n-1)` planar labelled terms syntactically, before identities are
imposed.  Proposition 2.2 only limits an orthogonal or independent
subfamily.  It supplies no lower bound from nonmediality.  When `X` is
atomless, `H_0^(tensor n)` is infinite-dimensional separable and can
contain countably many orthogonal copies of `H_0`; there is no analogous
finite Hilbert capacity.

---

## 3. Why term proliferation cannot create KS entropy

For any collection `E` of terms in `n` variables, put

```text
G_E=join_(t in E) C_t subset B^(tensor n).             (3.1)
```

Every `C_t` is invariant under `T^(times n)` by (0.1), so `G_E` is an
invariant factor.

### Theorem 3.1 (term-algebra entropy ceiling)

For every finite or countable family `E`,

```text
h(T^(times n) on G_E) <= h(T^(times n))=n h(T).        (3.2)
```

In particular, if `h(T)=0`, the algebra generated by all read-once terms
in `n` variables has zero entropy, regardless of how many of its term
factors are distinct, pairwise independent, orthogonal, or jointly
generating.

#### Proof

Entropy decreases under factors and is additive for finite Cartesian
products.  The syntactic term family is finite for fixed `n`; the
countable formulation follows by increasing finite joins.  `square`

The order of limits matters.  Even if `|E_n|` grows exponentially with
`n`, KS entropy first takes a long physical-time block limit in the one
fixed system `T^(times n)`.  Varying `n` afterwards does not turn

```text
0=h(T^(times n) on G_(E_n))
```

into a positive rate for `T`.  Large one-time Shannon entropy of a join of
partitions is likewise unrelated to positive physical-time entropy.

The following stress is spatial, not merely representation theoretic.

### Theorem 3.2 (mixing zero-entropy spatial abundance)

There is a nontrivial atomless mixing zero-entropy automorphism `R` with
the following properties.

1. `R^(times n)` is isomorphic to `R` for every finite `n>=1`.
2. The probability algebra of `R` contains countably many invariant factor
   algebras `(D_j)_(j>=1)` which are jointly independent, each factor
   action is isomorphic to `R`, and

   ```text
   join_(j>=1) D_j=B_R.                                (3.3)
   ```

Hence every `R^(times n)` contains more than `exp(cn)` jointly independent
copies of `R` for every fixed `c>0`, while all of them and their join have
zero KS entropy.

#### Proof

Let `S` be any nontrivial atomless mixing zero-entropy automorphism.  For a
fully internal choice one may take the Gaussian automorphism constructed
in R-341 from a singular Rajchman spectral measure.  Put

```text
R=product_(k in N) S.                                  (3.4)
```

Cylinder functions are dense, and every finite product of `S` is mixing,
so `R` is mixing.  It is the inverse limit of its first `m` coordinate
products, each of entropy `m h(S)=0`; hence `h(R)=0`.  It is atomless.

A bijection `N times {1,...,n}->N` reindexes coordinates and conjugates
`R^(times n)` to `R`.  Finally partition `N` into countably many infinite
sets `J_1,J_2,...` and let `D_j` be the algebra generated by the
`S`-coordinates indexed by `J_j`.  Product measure makes these algebras
jointly independent, each restriction is a countable product of `S` and
therefore isomorphic to `R`, and their join is the full algebra.  `square`

This theorem rules out every argument based only on the number,
independence, invariance, isomorphism type, or generation properties of the
term factors.  It does **not** realize them as top-Hoeffding perfect-secret
outputs of one common operation.  A successful Latin proof must use that
missing multiplication/division compatibility, not call Theorem 3.2 a
Latin counterexample.

---

## 4. Two exact finite Bernoulli audits

### 4.1 Associative nonmedial collapse

Let `G=S_3` with uniform measure and use group multiplication as the Latin
operation.  On

```text
X=G^Z,             T=shift,
F(x,y)_k=x_k y_k,                                    (4.1)
```

the shift is Bernoulli, mixing, and has entropy `log 6`.  The operation is
associative.  It is not medial: if `b,c` do not commute, then at
`(a,b,c,d)=(e,b,c,e)`,

```text
(ab)(cd)=bc != cb=(ac)(bd).                           (4.2)
```

Every bracketing of a fixed leaf order is exactly the same term.  More is
true.  Let `sgn:S_3->Z/2Z` be the abelianization.  For every read-once term,
including every permutation of its leaves,

```text
sgn(Q_t(x_1,...,x_n))=sum_i sgn(x_i) mod 2.            (4.3)
```

The right side is a nontrivial common factor of every `C_t`.  Therefore no
two term factors are independent.  Nonmediality alone does not force even
two orthogonal term copies, let alone exponentially many.  This example
does lie in the associative compact branch; it also shows that
associativity and mediality must not be conflated.

### 4.2 A quotient-simple correlated middle case

Let `A=Z/4Z` and let `rho` be the permutation fixing `0,1` and interchanging
`2,3`.  Define

```text
q(x,y)=rho(x+y mod 4).                                  (4.4)
```

Its table is

```text
0 1 3 2
1 3 2 0
3 2 0 1
2 0 1 3.                                               (4.5)
```

Every row and column is a permutation, so `q` is a commutative quasigroup.
It is nonassociative and nonmedial, with witnesses

```text
q(q(0,0),2)=3 !=2=q(0,q(0,2)),
q(q(0,0),q(1,1))=2 !=3=q(q(0,1),q(0,1)).              (4.6)
```

For iid uniform `x,y,z`, put

```text
L=q(q(x,y),z),             R=q(x,q(y,z)).              (4.7)
```

Direct enumeration of the 64 triples gives the joint count matrix, with
rows indexed by `L` and columns by `R`,

```text
C=
  6 4 4 2
  4 6 2 4
  4 2 6 4
  2 4 4 6.                                             (4.8)
```

Every row and column sums to `16`, as required by the Latin property.  The
pair is not independent, since independence would put `4` in every cell.
Its mutual information is

```text
I(L;R)=(3/8)log(3/2)+(1/8)log(1/2)>0.                  (4.9)
```

On centered `L2(A)`, the conditional channel `C/16` has singular values

```text
1/4, 1/4, 0.                                           (4.10)
```

Thus the two term algebras are correlated but have trivial intersection.
Because `q` is commutative, the planar labelled syntax reduces to exactly
three ternary term functions, according to which unordered pair is combined
first.  Relabelling `x,y,z` shows that every pair has the same matrix
(4.8).  Hence all three ternary term factors are pairwise correlated and
have pairwise trivial intersections.

The quasigroup has no nontrivial proper quotient.  Indeed, the fibers of a
homomorphism between finite quasigroups all have equal size: a lifted left
translation bijects any fiber with any other fiber.  A nontrivial proper
quotient of a four-point quasigroup would therefore have two points.  Up
to isomorphism the two-point quasigroup is unique, and it is associative.
Such a quotient `pi` would
give

```text
pi(L)=pi(R)                                             (4.11)
```

for every triple.  But every entry of (4.8) is positive, so for every
`a,b in A` there is a triple with `(L,R)=(a,b)`.  Equation (4.11) would
force `pi(a)=pi(b)` for all `a,b`, contradicting nontriviality.

There is also no hidden generation at arity three.  For the three terms
`L_1,L_2,L_3`, the map

```text
(x,y,z) |->(L_1,L_2,L_3)                               (4.12)
```

has `46` image points: `30` fibers have size one, `14` have size two, and
`2` have size three.  These counts sum to `64`.  Thus the join of all
ternary term algebras is a strict proper subalgebra of the input algebra.

Lift (4.4) coordinatewise to the four-symbol Bernoulli shift.  Each term
factor is again the uniform four-symbol Bernoulli shift.  The two-factor
conditional operator is the two-sided tensor product of the channel in
(4.10).  On every centered cylinder function it has norm at most `1/4`;
cylinder density gives the same bound on the full process `L2_0`.  Hence
the complete process factor algebras still have trivial intersection, while
their time-zero symbols retain the nonzero correlation (4.9).  The joint
three-term factor is Bernoulli on the `46` points in (4.12) with entropy

```text
log 64-(7/16)log 2-(3/32)log 3,                         (4.13)
```

strictly below the input entropy `log 64`.

This is an atomless full-process Latin example: `A^Z` with Bernoulli measure
has no atoms.  It has positive entropy `log 4`, because its time-zero map is
an exact finite coordinatewise quasigroup quotient.  It is not a
zero-entropy counterexample.  Its role is algebraic: even a simple
nonassociative nonmedial quasigroup has a strict-contraction associator,
neither independent nor carrying a deterministic common quotient.

---

## 5. The atomless infinite-memory boundary

R-336 proves that a nontrivial finite coordinatewise quasigroup quotient of
a mixing system has entropy at least `log 2`.  The atomic version adds no
escape.  Suppose a quotient law `nu` is supported on a countable
quasigroup.  Conditional output independence says that every left
translation indexed by `supp(nu)` preserves `nu`.  Moreover, for
`b,c in supp(nu)`, independence of the input and output gives positive
mass to `(b,c)`; division then shows that the unique `a` with `q(a,b)=c`
also lies in `supp(nu)`.  Thus these measure-preserving translations act
transitively on the support, so all atoms have equal mass.  A countably
infinite probability law cannot have equal positive atom masses; the
support is finite.  Hence a mixing zero-entropy candidate has no
nontrivial countable atomic coordinatewise Latin quotient either.

The finite audits therefore cannot simply be pasted into the zero-entropy
case.  In any symbolic realization of a surviving operation, its
time-zero output and its divisions must have unbounded memory at finer and
finer resolutions, exactly as in R-298.  Comparing exponentially many
terms worsens the quantifier order: finite-window approximation of each
fixed term does not provide one common same-scale finite quasigroup law,
and a union bound over a growing term family has no uniform error budget.

The overlap calculus isolates three further invalid shortcuts.

1. `K_(s,t)|H_0` nonzero does not give a common factor; the order-four
   channel is an exact strict-contraction example.
2. A common factor obtained from the norm-one locus need not be a
   congruence factor for `F`.  Stability under all substitutions and
   divisions must be proved.
3. Even an exponential family of genuinely independent invariant copies
   cannot yield entropy by counting, by Theorems 3.1 and 3.2.

An actual closure of the bare endpoint would require a stronger spatial
statement, for example:

```text
all-depth term/division compatibility
   => one nontrivial exact finite or compact algebraic quotient,

or

all-depth term/division compatibility plus graph origin
   => the coordinatewise medial identity.              (5.1)
```

The second implication is available under R-336's extra homogeneous
off-diagonal graph-origin hypothesis.  The first is not proved for a bare
atomless infinite-memory Latin operation.  Term growth and associator
overlap alone do not supply it.

---

## 6. Audit ledger

1. Every term is read-once.  Repeated variables can destroy the
   measure-preserving-section argument.
2. `K_(s,t)` is a spatial Markov operator, not only a spectral
   intertwiner.  No entropy conclusion is inferred from its multiplicity.
3. Pairwise independence, joint independence, orthogonality, equality of
   factors, and trivial intersection are kept distinct.
4. Norm one without an attained centered vector is not called a common
   factor.
5. Lemma 2.1 transports only equality mass through a common injective
   context; it does not assert a composition law for overlap channels.
6. Proposition 2.2 is a finite-alphabet upper bound.  It is not applied to
   an atomless candidate.
7. Theorem 3.1 uses entropy monotonicity in the correct direction.  It
   proves that factor proliferation inside a zero-entropy Cartesian power
   remains zero entropy.
8. Theorem 3.2 is an actual probability-algebra stress, stronger than a
   spectral-multiplicity example, but it is explicitly not supplied with
   a Latin operation or top-Hoeffding privacy relative to prescribed input
   factors.
9. Both finite coordinatewise examples are Bernoulli and have positive
   entropy.  Neither is called a zero-entropy counterexample.
10. The order-four count matrix has full support, so the quotient-simplicity
    argument does not infer simplicity merely from nonmediality.
11. A compact associative or medial quotient would close the candidate by
    the compact-group results of R-128/R-336 only after such a quotient is
    actually constructed.
12. No claim is made that every distant pair of order-four terms remains
    correlated at all arities; the complete claim is the exact ternary
    audit.  It is enough to refute a local associator dichotomy, not a
    hypothetical new all-depth rigidity theorem.

Status: completed for the term-overlap calculus, entropy ceiling, spatial
factor-abundance stress, and finite ternary audits.  The bare mixing
zero-entropy Latin existence problem remains unresolved.
