# R-068: profinite coboundary cosets and the moving-potential barrier

## 0. Verdict

Tail congruence of finite Laurent shapes has a clean exact formulation.  If

```text
Lambda=F_2[u,u^(-1)]
```

and `(p_i)` is any sequence in `Lambda`, then, after thinning, there are
positive integers

```text
K_1 | K_2 | ... ,                 K_j -> infinity,       (0.1)
```

and canonical residues `R_j` such that

```text
p_i=R_j+(1+u^(K_j))Q_(i,j)          for every i>=j.       (0.2)
```

For one fixed sign `G`, write `X_p` for the orbit-lamp character encoded by
`p`.  Then every tail row lies in one exact multiplicative coboundary coset,

```text
X_(p_i)=X_(R_j) H_(i,j) U^(K_j)H_(i,j),                 (0.3)
H_(i,j)=X_(Q_(i,j)).
```

Every even product of tail rows is an honest `K_j`-coboundary.  These
representations are coherent across moduli.  If `K|L=mK`, the coarser
potential is a finite orbit norm of the finer potential, up to the fixed
residue correction:

```text
H_(i,K)=b_(K,L) product_(a=0)^(m-1) U^(aK)H_(i,L).      (0.4)
```

The correction itself obeys an exact cocycle identity over chains of
divisors.  This is the strongest cross-modulus identity in this branch.

The identity does **not** provide one common potential.  It is triangular:
`H_(i,j)` is defined for `i>=j`, and both the row and its potential must move
when `j->infinity`.  A nonzero weak-star row component `p` therefore gives
only the following conclusion.  For every even `2l`, `p^(2l)` is a
weak-star limit of signs which, at stage `j`, are simultaneously exact
coboundaries for `K_1,...,K_j`, with all transfer functions satisfying
(0.4).  No fixed function survives all moduli.

This conclusion has no compactness consequence by itself.  On every
aperiodic system, fixed-`K` sign coboundaries are dense in all signs in
measure by a Rokhlin-tower recursion.  More strongly, if
`K_1|...|K_j=L`, the `L`-coboundaries form an `L^1`-dense family of signs
which are simultaneously `K_a`-coboundaries for every `a<=j`, with exactly
the same norm compatibility as (0.4).

There is an explicit audit inside a Bernoulli mixing transformation.  For
any centered `p` in the real unit ball, in particular `p=rho G` with
`0<rho<1`, one can choose signs

```text
V_i=H_i U^(K_i)H_i  -> p weak-star.                     (0.5)
```

Each `V_i`, for every `j<=i`, is exactly a `K_j`-coboundary with compatible
potentials.  Thus it has all the coboundary, pair, cube, cross-modulus, and
common-weak-component consequences proved here, while the ambient Bernoulli
system has no nontrivial compact or rigid factor.  The audit does not make
`V_i` a fixed-arity Laurent row of translates of one `G`; that is precisely
the remaining graph-origin information.

Consequently the route is blocked.  A successful next lemma must use, in an
essential way, that every row is a bounded-cardinality product of separated
translates of one fixed sign and that the compatible potentials are the
specific long path products obtained from its endpoints.  Any lemma using
only weak convergence plus compatible coboundary divisibility is false even
for a Bernoulli shift.

## 1. Laurent residues, including negative exponents

Put

```text
Lambda=F_2[u,u^(-1)],              I_K=(1+u^K)Lambda.    (1.1)
```

The quotient `Lambda/I_K` has `2^K` elements.  Since `u^K=1` in the
quotient, every class has a unique representative

```text
R=sum_(a=0)^(K-1) epsilon_a u^a.                        (1.2)
```

For a Laurent polynomial, `epsilon_a` is the parity of the number of
exponents congruent to `a mod K`.  This definition already handles negative
exponents: `u^n=u^[n]_K mod I_K`, where `[n]_K` is the Euclidean residue in
`{0,...,K-1}`.

If `K|L`, then

```text
1+u^L=(1+u^K)A_(K,L),
A_(K,L)=1+u^K+...+u^(L-K),                              (1.3)
```

so `I_L subset I_K`.  Fix any divisibility chain tending to infinity, for
example `K_j=j!`.  Successively pigeonhole the sequence `(p_i)` in the
finite quotients `Lambda/I_(K_j)`, and then take the diagonal subsequence.
After relabelling, there are residues `R_j` such that

```text
p_i=R_j mod I_(K_j)                 whenever i>=j.       (1.4)
```

Because `Lambda` is an integral domain, the quotient in

```text
p_i=R_j+(1+u^(K_j))Q_(i,j)                            (1.5)
```

is unique once the canonical residue is fixed.  The residues themselves
are compatible:

```text
R_l=R_j mod I_(K_j)                  for j<=l.           (1.6)
```

For explicit paths, if `b=a+tK`, then

```text
(u^a+u^b)/(1+u^K)
 =sum_(s=0)^(t-1)u^(a+sK)             if t>0,
 =sum_(s=t)^(-1)u^(a+sK)              if t<0.            (1.7)
```

Thus a quotient may run through negative powers and may have arbitrarily
large support even when `p_i` has a uniformly bounded number of monomials.
No normalization to nonnegative times makes the quotient radius uniform.

For fixed-arity row shapes

```text
p_i=sum_(a=1)^d u^(n_a(i)),                            (1.8)
```

(1.4) says that the parity multiset of endpoint residues stabilizes at
every fixed modulus.  One may also label endpoints after further finite
permutation thinnings, but the polynomial statement is stronger and avoids
choices when two endpoint residues cancel.

## 2. The orbit-lamp homomorphism

Let `T` be invertible and probability preserving, use `Uf=f o T`, and let

```text
G:X->{-1,1}.
```

For `q=sum_n epsilon_n u^n in Lambda`, define

```text
X_q=product_(n:epsilon_n=1) U^nG.                       (2.1)
```

All products are finite.  The sign relation `G^2=1` gives the exact ledger

```text
X_0=1,
X_(q+q')=X_qX_(q'),
X_(u^a q)=U^aX_q                                      (2.2)
```

for every integer `a`, positive or negative.

For a sign `h`, abbreviate its multiplicative `K`-derivative by

```text
delta_K h=h U^K h.                                     (2.3)
```

Then

```text
X_((1+u^K)q)=delta_K X_q.                              (2.4)
```

Apply this to (1.5), and set

```text
V_i=X_(p_i),       a_j=X_(R_j),       h_(i,j)=X_(Q_(i,j)).
```

For every `i>=j`,

```text
V_i=a_j delta_(K_j)h_(i,j).                            (2.5)
```

This is an exact equality of functions, not merely an equality of moments.
It is the row-coset identity.

## 3. Pair, even-row, and orbit-cube identities

Let `I` be a finite multiset of tail indices, all at least `j`, and put

```text
h_(I,j)=product_(i in I)h_(i,j).
```

Multiplying (2.5) and using signs gives

```text
product_(i in I)V_i
 =a_j^|I| delta_(K_j)h_(I,j).                           (3.1)
```

Thus:

* every odd row product remains in the same residue coset;
* every even row product is an honest `K_j`-coboundary.

In particular, for two rows,

```text
V_iV_l=delta_(K_j)(h_(i,j)h_(l,j))                     (3.2)
```

At one fixed modulus this is itself a complete affine-cocycle ledger.  Put

```text
D_(i,l;j)=Q_(i,j)+Q_(l,j),
z_(i,l;j)=X_(D_(i,l;j))=h_(i,j)h_(l,j).                (3.3)
```

Then

```text
p_i+p_l=(1+u^(K_j))D_(i,l;j),
D_(i,l;j)+D_(l,m;j)=D_(i,m;j),
z_(i,l;j)z_(l,m;j)=z_(i,m;j).                          (3.4)
```

In particular, the sum of the `D` labels around every finite row-index
cycle is zero, and the product of their sign potentials is one.  Choosing
one actual base row `b>=j` gives the equivalent affine-coset form

```text
V_i=V_b delta_(K_j)z_(i,b;j).                          (3.5)
```

Thus there is one vertex-potential family for all pairs at a *fixed* level.
What fails later is a single potential family independent of the modulus.

For any `s>=1` and any `2^s` tail indices,

```text
product_(epsilon in {0,1}^s)V_(i_epsilon)
 =delta_(K_j) product_epsilon h_(i_epsilon,j).          (3.6)
```

The latter is the even-row cube identity; it uses no independence or
limiting argument.

There is also an exact orbit-cube ledger.  Multiplicative derivatives
commute, and

```text
delta_(L_1)...delta_(L_s)h
 =product_(epsilon in {0,1}^s)
    U^(sum_a epsilon_a L_a)h.                           (3.7)
```

Consequently a time derivative of the pair (3.2) is the parallelogram

```text
delta_L(V_iV_l)
 =delta_(K_j)delta_L(h_(i,j)h_(l,j)).                   (3.8)
```

These cube formulas are useful bookkeeping, but they do not turn a moving
potential into a fixed test for mixing.

## 4. Exact cross-modulus factorization

Fix two levels with `K|L=mK`.  To reduce subscripts, write their canonical
residues as `R_K,R_L`.  By (1.6), define

```text
B_(K,L)=(R_K+R_L)/(1+u^K),
A_(K,L)=(1+u^L)/(1+u^K)
       =sum_(a=0)^(m-1)u^(aK).                          (4.1)
```

Comparing the two representations of `p_i` gives

```text
Q_(i,K)=B_(K,L)+A_(K,L)Q_(i,L).                        (4.2)
```

Introduce the finite orbit norm

```text
N_(K,L)h=product_(a=0)^(m-1)U^(aK)h                   (4.3)
```

and `b_(K,L)=X_(B_(K,L))`.  Equations (2.2) and (4.2)
become

```text
h_(i,K)=b_(K,L)N_(K,L)h_(i,L),                         (4.4)
a_L=a_K delta_K b_(K,L).                               (4.5)
```

The basic telescoping identity is

```text
delta_K N_(K,L)h=delta_L h.                            (4.6)
```

Indeed every interior translate occurs twice.  Combining (4.4)--(4.6)
recovers the same row at the two levels:

```text
a_K delta_K h_(i,K)
 =a_K delta_K b_(K,L) delta_L h_(i,L)
 =a_L delta_L h_(i,L).                                 (4.7)
```

For an arbitrary row set `I`,

```text
h_(I,K)=b_(K,L)^|I| N_(K,L)h_(I,L).                    (4.8)
```

For even `|I|`, the residue correction cancels and one has the especially
clean cross-modulus factorization

```text
h_(I,K)=N_(K,L)h_(I,L),
delta_K h_(I,K)=delta_L h_(I,L)=product_(i in I)V_i.    (4.9)
```

The data are functorial over longer chains.  If `K|L|M`, then

```text
A_(K,M)=A_(K,L)A_(L,M),
B_(K,M)=B_(K,L)+A_(K,L)B_(L,M),                        (4.10)
N_(K,M)=N_(K,L)N_(L,M).                                (4.11)
```

Here composition in (4.11) means applying the indicated orbit-norm
operators.  On signs, (4.10) reads

```text
b_(K,M)=b_(K,L)N_(K,L)b_(L,M).                         (4.12)
```

Equations (4.4), (4.9), and (4.12) are the full exact cross-modulus
consistency law.  There is no omitted scalar phase.

## 5. Why this is not one common potential

The quantifiers in the construction are

```text
for every j, for every i>=j, there exists h_(i,j).      (5.1)
```

They are not

```text
there exists h such that for every j ... .             (5.2)
```

For a fixed row `p_i`, only the finitely many levels `j<=i` are supplied by
the diagonal tail extraction.  Sending the modulus to infinity therefore
forces the row index to move.  Conversely, fixing a modulus and sending the
row index to infinity leaves the potential free to move through an
unbounded family.

At each finite depth there is a finest potential, and all coarser potentials
are its orbit norms.  There is no terminal finest potential at infinite
depth.  The orbit norm in (4.3) has `L/K` factors; this arity can grow without
bound.  Even choosing `K_(j+1)=2K_j` only trades growing adjacent arity for
unbounded iteration depth.

In ultrapower language, the distinction is transparent.  For a
nonprincipal ultrafilter and fixed `j`, the triangular family
`(h_(i,j))_(i>=j)` defines a sign `h_j` in the `L^infinity` ultrapower, and
the row sequence defines `v` with

```text
v=a_j delta_(K_j)h_j                 for every fixed j. (5.3)
```

The weak-star limit `p` is only the base weak expectation of `v`.  That
expectation is not multiplicative, so (5.3) does not make `p` a base
coboundary.  Compatible divisibility in an ultrapower is not a compact or
rigid factor of the original system.

## 6. The strongest weak-limit consequence

Assume now that the row signs have a common weak-star component,

```text
V_i -> p weak-star in L^infinity,       |p|<=1.          (6.1)
```

For every fixed `k`, fixed `a in L^1`, and every nested order of distinct
indices,

```text
lim_(i_1)...lim_(i_k)
 integral a V_(i_1)...V_(i_k)
 =integral a p^k.                                      (6.2)
```

This follows by repeated use of weak-star continuity of multiplication by
a fixed bounded function.

Choose a countable dense family in `L^1`.  A standard diagonal selection in
(6.2) gives the following precise statement.

**Proposition 6.1 (nested-coboundary weak-limit lemma).**  For every fixed
`k`, there are `k`-tuples of distinct indices

```text
i_1(j),...,i_k(j)>=j
```

such that

```text
C_j^(k)=product_(t=1)^k V_(i_t(j)) ->p^k weak-star.     (6.3)
```

If `k` is even, then for every `a<=j`, `C_j^(k)` is simultaneously an exact
`K_a`-coboundary:

```text
C_j^(k)=delta_(K_a)H_(j,a),                            (6.4)
```

and the potentials `H_(j,a)` satisfy (4.9) across all divisors among
`K_1,...,K_j`.  If `k` is odd, the same statement holds in the compatible
residue cosets (3.1).

In the bad homogeneous-row setting, the normal-cluster lemma gives in
addition

```text
integral p=0,
integral Gp=rho!=0,
E(p|sigma(G))=rho G,
integral p^2>=|rho|^2.                                 (6.5)
```

Thus `p^(2l)` is a nonzero positive base function obtained as a weak-star
limit of increasingly divisible, compatibly represented sign
coboundaries.  Proposition 6.1 is the strongest genuine synthesis of the
profinite shape identities and the off-diagonal normal cluster.

It still supplies neither strong convergence nor precompactness of any
potential.  Weak-star multiplication is used only in the nested, two-index
way in (6.2); it cannot identify the one-index sign square `V_i^2=1` with
`p^2`.

## 7. Fixed-modulus coboundaries are approximately dense

The following elementary fact blocks a compactness inference from (6.4).

**Lemma 7.1 (Rokhlin density).**  Let `S` be an aperiodic invertible
probability automorphism.  For every sign `F`, every `epsilon>0`, there is a
sign `H` such that

```text
mu({F!=H(H o S)})<epsilon.                              (7.1)
```

**Proof.**  Take a Rokhlin tower

```text
B,SB,...,S^N B
```

whose union has measure above `1-eta`.  Define `H=1` on `B`, and recursively
on the tower by

```text
H(S^(a+1)x)=F(S^a x)H(S^a x),          0<=a<N.          (7.2)
```

Then `H(H o S)=F` on the first `N` levels.  The possible error is contained
in the complement of the tower and its top level, of measure at most

```text
eta+mu(B)<=eta+1/(N+1).                                (7.3)
```

Choose `eta` small and `N` large.  QED.

Taking `S=T^K` proves that, for every fixed nonzero `K` in an aperiodic
system, the exact sign coboundaries `delta_KH` are dense in all signs in
measure and in `L^1`.  The statement is approximation, not exact
cohomological surjectivity.  For example, the constant sign `-1` cannot be
an exact `T^K`-coboundary in a mixing system, since it would give an
eigenfunction of `T^K` with eigenvalue `-1`; nevertheless it is approximable
by Lemma 7.1.

The simultaneous version exactly matches the cross-modulus ledger.

**Corollary 7.2 (simultaneous divisor density).**  Suppose

```text
K_1|...|K_j=L.
```

For every sign `F` and every `epsilon>0`, there is a sign

```text
C=delta_LH
```

within `epsilon` of `F` in measure.  For every `a<=j`, put

```text
H_a=N_(K_a,L)H.
```

Then, exactly,

```text
C=delta_(K_a)H_a                                      (7.4)
```

for all `a<=j`, and the family `(H_a)` obeys all norm-composition identities
(4.9)--(4.11).

On a standard nonatomic probability space, signs are weak-star dense in the
real unit ball of `L^infinity`: approximate a target by its conditional
expectations on growing finite partitions and split every nonatomic atom
in the required proportion.  Combining this fact with Corollary 7.2 shows:

```text
every real q with |q|<=1 is a weak-star limit of signs C_j
which at stage j are compatibly K_1,...,K_j-coboundaries. (7.5)
```

In particular, the positivity and nonvanishing of `q=p^2` impose no extra
restriction at this level.

## 8. A mixing adversary with a prescribed common weak component

The density argument can be realized in one fixed mixing system while also
matching the normal-cluster data.

Let `T` be the two-sided Bernoulli shift on

```text
Omega=({-1,1} x [0,1])^Z,
```

write the coordinates as `(xi_n,z_n)`, and put `G=xi_0`.  Fix
`0<rho<1` and

```text
p=rho G.                                                (8.1)
```

Choose `M_i->infinity` and define a sign

```text
F_i=+1 if z_(M_i)<=(1+rho G)/2,
    =-1 otherwise.                                     (8.2)
```

For every fixed cylinder test, `z_(M_i)` is eventually a fresh independent
randomizer, and hence

```text
F_i ->rho G=p weak-star.                               (8.3)
```

For each `i`, apply Lemma 7.1 to `S=T^(K_i)` and `F_i`, with error tending
to zero.  Obtain a sign `H_i` and set

```text
V_i=delta_(K_i)H_i=H_iU^(K_i)H_i,
||V_i-F_i||_1->0.                                      (8.4)
```

Then

```text
V_i ->p weak-star,
integral V_i->0,
integral GV_i->rho,
E(p|sigma(G))=rho G,
integral p^2=rho^2.                                    (8.5)
```

For every `j<=i`, define

```text
H_(i,j)=N_(K_j,K_i)H_i.                                (8.6)
```

Telescoping gives the exact identities

```text
V_i=delta_(K_j)H_(i,j),                                (8.7)
H_(i,j)=N_(K_j,K_l)H_(i,l)             (j<=l<=i).      (8.8)
```

Thus this one sequence realizes the zero-residue functional version of all
exact pair and cube identities from Section 3, every cross-modulus identity
from Section 4, and the nonzero weak component and nested powers from
Section 6.

The Bernoulli shift has no nontrivial compact factor: every factor of a
mixing system is mixing, while a nontrivial compact ergodic factor has
nonconstant discrete spectrum.  It has no nontrivial rigid factor either,
since rigidity and mixing along the same subsequence force every centered
vector in that factor to have zero norm.

This is therefore a direct counterexample to the proposed implication

```text
common nonzero weak component
 + arbitrarily deep compatible coboundary divisibility
 ==> a compact or rigid factor of the base system.      (8.9)
```

The exact missing property is important: the `V_i` in (8.4) are arbitrary
measurable sign coboundaries.  They are not asserted to be Laurent
characters

```text
V_i=product_(a=1)^d U^(n_a(i))G                       (8.10)
```

of one fixed sign, with fixed `d` and pairwise escaping endpoints.  Hence
the construction is an analytic adversary to the proposed intermediate
lemma, not a counterexample to multiple mixing.

### 8.1 A shape-faithful nonmixing audit

The stationary affine sign process from the homogeneous-moment audit gives
the complementary test: it retains the exact finite Laurent origin but
fails mixing.

Let `(a,b)` be Haar on `T^2`, let `(u_n)` be iid uniform on `[0,1]`, and set

```text
T(a,b,u)=(a,b+a,shift(u)),
h(t)=(cos(2 pi t)+cos(4 pi t))/2,
G=+1 if u_0<=(1+h(b))/2,
  =-1 otherwise.                                       (8.11)
```

At distinct times, conditioning on `(a,b)` and using the fresh threshold
coordinates replaces each `G_n` by `h(b+na)`.  Choose

```text
N_i=q 3^i,                  K_j=q 3^j,
p_i=u^(N_i)+u^(2N_i),       V_i=X_(p_i)=G_(N_i)G_(2N_i).
                                                               (8.12)
```

For every `i>=j`, `K_j|N_i`, so

```text
p_i=0 mod (1+u^(K_j)).                                (8.13)
```

Thus these genuine two-endpoint Laurent rows satisfy all zero-coset and
cross-modulus identities above.  A direct Fourier calculation gives

```text
V_i ->p_0=(1/8)cos(2 pi b) weak-star,                  (8.14)
integral G V_i=1/32.                                   (8.15)
```

Indeed, in

```text
h(b+Na)h(b+2Na),
```

all Fourier modes escape with `N` except the two solutions
`(k,l)=(2,-1),(-2,1)` of `k+2l=0`, leaving (8.14).
The full row shape `1+u^N+u^(2N)` therefore has the persistent separated
triple moment `1/32`.

This is not a mixing counterexample: the coordinate `a` is invariant.  It
shows that the entire finite-shape/profinite ledger is compatible with a
nonzero common weak component when an explicit rigid factor is present.
Together with Section 8, it separates the two possible overclaims:

* finite Laurent provenance without mixing does not kill the component;
* mixing plus abstract compatible coboundaries does not force a compact
  factor.

What remains is exactly their conjunction.

## 9. What precompactness would give, and why it is unavailable

There is a useful sharp test for any attempted repair.

**Lemma 9.1 (conditional precompactness test).**  Let `T` be mixing,
`L_i->infinity`, and let `H_i` be signs which have an `L^2`-precompact
subsequence.  If

```text
H_iU^(L_i)H_i ->q weak-star                            (9.1)
```

and `q>=0`, then along a further subsequence `q` is either `0` or `1`.

**Proof.**  Take `H_i->H` strongly in `L^2`; then `H` is a sign.  Mixing,
tested after the strong approximation, gives

```text
H_iU^(L_i)H_i ->(integral H)H weakly.                  (9.2)
```

Write `m=integral H`.  If `m=0`, the limit is zero.  If `mH>=0` and
`m!=0`, the sign `H` is constant with the sign of `m`; hence `|m|=1` and
the limit is one.  QED.

Thus precompactness of the finest transfer functions would strongly
constrain the positive limit `p^2`.  But neither tail congruence nor
off-diagonal weak convergence yields this precompactness.  In the Laurent
ledger, a quotient `Q_(i,j)` is a union of geometric paths whose lengths
can grow arbitrarily faster than `K_j`; the associated `h_(i,j)` is a
moving product of unbounded arity.  The Bernoulli/Rokhlin construction in
Section 8 shows that no abstract compactness theorem for compatible
potentials can hold.

## 10. Quantifier and objection audit

1. **Fixed `K`, moving function.**  Mixing says nothing about
   `integral H_iU^KH_i` when `K` is fixed and `H_i` moves.  Lemma 7.1 shows
   that the possible derivatives are dense among all signs.

2. **Moving `K`, fixed function.**  If `H` is fixed and `K->infinity`,
   mixing does control `HU^KH`; for example it converges weakly to
   `(integral H)H`.  No potential in (4.4) is fixed in this limit.

3. **Moving `K` and moving function.**  This is the actual situation.
   Section 8 realizes arbitrary prescribed weak components in it.

4. **Triangular versus rectangular coherence.**  One cannot freeze `i` and
   use all `K_j`; the relation exists only for `j<=i`.  Diagonalizing to
   deeper moduli changes the row whose weak behavior is being tested.

5. **Bounded endpoint count is not bounded quotient count.**  A pair of
   fixed-arity shapes has at most `2d` endpoints, but division by
   `1+u^K` fills paths between them.  Their lengths, and hence the number of
   factors in the potential, are unbounded.

6. **Negative exponents.**  Euclidean residues and (1.7) handle them
   exactly.  Also

   ```text
   delta_(-K)H=U^(-K)(delta_KH),                         (10.1)
   ```

   so the tower-density obstruction is symmetric in time.

7. **Adjacent ratios.**  Taking `K_(j+1)=2K_j` makes every adjacent orbit
   norm have only two factors, but the number of iterated levels tends to
   infinity.  Corollary 7.2 and the mixing adversary remain valid for this
   chain.

8. **A compact factor in an ultrapower is not enough.**  The coherent
   potentials naturally define ultrapower objects.  Mixing is not uniform
   over moving vectors, so such an object need not descend to the base.
   Section 8 supplies the concrete audit.

9. **The residue coset is not extra randomness.**  Across `K|L` it changes
   by the fixed coboundary (4.5), and in every even row product it cancels.
   There is no phase inconsistency left to exploit.

10. **Ordinary limits.**  Proposition 6.1 uses a diagonal selection from
    genuine nested ordinary limits and a countable `L^1` test family; no
    interchange of a simultaneous double limit is assumed.

## 11. Exact frontier and gap strength

The new exact mechanism is the profinite coboundary-coset system

```text
tail Laurent congruence
  => compatible row cosets
  => all even row products are simultaneously divisible coboundaries
  => p^(2l) lies in their weak-star closure.             (11.1)
```

Its strongest lemma is Proposition 6.1 together with the functorial
factorization (4.4)--(4.12).

The first unavailable assertion is any compactness, uniform mixing, or
descent principle for the triangular family of path potentials.  Such a
principle is false for arbitrary compatible measurable potentials by
Section 8.  To distinguish genuine row shapes, it must simultaneously use

```text
one fixed centered sign G,
one fixed row arity d,
pairwise escaping endpoints,
and the fact that every potential is the endpoint-path quotient in Lambda.
                                                               (11.2)
```

But the assertion that (11.2), lower-order mixing, and the nonzero weak
component (6.5) are incompatible is exactly the homogeneous least-failed-
order multiple-mixing statement.  Tail congruence is automatic for every
sequence and supplies no quantitative bound on the quotient paths.  Hence
no strict order reduction has been obtained.

Status: the profinite/coboundary route is blocked at a fixed-orbit,
bounded-endpoint compatibility law which is not shared by the
Bernoulli/Rokhlin moving-potential adversary.  Reopen only with a lemma that
controls the long quotient paths without assuming precompactness or uniform
mixing of moving observables.
