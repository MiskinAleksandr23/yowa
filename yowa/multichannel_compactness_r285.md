# R-285 — All-orientation response channels and maximal escape from compact operator ideals

## 0. Outcome

Let `r=s+1>=3`, let `T` be mixing, and let `lambda` be a diagonally
invariant proper-product `r`-joining which is a putative least-order
off-diagonal limit.  Put `H=L2_0(mu)` and, in target orientation `i`, let

```text
A_i : H^(tensor s) -> H,
C_i=A_i^*,
Q_i=A_i A_i^* : H -> H.                              (0.1)
```

This note tests whether all orientations, their block Gram matrix, and the
overlap operators in the genuine graph hierarchy force a nonzero compact,
Hilbert--Schmidt, or trace-class operator.  The exact answer at the level of
the presently proved identities is negative, for a structural reason.

1. If `V^n->0` weakly and `B V=W B` for a unitary `W`, then

   ```text
   dist(B,K)=||B||                                    (0.2)
   ```

   for the ideal `K` of compact operators.  Thus every nonzero equivariant
   response map is **maximally noncompact**.  In particular,

   ```text
   ||A_i||_ess=||A_i||,
   ||Q_i||_ess=||Q_i||.                               (0.3)
   ```

2. Package all orientations as one row operator

   ```text
   bold A : direct_sum_i H_(hat i) -> H,
   bold A(v_i)_i=sum_i A_i v_i.                       (0.4)
   ```

   Then

   ```text
   bold A bold A^*=sum_i Q_i=:K,
   bold A^* bold A=(C_i A_j)_(i,j).                   (0.5)
   ```

   A nonzero top coefficient makes every `A_i` nonzero and makes `K`
   nonzero.  All three operators in (0.5) have essential norm equal to
   their norm.  Their Calkin classes lose no norm and no information.

3. In any orthonormal basis, all flattenings `A_i` have the same formal
   Hilbert--Schmidt square sum.  For a nonzero invariant top form this sum
   is infinite.  Consequently no `A_i` is Hilbert--Schmidt and no `Q_i` is
   trace class.  More generally, every nonzero type-correct equivariant
   finite diagram built from the `A_i,C_i,Q_i`, tensor products,
   permutations, adjoints, and compositions is noncompact.

4. The recursive graph hierarchy does not improve the operator ideal.
   Both forward and adjoint face identities give

   ```text
   Q_(d,i)J_w=J_w Q_(0,i),
   K_d J_w=J_w K_0.                                   (0.6)
   ```

   Hence, for every depth `d`,

   ```text
   ||K_d||_ess>=||K_0||>0,                            (0.7)
   ```

   even though the diagonal system at depth `d` need not itself be
   mixing.  The same lower bound holds orientation by orientation and for
   the rectangular response maps.

5. Graph overlaps sharpen, rather than repair, the escape.  Every fixed
   overlap `R_ab^[d]` kills every persistent base face, while commuting
   with all `Q_(d,i)`.  Thus every overlap-dependent operator word has zero
   base-face compression.  In the R-273 zero/unitary decomposition, the
   joint all-kernel signature contains the original defect and remains
   maximally noncompact; every signature containing a unitary overlap is
   invisible to all base faces.  A compact operator on a new synergy layer
   can therefore yield a contradiction only after a new descent theorem.

6. Finite partitions give finite-rank operators converging strongly, but
   their operator-norm error is at least the full norm of the limiting
   response.  Averaging any one fixed finite-rank compression under time
   conjugacy sends it to zero in Hilbert--Schmidt norm.  Retaining a
   nonzero limit forces ranks and singular directions to escape every
   compact set.  Coordinatewise XOR, noisy parity, an asymmetric
   noncommuting orientation model, and the R-249 hard tensor hierarchy make
   all of these failures exact.

The strongest positive conclusion is therefore an operator-ideal rigidity
theorem: the compact ideal intersects the relevant base commutant and all
base intertwiner spaces trivially, and the quotient map to the Calkin
algebra is isometric there.  Compactness could close the conjecture only if
the finite graph origin supplied new **collective compactness** before the
boundary limit.  None of the all-orientation, overlap, face, or finite-
partition identities supplies that estimate.

All Hilbert spaces below are real for notational simplicity.  Complexifying
changes only harmless conjugations.

---

## 1. The oriented top-response operators

Let

```text
lambda on X^[r]
```

be invariant under `T^[r]` and suppose every proper coordinate marginal is
the corresponding product measure.  Write

```text
H_i=L2_0(X,mu),
H_(hat i)=tensor_(j!=i) H_j.                          (1.1)
```

All `H_i` are copies of one Hilbert space `H`, but retaining role labels
prevents illicit compositions.  The multiplication map identifies
`H_(hat i)` isometrically with the pure-top Hoeffding sector of
`L2(mu^(r-1))`.  Define initially on elementary tensors

```text
A_i(tensor_(j!=i) f_j)(x_i)
 =E_lambda(product_(j!=i) f_j(X_j) | X_i=x_i).        (1.2)
```

Since the remote marginal is `mu^(r-1)`, conditional expectation gives

```text
||A_i||<=1.                                          (1.3)
```

Thus (1.2) extends uniquely to `H_(hat i)`.  Put

```text
C_i=A_i^*,
Q_i=A_i C_i.                                         (1.4)
```

For centered `f_0,...,f_s`, the top form is

```text
L(f_0,...,f_s)
 =int product_j f_j(x_j) dlambda
 =<A_i(tensor_(j!=i)f_j),f_i>.                       (1.5)
```

Let `U` be the Koopman operator on `H`, and put

```text
U_(hat i)=tensor_(j!=i)U.                            (1.6)
```

Diagonal invariance of `lambda`, first on elementary tensors and then by
density, gives the exact covariance ledger

```text
A_i U_(hat i)=U A_i,
C_i U=U_(hat i) C_i,
Q_i U=U Q_i.                                         (1.7)
```

No symmetry of `lambda` under role permutations has been used or is
available in general.

If all `f_i` are nonzero, define the normalized coefficient

```text
delta=|L(f_0,...,f_s)|/product_i||f_i||_2.            (1.8)
```

Equation (1.5) implies, in every orientation,

```text
||A_i||>=delta,
||Q_i||=||A_i||^2>=delta^2.                          (1.9)
```

Thus one nonzero top coefficient makes every oriented response map and
every oriented positive channel nonzero.

---

## 2. A maximal-essential-norm theorem for mixing intertwiners

We isolate the functional-analytic fact which governs every operator in
this branch.

### Theorem 2.1 (maximal escape from compact operators)

Let `V` be a unitary on a Hilbert space `E` such that

```text
V^n ->0 in WOT as |n|->infinity.                     (2.1)
```

Let `W` be any unitary on a Hilbert space `F`, and let
`B:E->F` be bounded with

```text
B V=W B.                                             (2.2)
```

Then, for every compact `D:E->F`,

```text
||B-D||>=||B||.                                      (2.3)
```

Consequently

```text
||B||_ess=||B||,                                     (2.4)
```

and `B` is compact if and only if `B=0`.

#### Proof

Fix a unit vector `xi in E`.  By (2.1), `V^n xi->0` weakly.  Compact
operators send bounded weakly null sequences to norm-null sequences, so

```text
||D V^n xi||->0.                                     (2.5)
```

On the other hand, (2.2) and unitarity give

```text
||B V^n xi||=||W^n Bxi||=||Bxi||.                    (2.6)
```

Hence

```text
||B-D||
 >=limsup_n||(B-D)V^nxi||
 >=||Bxi||.                                          (2.7)
```

Take the supremum over unit `xi`.  This proves (2.3).  Taking `D=0`
shows equality in the distance formula.  QED.

### Corollary 2.2 (mixing tensor powers)

If `T` is mixing, then `U^n->0` weakly on `H`.  For every `k>=1`,

```text
(U^(tensor k))^n->0 weakly on H^(tensor k).           (2.8)
```

Therefore Theorem 2.1 applies to every bounded intertwiner between two
positive tensor powers of the centered Koopman representation.

#### Proof

For elementary tensors the matrix coefficient in (2.8) is the product of
`k` centered two-point matrix coefficients, hence tends to zero.  Uniform
boundedness and density extend the conclusion to the completed tensor
product.  QED.

Applying the theorem to (1.7) gives

```text
||A_i||_ess=||A_i||>=delta,
||C_i||_ess=||C_i||>=delta,
||Q_i||_ess=||Q_i||>=delta^2.                        (2.9)
```

The adjoint assertion follows either separately or from equality of
essential norms under adjoints.

### Corollary 2.3 (isometric Calkin embedding)

The quotient map to the Calkin algebra is isometric on the commutant
`{U}'`:

```text
||pi(B)||=||B||,        B U=U B.                     (2.10)
```

In particular, for operators commuting with `U`:

```text
B compact              => B=0,
[B_1,B_2] compact      => [B_1,B_2]=0,
p(B_1,...,B_k) compact => p(B_1,...,B_k)=0.          (2.11)
```

The same statement holds for rectangular intertwiner spaces, with the
corresponding quotient norm.

This is stronger than merely saying that mixing has no finite-dimensional
subrepresentation.  It gives the exact distance to the entire compact
ideal.

---

## 3. The all-orientation row and Gram operators

Put

```text
E=direct_sum_(i=0)^s H_(hat i),
V=direct_sum_(i=0)^s U_(hat i),                      (3.1)
```

and define

```text
bold A:E->H,
bold A(v_0,...,v_s)=sum_i A_i v_i.                   (3.2)
```

This row operator has norm at most `sqrt(r)` and satisfies

```text
bold A V=U bold A.                                   (3.3)
```

Its adjoint and its two Gram operators are

```text
bold A^*f=(C_0f,...,C_sf),
K=bold A bold A^*=sum_i Q_i,
G=bold A^*bold A=(C_i A_j)_(i,j).                    (3.4)
```

The block `C_iA_j` has the type-correct domain and codomain

```text
C_iA_j:H_(hat j)->H_(hat i).                         (3.5)
```

No artificial identification of two differently labelled coalitions is
needed.  Equations (3.3)--(3.4) give

```text
KU=UK,
GV=VG.                                               (3.6)
```

Since `K>=Q_i`, a nonzero top coefficient gives

```text
||K||>=delta^2.                                      (3.7)
```

Theorem 2.1 now gives

```text
||bold A||_ess=||bold A||,
||K||_ess=||K||,
||G||_ess=||G||.                                     (3.8)
```

For `G`, note alternatively that compactness of `bold A^*bold A` is
equivalent to compactness of `bold A`; then use (3.3).  Thus the complete
block matrix of every two-orientation contraction is no closer to the
compact ideal than the original single channel.

### 3.1 Hilbert--Schmidt and trace-class exclusion in every orientation

Choose an orthonormal basis `(e_alpha)` of `H`.  Put

```text
a_(alpha_0,...,alpha_s)
 =L(e_(alpha_0),...,e_(alpha_s)).                    (3.9)
```

For each orientation `i`, Tonelli's theorem gives the formal identity

```text
||A_i||_(S_2)^2
 =sum_(alpha_0,...,alpha_s)|a_(alpha_0,...,alpha_s)|^2. (3.10)
```

The right side is independent of `i`, with the value `+infinity` allowed.
If it were finite, `A_i` would be Hilbert--Schmidt, hence compact, and
Theorem 2.1 would give `A_i=0`.  Therefore a nonzero top form satisfies

```text
sum_(alpha_0,...,alpha_s)|a_(alpha_0,...,alpha_s)|^2
 =+infinity                                           (3.11)
```

in every orthonormal basis.  Since

```text
Tr(Q_i)=||A_i||_(S_2)^2                              (3.12)
```

whenever either side is finite, no nonzero `Q_i` is trace class.  No
choice of orientation can turn the same top tensor into a square-summable
flattening.

---

## 4. Finite equivariant diagrams and commutators

Consider the centered tensor category whose objects are positive tensor
powers `H^(tensor k)`, `k>=1`, and whose generating arrows are:

```text
A_i, C_i, Q_i,
tensor products of these arrows,
role permutations,
adjoints,
finite direct sums and type-correct compositions.    (4.1)
```

Every generator intertwines the appropriate tensor powers of `U`; hence
so does every finite diagram.

### Theorem 4.1 (finite-diagram dichotomy)

Every finite type-correct diagram `D:H^(tensor p)->H^(tensor q)`, with
`p,q>=1`, satisfies

```text
D=0,       or       ||D||_ess=||D||>0.               (4.2)
```

#### Proof

Covariance is preserved under every operation in (4.1), so

```text
D U^(tensor p)=U^(tensor q)D.                        (4.3)
```

Corollary 2.2 and Theorem 2.1 apply.  QED.

A closed zero-leg scalar diagram is excluded from (4.2): a scalar is
compact but mixing has no reason to kill it.  Inserting a fixed observable
or a fixed finite partition also breaks covariance.  Therefore an
operator-ideal proof faces an exact dichotomy:

```text
equivariant and nonzero  => maximally noncompact;
compact after pinning    => not invariant.            (4.4)
```

For the positive one-leg channels, every nonzero power `Q_i^m` is
noncompact.  For distinct orientations, products need not retain the
defect: `Q_iQ_j` can be zero even though both `Q_i` and `Q_j` are nonzero.
Commutators give no third possibility.  Since

```text
[Q_i,Q_j]U=U[Q_i,Q_j],                               (4.5)
```

one has

```text
[Q_i,Q_j] compact  iff  [Q_i,Q_j]=0.                 (4.6)
```

Section 7 gives exact nonproduct models in which all commutators vanish,
and others in which a commutator is nonzero and maximally noncompact.

---

## 5. Persistence through the genuine graph hierarchy

We now use the extra structure which arbitrary invariant proper-product
joinings do not have.  Let

```text
(Omega_d,eta_d,S_d),       H_d=L2_0(eta_d),           (5.1)
```

be the genuine ordered same-row hierarchy, with `H_0=H` and `S_0=T`.
At level `d+1`, regard `eta_(d+1)` as an `r`-joining of copies of
`eta_d`.  Define

```text
A_(d,i):H_d^(tensor s)->H_d,
C_(d,i)=A_(d,i)^*,
Q_(d,i)=A_(d,i)C_(d,i),
K_d=sum_i Q_(d,i).                                   (5.2)
```

For an outer face label `a`, let

```text
J_(d,a):H_(d-1)->H_d                                 (5.3)
```

be pullback from that face.  The genuine forward and adjoint identities
are

```text
C_(d,i)J_(d,a)=J_(d,a)^(tensor s)C_(d-1,i),
A_(d,i)J_(d,a)^(tensor s)=J_(d,a)A_(d-1,i).          (5.4)
```

Multiplying them gives the exact reducing relation

```text
Q_(d,i)J_(d,a)=J_(d,a)Q_(d-1,i),
K_dJ_(d,a)=J_(d,a)K_(d-1).                           (5.5)
```

Because the operators in (5.5) are self-adjoint, the range of every face
is reducing.  If `w` is a word of `d` successive face labels, write

```text
J_w:H_0->H_d.                                        (5.6)
```

Iteration of (5.4)--(5.5) gives

```text
J_w^*A_(d,i)J_w^(tensor s)=A_(0,i),
J_w^*Q_(d,i)J_w=Q_(0,i),
J_w^*K_dJ_w=K_0.                                     (5.7)
```

### Theorem 5.1 (persistent essential norm)

For every `d`, every orientation `i`, and every face word `w`,

```text
||A_(d,i)||_ess>=||A_(0,i)||,
||Q_(d,i)||_ess>=||Q_(0,i)||,
||K_d||_ess>=||K_0||.                                (5.8)
```

In particular, a nonzero base top coefficient makes all of these
operators noncompact at every depth.

#### Proof

Let `D:H_d^(tensor s)->H_d` be compact.  Then

```text
J_w^* D J_w^(tensor s)                               (5.9)
```

is compact.  By (5.7) and Theorem 2.1 at the mixing base level,

```text
||A_(d,i)-D||
 >=||A_(0,i)-J_w^*DJ_w^(tensor s)||
 >=||A_(0,i)||.                                      (5.10)
```

Take the infimum over compact `D`.  The proofs for `Q_(d,i)` and `K_d`
are identical.  Notice that no mixing assertion for `S_d` is used.  QED.

This theorem rules out a common hidden step: a channel cannot become
compact merely because its non-base part lies in a new finite or compact
module.  Its old-face corner already has the full base essential-norm
obstruction.

### 5.1 Fixed graph overlaps and the overlap ideal

For distinct newest-face labels `a,b`, R-273 defines

```text
R_ab^[d]
 =J_(d+1,a)^*J_(d+1,b)
 =WOT-lim_m U_d^(p_b(m)-p_a(m)).                     (5.11)
```

The exact graph identities are

```text
C_(d,i)R_ab^[d]=(R_ab^[d])^(tensor s)C_(d,i),
A_(d,i)(R_ab^[d])^(tensor s)=R_ab^[d]A_(d,i),
Q_(d,i)R_ab^[d]=R_ab^[d]Q_(d,i),                    (5.12)
R_ab^[d]J_(d,c)=J_(d,c)R_ab^[d-1].                  (5.13)
```

At the base level, twofold mixing gives

```text
R_ab^[0]=0 on H_0.                                   (5.14)
```

Therefore, for every base face word `w`,

```text
R_ab^[d]J_w=0,
(R_ab^[d])^*J_w=0.                                   (5.15)
```

All fixed overlaps belong to the abelian von Neumann algebra generated by
`U_d`, and (5.12) says they commute with every oriented `Q_(d,i)`.  Let
`I_d` be the norm-closed ideal generated by the overlaps and their
adjoints inside

```text
C^*(Q_(d,0),...,Q_(d,s), R_ab^[d],(R_ab^[d])^*).     (5.16)
```

Every monomial in `I_d` contains an overlap factor.  Move that factor past
the `Q` factors and use (5.15).  Norm closure gives

```text
I_d J_w={0}.                                         (5.17)
```

Thus an overlap-dependent word cannot retain the original base response
through its old-face corner.  The overlap-free part is a word in the
`Q_(d,i)` and has precisely the base compression given by the analogous
word in the `Q_(0,i)`.

### 5.2 The R-273 zero/unitary signatures

Let `R` be one overlap, put `E_0=1_{0}(|R|)` and
`E_1=1_{1}(|R|)`.  Equation (5.15) gives

```text
E_0J_w=J_w,
E_1J_w=0.                                            (5.18)
```

For a finite joint signature of all overlaps, let `E_zero` be the product
of their kernel projections.  Since all `Q_(d,i)` commute with these
projections,

```text
E_zero K_d E_zero J_w=J_wK_0.                        (5.19)
```

The proof of Theorem 5.1 therefore yields

```text
||E_zero K_d E_zero||_ess>=||K_0||.                  (5.20)
```

So the all-kernel branch singled out by R-273 carries the base defect and
is still maximally noncompact.  Every joint signature containing a
unitary choice annihilates every old base face.

There is a useful stronger corner statement.  If `D` is a compact operator
on `H_d` commuting with `U_d`, and `J_v,J_w` are any two base face words,
then

```text
J_v^* D J_w=0.                                       (5.21)
```

Indeed this corner is compact and commutes with the mixing base Koopman
operator, so Corollary 2.3 applies.  A compact invariant operator may live
on a genuinely new synergy layer of `S_d`, because `S_d` need not be
mixing, but it is invisible in every old-face corner.  Turning such an
operator into a contradiction requires a new nonzero descent map to the
base.  The fixed overlap identities do not provide one.

---

## 6. Finite partitions: strong convergence and exact norm escape

Let `(P_N)` be increasing finite partitions generating the completed
sigma-algebra, and let

```text
E_N:H->H                                              (6.1)
```

be centered conditional expectation onto `P_N`.  Then `E_N` has finite
rank and converges strongly to the identity.  Define

```text
A_(i,N)=E_N A_i(E_N^(tensor s)),
Q_(i,N)=E_N Q_iE_N.                                  (6.2)
```

Both are finite rank, and

```text
A_(i,N)->A_i strongly,
Q_(i,N)->Q_i strongly.                               (6.3)
```

Nevertheless Theorem 2.1 gives the exact lower bounds

```text
||A_i-A_(i,N)||>=||A_i||,
||Q_i-Q_(i,N)||>=||Q_i||.                            (6.4)
```

Thus a finite partition can capture every prescribed finite list of
matrix coefficients while missing the full operator by its entire norm.
With an orthonormal basis adapted to the nested partition ranges, (3.10)
also gives

```text
||A_(i,N)||_(S_2)^2 ->+infinity                      (6.5)
```

whenever the top response is nonzero.  There is no depth-uniform trace or
Hilbert--Schmidt bound.

### Lemma 6.1 (invariantizing one fixed compression erases it)

If `F` is Hilbert--Schmidt on `H`, then

```text
M_N(F)=N^(-1)sum_(n=0)^(N-1) U^n F U^(-n)            (6.6)
```

satisfies

```text
||M_N(F)||_(S_2)->0.                                 (6.7)
```

#### Proof

Conjugation by `U` is unitary on the Hilbert space `S_2(H)`.  Its fixed
vectors are exactly the Hilbert--Schmidt operators commuting with `U`.
Such an operator is compact and hence zero by Corollary 2.3.  The mean
ergodic theorem on `S_2(H)` proves (6.7).  QED.

In particular, averaging any one fixed finite-partition response to make
it invariant sends it to zero even in operator norm.  To retain the
response one must let the partition/rank change with the averaging scale.
That is precisely the nonuniform interchange forbidden in the problem.

### 6.2 Collective compactness identifies the missing estimate

Suppose finite-rank operators `F_m:E->F` converge weakly to `F` and

```text
union_m F_m(B_E)                                      (6.8)
```

has relatively compact norm closure.  Then `F(B_E)` lies in that compact
closure, so `F` is compact.  Hence no approximation of a nonzero response
operator can satisfy (6.8).

Quantitatively, for every compact `D_m` and every unit vector `xi` with
`||A_i xi||` close to `||A_i||`, sufficiently remote translates satisfy

```text
||D_m U_(hat i)^n xi|| small,
||(A_i-D_m)U_(hat i)^nxi|| close to ||A_i xi||.       (6.9)
```

The singular direction missed by `D_m` can always be chosen farther out
in the same Koopman orbit.  This is the exact tail escape behind (6.4).

A graph-origin compactness proof would therefore need a family of
finite-stage compact diagrams which simultaneously:

```text
(a) retains a nonzero old-face matrix coefficient,
(b) is collectively compact (or converges in operator norm),
(c) becomes exactly equivariant in the limit.         (6.10)
```

Items (a)--(c) would indeed contradict Theorems 2.1 and 5.1.  The currently
proved graph laws give weak/strong convergence on fixed tests, not (b).

---

## 7. Exact adversarial models

### 7.1 Coordinatewise noisy parity and XOR

Let `(X,mu,T)` be the fair Bernoulli sign shift and, independently at each
time, give the `r` role signs the law

```text
2^(-r)(1+rho product_i x_i),       0<|rho|<=1.        (7.1)
```

This is a diagonally invariant proper-product joining of the same mixing
Bernoulli system.  For a finite nonempty `F subset Z`, write

```text
chi_F(x)=product_(n in F)x_n.                         (7.2)
```

The exact Walsh formulas are

```text
A_i(tensor_(j!=i)chi_(F_j))
 =rho^|F| chi_F,   if every F_j=F,
 =0,               otherwise,

C_i chi_F=rho^|F| tensor_(j!=i)chi_F,
Q_i chi_F=rho^(2|F|)chi_F.                           (7.3)
```

For each `k>=1`, the eigenspace spanned by the `chi_F` with `|F|=k` is
infinite-dimensional.  Hence

```text
||Q_i||=||Q_i||_ess=rho^2,                           (7.4)
```

and no nonzero polynomial in the common `Q_i` is compact.  All oriented
channels are equal, so every commutator vanishes while the top coefficient
is nonzero.  Thus a compact commutator can be zero for a completely benign
reason and need not retain the defect.

At `|rho|=1`, the target process is the coordinatewise XOR/product of the
other role processes.  Equation (7.3) gives

```text
Q_i=I_H.                                             (7.5)
```

This is the hard endpoint: every finite channel word remains an isometry
or projection of infinite multiplicity.

The models in this subsection are invariant joining stresses.  They are
not asserted to be off-diagonal limits of one mixing transformation.

### 7.2 A nonzero orientation commutator is noncompact

The opposite commutator behavior is also possible.  Let the one-site
space be

```text
Y={-1,1}^2                                           (7.6)
```

with uniform measure, and let `e(y)=y_1`, `h(y)=y_2`.  On `Y^r`, take the
density

```text
1+epsilon (e(x_0)+h(x_0)) product_(j=1)^s e(x_j),
                     0<|epsilon|<1/2.                (7.7)
```

It is strictly positive, and integrating any one role kills the added
term.  Hence every proper marginal is product.  Take iid copies of (7.7)
over time; every role marginal is the same Bernoulli shift.

On the one-time subspace `span{e,h}`, the two positive orientation
channels are

```text
Q_0=epsilon^2 [[1,1],[1,1]],
Q_1=epsilon^2 [[2,0],[0,0]].                         (7.8)
```

Indeed `A_0(e^(tensor s))=epsilon(e+h)`, whereas the orientation-one
flattening has output `e` and remote vector
`(e+h) tensor e^(tensor(s-1))`.  Therefore

```text
[Q_0,Q_1]
 =2epsilon^4 [[0,-1],[1,0]] !=0.                    (7.9)
```

The same block occurs on every translated one-time subspace
`U^n span{e,h}`; these subspaces are mutually orthogonal.  Consequently

```text
||[Q_0,Q_1]||_ess=||[Q_0,Q_1]||=2epsilon^4.          (7.10)
```

Thus commutators do not become compact merely because they mix different
orientations.

A related role-colored density

```text
1+epsilon product_i e_i(x_i)                         (7.11)
```

on a one-site space carrying orthogonal bounded centered functions
`e_0,...,e_s` makes the ranges of the `Q_i` pairwise orthogonal.  Its iid
temporal lift has

```text
Q_iQ_j=0,       i!=j,                                (7.12)
```

while every `Q_i` is nonzero and noncompact.  Therefore no cyclic product
using every orientation is guaranteed to retain a top coefficient.

### 7.3 Bernoulli multiplicity is the concrete tail escape

In (7.1), the one-particle subspace

```text
closure span{chi_{ {n} }:n in Z}                    (7.13)
```

is a copy of `ell^2(Z)`, and `Q_i` acts on it as `rho^2 I`.  A finite
partition sees only finitely many directions, while translates move the
same singular value beyond every finite-rank compression.  A normalized
trace per unit time may equal `rho^2`; mixing does not kill such a von
Neumann trace density.  Only the ordinary trace-class assertion would give
a contradiction, and the ordinary trace is infinite.

### 7.4 The R-249 hard tensor hierarchy

Take the R-249 Haar field on

```text
W^(tensor d),
W={u in F_2^[r]:sum_i u_i=0},                         (7.14)
```

with its exposed iid biased signs, and take independent copies of the
whole spatial field at every time.  Each depth system is Bernoulli mixing.
The hard target slab is determined by the other `s` hard slabs.  Hence for
every centered one-time hard observable `g`,

```text
Q_(d,i)g=g.                                          (7.15)
```

The translates `(U_d^n g)_n` are orthogonal, so eigenvalue one has infinite
multiplicity.  Every static slab, star, forward identity, adjoint identity,
axis symmetry, and all-orientation channel relation is present, yet the
channel is as far from compact as possible.

The next prescribed spatial field is not the separated off-diagonal
cluster of the preceding Bernoulli temporal system: that cluster is
product.  Thus (7.14) tests the complete fixed operator package, while the
missing datum is exactly the same-sequence graph identity.

---

## 8. What graph origin would still have to add

The finite off-diagonal graph laws are supported on deterministic graphs.
Their conditional operators are coisometric after using the actual remote
graph norm.  The boundary operator `A_i` in (1.2), however, uses the product
remote norm obtained only after the proper marginal limit.  These Hilbert
spaces are not identified by a norm-convergent family.  Consequently:

```text
finite graph coisometries
   --weak joining limit--> boundary response A_i                     (8.1)
```

does not pass compactness, singular values, trace bounds, or products of
operators.  This is the same singular graph-boundary issue isolated in
R-073, R-077, R-089, and R-256, now simultaneously in all orientations.

The additional fixed overlaps from graph origin do pass to the boundary,
but Section 5.1 shows their exact action on the persistent response: they
annihilate it.  An overlap-dependent compact candidate therefore loses the
old coefficient, while an overlap-free candidate retains the coefficient
and the full essential norm.  The R-273 unitary alternative lives on a new
synergy sector and requires a descent map which is not among the fixed
operators.

Accordingly, a successful compactness argument must use information before
the weak boundary limit.  One precise sufficient statement would be:

> There is a sequence of finite-stage, finite-partition diagrams retaining
> a fixed nonzero base coefficient whose images of the unit balls are
> collectively compact after transport to one fixed Hilbert space, and
> whose covariance errors tend to zero in operator norm.

Such a statement, combined with Section 6.2, would produce a nonzero
compact base intertwiner and contradict mixing.  None of the known
identities implies collective compactness; (6.9) and the exact models show
that fixed-test or strong convergence is insufficient.

---

## 9. Quantifier, type, and circularity audit

1. Mixing is used only for the original base Koopman operator `U_0` and
   its positive centered tensor powers.  No depth system `S_d` is silently
   declared mixing.
2. The coalitions `H_(hat i)` remain role-labelled.  Cross blocks are
   `C_iA_j:H_(hat j)->H_(hat i)`; no unlicensed identification is used.
3. Compactness is always ordinary Hilbert-space compactness.  A finite
   von Neumann trace density or finite trace per orbit volume is not called
   trace class.
4. Strong convergence of finite-rank compressions is never upgraded to
   operator-norm convergence.  Equation (6.4) proves the exact opposite.
5. A compact commutator is called zero, not a nonzero obstruction.  The
   noisy-parity and asymmetric models test both alternatives.
6. Products of orientation channels are not assumed nonzero.  The
   role-colored model (7.11)--(7.12) is an exact counterexample.
7. Fixed overlap operators are used only after the graph limit.  No product
   of weakly convergent moving powers is replaced by the product of their
   limits.
8. The all-kernel signature retains the persistent base response by the
   proved face identities; a unitary signature has zero base compression
   and is not silently descended.
9. The adversarial invariant joinings and temporal R-249 lift are tests of
   intermediate operator claims, not counterexamples to multiple mixing.
10. The collective-compactness statement in Section 8 is recorded only as
    a sufficient missing mechanism.  It is not assumed or presented as a
    reduction completing the conjecture.

## 10. Exact frontier

The all-orientation operator package supplies a canonical positive
nonzero invariant operator

```text
K_0=sum_i A_(0,i)A_(0,i)^*.                           (10.1)
```

Its norm is bounded below by the square of the normalized bad
coefficient, but

```text
dist(K_0, compact operators)=||K_0||.                 (10.2)
```

Every graph depth contains the same operator as a reducing old-face
corner, so its essential norm cannot decrease.  Overlaps split the top
form into kernel and unitary signatures, but the kernel signature retains
(10.1), and the unitary signatures do not descend.

Thus all orientations provide more exact algebra, but not an operator
ideal.  A reopening of this branch requires a genuinely new prelimit
estimate giving collective compactness, a norm-continuous graph-to-boundary
identification, or a nonzero compact new-synergy corner together with a
proved base descent.  Merely composing more `A_i,C_i,Q_i`, taking
commutators, passing to the Calkin algebra, or refining finite partitions
cannot supply the missing step.
