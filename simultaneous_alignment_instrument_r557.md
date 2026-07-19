# R-557: simultaneous alignment instruments and the scalar-return wall

## 0. Scope and exact verdict

R-549 computed tiny but sharp scalar common-to-independent coefficients:

```text
Gaussian rank-one target:       N^(-1/2),
bounded matching target:        N^((1-s)/2).         (0.1)
```

The proposal here is to retain *all* orthogonal target directions at
once.  Their squared coefficients can sum to one even when every scalar
coefficient is small.  One can then try a classical randomized
completely-positive instrument, a vector-valued `L^p(ell_2)` square
function, or a row/column operator-space return to turn that coefficient
energy into one scalar positive comparison.

The vector gain is real, but it cannot be returned positively at unit
normalization.

1. In the Gaussian array there are `N` orthogonal rank-one products
   `D_m`.  The `m`th conditional projection sends the common statistic to
   `N^(-1/2)D_m`, so the **unweighted** coefficient energy is exactly one.
   A state-preserving CP direct-sum instrument, however, uses a probability
   state on its outcomes; its coefficient energy is exactly `1/N`.  The
   positive scalar return is again `N^(-1/2)`.

2. In the bounded matching array, the `N^s` rank-one edge monomials split
   into `L=N^(s-1)` orthogonal perfect-matching sums `B_a`.  A normalized
   CP instrument may retain the whole unit-energy vector `(B_a)_a`.  But
   the independently rematched target is the coherent vector

   ```text
   D_N=L^(-1/2)sum_a B_a.                            (0.2)
   ```

   Positive averaging returns `L^(-1/2)D_N`, exactly the old selector
   coefficient.

3. The raw column amplification of `L` unital Markov maps has completely
   bounded norm exactly `sqrt(L)`.  After the necessary normalization,
   contraction by a unit row gives the same scalar factors as in items 1
   and 2.  Centering the column removes its value on constants only by a
   signed operation; it is not a CP/unital instrument.

4. A complete-sibling Rayleigh coefficient `a` really does survive in
   the unweighted Gaussian coefficient energy:

   ```text
   a^2<=sum_m|b_m|^2<=a.                             (0.3)
   ```

   The normalized instrument has energy between `a^2/N` and `a/N`, and
   its uniform positive scalar return has `D_1` matrix coefficient exactly
   `a/sqrt(N)`; a general Rayleigh input may leave orthogonal residuals.
   This is sharp among self-adjoint Markov contractions with
   `0<=M<=I`.  In the matching binary sibling eigenmodel the output identity itself is
   exactly `aN^((1-s)/2)D_N`.

5. Passing through an arbitrary noncommutative ancilla does not evade the
   conclusion.  A state-preserving UCP instrument followed by a
   state-preserving UCP scalar return restricts to a bistochastic Markov
   map between the original commutative probability algebras.  The exact
   Gaussian moment-tail and bounded `L^infinity` ceilings therefore apply
   unchanged.  A postselected or nonunital return can amplify only by its
   missing normalization/success probability.

Hard XOR makes the obstruction stronger: the entire aligned-cell sigma
algebra, hence every finite or complete Hadamard/square-function family,
has rematched projection norm only `N^((1-s)/2)`.  Asymmetric two-point
laws attain the same `L^infinity` ceiling.  The only part of the
construction with literal one-`T` provenance is the complete-sibling
channel before address splitting.  Gaussian rotations, full matching
relabelings, randomized outcomes, and coherent row/column returns are
external, and none improves the scalar even abstractly.

Thus R-557 proves a sharper no-go than another scalar attenuation
calculation: it identifies exactly where the apparent Parseval gain is
lost in every positive normalization and computes the optimal vector,
instrument, operator-space, sibling, and scalar-return constants.

---

## 1. A normalization lemma for a full Markov family

Let `A` be a unital commutative probability algebra, let `B` be a common
target algebra, and let

```text
T_alpha:A->B,             alpha=1,...,L,             (1.1)
```

be positive unital state-preserving maps.  They are completely positive
and contractions on every scalar `L^p`.

### 1.1 The randomized CP instrument

For probabilities `pi_alpha`, give the direct sum

```text
B_pi=direct_sum_alpha B                             (1.2)
```

the state

```text
tau_pi((z_alpha))=sum_alpha pi_alpha tau_alpha(z_alpha).
```

Then

```text
Phi_pi f=(T_alpha f)_alpha                           (1.3)
```

is positive, unital, state preserving, and CP.  If

```text
T_alpha x=c_alpha y_alpha,
||y_alpha||_2=1,                                    (1.4)
```

the coefficient energy seen by the probability instrument is

```text
E_pi=sum_alpha pi_alpha|c_alpha|^2.                 (1.5)
```

The raw Parseval sum `sum|c_alpha|^2` is not (1.5) unless counting measure
has total mass one.  Replacing the probability state by unnormalized
counting trace changes the mass of the unit from one to `L`.

### 1.2 The exact row/column price

Put the same maps in one operator-space column,

```text
Col(f)=(T_1f,...,T_Lf)^T.                            (1.6)
```

Since every `T_alpha` is completely contractive,

```text
||Col||_cb<=sqrt(L).
```

But `Col(1)=(1,...,1)^T` has column norm `sqrt(L)`, so

```text
||Col||_cb=sqrt(L).                                  (1.7)
```

Consequently

```text
widehat(Col)=L^(-1/2)Col                             (1.8)
```

is the sharp completely contractive normalization.  Let

```text
r=L^(-1/2)(1,...,1)                                 (1.9)
```

be the unit row.  If complete isometries `W_alpha` align every
`y_alpha` with one `y`, then

```text
r (W_alpha widehat(Col)_alpha x)_alpha
 =L^(-1)sum_alpha c_alpha y.                        (1.10)
```

For equal coefficients this returns `c_alpha`, not
`sqrt(L)c_alpha`.  Using the raw column would create the apparent
square-root gain, but the total map would have cb norm `sqrt(L)` and would
not be subunital/Markov normalized.

If instead the `y_alpha` are orthonormal and the desired coherent target
is

```text
y=L^(-1/2)sum_alpha y_alpha,                         (1.11)
```

then, when `T_alpha x=y_alpha`,

```text
r widehat(Col)x=L^(-1/2)y.                          (1.12)
```

Equations (1.10)--(1.12) are the two normalization patterns used below.

The raw pointwise square function

```text
(sum_alpha|T_alpha f|^2)^(1/2)                      (1.13)
```

is nonlinear and is not a positive unital map.  Its linearization is the
column (1.6), with exact norm (1.7).  Likewise, Rademacher randomization
linearizes (1.13) only by signed maps.  Subtracting
`tau(f)` from every component makes the column vanish on constants, but
that centering is signed and has no CP/unital interpretation.  A CP
dilation may store centered covariance in off-diagonal corners, but any
state-preserving CP return to the scalar algebra is covered by Section 7.

---

## 2. The complete Gaussian rank-one family

Let `(X_(j,w))`, `1<=j<=s`, `1<=w<=N`, be iid standard Gaussians and

```text
B_N=N^(-1/2)sum_(w=1)^N product_(j=1)^sX_(j,w).     (2.1)
```

Choose any `O in O(N)` and put `Z_j=OX_j`.  For the original rematched
target, take the first row of `O` to be
`N^(-1/2)(1,...,1)`.  Write

```text
D_m=product_(j=1)^sZ_(j,m),       m=1,...,N.        (2.2)
```

The `D_m` are independent, centered, variance-one, and hence orthonormal
in `L^2`.  Let `U_O` be the Gaussian automorphism and let `E_m` denote
conditional expectation onto
`sigma(Z_(1,m),...,Z_(s,m))`.  Define

```text
P_m=E_mU_O.                                         (2.3)
```

Each `P_m` is a bistochastic Markov map, and exactly

```text
U_OB_N=N^(-1/2)sum_mD_m,
P_mB_N=N^(-1/2)D_m.                                 (2.4)
```

Thus the raw coefficient vector is

```text
c_G=N^(-1/2)(1,...,1),
sum_m|c_(G,m)|^2=1.                                 (2.5)
```

This is the proposed coefficient-energy gain.

### 2.1 CP normalization and scalar return

Apply Section 1 with `L=N`.  For every outcome distribution `pi`,

```text
||Phi_piB_N||_2^2=1/N,                              (2.6)
```

and more generally

```text
||Phi_piB_N||_p=N^(-1/2)||D_1||_p
               =N^(-1/2)||g||_p^s.                 (2.7)
```

Permuting Gaussian coordinates gives Markov isomorphisms `W_m` with
`W_mD_m=D_1`.  The positive scalar return

```text
Psi_pi((h_m))=sum_m pi_mW_mh_m                      (2.8)
```

is unital and state preserving, and (for every `pi`)

```text
Psi_piPhi_piB_N=N^(-1/2)D_1.                        (2.9)
```

So retaining every direction and correcting its orientation gives
exactly the single-direction coefficient, not one.

### 2.2 The `L^p(ell_2)` square function retains the tail wall

The raw square function of the outputs in (2.4) is

```text
S_G=[N^(-1)sum_mD_m^2]^(1/2),       ||S_G||_2=1.    (2.10)
```

For every integer `q>=1`, with `m_(2h)=(2h-1)!!` and `m_0=1`,

```text
E S_G^(2q)
 =N^(-q)sum_(h_1+...+h_N=q)
   Mult(q;h_1,...,h_N) product_m m_(2h_m)^s.        (2.11)
```

Keeping the `N` allocations concentrated on one coordinate gives

```text
||S_G||_(2q)
 >=N^(1/(2q)-1/2)||D_1||_(2q).                      (2.12)
```

Hence the simultaneous square function itself retains the same
one-rank heavy tail which made `N^(-1/2)` sharp.  It does not turn `N`
small directions into a bounded high-`p` target.  Moreover (2.10) is the
unnormalized column square.  The completely contractive column (1.8)
has square function `N^(-1/2)S_G` and `L^2` norm `N^(-1/2)`.

R-549's exact moment formula gives

```text
lim_(q->infinity)||B_N||_(2q)/||D_1||_(2q)=N^(-1/2). (2.13)
```

Thus (2.7), (2.9), and (2.12)--(2.13) meet at the same sharp scalar.

---

## 3. Complete-sibling Rayleigh energy

Let `M` be a self-adjoint Markov contraction satisfying
`0<=M<=I` in the Hilbert-space operator order (as does the sibling Gram
`Q^*Q`), and let

```text
x=B_N,       ||x||_2=1,
a=<x,Mx>.                                             (3.1)
```

Put

```text
b_m=<D_m,U_OMx>.                                     (3.2)
```

Since `U_Ox=N^(-1/2)sum_mD_m`,

```text
N^(-1/2)sum_mb_m=a.                                 (3.3)
```

Let `Pi` be the orthogonal projection onto `span{D_1,...,D_N}`.  Then

```text
sum_m|b_m|^2=||Pi U_OMx||_2^2.                      (3.4)
```

Cauchy--Schwarz and `M^2<=M` give the exact interval

```text
a^2<=sum_m|b_m|^2<=||Mx||_2^2
                    =<x,M^2x><=a.                  (3.5)
```

This proves that the unweighted vector energy really transports the
nonattenuating sibling Rayleigh response.  But the CP instrument with
uniform outcome state sees

```text
a^2/N<=N^(-1)sum_m|b_m|^2<=a/N.                    (3.6)
```

After the coordinate corrections `W_m`, the uniform positive return has
the fixed-target coefficient

```text
<D_1,[N^(-1)sum_mW_mE_mU_OM]x>
 =N^(-1)sum_mb_m=a/sqrt(N).                         (3.7)
```

At least one `b_m` is at least `a/sqrt(N)` in the real case, so a best
single branch gives the same universal lower scale.  It cannot be
improved from Rayleigh information alone: the self-adjoint Markov noise
operator

```text
M_a=aI+(1-a)E                                        (3.8)
```

on centered functions satisfies `M_ax=ax`, hence
`b_m=a/sqrt(N)` for every `m` and equality holds at the lower endpoint of
(3.5).

For the physical hierarchy, R-549 supplies a lawful complete-sibling
`M_d` with `a>=t^2`, but its cell law is not thereby the Gaussian model on
which `U_O` is defined.  Equation (3.7) says that even if the Gaussian
instrument is granted as an abstract comparator, its returned `D_1`
matrix coefficient is only `a/sqrt(N)`.  It is not a new physical
composition, and (3.7) does not assert that all orthogonal output
components vanish.

---

## 4. The complete matching factorization

Let `G` be a finite cyclic group of order `N`.  On a product cell array
take centered variance-one functions

```text
f_j(X_(j,u)),       j=1,...,s, u in G,
```

and put

```text
Z_(u_1,...,u_s)=product_j f_j(X_(j,u_j)).           (4.1)
```

The `N^s` monomials `Z_e` are orthonormal.  For
`a=(a_2,...,a_s) in G^(s-1)`, define the perfect matching

```text
H_a={(u,u+a_2,...,u+a_s):u in G}                   (4.2)
```

and its normalized sum

```text
B_a=N^(-1/2)sum_(e in H_a)Z_e.                      (4.3)
```

The `L=N^(s-1)` sets `H_a` partition `G^s`, so the `B_a` are orthonormal
and the independently rematched statistic is exactly

```text
D_N=N^(-s/2)sum_(e in G^s)Z_e
   =L^(-1/2)sum_(a in G^(s-1))B_a.                 (4.4)
```

Let `V_a` translate roles `2,...,s` by `a_j`.  It is a product-array
measure-preserving automorphism and

```text
V_aB_0=B_a.                                         (4.5)
```

Thus the direct-sum CP instrument

```text
Phi B_0=(B_a)_a                                     (4.6)
```

has vector coefficient one and normalized coefficient energy one.  This
is the strongest genuine simultaneous gain in the report.

The positive uniform scalar return is nevertheless

```text
L^(-1)sum_aV_aB_0=L^(-1/2)D_N
                  =N^((1-s)/2)D_N.                 (4.7)
```

The operator-space computation is identical.  The raw column
`(V_af)_a` has cb norm `sqrt(L)`.  After (1.8), contraction with the unit
row (1.9) gives (4.7).  The unnormalized column and the same row would
give `D_N`, but the preceding map has norm `sqrt(L)` and is not a
Markov/subunital comparison.

### 4.1 Rank-one edge projections

For an edge `e`, let `E_e` be conditional expectation onto its `s` cell
coordinates.  Centering and product independence give exactly

```text
E_eB_a=N^(-1/2)Z_e       if e in H_a,
E_eB_a=0                 if e notin H_a.            (4.8)
```

Thus the `N` nonzero rank-one coefficients inside one matching again have
raw squared energy one.  Summing the corresponding conditional
expectations is not unital: it sends `1` to `N`.  Averaging them is
unital but divides the centered sum by `N`.  The positive way to retain
`B_a` is simply to retain the whole matching algebra; it does not fill
the other `L-1` matchings.  Equations (4.4)--(4.7) then impose the
remaining factor `L^(-1/2)`.

### 4.2 Sibling response

For the binary-factor sibling channel of R-549, one complete-arm payload
`F` satisfies

```text
P_sibF=aF,       a=||QF||_2^2>=t^2.                 (4.9)
```

Applying the copywise sibling channel to a matching sum gives

```text
P_sib^(tensor N)B_0=aB_0.                           (4.10)
```

Translate all orientations and use (4.7):

```text
L^(-1)sum_aV_aP_sib^(tensor N)B_0
 =aN^((1-s)/2)D_N.                                 (4.11)
```

Thus simultaneous matching energy retains the sibling eigenvalue `a` in
the vector output and loses exactly the selector factor on scalar return.

---

## 5. Bounded asymmetric and XOR stresses

### 5.1 The asymmetric `L^infinity` endpoint

Let every one-cell law have full finite support and put

```text
A_j=||f_j||_infinity.
```

This includes centered normalized asymmetric two-point functions.  By
placing every cell of role `j` at an absolute endpoint with a consistent
sign,

```text
||B_a||_infinity=sqrt(N)product_jA_j,
||D_N||_infinity=N^(s/2)product_jA_j.               (5.1)
```

Consequently every positive unital scalar return satisfying

```text
PB_0=cD_N                                             (5.2)
```

obeys

```text
|c|<=N^((1-s)/2).                                   (5.3)
```

More robustly,

```text
||PB_0-cD_N||_infinity
 >=(|c|N^(s/2)-sqrt(N))product_jA_j.                (5.4)
```

The uniform matching instrument (4.7) attains (5.3).  Hence asymmetry,
unequal endpoint sizes, vector outputs, and an oracle matching cannot
improve the coefficient.

The normalized matching square function

```text
S_M=[L^(-1)sum_a|B_a|^2]^(1/2)                      (5.5)
```

has essential supremum exactly `sqrt(N)product_jA_j`, whereas the
coherent target has the second value in (5.1).  Their ratio is again
`L^(-1/2)`.

### 5.2 Hard and noisy XOR

Take iid role signs `xi_(j,w)` and aligned parities

```text
zeta_w=product_jxi_(j,w),
A_N=sigma(zeta_1,...,zeta_N),
B_N=N^(-1/2)sum_wzeta_w.                            (5.6)
```

The complete rematched sign statistic is

```text
D_N=product_j[N^(-1/2)sum_wxi_(j,w)].               (5.7)
```

Conditioning on the entire aligned algebra kills every monomial which
does not use one common address in all roles.  Therefore

```text
E(D_N|A_N)=N^((1-s)/2)B_N.                          (5.8)
```

For every sub-sigma-field `F subset A_N`, including the sigma-field
generated by any finite, growing, or complete invertible Hadamard family,

```text
||E(D_N|F)||_2^2
 =N^(1-s)||E(B_N|F)||_2^2<=N^(1-s).                 (5.9)
```

Thus even the *entire* hard common algebra has only the scalar selector
energy in the rematched direction.  The full vector family cannot be
missing a clever aligned sketch: it already generates all of `A_N`.

A noisy parity response multiplies both the common aligned coefficient
and (5.8) by the same top-noise scalar.  After normalizing the nonzero
response, the factor `N^((1-s)/2)` is unchanged.  Hard XOR is the endpoint
with sibling response one, and (4.11) still returns only the selector
coefficient.

---

## 6. High-`L^p` and approximate scalar returns

Let `P` be any bistochastic Markov map, possibly obtained after a sibling
channel and any normalized instrument.  If

```text
PB_N=cD_1+e                                           (6.1)
```

in the Gaussian model, `L^p` contractivity gives

```text
||e||_p>=|c|||D_1||_p-||B_N||_p.                    (6.2)
```

Hence

```text
|c|<=[||B_N||_p+||e||_p]/||D_1||_p.                (6.3)
```

As `p->infinity`, the zero-error right side tends to `N^(-1/2)` by
(2.13).  A sibling Markov contraction before `P` only decreases the
source norm.  Thus approximate scalar return cannot use vector energy
unless its error is macroscopic on the heavy-tail scale of the target.

In the bounded model (5.4) is the corresponding sharp approximate
statement.  It applies to decoded, randomized, or ancilla-assisted
outputs as soon as the final map is positive and unital.

---

## 7. The ancilla-return no-go

### Theorem 7.1 (UCP ancillas do not amplify scalar alignment)

Let `A` and `C` be commutative probability algebras, let `B` be any
commutative or noncommutative probability algebra, and suppose

```text
Phi:A->B,          Psi:B->C                         (7.1)
```

are normal unital completely positive state-preserving maps.  Then

```text
P=Psi Phi:A->C                                      (7.2)
```

is a bistochastic Markov map and is contractive on every `L^p`.

Consequently:

* in the Gaussian model, `PB_N=cD_1` implies
  `|c|<=N^(-1/2)`;
* in every full-support bounded matching model,
  `PB_0=cD_N` implies `|c|<=N^((1-s)/2)`;
* the approximate forms (6.2) and (5.4) remain valid.

Both constants are attained by the explicit positive maps above, so the
statement is sharp even after arbitrary CP ancillas.

#### Proof

Complete positivity is preserved by composition.  Unitality and state
preservation are also preserved.  Since the domain and final range are
commutative, (7.2) is a bistochastic Markov operator.  Apply R-549's
Gaussian moment-tail upper bound or the exact bounded `L^infinity` norm
ratio.  The constructions (2.8)--(2.9) and (4.7) attain equality.  QED.

If a branch is merely subunital with success mass `eta`, division by
`eta` can enlarge its conditional coefficient, but the divided map is no
longer the original state-preserving instrument.  The unnormalized
coefficient retains the success factor.  Likewise, a row/column complete
contraction which is not positive cannot be inserted into a Markov
comparison simply because it has a useful `ell_2` norm.

---

## 8. Literal one-`T` provenance

The provenance tags are strictly narrower than the abstract positive
constructions.

1. The unprojected complete-sibling operator `Q^*Q`, and its all-depth
   physical version `M_d`, are obtained from two successively frozen
   separated rows of the same invertible transformation.  Their Rayleigh
   coefficient is a literal coefficient of the completed one-`T`
   joining.

2. Conditional projection onto the fixed binary detecting factor is
   lawful for its displayed coefficients, but its relatively independent
   re-extension is not automatically another graph joining.

3. Orthogonal Gaussian rotations mix the `N` address coordinates.  They
   are automorphisms of an external iid Gaussian array, not powers of the
   original `T`.  The full family `(P_m)` and its outcome-dependent
   corrections therefore have no inherited graph-origin tag.

4. The cyclic matching translations are automorphisms of the abstract
   Cartesian product layer.  Independent role-address permutations and
   their uniform mixture do not follow from the common-word cochannel.
   Even when one finite translation happens to be representable by
   coordinatewise powers, the growing `N^(s-1)`-outcome mixture is not a
   single ordinary off-diagonal graph row.

5. A classical randomized outcome can be adjoined externally and a
   convex mixture remains a Markov joining.  This does not make it an
   unweighted one-`T` graph cluster.  A coherent row/column or
   noncommutative ancilla is still farther from the classical graph
   category.

6. Negative word times only replace Koopman powers by their adjoints and
   do not alter the sibling coefficients.  They also do not implement an
   orthogonal address rotation or an independent permutation of physical
   words.

Thus the one operation with genuine origin, the sibling channel,
preserves a complete common arm.  Every operation which splits or
coherently aggregates addresses is external; even if it is granted
abstractly, Sections 2--7 show that it cannot yield a positive scalar
contradiction.

---

## 9. Final theorem and reproducibility

### Theorem 9.1 (sharp simultaneous-alignment no-go)

The complete Gaussian conditional-projection family and the complete
bounded matching family attain unit raw/vector coefficient energy.  The
sharp completely contractive normalization of the displayed natural
row/column lifts returns the coefficients below.  More generally, for
every normalized classical CP instrument, or every state-preserving UCP
ancilla followed by a positive scalar return, the optimal scalar
common-to-rank-one/rematched coefficients are exactly

```text
N^(-1/2)                 in the Gaussian model,
N^((1-s)/2)              in the bounded matching model.     (9.1)
```

A sibling eigenvalue `a` multiplies these factors in an exact output
identity.  A general Rayleigh value `a` gives the matrix coefficient
`a/sqrt(N)` in (3.7), with possible orthogonal residuals.  Hard XOR,
noisy XOR, and asymmetric bounded laws attain the obstruction.  No
operation attaining a scalar return has new one-`T` provenance.

Run

```text
python3 verify_r557_multioutput_alignment.py
```

from this directory.  The checker verifies the Gaussian moment and
square-function formulas, coefficient energies, matching
one-factorization, exact column/scalar normalizations, Rayleigh energy
bounds, asymmetric endpoint ratios, and the full hard-XOR conditional
projection identity.

**Status.**  Completed as an exact positive-vector construction and a
sharp no-go for every normalized positive scalar return.  No order
descent or unrestricted multiple-mixing conclusion is claimed.
