# R-750 cross-FER shortcut audit: common-label provenance would already close the swap

## 0. Verdict

There is a sharp dichotomy behind the proposed two-arm flat-energy
retention estimate.  If the two interleaved matrices really are one-arm
features of one common finite anchor label, then the shortcut is valid and
there is no remaining cross-FER problem: equality of the two marked one-arm
marginals gives

```text
A_d^L=A_d^R=A_d^g                                      (0.1)
```

entry by entry.  In particular

```text
Re <A_d^L e_d,A_d^R e_d>=||A_d^g e_d||_2^2.           (0.2)
```

The literal levelwise-interleaved R-425 hierarchy does not currently supply
the premise of this argument.  The finite label in R-749 is a nonlinear
function of the completed depth-`d` anchor flat.  At the first
`b_1<->a_2` exchange it depends on the still-moving `a_2` suffix.  After
anchor deletion there is no one completed anchor coordinate carrying that
same label jointly with both physical arms.  Producing such a common marked
one-arm extension is itself the missing grouped-to-interleaved chronology
theorem.

Finite-stage polarization does not repair this provenance gap.  It can
factor a scalar bilinear form into two matrices, but it does not show that
the matrices are conditional-mean features of the same partition, or even
that their factor space has dimension bounded by the number of retained
labels.  Thus the following alternatives must not be conflated:

```text
common-label one-arm realization -> cross FER with equality;       PROVED
finite polarized factorization  -> common-label realization;       OPEN
actual interleaved coefficient  -> positive cross flat energy;     OPEN.
```

The global arm involution gives only an opposite-nesting covariance at the
first swap.  R-438 does not turn that covariance into equality for the
marked word-resolved coefficient, and R-512/R-519 positivity gives at most
nonnegativity, with no positive lower bound.  A two-parameter rank-one
stress below makes all of these distinctions exact.

---

## 1. The common-label one-arm lemma

Let `zeta` be a probability law on

```text
Z times Y^0 times Y^1,
```

let `{B_gamma}` be a finite measurable partition of `Z`, and put

```text
p_gamma=zeta_Z(B_gamma)>0.
```

For fixed one-arm payloads `F_w`, define

```text
(A^epsilon delta_w)_gamma
 =p_gamma^(-1/2)
   int 1_(B_gamma)(z)F_w(y^epsilon) dzeta,
epsilon in {0,1}.                                    (1.1)
```

This is exactly the conditional-mean convention

```text
sqrt(p_gamma) E(F_w(y^epsilon)|B_gamma).
```

### Lemma 1.1

Suppose the two marked one-arm marginals agree:

```text
(z,y^0)_*zeta=(z,y^1)_*zeta=theta.                   (1.2)
```

Let `A^g` be the feature matrix obtained from `theta` by the same formula.
Then

```text
A^0=A^1=A^g.                                        (1.3)
```

#### Proof

Every entry in (1.1) is an integral of a function depending only on
`(z,y^epsilon)`.  Equation (1.2) therefore identifies it with the
corresponding integral under `theta`, for every `gamma,w`.  QED.

For the grouped post-completion conditional star

```text
nu_d(dz) kappa_z(dy^0)kappa_z(dy^1),                (1.4)
```

(1.2) holds by construction.  It also follows from the whole-arm exchange
which fixes `z`.  Thus the common-label shortcut is not merely sufficient;
it is immediate at the grouped level.

The lemma diagnoses the physical issue exactly.  If a proposed
interleaved factorization has distinct `A^L,A^R`, then at least one of the
following is true:

1. there is no common label coordinate `z`;
2. the two matrices use different moving label readers;
3. one marked one-arm marginal is not the grouped marked marginal; or
4. the matrices are only algebraic polarization factors, not the features
   in (1.1).

Any proof which first establishes none of these failures has already
established the missing chronology bridge and may invoke (1.3) directly.

---

## 2. Why the physical hierarchy lacks the premise

At completed depth `d`, R-749 chooses a finite quantization `L_d` of an
orbit window of

```text
v_d=N_d^(-1/2)sum_w J_wq.                            (2.1)
```

The grouped coefficient is a conditional square over the completed anchor
and therefore has the common marked extension (1.4).  Its histories are

```text
(a_1,...,a_d);(b_1,...,b_d).                         (2.2)
```

The amplified physical hierarchy instead has

```text
(a_1,b_1);...;(a_d,b_d).                             (2.3)
```

At depth two, installing the grouped label in (2.3) moves `b_1` past
`a_2`, while the cylinder representative of `L_d` depends on `a_2`.  The
ordinary R-425 diagonal controls a fixed anchor test after the earlier row
index has been frozen.  It supplies no convergence uniform over this moving
label.

There are three natural attempts, and each exposes the same gap.

* Use the grouped completed label on both arms.  Then one has retained the
  post-completion common anchor and has not constructed the remote-only
  interleaved row.
* Build a separate completed label on each arm.  The two marked one-arm
  marginals can then agree abstractly, but there is no common label
  coordinate.  Their physical cross coefficient depends on the coupling of
  the two labels and is not determined by either marginal.
* Freeze one label before the future suffix moves.  For the registered
  prefix face R-749 gives the exact response bound

  ```text
  ||E(v_d|A_(1,d))||_2^2=r^(1-d)||q||_2^2,           (2.4)
  ```

  so this lawful repair loses the required positive response.

The same distinction matters for rank.  A general interleaved matrix
`B=(B_(u,w))` may be polarized as

```text
B_(u,w)=<l_u,r_w>_H.                                 (2.5)
```

Nothing in (2.5) makes `H=C^m`, where `m` is the number of grouped label
atoms, or makes `l_u,r_w` equal to conditional-mean vectors.  A moving
suffix can turn one scalar atom test into an operator of large rank.  The
finite-rank Bessel estimate is therefore conditional on proving the literal
factorization (1.1); it is not a consequence of polarization alone.

The Bernoulli majority model of R-749 makes the common-label qualifier
particularly visible.  For two disjoint blocks `j!=k`, the marked one-arm
laws

```text
(L_j,(X_(w,j))_w)       and       (L_k,(X_(w,k))_w) (2.6)
```

are identical, and their **numerical** two-atom conditional-mean matrices
are identical.  Nevertheless

```text
P_jv_j=c_NL_j,       P_kv_k=c_NL_k,
<P_jv_j,P_kv_k>=c_N^2 E(L_jL_k)=0.                  (2.7)
```

Identifying the atom names `+,-` on the two sides and taking the ordinary
`C^2` inner product would incorrectly return `c_N^2`.  What is missing is
not equality of the separate marked marginals but the diagonal coupling
`L_j=L_k`, i.e. one common label variable.  This is an exact one-`T`
all-orders-mixing local stress for the marginal shortcut, although it is
not the literal R-425 adjacent exchange.

---

## 3. What the available symmetries actually give

### 3.1 Whole-arm swap

At one R-425 square the grouped law is invariant under exchange of the two
complete arms.  In the depth-two physical array, finite commutativity gives
the R-726 identity

```text
Theta_01(M,N)=transpose_*Theta_10(N,M).              (3.1)
```

Writing `I_N` for the inner limit and `O_M` for the outer limit, (3.1)
implies only

```text
O_M I_N Theta_01(M,N)
 =transpose_* I_N O_M Theta_10(M,N).                 (3.2)
```

The right side has the opposite nesting.  Replacing it by
`transpose_*O_M I_N Theta_10(M,N)` is exactly the unproved adjacent swap.
Thus the global involution does not identify the two same-order readers.

Relabelling every finite row by the arm involution does not change this
conclusion.  It gives a covariant row with the same symmetric cluster law,
not a finite graph joining invariant under the swap.  Averaging a row with
its relabelled copy is a convex mixture rather than one unweighted graph
row.

### 3.2 R-438 transpose symmetry

R-438 applies to the complete uniform scalar-grid statistic and, more
generally, to a coefficient tensor invariant under the relevant depth-axis
permutation.  Although the flat in (2.1) has uniform axis symmetry, the
R-749 marked coefficient also contains the moving label insertion, the
individual word columns, and the deleted diagonal `u=w`.  No registered
identity makes this entire marked operator tensor invariant under
`b_1<->a_2`.  Applying R-438 to the flat alone therefore does not establish
(1.2).

### 3.3 Conditional-square positivity

R-512 gives a protected positive contraction on the oldest complete-arm
plane.  If a coefficient is genuinely of the form

```text
<F_d,P_d^arm F_d>,              0<=P_d^arm<=I,       (3.3)
```

then it is nonnegative.  This neither identifies it with the grouped
label-square nor gives a positive lower bound.  R-519's exact audit shows
that the protected positive completion may have vanishing energy on the
moving flat vector even though the operator retains a nonzero inherited
sector.  Hence positivity can prove at most the weak inequality `>=0`, not
a positive `liminf`.

### 3.4 Symmetric diagonal choices

A simultaneous choice `M=N` does not represent the registered nested
hierarchy.  It also creates literal sum collisions

```text
q_i(M)+q_j(M)=q_j(M)+q_i(M),                         (3.4)
```

so the nominally distinct depth-two cells need not form the required
pairwise-separated graph row.  A diagonal subsequence with distinct scales
can realize a simultaneous cluster, but it does not change either ordered
iterated limit in (3.2).  Selecting such a cluster would replace, rather
than evaluate, the physical hierarchy.

---

## 4. Exact two-parameter cross-energy stress

Let `e_0,e_1` be orthonormal vectors in `R^2`.  For distinct positive
integers `M,N`, put

```text
x_(M,N)=e_0 if N>M,       x_(M,N)=e_1 if N<M,
y_(M,N)=x_(N,M).                                      (4.1)
```

Choose any unit vector at `M=N`; it plays no role in either iterated limit.
Then

```text
||x_(M,N)||=||y_(M,N)||=1,
y_(M,N)=x_(N,M),
<x_(M,N),y_(M,N)>=0             (M!=N).              (4.2)
```

Moreover

```text
O_M I_N x_(M,N)=e_0,
O_M I_N y_(M,N)=e_1,                                  (4.3)
```

whereas reversing the nesting interchanges `e_0,e_1`.  Thus finite
arm-swap covariance, equal one-arm norms and existence of both ordered
limits coexist with zero same-order cross energy.

The stress can be put at exactly the flat/diagonal normalization.  For a
word count `K`, let every column of

```text
A_(M,N)^L:R^K->R^2
```

equal `x_(M,N)/sqrt(K)`, and let every column of `A_(M,N)^R` equal
`y_(M,N)/sqrt(K)`.  With `e_K=K^(-1/2)1`,

```text
A_(M,N)^L e_K=x_(M,N),
A_(M,N)^R e_K=y_(M,N),

||A_(M,N)^L||_HS=||A_(M,N)^R||_HS=1,
K^(-1/2)||A_(M,N)^sharp||_HS ->0,                    (4.4)

Re <A_(M,N)^L e_K,A_(M,N)^R e_K>=0.                 (4.5)
```

Both matrices have rank one.  If desired, the involution exchanging
`e_0,e_1` implements the global arm swap.  Hence the following package is
still insufficient for cross FER:

```text
finite feature dimension;
rank-one side matrices;
equal positive side flat norms;
vanishing normalized Hilbert--Schmidt diagonal;
exact finite arm-swap/opposite-order covariance.
```

This is a limit-logic/Hilbert-space implication stress, not a one-`T`
counterexample.  Its purpose is to show that the missing condition is the
common-label marked-marginal identity (1.2), not a norm or symmetry estimate.

---

## 5. Minimal honest handoff

For the genuine R-749 catalogue there are two honest sufficient targets.

1. Construct a common marked extension satisfying (1.2) for the physical
   interleaved row.  Lemma 1.1 then gives FER with equality and no separate
   cross estimate remains.
2. Without such an extension, prove directly along infinitely many depths

   ```text
   liminf_d Re <A_d^L e_d,A_d^R e_d>>0,              (5.1)
   ```

   after first proving that the displayed factors are physically typed and
   that the word-diagonal term is `o(1)`.

The first target is stronger but conceptually cleaner: it states exactly
what the tempting one-arm marginal shortcut needs.  The second is the weak
scalar cross-FER gate.  Neither follows from R-425 arm exchange, R-438
uniform scalar symmetry, R-519 positivity, or R-730 signed-gap dispersion.

No multiple-mixing theorem and no counterexample is obtained here.
