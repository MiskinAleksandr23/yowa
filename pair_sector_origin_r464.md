# R-464: the literal origin of the cyclic all-pair sector

## 0. Scope and outcome

Fix `r=s+1>=5` and the literal ordered same-row hierarchy of R-151,
R-438, and R-446.  Write

```text
W_d=[r]^d,                 N=r^d,
H_d=L2_0(eta_d),
C_(a,d):H_d -> tensor_(i!=a)H_d                     (0.1)
```

for the target-`a` cochannel between the oldest innermost slabs.  The
first unclassified moment sector has two persistent cells in every slab.
It is tempting to regard a two-cell factor as `(X^2,mu^2,T times T)` and
repeat R-151.  This note carries out that attempt at the operator and
finite-graph levels.

There are four exact conclusions.

1. For every unordered pair address `e={u,v}`, the matched pair block is
   completely known.  Its compression is the tensor square of the base
   cochannel.  The remaining positive orthogonal term is a **pair
   leakage** `R_(a,e)`.  Vanishing of all these leakages would imply the
   desired diagonal pair-address support and the bound `O(N^(2-r))`.

2. R-151 transports pair leakage isometrically through every common
   outer prefix of `u` and `v`.  It does not annihilate the leakage at the
   first coordinate at which the two words split.  At that split the
   normalized finite pullback is

   ```text
   A(z) B(S^q z),             |q| -> infinity,        (0.2)
   ```

   rather than one fixed target vector.  The target and the remote
   residuals can all be weakly null.  The weak--strong argument in R-151
   has therefore become a weak--weak pairing, which need not vanish.

3. At depth two the cyclic pair pattern is the literal two-scale
   correlation

   ```text
   F_+(m,n)=int product_j
      f_j o T^(p_j(m)+p_j(n))
      g_j o T^(p_j(m)+p_(j+1)(n)) dmu.               (0.3)
   ```

   Commutativity transposes it to the reverse cycle with the two scale
   variables exchanged.  This relates the two *opposite* iterated
   limits; it does not identify them.  In every target orientation the
   chronological cyclic coefficient is an off-diagonal matrix
   coefficient of `R_(a,e)`.

4. The finite sign stress of R-459 can be strengthened so that every
   proper family of parallel rows and every proper family of parallel
   columns is already the appropriate tensor product of noisy-parity
   lines.  Thus it satisfies the exact matched two-line law and the
   tensor-square matched pair compression, while retaining a nonzero
   cyclic leakage.  The missing assertion is not parallel-line
   independence.  It is an interlevel one-orbit statement controlling
   the off-diagonal blocks.

No outer-face product law, double-limit interchange, or mixing of the
diagonal cluster system is assumed below.

---

## 1. Pair Hoeffding isometries and the exact matched block

Let `H_0=L2_0(mu)`.  For an unordered pair `e={u,v}` of distinct words in
`W_d`, choose one order once and for all and put

```text
K_e:H_0 tensor H_0 -> H_d,
K_e(f tensor g)=(J_u f)(J_v g).                      (1.1)
```

The tensor product is the Hilbert tensor product.  Every family of fewer
than `r` persistent cells is product.  Since the union of two distinct
pairs has three or four cells, this gives

```text
K_e^*K_f=1_(e=f) I.                                  (1.2)
```

If the pairs are disjoint, a singleton centered factor kills the inner
product.  If they share one cell, the two cells outside the intersection
are singleton centered factors.  This proves (1.2) first on algebraic
tensors and then by density.

For target role `a`, define the matched remote isometry

```text
L_(a,e)=tensor_(i!=a) K_e.                           (1.3)
```

The two complete role lines at addresses `u` and `v` have law

```text
lambda tensor lambda.                               (1.4)
```

Indeed, their source marginal in `eta_d` is `mu tensor mu`; the factor
action is `T times T`; and applying the same finite row of powers to two
independent coordinates gives the tensor product of the two finite graph
laws.  Passing to the selected row limit proves (1.4).  Consequently,
with only a canonical reordering of tensor legs suppressed,

```text
L_(a,e)^* C_(a,d) K_e
   =C_(a,0) tensor C_(a,0).                          (1.5)
```

Define the orthogonal pair leakage

```text
R_(a,e)
 =(I-L_(a,e)L_(a,e)^*) C_(a,d)K_e.                  (1.6)
```

Equations (1.5)--(1.6) give the Pythagorean posterior identity

```text
K_e^*C_(a,d)^*C_(a,d)K_e
 =P_(a,0) tensor P_(a,0)+R_(a,e)^*R_(a,e),           (1.7)

P_(a,0)=C_(a,0)^*C_(a,0).                           (1.8)
```

Thus the tensor square is a lower bound.  The extra term is positive and
contains exactly the information about a target pair which is available
from remote pair addresses not all equal to `e`.

---

## 2. What zero pair leakage would prove

The following conditional theorem records the exact strength of the
missing identity.

### Theorem 2.1 (pair rerooting under zero leakage)

Suppose that, at one depth `d`,

```text
R_(a,e)=0                                             (2.1)
```

for every target orientation `a` and every pair address `e`.  For a
remote tuple `bold e=(e_i)_(i!=a)`, put

```text
M_(a,bold e)=tensor_(i!=a)K_(e_i).                   (2.2)
```

Then

```text
C_(a,d)^*M_(a,bold e)=0
          unless all e_i are equal,                  (2.3)
```

and, if every `e_i=e`,

```text
C_(a,d)^*M_(a,(e,...,e))
 =K_e (C_(a,0) tensor C_(a,0))^*.                   (2.4)
```

#### Proof

Let

```text
V_d^(2)=orthogonal direct sum_e K_e(H_0 tensor H_0). (2.5)
```

Test `C_(a,d)^*M_(a,bold e)` against `h perpendicular V_d^(2)` and
reroot the same joining correlation at a remote role `b`.  Hypothesis
(2.1) and (1.5) say that

```text
C_(b,d)K_(e_b)
 =L_(b,e_b)(C_(b,0) tensor C_(b,0)).                 (2.6)
```

If another remote address differs from `e_b`, (1.2) kills that tensor
leg.  If all other remote addresses equal `e_b`, contraction of those
legs leaves a vector in `K_(e_b)(H_0 tensor H_0)` in the target-`a` leg,
which is orthogonal to `h`.  Hence the adjoint in (2.3) always lies in
`V_d^(2)`.

Projecting it with `K_e^*` and using (1.5) computes every component.
Orthogonality (1.2) makes the component zero unless every remote address
equals `e`; in the remaining case it gives (2.4).  This is exactly the
R-442 parastrophic argument with one-cell isometries replaced by pair
isometries.  QED.

### Corollary 2.2 (flat-pair attenuation)

Let `M=binom(N,2)`.  For bounded families of payloads `xi_i` in
`H_0 tensor H_0`, put

```text
v_i=(2/N)sum_e K_e xi_i.                             (2.7)
```

Under (2.1),

```text
|Delta_(eta_(d+1))(v_0,...,v_(r-1))|
 <=C_(r,xi) N^(2-r).                                (2.8)
```

Indeed, (2.3)--(2.4) and (1.2) give

```text
||C_(a,d)^* tensor_(i!=a)v_i||_2^2
 <=(2/N)^(2(r-1)) M product_(i!=a)||xi_i||_2^2
 =O_(r,xi)(N^(4-2r)).                               (2.9)
```

The norm of `v_a` is bounded uniformly by (1.2), so Cauchy--Schwarz gives
(2.8).  This is precisely the estimate needed for the `(2,...,2)` sector
in R-457/R-459.  It also shows why merely restating diagonal pair support
is theorem-strength: its proof is exactly the assertion `R_(a,e)=0`.

---

## 3. Exact common-prefix reduction and the first split

Let `c in [r]^ell` be a common outer prefix and let `e'={u',v'}` be a
pair in `W_(d-ell)`.  Denote the prefixed pair by

```text
ce'={cu',cv'}.                                       (3.1)
```

The pair embedding factors through the complete face:

```text
K_(ce')=J_c K_(e').                                  (3.2)
```

Arbitrary-face normalization in R-151, iterated through `c`, gives

```text
C_(a,d)J_c=J_c^(tensor s)C_(a,d-ell).                (3.3)
```

Combining (1.5)--(1.6) and (3.2)--(3.3) yields the exact leakage
transport law

```text
R_(a,ce')=J_c^(tensor s)R_(a,e').                    (3.4)
```

In particular,

```text
||R_(a,ce')z||_2=||R_(a,e')z||_2.                   (3.5)
```

Thus common outer coordinates neither create nor damp pair leakage.
They only make translated face copies.  Every distinct pair reduces to
one whose first two outer labels differ.  That first split is the exact
place where the one-cell R-151 proof ceases to apply.

To see it at the finite graph level, let

```text
(Omega,eta,S)=(Omega_(k-1),eta_(k-1),S_(k-1))       (3.6)
```

be the lower grid system, and suppose the split labels are `b!=c`.
After normalizing the marked row by `p_b(n)`, the target pair pullback has
the form

```text
z_n=A . U_S^(q_n)B,
q_n=p_c(n)-p_b(n),          |q_n| -> infinity.       (3.7)
```

For persistent single-cell bounded centered `A,B`, one has

```text
z_n ->0 weakly in L2(eta).                           (3.8)
```

If the two lower cell addresses are distinct, condition a test on their
`mu tensor mu` factor and use

```text
I tensor U_T^(q_n) -> I tensor Pi_constants          (3.9)
```

weakly; the centered second factor is killed.  If the addresses agree,
condition on that one coordinate and use twofold mixing of `T`.  Bounded
functions suffice, and density gives (3.8) on the pair Hoeffding sector.

Weak nullity is not enough.  In the R-151 single-face calculation the
normalization makes the target vector fixed, while one remote residual is
weakly null.  At a split pair the source correlation has the schematic
form

```text
lim_n <C_(a,k-1) z_n,
             Q_(1,n) tensor ... tensor Q_(s,n)>.     (3.10)
```

Both entries in (3.10) move.  Several `Q_(i,n)` may also be weakly null.
A bounded operator does not turn weak convergence into norm convergence,
and the scalar product of two weakly null unit sequences can remain one.
This is the first failed line in a pair-factor replay of R-151.

---

## 4. Why the `T times T` hierarchy is the wrong rematching

The product automorphism

```text
T^(2)=T times T on (X^2,mu^2)                        (4.1)
```

is mixing.  Its graph joining along the marked row is

```text
lambda tensor lambda,                               (4.2)
```

and its complete ordered hierarchy is

```text
eta_d tensor eta_d.                                  (4.3)
```

This is the hierarchy of two independent complete grids.  A pair
`(x_u,x_v)` inside one grid has the same one-time marginal `mu^2`, but it
is obtained at its first split from the moving graph source

```text
x -> (T^(p_b(n))x,T^(p_c(n))x).                     (4.4)
```

The two constructions agree on the matched compression (1.5), because
two fixed persistent address lines start from an independent pair.  They
do not agree on conditional expectations against the rest of the one
grid.  Passing from (4.3) to the within-grid pair factor is the
independent-to-common rematching audited in R-434, R-449, and R-457.
There is no state-preserving retraction which licenses replacing (3.10)
by the R-151 calculation for (4.3).

Equivalently, an aligned pair projection determines

```text
L_(a,e)^*C_(a,d)K_e,                                 (4.5)
```

but it does not determine the orthogonal component (1.6).  Treating
`pi_e:eta_d->mu^2` as a literal R-151 face silently asserts that this
orthogonal component is zero.

---

## 5. The literal cyclic two-scale coefficient

All labels below are read modulo `r`.  At depth two, put

```text
e_j={j,j+1}.                                         (5.1)
```

For bounded centered `f_j,g_j`, define

```text
F_+(m,n)
 =int_X product_(j in [r])
    f_j(T^(p_j(m)+p_j(n))x)
    g_j(T^(p_j(m)+p_(j+1)(n))x)dmu(x).               (5.2)
```

The chronological hierarchy coefficient is

```text
L_+=lim_(n->omega)lim_(m->omega)F_+(m,n).            (5.3)
```

Taking the inner limit first gives the exact cluster-system formula

```text
L_+=lim_(n->omega)int_(X^r)
 product_j f_j(T^(p_j(n))x_j)
           g_j(T^(p_(j+1)(n))x_j) dlambda(x).        (5.4)
```

No marginal in (5.4) is proper: all `r` coordinates of `lambda` occur.

Let `K_(e_j)` use the order `(j,j+1)`.  For every target role `a`, (5.3)
is

```text
L_+
 =<C_(a,1)K_(e_a)(f_a tensor g_a),
       tensor_(j!=a)K_(e_j)(f_j tensor g_j)>.         (5.5)
```

The addresses `e_j` are distinct.  The matched term in (1.5) is therefore
orthogonal to the remote tensor in (5.5), and

```text
L_+
 =<R_(a,e_a)(f_a tensor g_a),
       tensor_(j!=a)K_(e_j)(f_j tensor g_j)>.         (5.6)
```

This holds for **every** target orientation `a`.  Rerooting supplies all
flattening contractions, but it does not make the common scalar in (5.6)
zero.

There is an exact transpose identity.  If all payloads equal one real
function `h`, define the reverse-cycle array

```text
F_-(m,n)
 =int_X product_j
    h(T^(p_j(m)+p_j(n))x)
    h(T^(p_j(m)+p_(j-1)(n))x)dmu(x).                 (5.7)
```

Integer addition and the relabeling of the off-diagonal factors give

```text
F_+(m,n)=F_-(n,m).                                   (5.8)
```

For role-dependent payloads the same statement holds after sending the
second payload in role `j` to role `j+1`.  Therefore

```text
lim_n lim_m F_+(m,n)=lim_n lim_m F_-(n,m).           (5.9)
```

The right side is the reverse Fubini order for `F_-`, not its
chronological hierarchy value `lim_n lim_m F_-(m,n)`.  A bounded double
array need not have equal Fubini limits.  Thus transpose and
commutativity record a genuine one-`T` compatibility, but they do not
annihilate the cycle.

Arbitrary-face normalization does not alter this conclusion.  Choosing
any target and subtracting either endpoint fixes at most one of its two
factors.  The other target factor and the remote split factors remain
moving, so every orientation returns to (3.10).

---

## 6. A stronger finite cyclic stress

Let `x_(ij)` be fair signs, `i,j in Z/rZ`, and put

```text
R_i=product_j x_(ij),
Q_j=product_i x_(ij),
E=product_j x_(j,j)x_(j+1,j).                        (6.1)
```

Choose `rho,delta` so that

```text
2(1-|rho|)^r-1>|delta|>0.                            (6.2)
```

In particular `|rho|<1-2^(-1/r)`.  Relative to uniform counting measure,
define

```text
D(x)=product_i(1+rho R_i)
    +product_j(1+rho Q_j)-1+delta E.                 (6.3)
```

This is a strictly positive probability density.  Each product in (6.3) is at
least `(1-|rho|)^r`, so (6.2) proves nonnegativity.  Fourier orthogonality
gives integral one.

The model has the following exact properties.

1. Integrating out any nonempty family of rows kills every nonconstant
   column-syndrome character and kills `E`.  Hence every proper row
   family has density

   ```text
   product_(i in A)(1+rho R_i).                      (6.4)
   ```

   Thus the retained row lines are independent noisy-parity lines.

2. The transposed statement holds for every proper family of columns.
   In particular, every two parallel lines have law

   ```text
   lambda_rho tensor lambda_rho.                     (6.5)
   ```

3. Every nonconstant character in the first two terms of (6.3) has
   weight at least `r`, and `E` has weight `2r`.  Every family of fewer
   than `r` cells is therefore iid fair.  The normalized complete-cell
   sum has the same fourth moment `3-2/r^2` as under the uniform law.

4. In either row or column orientation, the one-cell cochannel block is
   exactly the noisy-parity block with coefficient `rho`, and it has no
   off-address residual.  For a matched pair of row addresses, the top
   pair block has coefficient `rho^2`; this is exactly

   ```text
   C_0 tensor C_0.                                   (6.6)
   ```

5. Nevertheless,

   ```text
   E_D E=delta.                                      (6.7)
   ```

   Relative to columns as the innermost roles, (6.7) uses the cyclic
   pairs `{j,j+1}`.  Relative to rows it uses the reverse cyclic pairs
   `{i,i-1}`.  It is an off-diagonal pair leakage in every target
   flattening.

The verification is coefficientwise.  For example, retaining two rows
`a,b` leaves

```text
(1+rho R_a)(1+rho R_b),                              (6.8)
```

so the matched pair character `R_aR_b` has coefficient `rho^2`.  The
cyclic character `E` is distinct from every union of complete rows or
complete columns when `r>=5`, and hence remains the independent
coefficient `delta`.

This strengthens the R-459 stress at precisely the point supplied by
literal graph provenance in (1.4).  It is still only a finite static
array; it does not supply the interlevel graph maps of one automorphism.
Its role is sharper: proper slabs in both directions, all proper
parallel-line tensor products, subcritical cell independence, the exact
one-cell identities, and the exact matched pair tensor square still do
not imply zero pair leakage.

---

## 7. Recursive and aggregation audit

Equation (3.4) classifies everything that R-151 alone does to a pair.
If the two words share `ell` outer symbols, their response is an
isometric common-face copy of a first-split response at depth `d-ell`.
At depth two the cyclic pairs (5.1) split immediately, so no common-prefix
reduction applies.

For the flat pair vector, the fraction of unordered pairs lying inside a
single newest outer face tends to `1/r`; the complementary fraction tends
to `1-1/r`.  The former part reduces to the preceding depth by (3.4),
while the latter consists of fresh first-split leakages.  Contractivity
alone permits the latter part to have order-one norm.  Consequently the
prefix recursion gives no depth-decaying recurrence for the flat vector.

All exact known estimates remain compatible:

```text
matched blocks:             fixed by (1.5),
off-diagonal blocks:        contained in R_(a,e),
all target flattenings:     contractions by (5.6),
common prefixes:            isometric copies by (3.4),
axis transpose:             opposite limits by (5.8),
pair posterior:             positive split (1.7).     (7.1)
```

None of these statements permits summing the off-diagonal blocks as if
they were orthogonal in their output legs.  That extra orthogonality is
exactly what Theorem 2.1 would create from `R_(a,e)=0`.

---

## 8. Registry verdict

* **Strongest exact origin lemma:** pair leakage is transported, without
  loss, through every common outer prefix; matched pair compression is
  the tensor square of the base cochannel.
* **Exact first unresolved identity:** at a first split `b!=c`, prove
  that the weak--weak limit (3.10) has no component outside the matched
  pair factor, equivalently `R_(a,e)=0` or a weaker flat cancellation
  sufficient for (2.8).
* **Strength relative to the conjecture:** pointwise zero leakage is
  stronger than necessary; decay of its flat matrix coefficient is the
  exact order-`2r` frontier.  Neither statement follows from the current
  R-151/R-442 package.
* **Concrete tests:** depth-two forward/reverse cycles, every target
  rerooting, hard and noisy parity matched blocks, and the full-support
  density (6.3).
* **Unanswered adversarial objection:** a literal one-`T` hierarchy has
  the opposite-limit compatibility (5.8)--(5.9), which the static model
  does not encode as a second hierarchy law.  No argument above converts
  that compatibility into zero chronological leakage without a
  double-limit or compactness theorem of the missing strength.
