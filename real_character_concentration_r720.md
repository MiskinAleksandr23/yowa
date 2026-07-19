# R-720 — real character concentration after projective control

## 0. Verdict

The commutative branch left by the matrix-square classification has an
exact conditional endpoint.  Let `f` be a real, centered, unit vector.
Assume that its one-dimensional Peter--Weyl part is nonzero and has finite
`ell1` mass, and write

```text
P_1 f=sum_chi c_chi chi,
w=sum_chi |c_chi|^2>0,
0<L=sum_chi |c_chi|<infinity,
M=sup_chi |c_chi|.                                  (0.1)
```

Then

```text
M>=w/L.                                              (0.2)
```

The supremum `M` is attained.  If `w/L>1/sqrt(2)`, a maximizing character
is self-conjugate.  It is
therefore `{+1,-1}`-valued (order at most two), and centering of `f`
excludes the trivial character.  For its sign `sigma in {+1,-1}`,

```text
||f-sigma chi||_2^2=2-2M<=2(1-w/L).                 (0.3)
```

In the notation of the R-716 matrix-block formula, if

```text
beta=delta_square(f)^2,
zeta>=0,                 L<=1+zeta,                 (0.4)
```

then

```text
w>=1-(2/3)beta,
M>=[1-(2/3)beta]/(1+zeta).                          (0.5)
```

Whenever the last ratio is greater than `1/sqrt(2)`, one nontrivial
order-two character satisfies

```text
||f-sigma chi||_2^2
 <=2[zeta+(2/3)beta]/(1+zeta).                      (0.6)
```

Thus a projective/`ell1` bound tending to one, together with a vanishing
matrix-square defect, really does select an abstract real hard sign line.
It becomes a valid input to the R-703/R-709 physical terminal only under
the full additional coherent-line, fair-cube, same-`T` hierarchy and
branch-specific address hypotheses listed in Section 4.

Those physical hypotheses are not consequences of (0.1)--(0.6).  R-720
does not prove the missing projective bound and does not turn an abstract
complex Peter--Weyl coefficient into a physical fair-cube quadratic.

The threshold is sharp.  If `chi` is a non-real one-dimensional character,

```text
f=(chi+conjugate(chi))/sqrt(2)                       (0.7)
```

is real, centered, unit, has zero matrix-square defect, and has
`w=1,L=sqrt(2),M=1/sqrt(2)`, but no selected character is self-conjugate.
The diffuse order-two example with `N` equal coefficients has
`w=1,L=sqrt(N),M=1/sqrt(N)` and shows why some projective control is
indispensable.

---

## 1. The elementary concentration inequality

Use the Fourier and Hilbert-space convention

```text
c_chi=<chi,f>=integral conjugate(chi) f,
<u,v> is conjugate-linear in u.                      (1.1)
```

Since `|c_chi|<=M`,

```text
w=sum_chi |c_chi|^2
 <=M sum_chi |c_chi|=ML.                            (1.2)
```

This proves (0.2).  There is no assertion when the one-dimensional part
vanishes (`w=L=0`).  More generally the displayed theorem assumes
`0<L<infinity`; in a finite coefficient field this is automatic once
`w>0`.

The supremum `M` is attained.  Indeed an `ell2` family has countable
support.  If `M>0` were not attained, the definition of the supremum would
produce infinitely many distinct coefficients larger than `M/2`,
contradicting square summability.  Since `w>0`, also `M>0`.

If `f` is real, Fourier conjugation gives

```text
c_(conjugate chi)=conjugate(c_chi).                 (1.3)
```

Suppose a maximizing `chi` were not self-conjugate.  Then `chi` and
`conjugate chi` are distinct orthogonal characters, both with coefficient
modulus `M`.  Since `||f||_2=1`,

```text
1>=w>=2M^2,                                         (1.4)
```

so `M<=1/sqrt(2)`.  Therefore `M>1/sqrt(2)` forces a
self-conjugate maximizer.

A unitary character satisfying `chi=conjugate chi` has real values on the
unit circle, hence values in `{+1,-1}` and `chi^2=1`.  Its coefficient is
real by (1.1).  Choose `sigma=sign(c_chi)`.  Orthogonality gives exactly

```text
||f-sigma chi||_2^2
 =||f||_2^2+||chi||_2^2-2|c_chi|=2-2M.              (1.5)
```

The trivial character cannot maximize in the centered setting because
its coefficient is `integral f=0`.  Equations (1.2)--(1.5) prove
(0.2)--(0.3).

---

## 2. Inserting the matrix-square mass bound

For a finite-group coefficient field, R-716's exact independent square
formula is

```text
beta=2 sum_pi (1-d_pi^(-2))||P_pi f||_2^2.          (2.1)
```

Every block with `d_pi>=2` has `1-d_pi^(-2)>=3/4`.
Therefore its total mass is at most `(2/3)beta`, and the mass in
one-dimensional characters obeys

```text
w>=1-(2/3)beta.                                     (2.2)
```

Combining (2.2) with `L<=1+zeta` and (0.2) proves (0.5).  If its right
side is strictly larger than `1/sqrt(2)`, Section 1 supplies a nontrivial
order-two character.  Finally

```text
2(1-M)
 <=2{1-[1-(2/3)beta]/(1+zeta)}
 =2[zeta+(2/3)beta]/(1+zeta),                       (2.3)
```

which proves (0.6).

No finite-group dimension is present in (2.2)--(2.3).  The only strict
threshold is the sharp real/conjugate-pair boundary.

---

## 3. Why `L` is the exact diagonal projective mass

Let `s>=2` and consider the one-dimensional remote tensor

```text
T_1=sum_chi c_chi chi^(tensor s).                   (3.1)
```

If `L<infinity`, its displayed expansion gives `||T_1||_pi<=L`.  For the
reverse inequality, never form an infinite tensor with unit-modulus
coefficients.  For each finite set `F` of nonzero coefficients define the
finite diagonal phase tensor

```text
S_F=sum_(chi in F) [c_chi/|c_chi|] chi^(tensor s).  (3.2)
```

For unit vectors `h_1,...,h_s`, let `a_(j,chi)` be their character
coefficients.  Generalized Holder and `||a_j||_s<=||a_j||_2<=1` give

```text
|<S_F,h_1 tensor...tensor h_s>|
 <=sum_(chi in F) product_j |a_(j,chi)|
 <=product_j ||a_j||_s<=1.                          (3.3)
```

Hence `||S_F||_epsilon<=1`.  With the conjugate-linear-first convention
from (1.1), the displayed phase is the correct one and

```text
<S_F,T_1>=sum_(chi in F)|c_chi|.                    (3.3a)
```

Projective/injective duality and then the supremum over finite `F` give

```text
||T_1||_pi=L.                                       (3.4)
```

This is an equality of extended norms.  If `L=infinity`, the Hilbert
tensor (3.1) is not in the projective tensor product; no infinite
`S_F`-limit is asserted.  Conversely, any finite projective upper bound
forces `L<infinity`, after which the upper expansion and the finite-
truncation lower bound prove (3.4) in the ordinary projective space.

Thus the assumed bound in (0.4) is precisely a projective-mass bound on
the diagonal character coalgebra.  If `T_1` is obtained by contractive
factorwise projection from a larger remote tensor, the same bound follows
from an upper bound on that larger tensor's projective norm.

Equation (3.4) also diagnoses both sharp stresses:

```text
non-real conjugate pair:       ||T_1||_pi=sqrt(2),
N diffuse order-two lines:     ||T_1||_pi=sqrt(N).  (3.5)
```

---

## 4. Physical terminal scope

An abstract order-two character is not, merely by being representable as
one quadratic with some injective support, an input to R-709.  The
conditional physical feed requires all of the following on one common
`r`-role law.

1. The law is the actual proper-product row of a literal recursively
   proper ordered same-`T` hierarchy, with arbitrary-face projectivity.
2. On honest finite fair exposed address cubes, the selected line is an
   exact real sign-valued normalized homogeneous degree-two function made
   from copies of one fixed centered one-cell Walsh payload.
3. The line occupies the actual oldest-role cochannel and obeys the
   coherent coalgebra/line relation in every target orientation required
   for rerooting.  A global sign must be absorbed consistently into the
   orientation of that relation; one oldest-target tensor is not enough.
4. In the all-monomial branch, the physical supports retain global
   `2r`-address injectivity.  In the frustrated-C4 branch, one instead
   needs the common-payload four pulls and physical rerootability used by
   R-707/R-709; injectivity is not a substitute for those hypotheses.

Under item 2, R-703 classifies the selected sign as a pair monomial or a
frustrated four-cycle.  Items 1, 3, and 4 are then the normative physical
hypotheses under which R-700/R-707/R-709 exclude that hard line for every
fixed `r>=5`.

Without this list, an order-two character may live in an unrelated factor
algebra or an abstract finite model.  R-720 supplies no map from that
algebra to the physical pair-address cube, no coherent all-orientation
line law, and no one-`T` off-diagonal origin.  It is therefore a
conditional character-selection lemma, not an exposure theorem.

The revised open chain is exact:

```text
origin-generated physical response
 -> coherent coefficient field
 -> projective mass L<=1+o(1)
 -> one nontrivial real sign line by R-720
 -> honest physical quadratic representation + coherent line laws
 -> R-709 normative hierarchy + branch-specific address/reroot typing
 -> contradiction.                                  (4.1)
```

Only the character-selection arrow from the two quantitative bounds to
the nontrivial sign is proved here.  Origin exposure, coherent closure,
the projective bound, the physical representation/line laws, and the
normative branch-specific hierarchy remain open.

**Status.** Real character-selection endpoint proved conditionally on
projective control and physical typing.  No full multiple-mixing proof is
claimed.
