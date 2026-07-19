# Independent hostile audit of R-720 — real character concentration

Frozen primary artifacts:

```text
real_character_concentration_r720.md
SHA-256 225141cb49742766bf0fe859941dd7159225e6ba54853265dde3a57b8f4bc522

verify_r720_real_character_concentration.py
SHA-256 7ed3f2d31e53189a89c65f63701ffc7b6081bc84fc47a2108b1158fcf41f91b5
```

## 0. Verdict

**ACCEPT after the pre-freeze repairs.**

The repaired scalar theorem is correct.  For a real centered unit vector,
finite nonzero one-dimensional coefficient mass

```text
w=sum_chi |c_chi|^2>0,
L=sum_chi |c_chi| in (0,infinity),
M=sup_chi |c_chi|,
```

satisfies `M>=w/L`, and the supremum is attained.  If `w/L>1/sqrt(2)`,
one maximizing character is self-conjugate, nontrivial, and order two.  With
the correct global sign its line is at squared `L2` distance at most

```text
2(1-w/L)
```

from `f`.

R-716's block formula supplies exactly

```text
w>=1-(2/3)beta,
beta=delta_square(f)^2,
```

and the coefficient `2/3` is sharp on a two-dimensional block.  Under the
explicit repaired domain `zeta>=0`, `L<=1+zeta`, the stated coefficient and
distance bounds follow.

The complex projective calculation is also correct after its repair.  The
phase `c_chi/|c_chi|` is the right displayed phase for the convention
`<u,v>=integral conjugate(u)v`; the conjugation occurs because the phase
tensor is in the first Hilbert slot.  For an infinite character family one
must use finite phase tensors and then take a supremum.  The frozen primary
now does exactly that and never asserts convergence of the generally
non-Hilbert infinite unit-phase tensor.

Finally, the repaired physical scope matches R-703/R-708/R-709.  R-720
selects only an abstract real sign line.  A terminal contradiction still
requires the coherent physical cochannel relation, honest finite fair
address cubes, one fixed centered cell-Walsh payload, the literal
recursively proper ordered same-`T` hierarchy with arbitrary-face
projectivity, and the branch-specific monomial-injectivity or C4-rerooting
hypothesis.  None is inferred from character concentration.

No further repair is required.  The result is a completed **conditional
character-selection lemma**, not the missing coefficient-field exposure,
projective bound, physical representation theorem, or multiple-mixing
proof.

---

## 1. Infinite character index and attainment of the maximum

An `ell2` family over an arbitrary index set has countable support.  Indeed,
for every positive integer `n`, only finitely many coefficients can have
modulus at least `1/n`; the nonzero support is their countable union.

Since `w>0`, the supremum `M` is positive.  If it were not attained, then
there would be infinitely many distinct indices with

```text
|c_chi|>M/2.
```

Otherwise the maximum of the finitely many coefficients above `M/2`,
together with the bound `M/2` on the rest, would be strictly below the
supremum.  Infinitely many terms above `M/2` contradict square summability.
Thus `M=max|c_chi|` after the supremum has been defined.

The elementary estimate is now literal:

```text
w=sum_chi |c_chi|^2
 <=M sum_chi |c_chi|=ML.                              (1.1)
```

The repaired primary correctly excludes `w=L=0`; no ratio or selected line
exists in that case.  A finite projective upper bound later forces
`L<infinity`, so the `ell1` premise is exactly the intended concentration
domain rather than a hidden automatic property of every `ell2` vector.

---

## 2. Reality, conjugate pairs, and the sharp threshold

With

```text
c_chi=<chi,f>=integral conjugate(chi)f,
```

reality of `f` gives

```text
c_(conjugate chi)=conjugate(c_chi).                  (2.1)
```

If a maximizing character is not self-conjugate, its conjugate is a
distinct orthogonal character with the same coefficient modulus.  Hence

```text
1=||f||_2^2>=w>=2M^2.                               (2.2)
```

Thus `M>1/sqrt(2)` forces a self-conjugate maximizer.  Such a unitary
character is real-valued on the unit circle, hence `{+1,-1}`-valued and of
order at most two.  Its coefficient is real.  Centering gives
`c_trivial=integral f=0`, while the maximizing coefficient is nonzero, so
the selected character is nontrivial and has order exactly two.

For `sigma=sign(c_chi)`, the Hilbert convention gives

```text
||f-sigma chi||_2^2=2-2|c_chi|=2-2M
 <=2(1-w/L).                                         (2.3)
```

The strict threshold is sharp.  On any finite group with a non-real
one-dimensional character, for example `C_4`,

```text
f=(chi+conjugate(chi))/sqrt(2)
```

is real, centered and unit, has two coefficients of modulus `1/sqrt(2)`,
and has no self-conjugate maximizing coefficient.  All its mass is in
one-dimensional blocks, so its matrix-square defect is zero.  Equality at
`1/sqrt(2)` therefore cannot be admitted.

---

## 3. The R-716 block-mass constant and the `zeta` ledger

For the exact finite-group matrix square,

```text
beta=2 sum_pi (1-d_pi^(-2))||P_pi f||_2^2.          (3.1)
```

Every nonabelian block has `d_pi>=2` and therefore contributes at least

```text
2(1-1/4)=3/2
```

times its `L2` mass.  If `m_nonab` is the total nonabelian mass, then

```text
m_nonab<=(2/3)beta,
w=1-m_nonab>=1-(2/3)beta.                            (3.2)
```

The constant is attained by a vector wholly inside a two-dimensional
block, so it cannot be improved in this argument.

Let `zeta>=0` and `L<=1+zeta`.  If the lower bound in (3.2) is nonnegative,

```text
M>=w/L
 >=[1-(2/3)beta]/(1+zeta).                           (3.3)
```

If it is negative, (3.3) is trivially true because `M>=0`.  In the only
case used for selection, its right side is greater than `1/sqrt(2)` and is
therefore positive.  Substitution into (2.3) gives exactly

```text
||f-sigma chi||_2^2
 <=2[zeta+(2/3)beta]/(1+zeta).                       (3.4)
```

The repaired `zeta>=0` clause makes the denominator and the interpretation
as projective excess explicit.

---

## 4. Complex projective/injective duality

Let `s>=2` and

```text
T_1=sum_chi c_chi chi^(tensor s).
```

If `L<infinity`, its displayed decomposition gives `||T_1||_pi<=L`.
For a finite coefficient set `F`, define

```text
S_F=sum_(chi in F)(c_chi/|c_chi|)chi^(tensor s).     (4.1)
```

Write `a_(j,chi)=<chi,h_j>` for unit `h_j`.  Bessel and generalized Holder
give

```text
|<S_F,h_1 tensor...tensor h_s>|
 <=sum_(chi in F)product_j|a_(j,chi)|
 <=product_j||a_j||_(ell_s)
 <=product_j||a_j||_(ell_2)<=1.                     (4.2)
```

Thus `||S_F||_epsilon<=1`.  Because the Hilbert product is conjugate-linear
in its first slot,

```text
<S_F,T_1>
 =sum_(chi in F)conjugate(c_chi/|c_chi|)c_chi
 =sum_(chi in F)|c_chi|.                             (4.3)
```

Projective/injective duality and the supremum over finite `F` yield

```text
||T_1||_pi>=L.                                       (4.4)
```

Together with the displayed upper decomposition this proves equality.
For `L=infinity`, the finite certificates force infinite extended
projective norm.  The formal infinite tensor with coefficients of modulus
one need not have finite Hilbert norm and is never used.

Factorwise orthogonal projection is contractive on each Hilbert factor and
hence on the projective tensor product.  Therefore, when `T_1` is the
one-dimensional factorwise projection of a larger remote tensor, any
projective upper bound on the latter gives the same bound on `L`.  This is
the exact conditional bridge claimed by R-720; it does not prove that such
a bound follows from the one-`T` hierarchy.

---

## 5. Physical terminal scope

The R-703 classifier applies after, and only after, the selected character
has an exact representation as a normalized homogeneous degree-two
function on an honest finite unbiased cube.  Self-conjugacy then makes the
represented function a sign, so R-703 gives exactly a signed pair monomial
or a frustrated signed four-cycle.

That classification alone has no dynamical consequence.  The static law

```text
d lambda/d beta=1+sigma product_(i<r)H_i             (5.1)
```

on independent fair role cubes has every proper role marginal product and
satisfies `product_iH_i=sigma` on its support.  It may use formally
injective monomials or a C4.  It is not contradicted by R-700/R-707/R-709,
because it need not be an oldest-slab law in their recursively proper
ordered same-source hierarchy.

The repaired R-720 scope now retains every necessary firewall:

1. one common proper-product `r`-role law in the literal recursively proper
   ordered same-`T` hierarchy, with arbitrary-face projectivity;
2. honest finite fair exposed address cubes made from copies of one fixed
   centered one-cell Walsh payload;
3. an actual oldest-role coherent character line law in every target
   orientation needed for physical rerooting;
4. global `2r`-address injectivity in the all-monomial branch; and
5. common-payload four pulls and physical target rerooting in the C4
   branch, where injectivity is not a replacement.

The coefficient orientation is also harmless but must be tracked.  If
`q=sigma chi` and the exact character coalgebra has
`calC chi=chi^(tensor s)`, then

```text
calC q=sigma^(1-s) q^(tensor s).                     (5.2)
```

The scalar `sigma^(1-s)` is absorbed into the allowed sign of the physical
product relation.  It does not turn `sigma chi` itself into a group
character.

R-708 proves calibrated coercivity only after one common physically typed
rank-one correlation has been exposed; R-720 does not supply that exposure.
R-709 proves a contradiction only under the full normative hierarchy and
the appropriate terminal branch hypothesis; R-720 does not supply those
either.  The repaired open chain records both missing steps separately.

---

## 6. Independent checker and final classification

The independent checker

```text
verify_audit_r720_real_character_concentration.py
```

imports no primary code.  It verifies with exact rational or Gaussian-
rational arithmetic:

1. concentration and an attained maximum in finite and summable diagonal
   ledgers;
2. exact Fourier conjugation on `C_4`, centering, self-conjugate indices,
   and the sharp non-real conjugate pair;
3. the strict `1/sqrt(2)` firewall and the `L2` distance bound;
4. the `3/2` nonabelian block floor and sharp `2/3` mass constant;
5. the `beta,zeta` coefficient and distance formulas;
6. the conjugate-linear-first complex phase pairing on every finite
   truncation, plus exact Holder power inequalities;
7. divergence of the forbidden infinite unit-phase Hilbert tensor while
   the coefficient tensor remains `ell2` and `ell1`;
8. the global-sign orientation in a character line law;
9. the canonical monomial/C4 signs; and
10. the static proper-product hard-law firewall showing why the normative
    same-`T` hierarchy cannot be omitted.

The repaired primary checker, primary manifest, independent checker, and
independent manifest all pass.

**Final classification: ACCEPT.**  Register R-720 as the sharp real
character-selection endpoint conditional on a finite projective mass.
Do not register it as coherent coefficient-field exposure, derivation of
the projective bound, physical quadratic realization, the R-708 rank-one
exposure wall, the R-709 normative terminal hypotheses, or a proof of
multiple mixing.
