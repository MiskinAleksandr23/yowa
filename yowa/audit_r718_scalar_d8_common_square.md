# Independent hostile audit of R-718

Frozen primary artifacts:

```text
scalar_d8_common_square_r718.md
SHA-256 6f286cfc229e80f26433a6c751a191dd552f9b8e02aba48000c850fbedd55dc9

verify_r718_scalar_d8_common_square.py
SHA-256 c2e7e1d7db6d93c2a9fac3157fedd0bef2247fca85d129d058771e846d5d1474
```

The primary manifest and primary checker passed before this audit was
frozen.

## Verdict: ACCEPT for the universal scalar common-square bound

The frozen R-718 theorem is correct.  For one positive `3 by 3` law of
common `D8`-valued variables, iid Haar `2 by 2` interior, and Haar-product
pair marginals on every row and column,

```text
sum_(six lines)(1-c_l)>=1/16,
average_l c_l<=95/96,
min_l c_l<=95/96.                                   (0.1)
```

The proof needs only a pointwise boundary obstruction and line
normalization.  It does not assume independent boundary completions or a
full matrix-block score.

The constant `95/96` is a certified universal upper bound, not a claimed
optimum under all pair-marginal constraints.  Uniformly mixing all
pointwise minimizers fails those constraints, so pointwise sharpness does
not by itself prove global attainment.  Determining the true constrained
optimum is a separate finite LP and remains unresolved here; it does not
affect (0.1).

No fatal or scope flaw was found.  The theorem correctly requires a hidden
group-valued coherent square and explicitly excludes arbitrary scalar
channels without such a lift.

---

## 1. Independent signed-permutation calculation

Parameterize the eight group elements by

```text
(p,a,b),                    p in {0,1}, a,b in {+-1},

p=0: [[a,0],[0,b]],         p=1: [[0,b],[a,0]].      (1.1)
```

Direct multiplication is

```text
(p,a,b)(q,c,d)
 =(p xor q,
   c(a if q=0 else b),
   d(b if q=0 else a)).                              (1.2)
```

For `z(g)=rho(g)_11`,

```text
z(p,a,b)=a if p=0, and 0 if p=1.                    (1.3)
```

Thus Haar measure gives masses `1/4,1/2,1/4` on `-1,0,1`, respectively,
and `Q=sqrt(2)z` is centered with unit second moment.

For scalar values `x,y`, exact enumeration from (1.2) gives

```text
F(x,y)={xy}       if x,y are nonzero,
F(x,y)={0}        if exactly one is zero,
F(0,0)={-1,1}.                                      (1.4)
```

The audit checker reconstructs the group from (1.1)--(1.2), verifies
associativity and inverses, and obtains (1.3)--(1.4) without importing the
primary checker.

---

## 2. Exact exceptional set

For iid interior `(A,B,C,D)`, put

```text
r_1=z(AB), r_2=z(CD), t_1=z(AC), t_2=z(BD).          (2.1)
```

Zero inner error would force the outer row and column scalar products into

```text
F(r_1,r_2),                 F(t_1,t_2).              (2.2)
```

The two fibres are disjoint exactly when all four interior elements are
swap-type and

```text
det(B)=-det(C).                                      (2.3)
```

Indeed, for (1.1), `det(p,a,b)=(-1)^p ab`.  Exhausting all `8^4` interiors
shows that (2.3) has exactly `128` atoms.  The two fibre orientations are

```text
({-1},{1}) on 64 atoms,       ({1},{-1}) on 64 atoms. (2.4)
```

Hence the exceptional probability is exactly `128/4096=1/32`.

---

## 3. Pointwise minimum and normalization

Write the four boundary targets as `L_1,L_2,T_1,T_2` and the common corner
as `Z_0`.  The raw scalar cost is

```text
E_z=sum_(four inner lines)(z(boundary)-target)^2
   +(z(Z_0)-z(L_1L_2))^2
   +(z(Z_0)-z(T_1T_2))^2.                            (3.1)
```

On a nonexceptional atom the two fibres in (2.2) intersect, so the minimum
is zero.  On an exceptional atom, retaining all four unit inner values
forces opposite outer signs; choosing corner scalar zero costs two.  If an
inner value is changed, the cheapest change is unit-to-zero at cost one,
after which the remaining corner mismatch costs at least one.  Two changes
already cost at least two.  Therefore

```text
min E_z=0 on 3968 atoms,
min E_z=2 on 128 atoms.                              (3.2)
```

Independent exhaustive minimization over every arising target pattern and
all `8^5` group-valued boundaries confirms (3.2).  On each exceptional
pattern it finds `464` minimizing boundary quadruples and `592` choices
when the optimized corner is counted by its scalar value.  If distinct
group elements in one corner-scalar fibre are counted separately, the
number is `1984`; this multiplicity has no role in the theorem.

Because `Q=sqrt(2)z`, (3.2) implies

```text
E sum_l [Q(target_l)-Q(remote product_l)]^2
 >=2 * 2 * 128/4096=1/8.                             (3.3)
```

Every pair marginal on a line is Haar product.  Hence its target is Haar,
its ordered remote product is Haar, and both corresponding `Q` variables
have squared norm one.  Consequently

```text
E[Q(T)-Q(UV)]^2=2(1-c_l).                            (3.4)
```

Summing (3.4) and applying (3.3) proves (0.1) with no missing factor.

---

## 4. Full pair-marginal constraints and sharpness boundary

The feasible class is nonempty.  For every iid interior, the literal
row-first completion

```text
L_1=AB, L_2=CD, T_1=AC, T_2=BD,
Z_0=(AB)(CD)                                         (4.1)
```

defines one positive law.  Exact enumeration verifies that all eighteen
pair marginals from the six line triples are Haar product.  Its raw total
cost is `3/4`, so it is only a feasibility witness, not an optimizer.

Attaining the pointwise expectation `1/16` would require a coupling
supported entirely on the pointwise minimizers while simultaneously
meeting the same eighteen pair marginals.  The tempting law which,
conditional on each interior, is uniform over all its minimizers does not
work: the independent checker computes its pair marginals exactly and
finds a deviation greater than `1/1000` from Haar product for the
`(T_2,Z_0)` pair.

This failure is not a proof that `95/96` is unattainable; nonuniform
weights could behave differently.  It shows why the primary correctly
stops at a universal upper bound.  A primal feasible optimizer or a dual
LP certificate would be required for a sharpness claim.

---

## 5. Scope firewall

The pointwise comparison in (3.1) uses the same five boundary group
variables and one common corner for both ordered completions.  It also uses
literal multiplication in `D8` to define every remote product.  These are
substantive hypotheses:

```text
hidden common D8 square + coherent multiplication => scalar gap;
arbitrary scalar channels                           not covered.     (5.1)
```

A scalar Hilbert-space correlation, an abstract ternary response, or six
separately sampled line completions need not admit any joint group lift of
this form.  R-718 does not infer that lift from R-708/R-710 and does not
claim one-transformation origin.  Conversely, once the coherent hidden
square and pair-Haar hypotheses are genuinely supplied, no full-block
exposure is needed for the single-coefficient inequality (0.1).

The independent checker freezes the primary hashes and verifies the group,
fibres, exceptional characterization, pointwise minima, exact constants,
nonempty full pair-marginal class, naive sharpness failure, and all scope
markers.
