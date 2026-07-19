# Independent hostile audit of frozen R-731

## 0. Verdict

**ACCEPT in the explicitly exposed finite physical-window scope.**  The
CI-atomic extraction theorem is correct, its gauge and attainment firewalls
are sound, and the downstream R-708/R-709 use retains exactly the physical
typing which is placed in the hypotheses.

The theorem closes one conditional arrow:

```text
projected quadratic near-isometry
+ complete-injective atomic gauge near one
 -> one near-unit support-preserving physical role product.       (0.1)
```

It does not derive the exposed window, either numerical hypothesis, or the
ordered one-`T` hierarchy from a raw moving response.  The primary keeps all
three arrows open.

The audited frozen artifacts are

```text
29cbb1851e1ca022eef91e41f8d12f1b542d7bf9567f8b4bde76e6ecf4d8a0a6  coherent_projective_exposure_r731.md
02028a2b3aac80e2d0d777b9b79ce9459e401e2f1a60929671acfaca41139219  verify_r731_coherent_projective_exposure.py
5166ed81080af77910ce6dcc1b82cad2d8dd79b96a1c582358f13cb89adf8533  coherent_projective_exposure_r731.sha256
```

The frozen primary and checker were not modified.

---

## 1. CI atoms are typed on the whole coefficient rectangle

For each role, the support `S_i` is the set of nonzero physical pair-edge
coefficients of `q_i`.  R-731 calls a tuple admissible exactly when

```text
S_0 times ... times S_(r-1) subset I_d.                (1.1)
```

This is the correct strong definition.  Every Cartesian selection of one
edge per role must use `2r` distinct complete occurrence addresses.  It is
not enough that one selected monomial be injective or that noninjective
terms cancel in the sum.

Several boundary cases pass.

* Edges within one role's support may meet one another: a Cartesian atom
  chooses only one edge from that role.  What (1.1) forbids is an internal
  loop or any collision between edges chosen in different roles.
* A fixed older suffix is part of the complete occurrence address.  Thus
  two equal new local labels may still be distinct physical addresses when
  the retained suffix distinguishes them, exactly as stated.
* Replacing every `S_i` by a subset preserves (1.1).  This is the
  hereditary property needed after R-703 rounding.
* Changing a factor sign does not change its support, so the atom family is
  genuinely sign symmetric.

Because every `V_i` is finite dimensional, the atom set is a finite union
of continuous tensor images of products of unit spheres in admissible
coordinate subspaces.  It is therefore compact.  This compactness is a
finite-window fact; no compactness across depths is inferred.

---

## 2. The extended atomic gauge and the attainment firewall

The gauge uses exact finite decompositions only:

```text
pi_CI(T)=inf sum_k |a_k|,
T=sum_k a_k A_k,             A_k CI-admissible.       (2.1)
```

If no such decomposition exists, its value is infinity.  There is no
closure of the atomic span, infinite series, or implicit projective
completion.

For any allowed decomposition,

```text
||T||_2^2
 =sum_k a_k <T,A_k>
 <=eps_CI(T) sum_k |a_k|.                              (2.2)
```

Taking the infimum proves

```text
||T||_2^2<=pi_CI(T) eps_CI(T).                        (2.3)
```

This argument is valid for an arbitrary sign-symmetric unit atom family;
orthogonality and a dual representation theorem are unnecessary.

The primary also handles attainment correctly.  In an abstract atom
family neither the gauge infimum nor the dual supremum need be attained.
Inequality (2.3) still gives

```text
eps_CI(T)>=||T||_2^2/pi_CI(T),                        (2.4)
```

and the definition of supremum gives an atom above the right side minus
any `tau>0`.  A sign flip orients its correlation.  In the actual finite
window, compactness of the atom set attains the dual supremum, so `tau=0`
is available, but R-731 does not rely on this strengthening.

A useful hostile stress is the sign-symmetric family

```text
a_n^+=(x_n,y_n),       a_n^-=(x_n,-y_n),
x_n=(n^2-1)/(n^2+1),   y_n=2n/(n^2+1),               (2.5)
```

together with their negatives.  For `T=(1,0)`,

```text
T=[a_n^++a_n^-]/(2x_n),
sum coefficients=1/x_n ->1,
sup_A <T,A>=sup_n x_n=1,                              (2.6)
```

but no atom reaches the supremum and no displayed decomposition reaches
mass one.  This independently confirms why the `tau` formulation is the
safe abstract theorem.

The assumptions `0<pi_CI(T)<infinity` correctly exclude the empty atom
set, tensors outside the atomic span, and the zero tensor.  Since every atom
has Hilbert norm one, the triangle inequality also gives
`pi_CI(T)>=||T||_2` whenever the gauge is finite.

---

## 3. Projected response is not raw response

The response operator in R-731 is the conditional cochannel

```text
C_0:L2(beta_0)->tensor_(i>0)L2(beta_i),               (3.1)
```

and is contractive because both anchor and remote marginals are the stated
probability marginals.  The tensor used by the theorem is specifically

```text
T=P_(V_rem) C_0q_0.                                   (3.2)
```

Thus `||T||<=1`, but a lower bound for the raw norm `||C_0q_0||` says
nothing about how much of that response survives projection to the physical
remote quadratic tensor space.  A unit vector can be entirely orthogonal to
`V_rem`; even the elementary vector `(3/5,0,4/5)` has raw norm one and
projection onto its first coordinate of squared norm only `9/25`.

R-731 therefore makes projected near-isometry E1 an explicit open
hypothesis.  It does not import the merely nonzero raw response from R-710.

E1 and E2 are independent in the advertised sense.

* R-710's majority tensor is exactly rank one, so its unrestricted
  projective and Hilbert norms agree, but its squared-norm/gauge ratio stays
  at `b_L^r ->(2/pi)^r<1`; near-isometry fails.
* R-716's diffuse abelian diagonal has Hilbert norm one and ordinary
  projective norm `sqrt(N)`; since the CI atom set is smaller, its CI gauge
  can only be larger or infinite.  Projective tightness fails.
* R-728's bent residual retains divergent projective mass and does not
  repair E2 by iteration.

Given E1, the statements `pi_CI(T)->1` and
`||T||_2^2/pi_CI(T)->1` are equivalent.  Neither is silently deduced from
the other missing estimate.

---

## 4. Physical inheritance through selection and rounding

The selected atom changes functions, not the ambient physical data.

1. Every coordinate in each fair cube was already a copy of the fixed
   centered one-cell Walsh payload `w`; choosing coefficients does not
   replace it by a depth- or address-specific observable.
2. The common proper-product role law and every one-role fair marginal are
   unchanged by selecting an atom.
3. The target `q_0` and all remote factors are homogeneous quadratics on
   their actual role cubes at the literal oldest cut.
4. The CI restriction was imposed on the whole original support rectangle,
   including the target support.

When the near-unit correlation tends to one, R-708 makes every Boolean
defect tend to zero.  Once `2 eta<1/4`, R-708 Proposition 3.2 forces every
edge of each rounded monomial or `C4` to belong to the corresponding
unrounded support.  Support shrinkage preserves (1.1), so the all-monomial
branch retains global `2r`-address injectivity.

This does not by itself make the static common law an oldest slab of a
recursive hierarchy.  R-731 correctly leaves the following as normative
external hypotheses:

```text
literal recursively proper ordered same-T hierarchy,
arbitrary-face projectivity,
all-target oldest-role laws,
C4 four-pull coexistence and rerootability.           (4.1)
```

The static density `1+product_i H_i` shows why those hypotheses are
essential: it has perfect proper marginals, fair cubes, a hard role product,
and injective supports without contradicting any terminal theorem.

---

## 5. Exact downstream R-708/R-709 scope

Write the selected oriented correlation as `rho=1-gamma`.  Proper remote
marginals and unit role norms give, for every target in the same law,

```text
||q_i-sigma product_(j!=i)q_j||_2^2=2gamma.          (5.1)
```

R-708 then gives

```text
eta<=2 A_r sqrt(2gamma),       A_r=9^(r+1)r+9,       (5.2)
```

and the rounded product defect is at most

```text
(2gamma)^(1/2)+r sqrt(2eta).                          (5.3)
```

R-731's substitution `B_r=ceil(sqrt(A_r))` and
`y=(2gamma)^(1/4)` correctly bounds (5.3) by

```text
y^2+2rB_r y.                                         (5.4)
```

Its explicit small-`gamma` condition puts this below `1/256` and also
eventually below the separate R-703 classification threshold.  It is only a
convenient sufficient constant, not a claimed optimal threshold.

At that point R-709 applies only if the hierarchy premises in (4.1) are
already present.  In the all-monomial branch, the CI heredity supplies the
required global injectivity.  In the `C4` branch, the common-law identity
(5.1) permits every role to be the algebraic target, but the literal
physical four pulls and chronological rerooting must still be supplied by
the hierarchy.  R-731 states this distinction explicitly.

The finite-group alternative is also correctly conditional.  R-716/R-717
requires an already synchronized calibrated full nonabelian block.  R-720
requires the strict ratio

```text
[1-(2/3)beta]/L>1/sqrt(2),                            (5.5)
```

not merely finite projective mass.  A selected abstract real character
still needs the same fair-cube, fixed-payload, oldest-role, and hierarchy
inheritance before R-709.

---

## 6. Reproducibility disposition

The upstream manifest and checker pass unchanged.  The independent checker
`verify_audit_r731_coherent_projective_exposure.py` additionally:

1. pins all frozen R-731 hashes;
2. checks whole-rectangle CI admissibility and hereditary support shrinkage;
3. tests the general atomic inequality on nonorthogonal rational unit atoms
   and the nonattainment family (2.5);
4. separates raw and projected response norms;
5. regenerates the rank-one/isometry/projective adversaries and the terminal
   constant ledger; and
6. requires every fixed-payload, fair-cube, injectivity, hierarchy, and open-
   arrow scope marker in the frozen report.

Final disposition: **R-731 accepted as a support-preserving conditional
atomic extraction theorem.  Structural exposure, E1, and E2 remain open;
no multiple-mixing proof or dynamical counterexample is claimed.**
