# Hostile audit of R-788: strict cofinal two-leaf product gate

## 0. Verdict

**PASS after three material typing/scope repairs.**

R-788 correctly states an open sufficient lemma for the single-`Q` R-786
branch.  The four-conditionally-independent-replica expansion, the
barycenter identity and the implication from the minimal averaged form to
the represented midpoint scalar are exact.  The lemma itself is not proved.

The hostile audit required the following repairs in the primary.

1. The common-anchor replica certificate is supplied at arbitrary order by
   R-235, with R-237 giving the explicit triple/separated-diagonal version.
   R-519 is a negative conditional-square positivity/chronology audit and
   was not the source of this certificate.  The repaired statement also
   exposes the necessary triangular choice: fix the Cantor depth and its
   finite moving-test catalogue first, then choose four nested rows from the
   same original sequence and force separation of all translated physical
   times.
2. The primary fixed the source Koopman operator as `U` but used an
   undefined `V` in the midpoint scalar.  It now defines
   `epsilon_d,M_d,H_d=U^(-M_d)b_d` and uses `U` consistently.
3. Decay of `||b_d||` closes exactly a residual already represented by one
   fixed `Q,xi,m`.  The frozen chain has not proved that all `P/Q`
   mirror-reader sectors admit this representation.  Claims that R-788 was
   the single remaining lemma or the last new analytic statement were
   removed.  It is sufficient for the represented R-786 branch, not proved
   necessary, exhaustive, or equivalent to the universal theorem.

With those repairs, the report has the right logical strength.  It proves
no multiple-mixing theorem and gives no dynamical counterexample.

---

## 1. Same-sequence four-replica certificate

Let

```text
G_jF(x)=F(Gamma_j(x)),             G_jF weakly ->QF,          (1.1)
```

where every `Gamma_j` is the remote row of the one fixed graph sequence.
For fixed bounded `h,F_1,...,F_4`, take one prescribed nested order.  At the
innermost step all other factors are fixed source functions, so (1.1)
applies.  Repeating four times gives

```text
lim_(j_1) lim_(j_2) lim_(j_3) lim_(j_4)
 int h product_(v=1)^4 G_(j_v)F_v dmu

 =int h product_(v=1)^4 QF_v dmu.                 (1.2)
```

The right side is exactly the rectangle moment of

```text
kappa^[4](dz,da_1,...,da_4)
 =mu(dz)product_(v=1)^4kappa_z(da_v).              (1.3)
```

A countable rectangle-algebra diagonalization turns the nested limit into
one ordinary sequence of four-row graph laws.  When a later row is chosen,
all earlier physical times form a finite set.  Every coordinate time and
every within-row difference of the original separated row escapes, so the
new row can avoid that finite set.  Thus all `4(r-1)+1` anchor/remote times
can be made pairwise separated.  This is the all-order R-235 star argument;
R-237 writes it out for the triple kernel.

### 1.1 The moving Cantor tests require a second diagonal

For depth `d`, formula (5.3) uses only finitely many `(x,y)` pairs and
finitely many polarized tensor terms.  Choose the four row indices only
after this catalogue is frozen.  The graph approximation can then be made
simultaneous on that finite list, with error `delta_d->0`.  Taking every
base row gap larger than `2C_d+d` makes the actual times

```text
n_(p,j_v)+x,             n_(p,j_v)+C_d-x,
n_(p,j_w)+y,             n_(p,j_w)+C_d-y           (1.4)
```

separated term by term, in addition to the common anchor at zero.  This
works for signed rows because only absolute differences enter.

The quantifier order is binding:

```text
fix d and its finite tests
 -> choose four nested original-row indices
 -> approximate kappa^[4] and impose physical avoidance
 -> let d grow.                                    (1.5)
```

Neither R-235 nor R-237 supplies one finite graph stage controlling every
future depth, or uniform WOT convergence on the moving leaf catalogue.
The certificate therefore follows from the frozen chain, but the desired
two-leaf covariance decay does not follow from the certificate alone.

---

## 2. Four-replica expansion and conditioning

Disintegrate the limiting graph joining over the common source anchor:

```text
kappa(dz,da)=mu(dz)kappa_z(da),
q_x(z)=int A_x(a)kappa_z(da),
alpha_x=int|q_x|^2dmu.                             (2.1)
```

Under (1.3), conditional on `z`, the four remotes are independent with the
same law `kappa_z`.  Hence, including the complex conjugations,

```text
int A_x(a_1)conjugate(A_x(a_2))
     A_y(a_3)conjugate(A_y(a_4)) dkappa^[4]

 =int |q_x(z)|^2|q_y(z)|^2dmu(z).                 (2.2)
```

Since `Y_x=|q_x|^2-alpha_x` is real and centered,

```text
<Y_x,Y_y>
 =int |q_x|^2|q_y|^2dmu-alpha_xalpha_y.            (2.3)
```

Thus R-788 (5.2)--(5.3) has exactly four remote replicas and one common
anchor.  The subtraction `alpha_xalpha_y` uses two independent anchor
integrals; it is not another term inside the common-anchor relative
product.

This conditioning must be distinguished from repeating one deterministic
graph row four times.  At one identical finite row all four remotes coincide.
The conditionally iid law arises from four *distinct nested* rows of the
same sequence, followed by the licensed diagonalization in Section 1.  This
is why the construction does not commit the same-stage relative-square/WOT
interchange audited in R-619.  It also explains why splitting the four rows
too early loses the multiplication information needed by the open gate.

---

## 3. The minimal averaged statement

For the uniform Cantor leaf variable `Y_d`, Fubini in the fixed Hilbert
space gives exactly

```text
E_(omega,eta)<Y_d(omega),Y_d(eta)>
 =<E_omega Y_d,E_eta Y_d>
 =||b_d||_2^2.                                    (3.1)
```

No positivity of each cross term is asserted; their signed average is
nonnegative because of (3.1).  Therefore the minimal condition

```text
E mathcal C_d ->0                                  (3.2)
```

is precisely `||b_d||_2->0`.  The absolute-covariance condition in the
strong form is sufficient but strictly stronger.

With

```text
H_d=U^(-M_d)b_d,                                   (3.3)
```

unitarity gives

```text
<U^(-M_d)m,H_d>=<m,b_d>.                           (3.4)
```

Consequently (3.2) kills every fixed marked scalar already compiled into
this `b_d`:

```text
|<m,b_d>|<=||m||_2||b_d||_2 ->0.                  (3.5)
```

The finite-projective definition keeps every polarization cross term inside
that one square.  It does not identify two distinct conditional readers or
prove that a residual involving separate `P/Q` charts has the form (3.3).
Thus the implication is complete for the stated single-`Q` branch and
insufficient, on present frozen evidence, to certify the entire compiler.

---

## 4. Logical strength and non-equivalence

If universal multiple mixing were already known, every separated graph
cluster `kappa` would be product.  Then `QF=int F`, every `QA_(d,x)` would
be constant in the anchor, and every centered square `Y_(d,x)` would be
zero.  Hence the universal theorem implies the R-788 gate.

The reverse implication has only been established conditionally along the
represented R-786 branch:

```text
R-788 minimal gate
+ one actual persistent residual already encoded by Sections 1--2
 -> contradiction for that residual.                         (4.1)
```

What has not been established is

```text
every least-order residual
 -> one common Q, one fixed xi and the packet b_d.             (4.2)
```

In particular the frozen P/Q mirror transfer was explicitly retained as a
separate origin-typing issue.  The implication (7.1) is therefore an open
theorem-strength sufficient route, not a proved characterization of
multiple mixing and not a hidden proof of the Rokhlin problem.

---

## 5. Final ledger

```text
R-235/R-237
 -> four conditional iid rows from one original sequence;     VERIFIED

fixed four-row certificate
 -> uniform WOT on all moving Cantor leaves;                    FALSE

depth first + finite catalogue + nested row choices
 -> triangular same-sequence physical realization;            VERIFIED

four conditional replicas over one anchor
 -> formulas (5.2)--(5.3), with conjugations;                  VERIFIED

minimal averaged covariance
 -> ||b_d||_2^2 and decay of represented marked scalar;        VERIFIED

minimal gate
 -> every P/Q mirror-reader residual vanishes;                 NOT PROVED

universal multiple mixing
 -> R-788 gate;                                                YES

R-788 gate alone
 -> universal multiple mixing;                                NOT PROVED

twofold mixing + graph origin
 -> R-788 gate;                                                OPEN.
```

## Frozen primary

```text
r788_strict_cofinal_two_leaf_product_gate.md
verify_r788_strict_cofinal_two_leaf_product_gate.py
strict_cofinal_two_leaf_product_gate_r788.sha256
```
