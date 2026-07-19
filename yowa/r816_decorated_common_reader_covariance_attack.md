# R-816: decorated common-reader covariance and anchor-enlargement attack

## 0. Verdict

R-814 removes the fixed-catalogue hard-frame normalization defect.  This
note attacks the next matching-row question: can the two actual graph-row
reader orientations be kept on one response-preserving limit and then
identified with a small common-past projection commutator?

There is a precise positive answer to the probability-law part.  Before
the `P/Q` WOT limits are split, adjoin every bounded output, insertion,
hard label, phase and normalized tail in one frozen finite response
catalogue to the literal source row.  A joint decorated subsequential law
exists and retains the complete selected scalar.  Thus the two orientations
need not be coupled by an invented relative product.

On that law there is an exact orthogonal ledger.  If `C` is the proposed
common anchor, `P_C=E(.|C)` and `Q_C=I-P_C`, then every moving weak--weak
coefficient has the decomposition

```text
<U,Z>=<P_CU,P_CZ>+<Q_CU,Q_CZ>.                    (0.1)
```

The first term is visible to the anchor projection.  The second is the
same-row conditional covariance lost by separate fixed-test WOT
spatialization.  Applied with all original complex weights, signs and
tails, (0.1) gives

```text
R^mr=R^anchor_C+R^cov_C+E^frame,       E^frame=o(1). (0.2)
```

There is no soft choice of `C` which finishes the compiler.

* For the natural finite graph anchor, every decoration is deterministic,
  so `P_C=I` and the covariance is zero, but all reader-order projections
  collapse and their commutator is zero.  The selected first-order mirror
  response need not be zero.
* In the weak decorated joining, the natural standard anchor may forget
  the row-scale moving outputs.  Then `R^cov_C` can carry the whole response
  and the relevant conditional maximal correlation can be one.
* Enlarging `C` by the moving outputs always kills their covariance, but
  this field is selected with the matching row, is not a previsible common
  past, and can reveal the entire reader secret.  The projections then
  trivialize while the selected response moves into `R^anchor_C`; it does
  not become a commutator.

The R-814 literal Bernoulli row gives the exact tradeoff.  With its natural
limit anchor,

```text
R^anchor_C=0,       R^cov_C=2,       rho_C=1;
```

after adjoining the moving reader secret,

```text
R^anchor_C=2,       R^cov_C=0,       rho_C=0.
```

In both cases the two natural reader fields coincide and their projection
commutator is zero.  Thus common decorated coupling is available, but no
common-anchor choice converts the selected residual into the required
decaying commutator as a formal consequence.

The exact remaining work is now separated into three terms:

```text
conditional covariance release or response-specific rho=o(1);
completion of projected first-order corners to one legal path commutator;
uniform decorated convergence in the original later-tail chronology.
                                                               (0.3)
```

None is proved for the full matching-row compiler.  The Bernoulli model is
an analytic literal-row firewall, not a realization of the entire R-767
incidence/persistence response and not a graph-origin counterexample to
multiple mixing.

---

## 1. Simultaneous decorated graph compactness

Fix a finite matching-row response catalogue after the hard mark, finite
surrogate, grid, polynomial, atom, equality partition, arms, phases,
conjugations, response weights, inverse shifts and both normalized tails
have been chosen in the legal order.  R-814 first replaces the frozen atom
frame by the current orthogonal frame, producing an error

```text
|E_d^frame|<=epsilon_d C_response,       epsilon_d->0. (1.1)
```

No object below changes that finite-row replacement.

For each retained component `e`, write its two selected coefficients as

```text
omega_e^Q <U_(e,d)^Q,Z_(e,d)^P>
-omega_e^P <U_(e,d)^P,Z_(e,d)^Q>.                 (1.2)
```

The variables `Z` include the actual ordered reader insertion, common
midpoint color where licensed, top selector and inverse-shifted normalized
tail.  This notation does not commute a multiplier through a reader.

Let `G_d^P,G_d^Q` contain the two graph coordinates and adjoin to them the
finite list

```text
(U_(e,d)^P,U_(e,d)^Q,Z_(e,d)^P,Z_(e,d)^Q,
 hard labels, arm labels, phases)_(e in F).         (1.3)
```

After the fixed finite surrogate all scalar decorations are uniformly
bounded.  The law

```text
Lambda_d=(Id,G_d^P,G_d^Q,(1.3))_*mu               (1.4)
```

is one canonical common physical law at every row.  Compactness of the
finite coordinate ranges, followed by a diagonal continuity-set choice,
gives a subsequential law `Lambda`.  Every fixed polynomial in the
decorated coordinates, and in particular the complete scalar (1.2),
converges along this common subsequence.

For merely `L2`-bounded decorations, truncate them at one fixed level,
take the joint limit, and then remove the truncation only under the uniform
integrability already required by the response approximation.  Bounded
second moments alone do not supply uniform integrability of products of
two moving `L2` variables; this qualification is not hidden in (1.4).

This proves a simultaneous **decorated probability joining** for a fixed
catalogue.  It does not prove a common reader-projection factorization.
Nor does it give a subsequence chosen before a future tail which the target
chronology selects after the matching row.  That requires one cofinal
uniform decorated compactness statement rather than a tail-dependent
subsequence.

---

## 2. Exact anchor/covariance decomposition

Work on `L2(Lambda)` and let `C` be any proposed common-past sigma-field.
Because `P_C` is an orthogonal projection,

```text
U=P_CU+Q_CU,       Z=P_CZ+Q_CZ,
<P_CU,Q_CZ>=<Q_CU,P_CZ>=0.                         (2.1)
```

This proves (0.1).  Equivalently,

```text
<Q_CU,Q_CZ>
 =E[conjugate(U)Z]
  -E[conjugate(E(U|C))E(Z|C)]                     (2.2)
```

is the integrated conditional covariance.  Apply (2.1) separately to
every term of (1.2) and retain the original coefficients:

```text
R^anchor_C
 =sum_e [omega_e^Q <P_CU_e^Q,P_CZ_e^P>
         -omega_e^P <P_CU_e^P,P_CZ_e^Q>],          (2.3)

R^cov_C
 =sum_e [omega_e^Q <Q_CU_e^Q,Q_CZ_e^P>
         -omega_e^P <Q_CU_e^P,Q_CZ_e^Q>].          (2.4)
```

Then (0.2) is exact.  Complex phases are not replaced by their moduli in
(2.3)--(2.4).  The two inverse shifts and tails remain different.  Only a
later estimate may take absolute values.

If, for one component, `Q_CU` is measurable in `A` off `C` and `Q_CZ` is
measurable in `B` off `C`, where `C subset A,B`, the R-751 projection
calculation gives

```text
|<Q_CU,Q_CZ>|
 <=rho(A,B|C)||Q_CU||_2||Q_CZ||_2.                (2.5)
```

Thus a response-specific conditional-correlation estimate can directly
kill (2.4), without first calling it a commutator.  But the fields `A,B`
must carry the actual moving decorations on the same probability space,
and the weighted sum of the right side of (2.5) must tend to zero in the
target order.  Proper faces and fixed-test twofold mixing do not prove this.

If a multiplier `m` is pulled outside `Z`, the cleaner Hilbert identity
(2.1) remains valid only when `m` is `C`-measurable and absorbed into the
`C`-side pairing.  Otherwise the two multiplier commutators from R-802
reappear.  Keeping the full ordered insertion inside `Z` avoids silently
dismissing them but does not make them small.

---

## 3. Why covariance is created at the weak graph limit

At every literal row the full source point `x` determines all orbit
coordinates and all decorations.  For

```text
C_d=sigma(x)                                        (3.1)
```

on `Lambda_d`, one has

```text
P_(C,d)=I,       Q_(C,d)=0,       R_d^cov=0.        (3.2)
```

The finite response is entirely the first term of (0.1), but the reader
anchor projection is trivial and supplies no noncommuting order path.

The standard weak joining `Lambda` keeps only fixed finite observables of
the anchor.  A sequence such as `U^n f` can become a new remote coordinate
which is not measurable with respect to the limiting `sigma(x)`.  Hence

```text
P_(C,d)=I for every d
 -/-> P_C=I on the decorated weak limit.            (3.3)
```

Conditional expectation is not continuous in this varying graph-law
topology.  Taking limits in the scalar gives the exact identity

```text
lim_d <U_d,Z_d>-<P_CU,P_CZ>=<Q_CU,Q_CZ>,           (3.4)
```

whenever the decorated law converges.  The right side is not an error in
compactness; it is precisely the response carried by row-scale information
which the standard anchor factor forgets.

An ultraproduct of the full finite graph spaces would retain that
information and keep `P_C=I`, but then the reader projections remain
trivial.  Passing to the standard joining factor creates the nontrivial
reader while exposing (3.4).  These are two different limits, not two
representations of one already constructed commutator.

---

## 4. Anchor enlargement removes covariance but not the path defect

For one coefficient, set

```text
C_U=C join sigma(U).                                (4.1)
```

Then `U` is `C_U`-measurable and

```text
Q_(C_U)U=0,
<U,Z>=<U,P_(C_U)Z>.                                 (4.2)
```

For a finite catalogue one can adjoin every output `U_e^P,U_e^Q` and kill
all terms in (2.4) simultaneously.  This formal maneuver has three exact
defects.

1. The moving outputs are chosen at the matching row.  Their sigma-field
   is not a common past fixed before that row.
2. The two outputs may reveal the same full remote secret.  Then adjoining
   them makes the proposed reader fields equal to the enlarged past and
   forces their commutator and conditional residual projections to zero.
3. Equation (4.2) is still a first-order projected coefficient.  It does
   not supply the two complete compositions `P_AP_B-P_BP_A`, nor the
   intermediate sorting vertices, common weights and two tails required
   to identify the selected mirror difference with that commutator.

Putting the entire decorated response into `C` makes these failures most
transparent: covariance and `rho` become zero, but `P_A=P_B=P_C=I` and the
commutator is zero while the selected scalar can be nonzero.

Thus the statement “choose a larger common anchor” trades the covariance
gate for chronology and path-completion gates.  It is not a closure.

---

## 5. Literal Bernoulli anchor tradeoff

Use the R-814 Bernoulli construction.  Let `d,f` be independent fair sign
tracks, `U^ng=g o T^n`, and use the exact four-atom label `(d,f)` with
`p_gamma=q_(gamma,n)=1/4`.  Put

```text
D_n=U^n d,          u_n=U^n f,
h^P=df,             h^Q=-U^(-1)(df),               (5.1)

K_n^P=P_0M_(D_n)U^nP_top,
K_n^Q=P_0M_(D_n)U^(n+1)P_top.                      (5.2)
```

Then

```text
K_n^Ph^P=u_n,       K_n^Qh^Q=-u_n,
R_n=<u_n,K_n^Ph^P>-<u_n,K_n^Qh^Q>=2.              (5.3)
```

The joint decorated graph laws converge as

```text
(Id,T^n,T^(n+1))_*mu
 ->Lambda=mu(dx)(Id,T)_*mu(dy,dz),       z=Ty.      (5.4)
```

On `Lambda`, the two occurrences of `u_n` become the same sign

```text
U=f(y)=f(T^(-1)z).                                  (5.5)
```

The two insertion outputs in (5.3) become `Z^P=U` and `Z^Q=-U`.

Take first the natural limiting anchor

```text
C_0=sigma(x).                                       (5.6)
```

Mixing makes `U` independent of `x`, so

```text
P_(C_0)U=P_(C_0)Z^P=P_(C_0)Z^Q=0,
R^anchor_(C_0)=0,       R^cov_(C_0)=2.             (5.7)
```

The natural reader fields

```text
A=sigma(x,y),       B=sigma(x,z)                   (5.8)
```

coincide with the full field because `z=Ty` and `T` is invertible.  Hence

```text
rho(A,B|C_0)=1,       [P_A,P_B]=0.                 (5.9)
```

Already the output enlargement

```text
C_U=C_0 join sigma(U)                               (5.10)
```

kills the selected covariance and gives

```text
R^anchor_(C_U)=2,       R^cov_(C_U)=0.             (5.11)
```

This alone need not reduce the maximal correlation of unused reader
information.  Enlarge further by the whole moving reader secret,

```text
C_1=C_0 join sigma(y)=A=B.                          (5.12)
```

Then

```text
R^anchor_(C_1)=2,       R^cov_(C_1)=0,
rho(A,B|C_1)=0,         [P_A,P_B]=0.               (5.13)
```

The smaller full two-track label
`(d(y),f(y))` already generates every response feature in (5.1)--(5.3),
so the selected scalar has moved to the anchor part before the whole
unused reader field is adjoined.

The scalar two in (5.3) therefore moves continuously between the two
summands in (0.1) as the anchor is enlarged, but it never becomes the zero
reader commutator.  Exact frame normalization and a common decorated law
do not change this conclusion.

This is a literal one-`T` analytic response stress.  It does not realize
the full transverse incidence, hard persistent witness and critical
matching selection of the actual R-767 compiler.  Its role is to disprove
the claimed soft implication, not the theorem.

---

## 6. Separate reader marginals do not determine the covariance

Even without moving-output notation, the coupling ambiguity is exact.  Let
`X,Y,Z` be fair signs.  Both laws

```text
Lambda_ind: X,Y,Z independent,
Lambda_sec: X,Y independent and Z=Y                 (6.1)
```

have the same two reader marginals

```text
(X,Y) product,       (X,Z) product.                 (6.2)
```

But

```text
E_(Lambda_ind)(YZ)=0,
E_(Lambda_sec)(YZ)=1.                               (6.3)
```

Thus separate `P/Q` reader joinings do not determine the same-row mixed
response or its conditional covariance.  Choosing their relative product
selects the first value in (6.3); an actual joint graph sequence may select
the second.  R-756's marked covariance firewall is exactly this issue with
the full response typing restored.

The canonical joint graph law (1.4), not an arbitrary coupling of its two
marginals, is therefore mandatory.  Yet retaining that law only exposes
the covariance term; it does not estimate it.

---

## 7. The sharpened common-reader gate

The remaining matching-row interface can now be stated without the solved
frame ambiguity.

### `G_decorated-common-reader-covariance-completion`

For every frozen finite matching-row catalogue, in the original target
order, choose one decorated common graph law as in (1.4), independent of
later legal tail choices.  There must be one previsible field

```text
C_d subset A_d,B_d                                  (7.1)
```

which is common to both reader orientations and for which:

1. the exact ledger (0.2) holds with `E_d^frame=o(1)` as in R-814;
2. either the two weighted covariance sums cancel by a fully typed mirror
   identity, or their R-751 bounds satisfy

   ```text
   sum_e (|omega_e^Q|rho_(e,d)^Q||Q_CU_e^Q||||Q_CZ_e^P||
          +|omega_e^P|rho_(e,d)^P||Q_CU_e^P||||Q_CZ_e^Q||)
     =o(1);                                         (7.2)
   ```

3. the projected first-order term has an exact physical completion

   ```text
   R_d^anchor=<Xi_d,[P_(A,d),P_(B,d)]Psi_d>
              +E_d^comp+E_d^tail,                  (7.3)
   ```

   with every intermediate vertex, response weight, phase, insertion,
   inverse shift and normalized tail retained; and
4. in the target order,

   ```text
   <Xi_d,[P_(A,d),P_(B,d)]Psi_d>,
   E_d^comp, E_d^tail ->0.                          (7.4)
   ```

Under these premises, (0.2), (7.2)--(7.4) and the triangle inequality give
`R_d^mr->0`.  This implication is proved.  The premises are not.

R-816 contributes the exact covariance term which a response-preserving
common joining must carry.  It prevents a future compiler from declaring
that forming the common law or enlarging its anchor has already proved the
projection commutator.

---

## 8. Final ledger

```text
fixed bounded P/Q response catalogue on one literal row
 -> canonical simultaneous decorated graph law;                  PROVED

common decorated subsequential law
 -> preservation of every fixed response monomial;               PROVED

moving L2 decorations without uniform integrability
 -> preservation of their product response;                      FALSE as a
                                                        soft inference

one proposed common anchor C
 -> exact response split R^anchor_C+R^cov_C;                      PROVED

typed A/B fields plus response-specific rho=o(1)
 -> covariance part tends to zero;                               PROVED

proper faces / separate fixed-test reader mixing
 -> response-specific conditional rho=o(1);                      FALSE

natural literal finite graph anchor
 -> covariance zero and reader projections trivial;              PROVED

same finite-row zero commutator
 -> selected mirror response zero;                               FALSE

standard weak decorated limit
 -> natural-anchor conditional covariance may be order one;      PROVED
                                                        Bernoulli

adjoin all moving outputs to the anchor
 -> covariance zero;                                             PROVED

same anchor enlargement
 -> previsible common past and selected path commutator;          FALSE

separate P/Q reader marginals
 -> unique same-row covariance/coupling;                          FALSE

G_decorated-common-reader-covariance-completion
 -> matching-row scalar tends to zero;                            PROVED

covariance/rho, physical completion and later-tail premises;     OPEN

matching-row compiler closed;                                    NO
universal multiple-mixing theorem;                               OPEN
graph-origin counterexample;                                     NONE CLAIMED.
```

The closest open physical compiler sector is no longer blocked by atom
normalization or by existence of a common probability law.  It is blocked
by a response-preserving **common-past alignment and completion theorem**:
one previsible field must control the synchronized covariance of both
orientations and also retain the selected physical path.

---

## 9. Frozen provenance

```text
af2fb5dbfe6d1df438524ce081089e1a071d6c7bdf0ef45b4565777c3c6b3969  r814_matching_row_frame_spatialization_attack.md
dd7639015e33fe7a3867bdd7fea55b63cd9d029bc033df579eb05c9a98850527  verify_r814_matching_row_frame_spatialization_attack.py
d3d04228c758cad673196bb65e3af6ca551f20aeb2dc44bc0edd05bd9e60b253  matching_row_frame_spatialization_r814.sha256
32c32d73ccfab67cb20947b389487a73e02ec4d66d4e36250c2931b2b0ec5328  audit_r814_matching_row_frame_spatialization_hostile.md
c96913aada4add2279c46a605d7e3dda925060a078f29f462a88e3e755ded3af  verify_audit_r814_matching_row_frame_spatialization_hostile.py
5c21d16b9a54c33e8285a978c7a01277787c8e7d146e57de52363488f6551f23  audit_matching_row_frame_spatialization_r814.sha256
8a11ed52f59c5be8843fdf54cd942025229bcafb739f7886291e05bc2aad48c7  r802_actual_physical_path_commutator_attack.md
e2cec21831f5ed1b10681a9be3a6eb84b09ba27ce53cb50dd29c0d2de8e82052  r751_physical_kernel_soft_no_go.md
5c6de954a9fbe9213a346071050508adb3b6d68dee2705ec8dc4afd2a50a0133  r756_psd_identification.md
a3ed7be913319cced4763879f840ea62a37ff0041f971b5ef7f8361b8f8cb1e2  r796_fixed_reader_compiler_exhaustiveness_audit.md
ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174  r800_six_sector_block_gram_completion_attack.md
```
