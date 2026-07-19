# R-818: projected-path Halmos completion versus physical conditional expectations

## 0. Verdict

After R-814 orthogonalizes the hard frame and R-816 separates the decorated
conditional covariance, the remaining anchor-visible matching-row term is
a finite weighted sum of two first-order `00/P,11/Q` coefficients.  This
note tests whether that term can be completed to the matrix coefficient of
two projection compositions.

As abstract Hilbert-space algebra, the answer is always yes after a harmless
scale.  If `K:H_1->H_0` is bounded and `||K||<=1/2`, there are two
orthogonal projections `P,Q` on `H_0 direct-sum H_1` such that

```text
[P,Q]=[ 0   K ]
      [-K^* 0 ].                                    (0.1)
```

The construction is the exact two-projection Halmos block.  Applying it to
the R-800 rectangular response block packages every frozen weight, phase
and tail into one genuine **orthogonal-projection commutator**.

This does not close the physical path.  The Halmos projections are not in
general conditional expectations:

* the sector projection `P=diag(I,0)` does not preserve the constant
  function and is not Markov;
* `Q` contains square roots of `K^*K` and the polar partial isometry of the
  entire selected response, not legal intermediate sorting vertices;
* its construction depends on the two already selected tails, weights and
  output charts, hence occurs after the chronology which the alleged common
  past must precede; and
* the added blocks need not be positive multiplication/conditional kernels
  or have literal one-`T` graph origin.

Thus the Halmos completion is the projection analogue of the R-800 grading
commutator: exact, useful as a typing diagnostic, and analytically
tautological.

There is also a sharp lower-bound warning.  If the selected scalar really
has an actual common-past conditional-expectation representation

```text
R_d=<Xi_d,[P_(A,d),P_(B,d)]Psi_d>                 (0.2)
```

with bounded vectors and `|R_d|>=c>0`, then R-751 forces

```text
rho(A_d,B_d|C_d)
 >=c/(2||Xi_d||_2||Psi_d||_2).                     (0.3)
```

Consequently a response-built projection dilation cannot simultaneously
manufacture `rho_d->0`; such decay must come from new physical information
which already rules out the persistent branch.

The R-814 Bernoulli row remains an exact firewall.  Its actual reader
anchor projections are equal and commute, while the selected response is
two.  The Halmos block can encode that two only by introducing new
nonphysical projections.  It does not identify the actual reader path.

The projected-path status is therefore

```text
finite weighted residual
 -> abstract orthogonal-projection commutator:             PROVED;

same construction
 -> physical conditional-expectation commutator:          FALSE as a
                                                    formal inference;

actual P/Q fields + all sorting vertices
 -> response-preserving commutator identity:               OPEN;

same actual identity + response-specific rho=o(1)
 -> projected scalar tends to zero:                        PROVED
                                                    conditionally.
                                                               (0.4)
```

No matching-row closure, universal multiple-mixing theorem or graph-origin
counterexample is claimed.

---

## 1. The anchor-visible rectangular response

Fix one finite response catalogue after the R-814 frame replacement and
the R-816 common-anchor decomposition.  Its anchor-visible part retains the
form

```text
R_d^anchor
 =sum_(e in F) [omega_e^Q<u_e^Q,K_e^Qh_e^P>
                -omega_e^P<u_e^P,K_e^Ph_e^Q>].     (1.1)
```

Every `K_e^P,K_e^Q` here is the projected ordered insertion which remains
after the common-anchor conditional mean.  The hard mark, inserted color,
top selector, inverse shift and normalized tail have not been commuted or
identified.  The complex coefficients contain the actual response weights,
polarization phases, multiplicities and side signs.

As in R-800, retain the rectangular domains:

```text
K_e^Q:D_e^P->O_e^Q,       K_e^P:D_e^Q->O_e^P.      (1.2)
```

On

```text
O_e=O_e^Q direct-sum O_e^P,
D_e=D_e^Q direct-sum D_e^P,                         (1.3)
```

put

```text
K_e=[0 K_e^Q]
    [K_e^P 0] :D_e->O_e,                           (1.4)

U_e=(conjugate(omega_e^Q)u_e^Q,
     -conjugate(omega_e^P)u_e^P),
H_e=(h_e^Q,h_e^P).                                  (1.5)
```

With scalar products conjugate-linear in the first variable,

```text
<U_e,K_eH_e>
 =omega_e^Q<u_e^Q,K_e^Qh_e^P>
  -omega_e^P<u_e^P,K_e^Ph_e^Q>.                    (1.6)
```

Take the finite direct sum over `e`.  Then

```text
R_d^anchor=<U_d,K_dH_d>.                            (1.7)
```

This step is exact finite linearity.  It changes no coefficient and makes
no projection claim.

---

## 2. Exact Halmos two-projection completion

### Lemma 2.1

Let `K:H_1->H_0` satisfy `||K||<=1/2`.  Write its polar decomposition

```text
K=V|K|.                                             (2.1)
```

On `H_1`, define by functional calculus

```text
D=(I-sqrt(I-4K^*K))/2.                              (2.2)
```

Then

```text
0<=D<=I/2,       D(I-D)=K^*K.                      (2.3)
```

On the final space of `V`, put

```text
A=V(I-D)V^*,                                       (2.4)
```

and put `A=0` on its orthogonal complement.  Define on
`H_0 direct-sum H_1`

```text
P=[I 0],              Q=[A   K ]
  [0 0]                 [K^* D].                   (2.5)
```

Then

```text
P^2=P=P^*,       Q^2=Q=Q^*,
[P,Q]=[ 0   K ]
      [-K^* 0 ].                                    (2.6)
```

### Proof

Equation (2.3) is the scalar identity for the smaller root of
`t(1-t)=s`, applied to `K^*K`.  Functional calculus makes `D` commute with
`|K|`.  On the polar support,

```text
A-A^2=V(D-D^2)V^*=V K^*K V^*=KK^*,                (2.7)

AK+KD=V(I-D)|K|+V|K|D=K.                          (2.8)
```

Equations (2.3), (2.7)--(2.8) are exactly the four block identities in
`Q^2=Q`.  Self-adjointness is visible in (2.5).  Multiplying by `P` on the
two sides gives (2.6).  `QED`

For arbitrary bounded `K`, put

```text
c=max(1,2||K||),          L=K/c.                   (2.9)
```

Apply Lemma 2.1 to `L`.  If `i_0:H_0->H_0 direct-sum H_1` and
`i_1:H_1->H_0 direct-sum H_1` are the coordinate embeddings, then

```text
<U,KH>=c<i_0U,[P,Q]i_1H>.                          (2.10)
```

Apply this to the direct-sum block `K_d` from (1.7).  If the finite
catalogue operators are uniformly bounded, `c_d` is uniformly bounded.
Every response weight and phase stays in `U_d`, and every tail stays in
`H_d`.  Thus (2.10) is an exact orthogonal-projection commutator packaging
of the whole anchor-visible scalar.

---

## 3. Why these projections are not conditional expectations

An orthogonal projection on an abstract Hilbert space is not automatically
`E(.|A)` for a sigma-field on the physical probability space.  Conditional
expectations have additional structure:

```text
P_A 1=1,
P_A f>=0 for f>=0,
P_A(conjugate f)=conjugate(P_Af),
Ran(P_A)=L2(A),                                     (3.1)
```

and the range is a multiplicatively closed function algebra at the bounded
level.

The first Halmos projection already fails the first test.  On a nontrivial
probability direct sum its constant vector has two nonzero components, but

```text
P(1,1)=(1,0)!=(1,1).                               (3.2)
```

The second projection contains `K`, its polar partial isometry and the
nonpolynomial square root (2.2).  For a complex response block it need not
preserve the positive cone of any inherited function representation.  Its
range need not be an algebra.

One can always invent a new Hilbert representation in which a single
projection looks like a coordinate projection.  That does not make two
simultaneously constructed projections conditional expectations on one
probability law, and it does not identify their sigma-fields with the two
legal physical order operations.

Putting the direct-sum component label into the common past preserves the
weights but does not repair (3.2): conditional expectation onto a field
containing the component label acts inside every positive-mass component;
it does not annihilate the entire second component.

---

## 4. The missing physical vertices are the square-root blocks

The actual finite sorting paths have specified intermediate products.  For
two replacements they are

```text
(n_0-t_0)t_1+n_0(n_1-t_1),
t_0(n_1-t_1)+(n_0-t_0)n_1.                         (4.1)
```

Their equality is the complete zero-loop.  The selected mirror response
keeps only designated corners of (4.1), with different reader orientations
and tails.

In the Halmos completion the missing diagonal blocks are instead

```text
D=(I-sqrt(I-4L^*L))/2,
A=V(I-D)V^*.                                       (4.2)
```

They are forced by idempotence of an artificial projection, not by the
intermediate products in (4.1).  There is no identity in the frozen
compiler which sends the omitted sorting vertices to (4.2).  In particular:

* `A,D` depend on both selected response arms through the completed block
  `K_d`;
* they depend nonlinearly on the normalized tails and current reader
  operators;
* their square roots are chosen after the whole finite response is known;
  and
* no literal graph row or common-past sigma-field for them has been
  constructed.

Therefore (2.10) is not the physical completion required by R-802/R-816.
It merely proves that the word “projection” by itself has no analytic
content here.

---

## 5. Persistent response forces a rho floor

Suppose, unlike the Halmos construction, that one has actual fields

```text
C_d subset A_d,B_d                                (5.1)
```

and the exact response identity (0.2).  R-751 gives

```text
|R_d|
 <=2rho(A_d,B_d|C_d)||Xi_d||_2||Psi_d||_2.          (5.2)
```

If

```text
|R_d|>=c>0,
sup_d||Xi_d||_2<=M_X,
sup_d||Psi_d||_2<=M_Psi,                            (5.3)
```

then

```text
rho(A_d,B_d|C_d)>=c/(2M_XM_Psi)>0.                 (5.4)
```

This is not a contradiction: it says that a persistent response is
incompatible with the desired small-correlation premise.  An abstract
projection completion built directly from that response cannot create the
missing decay.

For a finite sum, the component label may be included in `C_d`, and (5.2)
applies on the Hilbert direct sum with the exact phase convention from
R-802.  If the direct-sum vectors remain bounded, the same lower floor
holds.  Inflating their norms to hide the floor destroys the uniform bound
needed to conclude scalar decay.

---

## 6. Equal-reader/unequal-tail physical firewall

The R-814 Bernoulli row has exact hard-frame normalization and the ordered
insertion shape

```text
K_n^Ph^P=u_n,       K_n^Qh^Q=-u_n,
R_n=<u_n,K_n^Ph^P>-<u_n,K_n^Qh^Q>=2.              (6.1)
```

On the literal common graph row the full anchor determines both readers.
Their actual anchor conditional expectations are equal to the identity:

```text
P_(A,n)=P_(B,n)=I,
[P_(A,n),P_(B,n)]=0.                               (6.2)
```

Equations (6.1)--(6.2) coexist because (6.1) is a selected first-order
response with opposite tails, whereas (6.2) is the complete physical anchor
path.  Lemma 2.1 can manufacture noncommuting projections whose matrix
coefficient is two after scaling, but those projections cannot equal the
ones in (6.2).

This stress uses literal powers and fixed bounded Bernoulli colors, but not
the entire transverse incidence and persistent critical-matching compiler.
It proves that equal actual readers plus exact atom projections do not
license the Halmos replacement; it is not a counterexample to the theorem.

---

## 7. Exact projected-path gate

The next useful statement must be physical rather than abstract.

### `G_projected-anchor-physical-completion`

For every fixed finite R-816 decorated catalogue, after its covariance
part has been released or bounded, there are actual sigma-fields

```text
C_d subset A_d,B_d                                  (7.1)
```

on the same common graph-row probability law and bounded vectors
`Xi_d,Psi_d` such that

```text
R_d^anchor
 =<Xi_d,[P_(A,d),P_(B,d)]Psi_d>
  +E_d^vertices+E_d^chart+E_d^tail.                 (7.2)
```

The equality must satisfy all of the following.

1. `P_(A,d),P_(B,d)` are the two legal physical order operations, not
   Halmos blocks built from the already selected response.
2. `E_d^vertices` contains every intermediate finite sorting vertex omitted
   by the two selected corners.
3. `E_d^chart` contains every embedding, multiplier and chart-transport
   defect; a changing object is not declared common-past measurable.
4. `E_d^tail` retains the two normalized tails, inverse shifts and the
   original later-tail chronology.
5. In the target order,

   ```text
   rho(A_d,B_d|C_d)||Xi_d||_2||Psi_d||_2=o(1),
   E_d^vertices+E_d^chart+E_d^tail=o(1).             (7.3)
   ```

Then R-751 gives `R_d^anchor->0`.  Combined with the R-814 frame error and
the R-816 covariance release, this closes the matching-row scalar.  The
implication is exact; none of the new premises is proved here.

---

## 8. Final ledger

```text
bounded rectangular response K with ||K||<=1/2
 -> exact Halmos projections with off-diagonal commutator K;      PROVED

arbitrary bounded finite response block
 -> scaled orthogonal-projection commutator coefficient;          PROVED

Halmos sector projection P=diag(I,0)
 -> constant-preserving Markov conditional expectation;          FALSE

Halmos square-root completion blocks
 -> actual intermediate finite sorting vertices;                 FALSE

abstract simultaneous orthogonal projections
 -> two conditional expectations on the physical common law;     FALSE as a
                                                         soft inference

persistent exact conditional-expectation commutator response
+ bounded vectors
 -> positive lower floor for conditional rho;                     PROVED

equal actual P/Q reader projections
+ unequal selected tails
 -> selected mirror response zero;                                FALSE

G_projected-anchor-physical-completion plus (7.3)
 -> anchor-visible response tends to zero;                         PROVED

actual physical completion identity and rho decay;               OPEN
R-816 covariance and later-tail releases;                         OPEN

matching-row compiler closed;                                     NO
universal multiple-mixing theorem;                                OPEN
graph-origin counterexample;                                      NONE CLAIMED.
```

The result rules out one tempting shortcut: replacing the R-800 grading
commutator by an arbitrary two-projection dilation does not move the proof
closer to R-751.  What remains is the response-preserving identification of
the **actual** physical sorting fields and their conditional correlation.

---

## 9. Frozen provenance

```text
b42887043ed6bb99608692ff648d9d88e126cef2d0e3fbdb60f86689db06e3dc  r816_decorated_common_reader_covariance_attack.md
a8d601ceb19cbf758f532934770afe807e4d75728a6c9b258ea5c30612770e4d  verify_r816_decorated_common_reader_covariance_attack.py
24328c49b2e0172c42e5bff96389853d73ad3f6b81631ab5976916ff72610c96  decorated_common_reader_covariance_r816.sha256
af2fb5dbfe6d1df438524ce081089e1a071d6c7bdf0ef45b4565777c3c6b3969  r814_matching_row_frame_spatialization_attack.md
32c32d73ccfab67cb20947b389487a73e02ec4d66d4e36250c2931b2b0ec5328  audit_r814_matching_row_frame_spatialization_hostile.md
8a11ed52f59c5be8843fdf54cd942025229bcafb739f7886291e05bc2aad48c7  r802_actual_physical_path_commutator_attack.md
e2cec21831f5ed1b10681a9be3a6eb84b09ba27ce53cb50dd29c0d2de8e82052  r751_physical_kernel_soft_no_go.md
ad605264ae2ce3e6165b81e7ed59b34b1b60ff54645f077d642fa22954a39174  r800_six_sector_block_gram_completion_attack.md
b5217aa45f4bf6a90a837187275e38358460f0b6e6a48a45492d2c982eced119  r779_midpoint_mirror_tail_transfer_attack.md
```
