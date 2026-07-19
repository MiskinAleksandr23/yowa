# R-762: stagewise atom features and the missing cross chart

## 0. Verdict

The finite R-749 atom catalogue does not by itself produce a common
separable physical feature map, even if one only asks for the current scalar
on selected finite rows.  The first failure is finite-dimensional and
algebraic, before compact invariant operators enter.

For the two physical arms let the normalized retained atom readers be

```text
h^L_gamma, h^R_delta in H,
C_L f=(<f,h^L_gamma>)_gamma,
C_R f=(<f,h^R_delta>)_delta.                         (0.1)
```

Separate atom catalogues give the two sidewise identities

```text
C_L C_L^*=I,             C_R C_R^*=I,               (0.2)
```

up to the declared continuity-set errors.  They do not determine the cross
chart

```text
S=C_L C_R^*,
S_(gamma,delta)=<h^R_delta,h^L_gamma>,       ||S||<=1. (0.3)
```

If `z_L=C_L f_L` and `z_R=C_R f_R`, the physical cross term is

```text
<C_L^*z_L,C_R^*z_R>=<z_L,S z_R>,                    (0.4)
```

not `<z_L,z_R>`.  Identifying the numerical atom names on the two arms
silently replaces `S` by `I`.  Equal masses, equal separate marked
marginals, finite polarization, and bounded atom count do not license that
replacement.

The binary case is already decisive.  The same common label gives `S=I`.
Two independent fair labels with the same two atom catalogues give
`S=(1/2)11^*`; opposite labels give the coordinate-swap matrix.  For the
centered atom direction
`z=2^(-1/2)(1,-1)`,

```text
common: <z,Sz>=1,   independent: <z,Sz>=0,
opposite: <z,Sz>=-1.                                (0.5)
```

Thus every separate continuity-set test and every numerical two-atom
feature can agree while the desired cross response changes from one to
zero or minus one.

Using one literal shared anchor does force a common label, but it does not
coarsen conditioning from the whole anchor to that label.  In the exact
Bernoulli majority model, for distinct words `u!=w`,

```text
<X_u,X_w>=0,
<P_L X_u,P_L X_w>=beta_N^2,
<(I-P_L)X_u,(I-P_L)X_w>=-beta_N^2.                  (0.6)
```

The within-label residual cancels the positive grouped off-word response
exactly.  This is a literal finite one-`T`/shared-anchor syntax obstruction;
it is not a graph counterexample and does not identify the actual R-425
adjacent swap with the model.

There is nevertheless a useful weaker target.  A **stagewise current
factorization** only asks, at cofinally many depths, for a common Hilbert
space between the two arms at that depth, separated arm maps with uniformly
bounded norms, positive vector iterated-limit cross response, and a scalar
approximation on the actual block-rich legal domain.  It asks for neither an
entrywise word-kernel factorization nor an invariant completed operator.
R-761's recursive two-threshold selection then gives `DER_row` directly.

This target is strictly weaker than full `G_feat`, but R-749's finite atom
catalogue still does not prove it: the catalogue gives (0.2), while the
needed positivity lives in (0.3)--(0.4).  The remaining gate may be stated
as

```text
G_stage-cross:
actual one-T origin + legal block-rich selection
 -> positive response-weighted cross chart on the current flat.        (0.7)
```

Equivalently one may prove `G_legal-current` directly.  No compact
invariant compiler is invoked or needed for this negative implication
audit.  Once this gate is supplied, R-761 gives stagewise `DER_row`, R-753
handles the effective diagonal and all-common-edge coefficient, and the
separate normalized address gate `G_split` remains open.

---

## 1. The exact atom algebra

Fix one finite stage after clipping, quantization, rare-atom deletion, and
continuity-set approximation.  Let `H=L2(Omega,mu)` be a common ambient
space in which the actual left and right marked readers are realized.  For
nonnull left atoms `B^L_gamma` and right atoms `B^R_delta`, put

```text
h^L_gamma=1_(B^L_gamma)/sqrt(p^L_gamma),
h^R_delta=1_(B^R_delta)/sqrt(p^R_delta).             (1.1)
```

Within each arm these readers are orthonormal.  Hence the analysis maps in
(0.1) are contractions and satisfy (0.2).  Their adjoints identify the two
atom-coordinate spaces with two, possibly different, subspaces of `H`.
The map between those coordinate charts is

```text
S=C_L C_R^*: C^(Gamma_R) -> C^(Gamma_L).            (1.2)
```

It is a contraction because both analysis maps are contractions.  For
payloads `f_L,f_R`, the parts visible to the two finite labels are

```text
P_L f_L=C_L^*C_L f_L=C_L^*z_L,
P_R f_R=C_R^*C_R f_R=C_R^*z_R.                      (1.3)
```

Therefore

```text
<P_L f_L,P_R f_R>
 =<C_L^*z_L,C_R^*z_R>
 =<z_L,C_L C_R^*z_R>
 =<z_L,Sz_R>.                                       (1.4)
```

The R-749 grouped law uses one label twice.  In that law
`h^L_gamma=h^R_gamma`, so `S=I` and (1.4) is the familiar Euclidean atom
square.  After physical interleaving, separate marked marginals may still
reproduce the same masses and the same numerical conditional means.  That
only identifies the two lists of coordinates abstractly.  It does not say
that their embedded readers in `H` coincide, and so it does not determine
`S`.

This is the first algebraic mismatch.  It occurs before any limiting
argument, any R-730 dominance choice, and any question about whether a
finite-rank operator can be an invariant graph cluster.

### Proposition 1.1 (what sidewise atom tests determine)

Suppose the left and right continuity catalogues determine, to error
`epsilon`, all retained atom masses and all finitely many integrals used to
form the numerical feature columns.  Then they determine the two sidewise
feature matrices and their within-arm Gram ledgers to `O(epsilon)`.  They do
not determine even the sign of the cross flat response (1.4) without joint
tests determining `S` on the response directions.

#### Proof

The asserted sidewise quantities are integrals of functions measurable on
one marked arm.  Every entry of `S`, by contrast, is the joint integral

```text
int h^L_gamma h^R_delta dmu.                        (1.5)
```

Two couplings can have identical marginals and different values of (1.5).
The exact binary construction below changes (1.4) among one, zero, and
minus one while leaving all separate data unchanged.  QED.

---

## 2. Exact binary cross-chart obstruction

Let `L` be a fair sign and use normalized atom readers

```text
h_+=sqrt(2)1_(L=+1),       h_-=sqrt(2)1_(L=-1).     (2.1)
```

### 2.1 One common label

Use the same variable `L` on both arms.  Then

```text
S^same_(sigma,tau)=E[h_sigma h_tau]=1_(sigma=tau),
S^same=I_2.                                          (2.2)
```

### 2.2 Two independent labels

Let `L` and `R` be independent fair signs and use (2.1) on the left and its
copy for `R` on the right.  Every one-arm marked law is unchanged, but

```text
S^ind_(sigma,tau)
 =E[sqrt(2)1_(L=sigma)sqrt(2)1_(R=tau)]
 =1/2,
S^ind=(1/2)[[1,1],[1,1]].                           (2.3)
```

Both cross charts are contractions of norm one.  Thus norm bounds do not
separate them.  With

```text
z=(1,-1)/sqrt(2),                                   (2.4)
```

equations (2.2)--(2.3) give (0.5).  In probabilistic language, the centered
response is carried by the label sign.  A common copy preserves it, while
independent copies have zero correlation.

For completeness, take `R=-L`.  The two one-arm labels are still fair and
their separate marked catalogues are unchanged, whereas

```text
S^opp=[[0,1],[1,0]],             <z,S^opp z>=-1.     (2.5)
```

Thus the separate data determine neither magnitude nor sign of the cross
response.

This example survives every proposed sidewise repair:

1. the alphabet is fixed and binary;
2. the atom masses are exactly `1/2`, so no rare atoms occur;
3. all atom boundaries are continuity sets in the finite discrete model;
4. the separate conditional-mean feature matrices are numerically equal;
5. the within-arm ranks and Gram bounds are identical;
6. finite polarization is exact.

The missing datum is only the joint cross chart `S`.  Asking for
`S=I+o(1)` would be sufficient but much stronger than necessary.  For the
current scalar it is enough to ask on the flat directions that

```text
Re <z_L,Sz_R> >= c_0.                               (2.6)
```

This response-weighted condition is the finite atom form of
`G_stage-cross`.

---

## 3. Why the literal shared anchor does not solve it

A different proposal is to keep the exact R-425 anchor and attach its
R-749 label to both arms.  This indeed supplies one label variable and
therefore avoids the independent-label matrix (2.3).  The problem is that
two remote arms are conditionally independent given the **whole** anchor,
not given only its finite label.  Deleting the anchor gives the bare square,
not the label-conditional square.

The discrepancy has an exact finite decomposition.  Let `N` be odd,
`X_1,...,X_N` be independent fair signs, and put

```text
S_N=sum_(w=1)^N X_w,
v_N=N^(-1/2)S_N,
L=sign(S_N),
P=E(.|sigma(L)),
beta_N=E|S_N|/N.                                    (3.1)
```

Permutation symmetry gives

```text
P X_w=beta_N L,
P v_N=c_N L,
c_N=E|S_N|/sqrt(N).                                 (3.2)
```

For distinct words `u!=w`, independence and orthogonal projection give

```text
0=<X_u,X_w>
  =<P X_u,P X_w>+<(I-P)X_u,(I-P)X_w>
  =beta_N^2+<(I-P)X_u,(I-P)X_w>.                   (3.3)
```

This proves (0.6).  At the flat-minus-word-diagonal normalization, the
three exact responses are

```text
E_bare=||v_N||_2^2-N^(-1)sum_w||X_w||_2^2=0,

E_grouped=||Pv_N||_2^2-N^(-1)sum_w||PX_w||_2^2
         =c_N^2(1-1/N)>0,

E_residual=||(I-P)v_N||_2^2
           -N^(-1)sum_w||(I-P)X_w||_2^2
           =-c_N^2(1-1/N).                         (3.4)
```

Thus

```text
E_bare=E_grouped+E_residual=0.                      (3.5)
```

Continuity approximation of the label atoms cannot remove this residual:
all identities above are already exact on a two-atom finite catalogue.
Nor does a finite shared anchor help.  Keeping the whole anchor retains the
wrong nonproduct face; deleting it forces the bare square (3.5).

The signs may be placed on disjoint translates of one Bernoulli generator,
so this is actual one-`T` finite syntax and uses the same self-generated
majority label as the R-749 stress.  It is an implication obstruction, not
a claim that the actual R-425 adjacent-swap coefficient equals (3.4), and
not a counterexample to multiple mixing.

Two independent anchors land on the other side of the same obstruction.
An atom of mass `p_gamma` is matched on both anchors with unweighted mass
`p_gamma^2`.  Recovering the desired mass `p_gamma` needs the density

```text
sum_gamma
  1_(B_gamma)(x_0)1_(B_gamma)(x_1)/p_gamma,         (3.6)
```

which is the forbidden weighted matching operation, not one unweighted
graph row.  The exact-anchor trilemma is therefore unchanged:

```text
one shared anchor: correct p_gamma, residual cancellation;
two independent anchors: wrong p_gamma^2, inverse-mass weight needed;
identify numerical labels: silently replace the unknown S by I.        (3.7)
```

---

## 4. Continuity sets, polarization, and block-rich rows

The three proposed finite tools remain useful, but each stops before the
cross chart.

### 4.1 Continuity-set atom tests

After rare-atom deletion, finitely many atom indicators and payload
products can be approximated by continuity-set cylinder tests.  This lets a
finite graph stage reproduce the declared one-arm masses, conditional
means, and sidewise Hilbert--Schmidt ledgers.  Unless the catalogue contains
the joint products (1.5) with correct physical provenance, it does not
control `S`.  Adding those products as formal tests merely restates the
cross-coupling problem: their values must still be kept positive on one
actual legal interleaved row.

### 4.2 Finite polarization

Every fixed finite scalar matrix has an algebraic factorization

```text
B_(u,w)=<ell_u,r_w>_(H_B).                          (4.1)
```

This does not make `ell_u` and `r_w` conditional-mean features of the
retained atoms.  The dimension and factor norms can depend on the whole
finite matrix, and a factor assigned to one nominal arm can encode the
opposite arm's moving suffix.  Such a factorization cannot be inserted into
the R-761 recursive two-threshold argument, which needs genuine separated
arm dependence.  Polarizing the already selected scalar is also circular:
positivity on a legal row is the statement being sought.

### 4.3 Block-rich legal rows

R-730 block richness is exactly strong enough to interleave two already
available armwise tail requirements.  It does not manufacture those
requirements.  If `phi_d^L(a_1,...,a_d)` and
`phi_d^R(b_1,...,b_d)` have suitable vector tail limits, one recursively
takes the maximum of the two current feature thresholds, the dominance
threshold, and the determining-catalogue threshold, then chooses the next
coupled pair beyond all of them.  Without separated feature maps, the new
`b_j` can change the left feature and the new `a_j` can change the right
feature, so the induction has no invariant.

Consequently these tools prove

```text
sidewise finite atom realization + legal finite selection machinery;
```

they do not prove

```text
positive response-weighted cross coupling on those legal rows.         (4.2)
```

---

## 5. The weaker sufficient stagewise lemma

The obstruction above does not force the full R-750 `G_feat` package.  The
current-coordinate route admits the following strictly weaker sufficient
hypothesis.

### Proposition 5.1 (stagewise separated current factorization)

For cofinally many depths `d`, suppose there are a Hilbert space `H_d`, two
maps

```text
phi_d^L(a_1,...,a_d), phi_d^R(b_1,...,b_d) in H_d,  (5.1)
```

and constants `R<infinity`, `c>0` independent of `d` such that:

1. `||phi_d^L||,||phi_d^R||<=R` on the relevant tails;
2. for `sharp in {L,R}` there are recursive norm-tail maps

   ```text
   V_(d,j)^sharp(x_1,...,x_j)
    =lim_(x_(j+1))...lim_(x_d)phi_d^sharp(x_1,...,x_d),
   V_(d,0)^sharp=v_d^sharp,       V_(d,d)^sharp=phi_d^sharp, (5.2)
   ```

   such that after every already selected prefix

   ```text
   lim_(x_j->infinity)
    ||V_(d,j)^sharp(x_1,...,x_j)
      -V_(d,j-1)^sharp(x_1,...,x_(j-1))||=0;         (5.3)
   ```

3. `Re <v_d^L,v_d^R>>=c`;
4. on the actual block-rich domain satisfying the current finite catalogue,

   ```text
   |Re K_d(a_1,b_1;...;a_d,b_d)
     -Re <phi_d^L(a_1,...,a_d),phi_d^R(b_1,...,b_d)>|
       <=delta_d,                  delta_d->0;       (5.4)
   ```

5. after every legal prefix and pair of arm thresholds, R-730 supplies a
   further coupled pair beyond those thresholds and the current dominance
   and determining-test thresholds.

Let `epsilon_d>0` be any prescribed sequence tending to zero.  Then for all
such depths there is one actual R-730-legal row with

```text
Re K_d >= c-2R epsilon_d-delta_d.                   (5.5)
```

In particular `G_legal-current` and hence stagewise `DER_row` hold.

#### Proof

Fix `d`.  At level `j`, apply the recursive norm-tail property (5.3) on the
already selected left prefix with error budget `epsilon_d/d`, and do the
same on the right prefix.  Take the maximum of those two thresholds, the
R-730 dominance threshold, and the finite-catalogue threshold.  Assumption
5 supplies one actual coupled pair `(a_j,b_j)` beyond all of them.  Because
the maps in (5.1) have separated arm dependence, choosing `b_j` does not
alter the left recursion and choosing `a_j` does not alter the right
recursion.  Telescoping the `d` successive norm-tail increments gives

```text
||phi_d^L(a)-v_d^L||<=epsilon_d,
||phi_d^R(b)-v_d^R||<=epsilon_d.                    (5.6)
```

The boundedness in assumption 1 gives

```text
|<phi_d^L(a),phi_d^R(b)>-<v_d^L,v_d^R>|
 <=2R epsilon_d.                                   (5.7)
```

Combine (5.4), (5.6), and (5.7) to obtain (5.5).  Since
`epsilon_d,delta_d->0`, this is eventually positive uniformly in `d`.  All
legality and catalogue conditions were imposed supportwise on the selected
row.  QED.

The spaces `H_d` may vary with `d`; no vectors from different depths are
compared.  What is common is the feature space between the two arms at one
stage, together with uniform response and norm constants.  This is one
reason Proposition 5.1 is weaker than a global invariant feature theorem.

It is also weaker than full `G_feat` in four further ways.

1. It factors only the current scalar, not every word-kernel entry.
2. It is required only on the recursively late block-rich domain, not on a
   completed invariant joining.
3. It contains no global Hilbert--Schmidt reader-energy or projective-branch
   assertion; the effective diagonal remains the separate R-753 input.
4. It asks for positive limiting cross response, not equality with the
   grouped atom square and not `S=I` on the whole atom space.

One may weaken the common-map language further to a response-directed atom
condition: it suffices that the actual cross charts satisfy (2.6) on the
flat vectors entering (5.4).  No operator-norm approximation `S=I+o(1)` is
needed.  But neither form follows from the separate R-749 catalogue.

---

## 6. Exact ledger and remaining lemma

The R-762 audit leaves the current route as follows.

```text
R-749 finite atom catalogue
 -> sidewise conditional-mean features and bounded finite tests; PROVED

sidewise features
 -> common physical atom chart S=I;                         FALSE

sidewise features
 -> positive response-weighted cross chart (2.6);           OPEN

stagewise separated current factorization, Proposition 5.1
 -> positive actual legal current row;                       PROVED

positive actual legal current rows at cofinal depths
 -> stagewise DER_row;                                       PROVED R-761

DER_row + effective diagonal control
 -> positive physical all-common-edge coefficient;           PROVED R-753

all-common edge -> normalized pair/CI endpoint;              G_split OPEN.
```

The shortest missing lemma is therefore:

> **Stagewise cross-coupling lemma (`G_stage-cross`).**  On cofinally many
> depths and after every prescribed tail, the actual one-`T` finite
> interleaved catalogue admits either Proposition 5.1's separated current
> factorization with uniformly positive limiting cross response, or directly
> one pointwise R-730-legal row on which the response-weighted cross chart of
> the current flat has real part at least `c_0>0`.

The second alternative is simply `G_legal-current` and is logically the
weakest endpoint.  R-749's atom data identify the two marginal charts but
not their cross matrix; shared-anchor syntax adds the cancelling residual.
That is the exact present bottleneck.

No statement here proves or disproves multiple mixing, no stress is claimed
to be the actual R-425 adjacent swap, and no graph counterexample is
constructed.
