# R-220: the nine-block entropic cochannel diagram is sharp

## 0. Result

Consider one level of the order-three face hierarchy as a `3 by 3` array
of finite random blocks

```text
X_00 X_01 X_02
X_10 X_11 X_12
X_20 X_21 X_22.                                      (0.1)
```

The three columns are the innermost slabs and the three rows are complete
transverse faces.  Assume the exact package used in R-189:

* every row and every column has one common pairwise-independent triple law;
* every pair of complete rows is independent and every pair of complete
  columns is independent;
* every forward cochannel and every reverse/adjoint cochannel identity holds.

If a single block has entropy `h`, the common row/column conditional entropy
is `s`, and the next-level conditional entropy is `s'`, the complete Shannon
conclusion is exactly

```text
s<=s'<=3s,                                            (0.2)
I'=2h+s-s'>=2(h-s)=2I.                               (0.3)
```

Both inequalities are sharp simultaneously.  There is an explicit
all-depth finite entropic tower satisfying every diagram identity with

```text
s_(d+1)=3s_d,
I_(d+1)=2I_d                                         (0.4)
```

at every depth.  It is a hard linear tensor code with an independent
**exposed** noise coordinate in every cell.  For every prescribed finite
`s>0`, the noise alphabet can be chosen to have entropy exactly `s`.

This actual probability model lies inside the entropic cone, so it satisfies
every universally valid non-Shannon inequality, including Zhang--Yeung,
all DFZ inequalities, and all their substitutions and conditioned forms.
Its entropy function is the sum of a finite-field linear-rank function and
a modular function; consequently it also satisfies Ingleton, which is not
being incorrectly asserted for arbitrary entropic variables.

Therefore no Shannon or non-Shannon information inequality applied only to
the nine-block pair-face and full forward/adjoint conditional-independence
diagram can improve the factors in (0.2)--(0.3), outrun the ambient `3^d`
scale, or force the soft conditional entropy to vanish.  A further
full-support/no-deterministic-component or genuine one-orbit hypothesis is
essential.

---

## 1. Exact nine-block variable and CI ledger

All variables in this note are finite.  Put

```text
R_i=(X_i0,X_i1,X_i2),
C_j=(X_0j,X_1j,X_2j).                                (1.1)
```

For a column index `j`, write `{l,m}={0,1,2}\{j}`.  The part of the two
remote columns off row `i` is

```text
O_(ij)=(C_l\X_il,C_m\X_im).                          (1.2)
```

The part of the target column off the target cell is

```text
T_(ij)=C_j\X_ij.                                     (1.3)
```

Here the backslash means deletion of a coordinate, not a set-theoretic
random variable.

### Diagram hypotheses

The exact finite entropic form of one R-189 cochannel step is the following.

1. **Common line law.**  Every `R_i` and every `C_j` has one common law
   `eta`.  Its three coordinates have one common marginal and are pairwise
   independent.  Write

   ```text
   H(X_ij)=h,
   H(R_i)=H(C_j)=2h+s.                                (1.4)
   ```

   Since either remote pair is independent and has entropy `2h`,

   ```text
   H(X_ij|X_il,X_im)=s.                               (1.5)
   ```

2. **Complete pair-face independence.**  For distinct indices,

   ```text
   I(R_i;R_k)=0,
   I(C_j;C_l)=0.                                     (1.6)
   ```

3. **Forward cochannel CI.**  For every `i,j`,

   ```text
   I(X_ij;O_(ij)|X_il,X_im)=0.                        (F_ij)
   ```

   Equivalently, conditioning on the two entire remote columns gives the
   same conditional law of the target cell as conditioning on its two row
   mates.

4. **Adjoint cochannel CI.**  For every `i,j`,

   ```text
   I((X_il,X_im);T_(ij)|X_ij)=0.                      (A_ij)
   ```

   Equivalently, conditioning the corresponding remote row pair on the
   entire target column gives the same law as conditioning on the one
   target cell.

The operator equalities in R-151 imply these CIs because their matrix
coefficients hold for every function on the finite target block and every
function on the corresponding remote pair.  Conversely, the displayed CIs
give the conditional-expectation forms of those operator identities.  Thus
no extra conditional independence is silently added.

Since two complete remote columns are independent, define the next-level
conditional entropy by

```text
s'=H(C_j|C_l,C_m),                                   (1.7)
```

which is independent of `j` in the symmetric tower diagram.  The
next-level relative information defect is

```text
I'=H(C_j)-s'=2h+s-s'.                                (1.8)
```

At the preceding level,

```text
I=h-s.                                               (1.9)
```

This agrees with R-189's identities
`s_d=H_d-2H_(d-1)` and `I_d=H_(d-1)-s_d` after taking
`h=H_(d-1)`.

---

## 2. The complete Shannon consequence

### Proposition 2.1

Under the hypotheses of Section 1,

```text
s<=s'<=3s,                                           (2.1)
I'>=2I.                                              (2.2)
```

The adjoint identities also give, for every `i,j`,

```text
H(X_il,X_im|C_j)=H(X_il,X_im|X_ij)=h+s.              (2.3)
```

#### Proof

The forward CI and (1.5) give

```text
H(X_ij|C_l,C_m)
 =H(X_ij|X_il,X_im,O_(ij))
 =H(X_ij|X_il,X_im)=s.                               (2.4)
```

Conditional entropy is monotone under deleting part of the target vector,
so

```text
s'=H(C_j|C_l,C_m)>=H(X_ij|C_l,C_m)=s.                (2.5)
```

Conditional subadditivity and (2.4) give the opposite bound

```text
s'=H((X_0j,X_1j,X_2j)|C_l,C_m)
 <=sum_(i=0)^2 H(X_ij|C_l,C_m)=3s.                   (2.6)
```

Substituting (2.6) in (1.8) proves

```text
I'>=2h+s-3s=2(h-s)=2I.                               (2.7)
```

Finally `(A_ij)` gives

```text
H(X_il,X_im|C_j)
 =H(X_il,X_im|X_ij,T_(ij))
 =H(X_il,X_im|X_ij).                                 (2.8)
```

The last entropy is

```text
H(R_i)-H(X_ij)=(2h+s)-h=h+s,                         (2.9)
```

which proves (2.3).  QED.

The proof uses all entropy information which appears in R-189's recursion.
The adjoint equality (2.3) is genuine additional structure, but the model
below satisfies it while attaining equality in both (2.1) and (2.2).

---

## 3. An explicit `3 by 3` noisy-linear stress

Fix a finite field `A=F_q`, write its operation additively, and put

```text
W={ (x_0,x_1,x_2) in A^3 : x_0+x_1+x_2=0 }.         (3.1)
```

Let `K=(K_ij)` be uniform on the vector space of `3 by 3` matrices for
which every row and every column has sum zero.  Equivalently, choose

```text
K_00,K_01,K_10,K_11                                  (3.2)
```

independently and uniformly in `A`, and set

```text
K_02=-K_00-K_01,          K_12=-K_10-K_11,
K_20=-K_00-K_10,          K_21=-K_01-K_11,
K_22= K_00+K_01+K_10+K_11.                           (3.3)
```

Independently, let `(Z_ij)` be iid with an arbitrary finite law `zeta`.
Define the observed cell

```text
X_ij=(K_ij,Z_ij).                                    (3.4)
```

Put

```text
a=log q,
b=H(zeta).                                           (3.5)
```

The logarithm and all entropies may be taken in any one common base.

### Theorem 3.1 (exact sharp stress)

The nine variables (3.4) satisfy every hypothesis in Section 1, including
all `18` forward and adjoint CIs.  Their entropy parameters are

```text
h=a+b,
s=b,
s'=3b,
I=a,
I'=2a.                                               (3.6)
```

Consequently both Shannon bounds in Proposition 2.1 are equalities.

#### Proof

The space in (3.1) is isomorphic to `A^2`.  In the matrix law, choose any
two rows freely and uniformly from `W`; the third is their negative sum.
Hence every row is uniform on `W` and every two complete rows are
independent.  The same argument by transposition gives the identical claim
for columns.  Adding independent cell noises preserves these laws and the
pair-face independences.  Every two coordinates of a uniform `W`-triple
are independent uniform `A`, so every row and column of the observed cells
is a pairwise-independent triple with common cell marginal.

A cell has entropy `a+b`.  A row has two free field coordinates and three
independent noise coordinates, so

```text
H(R_i)=2a+3b=2(a+b)+b.                                (3.7)
```

This proves `h=a+b` and `s=b`.

For the forward CI, condition on two complete remote columns `C_l,C_m`.
The zero row sums force

```text
K_ij=-K_il-K_im.                                     (3.8)
```

The noise `Z_ij` remains fresh with law `zeta`.  Thus the conditional law
of `X_ij` depends on the remote columns only through the two row mates
`X_il,X_im`, exactly `(F_ij)`.

For the adjoint CI, condition on the complete target column `C_j`.  Given
its hard part in `W`, one other hard column, say `K_l`, is uniform on `W`
and independent of the target column, and

```text
K_m=-K_j-K_l.                                        (3.9)
```

For a fixed row `i`, the coordinate `K_il` is uniform on `A`; the pair
`(K_il,K_im)` depends on the target column only through `K_ij`.  The two
remote noise variables are independent of the complete target column.
This is exactly `(A_ij)`.

The full hard matrix has four free field coordinates and the full noise
matrix has nine independent coordinates, so

```text
H((X_ij)_(i,j))=4a+9b.                               (3.10)
```

Two complete columns are independent and each has entropy `2a+3b`.
Therefore

```text
s'=(4a+9b)-2(2a+3b)=3b.                              (3.11)
```

Equations (1.8)--(1.9) now give `I=a` and `I'=2a`.  QED.

### 3.1 Arbitrary prescribed soft entropy

For every real `b>=0` there is a finite random variable of entropy exactly
`b`.  Choose `M` with `log M>=b` and vary continuously from a point mass to
the uniform law in the family

```text
(p,(1-p)/(M-1),...,(1-p)/(M-1)).                    (3.12)
```

Its entropy ranges continuously from zero to `log M`.  Thus Theorem 3.1
realizes every prescribed `s=b>0`, with a nonzero information defect
`I=log q` chosen independently.  The word soft refers to the strictly
positive conditional entropy `H(X_ij|X_il,X_im)=b`; no limiting or numerical
approximation is used.

---

## 4. One all-depth tower saturates every step

The stress is not restricted to a single square.  For `d>=0`, index cells
by `[3]^d` and put

```text
K_d=W^(tensor d) subset A^([3]^d),                   (4.1)
```

with `K_0=A`.  Let the hard field be Haar-uniform on `K_d`, let the
`3^d` noise variables be iid with law `zeta`, and observe at every cell

```text
X_v=(K_v,Z_v).                                       (4.2)
```

Denote the full array law by `eta_d` and its entropy by `H_d`.

### Theorem 4.1 (all-depth sharp tower)

For every depth and every coordinate direction:

1. every proper family of the three complete slabs is the corresponding
   product of copies of `eta_(d-1)`;
2. every complete face has law `eta_(d-1)` and every pair of parallel
   complete faces is independent;
3. all forward cochannel and all adjoint cochannel identities hold on the
   complete finite `L^2` spaces;
4. the entropy ledger is

   ```text
   H_d=2^d a+3^d b,
   s_d=H_d-2H_(d-1)=3^(d-1)b,
   I_d=3H_(d-1)-H_d=2^(d-1)a                       (d>=1).
                                                               (4.3)
   ```

In particular,

```text
s_(d+1)=3s_d,
I_(d+1)=2I_d                                         (d>=1). (4.4)
```

#### Proof

Restriction of `W` to either one or two coordinates is onto, and Haar
restriction to two coordinates is product Haar.  Tensoring this statement
with `W^(tensor(d-1))` proves the slab and face assertions for the hard
field.  They are immediate for the iid exposed noises.

Along one chosen coordinate direction, sample two hard slabs
`K^(1),K^(2)` independently and Haar-uniformly from `K_(d-1)` and put

```text
K^(0)=-K^(1)-K^(2).                                  (4.5)
```

The three noise slabs are independent.  Hence, given the two remote full
slabs, the target hard slab is determined and the target noise slab is
fresh iid.  Restricting this statement to any transverse complete face
depends only on the corresponding two remote faces and is exactly the
preceding-level conditional kernel.  This proves every forward identity.

Conversely, given the target hard slab, one remote hard slab is Haar and the
other is given by (4.5).  For `d>=2`, its restriction to a transverse face
is Haar on `K_(d-2)` and depends on the target only through the corresponding
target face.  Remote noises are fresh.  This proves every adjoint identity;
at `d=1` the same statement is the scalar conditional law in Theorem 3.1.
Since all state spaces are finite, equality of these conditional laws is
equality on the complete `L^2` spaces, not only on a selected algebra.

Finally,

```text
dim_A K_d=(dim_A W)^d=2^d,                            (4.6)
```

while there are `3^d` independent noise cells.  This proves the first
formula in (4.3).  The remaining formulas follow by direct subtraction.
QED.

For a specified conditional entropy `s` at level `d`, take
`b=s/3^(d-1)` in (3.12).  Thus sharpness is not confined to one normalized
entropy scale.

---

## 5. Non-Shannon audit

The construction is stronger than a feasible polymatroid or a numerical
linear-programming point: it is an explicit finite probability law.
Consequently every homogeneous linear information inequality valid for all
entropic vectors holds on every collection of its cells, slabs, faces, and
deterministic functions.  This includes:

* all elemental Shannon inequalities and all consequences obtained after
  inserting `(F_ij)` and `(A_ij)` as equality constraints;
* the Zhang--Yeung inequality and its permutations, substitutions,
  conditioning, and grouping of variables;
* every DFZ inequality and every other universally valid non-Shannon
  inequality, including infinite families.

No finite list needs to be checked numerically: an actual distribution is a
certificate against **all** such improvements at once.

Ingleton requires a separate wording because it is not valid for arbitrary
entropic variables.  Here it is nevertheless justified.  For any subset of
the nine disjoint cell variables,

```text
H((X_ij)_(ij in S))
 =rank_A((K_ij)_(ij in S)) log q+|S|b.                (5.1)
```

The first term is a representable linear-rank function and satisfies
Ingleton.  The second is modular and contributes zero to every balanced
form of Ingleton.  The same decomposition holds for the nine disjoint
lower-level blocks in Theorem 4.1.  Thus adding Ingleton as an extra
constraint still leaves the sharp point (4.4).

### Corollary 5.1 (no entropic coefficient improvement)

From the hypotheses in Section 1, no universally valid information
inequality can imply, for any constants independent of the law,

```text
s'<c s                 with c<3,                     (5.2)
I'>c I                 with c>2,                     (5.3)
```

or any iterated consequence that is violated by

```text
s_d=3^(d-1)b,
I_d=2^(d-1)a.                                        (5.4)
```

In particular, the information defect cannot be forced to outrun the
`3^d` cell scale from this diagram.

#### Proof

Theorem 3.1 violates (5.2)--(5.3) at one step, and Theorem 4.1 violates any
claimed iterated strengthening, while satisfying the complete hypotheses
and every valid entropic inequality.  QED.

---

## 6. Exact boundary of the stress

The hard coordinate `K_v` is exposed inside `X_v`.  Hence each row has a
deterministic linear factor even though its total conditional entropy is the
arbitrary positive number `b`.  The row law is not full support relative to
the product of its cell marginals.  This is deliberate and must not be
hidden.

The R-189 nine-block entropy and conditional-independence hypotheses do not
forbid such a factor.  Therefore the construction conclusively blocks every
proof using only those hypotheses and universal entropy inequalities.  It
does not block a new theorem which first derives, from genuine soft
off-diagonal origin, a quantitative absence of deterministic common
information, uniform full support, a strong data-processing constant, or a
spatial one-orbit restriction.  None of those properties follows from the
displayed entropy vector or CIs alone.

Independent **hidden** cell noise would give full support, but R-201 proves
that it destroys the forward and adjoint response identities at the first
square.  Exposing the noise is exactly what preserves those identities here:
the hard target is reconstructed and the noise target remains fresh.  Thus
one cannot cite this stress as a full-support soft face tower, nor can one
discard it when auditing entropy-only arguments.

Finiteness is a property of the countermodel, not an assumption on the
original transformation or on its Kolmogorov--Sinai entropy.  A finite
countermodel already disproves a formal implication from the diagram CIs
and universal information inequalities.  No entropy of the whole standard
probability space, no entropy rate, and no finite-entropy generating
partition is used.  If an argument for a general system first passes to a
finite measurable partition, the same finite entropic implication is the
one refuted here.  The arbitrary alphabet choice in Section 3.1 also shows
that there is no alphabet-uniform gap hidden in the finite model.

---

## 7. Quantifier and inequality audit

1. All `F_ij` and `A_ij` are stated for every row, every target column, and
   the complete off-row/off-column blocks.  No cell-only channel identity is
   substituted for the full one.
2. Pairwise independence refers to complete rows and complete columns, not
   merely to individual cells or vanishing covariance.
3. The lower and upper bounds on `s'` are ordinary entropy inequalities;
   no asymptotic, Cesaro, or density-one limit appears.
4. Ingleton is invoked only for the representable-plus-modular stress, not
   as a universal entropic inequality.
5. Zhang--Yeung and DFZ are covered because the stress is an actual finite
   distribution, not because they were tested on a numerical relaxation.
6. The tower uses one fixed nonzero hard alphabet and one fixed noise law at
   all depths, so the sharp recursions are projectively coherent.
7. The model is a probability-law stress, not an off-diagonal cluster of
   powers of one mixing transformation.
8. The surviving possible input is specifically strict soft/full-support
   one-orbit structure; it is absent from the entropy/CI diagram and is not
   assumed here.
