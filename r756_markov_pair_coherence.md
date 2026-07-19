# R-756: Markov pair coherence, the multiplicative-domain boundary, and the inherited-reader axiom

## 0. Verdict

Work throughout **after** a protected R-519 positive-semidefinite pair node
has been supplied.  Nothing below identifies the R-753 bilinear scalar with
that node, releases the diagonal role labels, or proves
`G_PSD-identification` / `G_diagonal-spread`.

The pair-to-discrete question has one useful global form.  If `A_0>0` and

```text
A_0=sum_(bold e in E^t)||h_(bold e)||^2,
H=sum_(bold e in E^t)h_(bold e),                    (0.1)
```

then the exact normalized endpoint ratio is

```text
Q_disc/Q_pair=||H||^2/[M^(t/2) A_0].               (0.2)
```

Whenever all intermediate `kappa_j` are defined, the left side of (0.2)
also equals `product_(j<t)[kappa_j/sqrt(M)]`.  In particular this is
automatic when `H!=0`; the one-reader application below has that property.
As in R-754, (0.1) is the collision-permitting full Cartesian edge ledger.
Licensing the physical internally-disjoint mask without losing the lower
bound is a separate graph-origin/collision-deletion step.

Consequently one inherited reader `y` closes the **whole** coherence gate
at once if

```text
|<y,H>|^2 >= c M^(t/2) A_0 ||y||^2.                (0.3)
```

Equivalently, if `h_(bold e)=K v_(bold e)`,
`u=M^(-t/2)sum v_(bold e)`, `A_0<=C M^(t/2)`, and a reader obtained from
the fixed mark on the same completed compiler obeys

```text
||y||^2<=B,        |<y,Ku>|>=rho>0,                 (0.4)
```

then the ratio in (0.2) is at least `rho^2/(BC)`.  Thus a genuinely
**adapted inherited normalized-flat response** would prove cumulative
pair coherence; local lower bounds for every `kappa_j` are unnecessary.

The currently available phrase “there is an inherited bounded mark” does
not include (0.3) or (0.4).  Positivity, Jensen, the Markov module identity,
and proper-face scalar deletion do not manufacture that response.

There is a sharp equality boundary.  An unscaled identity Gram field
`G=I` is impossible for a proper-face conditional Markov channel on
bounded sign payloads: equality in Kadison puts every payload in the
multiplicative domain, where a proper-face product is simultaneously zero
and a product of two unit-modulus images.  But this argument is completely
nonquantitative.  A scaled identity `G=a_M I`, `a_M downarrow 0`, has the
same `kappa_j=1` and has Kadison defect `1-a_M`, not `o(1)`.

An exact invariant relative-factor Markov square realizes this scaled
stress.  With `a_M=M^(-t/2)` it has a positive unit-normalized protected
pair trace, every `kappa_j=1`, and hence loses `M^(-t/2)` along the
pair-to-discrete chain.  It may carry a fixed bounded factor mark, fixes
that mark exactly, and satisfies the exact factor-module identity.  What
it does **not** carry is a nonzero adapted response of that mark to the
protected flat, nor is its relative diagonal noise a completed
proper-product off-diagonal graph hierarchy of powers of one `T`.

Therefore Markov/conditional-square algebra alone does **not** prove Gate
`G_pair-coherence`.  A shortest convenient sufficient axiom for this route
is (0.3), or its local R-755 reader-family version, with readers inherited
from the original marked graph response on the same one-`T` chronology.
It is not asserted to be necessary for every abstract coherent Gram field.
The stress below is an implication stress, not a counterexample to multiple
mixing.

No proof or counterexample for the Rokhlin multiple-mixing problem is
claimed.

---

## 1. The global cumulative reader identity

Let `E` be the protected edge-label set, `|E|=M`, and let

```text
G(bold e,bold f)=<h_(bold e),h_(bold f)>,
bold e,bold f in E^t.                               (1.1)
```

Use exactly the pair-splitting order of R-754.  Its raw quantity before
any ket/bra pair is split is

```text
R_0=sum_(bold e)||h_(bold e)||^2=A_0.               (1.2)
```

After all `t` pairs have been split, every ket label and every bra label is
summed independently, so

```text
R_t=sum_(bold e,bold f)G(bold e,bold f)
   =||sum_(bold e)h_(bold e)||^2
   =||H||^2.                                        (1.3)
```

At the `j`th adjacent split R-754 gives

```text
R_(j+1)/R_j=kappa_j,
Q_(j+1)/Q_j=kappa_j/sqrt(M),                        (1.4)
```

provided `R_j>0`.  Also Cauchy gives `R_(j+1)<=M R_j`.  Hence `H!=0`
implies `R_t>0` and therefore every preceding `R_j>0`; multiplying (1.4)
then proves the product form of (0.2).  Without that nonvanishing premise,
the endpoint ratio (0.2) remains exact, but after the first zero an
individual `kappa_j` may be the undefined quotient `0/0`.  No Markov,
graph, or limiting assertion is used.

### Proposition 1.1 (one-reader cumulative closure)

For any nonzero Hilbert reader `y`,

```text
Q_disc/Q_pair
 >=|<y,H>|^2/[M^(t/2) A_0 ||y||^2].                 (1.5)
```

If the response is nonzero, `H!=0`, so the left side is also the product
of the `kappa_j/sqrt(M)` factors.

If `h_(bold e)=K v_(bold e)` and

```text
u=M^(-t/2)sum_(bold e)v_(bold e),                   (1.6)
```

then

```text
H=M^(t/2)Ku                                         (1.7)
```

and therefore

```text
Q_disc/Q_pair
 >=M^(t/2)|<y,Ku>|^2/[A_0||y||^2].                 (1.8)
```

In particular, (0.4) and `A_0<=C M^(t/2)` imply the lower bound
`rho^2/(BC)`.

#### Proof

Cauchy--Schwarz gives `||H||^2>=|<y,H>|^2/||y||^2`.
Insert this in (0.2) to obtain (1.5).  Equations (1.6)--(1.7) give
(1.8), and the stated bounds finish the proof.  QED.

The upper trace scale in Proposition 1.1 is not an extra mystery if the
protected pair coefficient has already been compiled as a uniformly
bounded unit coefficient with the standard R-738 normalization: in the
stripped ledger that assertion is exactly `M^(-t/2)A_0=O(1)`.  The new
content is the **same-compiler** response `|<y,Ku>|>=rho`, not the trace
bookkeeping.

Proposition 1.1 is the cumulative version of the R-755 reader inequality.
It also shows why proving `kappa_j>=c_j sqrt(M)` separately can be too
strong: coherence may be created only at late releases while the product
in (0.2) remains positive.

---

## 2. What exact Markov algebra rules out

Let `(X_1,...,X_t)` have product law and let

```text
K:L2(X_1 times ... times X_t)->L2(A)                (2.1)
```

be a state-preserving positive unital conditional Markov operator.  The
proper-face hypothesis says that a centered product depending on a
nonempty proper set of the remote roles is killed by `K`.

Choose bounded sign systems `x_(i,e)`, `e in E`, which are
pairwise orthogonal within every role, and put

```text
v_(bold e)=product_(i=1)^t x_(i,e_i),
v_(bold e)^2=1.                                     (2.2)
```

The conditional square has

```text
P=K^*K,
G(bold e,bold f)=<K v_(bold e),K v_(bold f)>.       (2.3)
```

### Lemma 2.1 (unit identity Gram is impossible)

Assume `M>=2`, `t>=2`, and that the catalogue contains two distinct tuples
`bold e,bold f` which agree in at least one role.  Then (2.1)--(2.3),
proper-face deletion, and

```text
G(bold e,bold f)=1_(bold e=bold f)                  (2.4)
```

are incompatible.

#### Proof

For every tuple, (2.4) says `||K v_(bold e)||_2=1`.  Kadison gives

```text
|K v_(bold e)|^2<=K(v_(bold e)^2)=1.               (2.5)
```

The two sides of (2.5) have the same integral, so equality holds almost
surely.  Thus `v_(bold e)` belongs to the multiplicative domain of `K`:

```text
K(v_(bold e)g)=K v_(bold e) K g                    (2.6)
```

for every bounded `g`.

Take `g=v_(bold f)`.  The product `v_(bold e)v_(bold f)` cancels every
role on which the tuples agree.  On every remaining role the two labels
are distinct, so pairwise orthogonality makes the corresponding sign
product centered.  Since the tuples are distinct and agree somewhere,
the remaining centered product depends on a nonempty proper set of roles.
Proper-face deletion and (2.6) give

```text
0=K(v_(bold e)v_(bold f))
  =K v_(bold e) K v_(bold f).                       (2.7)
```

Both factors on the right have modulus one by (2.5), a contradiction.
QED.

This rejects the literal norm-one Bernoulli identity Gram as a complete
proper-face conditional square.  It does not reject the R-754 finite-stage
stress in its stated scope: that stress supplied a local Gram family, not
the entire conditional Markov compiler.

### 2.1 Why Kadison gives no square-root coherence scale

Suppose instead that on the selected catalogue

```text
G(bold e,bold f)=a_M 1_(bold e=bold f),
0<a_M<1.                                             (2.8)
```

Then

```text
int [K(v_(bold e)^2)-|K v_(bold e)|^2]=1-a_M.       (2.9)
```

For the scale relevant below, `a_M->0`, the multiplicative-domain defect
tends to one.  There is no approximate form of (2.6).  Proper-face
deletion may still say `K(v_(bold e)v_(bold f))=0`, but it gives no lower
bound on `K v_(bold e) K v_(bold f)`; those are different expressions
until (2.6) is licensed.

Jensen has the same direction problem.  It bounds moments of `Kf` from
above by moments of `f`; it does not create positive cross inner products
between the `M` images at one release.  Scaling in (2.8) cancels from
`kappa`, so no estimate depending only on the size of (2.9) can prove
`kappa>=c sqrt(M)`.

### 2.2 A proper-face conditional-square selector with `kappa=1`

The scaled boundary is not merely an abstract positive matrix.  Let every
remote role carry `M` independent signs `x_(i,e)` and put

```text
v_(bold e)=product_i x_(i,e_i),
L=M^t.                                                (2.10)
```

Independently choose a uniform tuple `J in E^t` and let the anchor be

```text
A=(J,B),                 B=v_J(X).                  (2.11)
```

The joint law of `(A,X_1,...,X_t)` is proper-product.  Indeed, after any
proper set of remote roles is fixed, at least one missing sign in
`v_J(X)` remains fair, so `(J,B)` is still uniform and independent of the
retained roles.

Let `Kf=E(f(X)|J,B)`.  Orthogonality of distinct Walsh characters gives
the exact formula

```text
K v_(bold e)=1_(J=bold e) B.                        (2.12)
```

Hence its genuine conditional square `P=K^*K` has

```text
<v_(bold e),P v_(bold f)>
 =<K v_(bold e),K v_(bold f)>
 =L^(-1)1_(bold e=bold f).                          (2.13)
```

Thus all proper faces are product, the Gram is scaled identity, and every
R-754 split has `kappa_j=1`.  This exact model confirms that the
multiplicative-domain contradiction at scale one has no scale-free
version.

Its firewall is equally exact: the protected trace is only

```text
A_0=L times L^(-1)=1,
M^(-t/2)A_0=M^(-t/2)->0.                            (2.14)
```

So it is not a simultaneous stress to the already-granted positive
normalized pair entrance.  It tests P1 algebra locally and leaves the P0
normalization premise unsatisfied.  Conversely, the next stress keeps the
pair normalization positive but deliberately loses the full proper-face
graph origin.  Neither is advertised as a completed marked graph model.

---

## 3. Exact invariant relative-factor Markov stress

This section realizes (2.8) as an honest invariant Markov square and keeps
the normalized protected pair trace positive.  It deliberately isolates
the origin axiom that is absent.

Let `T` be a two-sided Bernoulli shift whose one-time alphabet contains:

1. a factor coordinate `b in {-1,1}`; and
2. for every tested depth `d`, independent sign coordinates
   `x_(d,i,e)`, `1<=i<=t`, `e in E_d`.

Let `mathcal B` be the invariant sigma-field generated by the entire
`b`-process and write `E_B` for conditional expectation onto it.  The
whole transformation is Bernoulli and hence mixing of all orders.  The
fixed observable `b_0` is a bounded inherited factor mark.

At depth `d`, put `M=|E_d|` and

```text
v_(bold e)=product_(i=1)^t x_(d,i,e_i),
bold e in E_d^t.                                    (3.1)
```

Conditionally on `mathcal B`, these are orthonormal signs and
`E_B v_(bold e)=0`.

For `0<a_d<1`, define

```text
K_d=E_B+sqrt(a_d)(I-E_B)
   =sqrt(a_d)I+[1-sqrt(a_d)]E_B,                    (3.2)

P_d=K_d^*K_d=E_B+a_d(I-E_B).                       (3.3)
```

Both are state-preserving positive unital Markov operators, both commute
with `T`, and `P_d` is literally the conditional square of `K_d`.  They
also have the exact factor-module property

```text
K_d(c f)=c K_d f,        P_d(c f)=c P_d f
for c in L-infinity(mathcal B).                     (3.4)
```

In particular `K_d b_0=P_d b_0=b_0`: the bounded mark is fixed with no
loss.

Set

```text
h_(bold e)=K_d v_(bold e)=sqrt(a_d)v_(bold e).      (3.5)
```

Then exactly

```text
G(bold e,bold f)
 =<h_(bold e),h_(bold f)>
 =a_d 1_(bold e=bold f).                            (3.6)
```

For every stage `j` of the R-754 splitting chain, sums with different
remaining tuple labels stay orthogonal.  Hence

```text
R_j=a_d M^t,
kappa_j=1,                 0<=j<t.                  (3.7)
```

Choose

```text
a_d=M^(-t/2).                                      (3.8)
```

Then the stripped protected-pair unit trace and the cumulative ratio are

```text
M^(-t/2)R_0=1,
product_(j<t)[kappa_j/sqrt(M)]=M^(-t/2)->0.         (3.9)
```

Thus positive normalized pair mass, Markov positivity, a genuine
conditional square, stationarity, an invariant relative factor, an exact
module identity, and a fixed bounded mark do not by themselves force
pair coherence.

The missing marked condition is visible without asymptotics.  For the
unit tuple flat

```text
u_d=M^(-t/2)sum_(bold e)v_(bold e),                 (3.10)
```

every `mathcal B`-measurable reader `y`, including every bounded function
of the inherited mark, satisfies

```text
<y,K_d u_d>=0.                                      (3.11)
```

So (0.4) fails exactly.  The module identity transports a response which
already exists; it cannot create one from an orthogonal relative sector.

### 3.1 Firewall: what this stress is not

The relative-noise joining of `P_d` has a diagonal/resampling component.
It therefore does not have all `2t` proper role marginals product.  The
functions in (3.1) are pure full-role functions and their scalar
proper-face expectations vanish, but that is weaker than saying the whole
joining is a protected proper-product graph row.

Moreover `P_d` is an invariant Markov square chosen on the Bernoulli
system, not the completed R-519 compiler obtained from one fixed
nonproduct off-diagonal graph cluster of powers of that same shift.  Since
the Bernoulli shift mixes of all orders, no such bad graph cluster exists
here.  The scale `a_d` and the relative coordinate block also move with
the tested depth.

Accordingly (3.6)--(3.9) are an **invariant Markov implication stress**.
They prove that soft Markov/Jensen/module reasoning cannot establish the
gate.  They do not refute a theorem using completed one-`T` graph origin,
and they are not a counterexample to multiple mixing.

---

## 4. Proper faces and readers: the exact missing implication

At one split R-755 uses tail readers `y_alpha` and gives

```text
kappa_j/sqrt(M)
 >=R_(y,j)^2/[sqrt(M) A_jY_j].                      (4.1)
```

There are two legitimate ways to finish P1:

```text
local adapted readers:
R_(y,j)^2>=c_j sqrt(M) A_jY_j,
inf product_j c_j>0;                               (4.2)

one cumulative reader:
|<y,H>|^2>=c M^(t/2)A_0||y||^2.                    (4.3)
```

Equation (4.3) is sufficient by Proposition 1.1 and is weaker than asking
for a lower bound at every intermediate split.  A physical proof may use
proper-face deletion to remove illegal reader components, Jensen to bound
their budgets, and the factor module identity to transport the fixed
mark.  But those operations supply (4.2) or (4.3) only after proving that
the mark has nonzero projection on the corresponding protected flat in
the **same** compiler.

The convenient remaining sufficient handoff can therefore be named

```text
G_inherited-reader:
the original bounded marked graph response survives the protected
R-519 compiler as readers satisfying (4.2) or (4.3), on one frozen
one-T chronology and after proper-face/collision deletion.             (4.4)
```

Merely having a fixed mark, even one in the multiplicative domain of every
`K_d`, is strictly weaker: Section 3 satisfies that statement and fails
(4.4) identically.  Conversely, once (4.3) is included in what “inherited
mark” means, cumulative `G_pair-coherence` is already proved by (1.5); no
additional Markov rigidity lemma is needed.

No abstract necessity is claimed.  If provenance restrictions are dropped,
the choice `y=H` makes (4.3), up to the value of its constant, just the
endpoint ratio itself.  The content of (4.4) is precisely that a reader is
transported from the original fixed mark through the same physical compiler.

This distinction prevents a circular conclusion.  The original
nonproduct response lives before the address/conditional-square compiler.
Calling it inherited after the compiler is justified only when the
quantitative same-row identity (4.4) has actually been established.

---

## 5. Exact handoff

The pair-to-discrete ledger, conditional on the already obtained protected
pair node, is now:

```text
protected Gram field
 -> exact cumulative identity (0.2);                         PROVED

same-compiler inherited normalized-flat response (0.4)
 + protected trace upper scale
 -> positive cumulative kappa product;                      PROVED
                                                               conditionally

Markov positivity + Jensen + fixed factor mark + module
 + scalar proper-face deletion
 -> inherited normalized-flat response;                     FALSE as a soft
                                                               implication

completed marked nonproduct one-T graph provenance
 -> G_inherited-reader (4.4);                                OPEN

G_inherited-reader
 -> G_pair-coherence / Gate P1.                              PROVED
                                                               conditionally
```

The result neither reopens nor closes `G_PSD-identification` or
`G_diagonal-spread`.  It says exactly what must be transported after those
entrance questions have been granted: not another abstract positivity
property, but a normalized response of the original mark to the protected
flat (or equivalent adapted tail readers) on the same physical graph
chronology.
