# R-787: the Cantor common secret is spectrally localized only after the missing grouped-face release

## 0. Verdict

The midpoint Cantor leaf has an exact relative-square spectral lift.  For
one elementary endpoint payload put

```text
q_(a,b)=Q[(U^a f)(U^b g)],
Y_(a,b)=S(q_(a,b)),              S(q)=|q|^2-int|q|^2.       (0.1)
```

If `kappa` is the invariant joining which defines `Q`, form its relatively
independent square over the source.  On the two remote replicas set

```text
A=(X,X'),       W=U tensor U,
F=f tensor conjugate(f),        G=g tensor conjugate(g).    (0.2)
```

Then exactly

```text
|q_(a,b)|^2
 =E[(W^aF)(W^bG) | source].                         (0.3)
```

Thus the leaf square is the centered conditional top of the three-role law

```text
(source, W^a A, W^b A).                             (0.4)
```

For the Cantor times `a=x_d(omega)`, `b=C_d-x_d(omega)`, arithmetic
pairwise separation makes the source--first-endpoint and
source--second-endpoint marginals of every cluster product.  It does **not**
make the two grouped endpoint marginals product.  Their exact coefficient is

```text
int F W^(b-a)G d rho_A
 =||Q[f U^(b-a)g]||_2^2,                            (0.5)
```

with the evident polarized formula for a finite-projective payload.  Here
`rho_A` is the remote marginal of the relative square.  The diagonal action
`W` on `(A,rho_A)` need not be mixing, even though every original marginal
action is mixing.  Formula (0.5) is the same replicated full-top face which
appears in the two-leaf coefficient of R-786.

There is a sharp conditional Host--Assani lemma.  If, in addition to the
two automatic source faces, the grouped endpoint face in (0.5) converges to
product for a determining catalogue, every weak barycenter limit `y` obeys

```text
y=P_ac y,                                            (0.6)
```

where `P_ac` is the absolutely-continuous spectral projection of the source
Koopman operator.  Consequently a retained marked scalar would see only
`P_ac m`.  In the centered elementary top typing `Qf=Qg=0`, the grouped
product premise is stronger still: positivity makes the conditional square
zero.  Hence this premise is already a theorem-strength full-top release,
not a consequence of the four arithmetic endpoint gaps.

Without that premise, the only unconditional spectral fact about a nonzero
common weak limit is the ordinary one: because the source is mixing, its
spectral measure is continuous Rajchman.  It may be singular.  Localizing
the unsquared conditional amplitude does not help because the AC spectral
subspace is not an algebra.  An exact positive pairwise-independent
self-joining below has

```text
q in H_ac,             S(q) in H_sing\{0}.           (0.7)
```

Finally, even (0.6) would not yield a multiplicity contradiction.  One
nonzero `y` gives only spectral multiplicity at least one on the support of
its density.  Midpoint reroots and all Koopman translates of `y` remain in
one cyclic channel.  Multiplicity `m` requires a rank-`m` matrix spectral
density, equivalently `m` genuinely independent all-shift channels.  The
cross identities needed to prove that rank are again the four-square/eight-
slot full top of R-786.  Both finite and infinite Lebesgue multiplicity are
allowed for mixing systems and supply no contradiction by themselves.

The spectral route therefore sharpens, but does not close, the remaining
gate.  Along this route one must supply the missing grouped endpoint-product
premise and then a branch-closing consequence: zero in the special typing
`Qf=Qg=0`, or an additional orthogonality/same-row release in the general
polarized case.

```text
G_Cantor-full-top-graph-secret-release
 <- grouped endpoint product
    + zero/orthogonality (or another same-row release).        (0.8)
```

Grouped endpoint product alone is not asserted to be equivalent to the
gate: outside the special zero-mean condition above, Lemma 2.1 yields only
AC localization.

No universal multiple-mixing theorem and no graph-origin counterexample is
claimed.

---

## 1. Exact relative-square lift

Let `(Z,mu,T)` be the source system, `(X,nu,R)` the already grouped remote
system, and let `kappa` be an invariant joining of them.  Disintegrate

```text
kappa(dz,dx)=mu(dz) kappa_z(dx)                    (1.1)
```

and write

```text
(Qh)(z)=int h(x)dkappa_z(x),       QU_R=U_TQ.       (1.2)
```

Its relatively independent square over the source is

```text
rho(dz,dx,dx')=mu(dz)kappa_z(dx)kappa_z(dx').       (1.3)
```

Put `A=(x,x')`, let `rho_A` be the `A` marginal, and let
`W=U_R tensor U_R` be the diagonal remote Koopman operator on
`L2(rho_A)`.  For bounded `f,g`, define

```text
F(A)=f(x)conjugate(f(x')),
G(A)=g(x)conjugate(g(x')).                          (1.4)
```

Conditional independence of the two replicas gives, pointwise almost
everywhere in `z`,

```text
E_rho[(W^aF)(A)(W^bG)(A)|z]
 =|int (U_R^a f)(x)(U_R^b g)(x)dkappa_z(x)|^2
 =|Q[(U_R^a f)(U_R^b g)](z)|^2.                   (1.5)
```

This forms the relative square **after** the graph cluster and therefore
does not interchange a graph WOT limit with squaring.

Let `theta_d` be any probability law on signed pairs `(a,b)` and define a
three-coordinate joining by sampling `(z,A)` from `rho`, `(a,b)` from
`theta_d`, and recording

```text
(z, W^aA, W^bA).                                   (1.6)
```

Equivalently it is the barycenter of the pushforwards of `rho` under the
maps in (1.6).  Every such law is invariant under the diagonal action
`T times W times W`.  Its conditional `F,G` response is

```text
h_d(z)=int |q_(a,b)(z)|^2 dtheta_d(a,b),
b_d=h_d-int h_d= int Y_(a,b)dtheta_d(a,b).         (1.7)
```

For a finite-projective payload, expand the amplitude and its conjugate.
Equations (1.4)--(1.7) hold termwise for the resulting finite catalogue of
polarized `F_(i,j),G_(i,j)` tests.  No infinite tensor or unbounded diagonal
restriction is introduced at this stage.

### 1.1 The exact three pair marginals

Let `J:L2(rho_A)->L2(mu)` be conditional expectation from `rho` to the
source.  It intertwines `W` and `U_T`.  For centered bounded tests
`phi,H`,

```text
int phi(z) H(W^aA)drho
 =<phi,U_T^a JH> ->0                 as |a|->infinity. (1.8)
```

The conclusion is two-sided because `T` is invertible and mixing.  It also
holds after averaging over an arbitrary triangular law whenever

```text
theta_d{|a|<=L}->0                                  (1.9)
```

for every fixed `L`.  The same statement applies to `b`.  Thus the first
two pair marginals of any cluster of (1.6) are product under the full signed
escape conditions.

The third pair marginal is different.  Diagonal invariance of `rho_A`
gives exactly

```text
int H_1(W^aA)H_2(W^bA)drho_A
 =int H_1(A)W^(b-a)H_2(A)drho_A.                   (1.10)
```

For the tests (1.4), (1.5) integrated over the source yields

```text
int F W^nG drho_A=||Q[f U_R^n g]||_2^2.            (1.11)
```

Arithmetic escape of `|n|` would imply product only if the particular
action `W` on the relative-square law `rho_A` were mixing, or if a uniform
same-row release proved the corresponding determining correlations.  The
original marginal mixing does not imply this.  An invariant joining, and
in particular a relative-square joining, can carry a hidden invariant or
weak full-top sector under its diagonal action.

For the R-786 Cantor law,

```text
a=x_d(omega),          b=C_d-x_d(omega).            (1.12)
```

Almost surely `|a|`, `|b|`, and `|b-a|` escape, and the same is true for all
cross gaps from finitely many independent paths.  Equations (1.8)--(1.11)
show precisely why this arithmetic fact clears two grouped faces but not
the endpoint--endpoint face.

---

## 2. The conditional local-Host lemma

Denote by `P_K` and `P_ac` the source projections onto the Kronecker and
absolutely-continuous spectral subspaces.  The following is the useful
localized form of Host's theorem (also stated explicitly by Assani).

### Lemma 2.1 (grouped-product localization)

Suppose a cluster `Lambda` of (1.6) has all three pair marginals product.
For bounded endpoint tests `F,G`, put

```text
h(z)=E_Lambda[F(A_1)G(A_2)|z].                     (2.1)
```

Then

```text
h=P_Kh+P_ach.                                      (2.2)
```

If the source is mixing, `P_Kh=int h`, and hence

```text
h-int h=P_ac h.                                    (2.3)
```

**Proof.**  The endpoint systems need not initially be ergodic.  Let
`c_1,c_2` be their invariant ergodic-component labels, with

```text
rho_A=int rho_c deta(c).                           (2.4a)
```

The endpoint pair product makes `(c_1,c_2)` have law `eta tensor eta` and,
conditional on the two labels, makes the endpoint pair marginal
`rho_(c_1) tensor rho_(c_2)`.

The remaining pair products survive this conditioning.  Indeed, for every
bounded `psi(c_2)`,

```text
K(z,A_1)=E_Lambda[psi(c_2)|z,A_1]                 (2.4b)
```

is invariant under `T times W`.  Its reference marginal is
`mu tensor rho_A`.  Since `T` is mixing, it is weakly mixing; hence
`T times W` restricted to `mu tensor rho_c` is ergodic for every ergodic
endpoint component `rho_c`.  Therefore the invariant sigma algebra of
`T times W` is exactly the component-label algebra, and `K=k(c_1)`.
Independence of `c_1,c_2` then forces `k` to be the constant
`int psi deta`.  Thus `c_2` is independent of the complete pair `(z,A_1)`.
Symmetrically, `c_1` is independent of `(z,A_2)`.  It follows that the
conditional invariant joining `Lambda_(c_1,c_2)` has the three pair
marginals

```text
mu tensor rho_(c_1),
mu tensor rho_(c_2),
rho_(c_1) tensor rho_(c_2).                        (2.4c)
```

All three component systems are now ergodic.  Apply the local Host--Assani
projection identity to `Lambda_(c_1,c_2)` and integrate over the labels.
For every `phi in L2(mu)` this gives

```text
int phi(z)F(A_1)G(A_2)dLambda
 =int (P_Kphi)(z)F(A_1)G(A_2)dLambda
  +int (P_acphi)(z)F(A_1)G(A_2)dLambda.           (2.4d)
```

By the definition of conditional expectation, (2.4d) says that `h` is
orthogonal to the complement of `H_K direct_sum H_ac`, proving (2.2).
Mixing leaves only the constants in `H_K`, proving (2.3).  `QED`

The component reduction above is automatic because the source is weakly
mixing and all three pair marginals are product.  Endpoint nonergodicity is
therefore not an additional gate.  This does not help establish the third
pair product itself: `rho_A` remains an arbitrary relative-square marginal
whose diagonal action need not be mixing.

The identity is valid termwise for the finite polarized expansion of a
finite-projective square.  Consequently, if `b_d` in (1.7) converges weakly
to `y` and the grouped endpoint marginal converges to product on a
determining catalogue large enough for that expansion, then

```text
y=P_ac y.                                          (2.5)
```

This is a genuine response localization, stronger than the bare
contrapositive `H_ac!=0` recorded in R-771.  Its extra hypothesis is exactly
the grouped relative-square face which R-771 and R-786 do not possess.

There is a useful quantitative corollary for a retained mark.  If

```text
<m,b_d>-><m,y>,             |<m,y>|>=delta,
sup_d||b_d||_2<=B,                                 (2.6)
```

then (2.5) gives

```text
||P_acm||_2>=delta/B.                              (2.7)
```

This is not a contradiction when the source has an AC band.

### 2.2 Why the premise is already the missing release

If the elementary endpoint factors are centered and satisfy the stronger
proper-block conditions

```text
Qf=0,                    Qg=0,                     (2.8)
```

then

```text
int F drho_A=||Qf||_2^2=0,
int G drho_A=||Qg||_2^2=0.                         (2.9)
```

Product of the grouped endpoint marginal makes the mean of (1.5) zero.
But (1.5) is nonnegative, so its limiting conditional expectation and hence
the limiting elementary square response vanish.  Thus in the centered full-top typing,
the premise of Lemma 2.1 closes the packet before any spectral argument.

In the general polarized or noncentered typing, Lemma 2.1 gives AC
localization rather than automatic zero.  Either way, proving its third
pair-product premise from the literal graph chronology is theorem-strength
input.  Merely writing `|b-a|->infinity` in (1.10) assumes that `W` is
mixing on `rho_A`, which is the point at issue.

The exact logical implication is therefore

```text
grouped relative-square product
 -> centered common secret lies in H_ac;                    PROVED

P_sing y!=0
 -> grouped endpoint marginal is nonproduct;                 PROVED

arithmetic endpoint separation
 -> grouped relative-square product;                         NO. (2.10)
```

---

## 3. AC amplitudes can have singular centered squares

The failure of spectral localization through `S` is not an abstract
unitary pathology.  It occurs in a positive invariant pairwise-independent
self-joining of one mixing system.

Let `(Z_0,nu,R)` be a mixing probability system with purely singular
centered spectrum and choose a nonzero real bounded centered

```text
h in L_infinity(nu),        ||h||_infinity<=1.       (3.1)
```

Such systems are supplied, for example, by the standard mixing rank-one
singular-spectrum constructions.  Let `B={-1,1}^Z` be the fair Bernoulli
shift and take the common role system

```text
T=(Bernoulli shift) times R.                        (3.2)
```

Fix `0<delta<=1` and

```text
0<alpha<(1+delta)^(-1/2).                          (3.3)
```

Write the source role as `(epsilon,z)`.  Conditional on it, independently
at every time `j`, sample fair signs `(A_j,C_j)` with

```text
P(A_j=a,C_j=c | epsilon,z)
 =1/4[1+ac r_j],
r_j=alpha epsilon_j sqrt(1+delta h(R^jz)).         (3.4)
```

Give the two remote roles independent unused `R` coordinates, so all three
roles have the same state space and marginal action (3.2).  Equation (3.3)
makes (3.4) positive, and its shift-covariant definition makes the full law
diagonally invariant.

Every source--remote marginal is product because each individual remote
sign is conditionally fair.  The two complete remote processes are also
independent.  Indeed, for finite sets `I,J`, the mixed sign character

```text
E product_(i in I)A_i product_(j in J)C_j          (3.5)
```

vanishes if `I` and `J` differ, by a conditionally unpaired fair sign.  If
`I=J=K` is nonempty, conditioning gives `E product_(k in K)r_k`, which is
zero because it contains the product of distinct centered independent
source signs `epsilon_k`.  Thus every nonconstant character vanishes and
the remote pair law is product.  The unused `R` coordinates preserve this
conclusion.  The joining is pairwise independent.

For the two time-zero remote signs its conditional amplitude is

```text
q=E[A_0C_0 | epsilon,z]
 =alpha epsilon_0 sqrt(1+delta h(z)).               (3.6)
```

The Bernoulli sign makes all nonzero spectral coefficients vanish:

```text
<U_T^nq,q>=0                 (n!=0),
||q||_2^2=alpha^2.                                  (3.7)
```

Hence

```text
sigma_q=alpha^2 m_Haar,          q in H_ac.         (3.8)
```

On the other hand,

```text
S(q)=|q|^2-alpha^2=alpha^2 delta h,                 (3.9)
```

which is nonzero and has purely singular spectral measure.  This is fully
consistent with local Host: the theorem localizes the conditional
amplitude `q`, not a nonlinear square of `q`.

The construction is a positive PI self-joining of a mixing system, but it
is not claimed to be a pairwise-separated off-diagonal graph cluster or a
Cantor antidiagonal family.  Its force is exact and narrower:

```text
PI joining + q in H_ac + uniform L_infinity bound
 -> S(q) in H_ac;                                  FALSE. (3.10)
```

Therefore the R-771 warning that spectral projections are not positive
factors and that spectral bands are not algebras remains binding even after
the amplitude has been locally placed in the Haar band.

---

## 4. Multiplicity and orthogonal-channel audit

Let `y_1,...,y_m` lie in the AC spectral subspace.  Their matrix spectral
measure is defined by

```text
hat sigma_(i,j)(n)=<U^n y_i,y_j>.                  (4.1)
```

Choose Haar densities `g_(i,j)` and put

```text
G(z)=[g_(i,j)(z)]_(i,j<=m).                        (4.2)
```

The spectral theorem gives the exact multiplicity criterion

```text
mult_U(z)>=rank G(z)                 for Haar-a.e. z. (4.3)
```

In particular, one nonzero common secret proves only

```text
mult_U(z)>=1  on {d sigma_y/dm>0}.                 (4.4)
```

All its translates `U^ny` and all vectors `p(U)y` remain in the same
cyclic space, whose fiber rank is one.  To force `m` channels it is enough,
but genuinely necessary at the spectral level, to produce `m` vectors with
rank-`m` Gram density.  A convenient sufficient condition is

```text
<U^n y_i,y_j>=0       for every n and i!=j,         (4.5)
```

together with equivalent nonzero diagonal densities on a common band.

The Cantor boundary does not supply (4.5).  The coefficient between two
candidate leaf channels is exactly the covariance of two complete
conditional squares in R-786 (2.7).  After spatialization it retains four
conditional replicas and eight elementary endpoint slots.  Almost-sure
pairwise separation of all their integer times does not turn that full top
into a proper face.

There is a minimal spectral firewall.  In the multiplicity-one Haar model

```text
H=L2(T,m),             (Uphi)(z)=z phi(z),          (4.6)
```

fix `0!=y in H`.  For arbitrarily many pairwise-separated signed labels
`r_(d,omega)`, set

```text
X_(d,omega)=U^(r_(d,omega))y,
Y_(d,omega)=U^(-r_(d,omega))X_(d,omega)=y.          (4.7)
```

Every rerooted path has the same nonzero limit while the whole family has
fiber rank one.  This is not a positive graph-response model; it is the
exact countermodel to deriving multiplicity from labels, covariance and a
common rerooted limit alone.

Even infinite Lebesgue multiplicity would not be contradictory: Bernoulli
systems have such spectrum and mix of all orders.  Finite nontrivial
spectral multiplicities also occur for mixing transformations.  The needed
conclusion is decay of the particular full-top response, not a bare
multiplicity statement.

---

## 5. AC localization still has no uniform Fourier tail

Suppose the extra grouped-face premise has given `y=P_acy`.  If the
midpoint rerooted barycenters converge weakly to this fixed `y`, the marked
limit is simply

```text
<m,y>=<P_acm,y>.                                    (5.1)
```

There is no reason for the right side to vanish when the inherited mark has
an AC component.  Before a fixed weak limit has been extracted, the usual
moving-density obstruction is even sharper.  In the direct-integral model

```text
H_ac=integral_T^direct E_z dm(z),       (Uphi)(z)=zphi(z), (5.2)
```

a moving cross coefficient has the form

```text
int z^(n_d)<e_d(z),psi_d(z)>dm(z).                  (5.3)
```

Every fixed density in (5.3) is `L1` and obeys Riemann--Lebesgue.  The
diagonal family need not: on one Haar column take

```text
psi_d=U^(-n_d)e,       <e,U^(n_d)psi_d>=||e||^2.   (5.4)
```

Thus absolute continuity provides neither norm precompactness nor a common
Rajchman modulus.  This is the same quantifier boundary as R-771
Sections 3.3 and 5, now applied after the conditional common-secret
localization.

---

## 6. Final ledger and remaining gate

```text
relative square over the source
 -> exact conditional-square identity (1.5);                  PROVED

full signed escape of source-to-endpoint times
 -> the two source/endpoint grouped faces are product;        PROVED

full signed escape of endpoint difference
 -> the grouped endpoint/endpoint face is product;             NO
                                  W on rho_A need not mix

all three grouped faces product
 -> centered weak barycenter limit lies in H_ac;               PROVED
                                  local Host--Assani

centered proper-block typing + all three faces product
 -> elementary conditional square vanishes;                   PROVED

conditional amplitude q in H_ac
 -> centered square S(q) in H_ac;                              FALSE
                                  positive PI stress (3.4)

nonzero common AC secret y
 -> one nonzero Lebesgue channel;                              PROVED

Cantor path replication / endpoint separation
 -> spectral multiplicity at least two or infinity;            NO
                                  missing rank-Gram identity

finite or infinite Lebesgue multiplicity
 -> contradiction with mixing;                                FALSE

AC band + individual Riemann--Lebesgue
 -> uniform moving-response decay;                             FALSE

actual cofinal graph origin
 -> grouped relative-square release / rank-Gram orthogonality; OPEN.
```

### `G_Cantor-grouped-square-spectral-release`

For the fixed-data R-786 Cantor leaf family, retain the source-relative
square and the exact grouped endpoint tests before separating graph WOT
limits.  Prove either

1. the grouped endpoint marginal in (1.10) converges to product on a
   determining catalogue, so Lemma 2.1 applies after its automatic
   component reduction (and the centered top branch vanishes when (2.8)
   holds);
2. the two-leaf Gram densities have growing rank through a licensed
   all-shift orthogonality identity, followed by an actually contradictory
   structural bound; or
3. one complete grouped square releases by a same-row multiplication,
   collision, proper-face, compact-secret, reader-last/Bessel or typed
   mirror identity.

Option 1 is the spectral spelling of the full-top transfer already missing
in R-786, not a consequence of arithmetic separation.  Option 2 lacks both
the rank identity and a forbidden-multiplicity endpoint.  Option 3 is the
original graph-origin gate.  No option is proved here.

## Frozen inputs and references

```text
r771_anchored_incidence_spectral_channel_attack.md
r786_cantor_barycenter_weak_escape_attack.md
```

The projection identity used in Lemma 2.1 is the localized form of
B. Host, *Mixing of all orders and pairwise independent joinings of systems
with singular spectrum*, Israel J. Math. 76 (1991), 289--298; see also
I. Assani, *Multiple return times theorems for weakly mixing systems*,
Ann. Inst. H. Poincare Probab. Statist. 36 (2000), Theorem 1.
