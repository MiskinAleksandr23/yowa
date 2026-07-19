# R-774: thin-gap matching, the two-parameter square, and the non-Schatten firewall

## 0. Verdict

The many-thin-gap alternative isolated in R-773 is not closed by the
registered spectral or proper-face inputs.  It does, however, have one exact
analytic formulation and two useful dual pictures.

Let `E_d` be an oriented matching of word addresses, let

```text
D_g={u:(u,v) in E_d and s_v-s_u=g},
j_g=|D_g|,
N=|W_d|,                 P=binom(N,2),               (0.1)
```

and assume `j_g<delta N` on the thin part.  On the actual directing source
write

```text
h_(u,v)=V^(s_u)h_g,             q_g=|h_g|^2,
a_g=<j_g^(-1)sum_(u in D_g)V^(-s_u)m,q_g>.          (0.2)
```

The protected thin trace is

```text
Q_d^thin=P^(-1/2)sum_g j_g Re a_g.                  (0.3)
```

R-773's desired estimate

```text
sum_g |a_g|^2<=C_joint                              (0.4)
```

is exactly sufficient: since `sum_g j_g<=N/2` and
`sum_g j_g^2<=delta N sum_gj_g`, it gives

```text
|Q_d^thin|<=sqrt(delta N sum_gj_g/P)sqrt(C_joint)
            <=(sqrt(delta)+o(1))sqrt(C_joint).       (0.5)
```

There are two exact ways to write the coefficient in (0.2).

1. On the conditional relative square, it is a two-parameter triple
   correlation

   ```text
   Phi(s,g)=int mtilde W^s A W^(s+g)B
           =<W^(-s)mtilde,M_A W^gB>.                (0.6)
   ```

   The multiplication operator between the two orbit directions prevents
   (0.6) from being an automatic coefficient of a unitary `Z^2` action.
   More importantly, the diagonal action `W` on the full protected relative
   square is not known to be mixing in the surviving full-role channel.

2. Pulling the same square back to one protected arm gives

   ```text
   z_(s,t)=U^sF U^tG,
   Phi(s,t)=<z_(s,t),A_m z_(s,t)>,
   A_m=Q^*M_mQ.                                     (0.7)
   ```

   Here the displayed self-adjoint quadratic form assumes that the
   phase-polarized mark `m` is real; for a complex mark split real and
   imaginary parts (or use the corresponding adjoint multiplier).  For a
   centered single-pair factor, recursive four-window separation plus
   fourfold mixing can make the `z_(s,t)` a Bessel family.  Qualitative
   cross-separation without recursive `O(1/M)` Gram control is not enough,
   and a nonfactorized multi-role product requires the corresponding higher
   already-known mixing order.  Bessel vectors do not control
   the sum of the quadratic diagonals in (0.7).  For an orthonormal family
   and `A_m=I`, every off-diagonal Gram entry is zero and every displayed
   diagonal is one.  A dimension-free conclusion requires compact or
   Schatten information on `A_m`.  None is available: on the factor copy
   `Q^*L2(C)`, the operator `A_m` is unitarily equivalent to multiplication
   by `m`, which is noncompact and non-Hilbert--Schmidt whenever `m` is
   nonzero on a nonatomic factor.

These are dual versions of the same firewall.  Linearizing the conditional
square loses a licensed mixing action; returning to the mixing base changes
the fixed reader into a bounded non-Schatten quadratic operator.

There is a clean sufficient spectral statement.  If the entire table
`Phi(s,g)` is the Fourier table of one function in `L2(T^2)` with a uniform
norm bound, then Parseval and Jensen prove (0.4).  A fixed finite family of
such channels works as well.  This is not supplied by qualitative mixing.
Even a genuine mixing `Z^2` matrix coefficient need not have square-summable
Fourier coefficients, and R-230 proves the stronger fact that a fixed
Bernoulli triple correlation can lie in `c_0(Z^2)\B(Z^2)`.

R-742 does not bridge the gap.  Its additive energy is the Haar `L2` norm
of one matched polynomial.  Comparing that norm with a spectral-channel
norm uniformly requires a bounded Haar density (or another explicitly
licensed embedding estimate).  Neither Rajchman decay nor proper faces give
such an estimate for the moving family `(q_g)`.

Finally, an exact Bernoulli conditional-source stress shows that every
stated soft and co-orbit property still permits failure of (0.4).  It uses
literal binary hierarchy word times, a complement matching with
`j_g=1` for all `N/2` edges, one fixed mixing source action, one fixed mark,
one fixed conditional expectation, exact conditional proper faces, a fixed
vertex-pair payload type, uniform `L4`, and

```text
h_(u,v)=V^(s_u)h_g,
sum_g|a_g|^2=(N/2)a^2,
Q_d^thin ->a/sqrt(2)>0.                              (0.8)
```

Its physical edge vectors are orthogonal.  The deliberate missing property
is the decisive one: its gap feature is selected from a growing family of
independent tracks and shifted back by the decoded starting address.  It is
not the relative-gap orbit polynomial of one fixed one-`T` graph payload.
Thus it is an implication stress, not a graph counterexample.

The minimal remaining assertion is consequently

```text
G_thin-gap-JOINT-Bessel/release:
  the actual fixed-payload same-row graph compiler either satisfies
  the restricted square-sum (0.4) on every thin matching sector, or
  releases the same marked scalar to a licensed common-root,
  Cartesian, or collision endpoint.                              (0.9)
```

No proof or counterexample to universal multiple mixing is obtained.

---

## 1. The exact thin-gap normalization

Orient the matching once and partition it by its exact signed word gap.
The starting sets `D_g` are pairwise disjoint, and

```text
sum_gj_g=J<=N/2.                                      (1.1)
```

For the fixed centered inherited mark `m`, put

```text
B_g=j_g^(-1)sum_(u in D_g)V^(s_u),
a_g=<B_g^*m,q_g>,              q_g=|h_g|^2.          (1.2)
```

Constants may be subtracted from `q_g` because `<m,1>=0`.  Source/arm
intertwining gives

```text
j_ga_g=sum_(u in D_g)<m,V^(s_u)q_g>.                (1.3)
```

This is the exact marked coefficient; replacing the average of the
diagonal squares in (1.3) by the square of one coherent average is not
licensed.

On the thin sector,

```text
sum_gj_g^2<=(max_gj_g)sum_gj_g<=delta N J.           (1.4)
```

Hence Cauchy--Schwarz gives

```text
|Q_d^thin|
 <=P^(-1/2)(sum_gj_g^2)^(1/2)(sum_g|a_g|^2)^(1/2), (1.5)
```

which is (0.5).  Notice the quantifier in (0.4): it is a single bound for
the whole gap family, not one bound for each gap.  R-736 gives the latter
kind of control after a positive-density average; it does not sum over a
growing adaptive family of singleton gaps.

### 1.1 An equivalent restricted two-parameter form

Define

```text
Phi(s,g)=<m,V^s q_g>.                                (1.6)
```

Then

```text
a_g=j_g^(-1)sum_(u in D_g)Phi(s_u,g).                (1.7)
```

Thus the shortest analytic target is the restricted sampling inequality

```text
sum_g |j_g^(-1)sum_(u in D_g)Phi(s_u,g)|^2<=C.       (1.8)
```

No global `Z^2` theorem is logically required.  A proof of (1.8) only on
the physical word-gap sampling set would be enough and would be weaker than
placing all of `Phi` in a global Fourier--Stieltjes class.

---

## 2. The exact relative-square formula

Let `(Y,nu,U)` be the completed protected arm, `(C,mu,V)` its directing
source, and

```text
Q:L2(Y)->L2(C),             QX=E[X|C],
QU=VQ.                                               (2.1)
```

The identity `h_g=QF_g` by itself imposes no relation between different
gaps: the bounded vectors `F_g` may be selected independently.  Grant the
stronger natural fixed-pair provenance

```text
F_g=F_0 U^gF_1                                      (2.2)
```

with fixed bounded `F_0,F_1`.  The multi-role case gives the same argument
with a fixed finite product of orbit functions.

Let

```text
(Z,rho)=(Y times_C Y,nu times_C nu),
W=U times_C U.                                      (2.3)
```

On the two conditional replicas put, with the appropriate conjugations,

```text
A(y^0,y^1)=F_0(y^0)conjugate(F_0(y^1)),
B(y^0,y^1)=F_1(y^0)conjugate(F_1(y^1)),
mtilde=m o pi_C.                                    (2.4)
```

Conditional independence gives the exact identity

```text
<m,V^s|QF_g|^2>
 =int_Z conjugate(mtilde) W^sA W^(s+g)B drho.        (2.5)
```

For real functions, or after absorbing conjugations into the fixed
vectors, invariance of `rho` rewrites this as

```text
Phi(s,g)=<W^(-s)mtilde,M_A W^gB>_(L2(rho)),          (2.6)
```

where `M_A` is multiplication by `A`.

### 2.1 What the spectral theorem actually supplies

Let `E_W` be the spectral resolution of `W`.  Formula (2.6) gives the
separately countably additive bimeasure

```text
beta(E,F)=<E_W(E)mtilde,M_AE_W(F)B>.                 (2.7)
```

Formally,

```text
Phi(s,g)=double-int z^s w^g dbeta(z,w),              (2.8)
```

up to the fixed sign convention.  A bounded bimeasure need not extend to a
finite-variation Borel measure on `T^2`.  Such an extension is precisely
the missing step needed to call (2.8) a Fourier--Stieltjes coefficient of
`Z^2`.

The usual Hilbert--Schmidt vectorization makes the issue concrete.  Left
and right multiplication by `W` define a unitary `Z^2` action on the
Hilbert--Schmidt operators.  It could turn (2.6) into one coefficient if
the middle operator supplied a Hilbert--Schmidt vector.  On a nonatomic
space a nonzero multiplication operator `M_A` is not even compact, hence
is not Hilbert--Schmidt.

This is not only a technical possibility.  R-230 constructs one Bernoulli
automorphism and three fixed bounded centered functions for which

```text
(n,k) -> int G_0 (G_1 o W^n)(G_2 o W^k)
```

lies in `c_0(Z^2)` but not in `B(Z^2)`.  It has exactly the
fixed-multiplication/two-orbit shape of (2.6).  The additional
conditional-square structure in (2.4) may be useful only through a new
theorem specific to that structure; the spectral theorem and positivity
alone do not provide it.

### 2.2 Why the relative-square action is not a mixing shortcut

The base transformation may already be known to mix through order four.
The action `W` in (2.3), however, acts on the protected relative square,
not on an ordinary product of independent base copies.  The protected
source is exactly where the nonproduct conditional square lives.  No
registered theorem says that `W` is mixing on its full-role top sector.

Hoeffding-decompose `A` and `B` over the physical roles.  A term omitting
an active role is a proper-face term and is killed by the registered
proper-face/lower-order inputs after the relevant separations.  Centering
also removes the constant term.  What remains is the term containing every
active role in both replicas.  That full-top term is the marked protected
entrance itself.  Declaring either surviving factor proper would delete the
response rather than estimate it.

Thus neither centering nor proper faces turns (2.5) into a correlation of
low enough order on a known mixing action.

---

## 3. The dual arm-pullback formula

The same calculation can be kept on one arm.  After finite phase
polarization take the mark `m` real; a complex mark is the sum of its real
and imaginary channels.  For an oriented physical edge with endpoint times
`(s,t)`, put

```text
z_(s,t)=U^sF_0 U^tF_1,             t-s=g.           (3.1)
```

Then, exactly,

```text
<m,|Qz_(s,t)|^2>
 =<Qz_(s,t),M_mQz_(s,t)>
 =<z_(s,t),A_mz_(s,t)>,
A_m=Q^*M_mQ.                                        (3.2)
```

This picture restores access to mixing of the original physical base.  For
one centered fixed-pair factor, choose the edge packet recursively so that
all four-window off-diagonal correlations are `O(1/M)`; fourfold mixing then
makes the off-diagonal Gram entries of `z_(s,t)` small and Gershgorin gives
a depth-independent Bessel bound.  Mere qualitative cross-separation is not
a uniform Gram estimate.  For a multi-role factorized top tensor, it is
enough that one varying coordinate supplies this four-window decay while
the other tensor factors stay uniformly bounded.  Without that
factorization one must assume mixing through the full number of occurrence
windows, not merely order four.

That conclusion is not (0.4).  If `Z:ell2(E)->L2(Y)` is the synthesis map
`Z delta_e=z_e`, Bessel says only

```text
||Z||^2=||Gram(z_e)||_op<=C.                         (3.3)
```

The marked trace is the finite diagonal

```text
sum_e<z_e,A_mz_e>=Tr(Z^*A_mZ).                      (3.4)
```

For a bounded `A_m`, (3.3) gives at best a bound proportional to the number
of edges.  Take orthonormal `z_e` and `A_m=I`: (3.3) holds with `C=1`, while
the sum in (3.4) is exactly `|E|`.  This is the critical trace scale.

There is no hidden compactness in (3.2).  The factor embedding

```text
Q^*:L2(C)->L2(Y)                                    (3.5)
```

is an isometry and `QQ^*=I`.  Therefore, on its range,

```text
A_m Q^*f=Q^*M_mf.                                   (3.6)
```

If `C` is nonatomic and `m` is nonzero, `M_m` is noncompact: choose
infinitely many disjoint normalized indicators inside a set on which
`|m|>=epsilon`.  Their images stay pairwise separated in norm.  Hence
`A_m` is noncompact and in particular non-Hilbert--Schmidt.

Compactness would at least make diagonal coefficients vanish uniformly on
weakly null Bessel packets; a uniform Hilbert--Schmidt bound would give an
`ell2` diagonal estimate.  Neither follows from conditional expectation,
boundedness of the mark, proper faces, or mixing of the base.

Equations (2.5) and (3.2) are the exact duality:

```text
relative square: linear reader, but no licensed full-top mixing;
physical arm:    licensed cross-edge Bessel, but a non-Schatten reader.
                                                               (3.7)
```

---

## 4. A sufficient joint Haar-density lemma

The following is the clean positive endpoint of the spectral attack.

### Lemma 4.1 (joint `L2` polyspectral channel)

Suppose one fixed function `R in L2(T^2)` satisfies

```text
Phi(n,g)=Rhat(n,g)                                   (4.1)
```

for all sampled integers, with `||R||_2<=L`.  Then for every matching and
every exact-gap partition,

```text
sum_g |j_g^(-1)sum_(u in D_g)Phi(s_u,g)|^2<=L^2.    (4.2)
```

The same holds for a fixed finite sum of such channels, with the bound
obtained by Minkowski.

#### Proof

For each gap, Jensen gives

```text
|j_g^(-1)sum_(u in D_g)Rhat(s_u,g)|^2
 <=j_g^(-1)sum_(u in D_g)|Rhat(s_u,g)|^2.           (4.3)
```

All lattice points `(s_u,g)` in the right side are distinct, and
`j_g^(-1)<=1`.  Sum (4.3), enlarge to all of `Z^2`, and apply Parseval:

```text
sum_g|a_g|^2
 <=sum_((n,k) in Z^2)|Rhat(n,k)|^2
 =||R||_2^2.                                        (4.4)
```

This proves (4.2).  QED.

A bounded Haar density is a sufficient special case, but `L2` is the exact
condition used here.  The conclusion is stronger than needed globally:
only the restriction (1.8) is required.

### 4.1 A mixing `Z^2` coefficient is still insufficient

Let `r` be a positive probability density on `T^2` which belongs to `L1`
but not `L2`; for example, after normalization near the origin,

```text
r(x,y)=c |x|^(-3/4)|y|^(-1/4).                     (4.5)
```

Its Fourier transform is a coefficient of the `Z^2` multiplication
representation on `L2(r dm_2)`.  Riemann--Lebesgue gives
`rhat in c_0(Z^2)`, so the representation is mixing on its cyclic span.
But

```text
sum_((n,k) in Z^2)|rhat(n,k)|^2=infinity,           (4.6)
```

because square summability would, by Plancherel and uniqueness of Fourier
coefficients, force `r in L2`.

Thus even the hypothetical promotion of (2.6) to one genuine mixing `Z^2`
matrix coefficient would not imply (0.4).  One still needs an `L2` density,
a restricted sampling theorem, or an origin-specific release alternative.

---

## 5. Why R-742 additive energy does not bind the trace

R-742 controls a matched reverse word polynomial by

```text
||P_d||_(L2(Haar))^2=N^(-3)sum_gM_d(g)^2.           (5.1)
```

The passage to a cyclic spectral measure `sigma` uses

```text
int |P_d|^2 dsigma<=L int |P_d|^2 dm_Haar.          (5.2)
```

Uniform validity of (5.2) for trigonometric polynomials is equivalent to
`sigma<=L m_Haar`.  It cannot be inferred from atomlessness, Rajchman decay,
or qualitative mixing.  An unbounded `L1` density already violates every
fixed constant in (5.2), although all its Fourier coefficients tend to
zero.

There are two additional mismatches in the thin problem.

1. R-742 uses one coherent polynomial and one fixed spectral channel.  In
   (1.3), every gap may have a different nonlinear response square `q_g`.
2. Additive energy squares the address multiplicities and divides by
   `N^3`.  A singleton-gap matching contributes only `O(N/N^3)` to that
   energy, while its positive diagonal trace divides by `sqrt(P) asymp N`
   and may remain order one.

Consequently R-742 may close a separately proved bounded-density matched
channel, but it does not manufacture the JOINT channel required by (0.4).

---

## 6. Exact co-orbit Bernoulli stress for all soft inputs

This section constructs the announced implication stress.  It deliberately
stops short of fixed-payload endpoint-time graph provenance.

### 6.1 A literal hierarchy matching with only singleton gaps

Let

```text
W_d={0,1}^d,
s_w=sum_(ell=0)^(d-1)w_ell 3^ell,
N=2^d.                                               (6.1)
```

Pair every word with its digitwise complement and orient using the member
whose newest digit is zero:

```text
E_d={(w,1-w):w_(d-1)=0}.                            (6.2)
```

This is a perfect matching of size `J=N/2`.  Its oriented gap is

```text
g_w=sum_(ell=0)^(d-1)(1-2w_ell)3^ell>0.             (6.3)
```

Balanced ternary uniqueness makes all `g_w` distinct.  Hence

```text
j_g=1                 for every g represented in E_d. (6.4)
```

The full word row obeys the exact R-730/R-742 arithmetic.  If a balanced
ternary gap has `z` zero digits, its ordered multiplicity is `2^z`, so

```text
max_gM_d(g)=2^d=N,
sum_gM_d(g)^2=(4+1+1)^d=6^d,
6^d/N^3=(3/4)^d.                                   (6.5)
```

Thus the matching is thin for every fixed `delta>0` at large depth and is
fully compatible with both registered address bounds.

### 6.2 One mixing source, one fixed mark, and exact proper faces

Let the source be the Bernoulli shift whose time-`n` alphabet contains
independent fair signs

```text
M_n, B_(1,n),B_(2,n),... .                          (6.6)
```

Write `V^nM_0=M_n` and similarly for the `B` tracks.  Fix

```text
0<rho_-<rho_+<1,
rho(M_n)=rho_+ if M_n=1 and rho_- if M_n=-1,
m=M_0,
H_k=rho(M_0)B_(k,0).                                (6.7)
```

Then

```text
c=E|H_k|^2=(rho_+^2+rho_-^2)/2,
a=E[m|H_k|^2]=(rho_+^2-rho_-^2)/2>0,
<H_k,H_l>=c 1_(k=l).                                (6.8)
```

To realize one fixed conditional expectation and exact proper physical
faces, fix `t>=2`.  Above every source block `(n,k)` put `2t` arm signs
`Z_(n,k,i,epsilon)`.  Conditional on the source, give this block density

```text
2^(-2t)[1+rho(M_n)B_(k,n)
             product_(i,epsilon)Z_(n,k,i,epsilon)]. (6.9)
```

Different blocks are conditionally independent.  The density is positive.
Every conditional marginal missing even one of the `2t` signs is uniform,
while the full parity

```text
F_(n,k)=product_(i,epsilon)Z_(n,k,i,epsilon)         (6.10)
```

satisfies, for the one fixed conditional expectation `Q=E(.|C)`,

```text
QF_(n,k)=rho(M_n)B_(k,n)=V^nH_k.                   (6.11)
```

Averaging the independent `B_(k,n)` makes the whole arm marginal product;
two protected arms may be taken iid conditional on the same source.  The
time slices are iid, so both source and completed extension are Bernoulli
and mix of all orders.  The payload in (6.10) has the same algebraic
vertex-pair formula `xi(x,y)=xy` in every block.  Its coordinate/track label
is not one fixed one-`T` observable; that missing provenance is made explicit
in Section 6.4.

### 6.3 The adapted thin family

Choose an injection `kappa` from all complement edges at all depths into
the track labels.  For `e=(w,1-w)` define

```text
k=kappa(e),
F_(g_w)=F_(-s_w,k),
h_(g_w)=QF_(g_w)=V^(-s_w)H_k.                      (6.12)
```

The physical common translation gives the exact co-orbit identity

```text
V^(s_w)h_(g_w)=H_k.                                (6.13)
```

All physical edge vectors are therefore pairwise orthogonal and have one
uniform `L4` bound.  On the other hand,

```text
q_(g_w)=|h_(g_w)|^2=V^(-s_w)rho(M_0)^2,
B_(g_w)^*m=V^(-s_w)m,                              (6.14)
```

because `D_(g_w)={w}`.  Hence exactly

```text
a_(g_w)=<V^(-s_w)m,V^(-s_w)rho(M_0)^2>=a.          (6.15)
```

It follows that

```text
sum_g|a_g|^2=Ja^2=(N/2)a^2,
Q_d^thin=aJ/sqrt(P)->a/sqrt(2).                    (6.16)
```

The coherent physical edge sum still vanishes at the released scale:

```text
||P^(-1/2)sum_(e in E_d)H_(kappa(e))||_2^2
 =cJ/P=O(N^(-1)),                                  (6.17)
```

and the `t`-fold Cartesian normalization is even smaller.

This example also separates the two Bessel statements.  The centered
unshifted squares `q_g-c` are orthogonal Bernoulli translates, and the
physical vectors in (6.13) are orthogonal across tracks.  Nevertheless the
moving reader `V^(-s_w)m` is exactly aligned with the matching square on
every gap.  Separate Bessel bounds on either family do not bound the
diagonal pairing.

### 6.4 Exact scope of the stress

The construction has all of the following:

```text
literal R730/R742 hierarchy times and a critical matching;
only thin singleton exact-gap fibers;
one all-orders-mixing Z action;
one fixed centered mark and one fixed conditional expectation;
conditional iid arms and exact proper physical-role faces;
one fixed algebraic vertex-pair payload type, but adaptive coordinates;
uniform L-infinity and L4 bounds;
exact same-source co-translation h_(u,v)=V^(s_u)h_g;
orthogonal physical edge vectors;
positive critical marked thin trace.               (6.18)
```

It does **not** have the decisive full graph provenance.  Formula (6.12)
decodes the unique starting address from the singleton gap, selects a fresh
track, and applies the inverse common translation before the physical edge
is evaluated.  In an actual one-`T` graph row the relative feature must be
generated from the same fixed endpoint payload by its relative time `g`;
one may not allocate a new independent track to every current edge.

Thus (6.18) refutes a soft/co-orbit proof of (0.4), not the desired
origin-specific lemma.  It is not a nonproduct off-diagonal graph cluster
and not a counterexample to multiple mixing.

---

## 7. Exact handoff

The resulting ledger is

```text
thin multiplicities + joint square-sum (0.4)
 -> O(sqrt(delta)) protected trace;                         PROVED

one uniform L2(T^2) polyspectral channel
 -> the joint square-sum by Jensen and Parseval;            PROVED

h_g=QF_g with arbitrary moving F_g
 -> a fixed Z^2 coefficient or joint square-sum;             FALSE
                                                   Section 6 stress

fixed relative-pair form F_g=F_0U^gF_1
 -> a two-parameter triple correlation/bimeasure;            PROVED

that bimeasure
 -> finite Borel spectral measure on T^2;                    NO ARROW
                                                   R230 firewall

genuine mixing Z^2 coefficient
 -> ell2 Fourier table;                                     FALSE
                                                   L1 not L2 density

centered single-pair factor + recursive O(1/M) four-window selection
+ base fourfold mixing
 -> Bessel pullback vectors z_e;                             PROVED

Bessel z_e + bounded A_m=Q^*M_mQ
 -> bounded quadratic diagonal trace;                       FALSE
                                                   orthonormal/A=I stress

proper faces or centering
 -> surviving A or B is lower-order on the relative square; NO
                                                   full-top entrance remains

R742 additive energy without a bounded spectral embedding
 -> control of the adaptive thin trace;                      NO ARROW

actual fixed-payload one-T graph provenance
 -> restricted JOINT Bessel estimate (1.8), or release to
    a licensed common-root/Cartesian/collision endpoint;    OPEN.       (7.1)
```

The shortest next lemma is the last line of (7.1), not a global assertion
that every protected triple correlation is Fourier--Stieltjes.  A direct
proof of the restricted sampling estimate is enough.  If it fails, the
proof must use the same fixed-payload origin to turn that failure into one
of the already registered release endpoints.

The companion checker
`verify_r774_thin_gap_joint_energy_attack.py` verifies the complement
matching, exact signed-gap multiplicities and `6^d` additive energy, the
thin normalization, the conditional-source/proper-face moments, and the
linear growth of the failed joint square-sum.

**Status:** candidate R-774 primary pending independent hostile audit.  No
universal multiple-mixing conclusion is claimed.
