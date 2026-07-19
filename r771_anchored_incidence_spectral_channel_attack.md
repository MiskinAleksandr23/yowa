# R-771S: anchored-incidence spectral channels and the compactness no-go

## 0. Verdict

There is an exact spectral formulation of the synchronized-root gate, but
it does not close the gate.

For one permitted split-quadratic packet, let `h_n` be its remote top
tensor, let

```text
x_n=U^[k_n]y,                 |k_n|->infinity,
a_n=mathcal R^[-k_n]h_n,
mathcal R=U_0^[tensor(r-1)],                         (0.1)
```

and put

```text
psi_n=P_0[conjugate(y)V_kappa a_n].                 (0.2)
```

If the side multiplier is `d_n`, then the physical coefficient is exactly

```text
D_n=<conjugate(d_n),U^[k_n]psi_n>
   =hat(rho_n)(k_n),                                (0.3)

rho_n(E)=<conjugate(d_n),E_U(E)psi_n>.              (0.4)
```

Thus `G_PG-synchronized-root` is a **uniform moving Fourier-coefficient
statement for the anchored incidence family**.  Every one fixed `rho_n` is
Rajchman because `T` is mixing.  Riemann--Lebesgue or the Rajchman property
does not control the diagonal in which both `rho_n` and the frequency
`k_n` move.

For the side-corner coboundary

```text
d_n=U^[L_n]f-U^[R_n]f,                              (0.5)
```

equation (0.3) becomes

```text
D_n=hat(eta_n)(k_n-L_n)-hat(eta_n)(k_n-R_n),
eta_n(E)=<conjugate(f),E_U(E)psi_n>.                (0.6)
```

Only after the physical trilinear product has been absorbed into `psi_n`,
the **reader vector** in the cross measure carries the scalar Fourier
polynomial `z^L-z^R`.  This is not an identity expressing the spatial
multiplication operator `M_d` as a spectral polynomial.  The coboundary
supplies no compactness or uniform Fourier tail.

The singular and absolutely-continuous branches must be separated as
follows.

1. If the **whole centered maximal spectral type is singular**, Host's
   pairwise-independent-joining theorem makes every proper-product cluster
   product.  Then `V_kappa P_top=0` and (0.3) vanishes.  This known branch is
   completely closed.
2. If a nonproduct literal cluster existed, Host's contrapositive would say
   only that the ambient centered representation has a nonzero AC band.
   It does not imply that the defect intertwiner, the anchored incidence
   envelope, or the measures in (0.4) use that band.  A singular response
   can live inside a mixed ambient spectrum.
3. Even on a simple Haar channel, absolute continuity gives only an `L1`
   density separately for each `n`.  The exact choice

   ```text
   e(z)=(z^L-z^R)f(z),          psi_n(z)=z^[-k_n]e(z) (0.7)
   ```

   has purely AC spectrum and nevertheless

   ```text
   <e,U^[k_n]psi_n>=||e||_2^2.                     (0.8)
   ```

There is also a complete compactness no-go.  Let `mathcal A` be the
`mathcal R`-reducing cyclic envelope of an anchored incidence family.  For
every fixed nonzero bounded `d`,

```text
V_kappa|mathcal A compact
  iff V_kappa|mathcal A=0,

K_d|mathcal A compact
  iff K_d|mathcal A is Hilbert--Schmidt
  iff V_kappa|mathcal A=0,                          (0.9)

K_d=P_0M_dV_kappa P_top.                           (0.10)
```

The first statement is the standard no-nonzero-compact-intertwiner fact on
a mixing representation.  The second is the localized R-766
compactness-collapse calculation.  It applies in particular to every
nonzero special coboundary `d=U^Lf-U^Rf`.  A cycle incidence may force
`V_kappa mathcal A=0` by additional combinatorics, as parity does, but if it
does not annihilate the envelope then neither the intertwiner nor its
leaf-weighted operator can be compact or Hilbert--Schmidt.

The cyclic envelope in (0.9) is deliberately larger than one licensed
packet: it includes every diagonal translate of every anchored vector.
Compactness on it is a sufficient but much stronger condition than the
sampled scalar gate (0.3).  No claim is made that the extra translates are
one fixed-color physical packet.

Consequently spectral type, special-coboundary form, and cycle incidence do
not prove `G_PG-synchronized-root`.  The missing assertion is a
graph-origin uniform Fourier-tail or anchored-packet precompactness theorem.
No nonproduct literal graph cluster, counterexample, or proof of universal
multiple mixing is constructed here.

---

## 1. The permitted packet and its anchored spectral envelope

Work at a least unresolved order `r>=5`.  Let

```text
H_0=L2_0(mu),
H_top=H_0^[tensor(r-1)],
mathcal R=U_0^[tensor(r-1)],
V=V_kappa P_top:H_top->H_0.                         (1.1)
```

The cluster `kappa` has product proper marginals and is diagonally
invariant, hence

```text
V mathcal R^t=U^tV.                                 (1.2)
```

Fix one inherited R-766--R-768 incidence packet.  Its occurrence map is
surjective and loopless, its distinguished matching edge is `a_*`, its
bounded centered occurrence colors and finite offsets are frozen before
the active row moves, and all active `Q`-label gaps escape.  Absorb the
fixed offsets into the colors.  For every remote edge put

```text
g_(a,n)=
 U^[q_(alpha(a))(n)]f_(a,0)
 U^[q_(beta(a))(n)]f_(a,1),

g_(a,n)^0=g_(a,n)-int g_(a,n)dmu,
h_n=tensor_(a!=a_*)g_(a,n)^0.                      (1.3)
```

The singleton and telescoped root-cycle branches impose their additional
inherited tags.  Formula (1.3) records the common split-quadratic remote
syntax of both.  If `w` is the root mate's active label, normalize the root
orbit by

```text
k_n=q_w(n),                 a_n=mathcal R^[-k_n]h_n. (1.4)
```

Looplessness and active separation give `|k_n|->infinity` after the root
label is normalized to zero.

Define the anchored incidence envelope

```text
mathcal A_p=
 closure span{mathcal R^j a_n:j in Z,n>=1}.         (1.5)
```

It is a reducing subspace for `mathcal R`.  One finite representative of
its maximal spectral type is

```text
tau_p=sum_(n>=1)2^[-n]
       sigma_(a_n)/(1+||a_n||_2^2).                 (1.6)
```

The harmless denominators only keep the sum finite; divide by its total
mass if a probability representative is desired.  Anchoring does not
change a scalar spectral measure.  Since `a_n` is an elementary remote
tensor, its diagonal spectral measure is exactly

```text
sigma_(a_n)=sigma_(h_n)
 =convolution_(a!=a_*) sigma_(g_(a,n)^0).           (1.7)
```

Indeed the `j`th matrix coefficient of the left side factors into the
product of the `r-1` edge matrix coefficients, and Fourier transform turns
that product into convolution.  Equations (1.6)--(1.7) are the exact
spectral characterization of the remote anchored incidence envelope.  The
edge measures move with `n`; neither (1.7) nor pairwise separation supplies
a common density, a uniform Rajchman envelope, or spectral precompactness.

The envelope (1.5) is the natural object for intertwiners and spectral
projections.  It is not itself one physical packet.  For fixed `j`, the
translate `mathcal R^j a_n` can be represented by shifting the fixed color
catalogue, but allowing `j` to move with `n` changes that catalogue.  This
is why (0.9) is a no-go for a proposed spectral compactness proof rather
than an equivalence with the original sampled gate.

---

## 2. Exact Fourier characterization of the synchronized root

The physical root vector is

```text
x_n=U^[k_n]y,                 y in L_infinity intersect H_0. (2.1)
```

The boundedness assumed throughout the occurrence construction makes
`conjugate(y)Va_n` an `L2` function.  Put

```text
psi_n=P_0[conjugate(y)Va_n].                         (2.2)
```

Using (1.2), `h_n=mathcal R^[k_n]a_n`, and the fact that `x_n` is centered,

```text
D_n
 =<U^[k_n]y,P_0M_(d_n)Vh_n>
 =int conjugate(U^[k_n]y)d_n U^[k_n](Va_n)dmu
 =int d_n U^[k_n](conjugate(y)Va_n)dmu
 =<conjugate(d_n),U^[k_n]psi_n>.                   (2.3)
```

The last centering is harmless because every side-corner `d_n` is
centered.  Let `E_U` be the spectral resolution of `U` and define the
complex cross measure

```text
rho_n(B)=<conjugate(d_n),E_U(B)psi_n>.              (2.4)
```

Then (0.3) follows.  Thus, with all physical chronology and incidence tags
retained,

```text
G_PG-synchronized-root for the packet p
 <=> hat(rho_n)(k_n)->0.                            (2.5)
```

For the full nested side-corner diagonal, `L_n,R_n` and hence `d_n` may
move with the already selected outer history.  Formula (2.5) allows that
triangular quantifier.  If the outer row is frozen first, `d_n=d` is fixed;
this is the fixed-cluster form used in R-769.

For (0.5), define

```text
eta_n(B)=<conjugate(f),E_U(B)psi_n>.                (2.6)
```

Unitarity gives exactly

```text
<U^[L_n]conjugate(f),U^[k_n]psi_n>
 =<conjugate(f),U^[k_n-L_n]psi_n>,                  (2.7)
```

and similarly for `R_n`, proving (0.6).  This is the whole spectral effect
of the special coboundary: two neighboring Fourier coefficients of the
same moving cross measure are subtracted.  It does not turn `K_d` into an
intertwiner.  The exact operator identity remains

```text
K_(U^t f)=U^tK_fmathcal R^[-t],                    (2.8)
```

so `K_(U^Lf-U^Rf)` is a difference of two synchronized conjugates, not the
spectral multiplier `(U^L-U^R)V`.

Every fixed cross measure in (2.4) is Rajchman:

```text
hat(rho_n)(j)=<conjugate(d_n),U^jpsi_n>->0
                                               as |j|->infinity. (2.9)
```

This is simply mixing for two fixed `L2` vectors.  The threshold in (2.9)
depends on `n`.  Substituting `j=k_n` before obtaining a common threshold is
the forbidden quantifier exchange.

Norm precompactness of `{psi_n}` for a fixed `d` gives a finite-net proof
of (2.5).  More generally, a norm-precompact family of the scalar spectral
densities below suffices.  Neither conclusion follows from (1.7).

---

## 3. Singular Host branch versus the mixed-spectrum branches

Let the centered maximal spectral type of `U` have Lebesgue decomposition

```text
sigma=sigma_s+sigma_ac                              (3.1)
```

relative to Haar measure `m`, with reducing projections `P_s,P_ac`.

### 3.1 Purely singular ambient spectrum

If `sigma_ac=0`, Host's theorem applies directly to `kappa`: the coordinate
systems are weakly mixing, all have singular maximal type, and `kappa` is
pairwise independent because every proper marginal is product.  Hence

```text
kappa=mu^[r],             V=0.                      (3.2)
```

This proves every coefficient (2.3) is zero.  It is a complete theorem for
the purely singular maximal-spectrum class and already handles arbitrary
signed pairwise-separated graph rows.  Compactness is not the mechanism;
the joining theorem kills the whole top channel.

### 3.2 What Host's contrapositive does not localize

If `kappa` is nonproduct, Host implies only

```text
sigma_ac!=0.                                        (3.3)
```

Spectral covariance gives

```text
P_ac V=V E_(mathcal R,ac),
P_s  V=V E_(mathcal R,s),                           (3.4)
```

but (3.3) does not say either

```text
P_ac V|mathcal A_p !=0,
P_ac psi_n !=0 for a retained packet.               (3.5)
```

A mixed representation can contain an unused Haar summand while a nonzero
intertwiner lives entirely on a singular continuous Rajchman summand.  The
R-341 construction gives an exact singular Rajchman measure equivalent to
all of its convolution powers; adjoining Haar measure produces a mixed
maximal type without moving that intertwiner into the Haar band.
This is a unitary-representation localization stress.  It is not asserted
to be a positive joining channel or a literal graph cluster.

One cannot apply Host again to `P_sH_0`: a spectral projection is not a
positive unital conditional expectation, its range need not be a
measurable factor, and it is not multiplicatively closed.  Thus the
singular **response** branch inside a mixed ambient system remains open.

There is a second typing warning.  Even if `Va_n` lies in `H_ac`, the
product `conjugate(y)Va_n` in (2.2) need not remain in `H_ac`; spectral
bands are not algebras.  The exact response split must therefore be made
after forming `psi_n`.

### 3.3 Exact response-band split

Write

```text
e_n=conjugate(d_n),
e_n=e_(s,n)+e_(ac,n),
psi_n=psi_(s,n)+psi_(ac,n).                         (3.6)
```

The cross-band terms vanish because the spectral subspaces are orthogonal
and reducing.  Therefore

```text
D_n
 =<e_(s,n),U^[k_n]psi_(s,n)>
  +<e_(ac,n),U^[k_n]psi_(ac,n)>.                   (3.7)
```

On the AC band choose a direct-integral model

```text
H_ac=integral_T^direct E_z dm(z),
(Uphi)(z)=z phi(z).                                 (3.8)
```

Then the AC term is

```text
D_(ac,n)=integral_T z^[k_n]
 <e_(ac,n)(z),psi_(ac,n)(z)>_(E_z) dm(z).          (3.9)
```

The scalar density in (3.9) is in `L1` by Cauchy--Schwarz.  For each fixed
`n`, Riemann--Lebesgue makes its Fourier coefficients vanish.  Absolute
continuity imposes no precompactness on this moving `L1` family and hence
no decay on its diagonal coefficient.

The singular term in (3.7) has the analogous direct-integral formula over
a singular Rajchman control measure.  It too decays for each fixed density,
not uniformly over moving densities.  The difference between the branches
is that a purely singular **ambient system** was already disposed of by
Host; it is not a stronger Fourier estimate on a singular response packet.

---

## 4. Compact and Hilbert--Schmidt intertwiners on the envelope

The following theorem is the exact compactness audit requested for the
anchored subspace.

### Theorem 4.1 (localized compactness collapse)

Let `mathcal A subset H_top` be a closed reducing subspace for `mathcal R`,
and let `V mathcal R=UV`.  Assume `U` is mixing.  For every
`0!=d in L_infinity(mu)`,

```text
(i)  V|mathcal A compact iff V|mathcal A=0;

(ii) K_d|mathcal A compact iff V|mathcal A=0;

(iii)K_d|mathcal A Hilbert--Schmidt iff V|mathcal A=0. (4.1)
```

#### Proof

The diagonal tensor representation `mathcal R` is mixing on `H_top`.  If
`h in mathcal A` and `v=Vh`, then

```text
mathcal R^j h->0 weakly,
Vmathcal R^j h=U^jv.                                (4.2)
```

If `V|mathcal A` were compact, the first line would make the norm of the
second tend to zero, while it is constantly `||v||_2`.  Hence `v=0` for
every `h`, proving (i).

If `K_d|mathcal A` is compact, the same weak-null orbit gives

```text
||K_dmathcal R^j h||_2^2
 =||P_0(dU^jv)||_2^2
 =int |d|^2U^j|v|^2dmu
  -|int dU^jv dmu|^2
 ->||d||_2^2||v||_2^2.                             (4.3)
```

Truncate `|v|^2 in L1` in the first term and use mixing in both terms.
Compactness forces the left side to zero, and `d!=0` forces `v=0`.  The
converse is immediate.  This proves (ii).  Every Hilbert--Schmidt operator
is compact, while the zero operator is Hilbert--Schmidt, proving (iii).
`QED`

Apply Theorem 4.1 to `mathcal A_p` from (1.5).  If the cycle incidence
channel is nonzero anywhere on its spectral envelope, neither the
intertwiner nor the leaf-weighted operator can be compact.  Thus

```text
cycle incidence -> compactness
```

can hold only through the much stronger assertion `Vmathcal A_p=0`.
Typed parity has precisely that annihilation for the legal surjective
loopless dictionary.  No corresponding annihilation theorem is known for
an arbitrary literal graph cluster.

The special coboundary does not evade (4.3).  If `f` is nonzero centered
and `L!=R`, mixing implies

```text
d=U^Lf-U^Rf!=0.                                    (4.4)
```

Indeed equality would make `f` invariant under a nonzero power.  If
`|L-R|->infinity`, its norm even satisfies

```text
||d||_2^2->2||f||_2^2.                              (4.5)
```

Therefore every fixed nontrivial side-corner coboundary has the same
compactness-collapse boundary.

### 4.2 Direct-integral version

On a common spectral control measure `xi`, an intertwiner is a decomposable
field

```text
(Vphi)(z)=V(z)phi(z).                               (4.6)
```

Mixing makes `xi` nonatomic on every centered band.  A nonzero decomposable
field on a nonatomic base is not compact: on a positive-measure level set
where `||V(z)||>=epsilon`, split the set into countably many disjoint pieces
and choose unit sections supported on them.  Their images have disjoint
supports and norms bounded below.  Hence a nonzero field is not
Hilbert--Schmidt either.

On a simple Haar column this says that multiplication by a nonzero
`a in L_infinity(m)` is never compact on `L2(m)`.  Absolute continuity is
therefore the opposite of a hidden finite-rank mechanism: it supplies a
nonatomic continuum of spectral fibers.

---

## 5. Exact absolutely-continuous diagonal no-go

Let

```text
H=L2(T,m),                 (Uphi)(z)=z phi(z),       (5.1)
```

and choose `0!=f in H` together with distinct integers `L,R`.  Put

```text
e=(U^L-U^R)f=(z^L-z^R)f.                            (5.2)
```

The zero set of `z^L-z^R` is finite, so `e!=0` whenever `f!=0` in the Haar
column.  For any escaping integers `k_n`, set

```text
psi_n=U^[-k_n]e=z^[-k_n]e.                          (5.3)
```

Then `psi_n->0` weakly, every `psi_n` has the same absolutely-continuous
spectral measure `|e|^2m`, and

```text
<e,U^[k_n]psi_n>=||e||_2^2.                         (5.4)
```

In (3.9) the moving density is

```text
z^[-k_n]|e(z)|^2,                                  (5.5)
```

whose `k_n`th Fourier coefficient is its full mass.  This proves exactly

```text
simple Lebesgue spectrum + special coboundary
 -> moving synchronized-root Fourier decay          FALSE. (5.6)
```

It is a Hilbert/spectral stress, not yet a permitted graph-incidence
packet.

There is an exact probability-space realization of the same stress.  On
the fair Bernoulli shift, let `kappa_par` be the coordinatewise parity
joining, choose

```text
f=y=chi_{0},
d=chi_{L}-chi_{R},
h_n=tensor_(a=1)^(r-1)chi_({L,k_n}).                (5.7)
```

Then `V_par h_n=chi_({L,k_n})` and

```text
<chi_(k_n),P_0M_dV_parh_n>=1.                       (5.8)
```

After anchoring, `psi_n=chi_(L-k_n)`, so (5.8) is exactly (5.4) on a
simple Lebesgue Walsh column.  R-769's typed parity lemma proves that
`h_n` in (5.7) is not a surjective loopless split-quadratic incidence
payload when `r>=5`: all remote supports are repeated.  The parity joining
is also not a literal separated graph cluster of the Bernoulli system.
Thus (5.8) is a sharp spectral no-go, not a counterexample to the physical
gate.

---

## 6. What cycle incidence does and does not add spectrally

The cycle incidence supplies the moving convolution formula (1.7) and a
finite combinatorial restriction on which edge windows may coincide.  It
does not force any of the following:

```text
tau_p purely singular,
tau_p absolutely continuous with a common L1 density,
uniform integrability of the moving densities,
norm precompactness of {a_n} or {psi_n},
finite spectral multiplicity,
Vmathcal A_p=0.                                     (6.1)
```

Convolution of continuous Rajchman measures need not be absolutely
continuous; R-341 even supplies a singular Rajchman measure equivalent to
all of its convolution powers.  Conversely legal Bernoulli incidence
payloads can have Haar spectral measures while their moving vectors remain
nonprecompact.  Hence neither side of the Lebesgue decomposition is forced
by the incidence graph alone.

At the Hilbert level, (1.7) forgets which two occurrence windows produced
each quadratic edge factor.  The R-769 parity annihilation uses exactly
that endpoint typing and cannot be recovered from the scalar convolution
measure.  Any successful spectral continuation must therefore retain an
origin-marked family of densities or prove a uniform Fourier estimate from
the literal endpoint table; ordinary maximal type and multiplicity are too
coarse.

A sufficient spectral reopening would be, for every licensed packet,

```text
lim_(H->infinity) sup_n sup_(|j|>H)
 |<conjugate(d),U^jpsi_n>|=0,                      (6.2)
```

or the weaker same-diagonal version at the licensed `k_n`.  Norm
precompactness of `{psi_n}` proves (6.2).  A common compact set of `L1`
densities in (3.9) also suffices.  Absolute continuity alone gives neither.

---

## 7. Final ledger

```text
purely singular centered maximal spectrum
 -> every proper-product cluster is product;                     PROVED
                                                               by Host

nonproduct literal cluster
 -> ambient centered spectrum has a nonzero AC band;             PROVED
                                                               by Host

ambient AC band
 -> retained incidence/response channel has AC mass;             NO ARROW

anchored packet
 -> moving cross measures rho_n and D_n=hat(rho_n)(k_n);          PROVED

each rho_n Rajchman separately
 -> moving diagonal coefficient decays;                          FALSE
                                                    exact Haar stress

special side coboundary
 -> difference of two coefficients of one moving eta_n;          PROVED

special side coboundary
 -> compact/HS leaf-weighted operator on a nonzero envelope;      FALSE

nonzero intertwiner on an invariant incidence envelope
 -> compact or Hilbert--Schmidt;                                  FALSE

compact K_d on that envelope
 -> V annihilates the entire envelope;                            PROVED

cycle incidence spectral convolution
 -> uniform AC density, singular Host reduction, or compactness; NO ARROW

literal graph origin + typed cycle incidence
 -> licensed moving Fourier diagonal decays;                      OPEN as
                                           G_PG-synchronized-root.
```

The exact remaining spectral question is not whether an AC column exists,
but whether literal one-`T` incidence origin forbids inverse tracking of the
form (5.3) on the licensed packet while retaining the nonzero response.
