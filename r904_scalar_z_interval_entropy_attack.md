# R-904: scalar-Z interval entropy fixes the palette, not the tensorization

## 0. Verdict

**FINITE-VALUED STRICT WITNESS RE-EXPOSURE PROVED / ONE FIXED SCHUR PALETTE
FOR EVERY MOVING BELOW-GAP TRIPLE / UNIFORM SIX-INTERVAL `o(N)` COMPLEXITY
PROVED FROM ZERO ENTROPY OF THE SOLE GENERATOR / POSITIVE ONE-SITE SCHUR
INFORMATION STILL NEED NOT TENSORIZE / EXACT SCALAR INNOVATION GATE
ISOLATED / STATIONARY ONE-DIMENSIONAL ZERO-ENTROPY REPLICA FIREWALL / NO
TRIPLE-MIXING THEOREM PROVED.**

Fix the strict `s=2` branch of R-865/R-879/R-899.  Thus `T` is an
invertible mixing transformation with `h_mu(T)=0`, and on a fully separated
signed integer selector there are fixed bounded centered readers with

```text
xi_j=(U^(a_j)phi)(U^(b_j)psi)/d,
d=||phi||_2||psi||_2,
xi_j ->eta weakly,
||xi_j||_2^2 ->1,
<xi_i,xi_j> ->theta=||eta||_2^2 in (0,1).                (0.1)
```

R-904 first makes a legal refinement at the **channel-exposure** stage.
Centered finite-valued bounded functions are dense in `L2_0`.  Hence the
nonzero top channel used in R-865 already has a nonzero value on a pure
tensor `phi tensor psi` with both factors finite-valued.  The audited
norm-one exclusion applies to this tensor as well, so its scalar parameter
is again strictly between zero and one.  We may therefore restart the
strict selection with finite-valued fixed `phi,psi`; no approximation is
made after the graph row has been chosen.

This removes one genuine nuisance from the entropy route.  Let `A` be the
fixed finite value set of all normalized packets and put, for late
`i<j<k`,

```text
X_i=xi_i,
Y_(j,k)=xi_k-theta xi_j.                                 (0.2)
```

All `X_i` take values in the same finite set `A`, and all `Y_(j,k)` take
values in the same finite set `A-theta A`.  Moreover

```text
Cov(X_i,Y_(j,k)) ->theta(1-theta)>0.                     (0.3)
```

Uniform boundedness and Pinsker's inequality turn (0.3) into one fixed
lower bound

```text
I(X_i;Y_(j,k))>=gamma>0                                  (0.4)
```

for every sufficiently late triple.

Let `P=sigma(phi) join sigma(psi)`, one fixed finite partition.  For every
triple, moving or fixed, and every anchor length `N`, the two block variables
in (0.2) read only the six translated `P`-name intervals centered at
`a_i,b_i,a_j,b_j,a_k,b_k`.  Entropy subadditivity and stationarity give the
uniform bound

```text
H((X_i,Y_(j,k))_[0,N))
 <=6 H(P_[0,N))=o(N),                                   (0.5)
```

independently of the triple and its diameter.  In particular

```text
I((X_i)_[0,N);(Y_(j,k))_[0,N))=o(N)                     (0.6)
```

uniformly over moving below-gap triples.  This is exactly the
one-generator interval-name input absent from the Ledrappier `Z^2`
firewall of R-899: zero square-normalized `Z^2` entropy does not bound the
entropy rate of a cyclic interval name, whereas `h_mu(T,P)=0` does.

Equations (0.4) and (0.6) are compatible.  The same positive one-site
dependence may be repeated at every anchor while being almost completely
screened by the temporal past.  Zero entropy forces such screening for
every fixed finite output process.  Neither twofold mixing nor the literal
packet formulas presently prevent it.

Consequently R-904 reduces the moving Schur entropy route to one statement,
with no moving-partition rider:

### `G_scalar-Z-fixed-palette-below-gap-Schur-tensorization(2)`

> Under (0.1) with the finite-valued re-exposure above, there are `c>0`,
> `N_r->infinity`, and late triples `i_r<j_r<k_r`, whose six physical
> centers are pairwise more than `3N_r` apart, such that for (0.2)
>
> ```text
> I((X_(i_r))_[0,N_r);(Y_(j_r,k_r))_[0,N_r))>=c N_r.     (0.7)
> ```

The proved uniform upper bound (0.5) makes (0.7) impossible in a
zero-entropy scalar `Z` system, so this gate would close the strict `s=2`
branch.  The gate is not proved.  It is the tensorization/innovation half
of the repaired R-879 moving gate after its uniform-complexity half has been
supplied by the finite-palette re-exposure.

Dense translated anchors, endpoint-alignment identities and four-edge
cycles do not currently prove (0.7).  Alignment changes the controlled
packet configuration, and a scalar four-edge cycle introduces squared and
mixed readers rather than a reversible lower bound.  The exact formulas are
recorded below.

Finally, there is a strict one-dimensional entropy firewall.  On **any**
atomless mixing zero-entropy scalar `Z` system, one may choose at time zero
independent signs `A,Y_l,B_l` and set `Z_l=A B_l Y_l`, with `E B_l=rho`.
For every fixed number of rows, their translated processes are fixed mixing
zero-entropy factors; at every anchor the rows are conditionally iid over
`A`, all proper two-cell faces are product, and their packet average
converges to `rho A`.  Thus dense-anchor replica purification and genuine
one-generator interval entropy coexist exactly.  This construction is not
of the literal form

```text
(Y_l,Z_l)=(U^(a_l)phi,U^(b_l)psi)
```

for two fixed readers and is not a graph counterexample.  Its purpose is to
prove that stationarity, mixing, zero entropy, product faces, relative iid
replicas and interval-name complexity alone cannot yield (0.7).  A
successful proof must use the fixed-reader separated-shift origin of the
rows in a way not captured by the firewall.

---

## 1. Finite-valued channel exposure is legal

Let `H=L2_0(mu)` and let `K_0:H tensor H ->H` be the nonzero top channel
obtained after the Pinsker-first localization and graph-cluster selection
of R-865.  Define

```text
B_fin={f in H: f is bounded and has finite essential range}.            (1.1)
```

Finite simple functions are dense in `L2`, and subtracting their means
keeps them finite-valued.  Hence `B_fin` is dense in `H`, and
`B_fin algebraic-tensor B_fin` is dense in `H tensor H`.

If

```text
K_0(phi tensor psi)=0 for every phi,psi in B_fin,         (1.2)
```

finite linearity would make `K_0` vanish on the algebraic tensor span and
continuity would make it vanish everywhere.  This contradicts `K_0!=0`.
Thus there are fixed centered finite-valued nonzero `phi,psi` with

```text
K_0(phi tensor psi)!=0.                                  (1.3)
```

The choice is made on the already localized zero-entropy factor and before
any scalar tail is selected.  Graph pullbacks of this one tensor give
(0.1), after normalization and the usual strict-tail thinning.  Remote
productness gives `||xi_j||_2->1`; (1.3) gives `theta>0`; the audited
finite-pure norm-one exclusion gives `theta<1`.

This argument does not say that an arbitrary bounded witness already frozen
in R-879 can later be quantized without changing its channel response.  It
returns to the earlier legal choice point and selects a different witness.
Accordingly it is compatible with the R-885/R-891 warning: pointwise zero
entropy still gives no uniform theorem for arbitrary moving partitions.
What has changed here is that no moving partition is needed.

Let

```text
P_phi=sigma(phi),       P_psi=sigma(psi),
P=P_phi join P_psi.                                      (1.4)
```

These are fixed finite partitions and

```text
H(P_[0,N))/N ->h_mu(T,P)=0.                              (1.5)
```

---

## 2. A fixed finite Schur palette with uniform one-site information

All normalized packets `xi_j` have one common finite value set; call it
`A`.  Their means tend to zero because `|b_j-a_j|->infinity` and `phi,psi`
are centered.  For (0.2),

```text
Cov(X_i,Y_(j,k))
 =<xi_i,xi_k>-theta<xi_i,xi_j>+o(1)
 ->theta-theta^2.                                        (2.1)
```

The `o(1)` only removes the products of the vanishing means.  Therefore
there are a tail threshold and `delta>0` such that

```text
|Cov(X_i,Y_(j,k))|>=delta                                (2.2)
```

for every later ordered triple.  Both variables are uniformly bounded and
range over the fixed finite alphabets

```text
A,                      B=A-theta A.                     (2.3)
```

Let `p` be their joint law and `p_X tensor p_Y` its product of marginals.
If `M_X,M_Y` bound the two alphabets, then

```text
delta
 <=M_X M_Y ||p-p_X tensor p_Y||_1.                      (2.4)
```

Pinsker's inequality consequently gives a triple-independent
`gamma=gamma(delta,M_X,M_Y)>0` for which (0.4) holds.  No finite
quantizer, regression coefficient or alphabet moves with `i,j,k`: using
the limiting real number `theta` in (0.2) fixes the palette once and for
all.

The replacement of the exact finite-triple regression coefficient by
`theta` is harmless for the lower bound because every late Gram entry and
norm converges to its strict-tail limit.  It is useful precisely because it
prevents a continuum of moving alphabets.

---

## 3. Uniform interval complexity for moving triples

At anchor `t`, the first output in (0.2) is

```text
X_i(t)=d^(-1) phi(T^(a_i+t)x) psi(T^(b_i+t)x).            (3.1)
```

The second output is the fixed linear combination of the analogous rows
`j,k`.  Hence the length-`N` joint output name is measurable with respect
to the join of the six role-name partitions

```text
(P_phi)_[a_i,a_i+N),       (P_psi)_[b_i,b_i+N),
(P_phi)_[a_j,a_j+N),       (P_psi)_[b_j,b_j+N),
(P_phi)_[a_k,a_k+N),       (P_psi)_[b_k,b_k+N).           (3.2)
```

For every finite partition `Q`, stationarity gives

```text
H(Q_[c,c+N))=H(Q_[0,N)).                                (3.3)
```

Entropy subadditivity, `P_phi,P_psi<=P`, and (1.5) now yield

```text
H((X_i,Y_(j,k))_[0,N))
 <=sum_(six intervals) H(P_[0,N))
 <=6H(P_[0,N))=o(N).                                    (3.4)
```

The rate function in (3.4) depends only on the one fixed partition `P`, not
on the triple.  Thus the estimate remains valid on the legal moving diagonal

```text
N
 ->choose i_N<j_N<k_N so late that all six centers are >3N apart
 ->evaluate the N-anchor output.                          (3.5)
```

This is a genuine difference from the general moving-partition situation
in R-879.  It also uses the scalar problem's zero entropy for its sole
anchor generator.  The Ledrappier `Z^2` action has zero area-normalized
entropy but can have positive entropy along the cyclic anchor direction,
so (1.5) and (3.4) do not follow there.

Since mutual information is at most joint entropy, (3.4) proves (0.6).
It does **not** contradict the uniform one-site lower bound (0.4).  For a
zero-entropy finite process, adjacent copies of the one-site dependence can
be almost completely redundant.

### Exact screening identity

Put `W_t=(X_i(t),Y_(j,k)(t))` for one frozen triple.  Chain rule gives

```text
H(W_[0,N))=sum_(t=0)^(N-1) H(W_t|W_[0,t)).               (3.6)
```

Furthermore

```text
I(X_i(t);Y_(j,k)(t)|W_[0,t))
 <=H(W_t|W_[0,t)).                                       (3.7)
```

Equations (3.4), (3.6), and (3.7) imply that the average conditional
one-site innovation is `o(1)`, even though its unconditional one-site
mutual information is at least `gamma`.  Any cycle argument intended to
prove (0.7) must prevent this temporal screening on a positive density of
anchors.

---

## 4. Dense-anchor replica hardening and the remaining quantifier fork

Take `m` late packet rows `J={j_1,...,j_m}` and let `R_(J,N)` be the join of
their `2m` length-`N` role names.  The same fixed-partition argument gives

```text
H(R_(J,N))<=2m H(P_[0,N)).                               (4.1)
```

For every fixed `m`, the right side is `o(N)`.  Thus freezing a finite
replica decoder and translating it densely over arbitrarily long anchor
blocks is fully compatible with zero entropy.

If the finite decoder has coordinate error `delta_m>0`, binary Fano costs

```text
N h_2(delta_m).                                          (4.2)
```

For a nontrivial zero-entropy secret `C=1_D(eta)`,

```text
H_N=H(C_[0,N))->infinity,             H_N=o(N).          (4.3)
```

Consequently (4.2) is not `o(H_N)` at all sufficiently large `N` when `m`
is fixed.  If a fixed decoder happens to be exact, its Fano cost vanishes,
but the complete reconstructing coalition is still unprotected by twofold
mixing.  If instead `m=m_N->infinity` is chosen after `N` to obtain the
R-879 entropy-relative error, (4.1) becomes

```text
H(R_(J_N,N))<=2m_N H(P_[0,N)),                           (4.4)
```

and zero entropy alone supplies no useful uniform bound after multiplication
by the moving row count.  The alphabet of each role is fixed; the moving
object is now the growing join of sparse translates.

### Convex-hull interval accounting

Let `C_J={a_j,b_j:j in J}`, let

```text
D_J=max C_J-min C_J.                                    (4.5)
```

All remote anchor names also lie in one scalar interval of length
`N+D_J`, so

```text
H(R_(J,N))<=H(P_[0,N+D_J)).                              (4.6)
```

For fixed `J`, (4.6) is `o(N)` as `N->infinity`; at that point the remote
role intervals have long since overlapped, so block privacy cannot be
deduced by sending fixed gaps to infinity.  On the legal privacy diagonal,
all distinct centers are chosen more than `3N` apart.  With `2m` centers,

```text
D_J>=3N(2m-1),                                           (4.7)
```

and there is no upper bound on `D_J/N`; a superlacunary selector can make
it arbitrarily large.  The pointwise estimate

```text
H(P_[0,L))=o(L)                                          (4.8)
```

then gives no `o(N)` or `o(H_N)` bound through (4.6).

Thus “reuse one fixed interval” has two legal regimes, neither closing the
gate:

```text
freeze rows, then N->infinity:       zero rate, no below-gap privacy;
choose N, then far rows/m_N:         privacy/hardening, moving sparse join.
                                                               (4.9)
```

This is the R-879 quantifier fork after removing the avoidable moving
alphabet.  It must not be repaired by citing pointwise zero entropy on the
moving family (4.4) or by exchanging the two lines of (4.9).

### Sparse fixed-partition names can still be large

Even with one fixed nontrivial finite partition `P`, mixing permits
arbitrarily long finite sparse catalogues whose joint law is as close to
product as desired.  Recursively, after times `n_1,...,n_r` are frozen,
every atom of their finite join is one fixed event.  Sending `n_(r+1)` to
infinity and applying ordinary mixing simultaneously to the finitely many
old atoms and atoms of `P` makes the new coordinate nearly independent of
the entire old catalogue.  Hence sparse-name entropy can be arbitrarily
close to `r H(P)` while `h_mu(T,P)=0`.

This elementary one-dimensional fact is why interval entropy controls
dense Følner names but not a moving superlacunary union.  It is not a packet
counterexample; it is a firewall against a uniform sparse-set consequence
of zero entropy alone.

---

## 5. Endpoint alignments and scalar cycles do not release a lower bound

Write

```text
d_j=b_j-a_j,
P_q(t)=phi(T^t x) psi(T^(t+q)x),
xi_j(t)=d^(-1)P_(d_j)(t+a_j).                            (5.1)
```

Translating row `j` by `a_i-a_j` aligns its `phi` endpoint with row `i`:

```text
P_(d_i)(t) P_(d_j)(t)
 =phi(T^t x)^2 psi(T^(t+d_i)x)psi(T^(t+d_j)x).           (5.2)
```

Aligning the `psi` endpoints gives the analogous formula with `psi^2` and
two `phi` readers.  The strict Gram controls the original same-anchor
pairing of the **unshifted graph rows**, not these newly aligned
configurations.  Equation (5.2) changes both the time tuple and the reader
palette; it has no reversible implication from (0.3).

For two scalar edge lengths `p,q`, the exact four-edge rectangle identity is

```text
P_p(t)P_p(t+q)P_q(t)P_q(t+p)
 =phi(T^t x)^2 psi(T^(t+p+q)x)^2
  [phi psi](T^(t+p)x)[phi psi](T^(t+q)x).                (5.3)
```

If `phi=psi` is a sign, the right side is one; for general fixed readers it
contains squared endpoint readers and two copies of the mixed reader
`phi psi`.  Finite polarization can put all such readers in a finite
palette, but it does not transfer the lower bound (0.3) to the cycle
configuration.  In the special sign case (5.3) is a deterministic
constraint, which reduces entropy rather than supplies positive temporal
innovation.

Longer additive cycles have the same limitation.  Superlacunary scalar
times need not generate a dense interval through any bounded number of
sums and differences, and every additional Cauchy--Schwarz step introduces
new moments for which the strict two-row Gram supplies only upper bounds.
Thus scalar order and cycle reuse identify where a proof might act, but no
cycle-to-innovation theorem is derived.

---

## 6. The exact remaining scalar innovation lemma

The fixed-palette gate (0.7) is already sufficient.  A stronger causal form
states exactly what dense-anchor cycles would have to prove.  For the moving
below-gap triples in (0.7), let

```text
W_(r,t)=(X_(i_r)(t),Y_(j_r,k_r)(t)).                     (6.1)
```

It would suffice to show that for some `c>0`,

```text
liminf_r N_r^(-1) sum_(t=0)^(N_r-1)
 I(X_(i_r)(t);Y_(j_r,k_r)(t) | W_(r,[0,t))) >=c.         (6.2)
```

By (3.7), (6.2) implies

```text
H(W_(r,[0,N_r)))>=cN_r,                                 (6.3)
```

contradicting the uniform `6H(P_[0,N_r))=o(N_r)` bound.
The unconditional version of every summand is at least `gamma` by (0.4),
but conditioning on the temporal past can reduce its average to zero.

The exact missing implication is therefore

```text
literal separated shifts of two fixed finite readers
 +uniform strict one-site Schur dependence
 +scalar ordering/cycle identities
 ->positive-density conditional innovation.             (6.4)  OPEN
```

Neither ordinary mixing, zero entropy, information inequalities nor the
identities of Section 5 prove (6.4).  Proving (6.4), or the weaker block
version (0.7), closes the strict triple gate.  It is theorem-strength and is
not smuggled in as an interpretation of one-site mutual information.

---

## 7. Exact scalar-Z stationary replica firewall

Let `(Omega,mu,T)` be any atomless invertible mixing zero-entropy standard
probability system.  As a static probability space it supports independent
signs

```text
A, (Y_l)_(l>=1) fair,
(B_l)_(l>=1) iid with E B_l=rho,            0<rho<1.      (7.1)
```

Define

```text
Z_l=A B_l Y_l,
H_l=Y_l Z_l=A B_l.                                      (7.2)
```

At time `t`, translate every function by `U^t`.

### One-site and relative-replica ledger

Every pair of distinct cells among

```text
A,Y_1,Z_1,Y_2,Z_2,...                                   (7.3)
```

is independent fair.  Conditional on `A`, the full rows `(Y_l,Z_l)` are
iid and

```text
P(Y_l=y,Z_l=z|A=a)=1/4(1+rho a y z).                    (7.4)
```

Thus each row has product remote marginal, every proper root/remote face is
product, and the packet response is

```text
E[H_l|A]=rho A,                 theta=rho^2 in (0,1).     (7.5)
```

For every finite `m`, both root states have full support on the remote
rows, so the R-900 finite common-support theorem excludes an exact finite
decoder.  Nevertheless

```text
m^(-1)sum_(l=1)^m H_l ->rho A almost surely.             (7.6)
```

The same holds simultaneously at every integer anchor on one conull set.

### Genuine one-dimensional zero entropy

For every fixed `m`, the finite partition

```text
Q_m=sigma(A,Y_1,Z_1,...,Y_m,Z_m)                         (7.7)
```

is a partition of the same scalar `Z` system.  Therefore

```text
h_mu(T,Q_m)=0,
H((Q_m)_[0,N))=o_m(N).                                  (7.8)
```

Each finite vector process is mixing because it is a factor of mixing `T`.
Thus this firewall has exactly the sole-generator interval entropy missing
from Ledrappier, not merely zero area-normalized entropy.

Let `C_t=A(T^t x)` and `H_N=H(C_[0,N))`.  The process `C` is a nontrivial
mixing zero-entropy factor, so `H_N->infinity` and `H_N=o(N)`.  The sign of
the packet average has binomial error `epsilon_m->0`.  Choosing `m=m_N`
after `N` so that

```text
N h_2(epsilon_(m_N))=o(H_N)                              (7.9)
```

gives the full dense-anchor Fano hardening of R-879 inside a scalar
zero-entropy system.  There is no contradiction: the finite partition in
(7.8) moves with `m_N`, and fixed-order product faces do not protect the
complete growing coalition.

### Fourier firewall against separable compression

Suppress the anchor and write `Y=(Y_1,...,Y_m)`,
`Z=(Z_1,...,Z_m)`.  For functions on the uniform sign cube, let
`f_hat(S),g_hat(S)` be their Walsh coefficients.  Direct expansion of
`Z_l=A B_l Y_l` gives

```text
E[A conjugate(f(Y)) g(Z)]
 =sum_(S: |S| odd) rho^(|S|) conjugate(f_hat(S))g_hat(S). (7.10)
```

Consequently

```text
|E[A conjugate(f(Y))g(Z)]|
 <=rho ||f||_(L2(uniform)) ||g||_(L2(uniform)).          (7.11)
```

Thus grouping all first-role replicas into one reader and all second-role
replicas into another does not amplify the root covariance of a separable
rank-one expression beyond the one-row coefficient.  In contrast, the
nonseparable diagonal average

```text
M_m=m^(-1)sum_l Y_lZ_l                                  (7.12)
```

has ambient role-flattening rank `m` and

```text
E[M_m|A]=rho A,
||M_m||_2^2=rho^2+(1-rho^2)/m,                           (7.13)
```

so its normalized response ratio tends to one.  This is the precise
rank-versus-purification boundary behind the dense-anchor decoder.

The firewall is deliberately not graph-origin.  The readers `Y_l,Z_l`
vary with the replica label and are not asserted to be separated powers of
two fixed readers `phi,psi`.  It neither realizes (0.1) nor gives a
counterexample to triple mixing.  It proves only that a scalar generator,
mixing, zero interval entropy, exact product faces, relative iid and dense
anchors still do not force temporal innovation without the literal
fixed-reader chronology.

---

## 8. Status and dependency ledger

The legal new chain is

```text
nonzero Pinsker-localized top channel
 ->finite-valued centered pure tensor exposure;                         PROVED
 ->finite-valued strict scalar packet tail;                             PROVED
 ->one fixed Schur output palette and uniform one-site MI gamma;         PROVED
 ->uniform moving-triple block complexity <=6H(P_[0,N))=o(N);           PROVED
 ->linear block MI / positive-density temporal innovation;              OPEN
 ->contradiction to zero entropy and closure of G_2.                     CONDITIONAL
```

For growing replica hardening,

```text
fixed remote alphabet
 ->uniform complexity after multiplying by moving m_N;                  NO ARROW
dense anchors + relative iid/product faces
 ->growing-coalition privacy or temporal innovation;                    NO ARROW
```

The exact remaining sufficient statements are (0.7) and its stronger
causal form (6.2).  The scalar stationary firewall proves they do not follow
from one-dimensional entropy and the channel laws alone.  The unexploited
input is precisely that every row uses separated powers of the same two
fixed readers.

R-904 proves neither `G_scalar-Z-fixed-palette-below-gap-Schur-
tensorization(2)`, the strict gate `G_2`, triple mixing, any higher-order
gate, nor Rokhlin's universal multiple-mixing implication.
