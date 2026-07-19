# R-151: zero-face channel reduction and escaping orthogonal defect layers

## 0. Scope and conclusion

This note isolates one consequence of the *dynamic* same-row recursion in
R-109 which is stronger than projective face consistency alone.  At depth
`d`, regard `eta_(d+1)` as an `r=1+s` joining of its **innermost** slabs.
Those slabs have marginal `eta_d`, and every proper family of them is a
product.  Let

```text
H_d=L^2_0(eta_d),
C_d=A_d^*:H_d -> H_d^(tensor s),
P_d=A_d A_d^*=C_d^*C_d.                                (0.1)
```

Here `C_d` is conditional expectation of the root innermost slab given
the other `s` innermost slabs.  Let

```text
J_d:H_(d-1) -> H_d                                      (0.2)
```

be pullback by the literal newest outer zero face.  The main exact identity
is

```text
C_d J_d=J_d^(tensor s) C_(d-1),
A_d J_d^(tensor s)=J_d A_(d-1),
P_d J_d=J_d P_(d-1).                                   (0.3)
```

Thus the literal zero-face space is reducing, not merely compression
monotone, for the positive channel.  The proof uses the graph recursion
with the same marked row `p(m)`.  Static face consistency gives only the
compression of the first equation and does not prove (0.3).

The hierarchy nevertheless contains mutually orthogonal new-layer vectors
with a fixed positive channel energy.  Hence the inverse-limit positive
channel has a nonzero essential norm.  This causes no boundedness
contradiction: it is an orthogonal direct sum of contractions.  A stationary
mixing projective secret-sharing tower with new-layer coefficients tending
to one shows that near-norm-one vectors can be supported completely outside
the preceding zero face while satisfying (0.3).  What that stress tower
does not satisfy is R-109's one-orbit graph recursion.

## 1. Orientation ledger

Write a point of `Omega_d=X^([r]^d)` with indices ordered from newest
outermost to oldest innermost.  R-109 adjoins a new **outer** index:

```text
G_m=Gamma_m^(d-1):Omega_(d-1)->Omega_d,
G_m z=(S_(d-1)^(p_i(m))z)_(i in [r]),                  (1.1)
eta_d=lim_(m->omega)(G_m)_*eta_(d-1).                  (1.2)
```

Since `p_0(m)=0`, the outer zero-face map `pi_0` satisfies

```text
pi_0 G_m=id.                                           (1.3)
```

The proper-product slabs used to define `C_d` are in the transverse,
oldest **innermost** direction.  If `z=(z_0,...,z_s)` denotes the
innermost-slab decomposition of a source point with law `eta_d`, then the
finite-stage outer graph sends each slab separately to

```text
(G_m z_0,...,G_m z_s).                                 (1.4)
```

This distinction is essential.  The newly adjoined outer slabs need not
be product as complete systems.

## 2. Pullbacks of zero-face martingale differences are weakly null

Use compact metrizable models for the standard probability spaces, and
choose the cluster in (1.2) as weak convergence on continuous functions.
For bounded continuous `Phi` on `Omega_d`, put

```text
V_m Phi=Phi o G_m.                                     (2.1)
```

Let `J_d^*` be conditional expectation to the outer zero face.  Then

```text
V_m Phi -> J_d^*Phi weakly in L^2(eta_(d-1)).           (2.2)
```

Indeed, for bounded continuous `h` on `Omega_(d-1)`,

```text
int h(z) Phi(G_m z) d eta_(d-1)(z)
 =int h(pi_0 w) Phi(w) d (G_m)_*eta_(d-1)(w)
 ->int h(pi_0 w) Phi(w) d eta_d(w).                    (2.3)
```

The pullbacks are uniformly bounded, so density extends the weak test from
continuous `h` to all of `L^2`.  If

```text
K_d=H_d minus J_d H_(d-1),
E_d=J_dJ_d^*,                                          (2.4)
```

then the set

```text
D_d={(I-E_d)Phi: Phi bounded continuous}               (2.5)
```

is dense in `K_d`, and, using (1.3),

```text
W_m Phi:=V_m Phi-J_d^*Phi ->0 weakly.                   (2.6)
```

There is a singular-graph subtlety here.  We do **not** define `V_m` on an
arbitrary `eta_d`-equivalence-class representative of `(I-E_d)Phi`:
an `eta_d`-null set can carry a finite graph measure.  Instead, every
pairing with `(I-E_d)Phi=Phi-J_dJ_d^*Phi` is expanded into two target
pairings.  The `Phi` term uses weak convergence of measures; the old-face
term pulls back literally to the fixed source function `J_d^*Phi` by
(1.3).  Approximating `J_d^*Phi` in `L^2(eta_(d-1))` by bounded continuous
functions is uniform over the graph stages, again because of (1.3).
Therefore the canonical finite-stage difference in the expanded pairing
is precisely `W_mPhi`.  Formula (2.6) makes no representative-dependent
claim.

We will also use the elementary Hilbert-tensor fact that if one factor of
a uniformly bounded elementary tensor converges weakly to zero, then the
whole tensor converges weakly to zero.  This is first checked against
elementary tensors and then extended by their density.

## 3. Dynamic zero-face reduction theorem

### Theorem 3.1

For every `d>=1`, the three identities (0.3) hold.

### Proof of the cochannel identity

Let `f in H_(d-1)`.  Test `C_dJ_df` against an elementary tensor
`F_1 tensor ... tensor F_s` in which at least one `F_a` belongs to the
dense set `D_d` and every other factor is taken from the dense sum of
`J_dH_(d-1)` and `D_d`.  The dynamic recursion, reorganized into innermost
slabs as in (1.4), and expanding every `D_d` factor as prescribed after
(2.6), gives

```text
<C_dJ_df, tensor_a F_a>
 =lim_(m->omega) int f(z_0) product_(a=1)^s
                         Q_(a,m)(z_a) d eta_d(z)
 =lim_(m->omega) <C_(d-1)f, tensor_a Q_(a,m)>.          (3.1)
```

Here `Q_(a,m)=W_mPhi_a` for a target factor
`F_a=(I-E_d)Phi_a`, while `Q_(a,m)=h_a` for a target factor `J_dh_a`.
At least one tensor factor on the last line is weakly null by (2.6), and
all factors are bounded in `L^2`.  Hence the last limit is zero.  It follows
that `C_dJ_df` lies in `(J_dH_(d-1))^(tensor s)`.  Its projection there is
computed only from coordinate-face consistency:

```text
J_d^*(tensor s) C_dJ_df=C_(d-1)f.                      (3.2)
```

Equations (3.1)--(3.2) prove

```text
C_dJ_d=J_d^(tensor s)C_(d-1).                          (3.3)
```

### Proof of the reverse channel identity

Take `F in D_d` and `f_1,...,f_s in H_(d-1)`.  The same finite-stage
reorganization now gives

```text
<F,A_d J_d^(tensor s)(tensor_a f_a)>
 =lim_(m->omega) int (W_mPhi)(z_0) product_a f_a(z_a)
                                      d eta_d(z)
 =lim_(m->omega) <W_mPhi,A_(d-1)(tensor_a f_a)>=0.       (3.4)
```

Thus `A_dJ_d^(tensor s)` takes values in `J_dH_(d-1)`.  Its zero-face
compression is `A_(d-1)`, again by face consistency, and therefore

```text
A_dJ_d^(tensor s)=J_dA_(d-1).                          (3.5)
```

Finally, (3.3) and (3.5) give

```text
P_dJ_d=A_dC_dJ_d
      =A_dJ_d^(tensor s)C_(d-1)
      =J_dP_(d-1).                                     (3.6)
```

This also proves that `K_d` reduces `P_d`.  QED.

### 3.1 What static consistency alone gives

Without (3.1) and (3.4), face consistency proves only

```text
J_d^*A_dJ_d^(tensor s)=A_(d-1).                        (3.7)
```

Writing `R_d=J_d^(tensor s)J_d^*(tensor s)` and

```text
L_d=(I-R_d)C_dJ_d,                                     (3.8)
```

one merely obtains

```text
J_d^*P_dJ_d=P_(d-1)+L_d^*L_d.                          (3.9)
```

The dynamic same-row identity proves `L_d=0` and, separately, kills the
opposite cross block in (3.4).  It is not legitimate to set `L_d=0` from
(3.7) alone.

## 4. Uniformly nonzero new martingale layers

Because the base joining `eta_1=lambda` is nonproduct, `C_0` is nonzero.
Choose centered unit vectors `f_0,...,f_s in H_0` such that

```text
rho=int product_(a=0)^s f_a(z_a) d lambda !=0.          (4.1)
```

For `d>=1`, let `I_(d-1):H_0->H_(d-1)` be the all-zero-face embedding.
Choose a fixed outer role `i!=0`, and let

```text
e_d=J_(d,i) I_(d-1) f_0 in H_d,                        (4.2)
```

where `J_(d,i)` pulls a function back from outer face `i`.  Then

```text
e_d is in K_d,
||e_d||=1,
<P_de_d,e_d> >= |rho|^2.                               (4.3)
```

For orthogonality to the zero face, the two-face conditional operator is
the weak graph limit

```text
J_d^*J_(d,i)=weak-lim_(m->omega)
                 U_(S_(d-1))^(p_i(m)-p_0(m)).          (4.4)
```

On the all-zero-cell copy `I_(d-1)H_0`, this is the corresponding weak
limit of `U_T^(p_i(m))`.  Since `|p_i(m)|->infinity` and `T` is mixing, it
annihilates centered `f_0`.  Hence `J_d^*e_d=0`.

For the energy bound, in every innermost role use the observable `f_a` at
the one cell whose outer index is `i` and all other outer indices are zero.
That innermost axis line has law `lambda`, so its correlation is exactly
`rho`.  By the definition of `C_d` and Cauchy--Schwarz,

```text
||C_de_d|| >= |rho|,                                   (4.5)
```

which proves (4.3).

Notice what is and is not used.  An arbitrary cell outside the zero face
need not be independent of the *whole* zero-face sigma-field; a complete
zero face may encode it by a top secret.  Formula (4.4) works for the
specific all-zero-chain observable because its two-face conditional
operator restricts to an escaping power of the original mixing `T`.

## 5. The inverse-limit positive channel and the non-contradiction

Identity (3.6) makes the `P_d` consistent on the zero-face inductive
system.  On

```text
H_infty=closure union_d H_d                              (5.1)
```

there is therefore one positive contraction `P_infty` whose restriction
to `H_d` is `P_d`.  With `M_0=H_0` and

```text
M_d=H_d minus H_(d-1)  (under the zero-face embedding), (5.2)
```

we have the reducing orthogonal decomposition

```text
H_infty=direct_sum_(d>=0) M_d,
P_infty=direct_sum_(d>=0) B_d,
B_d=P_infty|M_d.                                       (5.3)
```

The vectors `e_d` of Section 4 belong to distinct `M_d`, hence are
orthonormal, and

```text
<P_infty e_d,e_d> >= |rho|^2.                           (5.4)
```

Consequently

```text
||P_infty||_essential >= |rho|^2.                       (5.5)
```

Indeed, `<Ke_d,e_d>->0` for every compact `K`, while (5.4) persists.

There is no boundedness contradiction.  Uniform energy on different unit
vectors in orthogonal reducing blocks is governed by the maximum of block
norms, not by their sum:

```text
||P_infty||=sup_d ||B_d|| <=1.                          (5.6)
```

For a normalized finite sum of the `e_d`, its quadratic energy is the
average of their block energies.  A trace or Hilbert--Schmidt argument
would contradict (5.4), but neither compactness nor any Schatten estimate
is available.  Mixing transformations and their joining systems may have
noncompact commuting Markov operators.

### 5.1 Bessel audit of the tensor witnesses

The lower bound (4.5) uses a tensor witness which also moves with the
layer.  This movement cannot be suppressed.  At level `d` put

```text
u_d=(i,0,...,0) in [r]^d,
v_d=tensor_(a=1)^s f_a(z_(u_d)) in H_d^(tensor s).       (5.7)
```

When embedded in a common level `D>=d` by outer zero-face padding, the
cell index is

```text
u_d^(D)=(0^(D-d),i,0^(d-1)).                            (5.8)
```

Thus different `d` put the nonzero symbol `i` in different coordinate
positions.  These cells belong to the iid open core (choose
`i in {1,...,s-1}` when necessary; for `r=3`, take `i=1`).  Hence the
centered one-cell observables at `u_d^(D)` and `u_k^(D)` are orthogonal
for `d!=k`.  It follows that both families

```text
(e_d)_(d>=1) in H_infty,
(v_d)_(d>=1) in H_infty^(tensor s)                     (5.9)
```

are orthonormal, and

```text
<C_infty e_d,v_d>=rho.                                 (5.10)
```

Here `C_infty` exists because the first identity in (0.3) makes the
cochannels consistent.  There is no fixed `v` with
`|<C_infty e_d,v>|>=c>0`: Bessel's inequality forces
`<v_d,v>->0` for every fixed `v`.  More precisely, the reduction identities
give

```text
<C_infty e_d,v_k>=0  when d!=k.                         (5.11)
```

For `k<d`, `v_k` is in the old tensor block while `C_infty e_d` is
orthogonal to that block.  For `k>d`, embed at level `k`; then
`C_infty e_d` is old and `v_k` is new.  Thus the matrix coefficient is
diagonal, exactly as for an isometry between two copies of `ell^2`.

Permuting outer coordinate positions would send `v_d` to `v_k` on the
iid open-core marginal, but it is not a symmetry of the full ordered
channel.  Such a permutation exchanges two nested weak-limit scales.
The R-109 construction supplies equal coordinate-face laws, not an
intertwiner commuting with `C_infty`.  Using this permutation to replace
all `v_d` by one fixed witness would silently assume the missing
ordered-limit interchange or common-scale symmetry.

## 6. Exact stationary mixing stress tower for near-norm-one escape

This section shows that (0.3), proper-product privacy, positivity,
equivariance, and mixing do not force near-norm-one vectors to have a
nonzero preceding-face projection.

Let

```text
Y_d={-1,1}^(Z times {0,...,d})                         (6.1)
```

with Haar product measure and the shift in the `Z` coordinate.  The factor
map `pi_d:Y_d->Y_(d-1)` drops track `d`; its pullback is denoted `J_d`.
Choose `0<rho_j<1` with `rho_j->1`.  On a root and `s` children, put an
independent noisy-parity proper-product joining on each track:

```text
P(Y_1=y_1,...,Y_s=y_s | X=x)
 =product_((n,j)) 2^(-s)
   (1+rho_j x_(n,j) product_(a=1)^s y_(a,n,j)),         (6.2)
```

interpreted through its consistent finite-coordinate kernels.  Different
tracks and times are independent.  Every proper family of roles has the
product Haar law, and the joining commutes with the mixing Bernoulli shift.
Dropping the newest track in every role gives exactly the preceding joining.

On Walsh characters, the cochannel preserves track support and multiplies
the character by the relevant product of `rho_j`.  Hence both channel and
positive channel reduce the old-track factor exactly, so (0.3) holds.  But
for

```text
u_d(x)=x_(0,d),                                         (6.3)
```

we have

```text
J_d^*u_d=0,
||u_d||=1,
P_du_d=rho_d^2 u_d,
rho_d^2->1.                                             (6.4)
```

Thus, for every `epsilon>0` and all large `d`, a unit vector with
`<P_du_d,u_d>>1-epsilon` has literally zero projection on the preceding
face.  This is the filtered version of the shifted-level adversary in
R-096.  It is an exact projective tower of stationary mixing private
joinings, but it is not asserted to be a tower of same-row one-orbit graph
limits as in R-109.

## 7. Registry verdict

1. The dynamic R-109 identity kills the two cross blocks at the literal
   zero face and yields exact reduction (0.3).
2. A fixed base defect gives one uniformly positive vector in every new
   orthogonal martingale layer; the inverse-limit channel therefore has
   nonzero essential norm.
3. Infinite layer multiplicity is compatible with boundedness.  It gives
   a direct sum, not an additive energy inequality for one vector.
4. Exact projective stationary mixing private towers can have
   near-norm-one vectors entirely in new layers.  Therefore a descent
   theorem must use more of the one-orbit common-row origin than
   positivity, privacy, equivariance, projective consistency, or the
   zero-face reduction identity.
