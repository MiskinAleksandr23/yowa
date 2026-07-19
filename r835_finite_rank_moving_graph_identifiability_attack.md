# R-835: the moving-graph Gram has one protected finite-rank direction

## 0. Verdict

**NO UNIFORM SCALAR LOWER BOUND / EXACT RANK-TWO PROCESS FIREWALL / ORIGIN
GATE OPEN.**

Retain the attained finite-rank branch of R-823/R-830.  Thus

```text
v(y,z)=G(y)^*H(z),                 Schmidt rank R>=2,
v(y,z)=f(x)                        lambda-a.s.,            (0.1)
```

the `(y,z)` marginal of `lambda` is `mu^2`, and all coefficient functions
are bounded and centered.

There is a canonical finite-dimensional feature which contains the whole
question.  Put

```text
P(y,z)=conjugate(G(y)) tensor H(z) in C^(R^2),
c=vec(I_R),                         v=c^*P,                (0.2)

Sigma=E_(mu^2)[PP^*]=C_G^T tensor C_H>0,
m(x)=E_lambda[P(y,z)|x],
Gamma=E_mu[m(x)m(x)^*].                                  (0.3)
```

Conditional covariance gives

```text
0<=Gamma<=Sigma.                                          (0.4)
```

Because `c^*P=v=f(x)` is deterministic on every conditional fiber,

```text
(Sigma-Gamma)c=0.                                        (0.5)
```

After whitening,

```text
A=Sigma^(-1/2)Gamma Sigma^(-1/2),
z=Sigma^(1/2)c,
0<=A<=I,                         Az=z.                    (0.6)
```

Thus the relative-square Gram has an exact norm-one direction before any
compactness or limit argument.  It is precisely the hard decoder.

Let

```text
P_j(x)=P(T^(a_j)x,T^(b_j)x).                             (0.7)
```

Every coordinate of `P` and `PP^*` is one fixed bounded finite tensor.
Ordinary within-row mixing and the licensed same-sequence two-row lemma
give, at fixed feature dimension,

```text
E[P_jP_j^*] ->Sigma,
E[P_jP_k^*] ->Gamma                                     (0.8)
```

in the declared nested row order.  No moving test is replaced by a fixed
one here: the tests are the fixed coordinates of `P`; only the graph rows
move.

For the decoder `F_j=c^*P_j`, (0.5) makes the moving-carrier difference
vanish:

```text
E|F_j-F_k|^2 ->2c^*(Sigma-Gamma)c=0.                    (0.9)
```

On the product carrier, if `p=a_j-a_k` and `q=b_j-b_k` both escape, mixing
of the two coefficient packets gives

```text
E_(mu^2)[P(T^p y,T^q z)P(y,z)^*] ->0,

||v o(T^p times T^q)-v||_(L2(mu^2))^2
 ->2c^*Sigma c=2||f||_2^2.                              (0.10)
```

Equations (0.6), (0.9) and (0.10) show why no positive scalar lower bound
can follow from finite Gram positivity, whitening, or Grassmann escape.
The scalar decoder lies exactly in the protected eigenspace of the relative
Gram, while the corresponding product cross Gram vanishes.

Complete-process polarization does not fill the missing directions.  For a
finite time window `I`, concatenate the features `P_t=P o(T^t times T^t)`
and let `J_I alpha=(alpha_t c)_(t in I)`.  If `Sigma_I` and `Gamma_I` are
the one-row and relative-square block Grams, then

```text
0<=Gamma_I<=Sigma_I,
(Sigma_I-Gamma_I)J_I=0.                                 (0.11)
```

After quotienting the null space and whitening, the relative contraction
is the identity on

```text
Z_I=range(Sigma_I^(1/2)J_I),                            (0.12)
```

whose dimension is at most `|I|`; the full feature space can have dimension
`R^2|I|`.  Polarizing the decoder over all times controls (0.12), not the
coefficient complement.  Polarizing in arbitrary coefficient directions
would change the fixed tensor `v` and is not licensed.

The R-823 balanced rank-two hard-secret law makes this boundary exact at
the complete process level.  In its natural factorization,

```text
Sigma=(1/2)I_4,
Gamma=(1/4)
 [1 0 0 1;
  0 0 0 0;
  0 0 0 0;
  1 0 0 1],

A=Sigma^(-1/2)Gamma Sigma^(-1/2)
 =projection onto span{(1,0,0,1)}.                       (0.13)
```

Two conditional replicas have identical decoder output and zero scalar
difference, but their whitened vector-feature difference has mean square
`6`.  Independent replicas have zero decoder correlation and scalar gap
`2`.  Taking iid copies over ordinary time gives, for every finite window,

```text
A_I=I_I tensor A,                                       (0.14)
```

so all complete-process section laws and every time polarization coexist
with a rank-one protected subspace and a three-dimensional noisy
complement.

This is an exact pair-product, rank-two, complete-process **channel
firewall**.  It has positive entropy and is not a separated scalar-power
graph cluster of its Bernoulli marginal.  It is not a counterexample to
multiple mixing.  Its force is that finite rank, all process moments,
relative-square positivity and pair-product marginals do not eliminate the
protected direction; any successful argument must use one-transformation
same-sequence origin beyond these data.

The remaining gate is now the sharpened form

### `G_graph-origin-protected-feature-elimination`

For a zero-entropy mixing literal scalar-power graph cluster, prove that the
finite relative feature contraction (0.6) cannot have the decoder eigenvalue
one unless the coefficient Koopman packets recur/precompact, a fixed matrix
autotopy appears, or the secret descends to an R-487 compact/PID sector.

R-835 does not prove this gate, exclude the lacunary attained decoder, prove
multiple mixing, or construct a graph-origin counterexample.

---

## 1. The fixed `R^2` feature and its covariance

Write the minimal coefficient vectors as columns and order feature indices
by pairs `(r,s)`:

```text
P_(r,s)(y,z)=conjugate(g_r(y))h_s(z).                    (1.1)
```

The diagonal selector `c_(r,s)=1_(r=s)` gives `v=c^*P`.  Since the remote
pair marginal is product,

```text
Sigma_((r,s),(u,w))
 =int conjugate(g_r)g_u dmu
    int h_s conjugate(h_w)dmu
 =(C_G^T tensor C_H)_((r,s),(u,w)).                      (1.2)
```

Minimality makes `C_G,C_H` positive definite, hence `Sigma>0`.

Disintegrate

```text
lambda(dx,dy,dz)=mu(dx)eta_x(dy,dz),
m(x)=int P(y,z)deta_x.                                   (1.3)
```

The relative-square covariance is

```text
Gamma=int m(x)m(x)^*dmu(x).                              (1.4)
```

The law of total covariance is the exact matrix identity

```text
Sigma-Gamma
 =int [int (P-m(x))(P-m(x))^*deta_x]dmu(x)>=0.           (1.5)
```

On `eta_x`, `c^*P=v=f(x)` almost surely.  Therefore

```text
c^*(P-m(x))=0                         eta_x-a.s.,
(Sigma-Gamma)c=0.                                        (1.6)
```

The second conclusion follows from the positive matrix (1.5), or directly
by integrating the conditional covariance against `c`.  Whitening gives
(0.6).

This normal form also reveals a useful but insufficient vector gap.  For
two conditionally iid replicas `Z_1,Z_2` of the whitened feature,

```text
E||Z_1-Z_2||^2=2Tr(I-A).                                (1.7)
```

If `A!=I`, some coefficient-feature direction separates the two rows even
though `z^*(Z_1-Z_2)=0`.  That direction is another remote full-top test; no
proper-face hypothesis forces it to vanish or converts it into a fixed
reader.  If `A=I`, the entire time-zero feature is deterministic from the
root, but its Koopman orbit can still be infinite-dimensional.  Neither
case yields the desired scalar lower bound.

---

## 2. Literal graph Gram limits

For each row define `P_j` by (0.7) and the finite matrices

```text
Sigma_j=E[P_jP_j^*],
Gamma_(j,k)=E[P_jP_k^*].                                (2.1)
```

An entry of `Sigma_j` is

```text
int [conjugate(g_r)g_u](T^(a_j)x)
    [h_s conjugate(h_w)](T^(b_j)x)dmu(x).               (2.2)
```

Because `|b_j-a_j|->infinity`, ordinary twofold mixing sends (2.2) to the
corresponding entry of (1.2).  This remains true although the bracketed
functions need not be centered.

For `Gamma_(j,k)`, every entry is the evaluation of the one fixed bounded
two-replica tensor

```text
P_(r,s)(y_1,z_1) conjugate(P_(u,w)(y_2,z_2)).            (2.3)
```

The licensed nested two-row graph limit is the conditional relative square
`eta_x tensor eta_x`.  Conditional independence turns (2.3) into
`m_(r,s)(x) conjugate(m_(u,w)(x))`, proving the second limit in (0.8).

For any two rows,

```text
||c^*P_j-c^*P_k||_2^2
 =c^*[Sigma_j+Sigma_k-Gamma_(j,k)-Gamma_(j,k)^*]c.       (2.4)
```

Taking the fixed-feature graph limits and using (1.6) proves (0.9).  This is
the Gram version of the exact R-823 moving-carrier identity; it does not
release the carrier to product measure.

---

## 3. Product packet orthogonality

On the product carrier, define the cross matrix

```text
R_(p,q)=int_(mu^2) P(T^p y,T^q z)P(y,z)^*dmu(y)dmu(z).
                                                               (3.1)
```

Its entries factor as

```text
int conjugate(g_r(T^p y))g_u(y)dmu(y)
 times
int h_s(T^q z)conjugate(h_w(z))dmu(z).                 (3.2)
```

All coefficient functions are centered.  If `|p|,|q|->infinity`, mixing
gives `R_(p,q)->0` in every matrix norm.  Since translating both remote
coordinates preserves `||v||_2`, (0.10) follows.

Equivalently, the finite Koopman packets `U^pE_G` and `E_G`, and
`U^qE_H` and `E_H`, become asymptotically orthogonal in their respective
Grassmannians.  Tensoring the two vanishing cross Grams proves product
orthogonality.  It says nothing about `Gamma`, which is a conditional
common-root covariance rather than a product packet correlation.

Thus the exact missing implication would be

```text
same-sequence scalar-power origin
 + product packet cross Grams ->0
 -> conditional feature covariance Gamma has no protected vector.       (3.3)
```

The last arrow is not a Hilbert/Grassmann theorem; it is the graph-origin
multiple-mixing content.

---

## 4. Polarization over all times

Let `I subset Z` be finite and form the concatenated feature

```text
P_I=(P_t)_(t in I),
P_t(y,z)=P(T^t y,T^t z).                                (4.1)
```

Let

```text
Sigma_I=E_(mu^2)[P_IP_I^*],
m_I(x)=E_lambda[P_I|x],
Gamma_I=E[m_Im_I^*].                                    (4.2)
```

Again `N_I=Sigma_I-Gamma_I>=0`.  Define

```text
J_I:C^I->C^(I R^2),
(J_I alpha)_t=alpha_t c.                                (4.3)
```

For every `alpha`,

```text
(J_I alpha)^*P_I
 =sum_(t in I)conjugate(alpha_t)v(T^t y,T^t z)
 =sum_(t in I)conjugate(alpha_t)f(T^t x)                (4.4)
```

on every conditional fiber.  Therefore

```text
J_I^*N_IJ_I=0.                                          (4.5)
```

Since `N_I>=0`, polarization is strong enough to give

```text
N_IJ_I=0,                                               (4.6)
```

which is (0.11).  On the support of `Sigma_I`, use the Moore--Penrose
inverse for whitening; (4.6) says that the whitened relative operator is
the identity on (0.12).

This is the complete legal polarization.  It uses arbitrary linear
combinations of time translates of the **same** fixed decoder.  It does not
permit replacing `c` by an arbitrary vector in `C^(R^2)`.  Such a
replacement changes `v` to another coefficient contraction, for which no
attained graph decoder or marked phase was proved.

Higher mixed moments similarly protect polynomial functions of the decoder
process.  They do not automatically generate the full polynomial algebra of
the coefficient feature.  Section 5 gives a process in which every decoder
moment is correct while the feature complement remains completely noisy.

---

## 5. Exact rank-two complete-process firewall

Use the R-823 balanced matrix

```text
B=
 [ 1  1 -1 -1;
  -1  1  1 -1;
  -1 -1 1 1;
   1 -1 -1 1]                                         (5.1)
```

with factorization

```text
G_0=(1,0), G_1=(0,1), G_2=(-1,0), G_3=(0,-1),
H_0=(1,-1), H_1=(1,1), H_2=(-1,1), H_3=(-1,-1).       (5.2)
```

Let `Y=(s_y,u_y)` and `Z=(s_z,u_z)` be independent uniform on
`{+/-1} times {0,1,2,3}`.  Set

```text
s_x=B(u_y,u_z),
u_x independent uniform,
X=(s_x,u_x),
f(X)=s_x,
v(Y,Z)=B(u_y,u_z).                                      (5.3)
```

Every role pair is product and `v(Y,Z)=f(X)` exactly.  Conditional on `X`,
take two independent remote rows `(Y_1,Z_1),(Y_2,Z_2)`.  Their decoder
values are both `f(X)`.

For the feature `P=G(u_y) tensor H(u_z)` (all quantities are real here),
direct enumeration gives

```text
Sigma=E[PP^T]=(1/2)I_4,

E[P|s_x=+1]=(1/2,0,0,1/2),
E[P|s_x=-1]=-(1/2,0,0,1/2),                            (5.4)
```

and hence (0.13).  With `c=(1,0,0,1)`,

```text
c^TSigma c=c^TGamma c=1.                               (5.5)
```

The scalar conditional-replica difference is zero.  After whitening,

```text
E||Z_1-Z_2||^2=2Tr(I-A)=6.                             (5.6)
```

If the two remote rows are instead independent without a common root, their
feature cross covariance is zero and

```text
E|v(Y_1,Z_1)-v(Y_2,Z_2)|^2=2.                          (5.7)
```

Replicate the one-time law iid over `Z`.  The complete decoder process is
independent of either complete input process, all time-window section laws
hold, and the block matrices are exactly (0.14).  Thus time polarization,
all decoder moments, finite rank, positive ellipsoid covariance and
pair-product marginals coexist with the sharp protected/complement split.

The iid lift is Bernoulli and has positive entropy.  Its separated graph
rows converge to product, so this joining is not their scalar-power graph
cluster.  It is a process/channel firewall only.

---

## 6. Why the tested quantitative routes stop

### 6.1 Trace and determinant

Equation (0.6) forces only `Tr A>=1`.  It does not force `A=I`, a positive
determinant, or a large equality space.  In (0.13), `A` has eigenvalues
`1,0,0,0`.

### 6.2 Vector-feature lower bounds

Equation (1.7) gives a positive vector gap when `A!=I`, but the decoder is
orthogonal to that conditional noise.  Turning the noisy complement into a
fixed source reader would be a new marked selection, not an inequality.

### 6.3 Koopman-packet Grassmann escape

Product packet spaces escape maximally, as R-830 proves.  The protected
relative feature is a common-root conditional mean and need not lie in an
intersection of the two one-coordinate Koopman packets.  The firewall has
maximum product gap and exact relative agreement simultaneously.

### 6.4 All-time and higher-moment polarization

Linear time polarization gives exactly (4.6).  Higher moments enlarge the
decoder algebra, not the coefficient directions.  The iid firewall
satisfies every such identity and retains a rank-three noisy complement at
each time.

### 6.5 Averaging over graph rows

Positive-definite averaging can retain the eigenvalue-one decoder direction
while washing out every complement.  Fejer or random-row averages therefore
do not compare `Gamma` with the vanished product cross matrix.

---

## 7. Final ledger

```text
fixed R^2 feature covariance Sigma=C_G^T tensor C_H;       PROVED

relative covariance Gamma and total-covariance order
0<=Gamma<=Sigma;                                          PROVED

attained decoder -> protected whitened eigenvector Az=z;   PROVED

literal fixed-feature one-row Gram ->Sigma;                PROVED

literal nested two-row Gram ->Gamma;                       PROVED

fully escaping product packet cross Gram ->0;              PROVED

moving scalar difference has a positive lower bound from
finite Gram positivity;                                    FALSE

conditional vector-feature gap 2Tr(I-A);                  PROVED

complete time polarization -> identity on Z_I;            PROVED

complete time polarization -> identity on all coefficient
directions;                                                 FALSE

rank-two pair-product complete-process firewall (5.1);     PROVED

the firewall has zero entropy or scalar-power graph origin; FALSE

same-sequence graph origin eliminates the protected feature; OPEN

coefficient packet recurrence / fixed matrix autotopy;      OPEN

fully lacunary attained rank-at-least-two decoder;           OPEN

universal multiple mixing theorem;                           OPEN

graph-origin counterexample;                                 NONE.
```

R-835 therefore gives the exact finite Gram/Grassmann normal form and rules
out a purely quantitative scalar lower-bound proof.  The remaining step is
origin rigidity, not finite-dimensional positivity.

---

## 8. Frozen provenance

```text
134fa0fa833a57403daa7977fb8aac336450bd94ea3d63d174bd9c9372dcc005  r789_same_sequence_full_top_equivalence_audit.md
f1a90c66697f5b5e575f9c2b7aa93eb893fec12ed499695411613a07d29ed33b  r819_minimal_threefold_graph_origin_attack.md
2b2814b8a51af4e4cb333c364a811eef19bbefd48378f0df05b079d492ebc237  r823_attained_graph_decoder_reroot_attack.md
eae0bece4cbd5066ea3fa1c6a0d4aecd5703ad9b666fb022f5671aa6f8e4f349  r825_strict_channel_amplification_attack.md
0a39fa97e04f34ebf8fba3ccaa4b008ded82231fe346255d18763af63367ef75  r830_finite_rank_section_law_rigidity_attack.md
179da7830be86af69d80f9e560a3088bca15a3be6f8860fb10de421ff76735ee  zero_entropy_secret_factor_r487.md
```
