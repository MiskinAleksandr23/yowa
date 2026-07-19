# R-042: the empirical-tail compression channel

This note starts after the replicated-row and finite-symmetrization steps of
R-026/R-036.  Its purpose is to put the empirical directing variable on the
original **standard** Hilbert space without silently turning a moving Loeb
variable into a factor of the original system.

The resulting object is an exact reversible Markov operator

```text
P=E_(A_0) E_H E_(A_0)                                (1)
```

on `L^2(A_0)=L^2(X,mu)`.  It is positive in both the order and Hilbert-space
senses, self-adjoint, Markov, and commutes with the Koopman operator.  The
fixed standard predictor gives a quantitative nonzero centered matrix
coefficient of `P`.  Consequently, if `T` is mixing, `P` is necessarily
noncompact on the centered space; in fact its essential norm has an explicit
positive lower bound.  Thus compactness, Hilbert--Schmidt regularity, or any
finite Schatten estimate cannot be assumed.  Proving even relative
compactness of the orbit of the one distinguished vector would already
contradict the bad joining and is the exact missing origin-sensitive lemma.

Alternating projections identify the eigenvalue-one space with the genuine
common factor `A_0 meet H`.  Nonzero covariance does not force this
intersection to be nontrivial, and trivial intersection does not force a
strict contraction.  Explicit noisy-XOR, compact-group, and zero-entropy
channels below realize all three possibilities.  They are tests of every
claim that forgets off-diagonal graph origin; none is asserted to be a bad
off-diagonal limit of one mixing transformation.

## 1. Input and the three ambient levels

Let `r>=3`, put `s=r-1`, and let `(X,B,mu,T)` be an invertible mixing
standard probability system.  In the Loeb probability space carrying the
symmetrized replicated rows, write

```text
A, W_1,W_2,...                                         (2)
```

for the constant diagonal anchor and the exchangeable `X^s`-valued rows.
Let `Theta` be their de Finetti directing random measure.  The finite-stage
equivariance `L_m(Tx)=(T^s)_*L_m(x)` passes to

```text
Theta(S omega)=R Theta(omega),
R theta=(T^s)_*theta,                                 (3)
```

where `S` is the simultaneous shift of the Loeb model.  Define

```text
A_0=sigma(A),
H=sigma(R^t Theta:t in Z).                            (4)
```

Both algebras are `S`-stable.  They have very different provenance.

* `A_0` is the constant diagonal copy of the original standard algebra.
* `Theta` is measurable in the original-coordinate Loeb algebra because it
  is represented by moving empirical functions `L_m`; this does not put it
  in `A_0`.
* `H` is countably generated and hence is an abstract standard factor of the
  separable joint algebra `sigma(A_0,H)`.  It need not be a factor of
  `(X,B,mu,T)`, because that would require `H subset A_0`.

This last distinction is important.  A standard-valued variable living in a
Loeb extension and a standard factor map defined on `X` are not the same
thing.

For reference, if `eta=Law(Theta)` and `kappa_theta` is the conditional law
of the anchor given `Theta=theta`, conditional de Finetti gives the marked
one-row disintegration

```text
lambda(da,dw)=integral kappa_theta(da)theta(dw)deta(theta).  (4a)
```

The least-order and replicated low-marginal ledger says

```text
integral theta deta(theta)=mu^s,                            (4b)
theta_J=mu^J a.s.                    if 2|J|<=s,             (4c)
integral kappa_theta(C)theta_J(B)deta(theta)
   =mu(C)mu^J(B)                     if |J|<=s-1,            (4d)
```

where `theta_J` is the marginal on coordinates `J subset {1,...,s}`.
The full expression in (4a) is nonproduct for suitable `C,B`.  These are
averaged/fiberwise low-marginal facts; they do not say that
`kappa_theta=mu`, that `theta=mu^s`, or that a typical fiber is invariant.

Use the fixed predictor furnished by R-028/R-036 in the following normalized
form.  There are centered `q in L^infinity(A_0)`, an `H`-measurable centered
function `h`, and a number `delta>0` such that

```text
||q||_infinity<=1,   ||h||_2<=1,
|E[q conjugate(h)]|=delta.                            (5)
```

For the row kernel `p` in R-036 one may take

```text
h(Theta)=Theta(p)-E[Theta(p)].                        (6)
```

Indeed conditional iid gives

```text
E[q p(W_1)]=E[E(q|Theta) Theta(p)],                   (7)
```

and centering does not change the covariance.  Nothing below needs more
than (3)--(5).

## 2. Exact construction on the standard `L^2`

Let

```text
M=L^2(A_0),       N=L^2(H),
Q_A=E_(A_0),      Q_H=E_H                             (8)
```

as closed subspaces and orthogonal projections in the ambient Loeb `L^2`.
The inclusion of `M` in the ambient space will be suppressed.  Define

```text
V=Q_H|_M : M -> N,
V^*=Q_A|_N : N -> M,
P=V^*V=Q_A Q_H Q_A|_M.                               (9)
```

Thus `P` is an operator on the original separable Hilbert space
`L^2(X,mu)`, even though `Q_H f` usually is not a constant-diagonal
function.

For `f,g in M`, the fundamental identity is

```text
<Pf,g> = <Q_H f,Q_H g>,
<Pf,f> = ||Q_H f||_2^2.                              (10)
```

It proves at once that `P=P^*`, `0<=P<=I` in the Hilbert-space order, and
`||P||<=1`.  Conditional expectations also give, in the pointwise order,

```text
f>=0  =>  Pf>=0,
P1=1,
integral Pf dmu=integral f dmu.                       (11)
```

Hence `P` is a self-adjoint Markov operator.  Jensen's inequality gives the
additional, sometimes useful, bounds

```text
||Pf||_p<=||f||_p       (1<=p<=infinity).             (12)
```

### 2.1 The reversible transition kernel

Although the full Loeb space need not be standard, `sigma(A_0,H)` is
countably generated.  Represent it by a standard joining

```text
pi(da,dy)=eta(dy) kappa_y(da)                         (13)
```

of the anchor `a` and a standard coordinate `y` generating `H`.  Define the
symmetric self-coupling of `mu`

```text
M_P(da,da')=integral kappa_y(da) kappa_y(da')deta(y).
                                                               (14)
```

Disintegrate `M_P(da,da')=mu(da)K(a,da')`.  Then

```text
Pf(a)=integral f(a')K(a,da'),                         (15)
mu(da)K(a,da')=mu(da')K(a',da).                       (16)
```

Thus `P` is precisely the two-step Bayesian chain

```text
anchor a  ->  empirical-tail state y  ->  new anchor a',
```

and (16) is detailed balance.  This is a channel or a joining on the
standard base, not a conditional expectation onto a subalgebra of `A_0`.
It becomes such a conditional expectation only under extra incidence
relations, for example `H subset A_0`.

### 2.2 Quantitative survival of the predictor

Since `h in L^2(H)`, (5) and (10) imply

```text
delta
 <= ||Q_H q||_2 ||h||_2,
<Pq,q>=||Q_Hq||_2^2 >= delta^2/||h||_2^2 >= delta^2. (17)
```

In particular

```text
Pq != 0,
||Pq||_2 >= <Pq,q>/||q||_2
          >= delta^2/||q||_2.                        (18)
```

The centered restriction of `P` is therefore nonzero.  Equation (17), not
mere nontriviality of `Theta`, is the useful operator-theoretic residue of
the replicated defect.

## 3. Shift covariance and exact spectral slices

Let `U` be the Koopman unitary of `S`, and let `U_0,U_H` be its restrictions
to `M,N`.  Stability of both sigma-algebras gives

```text
Q_A U=U Q_A,       Q_H U=U Q_H.                      (19)
```

Consequently

```text
V U_0=U_H V,
P U_0=U_0 P.                                         (20)
```

The regular kernel in (15) is therefore equivariant; with the usual choice
of versions,

```text
K(Ta,T C)=K(a,C)                                     (21)
```

for `mu`-almost every `a` and every member of a fixed countable generating
algebra, hence for all measurable `C` after completion.

Let `E_0(B)` and `E_H(B)` be the spectral projections of `U_0` and `U_H`
for Borel `B subset unit circle`.  Functional calculus in (20) gives the
fully sliced identities

```text
V E_0(B)=E_H(B)V,
P E_0(B)=E_0(B)P.                                    (22)
```

For `f in M`, define finite measures

```text
nu_f(B)=||E_0(B)f||_2^2,
beta_f(B)=||V E_0(B)f||_2^2.                         (23)
```

Orthogonality of disjoint spectral slices and (22) show that `beta_f` is a
measure and

```text
beta_f(B)
 =<P E_0(B)f,E_0(B)f>
 <=nu_f(B).                                           (24)
```

It is exactly the spectral measure of `Vf`.  Hence

```text
beta_f=phi_f nu_f,       0<=phi_f<=1,                 (25)
integral phi_f dnu_f=<Pf,f>.                          (26)
```

For the predictor `q`, put `a_q=<Pq,q>`; the integral in (26) is at least
`delta^2`.  More quantitatively, for every

```text
0<=tau<a_q/||q||_2^2,
```

```text
nu_q({phi_q>=tau})
 >= (a_q-tau||q||_2^2)/(1-tau).                      (27)
```

Thus a positive amount of the predictor's continuous spectral mass passes
through the empirical-tail channel.  In a maximal spectral representation

```text
M=integral^oplus K_z dsigma(z),
U_0=integral^oplus z I_(K_z) dsigma(z),               (28)
```

there are measurable positive contractions `P(z)` with

```text
P=integral^oplus P(z) dsigma(z).                      (29)
```

The polar decomposition

```text
V=W P^(1/2)                                           (30)
```

gives a shift-intertwining partial isometry on the support of `P`.  This is
the exact common spectral subrepresentation supplied by the channel.  It
does not supply a common measurable factor.

## 4. Alternating projections and the common-factor sector

Let

```text
C=A_0 meet H                                         (31)
```

be the intersection in the ambient completed probability algebra.  It is
`S`-stable and, as a subalgebra of `A_0`, is a genuine factor of the
original standard system.

The eigenvalue-one space of `P` is exactly

```text
ker(I-P)=L^2(C).                                      (32)
```

Indeed, if `Pf=f`, then (10) gives

```text
||f||_2^2=||Q_Hf||_2^2,
```

so equality in the norm inequality for the orthogonal projection `Q_H`
forces `f in N`.  The converse is immediate.

The von Neumann alternating-projection theorem and, equivalently, the
spectral theorem for the positive contraction `P`, give

```text
(Q_AQ_H)^n -> Q_C strongly on the ambient L^2,
P^n f -> E_C f in L^2       (f in M).                 (33)
```

If `rho_f` is the scalar spectral measure of `P` at `f`, then the exact
error formula is

```text
||P^n f-E_Cf||_2^2
  =integral_[0,1) lambda^(2n) drho_f(lambda).         (34)
```

Let `c_F(M,N)` be the Friedrichs cosine after removing `L^2(C)`.  Then

```text
||P-E_C||=c_F(M,N)^2.                                (35)
```

Thus operator-norm geometric convergence occurs exactly when the two
subspaces have a positive angle.  In general convergence in (33) can be
arbitrarily slow.

There are three separate assertions which must not be conflated.

1. Nonzero covariance says `P` is nonzero on `L^2_0(A_0)`.
2. A nontrivial common factor says `1` is an eigenvalue of `P` on the
   centered space.
3. Strict contraction says the centered spectrum is bounded away from `1`.

Neither implication from (1) to (2), nor from failure of (2) to (3), is
valid.  Since `P` is Hilbert-positive, its only possible spectral value of
modulus one is `1`; its Markov-deterministic sector is precisely `L^2(C)`.
This sector need not be a zero-entropy or Kronecker factor.  A mixing system
may have large nontrivial mixing factors.

In particular, replication proves the one-step lower bound (17), not a
uniform lower bound for `<P^nq,q>` as `n->infinity`.  Asserting such
persistence would already force `E_Cq!=0` through (33)--(34) and is an
additional lemma, not a consequence of alternating projections.

## 5. Compactness and Schatten audit under mixing

Mixing gives

```text
U_0^n f -> 0 weakly       (f in L^2_0(A_0), |n|->infinity).
                                                               (36)
```

Let `P_0=P|L^2_0(A_0)`.  For any centered `f != 0` and any compact operator
`K` on the centered space, (20) and (36) yield

```text
K U_0^n f ->0 in norm,
(P_0-K)U_0^n f=U_0^nP_0f-KU_0^n f.
```

Therefore

```text
||P_0||_ess
 >= ||P_0f||_2/||f||_2
 >= <P_0f,f>/||f||_2^2.                              (37)
```

Taking `f=q` and using (17),

```text
||P_0||_ess
 >= delta^2/(||h||_2^2 ||q||_2^2)
 >= delta^2/||q||_2^2.                               (38)
```

Under the normalization `||q||_2,||h||_2<=1`, the lower bound is
`delta^2`.  In particular:

```text
bad empirical covariance + mixing  =>  P_0 is noncompact.       (39)
```

The factorization `P=V^*V` also gives the exact singular-value relation

```text
s_n(P)=s_n(V)^2.
```

Thus `P` is compact iff `V` is compact, and, when these singular values are
defined, `P in S_p` iff `V in S_(2p)`.

If `P` were compact, (36) would instead give

```text
||PU_0^n f||_2 ->0,
||PU_0^n f||_2=||U_0^nPf||_2=||Pf||_2,
```

so `Pf=0` for every centered `f`.  By (10), `Q_Hf=0` for every such
`f`; the algebras `A_0` and `H` would be independent.  This contradicts
(17).

Every Schatten class `S_p`, `1<=p<infinity`, is compact.  Hence the bad
channel is neither Hilbert--Schmidt nor in any finite Schatten class on the
centered space.  Equivalently, the reversible coupling (14) has no `L^2`
transition density that would make `P_0` Hilbert--Schmidt.  Finite-stage
graph provenance supplies no such energy bound.

There is also a direct spectral reading of (39).  The maximal spectral type
of a mixing `U_0` is atomless on the centered space.  A nonzero decomposable
operator (29) on an atomless direct integral is not compact: split a set on
which `||P(z)||` is bounded below into infinitely many disjoint positive
measure pieces.

Thus fixed-diagonal graph origin does not presently give compactness.  If a
new argument did prove it, that argument would finish this branch by
contradicting (17); it is not a harmless regularity reduction.

## 6. The finite-tail approximation trap

Because `H` is countably generated, choose increasing finite
sigma-algebras `H_k` with `join_k H_k=H` and put

```text
P_k=Q_A E_(H_k) Q_A|_M.                              (40)
```

Each `P_k` is finite-rank, positive, self-adjoint, and Markov.  Martingale
convergence gives

```text
P_k ->P strongly,
<P_kf,f>=||E_(H_k)f||_2^2 upward ||E_Hf||_2^2.       (41)
```

This does **not** give norm convergence.  In the bad mixing situation,
(38) implies for every `k`

```text
||P-P_k||_(L^2_0->L^2_0)
 >=||P_0||_ess
 >=delta^2/(||h||_2^2||q||_2^2).                    (42)
```

The shift orbit is what escapes every fixed empirical quantization.  The
finite partitions `H_k` normally are not shift-stable, so (20) holds for
`P` but not for the approximants.  Replacing strong convergence in (41) by
norm convergence is precisely the unjustified exchange of a fixed
finite-tail limit with an unbounded shift.

## 7. Bernoulli noisy-XOR channels

These examples retain exact row exchangeability, pairwise independence,
low marginals, shift covariance, and the fixed covariance (5).  They do not
retain off-diagonal graph origin.

### 7.1 A strict but noncompact channel with trivial intersection

Let, for `t in Z` and `j>=1`,

```text
H_t, A_(j,t)                 independent fair signs,
E_t                          iid signs with E E_t=rho,
0<|rho|<1,                                                   (43)
Q_t=H_tE_t,
B_(j,t)=H_tA_(j,t),
W_j=((A_(j,t),B_(j,t)))_(t in Z).                           (44)
```

Shift every sequence simultaneously.  The full marked system is Bernoulli,
hence mixing and ergodic.  Every two distinct scalar coordinate processes
among `Q,A_j,B_j` are independent fair Bernoulli processes.  Nevertheless

```text
E[Q_0 A_(j,0)B_(j,0)]=rho.                            (45)
```

Conditional on the hidden path `H=(H_t)`, the rows are iid with law

```text
theta_H{b_t=H_ta_t for all t}=1.                     (46)
```

The directing measure determines every `H_t`, since
`theta_H(a_tb_t)=H_t`.  Hence its orbit factor is `sigma(H_t:t in Z)`.

On `A_0=sigma(Q_t:t in Z)`, use the Walsh basis

```text
chi_F(Q)=product_(t in F)Q_t,       F subset Z finite.       (47)
```

The two conditional expectations are

```text
E[chi_F(Q)|H]=rho^|F| chi_F(H),
E[chi_F(H)|Q]=rho^|F| chi_F(Q),                             (48)
```

and therefore

```text
P chi_F=rho^(2|F|)chi_F.                              (49)
```

It follows exactly that

```text
A_0 meet H = constants,
||P||_(L^2_0)=rho^2<1,                                (50)
P is noncompact.                                      (51)
```

Noncompactness follows also from the infinite multiplicity of the
eigenvalue `rho^2`, carried by the singleton characters `Q_t`.  This model
shows that covariance need not produce a common factor.

### 7.2 A peripheral common sector

Put `E_t=1`, so `Q_t=H_t`.  All three entries

```text
Q_t, A_(j,t), B_(j,t)=Q_tA_(j,t)                     (52)
```

remain pairwise independent, while the triple relation is exact.  Now

```text
H=A_0,       P=I.                                    (53)
```

The marked system is still Bernoulli and mixing.  Thus mixing of the
marginal dynamics does not forbid a large channel-deterministic/common
factor sector in an abstract pairwise-independent joining.

### 7.3 Trivial intersection but no strict contraction

Take independent layers `k>=1` of (43)--(44), with

```text
0<rho_k<1,       rho_k ->1.                           (54)
```

For a finite set `D subset N times Z`, the Walsh character satisfies

```text
P chi_D=(product_((k,t) in D)rho_k^2)chi_D.           (55)
```

No nonconstant character has eigenvalue one, so the common factor is
trivial; completeness of the Walsh basis gives

```text
ker(I-P)=constants.                                   (56)
```

On the other hand the singleton characters in layers `k->infinity` give

```text
||P||_(L^2_0)=sup_k rho_k^2=1.                        (57)
```

Thus `P^n` converges strongly to constants but not in operator norm and can
converge arbitrarily slowly.  Trivial intersection alone does not give a
positive Friedrichs angle.

## 8. A compact-group/zero-entropy spectral laboratory

Let `G=R/Z`, let `m_G` be Haar measure, fix an irrational `alpha`, and let
`nu` be any probability measure on `G`.  On

```text
(h,e,a_1,a_2,...) with law m_G times nu times m_G^N
```

define

```text
S(h,e,a_1,a_2,...)=(h+alpha,e,a_1+alpha,a_2+alpha,...),
Q=h+e,
W_j=(A_j,B_j)=(a_j,2a_j-h).                           (58)
```

Every coordinate `Q,A_j,B_j` follows the same irrational rotation.  The
map `(h,a_j)->(a_j,2a_j-h)` preserves Haar measure on `G^2`, and doubling
preserves Haar measure.  Hence `Q,A_j,B_j` are pairwise independent, as are
any two scalar coordinates taken from different rows.  Conditional on `h`,
the rows are iid, and

```text
2A_j-B_j=h.                                           (59)
```

Thus `Theta=theta_h` determines `h`.  With
`gamma_k(x)=exp(2 pi i kx)`,

```text
E[gamma_k(Q)|h]=nu_hat(k)gamma_k(h),
P gamma_k(Q)=|nu_hat(k)|^2 gamma_k(Q).                (60)
```

In particular the fixed predictor/row covariance is

```text
E[gamma_k(Q) conjugate(gamma_k(2A_j-B_j))]=nu_hat(k).
                                                               (61)
```

The complete operator classification in this model is

```text
P compact  <=>  for every epsilon>0,
                  #{k:|nu_hat(k)|>=epsilon}<infinity,
P in S_p   <=>  sum_(k in Z)|nu_hat(k)|^(2p)<infinity,
P Hilbert--Schmidt <=> sum_k |nu_hat(k)|^4<infinity.  (62)
```

Three choices exhibit the range.

* For the Poisson kernel `nu_a`, `0<a<1`, one has
  `nu_hat_a(k)=a^|k|`; `P` is trace class (indeed in every `S_p`) and (61)
  is nonzero.
* For `nu=(1-epsilon)m_G+epsilon delta_0`,
  `nu_hat(k)=epsilon` for `k!=0`; hence
  `P=Pi_constants+epsilon^2(I-Pi_constants)` is noncompact, strictly
  contractive on the centered space, and the two coordinate algebras have
  trivial intersection.
* For `nu=delta_0`, `P=I`.

The transformation in (58) is a compact rotation (with an identity noise
coordinate) and has entropy zero.  Its anchor rotation is ergodic but not
mixing, and its powers are not jointly ergodic.  Therefore the trace-class
case does not conflict with Section 5.  The family proves that stationarity,
pairwise independence, covariance, and zero entropy alone decide none of
compactness, Schatten regularity, strict contraction, or common-factor
behavior.

## 9. Two further zero-entropy tests

### 9.1 A mixing zero-entropy marginal still does not regularize a channel

Let `(X,mu,T)` be any nonatomic mixing zero-entropy system and, for
`0<epsilon<1`, take the invariant self-joining

```text
pi_epsilon=epsilon Delta_mu+(1-epsilon)mu^2.          (63)
```

The conditional operator from one coordinate to the other is

```text
V=epsilon I+(1-epsilon)Pi_constants,
P=V^*V=epsilon^2I+(1-epsilon^2)Pi_constants.          (64)
```

Thus every centered `f` has covariance

```text
integral f(x)conjugate(f(y))dpi_epsilon
 =epsilon||f||_2^2,                                  (65)
```

while `P_0=epsilon^2I` is noncompact and the coordinate intersection is
trivial (the positive product component forces any common function to be
constant).  The joining has entropy zero by its invariant-component
decomposition.  This example is not a pairwise-independent replicated-row
joining; its scope is the narrower and frequently tempting claim that
mixing plus zero entropy of the marginal should make an arbitrary
stationary channel compact.

### 9.2 Arbitrary-order proper marginals at zero entropy

Let `s=r-1`, choose a prime `q>s`, distinct nonzero
`t_1,...,t_s in F_q`, and a nontrivial additive character `chi`.  Let `H`
be uniform in `F_q`; conditional on `H`, independently for each row choose

```text
P_j(t)=H+C_(j,1)t+...+C_(j,s-1)t^(s-1),              (66)
W_j=(P_j(t_1),...,P_j(t_s)),                          (67)
```

with all coefficients uniform.  Let `E` be independent noise with

```text
rho=E chi(E) !=0,
Q=H+E.                                                (68)
```

Vandermonde rank gives the exact ledger:

```text
every selection of at most s distinct row coordinates across arbitrary rows
has product-uniform law;                                   (69)
Q together with at most s-1 row coordinates has
product-uniform law;                                       (70)
one full row determines H, and
E[chi(Q)conjugate(chi(H))]=rho.                       (71)
```

For (69), if a row contributes fewer than `s` evaluations, the corresponding
matrix in the random coefficients has full row rank and its output is
uniform independently of `H`; if one row contributes all `s` entries, no
other entry can occur and the full Vandermonde matrix, including the
constant coefficient `H`, is invertible.

Make this stationary by sending

```text
H -> H+1,
Q -> Q+1,
P_j(t_i) -> P_j(t_i)+1
```

and fixing `E,C_(j,k)`.  This finite periodic system has entropy zero and
`Theta=theta_H` transforms covariantly rather than being constant.  It
realizes the complete least-`r` low-marginal ledger at zero entropy.  It is
not mixing and is not an off-diagonal graph limit.

## 10. A moving Loeb factor is not a diagonal factor

There is a particularly transparent fixed-system model of the distinction
in Section 1.  Let the original system be a product Bernoulli shift with a
fair sign process `(Q_t)` and an independent biased sign process `(E_t)` of
mean `rho`, `0<|rho|<1`.  For an infinite hyperinteger
`alpha=[m]`, define in the ultrapower

```text
Z_t=[Q_t E_(m+t)]=U^t[Q_0E_m].                        (72)
```

Then `(Q_t,Z_t)_(t in Z)` has exactly the iid binary symmetric-channel law,
and the shift-stable algebra

```text
H_Z=sigma(Z_t:t in Z)                                 (73)
```

is an abstract standard Bernoulli factor in the separable Loeb algebra.
The compression from the constant `Q`-algebra to `H_Z` is exactly (49).
However

```text
E_(A_0) Z_0=rho Q_0,
||Z_0-E_(A_0)Z_0||_2=sqrt(1-rho^2)>0.                 (74)
```

The first identity is just twofold mixing against every fixed standard test
function.  Hence `Z_0` is not in the constant diagonal algebra even though
every representative `Q_0E_m` is a function of the finite-stage original
point.

One may encode `Z` injectively as an XOR directing kernel `theta_Z`; then
`sigma(theta_Z)=H_Z` and the fixed covariance survives.  This realizes the
entire channel geometry inside the ultrapower of one mixing system, but its
row coordinates are moving Loeb functions.  It does **not** realize the
missing claim that each row coordinate is a hyperpower translate of the
same constant diagonal algebra.  That is exactly the graph-origin tag which
must be retained.

The diagonal membership criterion makes the gap explicit: a bounded
ultrapower vector `[z_m]` belongs to the constant copy iff there is one
fixed `z in L^2(X)` with

```text
lim_omega ||z_m-z||_2=0.                              (75)
```

Boundedness, graph measurability at every stage, weak convergence, and
nonzero correlation with one fixed standard function do not imply (75).

## 11. Whole-row-process de Finetti and the ergodicity audit

It is tempting to regard each `W_j` as its entire path in `(X^s)^Z`, apply
de Finetti there, and use ergodicity of `mu^s`.  The conclusion is invalid
because it confuses **covariant** conditional laws with **invariant** ones.

Let `tau` be path shift.  Whole-row de Finetti gives a random probability
measure `widehat Theta` on path space satisfying

```text
widehat Theta(S omega)=tau_*widehat Theta(omega),     (76)
Law(widehat Theta) is tau_*-invariant,                (77)
E widehat Theta=the stationary row law mu^s.         (78)
```

It does not give

```text
tau_*widehat Theta=widehat Theta a.s.                 (79)
```

An `S`-stable sigma-algebra is not the sigma-algebra of pointwise
`S`-invariant events.

If (79) were separately proved, then ergodicity of `mu^s` would indeed force

```text
widehat Theta=mu^s a.s.                               (80)
```

because an ergodic invariant probability is an extreme point of the convex
set of invariant probabilities, and (78) would be a barycentric
decomposition inside that set.  The missing hypothesis is exactly (79).

The Bernoulli model in Section 7.1 is a quantified counterexample to the
actual inference.  Its unconditional row law is the product Bernoulli law
`mu^2`, hence mixing and ergodic; the full marked system is also mixing and
ergodic.  Nevertheless `widehat Theta=theta_H` is nonconstant and

```text
tau_*theta_H=theta_(tau H),                           (81)
```

while a typical Bernoulli path `H` is not fixed by `tau`.  Thus even
whole-row de Finetti plus ergodicity of the full proper marginal leaves a
nonconstant ergodic directing **factor**.

Time-averaging the directing measure does not repair the argument.  If the
factor action on `Law(Theta)` is ergodic, then for a countable determining
class

```text
(1/N)sum_(t=0)^(N-1) R^t Theta -> mu^s weakly a.s.    (82)

```

by Birkhoff.  In the noisy-XOR model this simply averages the hidden
Bernoulli path and erases its phase.  The fixed-time covariance (45), which
is exactly what `P` records, is lost in (82).

## 12. Exact first missing lemma and status

The operator construction itself uses only the joint incidence of `A_0`
and the empirical-tail algebra.  The unused information is that all
replicated row algebras are internal powers of one automorphism applied to
the **constant diagonal** copy, with the nonstandard cyclic relations of
R-041.

A minimal compactness statement sufficient to finish this branch is the
following one-vector lemma.  It is strictly weaker than compactness of all
of `P`.

> **Missing lemma R-042-M (origin-sensitive orbit tightness).**  For the
> fixed centered predictor `q` in (5), fixed-diagonal graph origin of the
> replicated empirical tail implies that
> ```text
> {P U_0^n q:n in Z}                                  (83)
> ```
> is relatively compact in `L^2(A_0)`.

By (20), this set is `{U_0^nPq:n in Z}`.  Every compact vector of a mixing
unitary is constant; since `Pq` is centered, (83) would give `Pq=0`,
contradicting (17).

In terms of the finite empirical-tail quantizations from Section 6, an exact
uniform version which implies R-042-M is

```text
lim_(k->infinity) sup_(n in Z)
 ||P U_0^n q-P_k U_0^n q||_2=0.                       (84)
```

For each fixed `n`, (84) without the supremum follows from (41).  No current
argument exchanges those quantifiers.  Ordinary mixing controls each fixed
finite partition after a threshold depending on that partition; the
empirical partitions move and their complexity grows.  The noisy-XOR and
moving-Loeb examples show that positivity, Markovness, shift covariance,
low marginals, standard-valued de Finetti, zero entropy, and strong
finite-rank approximation do not supply (84).

Therefore the exact outcome is:

* the nonzero standard channel `P` and all identities (10)--(42) are proved;
* compactness and every finite Schatten property are conditionally false in
  the hypothetical bad mixing case, by the essential-norm bound (38);
* strict contraction, a common factor, and a peripheral/common sector are
  undecided by the surviving identities and are independent in the test
  channels;
* whole-row de Finetti plus ergodicity does not collapse a covariant
  directing variable;
* the first new lemma needed is the origin-sensitive uniformity (83), or the
  stronger quantified form (84), derived from constant-diagonal hyperpower
  provenance rather than assumed.
