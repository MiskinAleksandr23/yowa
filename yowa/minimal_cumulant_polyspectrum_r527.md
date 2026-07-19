# R-527 — Minimal top cumulants, Rajchman tangent polyspectra, and the
# nonstationary response-kernel boundary

## 0. Scope and exact outcome

Let

```text
r=s+1>=3
```

be a least possibly failed mixing order.  Thus `T` is mixing of every order
at most `s`, and, after translating one time to zero and passing to a
subsequence, there are bounded centered observables

```text
f_0,...,f_s in L-infinity(mu)
```

and integer root vectors

```text
a(m)=(a_1(m),...,a_s(m)) in Z^s
```

such that

```text
min_i |a_i(m)|  and  min_(i!=j)|a_i(m)-a_j(m)| -> infinity,       (0.1)

c_m(0):=int conjugate(f_0) product_(i=1)^s U^(a_i(m))f_i dmu
       ->delta!=0.                                                (0.2)
```

Here `Uf=f o T`.  No sign or arithmetic-progression restriction is made in
(0.1).  The conclusions of this report are the following.

1. The global top-cumulant array on `Z^s` canonically defines a periodic
   distribution, but in general it is neither positive definite nor the
   Fourier transform of a finite measure.  This failure already occurs for
   one Bernoulli automorphism and bounded centered observables.
2. In sharp contrast, every pointwise tangent at the actual bad row has an
   exact polyspectral measure.  After one diagonal extraction, for all
   `h in Z^s`,

   ```text
   phi(h)=lim_m int conjugate(f_0)
                     product_i U^(a_i(m)+h_i)f_i dmu
          =int_(T^s) z^h conjugate(g(z)) d tau(z),                 (0.3)

   tau=sigma_(f_1) tensor ... tensor sigma_(f_s),
   g in L2(tau),              ||g||_2<=||f_0||_2.                 (0.4)
   ```

   In particular `phi in c_0(Z^s)`, although `phi(0)=delta!=0`.
   This is an origin-sensitive order-of-limits theorem:

   ```text
   lim_(||h||->infinity) lim_m c_m(h)=0,                           (0.5)
   ```

   and it says nothing about substituting a moving `h=h(m)`.
3. A general GNS lemma gives the complementary positive-definite fact.  If
   a scalar positive-definite function `p` has

   ```text
   p(a(m))->alpha!=0,
   ```

   then some local tangent at the same centers is not in `c_0`; explicitly,
   along a further subsequence it has values tending to at least
   `|alpha|^2/p(0)` on the escaping differences `-a(i)`.  Therefore an
   origin-compatible translation-invariant positive-definite lift of the
   raw top coefficient would prove the desired contradiction.  Such a lift
   is not supplied by moment positivity, and a Bernoulli example shows that
   it cannot exist universally.
4. The canonical post-limit positive lift is completely classified.  It is
   a `2 by 2` matrix coefficient of the root representation

   ```text
   W_h=U^(h_1) tensor ... tensor U^(h_s),                           (0.6)
   ```

   and every scalar entry is Rajchman.  It retains the defect only at the
   identity of the recentered root group.  Thus the Stinespring limit resets
   the bad escaping coefficient to `h=0` before positivity appears.
5. Conditional squares give the positive kernel

   ```text
   K(v,w)=<QW_vF,QW_wF>,                                         (0.7)
   ```

   where `Q` is the limiting joining channel and `F=tensor_i f_i`.  Literal
   graph origin proves the exact kernel domination

   ```text
   0<=K<=L,
   L(v,w)=product_i <U^(v_i)f_i,U^(w_i)f_i>.                     (0.8)
   ```

   Nevertheless `K` is Toeplitz only in the common diagonal direction.
   Full root Toeplitz covariance is equivalent to a commutation identity
   for `P=Q*Q` which is not implied by diagonal stationarity.  Recentring
   `K` at another bad root conjugates `P` by a moving root unitary; graph
   origin supplies the common ceiling `L`, not asymptotic stationarity of
   those conjugates.
6. Every fixed conditional-square spectral measure is dominated by the
   same Rajchman convolution measure.  This domination is not uniform over
   a moving response.  An exact diagonal-intertwining contraction between
   regular representations realizes a coefficient `1/4` at a moving lag
   while every fixed response is mixing and every spectral measure is
   bounded by Haar measure.
7. A dissociated Riesz product with persistent separated spikes fails the
   `c_0` tangent theorem and therefore cannot model a literal least-order
   top correlation.  Coordinatewise noisy XOR has the opposite behavior:
   its tangent is exactly `rho delta_0`, and it satisfies all the local
   joining, Markov, spectral, and conditional-square constraints recorded
   here.  It is not an off-diagonal limit of its Bernoulli marginal.  Asking
   whether it can occur as an off-diagonal limit of an arbitrary mixing
   automorphism is precisely theorem-strength and is not decided by the
   polyspectral constraints.

The new positive result is therefore the Rajchman tangent theorem together
with the GNS obstruction to any global positive lift and the exact
nonstationary-kernel ledger.  It does not prove unrestricted multiple
mixing: the missing covariance is identified by an operator equation and
not called routine or technical.

---

## 1. Minimal failure and the global cumulant distribution

Use the Hilbert convention

```text
<u,v>=int conjugate(u)v dmu,
hat(sigma_f)(n)=<f,U^n f>.
```

### 1.1 Reduction to a pure top moment

If order `r` fails and all smaller orders hold, the moment--cumulant formula
and centering give (0.1)--(0.2).  Indeed, every term indexed by a proper
partition contains a proper separated block and tends to zero.  Conversely,
for fixed offsets `h`, the tuple

```text
0,a_1(m)+h_1,...,a_s(m)+h_s
```

is still pairwise separated for all sufficiently large `m`.  Hence its
top cumulant differs from the displayed centered moment by `o_m(1)`.  All
local-tangent conclusions below apply equally to the moment and to the top
cumulant.

Arbitrary signed tuples are covered without alteration.  Among finitely
many orderings choose one subsequence, translate the least time to zero,
and use the positive consecutive gaps only to verify (0.1).  The formulas
themselves remain Laurent formulas and do not require positivity of the
`a_i(m)`.

### 1.2 A distribution always exists

For fixed bounded `f_0,...,f_s`, define on `Z^s`

```text
kappa(h)=Cum(conjugate(f_0),U^(h_1)f_1,...,U^(h_s)f_s).          (1.1)
```

The partition formula gives the uniform bound

```text
|kappa(h)|
 <= C_r product_(i=0)^s ||f_i||_infinity,
C_r=sum_(pi in Pi_r)(|pi|-1)!.                                  (1.2)
```

Consequently there is a unique distribution `D_kappa` on `T^s` with
Fourier coefficients `kappa(h)`: for `psi in C-infinity(T^s)`, put

```text
<D_kappa,psi>=sum_(h in Z^s) kappa(h) hat(psi)(-h).              (1.3)
```

The series is absolutely convergent because smooth Fourier coefficients
decay faster than every power.  This is the only unconditional global
``polyspectrum.''  Order-zero boundedness of (1.3), which would make it a
finite measure, does not follow from (1.2).

### 1.3 The global array need not be Fourier--Stieltjes

There is one invertible Bernoulli shift `S` and fixed centered bounded
observables `F_0,F_1,F_2` for which

```text
C(n,m)=int F_0(F_1 o S^n)(F_2 o S^m)dP
```

belongs to `c_0(Z^2)` but not to `B(Z^2)`.  This is the exact result of
R-230.  Its explicit construction is a uniformly convergent disjoint-coset
sum

```text
C(n,m)=sum_(k>=1)b_k^3 C_(q_k)(n-k,m),
b_k=2^(-k),

C_q(n,m)=q^(diam{0,n,m}) 1_(n=2m) exp(2 pi i alpha m^2),         (1.4)
```

where `alpha` is irrational and `q_k` is chosen so that the
Fourier--Stieltjes norm of the `k`th coset piece exceeds `k/b_k^3`.
Restriction to the disjoint coset `n-2m=k` then forces
`||C||_B>=k` for every `k`.  A standard role-specific randomization turns
the functions into centered signs without changing the correlation.

For three centered variables the third cumulant equals the third moment.
Thus (1.4) is also a cumulant array.  Since Fourier transforms of finite
measures on `T^2` are exactly `B(Z^2)`, no finite polyspectral measure
represents it.  The example is Bernoulli and hence mixing of all orders;
it refutes only the proposed global Fourier representation, not multiple
mixing.

The same example also proves that raw top correlations admit no universal
finite-matrix or bounded-operator-valued Fourier--Stieltjes lift: a fixed
scalar entry of such a lift would itself lie in `B(Z^2)`.

---

## 2. The tangent Schur theorem

For `h in Z^s`, define the moving remote product

```text
G_(m,h)=product_(i=1)^s U^(a_i(m)+h_i)f_i.                       (2.1)
```

After a diagonal extraction over the countable set `Z^s`, assume that

```text
phi(h)=lim_m <f_0,G_(m,h)>                                      (2.2)
```

exists for every `h`.  No Cesaro mean is taken.

### Theorem 2.1 (exact tangent density)

Let

```text
tau=sigma_(f_1) tensor ... tensor sigma_(f_s) on T^s.           (2.3)
```

There exists `g in L2(tau)` with `||g||_2<=||f_0||_2` such that

```text
phi(h)=int_(T^s) z_1^(h_1)...z_s^(h_s) conjugate(g(z))dtau(z).  (2.4)
```

Equivalently, the tangent cross-polyspectrum is the finite complex measure

```text
dnu=conjugate(g)dtau.                                           (2.5)
```

In particular

```text
||nu||_TV<=||f_0||_2 product_i||f_i||_2.                        (2.6)
```

#### Proof

For fixed `h,k`, order-`s` mixing gives

```text
<G_(m,h),G_(m,k)>
 =int product_i U^(a_i(m))
       [conjugate(U^(h_i)f_i) U^(k_i)f_i]dmu
 ->product_i <U^(h_i)f_i,U^(k_i)f_i>.                           (2.7)
```

The right side is

```text
int_(T^s) conjugate(z^h)z^k dtau(z).                            (2.8)
```

For every finitely supported scalar family `(alpha_h)`, positivity of the
Gram matrix of `f_0` and the vectors `G_(m,h)`, followed by (2.2) and
(2.7), yields the Schur-complement inequality

```text
|sum_h alpha_h phi(h)|^2
 <=||f_0||_2^2 int |sum_h alpha_h z^h|^2 dtau(z).                (2.9)
```

Thus `sum alpha_h z^h |->sum alpha_h phi(h)` extends to a bounded linear
functional on the cyclic subspace of `L2(tau)` generated by the
characters.  Riesz representation gives `g` and (2.4), with the stated
norm.  Cauchy--Schwarz gives (2.6).  QED.

### Corollary 2.2 (every tangent is Rajchman)

One has

```text
phi in c_0(Z^s).                                                (2.10)
```

#### Proof

Since every `f_i` is centered and `T` is twofold mixing,

```text
hat(sigma_(f_i))(n)->0 as |n|->infinity.                        (2.11)
```

Therefore

```text
hat(tau)(h)=product_i hat(sigma_(f_i))(h_i)->0
             as ||h||_infinity->infinity;                       (2.12)
```

at least one coordinate tends to infinity and all other factors stay
bounded.  Hence `tau` is Rajchman on `T^s`.  The Rajchman band is hereditary
under absolute continuity: if `deta=u dtau` with `u in L1(tau)`, approximate
`u` in `L1(tau)` by a trigonometric polynomial.  Its Fourier coefficients
are finite linear combinations of translates of `hat(tau)`, while the
`L1` error bounds all Fourier coefficients uniformly.  Apply this to
`u=conjugate(g)` in (2.5).  QED.

The order of limits is essential.  Equations (0.2) and (2.10) coexist as

```text
phi(0)=delta!=0,             phi(h)->0 as ||h||->infinity.      (2.13)
```

The substitution `h=-a(m)` is not licensed in (2.2).  It changes the test
at the same time as the graph row and is exactly the missing uniformity.

---

## 3. A positive-definite function cannot have only Rajchman bad tangents

The next theorem is independent of dynamics.

### Theorem 3.1 (GNS tangent obstruction)

Let `G` be a countable discrete abelian group, let `p:G->C` be positive
definite, and let `v_j` escape every finite subset of `G`.  Suppose

```text
p(v_j)->alpha!=0.                                              (3.1)
```

Then, after passing to a subsequence, the ordinary pointwise tangent

```text
psi(h)=lim_j p(v_j+h),              h in G,                       (3.2)
```

exists and is not in `c_0(G)`.  More precisely, along the same subsequence,

```text
lim_i psi(-v_i)=||x||^2>=|alpha|^2/p(0)>0,                      (3.3)
```

where `x` is a weak GNS orbit limit.  The assertion is vacuous only when
`p(0)=0`, in which case positivity makes `p=0`.

#### Proof

Write

```text
p(h)=<xi,pi(h)xi>,                 ||xi||^2=p(0)                  (3.4)
```

in the GNS representation.  Pass to a weakly convergent subsequence

```text
x_j=pi(v_j)xi ->x weakly.                                      (3.5)
```

Equation (3.1) gives `<xi,x>=alpha`, and hence

```text
||x||^2>=|alpha|^2/p(0).                                       (3.6)
```

For every fixed `h`, (3.5) gives

```text
p(v_j+h)=<xi,pi(h)x_j> -><xi,pi(h)x>,                           (3.7)
```

so no further uncountable compactness issue occurs.  For fixed `i`,

```text
psi(-v_i)=lim_j p(v_j-v_i)=lim_j <x_i,x_j>=<x_i,x>.             (3.8)
```

Letting `i` tend to infinity in (3.8) gives `||x||^2`.  Since `-v_i`
escapes, (3.3) excludes `c_0`.  QED.

### Corollary 3.2 (what a successful positive lift would prove)

Suppose the raw top-cumulant array admitted a scalar positive-definite lift
`p` which retained the bad values at `a(m)` and whose pointwise tangents at
those centers were among the graph tangents of Theorem 2.1.  Then Theorem
3.1 would make one tangent non-Rajchman, while Corollary 2.2 makes every
such tangent Rajchman.  This is a contradiction.

The same conclusion holds for a matrix positive-definite lift.  If

```text
Phi(h)=V* pi(h)V
```

and one fixed matrix entry stays nonzero at `v_j`, then a weak limit of the
corresponding vectors `pi(v_j)Veta` is nonzero.  The diagonal Gram entry at
the differences `v_j-v_i` has the lower limit `||x||^2`; hence at least one
matrix entry of the tangent fails `c_0`.

This conditional implication is genuinely useful, but its premise is
false in general.  Section 1.3 excludes even a bounded operator-valued
Fourier--Stieltjes lift for raw Bernoulli third correlations.  Direct
moment positivity instead produces a non-Toeplitz Gram kernel, which is
analyzed next.

---

## 4. The limiting joining and the canonical Rajchman matrix lift

Let

```text
lambda=lim_m (Id,T^(a_1(m)),...,T^(a_s(m)))_*mu                  (4.1)
```

on a fixed countable determining algebra.  Every proper marginal of
`lambda` is product.  Its remote marginal is `mu^s`.  Put

```text
H=L2_0(mu),
W_h=U^(h_1) tensor ... tensor U^(h_s) on H^(tensor s),

Q:L2(mu^s)->L2(mu),
QG=E_lambda(G(x_1,...,x_s)|x_0),

F=f_1 tensor ... tensor f_s,
z=Q* f_0.                                                       (4.2)
```

Proper-product marginals imply

```text
z in H^(tensor s),
Q(U^(tensor s))=UQ,                 ||Q||<=1,                    (4.3)

delta=<z,F>.                                                     (4.4)
```

Moreover

```text
phi(h)=<z,W_hF>.                                                 (4.5)
```

### Proposition 4.1 (post-limit matrix polyspectrum)

Define

```text
Phi(h)= [ <z,W_hz>  <z,W_hF> ]
        [ <F,W_hz>  <F,W_hF> ].                                 (4.6)
```

Then `Phi:Z^s->M_2(C)` is positive definite,

```text
Phi_12(0)=delta,
Phi_11(0)=||z||_2^2>=|delta|^2/||F||_2^2,                        (4.7)
```

and every scalar entry of `Phi` belongs to `c_0(Z^s)`.  Equivalently, its
positive matrix-valued spectral measure on `T^s` is entrywise Rajchman and
atomless.

#### Proof

Positive definiteness is the Gram identity

```text
sum_(j,k)<c_j,Phi(h_k-h_j)c_k>
 =||sum_(j,l)(c_j)_l W_(h_j)v_l||_2^2>=0,
(v_1,v_2)=(z,F).                                                (4.8)
```

Equation (4.7) follows from (4.4) and Cauchy--Schwarz.  The representation
`W` is a `C_0` representation on `H^(tensor s)`: for elementary tensors,
a coefficient factors into `s` two-point coefficients, and if
`||h||_infinity->infinity`, at least one factor tends to zero by mixing.
Density of elementary tensors and the uniform unitary bound extend this to
arbitrary vectors.  Hence all four coefficients in (4.6) lie in `c_0`.
QED.

This is the optimal positive polyspectral completion automatically
available after the graph limit.  It does not place `delta` at an escaping
argument.  The bad center has already become the identity of the new root
group, so Theorem 3.1 has no nondecaying orbit sequence to which it can be
applied.

---

## 5. Conditional squares as a nonstationary PSD kernel

For every root offset `v in Z^s`, put

```text
q_v=QW_vF in H,
P=Q*Q on H^(tensor s),
K(v,w)=<q_v,q_w>=<W_vF,PW_wF>.                                 (5.1)
```

### Proposition 5.1 (complete PSD and covariance ledger)

The following statements are exact.

1. `K` is a positive semidefinite kernel:

   ```text
   sum_(v,w) conjugate(alpha_v)alpha_w K(v,w)
      =||sum_v alpha_v q_v||_2^2>=0.                            (5.2)
   ```

2. It has common-diagonal covariance:

   ```text
   q_(v+t1)=U^tq_v,
   K(v+t1,w+t1)=K(v,w),             t in Z.                      (5.3)
   ```

3. Let

   ```text
   L(v,w)=<W_vF,W_wF>
         =product_i <U^(v_i)f_i,U^(w_i)f_i>.                    (5.4)
   ```

   Then, as kernels on `Z^s`,

   ```text
   0<=K<=L.                                                     (5.5)
   ```

4. For `a in Z^s`, full simultaneous translation obeys

   ```text
   K(v+a,w+a)
    =<W_vF,P_aW_wF>,
   P_a=W_(-a)PW_a.                                              (5.6)
   ```

   It equals `K(v,w)` for every `v,w` precisely when the compression of

   ```text
   P_a-P                                                       (5.7)
   ```

   to the cyclic root space

   ```text
   K_F=closure span{W_vF:v in Z^s}                              (5.8)
   ```

   is zero.

#### Proof

Equations (5.2) and (5.6) are direct Hilbert identities.  The intertwining
in (4.3) gives

```text
QW_(t1)=U^tQ,                                                   (5.9)
```

which proves (5.3).

For (5.5), each `q_v` is the weak limit of the graph product `G_(m,v)` in
(2.1).  Therefore, for every finite scalar family,

```text
||sum_v alpha_v q_v||_2^2
 <=liminf_m ||sum_v alpha_vG_(m,v)||_2^2
 =sum_(v,w)conjugate(alpha_v)alpha_wL(v,w),                     (5.10)
```

where the last equality is (2.7).  This is exactly `K<=L`.  Finally (5.6)
shows that translation invariance on all matrix coefficients generated by
`F` is equivalent to the compressed equality in (5.7).  QED.

### 5.1 Why graph origin does not give full Toeplitz covariance

At the finite graph level the same-source Gram kernel converges to the
fully Toeplitz kernel `L`.  The limiting conditional response retains only
the weak shadows `q_v`; its Gram kernel is `K`, and the positive escaped
noise is the kernel `L-K`.  Replacing `K` by `L` would silently exchange a
weak limit with a norm square.

For another root center `a(n)`,

```text
K(a(n)+v,a(n)+w)=<W_vF,P_(a(n))W_wF>.                            (5.11)
```

The corresponding joining is the separately shifted joining

```text
B_(a(n))lambda
 =lim_m (Id,T^(a_1(m)+a_1(n)),...,T^(a_s(m)+a_s(n)))_*mu,       (5.12)
```

where `m` tends to infinity first.  Literal graph origin proves that every
kernel in (5.11) has the same ceiling `L`.  It does not prove

```text
P_(a(n))->P,                                                    (5.13)
```

even weakly on `K_F`.  Equation (5.13) is an additional recurrence or
full-root covariance theorem.

One can average the groupoid kernel over the amenable root group.  If `M`
is a translation-invariant mean, then

```text
p_M(w-v)=M_a K(a+v,a+w)                                        (5.14)
```

is Toeplitz and positive definite.  But there is no lower bound relating
`p_M(0)` to `K(0,0)`: a response supported on one root orbit has invariant
mean zero.  Thus (5.14) can erase the entire defect.  An ultrafilter tangent
has the same issue unless positive response mass is first proved recurrent.

### 5.2 The tempting scalar coefficient from `P`

The function

```text
p(v)=<QW_vF,QF>=<W_vF,PF>                                     (5.15)
```

is a general matrix coefficient of `W`, hence belongs to `B(Z^s)`, but it
need not be positive definite.  It becomes positive definite if `P`
commutes with every `W_v` on `K_F`, because then

```text
p(v)=<W_vP^(1/2)F,P^(1/2)F>.                                  (5.16)
```

Known covariance gives only commutation with `W_(t1)`, the diagonal
subgroup.  Equivalently, the two-variable kernel `K` is PSD but not
Toeplitz on the root group.  This is the exact missing operator equation,
not a positivity technicality.

### 5.3 The joint system of all recentered tangents

Keeping several centers simultaneously gives a genuine groupoid object,
but not a stronger translation-invariant coefficient.  For centers
`a_1,...,a_N in Z^s` and offsets `v`, all response vectors are already in
the single family

```text
q_(a_j+v)=QW_(a_j+v)F.                                         (5.17)
```

Hence every joint finite-center moment matrix is a principal submatrix of
`K`; there is no additional hidden Gram constraint.  Define the recentered
kernel

```text
K_a(v,w)=K(a+v,a+w).                                           (5.18)
```

Then

```text
0<=K_a<=L,
K_(a+b)(v,w)=K_a(v+b,w+b).                                     (5.19)
```

This is precisely a positive kernel on the transformation groupoid of the
root action on the orbit closure of `lambda`.  The joining at base `a` is
`B_a lambda`, and its channel on the selected tensor is `QW_a`.

The groupoid system is stronger than one scalar tangent because it records
all angles between weak shadows at different centers.  It still does not
give a scalar positive-definite function retaining the defect.  To obtain a
Toeplitz kernel one must choose an invariant mean or an invariant
probability on the orbit closure.  For an invariant mean `M`,

```text
p_M(w-v)=M_aK_a(v,w),             0<=p_M<=L,                    (5.20)
```

but positive mass requires the separate recurrence assertion

```text
M_a K(a,a)>0.                                                  (5.21)
```

Neither (5.17)--(5.19) nor literal finite graph origin implies (5.21).
Even if (5.21) held, (5.20) would only produce a nonzero Rajchman
positive-definite coefficient dominated by `L`; nondecay at an escaping
root sequence would still have to be proved.

Noisy XOR makes the loss exact.  With the notation of Section 7.2,

```text
K(v,w)=rho^2 1_(v=w=k1 for some k in Z),                        (5.22)
L(v,w)=1_(v=w).                                                 (5.23)
```

Thus `K(0,0)=rho^2`, all the joint finite-center Gram matrices are present,
and (5.19) holds.  Nevertheless, if the classes of `a(n)` escape in
`Z^s/Z1`, then for every fixed `v,w`,

```text
K_(a(n))(v,w)->0.                                               (5.24)
```

Every invariant mean gives zero to the single diagonal coset supporting
(5.22).  This is a PI Markov stress rather than a graph cluster of its
Bernoulli marginal, but it proves that the joint groupoid positivity alone
does not repair the missing recurrence.  Any origin-specific improvement
must use a several-scale identity not contained in the full kernel `K`.

---

## 6. Spectral measures of the conditional responses

Let

```text
pi:T^s->T,                 pi(z_1,...,z_s)=z_1...z_s,
tau_D=pi_*tau=sigma_(f_1)*...*sigma_(f_s).                       (6.1)
```

### Proposition 6.1 (common convolution domination)

For every fixed root offset `v`,

```text
sigma_(q_v)<=tau_D.                                             (6.2)
```

For every finite family `v_1,...,v_N`, the matrix spectral measure

```text
Sigma_(ij)(A)=<E_U(A)q_(v_j),q_(v_i)>                           (6.3)
```

is positive semidefinite and entrywise absolutely continuous with respect
to `tau_D`.  Every one of its scalar entries is Rajchman.

#### Proof

For a Laurent polynomial `p`, (4.3) and the fact that root shifts commute
with the diagonal action give

```text
||p(U)q_v||_2
 =||Q p(U^(tensor s))W_vF||_2
 <=||p(U^(tensor s))W_vF||_2.                                  (6.4)
```

The spectral measure of `W_vF` for `U^(tensor s)` is independent of `v`
and equals `tau_D`.  Fejer--Riesz and uniform approximation of nonnegative
continuous functions turn (6.4) into (6.2).  Positivity of (6.3) is the
spectral-projection Gram identity.  Cauchy--Schwarz for matrix measures and
(6.2) give entrywise absolute continuity.  Finally `tau_D` is Rajchman
because it is a convolution of centered Rajchman spectral measures, and
the Rajchman band is hereditary.  QED.

The bad correlation implies

```text
||q_0||_2>=|delta|/||f_0||_2,                                  (6.5)
```

so (6.2) yields a nonzero Rajchman response measure.  There is also an
exact projection of the tangent polyspectrum to the ordinary time circle.
Let

```text
eta(A)=<f_0,E_U(A)q_0>.                                        (6.6)
```

Then `eta(T)=delta`, and the pushforward of the complex measure `nu` in
(2.5) by the multiplication map `pi` in (6.1) is exactly `eta`.  The
spectral matrix

```text
[ sigma_(f_0)   eta       ]
[ conjugate(eta) sigma_(q_0)]                                  (6.7)
```

is positive.  With `lambda_0=sigma_(f_0)+sigma_(q_0)` and densities `u,v`,
spectral Cauchy--Schwarz gives

```text
|deta/dlambda_0|^2<=uv.                                        (6.8)
```

Since `eta!=0`, the measure

```text
domega=min(u,v)dlambda_0                                       (6.9)
```

is nonzero and satisfies

```text
omega<=sigma_(f_0),       omega<=sigma_(q_0)<=tau_D.            (6.10)
```

Thus the strongest automatic order-lowering spectral object is a nonzero
common component of the anchor spectrum and the remote convolution
spectrum.  Both sides are Rajchman, so `omega` is Rajchman and atomless.  It
produces no nondecaying two-point coefficient.  This is not a weakness of
the estimate: Haar measure is allowed and is attained by noisy XOR below.

### Proposition 6.2 (domination is not uniform over moving responses)

There are mixing unitary representations `W` of `Z^s` and `U` of `Z`, a
diagonal-intertwining contraction

```text
QW_(t1)=U^tQ,                                                   (6.11)
```

a root-cyclic vector `F`, escaping quotient labels `lambda_j in
Z^s/Z1`, and integers `N_j->infinity` such that, with suitable
representatives `v_j`,

```text
sigma_(QW_(v_j)F)<=m_T,
<QW_(v_j)F,U^(N_j)QW_(v_j)F>=1/4                               (6.12)
```

for every `j`.  For each fixed `j`, its two-point coefficients still tend
to zero as the lag tends to infinity.

#### Construction and proof

Take the regular root representation on

```text
K=l2(Z^s)=direct_sum_(lambda in Z^s/Z1) l2(Z),                  (6.13)
```

where the last coordinate records translation by the diagonal subgroup.
Let `F=delta_0`.  Take

```text
H=direct_sum_lambda L2(T,m_T),             (Uq)(z)=zq(z).       (6.14)
```

This countable Lebesgue-multiplicity representation is mixing.  Choose
integers `N_lambda`, and put

```text
a_lambda(z)=(1+cos(N_lambda theta))/2,       z=e^(i theta).      (6.15)
```

Then `0<=a_lambda<=1`.  On the `lambda`th diagonal orbit, identify
`l2(Z)` with `L2(T,m_T)` by Fourier transform and define `Q_lambda` as
multiplication by `sqrt(a_lambda)`, with range in the `lambda`th target
track.  The direct sum

```text
Q=direct_sum_lambda Q_lambda                                   (6.16)
```

is a contraction and satisfies (6.11).  For a representative `v_lambda`,
the vector `QW_(v_lambda)F` has spectral density `a_lambda`, and hence

```text
hat(a_lambda m_T)(N_lambda)=1/4.                                (6.17)
```

Choosing distinct escaping labels and `N_lambda_j->infinity` proves
(6.12).  Each fixed density is in `L1(m_T)`, so its Fourier coefficients
vanish at infinity.  QED.

This is an exact stress for the spectral, PSD-kernel, domination, and
diagonal-covariance conclusions.  The contraction is not claimed to be a
positive unital Markov operator.  The next section supplies a Markov-level
stress for all static constraints, while also recording precisely which
one-orbit property it lacks.

---

## 7. Riesz products and noisy-XOR realizability

### 7.1 A dissociated Riesz product is excluded by the tangent theorem

Fix `0<alpha<1/2`, put

```text
b=(1,2,...,s) in Z^s,
v_j=4^j b,
```

and on `T^s` consider

```text
P_N(z)=product_(j=1)^N
       (1+alpha z^(v_j)+alpha conjugate(z^(v_j))).               (7.1)
```

Every factor is nonnegative.  Base-four dissociation for digits in
`{-2,-1,0,1,2}` implies `int P_N=1` and coefficient stabilization.  A
weak-star limit probability `nu_R` therefore satisfies

```text
hat(nu_R)(sum_j epsilon_jv_j)=alpha^#{j:epsilon_j!=0},
epsilon_j in {-1,0,1},                                         (7.2)
```

and has zero coefficient elsewhere.  In particular

```text
hat(nu_R)(v_j)=alpha,
hat(nu_R)(v_j-v_i)=alpha^2      (i!=j).                         (7.3)
```

The configurations `(0,4^j,2*4^j,...,s*4^j)` are pairwise separated.
However, every tangent at the centers `v_j` satisfies

```text
psi(-v_i)=alpha^2                                                  (7.4)
```

for all fixed `i`, and hence is not in `c_0`.  This is the explicit Riesz
case of Theorem 3.1.  By Corollary 2.2 it cannot be the local tangent of a
least-order off-diagonal correlation of one mixing `Z`-automorphism.

The Riesz product is a perfectly valid positive-definite model on the root
group (and a covariance model for a stationary `Z^s` Gaussian process).
It is not a one-`Z` top correlation.  The tangent theorem identifies an
actual violated necessary condition, rather than rejecting it merely
because it is abstract.

### 7.2 Coordinatewise noisy XOR passes every local spectral test

Let `beta` be the fair Bernoulli shift.  Take independent fair Bernoulli
processes `A_1,...,A_s` and an independent iid sign process `N` with

```text
E N(0)=rho,                    0<|rho|<=1,
A_0=N product_(i=1)^s A_i                                      (7.5)
```

pointwise in time.  The law `lambda_rho` of `(A_0,...,A_s)` is a diagonally
Bernoulli self-joining of `beta`.  Every proper role-process marginal is
product and

```text
E product_(i=0)^s A_i(0)=rho.                                  (7.6)
```

Let `e` be the time-zero sign and let `Q` be the remote-to-anchor channel.
Then, for `F=e^(tensor s)`,

```text
QW_hF = rho U^k e       if h=k1,
QW_hF = 0               otherwise,                              (7.7)

Q*e=rho F.                                                       (7.8)
```

Consequently the local top tangent and its matrix polyspectrum are

```text
phi(h)=rho 1_(h=0),
dnu=rho dm_(T^s),                                               (7.9)

dSigma=
 [rho^2  rho]
 [rho    1  ] dm_(T^s).                                        (7.10)
```

The conditional-response measures are `rho^2m_T` on the diagonal root
orbit and zero off it.  Thus all tangent measures are Rajchman, every
proper marginal is product, the channel is positive and unital, and the
conditional-square kernel satisfies (5.2)--(6.3) sharply.  There is no atom
and no two-point obstruction.

This joining is not a separated off-diagonal limit of its Bernoulli
marginal.  For the Bernoulli shift, cylinder approximation makes

```text
(Id,beta^(a_1(m)),...,beta^(a_s(m)))_*mu ->mu^(s+1)             (7.11)
```

for every pairwise-separated row, because the relevant coordinate windows
are eventually disjoint.  The same conclusion extends from cylinders by a
uniform telescoping `L2` estimate.  Therefore `lambda_rho` cannot occur in
(7.11) when `rho!=0`.

For an arbitrary mixing automorphism, proving that no joining with the
local behavior (7.7)--(7.10) can be a graph cluster would exclude a sharp
PI response and would constitute theorem-strength progress.  None of the
Fourier, PSD, domination, or conditional-square identities in this report
distinguishes it.

### 7.3 The stationary XOR star loses the scalar-orbit identities

For each `t in Z`, independently in time, take a fair sign `A_t`, fair
signs `B_(j,t)`, and biased independent signs `E_(j,t)` with mean `rho`.
Put

```text
Z_(j,t)=A_tB_(j,t)E_(j,t).                                     (7.12)
```

Every row `(A,B_j,Z_j)` has pairwise product marginals and top mean `rho`;
all translated finite moment matrices are genuine PSD probability moment
matrices.  Its local tangent is again `rho delta_0`.

If row `j` came from one scalar orbit at times `(0,a_j,b_j)`, it would have
to satisfy the moving identities

```text
B_(j,t)=A_(t+a_j),
Z_(j,t)=A_(t+b_j),
B_(j,t)=B_(k,t+a_j-a_k).                                      (7.13)
```

In (7.12) the two sides are independent fair signs.  Thus the star passes
all fixed-window spectral and positivity tests while failing the exact
moving-lag identities which encode one-`Z` provenance.

### 7.4 One genuine scalar mixing model realizes one fixed filter

Fix integers `0<a<b` and `|rho|<1`.  The recurrence

```text
X_(n+b)=X_nX_(n+a)epsilon_n,
E epsilon_n=rho,                                               (7.14)
```

with a fair initial `b`-block defines a stationary primitive finite-state
Markov chain.  Its scalar coordinate process is mixing of all orders and

```text
E X_nX_(n+a)X_(n+b)=rho.                                      (7.15)
```

This is genuine one-generator origin, but at one fixed filter only.  The
exact Frobenius identity gives

```text
E X_nX_(n+2a)X_(n+2b)=rho^3,                                  (7.16)
```

and further dyadic scales decay for `|rho|<1`.  At the hard endpoint
`|rho|=1`, the finite-state update is periodic and the system is not
mixing.  Thus one-scale scalar origin plus all PSD constraints does not
force a two-point atom; persistence over one escaping family in one fixed
system is the missing quantifier.

---

## 8. Strength classification and exact remaining theorem

The implications proved here are

```text
least-order bad graph row
  => nonzero top cumulant at the moving centers
  => every fixed recentered tangent has an L2(tau) polyspectral density
  => every such tangent and every canonical positive matrix entry is c_0;

global translation-invariant PD lift retaining the moving defect
  => a non-c_0 tangent
  => contradiction.                                             (8.1)
```

The absent arrow is

```text
moment/conditional-square positivity
  -/-> global root-translation-invariant PD lift.                 (8.2)
```

At the operator level, (8.2) is exactly the unproved commutation

```text
W_(-a)Q*QW_a=Q*Q
```

on the root-cyclic top sector, for all `a in Z^s`, or an asymptotic version
which retains positive mass along the original centers.  Diagonal
stationarity proves it only for `a=t1`.  Literal graph origin proves the
kernel domination `K<=L` and the shifted-joining identity (5.12), but not
recurrence of the conjugates `P_(a(m))`.  Invariant averaging can turn the
groupoid kernel into a Toeplitz kernel only after possibly erasing all its
mass.

This missing statement is not weaker by inspection than the original
problem.  Noisy XOR shows it is false for arbitrary PI Markov channels;
R-230 shows that a universal raw Fourier--Stieltjes lift is false even in a
Bernoulli system; and the genuine scalar recurrence shows that one fixed
filter supplies no uniform substitute.  A successful continuation must
derive a new several-scale identity from the same graph sequence which
forces nonzero recurrence of `P_(a(m))`, or construct another positive lift
before the moving center is reset.  No ordinary/Cesaro limit exchange or
pairwise-independence assumption is hidden in the present conclusions.

Status: completed as a rigorous spectral/cumulant boundary and an
origin-sensitive tangent theorem; no full multiple-mixing induction is
claimed.
