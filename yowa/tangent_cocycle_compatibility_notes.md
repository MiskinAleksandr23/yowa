# R-066: tangent cocycles, simultaneous graph cubes, and the parity-channel audit

## 0. Verdict

Let `d=r-1`, let `G` be a centered sign, and suppose that a least bad
homogeneous row has been thinned so that

```text
V_m=product_(a=1)^d U^(s_(m,a))G  -> p       weak-star,
integral Gp=rho!=0.                                      (0.1)
```

There is a genuine operator cocycle behind all fixed tangents.  If `K=Q^*`
is the Markov operator of the limiting graph joining and

```text
pi(g)=U^(g_1) tensor ... tensor U^(g_d),
xi=G tensor ... tensor G,
```

then

```text
p=Kxi,                 p_g=K pi(g)xi,
K_(g+h)=K_g pi(h),      K_g:=Kpi(g).                    (0.2)
```

Every fully escaping tangent sends `K_g` to the product operator.  The
positive contraction

```text
A=K^*K
```

commutes with the diagonal Koopman action and satisfies

```text
integral p^2=<Axi,xi>,       sigma_p<=sigma_G^(*d).      (0.3)
```

These facts do not make root addition into a power of `A`.

The new multiscale identity in this note is an exact calculus for
simultaneous graph stages.  A `d x d` grid of times

```text
s_(i,a)+s_(j,b)
```

has two Fubini limits.  They are precisely the row and column contractions
of the limiting conditional operation

```text
kappa(f_1,...,f_d)=K(f_1 tensor ... tensor f_d).         (0.4)
```

At `q` nested scales, a `d^q` graph cube gives the corresponding contraction
of `kappa` along its `q` axes, in the reverse order of the nested limits.
This is fully quantified below.  Nothing supplied by mixing below order
`r=d+1` equates the different contractions: with a nonconstant anchor the
cube is a correlation of order `d^q+1`.

More decisively, the iid noisy-parity self-joining of a Bernoulli shift has
a conditional operator `K_rho` which satisfies **all** row/column and
arbitrary-depth axis-interchange identities.  Nevertheless

```text
K_rho^*K_rho xi=rho^2 xi,       p=rho G!=0,
K_rho pi(s)xi=0                 for every separated s.  (0.5)
```

It also has exactly the spectral domination (0.3).  An actual Bernoulli
time-stationary sign array with infinitely many conditionally independent
stage rows realizes all normal nested powers `p^k` and all local tangents.
Thus positivity, semisimplicity, every finite tangent-of-tangent identity,
and even complete interchange of all limiting conditional contractions do
not forbid a nonzero `p`.

Finally, one can force all stage entries to be powers of one fixed sign in
a nonmixing stationary process.  The elementary construction in Section 8
has a finite compact factor; its graph-cube identities are exact, but the
same compact factor makes the root-addition tangent survive.  Hence the
simultaneous graph identities by themselves do not exclude the compact
factor.  The two audits leave one sharp missing conjunction:

```text
fixed observable + powers of one mixing Z-automorphism
        + multiscale graph compatibility.               (0.6)
```

Neither the limiting channel nor the graph-cube contractions retain the
first two clauses strongly enough to prove `p=0`.

## 1. The exact finite-stage cocycle

Use the convention `U^n f=f o T^n`.  For `s=(s_1,...,s_d) in Z^d` put

```text
phi_s(x)=(T^(s_1)x,...,T^(s_d)x),
A_s F=F o phi_s,                                         (1.1)
```

initially for bounded elementary tensors on `X^d`.  Let

```text
pi(g)=U^(g_1) tensor ... tensor U^(g_d).                 (1.2)
```

The following identities are pointwise, with no limiting argument:

```text
A_(s+g)=A_s pi(g),
A_s(FH)=A_s(F)A_s(H),
A_(s+t 1)=U^t A_s=A_s pi(t 1).                          (1.3)
```

The domain warning is important.  If

```text
nu_s=(phi_s)_*mu,
```

then `A_s` is an isometry from `L^2(nu_s)` to `L^2(mu)`, but it need not be
a bounded operator from the fixed Hilbert space `L^2(mu^d)`.  Thus (1.3) is
a cocycle between changing Hilbert domains.  Treating all `A_s` as
contractions on one fixed `L^2(mu^d)` is exactly the singular-diagonal
error.

Assume now that `T` is mixing of all orders at most `d` and that `s_m` is
fully separated.  Pass to a joining subsequence

```text
lambda_m=(id,phi_(s_m))_*mu -> lambda.                  (1.4)
```

The remote marginal of `lambda` is `mu^d`.  Define

```text
K:L^2(mu^d)->L^2(mu),
KF=E_lambda(F(y_1,...,y_d)|x).                          (1.5)
```

Then `K` is positive, unital, integral preserving, and contractive.  On
every fixed bounded elementary tensor `F`,

```text
A_(s_m)F -> KF weakly against every fixed bounded anchor. (1.6)
```

For arbitrary `F in L^2(mu^d)`, formula (1.5), rather than a claimed
finite-stage convergence of `A_(s_m)F`, defines the extension.

Taking limits in (1.3) gives the exact local tangent cocycle

```text
K_g=Kpi(g),
K_(g+h)=K_g pi(h),
K_(g+t1)=U^tK_g.                                       (1.7)
```

This is the strongest legitimate cocycle identity.  It is a right action
on the **domain** of `K`; it is not an identity which composes two maps
`K_g:L^2(mu^d)->L^2(mu)`.  In particular, neither `K_gK_h` nor a claim
`K_(g+h)=K_gK_h` is type-correct.

## 2. Tangent-of-tangent and the exact spectral ledger

Let

```text
Theta_d F=(integral F dmu^d)1.
```

If `g_j=(g_(j,1),...,g_(j,d))` satisfies

```text
min_a |g_(j,a)| -> infinity,                            (2.1)
```

then

```text
pi(g_j)->Theta_d weak-operator,
K_(g+g_j)->Theta_d weak-operator for every fixed g.    (2.2)
```

Indeed, test the first assertion on pure tensors.  Every factor
`U^(g_(j,a))` tends weakly to the constants by twofold mixing, and uniform
boundedness extends the conclusion from pure tensors.  The second assertion
uses `K1=1`.  Every fully separated root sequence satisfies (2.1).

For the homogeneous vector

```text
xi=G^(tensor d),                 p=Kxi,                 (2.3)
```

we consequently have

```text
p_g=Kpi(g)xi,
p_(g+g_j)->0 weakly.                                    (2.4)
```

In particular, every second, third, and higher nested root tangent is zero.
This is an operator strengthening of the scalar two-step identity, but it
still concerns the orbit `Kpi(g)`, not the normal product of two weak
clusters.

Diagonal invariance of `lambda` gives

```text
K U_d=UK,             U_d=U^(tensor d).                 (2.5)
```

Therefore

```text
A:=K^*K
```

is a positive self-adjoint contraction commuting with `U_d`, while
`B=KK^*` is a positive self-adjoint contraction commuting with `U`.  Also

```text
||p||_2^2=<Axi,xi>.                                    (2.6)
```

For every trigonometric polynomial `q`,

```text
||q(U)p||_2=||Kq(U_d)xi||_2<=||q(U_d)xi||_2.            (2.7)
```

The spectral measure of `xi` for `U_d` is
`sigma_G^(*d)`.  Hence (2.7) is exactly

```text
sigma_p<=sigma_G^(*d).                                 (2.8)
```

No semisimplicity conclusion follows.  Root addition sends `K` to
`Kpi(g_j)` and then to zero.  Normal lamp multiplication produces
`K^*K`, pointwise products of the functions `KF`, or relative products of
the joining.  Equations (1.7) and (2.5) contain no homomorphism from the
first operation to the second.

## 3. Two simultaneous graph stages

The preceding distinction can be made exact at two scales.  Fix bounded
functions

```text
f_(a,b) in L^infinity(mu),       1<=a,b<=d,
h in L^infinity(mu).                                    (3.1)
```

Put

```text
M_(i,j)=integral h product_(a,b)
              U^(s_(i,a)+s_(j,b)) f_(a,b) dmu.          (3.2)
```

For rows and columns write

```text
R_a=f_(a,1) tensor ... tensor f_(a,d),
C_b=f_(1,b) tensor ... tensor f_(d,b),                  (3.3)
kappa(f_1,...,f_d)=K(f_1 tensor ... tensor f_d).         (3.4)
```

**Theorem 3.1 (graph-grid Fubini ledger).**  Along the joining subsequence
in (1.4), both iterated limits exist and

```text
lim_j lim_i M_(i,j)
 =integral h kappa(kappa(R_1),...,kappa(R_d)) dmu,       (3.5)

lim_i lim_j M_(i,j)
 =integral h kappa(kappa(C_1),...,kappa(C_d)) dmu.       (3.6)
```

Here the inner limit is the one written nearest `M_(i,j)`.  Thus (3.5)
means first `i`, then `j`.

**Proof.**  Pointwise commutativity of the powers gives the two exact
presentations

```text
product_(a,b)U^(s_(i,a)+s_(j,b))f_(a,b)
 =A_(s_i)( A_(s_j)R_1 tensor ... tensor A_(s_j)R_d )
 =A_(s_j)( A_(s_i)C_1 tensor ... tensor A_(s_i)C_d ).   (3.7)
```

Fix `j` and let `i` tend to infinity in the first presentation.  Formula
(1.6) gives

```text
lim_i M_(i,j)
 =<K^*h, A_(s_j)R_1 tensor ... tensor A_(s_j)R_d>.      (3.8)
```

For each fixed row `R_a`, (1.6) says
`A_(s_j)R_a -> K R_a` weakly in `L^2(mu)`.  Uniform
boundedness and density of pure tensors imply

```text
tensor_a A_(s_j)R_a -> tensor_a KR_a
```

weakly in `L^2(mu^d)`.  Letting `j` tend to infinity in (3.8) proves
(3.5).  The second presentation, with `i,j` interchanged, proves (3.6).
QED.

There is no assertion that (3.5) equals (3.6).  The scalar array (3.2)
contains `d^2` moving observables and the anchor `h`.  The WAP theorem at a
least failed order applies to correlations of order `d+1`, not to order
`d^2+1`.  If `h=1`, integral preservation makes both sides the uninformative
number

```text
product_(a,b) integral f_(a,b)dmu.                     (3.9)
```

It is precisely a nonconstant anchor that could see an interchange defect.

## 4. Three and arbitrarily many nested scales

Theorem 3.1 has an exact finite-depth extension.  For `q>=2`, choose a
bounded array

```text
(f_alpha)_(alpha in {1,...,d}^q)                       (4.1)
```

and define the `q`-scale graph cube

```text
M_(m_1,...,m_q)
 =integral h product_(alpha in [d]^q)
      U^(sum_(ell=1)^q s_(m_ell,alpha_ell)) f_alpha dmu. (4.2)
```

For an array of base functions and an axis `ell`, let `mathcal K_ell`
contract every fiber parallel to that axis by `kappa`; it replaces the `d`
entries of that fiber by

```text
kappa(z_1,...,z_d).                                     (4.3)
```

**Theorem 4.1 (all finite graph cubes).**  Let
`tau=(tau_1,...,tau_q)` be a permutation of the axes, where the limits are
taken first in `m_(tau_1)`, then in `m_(tau_2)`, and so on.  The nested
limit of (4.2) exists and equals

```text
integral h [mathcal K_(tau_1)(
              mathcal K_(tau_2)( ...
                 mathcal K_(tau_q)(f) ...)))] dmu.      (4.4)
```

The rightmost contraction is performed first; hence the algebraic axis
contractions occur in the reverse order of the nested limits.

**Proof.**  The case `q=2` is Theorem 3.1.  At the first limiting stage,
group (4.2) into `d` blocks translated by the corresponding entries of
`s_(m_(tau_1))` and use (1.6).  Pairing with `K^*` moves the remaining
blocks into different tensor coordinates endowed with the product measure
`mu^d`.  Weak convergence in every tensor coordinate therefore passes
through the next contraction.  Repeat.  At each step all functions are
uniformly bounded, so pure-tensor density justifies the passage from
cylinder tests to the displayed tensor.  This induction gives (4.4).
QED.

For `q=3`, (4.2) already has `d^3` moving leaves.  The identities are not
an asymptotic heuristic: every exponent in (4.2) and every order of limits
is explicit.  What is unavailable is a Fubini theorem equating (4.4) for
different `tau`.  Supplying all those equalities would say that `kappa` is
a bisymmetric/entropic `d`-ary operation.  Section 6 shows that even this
much stronger identity would not imply `p=0`.

## 5. The Bernoulli noisy-parity channel

Let `(Omega,mu,S)` be the fair Bernoulli sign shift and let `G(x)=x_0`.
For `rho in [-1,1]`, take the iid-in-time `r=d+1` fold self-joining whose
one-time law is

```text
P(H=h,X_1=x_1,...,X_d=x_d)
 =2^(-(d+1))(1+rho h product_a x_a).                    (5.1)
```

Every proper marginal is product.  Let

```text
K_rho F=E(F(X_1,...,X_d)|H).                            (5.2)
```

For a finite set `F subset Z`, write `chi_F(x)=product_(n in F)x_n`.
The Walsh characters form an orthonormal basis.  Directly from (5.1),

```text
K_rho(chi_(F_1) tensor ... tensor chi_(F_d))
 =rho^|F| chi_F,        if F_1=...=F_d=F,
 =0,                    otherwise.                     (5.3)
```

Consequently, with `xi=G^(tensor d)`,

```text
p=K_rho xi=rho G,
K_rho^*K_rho xi=rho^2 xi,
(K_rho^*K_rho)^k xi=rho^(2k)xi.                        (5.4)
```

Both `K_rho^*K_rho` and `K_rho K_rho^*` are positive self-adjoint
contractions.  Thus the strongest possible elementary semisimplicity is
present, and it preserves rather than kills the defect.

For `g in Z^d`, (5.3) also gives

```text
K_rho pi(g)xi
 =rho U^tG,             if g_1=...=g_d=t,
 =0,                    otherwise.                     (5.5)
```

Hence

```text
b(g)=<G,K_rho pi(g)xi>=rho 1_{g=0}.                    (5.6)
```

This is a global `B(Z^d)` coefficient, is in `C_0(Z^d)`, and has every
root tangent equal to zero.  Choose, for example,

```text
s_m=L_m(1,2,...,d),             L_m->infinity.           (5.7)
```

Every positive finite sum of the `s_m` is nondiagonal, so (5.5) kills all
second, third, and higher root-addition tangents exactly.  Meanwhile the
normal square in (5.4) is nonzero.

The spectral audit is equally sharp.  `sigma_G` is Haar measure on the
circle, so

```text
sigma_p=rho^2 Haar
       <=Haar=sigma_G^(*d).                             (5.8)
```

Thus convolution domination and a nonzero common spectral component are
fully compatible with (5.4)--(5.7).

## 6. All multiscale interchange identities survive parity

Let `kappa_rho` be (3.4) for `K_rho`.  Apply the two sides of the proposed
row/column interchange law to a Walsh matrix `(chi_(F_(a,b)))`.  A row
contraction can survive only if all sets in that row coincide; the final
contraction then survives only if the row values also coincide.  Therefore
either every one of the `d^2` sets `F_(a,b)` is the same set `F`, or both
sides are zero.  In the surviving case both sides equal

```text
rho^((d+1)|F|) chi_F.                                  (6.1)
```

By multilinearity and Walsh density,

```text
kappa_rho(kappa_rho(rows))
 =kappa_rho(kappa_rho(columns))                         (6.2)
```

on the full cylinder algebra.

The same computation audits every depth.  Contract a `d^q` Walsh cube in
any order.  It vanishes unless all leaf labels are one common finite set
`F`.  In that case it equals

```text
rho^(N_q |F|) chi_F,
N_q=1+d+...+d^(q-1)=(d^q-1)/(d-1).                     (6.3)
```

The answer is independent of the order of the axes and, more generally,
of the balanced `d`-ary parenthesization.  Thus adding equality of every
finite family of Fubini limits in Theorem 4.1 still does not contradict a
nonzero `p`.

This is the promised semisimplicity audit in its strongest form:

```text
all root tangents nil after one escape,
all positive normal powers nonzero,
all finite conditional contraction diagrams commute.  (6.4)
```

The operations in the first and second lines simply live in different
operator categories.

## 7. One stationary array realizing every normal nested limit

The preceding channel can be realized simultaneously at countably many
stages, not merely as one static joining.  At each time `n in Z`, sample a
fair sign `H_n`.  Conditional on `(H_n)`, and independently over
`m in N` and `n in Z`, sample

```text
(X_(m,1,n),...,X_(m,d,n))
```

with conditional law

```text
2^(-d)(1+rho H_n product_a x_a).                       (7.1)
```

Different time slices are iid, so the time shift of the entire countable
sign array is a Bernoulli automorphism and in particular mixes of all
orders.  For

```text
V_(m,g)=product_a X_(m,a,g_a)                           (7.2)
```

conditional independence and cylinder density give

```text
V_(m,g) -> p_g:=K_rho pi(g)xi            weak-star.     (7.3)
```

In particular `V_(m,0)->rho H_0`.  If `m_1,...,m_k` tend successively to
infinity through distinct rows, then for every fixed bounded cylinder
anchor `a` and fixed tangents `g_1,...,g_k`,

```text
lim_(m_1)...lim_(m_k)
 integral a product_(j=1)^k V_(m_j,g_j)
 =integral a product_(j=1)^k p_(g_j).                  (7.4)
```

Approximation extends (7.4) to every fixed `a in L^1`.  At zero tangents
this is exactly the normal hierarchy

```text
integral a p^k.                                         (7.5)
```

The same-row laws, the tangent cocycle, and the spectral ledger are
therefore present in one actual stationary probability model; its genuine
conditional operator is `K_rho`, so all conditional-tree compositions in
Section 6 are identities of that model's channel.  We do not claim that the
different row observables form literal commuting orbit grids.  This is
stronger than an isolated abstract self-joining and stronger than a sparse
scalar WAP marker.

Its deliberate missing property is precise: the signs `X_(m,a,0)` are
different stage observables.  They are not all powers of the one fixed sign
`H_0` under the time shift.  Recovering that fixed-observable provenance
from the limiting channel would already distinguish the Rokhlin problem
from this Bernoulli model.

## 8. Forcing one fixed orbit sign: the compact-factor obstruction

There is a useful sharp audit in the opposite direction.  It realizes the
rows by powers of one fixed sign, but the necessary compact factor makes
root addition survive.

Let `K=F_2^2` with Haar measure and let `A:K->K` be an automorphism of order
three which cyclically permutes the three nonzero characters.  Let
`(eta_n)` be iid signs of mean `alpha`, independent of `K`, and put

```text
T(x,eta)=(Ax,shift(eta)),
G(x,eta)=chi(x)eta_0,                                  (8.1)
```

where `chi` is any nonzero character of `K`.  Then `G` is a centered sign.
If `N` is not divisible by three, the characters

```text
chi,       chi o A^N,       chi o A^(2N)
```

are the three nonzero characters of `F_2^2`; their product is one and every
proper product is nontrivial.  Consequently

```text
integral G U^N G U^(2N)G=alpha^3,
integral U^aG U^bG=0
```

for the three distinct residues occurring in this triple.  Taking
`N_m->infinity` with `N_m=1 (mod 3)` gives fully separated bad triples made
entirely from powers of the one fixed sign `G`.

The obstruction is explicit:

```text
T has the finite compact factor (K,A),
U^(3k)chi=chi,
<chi,U^(3k)chi>=1.                                    (8.2)
```

Thus `T` is not mixing.  Moreover `N_i+N_j=2 (mod 3)`, so

```text
integral G U^(N_i+N_j)G U^(2N_i+2N_j)G=alpha^3.        (8.3)
```

The second root tangent fails exactly where the compact factor recurs.
All finite cocycle identities (1.3) and all pointwise graph-cube
presentations such as (3.7) are nevertheless exact, because the entries
really are powers of one `T`.  This model does not satisfy the
product-remote-marginal hypothesis used to pass from (3.7) to (3.5)--(3.6):
that failure is another manifestation of the same compact factor.

This phenomenon is not accidental in the exact algebraic sign model.  If
`chi_n=chi o A^n` and infinitely many finite sign relations

```text
product_(n in F_m)chi_n=1                              (8.4)
```

hold, then the annihilator of the cyclic vector `chi` is a nonzero ideal
of `F_2[u,u^(-1)]`.  This Laurent polynomial ring is a PID, so the
annihilator is generated by one nonzero polynomial `q`.  The cyclic module
`F_2[u,u^(-1)]/(q)` is finite-dimensional over `F_2`; hence `u` has finite
order on it.  The sign factor generated by the orbit of `chi` is therefore
finite and periodic.  After thinning the time tuples to fixed residues,
a fixed root translate returns any iterated sum to the original residue
configuration.  The translated two-step-null law must fail.

Thus the first natural one-orbit realization produces exactly the factor
which ordinary mixing forbids.  The raw simultaneous graph identities do
**not** forbid it: (8.1)--(8.3) satisfy every pointwise power/cube identity,
while the compact factor prevents the product-domain limiting calculus.
Conversely, the Bernoulli array in Section 7 has no nontrivial compact time
factor and its parity channel satisfies all limiting tangent and
interchange identities, but it loses one-orbit provenance.  Combining the
good halves of these two models is precisely the unresolved fixed-observable
mixing problem, not a consequence of the multiscale calculus proved here.

## 9. Exact frontier

The new rigorous information is:

1. the type-correct tangent cocycle (1.7), including the changing-domain
   warning at finite graph stages;
2. the all-depth simultaneous graph-cube formula (4.4);
3. the positive intertwiner and spectral identities (2.6)--(2.8);
4. an actual Bernoulli stationary sign array realizing every normal nested
   limit and every local tangent;
5. a noisy-parity channel satisfying all finite interchange identities
   while retaining a nonzero semisimple sector;
6. a one-fixed-orbit realization whose exactly computed finite compact
   factor is responsible for the failure of tangent annihilation.

The unavailable step cannot be stated as another finite cocycle,
associativity, positivity, normality, or spectral-domination identity: the
parity channel satisfies all of those.  It would have to retain, through
arbitrarily many simultaneous graph limits, that every stage copy is a
power of one **fixed** observable under a transformation with no compact
factor and with full twofold mixing.  No identity in Sections 1--8 recovers
that conjunction, and asserting that it forces `p=0` is exactly the
multiple-mixing claim at the least failed order.
