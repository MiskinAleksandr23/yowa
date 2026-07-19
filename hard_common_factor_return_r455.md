# R-455: rate-free hard common-factor returns and the certificate-load boundary

## 0. Scope and outcome

Let `r=s+1>=3`, let `T` be mixing through order `r-1`, and suppose that,
after normalizing one time to zero, the graph joinings

```text
Delta_m=(x,T^(a_1(m))x,...,T^(a_s(m))x)_*mu          (0.1)
```

converge to an invariant law `lambda` on `X^(s+1)` whose every proper
coordinate marginal is product.  This note isolates the attained hard
common-factor case: there are a nontrivial standard probability system
`(Z,nu,S)` and measurable maps

```text
d:X->Z,                 H:X^s->Z                       (0.2)
```

such that

```text
d(x_0)=H(x_1,...,x_s)                lambda-a.s.       (0.3)
d(Tx)=S d(x)                           mu-a.s.          (0.4)
```

The exact conclusions are as follows.

1. The remote decoder is an autonomous perfect secret on the product
   role system:

   ```text
   H(Ty_1,...,Ty_s)=S H(y_1,...,y_s)       mu^s-a.s., (0.5)
   H(Y) is independent of Y_J for every J proper.      (0.6)
   ```

   Hence every centered scalar secret `F=phi o H` belongs to the full
   Hoeffding tensor `L2_0(mu)^tensor s`.  Fixed rectangular approximants
   to `F` give strong physical decoders of `phi o d`; the exact measurable
   representative `H` is not evaluated on the singular finite graph laws.

2. There is a rate-free **product-base return theorem**.  If one can
   transport the physical decoder to an approximate identity on `mu^s`

   ```text
   H(T^(c_1(m))y_1,...,T^(c_s(m))y_s)
       approximately S^(b_m)H(y)                       (0.7)
   ```

   and some deviation `c_i(m)-b_m` escapes, then every nonconstant
   centered secret observable has limiting `L2` discrepancy

   ```text
   sqrt(2)||phi o H||_2,                               (0.8)
   ```

   not zero.  Thus (0.7) is impossible.  The remaining issue is exactly
   transfer from the moving singular graph base to the fixed product base.

3. A finite return circuit has a sharp certificate-load inequality.  If a
   local hard rule has error `epsilon_m`, and `C_m` translated copies of
   the rule logically force equality of a nonconstant symbol at two lags
   whose difference escapes, then

   ```text
   liminf_m C_m epsilon_m
      >=1-sum_z P(secret=z)^2.                         (0.9)
   ```

   Therefore a uniformly bounded Latin, Bezout, or parastrophic return
   closes the hard sector without a mixing rate.  An unbounded return
   closes it only with the genuinely quantitative input
   `C_m epsilon_m->0`.

4. The load cannot be suppressed by qualitative mixing.  There is an
   explicit triangular family of primitive finite-state mixing `Z`
   processes on globally-Sidon separated trinomials for which the parity
   error tends to zero, the minimum binomial certificate load tends to
   infinity, and every nontrivial pair coefficient tends to zero.  The
   product `C_m epsilon_m` tends to infinity.

5. Binary or Latin ideality cannot be imposed on a general hard factor.
   An explicit four-symbol, four-role proper-product law has a fair bit
   which is determined by the other three independent shares, but its
   decoder has neither a rank-one unit-phase factorization nor a Latin
   refinement.  Nevertheless every single sparse shape has an exact finite
   one-permutation realization, and an arbitrarily small reset makes its
   finite orbit diagram a factor of an invertible mixing Markov shift.

Consequently the hard branch would be closed by either a bounded-load
product-base return or an origin theorem forcing a rolewise Latin/phase
quotient.  Neither conclusion follows from hard recovery, one-shape cyclic
origin, strong `L2` substitution, or qualitative mixing alone.

---

## 1. A hard cluster gives an autonomous private product decoder

The limit `lambda` is invariant under `T^(times(s+1))`.  Indeed every
`Delta_m` is invariant under the diagonal action and invariance is closed
in the joining topology.

### Proposition 1.1 (autonomy and coalition privacy)

Under (0.2)--(0.4), equations (0.5)--(0.6) hold.  More explicitly, if
`Y_1,...,Y_s` are independent with law `mu`, then for every proper
`J subsetneq {1,...,s}`,

```text
Law(H(Y),Y_J)=nu tensor mu^J.                          (1.1)
```

If `phi in L2(nu)` is centered, then

```text
F=phi o H in tensor_(i=1)^s L2_0(mu).                 (1.2)
```

#### Proof

Apply the diagonal action to (0.3).  Invariance of `lambda` and (0.4)
give

```text
H(Tx_1,...,Tx_s)=d(Tx_0)=S d(x_0)=S H(x_1,...,x_s)   (1.3)
```

for `lambda`-almost every tuple.  The remote marginal of `lambda` is
`mu^s`, so (1.3) is (0.5) on the product space.

For proper `J`, the marginal on `{0} union J` is product because it omits
at least one of the `s+1` roles.  Hence `d(X_0)` is independent of `X_J`
under `lambda`.  Replacing `d(X_0)` by `H(X_1,...,X_s)` using (0.3), and
again using the product remote marginal, proves (1.1).

For centered `phi`, (1.1) says

```text
E(F|Y_J)=0                    for every proper J.      (1.4)
```

The product-space Hoeffding decomposition now places `F` in its unique
full tensor sector, proving (1.2).  QED.

### Proposition 1.2 (representative-safe strong physical decoders)

Let `phi in L-infinity(nu)`.  For every `eta>0` there is a bounded step
function `P_eta` which is a finite linear combination of product
rectangles on `X^s` and satisfies

```text
||P_eta-phi o H||_(L2(mu^s))<eta.                     (1.5)
```

For this fixed `P_eta`,

```text
limsup_m ||P_eta(T^(a_1(m))x,...,T^(a_s(m))x)
                 -phi(d(x))||_2 <=eta.                (1.6)
```

Consequently a slow diagonal produces rectangular physical statistics
`P_j` such that

```text
P_j(T^(a_1(m_j))x,...,T^(a_s(m_j))x)
        ->phi(d(x))                         strongly in L2.  (1.7)
```

#### Proof

Take `P_eta` to be a bounded conditional expectation of `phi o H` on a
finite product partition.  The square in (1.6) expands into the anchor
norm, the remote norm, and one anchor--remote cross term.  Every term is a
finite linear combination of joining rectangle integrals.  Thus convergence
`Delta_m->lambda` gives

```text
lim_m ||P_eta(T^(a_i(m))x)-phi(d(x))||_2^2
 =||P_eta(Y)-phi(d(X_0))||_(L2(lambda))^2
 =||P_eta-phi o H||_(L2(mu^s))^2.                    (1.8)
```

The second equality uses (0.3) and the product remote marginal.  Choose
`eta_j->0` and then `m_j` beyond the threshold for the fixed
`P_(eta_j)`.  QED.

This is the legitimate strong-decoder statement of R-124/R-130.  It does
not evaluate an arbitrary `mu^s` representative of `H` on a graph-null
carrier.  If the decoder is already a fixed finite rectangular function,
then one may take it directly and obtain an ordinary rule error tending to
zero along the whole selected sequence.

---

## 2. The product-base moving-return theorem

Let `U` denote the Koopman operator of `T`.  For an integer vector
`q=(q_1,...,q_s)`, put

```text
V_q=U^(q_1) tensor ... tensor U^(q_s)                 (2.1)
```

on `L2(mu^s)`.

### Theorem 2.1 (one escaping role kills a private return)

Let `F in tensor_i L2_0(mu)` be nonzero.  Suppose that, after passing to a
subsequence, one coordinate `i_0` satisfies

```text
|q_(i_0)(m)|->infinity.                               (2.2)
```

The other coordinates may be arbitrary.  Then

```text
<F,V_(q(m))F>->0,
||V_(q(m))F-F||_2^2->2||F||_2^2.                     (2.3)
```

#### Proof

First let

```text
F=sum_(alpha=1)^M product_i f_(alpha,i),
f_(alpha,i) in L2_0(mu).                              (2.4)
```

Then

```text
<F,V_qF>
 =sum_(alpha,beta) product_i
    <f_(alpha,i),U^(q_i)f_(beta,i)>.                  (2.5)
```

The `i_0` factor tends to zero by twofold mixing, while every other factor
is bounded by Cauchy--Schwarz.  Hence the finite sum tends to zero.  Finite
sums of simple tensors are dense in the Hilbert tensor product and all
`V_q` are unitary, so a uniform approximation proves the first assertion
for general `F`.  The second follows from unitarity and polarization.  QED.

### Corollary 2.2 (forbidden nonscalar secret transport)

Let `H` be the private autonomous decoder from Proposition 1.1, let
`phi in L2_0(nu)` be nonzero, and let integer vectors `c(m)` and integers
`b_m` satisfy, for some fixed role after thinning,

```text
|c_i(m)-b_m|->infinity.                               (2.6)
```

Then

```text
||phi(H(T^(c_1(m))Y_1,...,T^(c_s(m))Y_s))
      -phi(S^(b_m)H(Y))||_2
       ->sqrt(2)||phi||_2.                            (2.7)
```

In particular the left side cannot tend to zero.

#### Proof

By autonomy,

```text
phi(S^(b_m)H(Y))
 =phi(H(T^(b_m)Y_1,...,T^(b_m)Y_s)).                 (2.8)
```

Make the common product-measure change of variables `Y_i->T^(-b_m)Y_i`.
The squared norm in (2.7) becomes

```text
||V_(c(m)-b_m 1)F-F||_2^2,
F=phi o H.                                            (2.9)
```

Proposition 1.1 puts `F` in the full centered tensor, and Theorem 2.1
applies.  QED.

The conclusion is stronger than the fixed-power rigidity statement: an
approximate return is already impossible when just one role deviation
escapes.  It is also precisely typed.  The identity must hold under the
fixed product law `mu^s`.  At finite graph stages two row decoders are
compared under the singular moving base

```text
(x,T^(a_1(m))x,...,T^(a_s(m))x)_*mu,                 (2.10)
```

and (2.7) cannot be applied until that base has been transferred to
`mu^s`.

---

## 3. Exact finite return-circuit inequality

Let `B` be a finite alphabet, let `xi:X->B`, and for each `m` let a local
constraint on a finite shape be written as

```text
C_(m,t)(z)=1,                                         (3.1)
```

where `C_(m,t)` is the translate by `t` of `C_(m,0)`.  By stationarity the
failure probability

```text
epsilon_m=P(C_(m,t)(xi o T^n:n in Z)=0)              (3.2)
```

does not depend on `t`.

A certificate of load `C_m` consists of translations
`t_(m,1),...,t_(m,C_m)`, two endpoints `u_m,v_m`, and a finite-valued map
`q:B->A` such that the pointwise logical implication

```text
C_(m,t_(m,j))(z)=1 for every j
       => q(z_(u_m))=q(z_(v_m))                       (3.3)
```

holds for every deterministic name `z in B^Z`.

### Theorem 3.1 (certificate load times local error)

If `|u_m-v_m|->infinity`, then

```text
liminf_m C_m epsilon_m
 >=kappa_q:=1-sum_(a in A)P(q(xi)=a)^2.              (3.4)
```

If `q(xi)` is nonconstant, then `kappa_q>0`.

#### Proof

If the endpoint values differ, at least one of the `C_m` premises in
(3.3) fails.  The union bound and stationarity give

```text
P(q(xi o T^(u_m))!=q(xi o T^(v_m)))
 <=C_m epsilon_m.                                    (3.5)
```

Twofold mixing makes the endpoint pair converge to two independent copies
of `q(xi)`.  The left side therefore tends to `kappa_q`, proving (3.4).
QED.

For several rule types with occurrence counts `C_(m,j)` and errors
`epsilon_(m,j)`, the same proof gives

```text
kappa_q<=liminf_m sum_j C_(m,j)epsilon_(m,j).         (3.6)
```

There is an `L2` version.  If a chain of `C_m` substitutions through
contractions gives

```text
||U^(u_m)f-U^(v_m)f||_2<=C_m delta_m                 (3.7)
```

for a fixed centered nonzero `f`, then mixing gives

```text
liminf_m C_m delta_m>=sqrt(2)||f||_2.                (3.8)
```

Thus exact `L2` substitution does not remove the load; it replaces a union
bound by a telescoping bound.

### 3.1 Latin and Bezout circuits

For a finite Latin recurrence of span `L`, the length-`L` state update is a
permutation `Phi`.  If `Phi^D=Id`, the `D` translated recurrence equations
force `z_D=z_0`.  Theorem 3.1 gives

```text
D epsilon+delta_D>=1-1/|B|,                           (3.9)
```

where `delta_D` is the total-variation error of the lag-`D` pair from the
uniform product.  This is R-444's Latin return inequality.

For a binary parity row polynomial `P`, a certificate

```text
1+u^D=A(u)P(u)                                        (3.10)
```

uses `C=wt(A)` translated checks and forces endpoint equality.  Hence

```text
C epsilon+delta_D>=1/2.                               (3.11)
```

A bounded parastrophic circuit is just another bounded list of premises in
(3.3), and is therefore genuinely rate-free.  A period, Bezout quotient,
or decoder-return word whose load grows with the row is not rate-free:
qualitative mixing controls `delta_D` but gives no relation between
`epsilon_m` and `C_m`.

---

## 4. A globally-Sidon near-hard triangular stress

This section shows that the factor `C_m` in Theorem 3.1 is indispensable
even when every approximating system is a primitive finite-state mixing
`Z`-system.

Choose

```text
k_j=3^j,              N_j=2^(k_j),
P_j=1+u^(N_j)+u^(N_j^2),                              (4.1)
C_j=3^(k_j)-1,
D_j=N_j(N_j^2-1),
rho_j=1-C_j^(-1/2).                                  (4.2)
```

Let iid innovation bits `e_t` have sign mean
`E(-1)^(e_t)=rho_j`, and take the stationary solution of

```text
x_(t+N_j^2)=x_t+x_(t+N_j)+e_t             in F_2.    (4.3)
```

As proved in R-433, the length-`N_j^2` companion chain is primitive and
the two-sided stationary shift is mixing of all orders.  For
`X_t=(-1)^(x_t)`,

```text
X_t X_(t+N_j) X_(t+N_j^2)=(-1)^(e_t).                (4.4)
```

Thus the error from the hard even-parity secret is

```text
epsilon_j=(1-rho_j)/2=1/(2sqrt(C_j))->0.              (4.5)
```

The exact minimum binomial quotient theorem of R-433 gives

```text
P_j | 1+u^d  iff D_j | d,
wt((1+u^(tD_j))/P_j)=tC_j.                            (4.6)
```

The complete pair ledger is

```text
E X_0X_d=0                         if D_j does not divide d,
E X_0X_(tD_j)=rho_j^(tC_j)         if t>=1.           (4.7)
```

Consequently

```text
sup_(d!=0)|E X_0X_d|
 =rho_j^C_j<=(exp(-C_j^(-1/2)))^C_j
 <=exp(-sqrt(C_j))->0,                                (4.8)

C_j epsilon_j=sqrt(C_j)/2->infinity.                 (4.9)
```

The shapes

```text
F_j={0,2^(k_j),2^(2k_j)}                              (4.10)
```

are globally Sidon across `j`.  Indeed their positive differences have
the three forms

```text
2^k,             2^(2k),             2^k(2^k-1).     (4.11)
```

The last has odd part greater than one, distinguishing it from the first
two.  Equality among the pure powers would require an equality between
elements of `{3^j,2*3^j}`; these sets are disjoint across `j`.  Equality
of two last terms forces equality of their 2-adic valuations and hence of
`j`.  Thus every nonzero oriented difference determines the row and the
ordered pair.  Any two distinct translates of all the `F_j` meet in at
most one point, exactly as in the R-163 globally-Sidon test.

This is a triangular family: the transformation changes with `j`.  It is
not a counterexample to multiple mixing.  It proves that no local
inequality uniform over all mixing systems, no one-shape return theorem,
and no qualitative use of pair mixing can replace the product
`C_j epsilon_j`.  A proof for one fixed `T` must use compatibility between
different scales of that same source.

---

## 5. A four-symbol hard secret with no Latin or phase quotient

The following stress excludes an implicit binary-XOR assumption.  Let
`B={0,1,2,3}` with the uniform law.  For independent uniform `U,V,W in B`,
define `f(U,V,W) in F_2` by the table

```text
             V=0    V=1    V=2    V=3
U=0          {0,2}  {1,3}  {2,3}  {0,1}
U=1          {2,3}  {0,2}  {0,1}  {1,3}
U=2          {0,1}  {1,3}  {0,2}  {2,3}
U=3          {1,3}  {0,2}  {1,3}  {0,2},             (5.1)
```

where the displayed set is the set of `W` values for which `f=1`.
Every axis-parallel line has two zeros and two ones.  R-133 proves, by the
explicit six-row certificate recorded there, that the `1`-support contains
no Latin square and that `f` has no ternary Latin refinement on the same
four-symbol shares.

Fix a balanced map `pi:B->F_2`, identify `B` with `F_2^2` so that `pi` is
the first coordinate, take an independent fair bit `R`, and define `X_0`
by

```text
X_0=(f(U,V,W),R) in F_2^2 identified with B.          (5.2)
```

Let `lambda_f` be the law of `(U,V,W,X_0)`.

### Proposition 5.1 (private hard factor, no rank-one phase)

1. Every proper coordinate marginal of `lambda_f` is the uniform product.
2. The fair bit `pi(X_0)` is determined by the other three independent
   shares:

   ```text
   pi(X_0)=f(U,V,W).                                  (5.3)
   ```

3. The sign `(-1)^f` cannot be written

   ```text
   c g_1(U)g_2(V)g_3(W),          |g_i|=1.            (5.4)
   ```

4. There is no four-symbol ternary Latin map `G` and balanced
   `pi_0:B->F_2` with `f=pi_0 o G`.

#### Proof

The remote shares are product.  If a proper marginal contains `X_0`, at
least one of `U,V,W` is omitted.  Conditional on the retained shares, line
balance in the omitted coordinate makes `f` fair; the pad `R` is also fair
and independent.  This proves items 1--2.

Suppose (5.4) holds.  Fix base values in the other variables.  The ratio
of two values of any one `g_i` is a ratio of two signs `(-1)^f`, hence is
in `{+-1}`.  After absorbing three constant phases, every `g_i` is a sign.
Privacy of `f` from the other two shares forces each such sign to have mean
zero.  Thus (5.4) would express `f` as the xor of three balanced unary bits
and a constant.  This is the binary rolewise Latin quotient excluded by
R-133.  Item 4 is exactly R-133 Proposition 3.1.  QED.

### Proposition 5.2 (finite cyclic and mixing finite-diagram origin)

Let

```text
0=f_0<f_1<f_2<f_3=L                                  (5.5)
```

be any four-site shape, with `X_0` assigned to the last site.  There is a
finite uniform probability-preserving permutation `R_F` and a
four-symbol observable whose exact empirical `F`-law is `lambda_f`.

Moreover, for every `eta>0` there is an invertible mixing finite-state
Markov shift whose `F`-law is within total variation `eta L` of
`lambda_f`.  More generally every orbit diagram contained in an interval
of diameter `M` is within `eta M` of the corresponding permutation
diagram.

#### Proof

The output kernel is

```text
K(x_0|u,v,w)=1/2 1_(pi(x_0)=f(u,v,w)).                (5.6)
```

It is stochastic in `x_0`.  Fixing `v,w,x_0` and summing over `u` gives
one because the `u`-line of `f` has two occurrences of each bit.  Thus it
is bistochastic between the oldest input and the output.  R-444
Proposition 2.1 supplies a rational balanced interval extension, and its
Euler decomposition gives the asserted finite uniform permutation.

Let `Omega` be its finite state space, let `R_F` also denote the
permutation, and use the stationary Markov transition

```text
P_eta=(1-eta)R_F+eta Pi,                              (5.7)
```

where `Pi` resets to a uniform state.  The chain is irreducible and
aperiodic; its two-sided shift is invertible and mixing of all orders.  A
stationary path agrees with the permutation path throughout an interval of
length `M` unless at least one reset occurs.  This event has probability at
most

```text
1-(1-eta)^M<=eta M.                                  (5.8)
```

Coupling proves the two total-variation bounds.  QED.

Thus exact hard recovery, proper-product privacy, a finite one-generator
Monge origin, and arbitrarily accurate mixing finite-diagram models do not
force a phase product or Latin quotient.  The missing information must be
coherent across infinitely many separated shapes of one fixed
transformation.

---

## 6. Relation to posterior decoder returns

Conditional replicas can turn a soft one-row statistic into an almost
deterministic coalition decision, but their physical support and tensor
rank grow with the replica number.  R-452 Lemma 2.1 first chooses centered
one-role contractions `g_i` for which

```text
h(y)=product_i g_i(y_i),       q(x)=E(h(Y)|X=x)       (6.1)
```

is nonconstant.  At one fixed regular threshold `t`, put

```text
D_K=1_(K^(-1)sum_(a=1)^K h(Y^a)>t).                  (6.2)
```

R-452 Theorem 2.2 proves, for all large `K`,

```text
P(D_K!=1_(q>t))
 <=2C_t sqrt(log K/K)+2K^(-2).                        (6.3)
```

Corollary 2.3 realizes every fixed `K` by the same `T` at `1+Ks`
pairwise-separated physical times and then takes a legal diagonal in `K`.
Thus the decoder error really tends to zero, but its physical support also
grows with `K`.

The loss is not merely an artifact of Hoeffding's bound.  In R-452's
continuous noisy-parity model, the Bayes-optimal decoder is majority and
has error

```text
1/(16a sqrt K)<=e_K<=sqrt(pi/2)/(a sqrt K)            (6.4)
```

for large odd `K`.  Under the independent-role law the same majority is an
exact private secret, but R-452 Proposition 6.1 gives Schmidt rank exactly
`2^(K-1)` across every one-role/complement flattening.  The natural Latin
refinement is the whole `2^K`-valued syndrome vector; its probability of
matching any anchor-determined codeword is at most `((1+a)/2)^K`.  Hardening
occurs only after the noninvertible majority quotient.

Finally, R-452 Proposition 4.2 gives `D_K>=L_K>=Ks` for every Latin return
retaining the physical star support.  Combining this with (6.4) yields

```text
D_Ke_K>=(s/(16a))sqrt K.                              (6.5)
```

Consequently posterior accuracy cannot be chosen after a return certificate
whose load is itself determined by the growing physical decoder.  Theorem
3.1 is the precise scalar form of that order-of-choice obstruction.

---

## 7. Exact frontier and audit

### Strongest rigorous closing lemma

Corollary 2.2 completely excludes any hard common factor for which one-T
origin supplies a nonscalar product-base return, even approximately, with
one escaping role deviation.  Theorem 3.1 converts every explicit finite
Latin, Bezout, or parastrophic return into the sharp load condition needed
to produce such a contradiction.

### Exact unresolved origin statement

The physical cross-row identity compares two decoders under a moving graph
base.  A closing theorem would have to produce at least one of:

1. a bounded-load circuit whose endpoint is a nonconstant fixed secret at
   two escaping times;
2. a product-base transport of the form forbidden by Corollary 2.2; or
3. a rolewise phase/Latin quotient to which R-105 or R-128 applies.

Globally-Sidon shapes block literal two-anchor overlap.  The triangular
recurrence proves that an unbounded certificate cannot be used without a
rate.  The four-symbol tensor proves that a general private hard secret
need not have a phase or Latin quotient.  Thus none of the three statements
is a consequence of the abstract hard joining or of one finite cyclic
model.

### Quantifier and convergence audit

1. The exact measurable decoder `H` is used only under `mu^s` and
   `lambda`.  Finite graph laws see only fixed rectangular approximants as
   in Proposition 1.2.
2. Theorem 2.1 uses only twofold mixing of fixed centered tensor factors.
   One coordinate exponent is thinned to escape; the other exponents may
   move arbitrarily.
3. In Theorem 3.1 the whole certificate is fixed at stage `m` before the
   union bound.  The conclusion records its full occurrence count; no
   certificate is called bounded merely because its symbolic description
   is short.
4. The globally-Sidon processes in Section 4 and the reset chains in
   Section 5 vary with the marked shape.  They are finite-diagram stress
   models, not a counterexample for one fixed transformation.
5. Negative and interlaced times are harmless: common translation
   normalizes a certificate, and every endpoint assertion depends only on
   the absolute escaping gap.

**Status.**  The hard common-factor branch is reduced to a sharply typed
origin problem rather than to a vague decoder assertion.  A nonscalar
product-base return is impossible, bounded return circuits are sufficient,
and unbounded circuits pay the exact load times error.  The globally-Sidon
and four-symbol models show why neither rate-free load control nor Latin
factorization may be assumed.  No unrestricted multiple-mixing conclusion
is asserted.
