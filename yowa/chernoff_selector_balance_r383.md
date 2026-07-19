# R-383: Chernoff hardening, equality selectors, and the physical-arity floor

## 0. Verdict

Let `r>=3` be the least failed mixing order and put `s=r-1`.  Disintegrate
the corresponding proper-product joining as

```text
lambda(dx,dy)=mu(dx) kappa_x(dy),       y in X^s.          (0.1)
```

The response kernel really can be hardened exponentially.  There are a
coalition event `A`, numbers `a<b`, and positive-measure center sets

```text
C_0={x:kappa_x(A)<=a},    C_1={x:kappa_x(A)>=b}            (0.2)
```

such that the threshold decoder from `N` conditionally iid R-235 arms,

```text
H_N=1_{N^(-1) sum_(q<=N) 1_A(Y^q) >= (a+b)/2},            (0.3)
```

has both class errors at most

```text
e_N=exp[-N(b-a)^2/2].                                    (0.4)
```

On the experiment conditioned on `C_0 union C_1`, this is an honest binary
secret with `L1` error and squared `L2` error at most `e_N`.  On the original
space the fixed centered contrast

```text
F=c_0 1_(C_1)-c_1 1_(C_0),       c_j=mu(C_j),             (0.5)
```

satisfies

```text
int F E(H_N|X) dmu >=c_0c_1(1-2e_N).                      (0.6)
```

Thus response amplification is not the missing estimate.

It gives no lower-order correlation.  After tensor/ANOVA expansion, a term
paired with centered `F` can be nonzero only if at least one arm uses all
`s` remote roles.  At a fixed physical R-235 star, if its arm-coordinate
supports are `J_q subset [s]`, its exact number of distinct sites is

```text
1+sum_q |J_q|.                                            (0.7)
```

A nonzero term has some `J_q=[s]`; hence (0.7) is at least `1+s=r`.
Equality of arm/Fourier labels does not identify different physical roles,
and a common translation or rerooting preserves cardinality.  If the center
cancels, one centered full-arm response has mean zero, so the first possibly
nonzero term uses two full arms and has `2s>s` sites.  This is the decisive
physical-arity floor.

There is a secondary exponent trap.  The polynomial equality mass
`N^(1-s)` belongs only to a selector choosing one common arm in all remote
roles; it recovers a linear average of `r`-site terms.  A nonlinear threshold
uses Fourier labels `S subset [N]`.  Its exact equality projector has optimal
factorized Hilbert cost

```text
Q_s(h)= (sum_S |hat h(S)|^(2/s))^(s/2).                    (0.8)
```

For odd majority,

```text
Q_s(Maj_N)=2^((s-1)N/2+o(N)).                             (0.9)
```

The Walsh `l1` mass is `2^(N/2+o(N))`.  For exact noisy parity of strength
`rho`, the Bayes error exponent is

```text
I(rho)=-(1/2)log(1-rho^2),                                (0.10)
```

so the comparison `e_N=o(Q_s^(-1))` holds only if

```text
rho^2>1-2^(-(s-1)).                                       (0.11)
```

It fails for arbitrarily weak nonzero responses.  Exact phases remove all
subset-label hybrids, but every matched monomial still has
`1+s|S|>=r` sites.  Without exact phases, Chernoff accuracy under one star
does not bound unmatched two-star or wrong-row hybrids.  The polynomial
selector retains the original order; the full decoder has exponential
selector cost and also retains the original order.  No descent results.

---

## 1. A separated finite secret in every nonconstant kernel

Choose a countable algebra `mathcal A` determining probability measures on
`X^s`.  If `x |-> kappa_x(A)` were almost surely constant for every
`A in mathcal A`, the constants would equal the `mu^s` marginals of the
kernel barycenter.  Countability and the monotone-class theorem would give
`kappa_x=mu^s` almost surely, making (0.1) product.  Thus some `A` has

```text
q(x)=kappa_x(A) in [0,1]                                  (1.1)
```

nonconstant.  Two distinct points of its essential range give `a<b` with

```text
c_0=mu(q<=a)>0,       c_1=mu(q>=b)>0.                     (1.2)
```

This proves the required positive-measure continuum quantization without
assuming atoms or a global gap in the whole kernel range.

Under the depth-`N` star law

```text
Law(X,Y^1,...,Y^N)=mu(dx) product_(q=1)^N kappa_x(dy^q),   (1.3)
```

the variables `Z_q=1_A(Y^q)` are conditionally iid
`Bernoulli(q(X))`.  With `Delta=b-a` and `tau=(a+b)/2`, Hoeffding gives

```text
P(H_N=1|X=x)<=exp(-N Delta^2/2),       x in C_0,
P(H_N=0|X=x)<=exp(-N Delta^2/2),       x in C_1.           (1.4)
```

On `C=C_0 union C_1`, let `S=1_(C_1)`.  Since `H_N,S` are binary,

```text
E_C |H_N-S|=||H_N-S||_(L2(C))^2<=e_N,
||H_N-S||_(L2(C))<=e_N^(1/2).                             (1.5)
```

The fixed function (0.5) is centered, bounded by one, and

```text
||F||_2^2=c_0c_1(c_0+c_1)>0.                              (1.6)
```

Using (1.4) gives (0.6).  This conditional two-set secret is the strongest
uniform statement available for an arbitrary continuum: a global finite
partition need not have a margin at every boundary.

For a bounded finite-output score `W in [L,U]` with conditional mean at
most `a` on `C_0` and at least `b` on `C_1`, the same proof yields

```text
e_N<=exp[-N(b-a)^2/(2(U-L)^2)].                           (1.7)
```

On a finite hidden factor, a full-column-rank channel and its `s`-fold
tensor are injective on signed measures.  Hence a nonconstant response
survives and some output event/score gives (1.7), as in R-272.  A channel
which erases the selected response is not being declared decodable.

---

## 2. Honest physical realization and legal limits

Normalize each row by its central entry,

```text
t_(m,0)=0,       t_(m,i)=p_i(m)-p_0(m),   1<=i<=s.         (2.1)
```

The entries may be negative or interlaced.  After `N` is fixed, R-235's
finite diagonalization chooses scales `m_1,...,m_N` in the licensed nested
order so that all sites

```text
0, t_(m_q,i),        1<=q<=N, 1<=i<=s                    (2.2)
```

are distinct and as far apart as prescribed, and their joint law is as
close to (1.3) as prescribed.  A finite-rectangle approximation to `A`
is fixed before these graph limits.  Thus for every fixed `N,delta` one can
realize a bounded physical decoder `H_N^phys` with

```text
|int F H_N^phys dmu-int F H_N d(lambda_star,N)|<delta.    (2.3)
```

Even if a Fourier expansion has enormous coefficient mass, one may choose
`delta_N<<Q_s(H_N)^(-1)` because `N` is already fixed.  The legal order is

```text
N fixed -> observable approximation -> nested graph scales
        -> one finite physical star -> N to infinity.                    (2.4)
```

This gives physical correlations bounded away from zero, but the decoder
uses `sN+1` sites and changes with `N`.  No uniform mixing rate or reversed
limit is supplied.

---

## 3. The exact ANOVA arity ledger

Let `phi in L2(mu^s)` and write its Hoeffding decomposition

```text
phi(y)=sum_(J subset [s]) phi_J(y_J).                      (3.1)
```

Proper-product disintegration says

```text
(pi_J)_*kappa_x=mu^J       (J subsetneq [s]),              (3.2)
```

so every nonempty proper component has zero conditional response and the
empty component is constant.  In particular,

```text
q(x)-mu^s(A)=int (1_A)_[s] d kappa_x.                     (3.3)
```

All nonconstant response is in the full remote component.

Expand a bounded function of the `N` arms into finite tensor terms.  After
combining factors in the same arm, a term paired with `F` has form

```text
F(X) product_(q=1)^N phi_(q,J_q)(Y^q_(J_q)).              (3.4)
```

Conditional independence and (3.2) show that if every `J_q` is proper,
the conditional expectation of the remote product is constant in `X`.
Since `int F=0`, the term integrates to zero.  Therefore

```text
nonzero F-correlation => J_q=[s] for some q.               (3.5)
```

At a physical star satisfying (2.2), its exact site set and arity are

```text
{0} union {(q,i):i in J_q},
arity=1+sum_q |J_q|>=1+s=r.                               (3.6)
```

An equality selector may identify arm labels used in different roles; it
cannot identify role `i` at `t_(m_q,i)` with role `j` at the distinct time
`t_(m_q,j)`.  Canonical collection of repeated factors merely changes the
sets `J_q`; (3.5) applies afterward.  Common translation and rerooting are
bijections of the physical site set.  Thus (3.6) is after every permitted
label matching, not before it.

Center cancellation also fails.  Center a full-arm top component `psi` and
put `g(x)=int psi d kappa_x`, so `int g=0`.  One center-free full arm has
mean zero; the first potentially nonzero center-free moment uses two full
arms and at least

```text
2s>s=r-1                                                   (3.7)
```

sites.  Squaring an identical sign term can give a constant, but no defect.
For two bouquets rooted at different cells on one common line, homogeneous
parity can cancel the common roles to the two endpoint signs; their gap
escapes and twofold mixing kills that coefficient.  A general arm test
either has this lower-order vanishing or retains the full `r`-site line.

Finally, grouping the `N` occurrences of each role into one coordinate of
`T^(times N)` is legal only if

```text
t_(m_q,i)=b_q+n_i        for every q,i.                   (3.8)
```

This is R-272's additive rank-one exponent table.  R-235 gives separation,
not (3.8), and weak convergence of the source graph cannot be used uniformly
against the simultaneously moving role functions.  The superlacunary stress

```text
t_(m,i)=epsilon_i 2^(2^((s+1)m+i)),    epsilon_i in {+-1}, (3.9)
```

has no accidental finite collisions and violates (3.8) already for two
columns, because `t_(m,i)-t_(m,j)` changes magnitude with `m`.  It shows
that even signed superlacunary separation contains no hidden row-shape
provenance.  It is a shape stress, not a claimed bad row of one system.

---

## 4. Polynomial arm diagonals and exponential subset diagonals

Give every remote role an independent uniform arm label in `[N]` and use
the R-259 phase/Rademacher circuit to force all `s` labels equal.  The raw
matched mass and selected expression are

```text
w_(N,s)=sum_(q=1)^N(1/N)^s=N^(1-s),                       (4.1)

N^(-s)sum_q product_(i=1)^s u_(q,i)
 =N^(1-s)[N^(-1)sum_q product_i u_(q,i)].                 (4.2)
```

This is only a linear average of single full arms.  Pairing each summand
with `F` leaves exactly `r` sites.  Thresholding after the phase average is
not phase-averaging the threshold: the nonlinear operation does not commute
with the auxiliary expectation.  A redundant center label gives the still
smaller original R-259 mass `N^(1-r)` and changes no arity.

For a binary decoder write

```text
h(z)=sum_(S subset [N])a_S z_S,       z_S=product_(q in S)z_q. (4.3)
```

If `z_q=product_(i=1)^s u_(q,i)`, then

```text
z_S=product_(i=1)^s u_(i,S),
u_(i,S)=product_(q in S)u_(q,i).                           (4.4)
```

Let exact masks satisfy

```text
E_omega product_(i=1)^s chi_i(S_i,omega)=1_(S_1=...=S_s). (4.5)
```

Factor `a_S=product_i b_(i,S)` and put

```text
R_i(omega)=sum_S b_(i,S)chi_i(S,omega)u_(i,S).             (4.6)
```

Before phase averaging the full matched/hybrid expansion is

```text
product_i R_i
 =sum_(S_1,...,S_s)[product_i b_(i,S_i)chi_i(S_i)]
                    product_i u_(i,S_i).                  (4.7)
```

Matched terms have `S_1=...=S_s=S`, coefficient `a_S`, and physical arity
`1+s|S|` with `F`.  Hybrids have arity `1+sum_i|S_i|` before repeated signs
are collected.  Exact phases kill them.  Without phases, R-235 supplies no
joint law for the rerooted, same-index, or two-bouquet hybrids; Chernoff
error for one star is not a bound on those physical correlations.

R-259's equality identity forces rolewise mask orthogonality.  The smallest
possible product of phase-averaged Hilbert norms is exactly

```text
Q_s(a):=inf_(a_S=product_i b_(i,S))
          product_i(sum_S|b_(i,S)|^2)^(1/2)
       =(sum_S|a_S|^(2/s))^(s/2).                         (4.8)
```

Generalized Holder proves the lower bound; equal `s`-th roots attain it.
A normalized exact subset selector therefore retains coefficient
`Q_s(a)^(-1)`.  A uniform selector on `M` labels has raw mass `M^(1-s)`;
(4.8) is the optimal weighted improvement.  Parseval gives, for a sign
decoder on `N` bits,

```text
sum_S a_S^2=1,      Q_s(a)<=2^(N(s-1)/2).                 (4.9)
```

The false polynomial step is that the `N`-arm diagonal (4.1) also selects
an arbitrary `N`-arm threshold.  The threshold's labels are subsets, not
arms.

---

## 5. Exact noisy-parity majority ledger

Take the canonical full-support noisy-parity line

```text
P(x_0,...,x_s)=2^(-r)(1+rho product_(i=0)^s x_i),
0<|rho|<1.                                                (5.1)
```

With `X=x_0` and `Z_q=product_(i=1)^sX_i^q`, for `rho>0`,

```text
P(Z_q=z|X=x)=(1+rho xz)/2                                 (5.2)
```

independently over arms; a sign change handles negative `rho`.  For odd
`N=2m+1`, the Bayes decoder is `M_N(z)=sgn(sum_qz_q)`.  If
`p=(1+rho)/2`,

```text
epsilon_N(rho)=sum_(j=0)^m C(N,j)p^j(1-p)^(N-j),
E[X M_N(Z)]=1-2epsilon_N(rho),                            (5.3)

epsilon_N(rho)<=exp(-N rho^2/2),
lim_N -N^(-1)log epsilon_N(rho)
 =D(1/2||(1+rho)/2)=-(1/2)log(1-rho^2).                  (5.4)
```

Put `c_N=2^(-(N-1))C(N-1,(N-1)/2)`.  The exact Walsh
coefficient on any set of size `k` is zero for even `k`; for odd `k`,

```text
hat M_(N,k)=(-1)^((k-1)/2)c_N
 C((N-1)/2,(k-1)/2)/C(N-1,k-1).                          (5.5)
```

Conditional moments in (5.2) give the exact posterior/ANOVA identity

```text
1-2epsilon_N(rho)
 =sum_(k odd)C(N,k)hat M_(N,k)rho^k.                      (5.6)
```

Every degree-`k` term has exactly `1+sk` physical sites; degree one is
already order `r`.

The complete spectral mass is

```text
A_N:=sum_S|hat M_N(S)|
 =c_N N sum_(j=0)^m C(m,j)/(2j+1)
 =c_N N int_0^1(1+x^2)^m dx
 ~2^(N/2+1)/(sqrt(pi N)).                                 (5.7)
```

For general `s`, set

```text
B_(N,s)=sum_S|hat M_N(S)|^(2/s),
Q_(N,s)=B_(N,s)^(s/2).                                    (5.8)
```

If `k/N->alpha`, Stirling gives

```text
N^(-1)log C(N,k)->H(alpha),
N^(-1)log|hat M_(N,k)|->-(1/2)H(alpha).                   (5.9)
```

Maximizing `(1-1/s)H(alpha)` at `alpha=1/2` proves

```text
lim_N N^(-1)log Q_(N,s)=((s-1)/2)log2.                   (5.10)
```

Thus majority saturates (4.9)'s exponential rate.  Comparing an unscaled
Bayes-error remainder with the normalized diagonal requires

```text
epsilon_N(rho)Q_(N,s)->0,                                 (5.11)
```

which holds at the exponential level exactly when

```text
rho^2>1-2^(-(s-1)).                                       (5.12)
```

It is unavailable for arbitrary nonzero responses.  A per-site BSC of mean
`alpha` replaces `rho` by `rho alpha^s` and worsens the comparison.

If exact subset phases act on the whole decoder, main term and statistical
error get the same normalization, so relative accuracy remains exponential.
But the absolute coefficient `Q_(N,s)^(-1)` vanishes and every term retains
arity at least `r`.  At fixed `N`, graph error can be chosen below that
coefficient in the legal order (2.4); this gives no uniform estimate and
changes no arity.  R-049/R-095 are respected: majority is coalition-level,
and its rolewise representation has the exploding cost (5.10).

### 5.1 Preliminary block hardening is not a loophole

For any nonzero finite channel, first use `L` independent arms to form a
block likelihood decision of effective correlation
`rho_L=1-2epsilon_L`; choosing `L` large can put `rho_L` above (5.12)'s
numerical threshold.  This only moves the cost.  One new "super-arm"
contains `L` complete old arms, hence `sL` distinct remote sites.  A
nonconstant block term paired with `F` has at least

```text
1+sL>=r,                                                    (5.13)
```

and a second-stage degree-`k` term has `1+sLk` sites.  Treating the block as
one local product-system symbol instead requires the missing affine table
(3.8).  Preliminary amplification improves the Bayes exponent for every
nonzero channel but worsens physical arity and does not evade (3.6).

---

## 6. Star-overlap weights and the first failed inequality

If two odd majorities have independent fair input bits except for a common
coordinate set `J`, Fourier orthogonality gives

```text
E[M_N(Z)M_N(Z')]=sum_(S subset J)hat M_N(S)^2.             (6.1)
```

With one shared coordinate the matched weight is

```text
c_N^2~2/(pi N).                                           (6.2)
```

With all but one shared, Parseval and the pivotal-event identity give

```text
1-Inf_1(M_N)=1-c_N,                                       (6.3)
```

because a coordinate is pivotal exactly when the other `N-1` signs tie.

Two unshifted neighboring R-235 bouquets share only one complete line.  In
the parity test, (6.2)'s matched degree-one terms cancel the common line to
the two center signs, whose escaping two-point correlation vanishes.  Terms
using a nonshared arm are hybrids in the union of two bouquets; the
one-center star theorem does not specify their joint law, and their absolute
coefficient ledger can be as large as `A_N^2=2^(N+o(N))`.  Separate
Chernoff errors do not bound that sum.

After translating one bouquet by the center gap, `N-1` arms align and (6.3)
is large.  The center translates too, so both decoders estimate the same
translated secret.  This is R-235's transport tautology, not a distant
fixed-secret correlation.  The one-arm instability is
`c_N asymp N^(-1/2)`, polynomial despite exponential classification error.

The exact alternatives are

```text
(A) arm selector: weight N^(1-s), selected arity r;
(B) full subset selector: best weight
    2^(-(s-1)N/2+o(N)), selected arity at least r;
(C) no exact subset selector: polynomial desired weight, but no proved
    |hybrid remainder|<=C e_N.                             (6.4)
```

(A) and (B) never leave the failed order.  The inequality in (C) is the
first false inference from Chernoff decoding: its error concerns one
conditional-iid star, not unmatched physical correlations in (4.7) or the
union of two stars.  Even when (5.12) holds, the survivor is an `r`-site
term or an `s`-role block lacking affine provenance (3.8).

---

## 7. Audit and registry verdict

1. The determining-algebra argument and (1.2), (1.6) handle continuum
   kernels and prove a positive-measure/nonzero witness.
2. Proper-coordinate maps have constant conditional means by (3.2); the
   decoder remains coalition-level, as required by R-049/R-095.
3. Equations (4.7)--(4.8) give the complete matched/hybrid coefficient
   ledger.  R-259 phases kill hybrids but do not collapse row roles.
4. Formula (3.6) is the exact physical site count after label matching,
   sign collection, translation, and rerooting.  Center cancellation gives
   a constant, a vanishing endpoint pair, or at least `2s` sites.
5. R-272's missing affine table is (3.8); signed superlacunary rows (3.9)
   show separation cannot supply it.
6. Finite full-rank outputs obey (1.7), BSC parity has effective coefficient
   `rho alpha^s`, and preliminary block hardening is closed by (5.13).
7. The legal order is `N fixed -> graph scales -> N to infinity`; all
   signed/interlaced times and every finite `r>=3` are covered.
8. The parity/channel/superlacunary examples test inequalities and
   provenance; they are not claimed counterexamples for one fixed `T`.

R-383 is completed as a negative synthesis.  The positive theorem is the
two-set margin decoder (1.4)--(1.7).  The decisive obstruction is the exact
physical-arity floor (3.6).  The sharp secondary ledger is the majority
coefficient (5.5), mass (5.7), selector exponent (5.10), and error threshold
(5.12).  Exponential response hardening does not isolate a fixed nonzero
correlation of order at most `r-1`.  Reopening needs a physical role
collision retaining top response, an origin theorem forcing (3.8), or a
joint two-bouquet bound at the subset-selector normalization scale; each is
order-reduction strength.
