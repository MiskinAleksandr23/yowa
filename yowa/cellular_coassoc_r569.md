# R-569: complement-cellular graph limits and the coassociativity boundary

## Outcome

Let `r=s+1` be the least failed order after the homogeneous-sign reduction,
let `D_m={d_1(m),...,d_s(m)}` be the remote times, and put

```text
Q_m = sum_i u^(d_i(m)),        gamma_m = (Id,Phi_(Q_m))_* nu.
```

After a subsequence, `gamma_m -> gamma`.  This note proves the following
literal one-`T` ordered-limit identity.  For each fixed `m`,

```text
(Phi_(Q_n) x Phi_(Q_n))_* gamma_m  ->  gamma_m^(*s),            (0.1)
```

and hence

```text
lim_m lim_n (Phi_(Q_n) x Phi_(Q_n))_* gamma_m = gamma^(*s).     (0.2)
```

The reverse order is the uncontrolled sequence

```text
(Phi_(Q_n) x Phi_(Q_n))_* gamma.                               (0.3)
```

On fixed Laurent characters, interchanging the limits is exactly

```text
lim_n gamma_hat(P Q_n,R Q_n) = gamma_hat(P,R)^s.                (0.4)
```

Finite-stage commutativity does not prove (0.4).  More importantly, even
(0.4) for every `P,R`, strict coassociativity at every depth, exact cellular
commutativity, nonnegative Fourier coefficients, the correct complement
process law, literal deterministic graph origin, and a nonzero interior
root coefficient do not algebraically force a fixed two-point coefficient.
Section 7 constructs an exact stationary stress with all those properties.
Its deliberately excluded property is twofold mixing: a finite Haar phase
remains visible.  Section 8 gives the complementary fair-Bernoulli channel
stress, which has mixing marginals and no nonzero-lag two-point coefficient,
but not the required same-source graph origin.

Thus coassociativity alone does not join the two ingredients a proof needs:
same-source graph provenance and elimination of every compact phase by
mixing.  The finite Laurent and scalar assertions are checked by
`verify_r569_cellular_coassoc.py`.

## 1. Least-order homogeneous setup

Let `F:X->{-1,1}` be centered and put `X_t=F o T^t`; write `nu` for the
stationary process law on the compact group `K={-1,1}^Z`.  Normalize one
time to zero.  The remote rows obey

```text
min_i |d_i(m)| -> infinity,
min_(i!=j) |d_i(m)-d_j(m)| -> infinity,                         (1.1)
rho_m = E[X_0 product_i X_(d_i(m))] -> rho != 0.                (1.2)
```

Minimality of `r=s+1` says that `T` is mixing of every order at most `s`.
The square reduction of R-566 permits `rho>0`, although its sign is not
used below.

For `P=sum_(a in A)u^a` in `F_2[u,u^(-1)]`, define

```text
(Phi_P x)_t = product_(a in A) x_(t+a),     chi_P(x)=(Phi_P x)_0.
```

Then

```text
Phi_P Phi_R = Phi_(P R) = Phi_R Phi_P,
Phi_(P+R)x = Phi_P(x) Phi_R(x).                               (1.3)
```

Convolution `*` below means coordinatewise group convolution on `K` or
`K^2`.

## 2. Whole-process complement convergence

### Lemma 2.1

Under (1.1) and mixing of order `s`,

```text
(S^(d_1(m))X,...,S^(d_s(m))X) -> nu^(tensor s) in process law, (2.1)
(Phi_(Q_m))_*nu -> nu^(*s).                                   (2.2)
```

Proof. Fix a finite window `W` and one cylinder event in each process
coordinate.  Its pullback is a fixed block event translated by `d_i(m)`.
The distances between the `s` translated blocks tend to infinity.  Mixing
of order `s` makes their joint probability tend to the product.  Cylinder
sets determine weak convergence on `K^s`.  Coordinatewise multiplication
is continuous, which proves (2.2). QED.

Compactness permits a subsequence with

```text
gamma_m := (Id,Phi_(Q_m))_*nu -> gamma in P(K^2).               (2.3)
```

Its marginals and root coefficient are exactly

```text
(pi_1)_*gamma=nu,     (pi_2)_*gamma=nu^(*s),
integral x_0 y_0 dgamma = rho.                                 (2.4)
```

This is the process-valued form of the fixed convolution overlap in R-160.

## 3. Exact Fourier and graph ledger

Write

```text
nu_hat(P)=integral chi_P dnu,
gamma_hat(P,R)=integral chi_P(x)chi_R(y) dgamma(x,y).
```

For every two fixed Laurent polynomials `P,R`, graph origin gives

```text
gamma_hat(P,R) = lim_m nu_hat(P+R Q_m).                         (3.1)
```

In particular,

```text
gamma_hat(P,0)=nu_hat(P),
gamma_hat(0,R)=nu_hat(R)^s,
gamma_hat(1,1)=rho.                                             (3.2)
```

For fixed `A,B`, continuity gives the licensed pushforward

```text
(Phi_A x Phi_B)_*gamma_m -> (Phi_A x Phi_B)_*gamma,             (3.3)
widehat((Phi_A x Phi_B)_*gamma)(P,R)=gamma_hat(PA,RB).          (3.4)
```

No moving `A=Q_n` is inserted after the limit in (3.3).  That would be a
new uniformity assertion.

For each fixed positive integer `k`, homomorphic graph origin also gives

```text
gamma_m^(*k)=(Id,Phi_(Q_m))_*(nu^(*k)) -> gamma^(*k),           (3.5)
widehat(gamma^(*k))(P,R)=gamma_hat(P,R)^k.                      (3.6)
```

Thus independent replication attenuates a root response to `rho^k`; it
does not turn it into a two-point coefficient of `nu`.

## 4. Exact two-scale one-`T` rectangle

Set

```text
A_m=Phi_(Q_m)X,             B_(mn)=Phi_(Q_m Q_n)X.              (4.1)
```

At every finite stage,

```text
B_(mn)=Phi_(Q_n)A_m=Phi_(Q_m)A_n=B_(nm).                        (4.2)
```

This does not say that `(A_n,B_(mn))` and `(A_m,B_(mn))` have the same
law.  Define

```text
Gamma_(mn)=Law(A_n,B_(mn))
          =(Phi_(Q_n) x Phi_(Q_n))_*gamma_m.                    (4.3)
```

### Proposition 4.1 (licensed ordered limit)

For every fixed `m`,

```text
Gamma_(mn) -> gamma_m^(*s) as n->infinity.                      (4.4)
```

Consequently (0.2) holds.

Proof.  For fixed `m`, the `K^2`-valued process

```text
Z^(m)=(X,Phi_(Q_m)X)
```

is a fixed measurable factor of `T` and has law `gamma_m`.  The pair in
(4.3) is the coordinatewise product of the `s` processes

```text
S^(d_1(n))Z^(m),...,S^(d_s(n))Z^(m).                            (4.5)
```

For any finite cylinder tests, their pullbacks are `s` fixed block
observables whose block distances tend to infinity.  Mixing of order `s`
makes (4.5) asymptotically independent.  Their product therefore has law
`gamma_m^(*s)` in the limit.  Finally convolution is continuous on the
compact group `K^2`, so `gamma_m^(*s)->gamma^(*s)`. QED.

For fixed `n`, (2.3) only yields

```text
lim_m Gamma_(mn)=(Phi_(Q_n) x Phi_(Q_n))_*gamma.                (4.6)
```

Both marginals of (4.6) have the expected limits:

```text
(Phi_(Q_n))_*nu -> nu^(*s),
(Phi_(Q_n))_*(nu^(*s))=((Phi_(Q_n))_*nu)^(*s) -> nu^(*s^2).     (4.7)
```

But convergence of two marginals does not determine their coupling.

For fixed Fourier tests, Proposition 4.1 is the fully quantified identity

```text
lim_n nu_hat(Q_n(P+R Q_m)) = nu_hat(P+R Q_m)^s                 (4.8)
```

for every fixed `m`.  Therefore

```text
lim_m lim_n nu_hat(Q_n(P+R Q_m)) = gamma_hat(P,R)^s.            (4.9)
```

The reverse order, if it exists, is

```text
lim_n gamma_hat(P Q_n,R Q_n).                                 (4.10)
```

This proves the claimed identification (0.4) of the precise interchange
gap.  In the root sector, the licensed order gives

```text
lim_m lim_n nu_hat(Q_n(1+Q_m))=rho^s,                          (4.11)
```

whereas the reverse order is `lim_n gamma_hat(Q_n,Q_n)`.  Even equality to
`rho^s` would still leave a moving high-weight cellular coefficient, not a
fixed two-point correlation.

## 5. Coassociativity gives powers, not descent

The operation `eta -> eta^(*s)` is strictly coassociative because
coordinatewise multiplication is associative.  Define the depth-`d` edge

```text
gamma^[d] = gamma^(*s^(d-1)).                                  (5.1)
```

Its marginals are `nu^(*s^(d-1))` and `nu^(*s^d)`, while

```text
widehat(gamma^[d])(P,R)=gamma_hat(P,R)^(s^(d-1)),
root(gamma^[d])=rho^(s^(d-1)).                                 (5.2)
```

Every regrouping of the independent leaves gives the same law.  For
`0<|rho|<1`, depth makes the response smaller.  It supplies no counit or
inverse.  This is the cellular version of R-390's soft cochannel ledger and
R-440's synchronized/Fubini distinction: coassociativity of independent
copies does not identify a synchronized diagonal or exchange two moving
weak limits.

## 6. Finite Laurent identities preserve the support problem

Besides commutativity, the first anchored comparison of the two orders is

```text
Q_n(1+Q_m)+Q_m(1+Q_n)=Q_m+Q_n.                                (6.1)
```

The two `Q_m Q_n` terms cancel in characteristic two.  The right side
generically has `2s` monomials, not two.  Frobenius gives

```text
Q_m^2=Q_m(u^2),                                                (6.2)
```

which dilates the same support.  Composition words containing the same
multiset of `Q`'s are already equal in the commutative Laurent ring, so
comparing their orders adds no new polynomial.

Every one fixed nonzero Laurent polynomial divides some binomial; this is
the R-562/R-564 one-variable certificate.  Here the polynomial moves.  The
identities above bound neither the multiplier weight nor the multiplier
weight times the graph/correlation error.  Applying fixed-polynomial
divisibility without that bound is the existing certificate-load gap.

## 7. Literal stationary same-source cellular stress

The following construction works for every `s>=2`.  It is not a mixing
counterexample; it tests exactly the proposed intermediate identities.

Put

```text
L_s=1+u                 if s is odd,
L_s=1+u+u^2             if s is even.                           (7.1)
```

Choose `M_m->infinity`.  For odd `s`, let

```text
D_m={M_m,2M_m,...,s M_m}.                                      (7.2)
```

For even `s`, use

```text
D_m={3M_m+1,6M_m+2,9M_m,12M_m,...,3s M_m},                    (7.3)
```

where the final list contains `s-2` multiples of `3M_m`.  These rows obey
(1.1), and

```text
Q_m = 1 modulo L_s.                                            (7.4)
```

For odd `s`, evaluate at `u=1`.  For even `s`, let
`alpha^2+alpha+1=0`; the exceptional residues contribute
`alpha+alpha^2=1`, and the remaining even number of terms contributes
zero.  Hence `1+Q_m` is divisible by `L_s`.

Let

```text
H_s=ker Phi_(L_s) in K                                         (7.5)
```

and let `h_s` be Haar measure on this finite shift-invariant subgroup.  It
has two constant sequences in the odd case and four period-three recurrence
sequences in the even case.  Divisibility gives, on `H_s`,

```text
Phi_(Q_m)a=a for every m.                                      (7.6)
```

Let `A` have law `h_s`; independently let `B` be iid with
`E B_0=beta`, where `0<beta<1`; and put

```text
X=A B.                                                         (7.7)
```

This is a stationary process of fair signs.  On each fixed window, for all
large `m`, the iid `B`-blocks at the positions in `D_m` and the unshifted
block are disjoint.  Therefore the deterministic graph laws converge to

```text
gamma=Law(A B_0, A product_(i=1)^s B_i),                       (7.8)
```

where `B_0,...,B_s` are independent iid processes of mean `beta`, also
independent of `A`.  Thus this is a literal limit of the same-source graphs
`(X,Phi_(Q_m)X)`.

Haar measure is idempotent, so the second marginal is

```text
h_s * Law(B)^(*s) = (h_s*Law(B))^(*s)=nu^(*s).                 (7.9)
```

The root is the nonzero interior value

```text
integral x_0 y_0 dgamma = beta^(s+1).                         (7.10)
```

There is an explicit full Fourier formula.  If `(L_s)` denotes the Laurent
ideal and `wt(P)` the number of monomials, then Pontryagin duality and
independence give

```text
gamma_hat(P,R)
 = 1_(P+R belongs to (L_s)) beta^(wt(P)+s wt(R)).              (7.11)
```

All coefficients are nonnegative.  For fixed `P,R`, separation gives
`wt(PQ_n)=s wt(P)` and `wt(RQ_n)=s wt(R)` for all large `n`.  Since
`Q_n=1 modulo L_s`, (7.11) yields

```text
lim_n gamma_hat(PQ_n,RQ_n)
 =1_(P+R in (L_s)) beta^(s wt(P)+s^2 wt(R))
 =gamma_hat(P,R)^s.                                           (7.12)
```

Thus the disputed interchange (0.4) is true for every character in this
stress.  Fourier density gives weak convergence of the whole graph laws.
All finite cellular maps commute exactly, and every coassociative depth
identity follows by iteration.

The process fails twofold mixing in a completely visible way:

```text
nu_hat(1+u^k)=1_(1+u^k belongs to (L_s)) beta^2.               (7.13)
```

For odd `s`, this equals `beta^2` for every nonzero `k`; for even `s`, it
equals `beta^2` whenever `3` divides `k`.  The phase making all moving
cellular graphs compatible is exactly a forbidden compact phase.  No
algebraic, positivity, coassociativity, or graph-commutativity identity
above detects a contradiction before mixing is used to exclude that phase.

## 8. Complementary fair-Bernoulli channel stress

Let `nu` be fair Bernoulli measure, let `X` have law `nu`, and let
`epsilon` be an independent iid sign process with mean `theta in (0,1)`.
For `Y=X epsilon`, put `gamma_theta=Law(X,Y)`.  Both marginals are fair
Bernoulli, `nu^(*s)=nu`, and

```text
gamma_theta_hat(P,R)=theta^wt(P) if P=R, and 0 otherwise.       (8.1)
```

The root is `theta`, all Fourier coefficients are nonnegative, and every
nonzero-lag two-point coefficient of `nu` vanishes.  Independent-copy
convolution and all regroupings are strictly coassociative, with root
`theta^k` after `k` copies.  All cellular maps on the two coordinates
commute.

This channel is not claimed to be a limit of the prescribed graphs for
fair Bernoulli `X`; those escaping-support graph limits are product.  It
proves the complementary logical point: mixing marginals, positivity, and
a perfect coassociative hierarchy do not force a nonzero fixed two-point
coefficient.  Section 7 proves that literal graph origin plus the hierarchy
does not suffice unless one simultaneously excludes its compact phase.

## 9. Comparison with R-079, R-160, and R-247

R-079 retained `Phi_(p_i)Y_j=Phi_(p_j)Y_i` and obtained rigidity when two
nonzero fixed operations survive on exchangeable limit rows.  Proposition
4.1 retains one full ordered two-scale graph limit.  Formula (4.10) shows
that the reverse order is still a moving operation on the limiting
coupling, where R-079's fixed-operation lemma does not apply.  The phase in
Section 7 is exactly the finite periodic ambiguity R-079 leaves open.

R-160 extracted a fixed nonzero submeasure shared by the anchor spectrum
and the exact remote convolution.  Equations (2.4), (3.1), and (3.2) are
the process/Fourier form of the same overlap.  Equations (3.6) and (5.2)
only raise it to convolution powers.  They create neither an atom nor a
fixed two-point coefficient.

R-247 showed that Frobenius dilation can attenuate a noisy recurrence
coefficient from `rho` to a power of `rho`.  Equations (4.8)-(4.11) are the
complete two-scale version: the licensed independent second scale sends a
fixed Fourier coefficient to its `s`th power.  Equations (6.1)-(6.2) do
not reduce support, so the cellular formulation reproduces rather than
removes R-247's transient-spike threshold loss.

## 10. Strongest lemma and exact first gap

The strongest rigorous lemma in this route is Proposition 4.1.  For the
literal complement maps of one fixed `T`, the complete pair graph at one
fixed first scale has an ordinary second-scale limit equal to its `s`-fold
convolution.  It covers arbitrary signed rows satisfying pairwise
separation and every fixed cylinder test, using only the licensed mixing
order `s`.

The first unproved compatibility is the moving-map interchange (0.4).
Even granting (0.4) does not close the route: Section 7 satisfies it with
root `beta^(s+1) != 0`, and the result remains a moving high-weight
coefficient.  A sufficient next statement would have to prove that in a
twofold-mixing one-`T` graph origin the compatible hierarchy either loses
its nonzero root or yields a uniformly controlled Laurent certificate
ending in `1+u^k`.  No such uniform certificate or loss estimate follows
from the identities here.  This is the theorem-strength origin/uniformity
clause appearing as the cyclic tag in R-160 and the bounded proper-block
descent in R-247, now located precisely at (0.4) followed by descent from a
moving Laurent coefficient to a fixed two-site coefficient.

R-569 therefore closes this proposed shortcut, not the conjecture:
coassociativity, composition-order commutativity, and finite Laurent
identities do not by themselves lower the least failed order.

