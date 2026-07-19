# R-753: collision-free endpoint averaging versus word-gap energy

## 0. Verdict

The direct endpoint route can be reduced to an exact finite-array statement
without introducing any intermediate arm swaps.  At depth `d` a parameter
row has only the `d` ordinary indices

```text
m=(m_1,...,m_d),
```

and `m_j` selects the coupled role pair `(a(m_j),b(m_j))`.  Let `K_d(m)` be
the actual retained physical endpoint scalar on that row, and let
`Lambda_d` be the subset on which the recursive gap ledger and the current
finite proper-face catalogue are legal.  If `Omega_d` is a finite parameter
box, `|K_d|<=B_d` on it, and

```text
|Omega_d|^(-1) sum_(m in Omega_d) Re K_d(m) >= c_d,
delta_d=|Omega_d\Lambda_d|/|Omega_d|,
```

then one has the sharp elementary selection bound

```text
max_(m in Lambda_d) Re K_d(m)
 >=(c_d-B_d delta_d)/(1-delta_d).                  (0.1)
```

Thus `c_d>B_d delta_d` selects a positive legal common row.  R-730 permits
the boxes to be constructed with **every** row legal at each prescribed
finite depth, so that `delta_d=0`.  No factorization of the two arms, no
separation of `a(m_j)` from `b(m_j)`, and no fictitious adjacent-swap
history is used.

The missing assertion is precisely the positive endpoint mean

```text
|Omega_d|^(-1) sum_(m in Omega_d) Re K_d(m) >= c_0>0.  (CEPM)
```

R-742 does not supply `(CEPM)`.  Its additive energy is internal to the
word times of one already fixed legal row; it does not average over the
ordinary row indices `m_j`.  Moreover, on the only sector for which its
spectral calculation is licensed -- matched reverse word polynomials with
uniformly bounded Haar spectral density -- it proves exponential
**vanishing**, not transfer of the grouped positive response.

There is also a sharp nonlinear stress.  The Bernoulli majority reader has
an order-one off-word response distributed over all `N(N-1)` off-word
pairs across all occupied gap fibres.  The response survives synchronized
label/payload indices and is zero off that diagonal.  Low word-gap additive
energy therefore does not prevent diagonal concentration in the external
row indices and does not spread a self-generated nonlinear response into a
collision-free rectangular average.

Consequently the proposed implication

```text
R-742 word-gap dispersion + collision-free averaging
    -> positive physical endpoint mean `(CEPM)`
```

is **closed NO as a soft implication**.  This is not a no-go theorem for a
new origin-sensitive endpoint identity.  Proving `(CEPM)`, or proving the
direct rowwise condition `Re I_d>=c_0`, would still close the retained
marked-scalar transport gate.  No proof or counterexample for the Rokhlin
multiple-mixing problem is claimed.

---

## 1. Correctly typed parameter arrays

Fix all R-749 data before averaging: clipping, orbit window, finite
quantizer, rare-atom threshold, polarization, and the finite catalogue of
proper-face tests.  At depth `d`, write

```text
m=(m_1,...,m_d) in Omega_d=I_1 times ... times I_d. (1.1)
```

The physical history selected by `m` is

```text
(a(m_1),b(m_1)); ... ;(a(m_d),b(m_d)).              (1.2)
```

The two roles at level `j` are not independent variables.  In particular,
neither `Omega_d` nor any average below contains `2d` ordinary row indices.
Let

```text
K_d(m)=E_(d,delta)^int(L_d;m)                       (1.3)
```

denote the concrete finite physical endpoint scalar, with the real part
taken after the prescribed finite polarization.  Every summand in (1.3)
is evaluated on the same unweighted one-`T` row (1.2).

A row is called legal if it simultaneously satisfies:

1. the R-730 recursive separation of the signed digit-gap classes;
2. pairwise distinctness of all depth-`d` word times;
3. the fixed finite proper-face approximation requirements; and
4. all other fixed finite chronology/provenance tests already included in
   the stage catalogue.

This definition does not smuggle the endpoint response into legality.  The
moving scalar `K_d` is the target, not one of the fixed convergence tests.

### Lemma 1.1 (finite legal-row selection)

Let `Omega` be finite, let `Lambda` be a nonempty subset, and suppose
`K:Omega->C` satisfies `|K(m)|<=B`.  Put

```text
c=|Omega|^(-1)sum_(m in Omega) Re K(m),
delta=|Omega\Lambda|/|Omega|.
```

Then

```text
max_(m in Lambda) Re K(m)
 >= |Lambda|^(-1)sum_(m in Lambda) Re K(m)
 >= (c-B delta)/(1-delta).                         (1.4)
```

#### Proof

The illegal contribution is at most `B|Omega\Lambda|` in real part.  Hence

```text
sum_(m in Lambda) Re K(m)
 >=c|Omega|-B|Omega\Lambda|.
```

Divide by `|Lambda|=(1-delta)|Omega|`, then bound the legal average by its
maximum.  QED.

The scale is exact: without information on the signs of the illegal
entries, the loss `B delta` cannot be improved.  If `delta=0`, any positive
full-box mean selects a positive physical row immediately.

### Corollary 1.2 (positive density of good prefixes)

Suppose every row is legal, `|K_d|<=B`, and the uniform product average is
at least `c`, where `0<c<=B`.  Then

```text
#{m:Re K_d(m)>=c/2}/|Omega_d|
 >= c/(2B-c).                                      (1.5)
```

Indeed, if the left density is `p`, then the mean is at most
`pB+(1-p)c/2`.  This refinement matters for compatibility across depths.

---

## 2. R-730 supplies finite all-legal boxes

The R-730 selection is usually written as one index choice per level.  The
same quantifier order gives a finite product box.

### Lemma 2.1 (finite all-legal product boxes)

Fix a depth `d`, positive finite cardinalities `J_1,...,J_d`, and the finite
test catalogue required at every stage.  After the licensed preliminary
thinning of the marked row, there are finite sets

```text
I_1< I_2< ... < I_d,       |I_j|=J_j,               (2.1)
```

such that every `m in product_j I_j` is legal.

Here `I_j<I_(j+1)` means every index of the first set precedes every index
of the second on the chosen cofinal row.

#### Proof

Proceed inductively.  After `I_1,...,I_(j-1)` have been chosen, there are
only finitely many lower prefixes.  Therefore the union of their lower
signed-gap sets and the maximum of the corresponding lower gap-difference
radii are finite.  There are finitely many distinct top digit-gap classes,
and every interclass difference escapes on the R-730 thinning.  Hence one
tail threshold makes the required support separations hold for every lower
prefix simultaneously.

The stage test catalogue is finite and fixed before the current ordinary
index moves.  Joining convergence gives a second tail threshold after
which all its tests meet their tolerances.  Choose any `J_j` row indices
beyond both thresholds and beyond `max I_(j-1)`.  The recursive
multiplicity argument then applies to every extended prefix.  Iterate to
level `d`.  QED.

This lemma licenses averaging over many simultaneous choices of the `d`
coupled indices.  It does not prove that their endpoint average is
positive.

One may construct a nested sequence of such boxes for all depths.  If in
addition a single bound `B` and a single positive mean `c` hold at
infinitely many depths on this one nested product system, (1.5) and the
product probability measure give

```text
mu(limsup_d {Re K_d>=c/2})>=c/(2B-c)>0.             (2.2)
```

Thus some compatible infinite branch has a positive endpoint at infinitely
many depths.  By contrast, selecting one good leaf in a separately rebuilt
box at every depth does not produce a compatible hierarchy.  The uniform
bound, one nested system, and positive means on that system are essential
quantifiers.

---

## 3. What R-742 actually controls

For one fixed legal depth-`d` row, let

```text
S_d={s_u:u in [r]^d},             N=r^d,
M_d(g)=#{(u,w):s_w-s_u=g},
E_d=sum_g M_d(g)^2.                                (3.1)
```

R-730 and R-742 give

```text
max_g M_d(g)<=N,
E_d<=N^3 theta_r^d,
theta_r=1-1/r+1/r^2<1.                             (3.2)
```

These are estimates in the internal word-pair variables `(u,w)`.  The
external row parameter `m=(m_1,...,m_d)` of Section 1 is absent from (3.1).
In particular, (3.2) says nothing about whether the kernel in two different
choices of an ordinary row index is diagonal, diffuse, positive, or
negative.

There is an exact arbitrary-coefficient inequality.  Given a matrix
`B=(B_(u,w))`, group its entries by physical word gap:

```text
C_g=sum_(s_w-s_u=g) B_(u,w).                        (3.3)
```

Then Cauchy--Schwarz on each gap fibre gives

```text
sum_g |C_g|^2
 <=sum_g M_d(g) sum_(s_w-s_u=g)|B_(u,w)|^2
 <=N ||B||_HS^2.                                   (3.4)
```

The refined energy `E_d` enters only when the coefficient matrix has extra
alignment with the gap fibres.  For example, if `B_(u,w)=1`, then
`C_g=M_d(g)` and the left side of (3.4) is exactly `E_d`.  There is no
licensed replacement of `N` in (3.4) by `N theta_r^d` for an arbitrary
moving marked matrix.  A nonlinear label may align all entries within each
gap fibre.

There is a more endpoint-scaled form of the same obstruction.  For each
legal external row `m`, let `B_m(u,w)` be its actual off-word marked kernel,
put

```text
b_m(g)=M_m(g)^(-1)
       sum_(s_w-s_u=g) B_m(u,w),        g!=0,
K_m=N^(-1)sum_(u!=w)B_m(u,w)
   =N^(-1)sum_(g!=0)M_m(g)b_m(g).                    (3.5)
```

For every finite set `Lambda` of legal coupled rows, Cauchy--Schwarz on the
disjoint union of their gap fibres gives the exact large-sieve inequality

```text
| |Lambda|^(-1)sum_(m in Lambda)K_m |^2
 <=[|Lambda|^(-1)sum_m (E_m-N^2)/N^3]
   [N |Lambda|^(-1)sum_m sum_(g!=0)|b_m(g)|^2].     (3.6)
```

Here `M_m(0)=N` because legal word times are distinct, so `E_m-N^2` is the
off-word gap energy.  R-742 bounds the first bracket by `theta_r^d`.  The
second bracket is a completely uncontrolled moving gap-profile norm.  Thus
R-742 would prove decay only after the new estimate

```text
N Avg_m sum_(g!=0)|b_m(g)|^2=o(theta_r^(-d)).        (3.7)
```

No registered endpoint theorem supplies (3.7).  Notice the normalization:
R-742 kills `N^(-3/2)sum_g M(g)c_g`, whereas the marked endpoint uses
`N^(-1)sum_g M(g)b(g)` and is larger by `sqrt(N)` at the same profile.

### Proposition 3.1 (the matched sector is killed)

Let

```text
A_d=N^(-1)sum_u U^(s_u),
F_d(c)=sqrt(N) A_d^* f_c,                           (3.8)
```

where `(f_c)` ranges in one fixed finite-dimensional family whose matrix of
cross-spectral measures has an essentially bounded Haar density with
operator norm at most `L`.  Then

```text
||A_dF_d(c)||_2^2<=L||c||^2 theta_r^d,              (3.9)
|<A_dF_d(c),A_dF_d(c')>|
 <=L||c||||c'|| theta_r^d.                          (3.10)
```

Consequently every fixed finite bilinear scalar combination of these
matched components is `O(theta_r^d)`.

#### Proof

Equation (3.9) is the vector-valued version of R-742's Parseval
calculation.  Equation (3.10) follows from Cauchy--Schwarz and (3.9).
Summing a fixed finite number of terms proves the last assertion.  QED.

Thus if the physical endpoint really lay in this uniformly bounded matched
sector, R-742 would erase it.  The positive R-749 response is generated by
a moving nonlinear conditional regression, and no registered theorem puts
it in (3.8).  Additive energy therefore cannot be cited either to transfer
that response or to kill it; first one would need precisely the missing
provenance/spectral representation.

### Proposition 3.2 (full one-payload orbit closure is maximal)

There is an even sharper obstruction if one tries to realize all words as
powers of one fixed payload.  Let `q!=0` have continuous spectral measure,
let `S subset Z` be finite and nonempty, and put

```text
F_s=U^s q,
v_S=|S|^(-1/2)sum_(s in S)F_s,
G_S=sigma(U^n v_S:n in Z).                          (3.11)
```

Then

```text
H(v_S)=H(q),
E(F_s|G_S)=F_s,
|S|^(-1)sum_s||E(F_s|G_S)||_2^2=||q||_2^2.          (3.12)
```

Indeed, in the cyclic spectral representation of `q`, the vector `v_S`
is the nonzero Laurent polynomial

```text
P_S(z)=|S|^(-1/2)sum_(s in S)z^s.                  (3.13)
```

Its zero set on the circle is finite and hence null for the continuous
measure `sigma_q`.  If `h` is orthogonal to every `z^nP_S`, the finite
measure `h conjugate(P_S) sigma_q` has all Fourier coefficients zero;
Fourier uniqueness makes it zero.  Thus `h=0` and the Laurent translates
of `P_S` are dense in `L2(sigma_q)`.  Since `L2(G_S)` contains their closed
span, it contains every `F_s`.

Mixing gives the required continuity of `sigma_q`, even when that measure
is singular.  Hence sparse word times and low additive energy cannot make
the full invariant conditional projection of a multiplicity-one payload
small: the diagonal is maximal.

This does **not** apply to the registered persistent vectors `J_wq` in a
completed arm.  Those are orthogonal equivariant copies with spectral
multiplicity `N`, not translates `U^(s_w)q` in one cyclic copy.  R-752's
independent-track model realizes the latter multiplicity and attains
diagonal `1/N`; the open issue is transporting that multiple-copy sector
with its physical one-`T` graph/address provenance.  Identifying it with a
single sparse orbit would change the object and is now closed NO.

---

## 4. Exact nonlinear stress: the response lives on synchronization

Take the two-sided fair Bernoulli shift and an odd `N`.  Inside each of
pairwise disjoint translated blocks, use distinct R-730 word times and write

```text
X_(w,j)=U^(h_j+s_w)f,                 1<=w<=N,
v_j=N^(-1/2)sum_w X_(w,j),
L_j=sign(v_j),
P_j=E(.|sigma(L_j)).                                (4.1)
```

The blocks indexed by `j` are independent.  Permutation symmetry gives

```text
P_jX_(w,j)=beta_N L_j,
beta_N=E|sum_w X_(w,j)|/N=c_N/sqrt(N),
c_N->sqrt(2/pi).                                    (4.2)
```

The synchronized grouped coefficient is entirely off-word:

```text
E_N^grp
 =N^(-1)sum_(u!=w)<P_jX_(u,j),P_jX_(w,j)>
 =c_N^2(1-1/N) ->2/pi.                              (4.3)
```

Yet after decoupling only label and payload block indices,

```text
e_N(j,k)=||P_jv_k||_2^2
          -N^(-1)sum_w||P_jX_(w,k)||_2^2
         =E_N^grp 1_(j=k).                          (4.4)
```

Therefore

```text
J^(-1)sum_(j<=J)e_N(j,j)=E_N^grp,
J^(-2)sum_(j,k<=J)e_N(j,k)=E_N^grp/J.               (4.5)
```

The internal R-742 ledger still holds for the underlying linear word
polynomial in every block.  It does not control (4.4), because (4.4) is
concentration in the external block indices.

For a full R-730 word set `N=r^d` this is literal when `r` is odd.  When
`r` is even, discard one word to make `N` odd; its energy is no larger than
that of the full set and `N/r^d->1`, so the same exponential ledger holds
up to an asymptotically harmless constant.

The same point is visible after gap grouping.  For `u!=w`, the majority
coefficient matrix has

```text
B_(u,w)=beta_N^2.
```

Hence

```text
C_g=beta_N^2 M_d^off(g),
N^(-1)sum_g C_g=c_N^2(1-1/N).                       (4.6)
```

Every one of the `N(N-1)` off-diagonal word pairs contributes with the same
sign, whatever the number of occupied gap fibres.  The additive energy
counts equalities between two gaps; it does not cancel the positive first
moment in (4.6).  This is why gap dispersion points in the wrong direction
for the desired transfer.

Indeed, let `D_m=#{g!=0:M_m(g)>0}`.  In this example

```text
b_m(g)=beta_N^2,
N sum_(g!=0)|b_m(g)|^2=N D_m beta_N^4.              (4.7)
```

At the same time Cauchy--Schwarz gives the reverse compensation

```text
(E_m-N^2)D_m
 >=[sum_(g!=0)M_m(g)]^2
 =N^2(N-1)^2.                                       (4.8)
```

Therefore the product of the two brackets in (3.6) is at least

```text
beta_N^4(N-1)^2=[E_N^grp]^2.                        (4.9)
```

for the constant majority profile.  Making the additive energy small forces
more occupied gaps and enlarges the missing profile norm by the compensating
amount.  This is the exact finite-array sense in which energy dispersion
points the wrong way here.

The scope is mandatory.  Equations (4.1)-(4.9) are a literal one-`T` local
array and an implication stress.  They are not an identification of
`e_N(j,k)` with the R-425 physical endpoint scalar, the Bernoulli shift is
mixing of all orders, and the construction is neither an AFS counterexample
nor a multiple-mixing counterexample.

---

## 5. Exact remaining gate

The finite-array route now has a short, correctly typed ledger:

```text
R-730 finite nested all-legal boxes;                         PROVED
positive mean selects a legal row, with (0.1);              PROVED
uniform positive means on one nested bounded system
  select a compatible branch infinitely often, with (2.2); PROVED
R-742 controls internal matched linear word polynomials;    PROVED
R-742 creates the positive endpoint mean `(CEPM)`;           CLOSED NO
origin-sensitive positive `(CEPM)` for the actual K_d;       OPEN
direct rowwise endpoint response `(DER)`;                    OPEN.
```

The weakest useful new lemma may therefore be stated without any swap
language:

> **Coupled endpoint positive-mean lemma.**  After the R-749 finite data are
> frozen, there is one nested sequence of R-730 all-legal finite product
> boxes, a uniform endpoint bound `B<infinity`, and a constant `c_0>0` such
> that the average of `Re K_d` is at least `c_0` for infinitely many depths.

By (1.5) and (2.2), this lemma gives one cofinal physical hierarchy with
`Re I_d>=c_0/2` infinitely often.  It is stronger than merely finding an
unrelated good row at every depth, but it is exactly strong enough to repair
the compatibility quantifier.

Alternatively, a direct proof of `(DER)` bypasses averaging completely.
Neither statement follows from collision counting, additive energy,
transpose symmetry, product-like random scheduling, or the currently
registered proper-face limits.
