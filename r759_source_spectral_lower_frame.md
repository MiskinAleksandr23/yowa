# R-759: the protected directing source and the traveling-parity no-go

## 0. Verdict

The protected de Finetti source has two exact pieces of structure which are
useful but do not prove the marked graph lower frame.

Let `Y=X^t`, let `S=T^(times t)`, and write a protected infinitely
extendible arm law as

```text
rho(dy^0,dy^1)=int theta(dy^0)theta(dy^1)dPi(theta). (0.1)
```

If every proper protected role face is product, then for `Pi`-almost every
`theta`, every proper role marginal of `theta` is the corresponding product
measure.  If `Pi` is invariant under

```text
theta -> S_*theta,                                  (0.2)
```

then the source operator

```text
(Kh)(theta)=theta(h)                                (0.3)
```

intertwines the arm and source Koopman operators.  Invariance of the **law**
`Pi` does not imply `S_*theta=theta` pointwise.

These statements are insufficient for the desired lower frame.  There is
an exact stationary conditional-square model, using vertex-derived edge
characters, with all of the following properties.

1. Every proper marginal of `theta` is product almost surely.
2. The deleted square has product law on every proper subset of its full
   `2t` physical role blocks.
3. `Pi` is invariant, `K` is a genuine conditional-expectation operator,
   and `KU=VK` exactly; typical `theta` travels and is not invariant.
4. For `M=binom(N,2)` and a matching of size
   `L=floor(N/2)`, the all-equal protected trace is

   ```text
   A_all=L,             A_all/sqrt(M)->1/sqrt(2).    (0.4)
   ```

5. A real source mark `m_N`, with `||m_N||_infinity<=1` uniformly in `N`,
   has order-one response to the normalized selected all-equal diagonal.
6. Nevertheless, for the full Cartesian pair flat

   ```text
   u_N=M^(-t/2)sum_(bold e in E_N^t)v_(bold e),      (0.5)
   ```

   one has

   ```text
   ||K u_N||_2^2=L/M^t,                             (0.6)
   ```

   and hence every reader with `||y_N||_2^2<=B` satisfies

   ```text
   |<y_N,Ku_N>|<=sqrt(BL/M^t)->0.                   (0.7)
   ```

Thus no bounded reader exists at all in this model, even after the directing
source is exposed.  Source invariance, covariance, exact proper faces,
critical all-equal trace, and a bounded source response do not imply the
marked graph lower frame.

This is a strict no-go for the **abstract de Finetti/source-spectral
argument**.  The model is an honest stationary proper-face joining and an
exact countable conditional-iid dilation.  It is not a pairwise-separated
off-diagonal graph cluster of powers of one Bernoulli marginal, and its
matching catalogue/mark moves with `N`.  Adding that missing provenance
would decide the original multiple-mixing problem rather than follow from
(0.1)--(0.3).  The actual same-`T`, fixed-payload, recursively inherited
marked graph lower-frame gate therefore remains open.

No proof or counterexample for the Rokhlin multiple-mixing problem is
claimed.

---

## 1. What the directing source gives unconditionally

Let `mu_Y=mu^(tensor t)` be the one-arm marginal in (0.1).  The barycentre
identity is

```text
int theta dPi(theta)=mu_Y.                          (1.1)
```

### Lemma 1.1 (proper marginals descend to the directing measure)

Assume that for every proper role set `I subsetneq [t]`, the two protected
copies of that face have product law:

```text
(pi_I times pi_I)_*rho=mu^I tensor mu^I.            (1.2)
```

Then

```text
(pi_I)_*theta=mu^I
```

for `Pi`-almost every `theta`, simultaneously for all proper `I`.

#### Proof

For a bounded member `f` of a countable determining algebra on `X^I`, put

```text
a_f(theta)=theta(f o pi_I)-mu^I(f).
```

Equations (0.1), (1.1), and (1.2) give

```text
int |a_f(theta)|^2 dPi(theta)=0.                    (1.3)
```

Intersect the resulting conull sets over the countable algebra and the
finitely many proper role sets.  Equality on the determining algebra gives
the asserted marginal identity.  QED.

In particular, if `h` is centered and depends on a proper role set, then

```text
Kh=0.                                               (1.4)
```

This is a strong pointwise privacy statement, but it does not constrain the
full `t`-role Fourier sector enough to give a flat lower bound.

### Lemma 1.2 (covariance, not pointwise invariance)

Let

```text
Uh=h o S,
(VF)(theta)=F(S_*theta).                            (1.5)
```

If `(S_*)_*Pi=Pi`, then `V` is unitary and

```text
KU=VK.                                              (1.6)
```

Also `K` is a contraction from `L2(mu_Y)` to `L2(Pi)`.

#### Proof

Invariance of `Pi` makes `V` unitary.  Directly,

```text
(KUh)(theta)=theta(h o S)
            =(S_*theta)(h)
            =(VKh)(theta).
```

Jensen and the barycentre identity give

```text
||Kh||_2^2
 <=int theta(|h|^2)dPi(theta)
 =||h||_(L2(mu_Y))^2.                               (1.7)
```

QED.

Nothing in this proof says that `theta` is fixed by `S_*`.  In particular,
averaging a covariant source orbit projects toward the invariant source
factor; it may erase rather than preserve a response in continuous source
spectrum.

---

## 2. Stationary vertex-parity source

Fix `t>=3` and `N>=4`.  Put

```text
V_N=[N],
E_N=binom(V_N,2),        M=|E_N|,
S_N={{1,2},{3,4},...},   L=|S_N|=floor(N/2).        (2.1)
```

For every role `i in [t]`, vertex `u in V_N`, and time `n in Z`, let

```text
z_(i,u,n) in {-1,1}
```

be the coordinate signs of a product Bernoulli arm.  Define its
vertex-derived edge characters

```text
x_(i,{u,v},n)=z_(i,u,n)z_(i,v,n).                  (2.2)
```

The family `(x_(i,e,n))_(e in E_N)` contains the usual cycle relations; it
is not an independent-edge surrogate.

Let the source consist of iid fair signs

```text
b_(e,n),             e in S_N, n in Z.             (2.3)
```

Conditional on `b`, define an arm law `theta_b` as follows.  Independently
for every `(e={u,v},n) in S_N times Z`, choose the `2t` vertex signs

```text
(z_(i,u,n),z_(i,v,n))_(i in [t])
```

uniformly subject to the single parity equation

```text
product_(i=1)^t x_(i,e,n)=b_(e,n).                 (2.4)
```

All unused vertex signs are independent fair signs.  Because `S_N` is a
matching, the blocks in (2.4) are disjoint and this defines a probability
law without compatibility choices.

Let `beta_N` be the product source law and put

```text
Pi_N=(b -> theta_b)_*beta_N,
rho_N=int theta_b tensor theta_b d beta_N(b).       (2.5)
```

More generally, `int theta_b^(tensor r)d beta_N(b)` gives a countable
exchangeable arm extension.  Thus (2.5) is an exact conditional square, not
merely a positive matrix.

### Proposition 2.1 (exact source and deleted-square proper faces)

The following statements hold.

```text
(a) every proper role marginal of theta_b is product, for every b;
(b) the barycentre of theta_b is the full product arm law;
(c) every proper subset of the 2t role blocks of rho_N is product;
(d) Pi_N is invariant under the time shift;
(e) a typical theta_b is not pointwise shift invariant.
```

#### Proof

In one block (2.4), summing over any missing role makes the parity equation
uniform and leaves all retained signs fair.  Products of the disjoint
blocks prove (a).  Averaging the fair source bit `b_(e,n)` removes the one
remaining parity equation, proving (b).

In two arms over the same source bit, averaging `b_(e,n)` leaves exactly
the relation

```text
product_i x_(i,e,n)^0=product_i x_(i,e,n)^1.        (2.6)
```

Every nonconstant character detecting (2.6) uses both endpoint signs in
every one of the `2t` role blocks.  Deleting any role block kills it.
Independence over `(e,n)` proves (c).

Let the time shift move index `n` to `n+1` on both source and arms.  The
definition gives exactly

```text
S_*theta_b=theta_(Sb).                              (2.7)
```

The iid law of `b` is shift invariant, proving (d).  For a selected edge,
the Fourier coefficient of the time-`n` full-role parity under `theta_b` is
`b_(e,n)`.  Almost every iid sequence changes with `n`, so (2.7) is not
`S_*theta_b=theta_b`.  This proves (e).  QED.

The role-face assertion in (c) is for the complete deleted-square role
ledger, not merely for scalar tests that omit a role.

---

## 3. Exact edge compression and the cycle audit

At time zero put

```text
v_(bold e)=product_(i=1)^t x_(i,e_i,0),
bold e=(e_1,...,e_t) in E_N^t.                     (3.1)
```

Distinct edge characters in one vertex Bernoulli role are orthogonal, so
the `M^t` functions in (3.1) are an orthonormal family.

Let

```text
(K_Nh)(b)=int h dtheta_b.                           (3.2)
```

### Proposition 3.1 (matching-diagonal compression)

For every tuple,

```text
K_Nv_(bold e)
 =b_(e,0),   if e_1=...=e_t=e in S_N,
 =0,         otherwise.                            (3.3)
```

#### Proof

Use Walsh characters on the role-vertex signs.  The conditional law is
generated by the codewords

```text
c_e=(partial e,...,partial e),       e in S_N,      (3.4)
```

where `partial e` is the mod-two vertex-incidence vector of `e`.  A query
in (3.1) can have nonzero conditional expectation only if, for some
`A subset S_N`,

```text
partial e_i=sum_(e in A)partial e       for every i. (3.5)
```

The edges of `S_N` are disjoint.  The right side of (3.5) has `2|A|`
nonzero vertices.  Since the left side is the incidence vector of one edge,
(3.5) forces `|A|=1` and all `e_i` equal that selected edge.  Its character
value is the corresponding source bit.  This proves (3.3).  QED.

Thus the result respects every triangle and cycle identity of the physical
edge-character catalogue.  The independent-edge syntax is unnecessary.

---

## 4. Critical trace, bounded mark, and vanishing flat

The protected Gram is

```text
G_N(bold e,bold f)
 =<K_Nv_(bold e),K_Nv_(bold f)>_(L2(beta_N)).       (4.1)
```

Equation (3.3) and independence of the source bits give

```text
G_N(bold e,bold f)
 =1_(bold e=bold f=(e,...,e), e in S_N).            (4.2)
```

Consequently the all-equal trace and the full collision-permitting pair
trace coincide:

```text
A_all=A_pair=L.                                     (4.3)
```

Since `M=N(N-1)/2` and `L=floor(N/2)`, one has exactly

```text
L/sqrt(M)->1/sqrt(2).                               (4.4)
```

This is the critical R-755 all-equal normalization, not a subcritical
finite-rank example.

Define the normalized selected diagonal vector and the full Cartesian flat
by

```text
w_N=L^(-1/2)sum_(e in S_N)v_(e,...,e),
u_N=M^(-t/2)sum_(bold e in E_N^t)v_(bold e).        (4.5)
```

Both are unit vectors before applying `K_N`.  Put

```text
m_N(b)=sgn(sum_(e in S_N)b_(e,0)),       sgn(0)=0. (4.6)
```

Then `m_N` is real, centered, and

```text
||m_N||_infinity<=1                                (4.7)
```

uniformly in `N`.  Moreover,

```text
<m_N,K_Nw_N>
 =L^(-1/2)E|sum_(e in S_N)b_(e,0)|
 >=1/sqrt(3).                                      (4.8)
```

Indeed, for a sum `R_L` of `L` fair signs,

```text
E R_L^2=L,             E R_L^4=3L^2-2L,
E|R_L|>=L^(3/2)/sqrt(3L^2-2L)>=sqrt(L/3).          (4.9)
```

Thus the source contains a uniformly bounded positive reader for the
critical collision-locked diagonal response.

For the required full flat, however, (3.3) gives

```text
K_Nu_N=M^(-t/2)sum_(e in S_N)b_(e,0),
||K_Nu_N||_2^2=L/M^t.                              (4.10)
```

Therefore, for every reader with `||y_N||_2^2<=B`, including readers which
are allowed to inspect the entire directing source,

```text
|<y_N,K_Nu_N>|
 <=sqrt(B)||K_Nu_N||_2
 =sqrt(BL/M^t)
 =O_B(M^(1/4-t/2))->0.                             (4.11)
```

No choice, polarization, or source conditional expectation can produce the
desired fixed `rho>0` without making the reader norm diverge.  The exact
global pair-coherence ratio is correspondingly

```text
||sum_(bold e)K_Nv_(bold e)||_2^2
   /[M^(t/2)A_pair]
 =M^(-t/2).                                        (4.12)
```

All the critical mass is locked on tuples with one repeated edge.  The
internally injective arm trace is zero.

---

## 5. Spectral meaning of the obstruction

Let `V` be the source shift.  For every selected edge,

```text
V^n b_(e,0)=b_(e,n),
<b_(e,0),V^n b_(f,0)>=1_(e=f,n=0).                 (5.1)
```

Thus the response in (3.3) lies in the Bernoulli first chaos and has
Lebesgue, hence Rajchman, source spectrum.  The invariant source factor is
only the constants, while every `K_Nv_(bold e)` in (3.3) is centered.
Consequently every invariant reader is orthogonal to the whole protected
response sector.

This is exactly why the following inference is false:

```text
Pi invariant under theta -> S_*theta
 -> theta is invariant or its response can be invariantly averaged.     (5.2)
```

The law of a traveling coefficient field is invariant.  Orbit-averaging
the source coefficients sends them to zero.  Intertwining (1.6) faithfully
transports this continuous spectrum; it does not turn the selected diagonal
code into the full Cartesian flat.

The bounded reader in (4.6) also travels.  Its formula is uniform and its
`L-infinity` bound is independent of `N`, but it is not an invariant source
function and it is rebuilt from the current matching catalogue.  Source
stationarity licenses its translates, not its identification with one
fixed inherited graph mark through a moving hierarchy.

---

## 6. Physical provenance firewall

The construction above is fully realizable as one stationary probability
system.  Taking the product of independent `(N,t)` blocks places all tested
sizes in one countable-alphabet Bernoulli shift.  For every fixed block,
the arm law, source, countable replica extension, proper faces, covariance,
trace, and reader bounds are exact.

It deliberately lacks two tags required by the Rokhlin route.

1. **Separated graph origin.**  The nonproduct law `rho_N` is a stationary
   proper-face joining of Bernoulli role shifts, but it is not a
   pairwise-separated off-diagonal cluster of powers of its Bernoulli
   marginal.  That marginal mixes of all orders.  Producing this
   nonproduct law as such a cluster would itself be a counterexample.
2. **Persistent payload chronology.**  The matching `S_N`, the block read by
   `v_(bold e)`, and the mark (4.6) are selected for the current `N`.  They
   are not proved to be the persistent copies of one fixed marked
   nonproduct graph response through the R-425/R-519 hierarchy.  Embedding
   all blocks in one stationary alphabet does not repair this moving-test
   defect.

Hence the model does not refute the actual marked graph lower-frame lemma.
It proves that the de Finetti conclusions, even supplemented by exact
stationary source covariance and a critical bounded marked response, cannot
prove that lemma without a new origin statement.

In particular, one may not take the external R-749 anchor mark, condition it
onto the post-limit source, and call the resulting function inherited.  To
use such a reader one must prove on the same physical row and limit order
that its response equals the original DER scalar up to `o(1)`, and that its
polarization remains in the protected payload catalogue.  That would
reimport the still-open anchor/chronology and payload-stability theorem.

The exact route-A ledger is therefore

```text
protected proper faces
 -> proper marginals of theta product Pi-a.s.;             PROVED

Pi invariant
 -> source/arm Koopman intertwining;                        PROVED

those facts + critical all-equal trace + bounded source mark
 -> bounded full-Cartesian reader lower frame;              FALSE
                                                               abstractly

actual fixed marked separated one-T graph response
 -> same-compiler reader with |<y_N,K_Nu_N>|>=rho;           OPEN.
```

The last line is exactly the origin-sensitive marked graph lower-frame gate,
not a consequence of source spectral theory alone.  No multiple-mixing
theorem and no graph counterexample is obtained.
