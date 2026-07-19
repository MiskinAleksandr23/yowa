# R-759: graph homomorphisms, Jensen loss, and the moving-test firewall

## 0. Verdict

Actual finite off-diagonal graph maps have an exact algebraic property which
is absent from an arbitrary stationary joining.  If

```text
Phi_p(x)=(T^(p_1)x,...,T^(p_r)x),                   (0.1)
```

then pullback on every declared bounded representative algebra is a unital
star-homomorphism:

```text
A_p(FG)=A_p(F)A_p(G),
A_p(conjugate(F))=conjugate(A_pF).                  (0.2)
```

This property does not pass through an ordinary weak graph limit as
multiplicativity of the limiting Markov operator.  Even powers of one
Bernoulli shift converge weakly to expectation on constants.  For a
centered sign `f`, every finite map has zero Jensen defect, while the limit
has the maximal defect

```text
K(f^2)-(Kf)^2=1.                                   (0.3)
```

Protected separated replicas record the product of the weak limits; a
same-map diagonal records the weak limit of the products.  Their difference
is precisely conditional covariance/Jensen loss.  Graph multiplicativity
does not bound that loss quantitatively.

There is a literal one-`T` moving-test firewall, not merely a stationary
proper-product model.  On the fair Bernoulli shift, choose all graph times
pairwise separated.  Then:

1. every predeclared finite cylinder algebra, every product identity in it,
   and every fixed protected-replica coefficient is eventually **exactly**
   the required product coefficient;
2. with one fixed protected full-top payload, the derived mark obtained by
   pulling that payload back from both completed arms has marked response
   one, but is not previsible before the arms are replicated;
3. dually, one fixed previsible source mark has response one to a moving
   target decoder, but that decoder escapes every predeclared protected
   payload catalogue; and
4. in both cases the canonical source operator of the fixed-test limit is
   expectation on constants, so the proposed source reader has response
   zero.

Thus no quantitative Jensen, multiplicative-domain, or comultiplication
constraint strong enough for `G_match-plane` follows from (0.2) plus all
fixed finite-algebra graph identities.  Moving-test control is the missing
input.  A sufficient estimate is strong/response-norm convergence on the
actual moving marked catalogue, but that is a reformulation of the open
same-row chronology and payload-stability gate, not a consequence of
finite graph multiplicativity.

The firewall has genuine pairwise-separated Bernoulli graph rows and fixed
payload formulas.  Its positive mark is either derived after the protected
arms are present or its decoder moves with the row.  It therefore does not
refute a theorem using one fixed inherited previsible mark **and** one
stable protected payload catalogue on the same recursive chronology.  No
multiple-mixing theorem and no graph counterexample is claimed.

---

## 1. What survives a graph limit

At a finite stage, (0.2) is pointwise and exact.  There is a typing caveat:
for `r>=2`, a graph is singular relative to `mu^r`, so `A_p` is naturally
defined on chosen bounded representatives (in particular cylinder
algebras), not on the whole `L-infinity(mu^r)` quotient independently of
representatives.  The completed joining and its Markov operator become
well-defined only after the weak graph limit.

Let

```text
lambda(dx,dy)=mu(dx)kappa_x(dy),
(KF)(x)=int F(y)kappa_x(dy)                         (1.1)
```

be such a completed anchor/remote limit.  Then `K` is positive, unital and
contractive.  Its Jensen covariance is

```text
Gamma_K(F,G)
 =K(conjugate(F)G)-conjugate(KF)KG,                 (1.2)

D_K(F)=Gamma_K(F,F)>=0.                             (1.3)
```

At every finite graph map the corresponding pointwise `Gamma` is zero.
Weak convergence does not pass the product of two weakly convergent
pullbacks, so it gives no estimate on (1.2).

### Proposition 1.1 (Jensen defect is lost strong norm)

Let `U_n` be state-preserving star-homomorphisms which act isometrically on
`L2`, and assume

```text
U_nF -> KF                       weakly in L2.       (1.4)
```

Then

```text
lim_n ||U_nF-KF||_2^2
 =||F||_2^2-||KF||_2^2
 =int D_K(F)dmu.                                    (1.5)
```

#### Proof

Expand the square.  Isometry gives `||U_nF||_2=||F||_2`, and weak
convergence tested against the fixed vector `KF` gives

```text
<U_nF,KF> -> ||KF||_2^2.
```

This proves the first equality.  State preservation in (1.1) gives

```text
int K(|F|^2)dmu=||F||_2^2,
```

which proves the second.  QED.

For multi-role graph pullbacks the global `L2(mu^r)` isometry statement is
not correctly typed before completion.  On any fixed Bernoulli cylinder
algebra whose shifted coordinate supports are disjoint, the same norm
identity holds exactly, which is all the firewall below uses.

Equation (1.5) has the opposite force from the desired conclusion.  A
large limiting Jensen defect says that finite graph images stay a large
strong distance from the canonical source image.  No rate of weak
convergence reduces it.

### 1.1 Fixed replica identities

Suppose two protected graph arms use separated finite maps `A_a,A_b`.  For
fixed bounded arm tests `F,G`, the protected construction can give

```text
lim <A_aF,A_bG>=<KF,KG>.                            (1.6)
```

In contrast, the same-map diagonal is

```text
A_a(conjugate(F)G)=conjugate(A_aF)A_aG             (1.7)
```

and its weak limit is `K(conjugate(F)G)`.  Equations (1.6)--(1.7) differ
by (1.2).  Both are lawful fixed-test limits, but they use different
replica chronologies.  There is no comultiplication identity identifying
them unless `F` lies in the multiplicative domain of `K`.

The quantitative Schwarz bound

```text
|Gamma_K(F,G)|^2<=D_K(F)D_K(G)                     (1.8)
```

is an upper bound after the defects are known.  It supplies neither small
defects nor a lower frame.

---

## 2. Literal Bernoulli graph rows

Let `T` be the two-sided fair Bernoulli shift and let

```text
f(x)=x_0,              E f=0,             f^2=1.   (2.1)
```

Fix `t>=2`.  For `n>=1`, one remote complete arm is the graph map

```text
B_nF(x)=F(T^n x,T^(2n)x,...,T^(tn)x),              (2.2)
```

and a two-arm protected row is

```text
C_nG(x)=G((T^(in)x)_(1<=i<=t),
          (T^((t+i)n)x)_(1<=i<=t)).                (2.3)
```

All displayed times and all their pairwise gaps escape.  Since the
Bernoulli shift mixes of all orders, the completed fixed-test laws are

```text
(x,(T^(in)x)_i) -> mu tensor mu^t,
C_n -> mu^(2t).                                     (2.4)
```

The canonical anchor-to-arm operator and protected source are therefore

```text
KF=E_(mu^t)F,
Pi=delta_(mu^t).                                    (2.5)
```

Every centered full-arm test is killed by `K`.

The Bernoulli statement is stronger on finite cylinder catalogues.  If all
source and target cylinder supports lie in `[-R,R]` and

```text
n>2R,                                               (2.6)
```

then the translated support intervals around
`0,n,2n,...,2tn` are pairwise disjoint.  Every joint moment in that finite
catalogue is exactly its product value, not merely close to it.  At the same
time (0.2) holds pointwise for every bounded cylinder representative.

Thus one may pass any prescribed sequence of finite algebra audits: at
stage `d`, first freeze its finite support radius `R_d`, then choose
`n_d>2R_d` and beyond all previous separation thresholds.  The moving tests
below are selected outside that frozen algebra.

---

## 3. Firewall I: fixed payload, nonprevisible derived mark

On one arm put the fixed full-top payload

```text
F(y_1,...,y_t)=product_(i=1)^t f(y_i).             (3.1)
```

On the two physical arms of (2.3), write

```text
X_n=product_(i=1)^t f(T^(in)x),
Y_n=product_(i=1)^t f(T^((t+i)n)x).                (3.2)
```

They are independent fair signs.  Define the derived mark

```text
m_n=X_nY_n.                                         (3.3)
```

It uses one fixed rolewise product formula and satisfies

```text
||m_n||_infinity=1,
E[m_n X_nY_n]=1                                    (3.4)
```

for every `n`.  Moreover the sign table

```text
(m_n,(f(T^(jn)x))_(1<=j<=2t))                      (3.5)
```

has product law on every proper subfamily: its only nontrivial character
relation uses the mark and all `2t` role signs.

This is a literal pairwise-separated one-`T` graph row, and the arm payload
formula (3.1) is fixed.  The mark, however, is formed from both completed
protected arms.  It is not present before the arms are replicated and is
not a fixed extra graph role.

Under the canonical source (2.5), every source-measurable mark is a
constant.  Since `EF=0`, for every bounded source mark `m_src`,

```text
E[m_src F(Y^0)F(Y^1)]=0,                            (3.6)

E[(m-m_src)F(Y^0)F(Y^1)]=1.                        (3.7)
```

There is no alternative nontrivial conditional-iid source hidden in the
product arm pair.  If

```text
mu^t tensor mu^t=int theta tensor theta dPi(theta),
```

then for every member `h` of a countable determining algebra,

```text
int |theta(h)-mu^t(h)|^2dPi(theta)=0.
```

Hence `theta=mu^t` almost surely.  Enlarging the source only adds variables
independent of the arms and cannot make the derived parity mark previsible.

Thus the exact response-norm adaptation required by `G_match-plane` fails
by one.  Finite graph multiplicativity explains (3.4), but it cannot turn a
post-arm derived mark into a previsible directing-source mark.

This is a moving mark on the original source even though its formula is a
fixed function of the output roles.  It is the chronology firewall, not a
bad unmarked graph cluster: the unmarked graph law converges to product
exactly as it should for a Bernoulli shift.

---

## 4. Firewall II: fixed previsible mark, moving decoder

The movingness can be transferred from the mark to the target payload.
Choose distinct fixed integers `c_1,...,c_t` and put

```text
r(x)=product_(i=1)^t f(T^(c_i)x).                  (4.1)
```

This is one fixed bounded, centered, previsible source mark.  At graph row
`n`, define target-role decoders

```text
g_(n,i)=f o T^(c_i-in),
F_n(y_1,...,y_t)=product_i g_(n,i)(y_i).            (4.2)
```

The graph homomorphism gives the exact identity

```text
B_nF_n=r,
E[r B_nF_n]=1.                                     (4.3)
```

Each `F_n` is a bounded centered full-role product with unit norm.  But its
role cylinder locations escape with `n`.  The canonical fixed-test operator
in (2.5) gives

```text
KF_n=E F_n=0,               <r,KF_n>=0.            (4.4)
```

There is no contradiction with weak convergence: (2.4) is pointwise in
the fixed test `F`, not uniform over the moving sequence `F_n`.

The protected two-arm version is equally sharp.  Use in arm zero the
decoders `f o T^(c_i-in)` and in arm one the decoders
`f o T^(c_i-(t+i)n)`.  Both graph pullbacks equal `r`, so their finite-row
cross coefficient is one, while both canonical source images are zero.

This firewall keeps the source mark genuinely fixed and previsible.  What
fails is protected payload stability: the decoders are not in any fixed
finite orbit window or predeclared bounded cell-projective catalogue.
Choosing them after the row index exactly undoes the separating graph
times.

Together, Sections 3 and 4 show that graph multiplicativity can preserve a
unit response by placing the moving dependence on either side of the
compiler.  `G_match-plane` needs both sides simultaneously typed: the mark
must be inherited before replication and the polarized payload must remain
in the stable protected catalogue.

---

## 5. Why no fixed finite algebra audit detects the defect

Let `mathcal A_d` be any finite Bernoulli cylinder algebra declared before
choosing the active row.  It has a finite coordinate radius `R_d` after a
harmless common enlargement.  Choose `n_d>2R_d` and beyond every earlier
gap threshold.  Then:

```text
all graph star-identities on mathcal A_d hold exactly;
all fixed source/arm joint moments factor exactly;
all fixed protected two-arm moments factor exactly;
all pullback product and conjugation identities hold exactly.           (5.1)
```

After that choice, the decoder (4.2) uses target coordinates near
`-in_d`, outside `mathcal A_d`, and still satisfies (4.3).  Alternatively,
the fixed output mark of Section 3 pulls back to a source function involving
the newly chosen graph coordinates and still satisfies (3.4).

Hence every finite collection of star-polynomial, moment, replica, and
proper-face identities may be included before diagonal selection.  The
moving response then escapes that collection.  Enlarging the next finite
algebra merely moves the next decoder farther out.

This is stronger than saying that qualitative mixing has no uniform rate.
For the fixed catalogues in (5.1), the Bernoulli errors are already zero.
The failure is the order of quantifiers:

```text
for every fixed finite catalogue, choose a good row;
```

does not imply

```text
choose one row which is good for the response test selected from that row.
```

---

## 6. Exact quantitative handoff

Suppose an actual physical compiler has graph pullback `B_d`, completed
source operator `K_d`, a previsible reader `y_d`, and a moving protected
payload `U_d`.  The elementary estimate

```text
|<y_d,B_dU_d>-<y_d,K_dU_d>|
 <=||y_d||_2 ||B_dU_d-K_dU_d||_2                  (6.1)
```

shows what would suffice.  One may replace the full norm on the right by
the weaker response seminorm actually paired with `y_d`.  A protected
two-arm version asks for the analogous cross-replica estimate.

For a fixed isometric graph sequence, Proposition 1.1 identifies the
limiting squared norm in (6.1) with Jensen defect.  For a moving payload,
even that fixed-test identity is unavailable.  The Bernoulli decoder has

```text
||B_nF_n-KF_n||_2=||r||_2=1.                       (6.2)
```

No subsequence or faster fixed-test mixing rate changes (6.2).

Therefore a useful positive lemma would have to prove directly, from the
actual fixed marked R-425/R-749 chronology, that the response seminorm in
(6.1) is `o(1)` and that the chosen polarization stays in the R-733
protected catalogue.  Calling this a quantitative multiplicative defect
does not make it follow from (0.2); it is exactly the unproved same-row
moving-test transfer.

The route-D ledger is

```text
finite graph origin
 -> exact star-homomorphism on fixed representatives;          PROVED

fixed protected replica catalogue
 -> fixed-test comultiplication identities;                    PROVED

those identities
 -> small Jensen/multiplicative defect of the completed K;      FALSE

all fixed finite algebra identities
 -> response transfer for a row-dependent mark/decoder;        FALSE

actual inherited previsible mark + stable protected payload
 -> quantitative same-row reader / G_match-plane;              OPEN.
```

The two Bernoulli firewalls are literal graph-map stresses for the failed
soft implications.  Neither supplies a nonproduct off-diagonal cluster or
violates mixing of any order.  No multiple-mixing theorem and no
counterexample is obtained.
