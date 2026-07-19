# R-785: finite-depth literal graph cycles do not supply infinite consistency

## 0. Verdict

The exact ternary recursion can be unrolled into a binary leaf average.  If
that average has a nonzero norm, Hilbert-space energy forces a positive
density of nontrivial cross terms between two branch paths.  The cross term
has a rigid antidiagonal slope: if the leaf labels differ by `n`, then the
outer source translate changes by `n` while the second-slot payload changes
by `-2n`.

This does not turn the term into a fixed-test twofold correlation.  In the
notation below the exact surviving coefficient is

```text
<H_q(xi_L),V^n H_q(xi_(L-2n))>.                    (0.1)
```

Both tests move, and they move in the one slope which can keep their
physical gauges aligned.  A proper-face or lower-order mixing argument is
not licensed merely because the two branch paths diverge.

There is a literal graph-origin finite-depth stress.  Given any cutoff depth
`D` and any requested separation threshold `S`, take the two-lane Bernoulli
shift and one ordinary three-role graph row

```text
lambda_R=(id,T^R,T^(2R))_*mu,       R>S+2M_D+2.     (0.2)
```

Its remote law is the graph marginal

```text
nu_R=(T^R,T^(2R))_*mu,                              (0.3)
```

not the product law.  The correctly typed conditional graph map is

```text
Q_R:L2(nu_R)->L2(mu),
(Q_R a)(x)=a(T^R x,T^(2R)x).                        (0.4)
```

It is a positive unital multiplicative isometry and satisfies exactly

```text
Q_R(U tensor U)=UQ_R.                               (0.5)
```

All common translations, all three role reroots, all multiplication-orbit
commutations and every resulting parallelogram zero-holonomy identity hold
on this one graph row.

Choose one pair of bounded long-block observables `f_L,g_L` and one centered
mark

```text
h_L=f_L^2 g_L^2-1                                  (0.6)
```

after `D,R` have been fixed, with `L` much larger than every time visible up
to depth `D`.  The same `T,Q_R,f_L,g_L,h_L` are then held fixed for every
`d<=D` and every midpoint index `k in K_d`.  The exact residual is

```text
<U^(-M_d)h_L, |Q_R A_(d,k)|^2-1>
 =C_L(R-k+M_d) C_L(2R+k+epsilon_d+M_d)-1,           (0.7)

C_L(n)=int f_L^2 U^n(f_L^2)dmu.                    (0.8)
```

Long-block almost invariance makes (0.7) uniformly bounded below by a
constant independent of `d,k` on that cutoff.  It also makes every leaf
cross term, including cross terms between paths which split at the newest
digit, uniformly positive.  The ambient transformation is Bernoulli and
mixing of every order; each fixed cylinder profile is Rajchman.  Thus no
finite part of the recursion and no finite catalogue of exact graph-cycle
checks yields a quantitative decay modulus.

The limitation is binding.  The choices `R,L,f_L,g_L,h_L` depend on
`(D,S)`, and `nu_R` is a singular finite graph marginal.  There is no one
fixed observable catalogue and no one cofinal separated graph sequence on
which the residual persists.  If the constructed data are frozen and the
depth is then sent beyond their block scale, the **normalized packet
coefficient** tends to zero.  A fixed finite set of small start addresses
can retain a nonzero individual leaf coefficient, but its density in the
depth packet is `O(2^(-d))`.  R-785 is therefore an infinite-consistency
and legal-order firewall, not a graph-WOT counterexample and not a
counterexample to multiple mixing.

The remaining positive task is genuinely infinitary: transfer the
cross-energy of (0.1) through one cofinal fixed-data graph compiler, or prove
strong compact tightness of the locked-slope leaf responses.  Finite graph
origin, exact cycles and qualitative separate Rajchman decay do not perform
that transfer.

---

## 1. Exact binary-leaf expansion

Use the midpoint notation

```text
C_d=sum_(j<d)3^j,
epsilon_d=C_d mod 2,
M_d=(C_d-epsilon_d)/2,
K_d={M_d-x:x in W_(d-1)},
W_e={sum_(j<e)theta_j3^j:theta_j in {0,1}}.         (1.1)
```

Fix `1<=q<D`.  The new start digits between depths `q` and `D` form

```text
Z_(q,D)={sum_(j=q-1)^(D-2)theta_j3^j:
          theta_j in {0,1}},
|Z_(q,D)|=2^(D-q).                                 (1.2)
```

For `z in Z_(q,D)` put

```text
c_z=M_D-M_q-z,
L_z=C_D-C_q-2z
   =2c_z+epsilon_D-epsilon_q.                      (1.3)
```

Splitting the old and new start digits gives the disjoint decomposition

```text
K_D=disjoint_union_(z in Z_(q,D))(K_q+c_z).        (1.4)
```

For the antidiagonal input

```text
A_k^r(xi)=Delta^*(U^(-k) tensor U^(k+r))xi         (1.5)
```

the exponent ledger is exact:

```text
A_(k+c_z)^(epsilon_D)(xi)
 =U^(-c_z)A_k^(epsilon_q)((I tensor U^(L_z))xi).   (1.6)
```

Let `Q` intertwine the remote and source actions and define

```text
Phi_k^r(xi)=|QA_k^r(xi)|^2-int|QA_k^r(xi)|^2,
H_d(xi)=|K_d|^(-1)sum_(k in K_d)Phi_k^(epsilon_d)(xi).
                                                               (1.7)
```

Covariance and (1.4)--(1.6) yield the complete leaf expansion

```text
H_D(xi)=2^(-(D-q)) sum_(z in Z_(q,D))
          V^(-c_z)H_q((I tensor U^(L_z))xi).        (1.8)
```

For `m_D=V^(-M_D)m`, the corresponding marked scalar is

```text
<m_D,H_D(xi)>
 =2^(-(D-q)) sum_z
   <V^(-(M_q+z))m,H_q((I tensor U^(L_z))xi)>.       (1.9)
```

The mark indices in (1.9) form a diffuse Cantor packet.  This alone does
not give Blum--Hanson decay because the tests move with the same `z`.

### 1.1 The exact branch cross term

Put

```text
x_z=V^(-c_z)H_q(xi_(L_z)),
xi_L=(I tensor U^L)xi.                             (1.10)
```

If `w-z=n`, then

```text
c_z-c_w=n,                 L_w=L_z-2n,             (1.11)
<x_z,x_w>=<H_q(xi_(L_z)),V^n H_q(xi_(L_z-2n))>.   (1.12)
```

This is the precise cross term produced by two diverging paths.  It is not
`<a,V^n b>` for fixed `a,b`.  A formal half-slope family

```text
H_q(xi_L)=V^((L-delta)/2)h                         (1.13)
```

on the one parity class in (1.3) makes all physical leaves `x_z` equal and
makes (1.12) equal `||h||_2^2`.  Formula (1.13) is not asserted to have one
cofinal graph-cluster realization.  Section 3 realizes it approximately on
every prescribed finite branch tree by a literal graph row.

---

## 2. What persistent barycenter energy really gives

The following Hilbert-space extraction is exact and useful.

### Lemma 2.1 (positive-density far cross energy)

Let `N_D=2^(D-q)`, suppose `||x_z||<=B`, and suppose

```text
||N_D^(-1)sum_z x_z||>=eta>0                       (2.1)
```

along a cofinal set of depths.  Then, after discarding finitely many
depths, a positive proportion depending only on `eta/B` of the ordered
pairs `(z,w)` obey

```text
Re<x_z,x_w>>=eta^2/4.                              (2.2)
```

Moreover such pairs can be chosen with `|w-z|->infinity`.

**Proof.**  Expanding the squared norm in (2.1) gives

```text
N_D^(-2)sum_(z,w)Re<x_z,x_w>>=||N_D^(-1)sum_zx_z||^2
 >=eta^2.                                          (2.3)
```

Every summand is at most `B^2`.  If `p_D` is the proportion at least
`eta^2/4`, then

```text
eta^2<=p_DB^2+(1-p_D)eta^2/4,                      (2.4)
```

so `p_D` has a fixed positive lower bound.

Balanced ternary representation is unique.  For any fixed `A`, the number
of ordered pairs with `|w-z|<=A` is at most

```text
(2A+1)N_D.                                         (2.5)
```

Indeed, for each allowed difference and each `z` there is at most one
`w`.  Its proportion is `O_A(N_D^(-1))`.  Hence the positive-density set in
(2.2) contains pairs whose difference escapes.  QED.

A nonzero marked scalar implies (2.1) with
`eta=|<m_D,H_D>|/||m||_2`.  Lemma 2.1 therefore does force many far branch
cross terms.  The gain stops at (1.12): far path difference does not freeze
either branch test.

### 2.2 Why rerooting does not make (1.12) a proper face

The conditional square in (1.7) is a relative two-replica object.  A
product of two such squares in (1.12) is a relative four-replica object.
Rerooting changes which common coordinate is used as the anchor, but it
does not delete one full remote packet.  Centering subtracts the product of
the two individual square means; it does not turn the surviving full-top
cross response into a proper-role moment.

At one deterministic multiplicative graph row the cross term can be
expanded as an ordinary four-factor source correlation.  At the limiting
conditional operator, however, `|QA|^2` is not the WOT limit of the finite
graph squares.  Spatializing the product of two conditional squares
requires four synchronized graph replicas.  The result is again a full-top
term, not a lower-order face merely because the two branch addresses are
different.  This is the precise typing obstruction behind (1.12).

---

## 3. A literal finite-depth graph construction

Let `(X,mu,T)` be the two-lane Bernoulli shift with independent fair signs

```text
(X_j,Y_j)_(j in Z).                                 (3.1)
```

Write `Uu=u o T`.  Given `D,S`, choose

```text
R>S+2M_D+2.                                        (3.2)
```

Use the graph joining and graph marginal in (0.2)--(0.3).  The map `Q_R`
in (0.4) is correctly normed on `L2(nu_R)`.  It must not be treated as a
bounded diagonal-restriction map from `L2(mu tensor mu)`.  On its actual
domain it obeys, for bounded `a,b`,

```text
Q_R(1)=1,
Q_R(ab)=(Q_Ra)(Q_Rb),
Q_R(conjugate(a))=conjugate(Q_Ra),
||Q_Ra||_(L2(mu))=||a||_(L2(nu_R)),
Q_R(U tensor U)=UQ_R.                              (3.3)
```

Common translation of `(0,R,2R)` and rerooting at its three roles give

```text
(0,R,2R),       (-R,0,R),       (-2R,-R,0).        (3.4)
```

They are the same graph law in three anchor charts.  Since every reader is
ordinary multiplication on one orbit, all orbit multipliers commute.  In
particular every four-edge parallelogram word has zero holonomy before any
limit is taken.

### 3.1 Long-block observables

Let

```text
S_L^X=sum_(j=1)^L X_j,
phi_K(t)=sign(t)min(|t|,K),
K= floor(sqrt(L)),
sigma_L^2=int phi_K(S_L^X)^2 dmu,
f_L=phi_K(S_L^X)/sigma_L.                          (3.5)
```

Define `g_L` by the same formula on the independent `Y` lane.  Symmetry
gives zero means and

```text
||f_L||_2=||g_L||_2=1.                             (3.6)
```

The central limit theorem and bounded convergence give constants
`0<c_0<C_0<infinity` such that, for all sufficiently large `L`,

```text
c_0 sqrt(L)<=sigma_L<=C_0 sqrt(L),
||f_L||_infinity+||g_L||_infinity<=C_0.             (3.7)
```

The clipping map is one-Lipschitz.  For `|n|<=L`, cancellation of the
overlapping block coordinates gives

```text
||U^n f_L-f_L||_2+||U^n g_L-g_L||_2
 <=C sqrt(|n|/L).                                  (3.8)
```

Set

```text
h_L=f_L^2g_L^2-1.                                  (3.9)
```

The lanes are independent, so `h_L` is centered.  Moreover

```text
||h_L||_2^2=(int f_L^4)^2-1 ->gamma_*>0,           (3.10)
```

because `phi_1(Z)^2` is nonconstant for a standard Gaussian `Z`.

Choose `L` after `D,R` so large that (3.7)--(3.10) hold and every error in
(3.8) for `|n|<=2R+2M_D+2` is smaller than a prescribed `eta`.  After this
choice, the data are fixed simultaneously for the entire cutoff tree.

### 3.2 Exact residual formula

For `d<=D`, `k in K_d`, put

```text
A_(d,k)(y,z)=(U^(-k)f_L)(y)(U^(k+epsilon_d)g_L)(z).
                                                               (3.11)
```

The literal graph pullback is

```text
Q_RA_(d,k)
 =(U^(R-k)f_L)(U^(2R+k+epsilon_d)g_L).             (3.12)
```

Independence of the two lanes gives

```text
int|Q_RA_(d,k)|^2dmu=1.                            (3.13)
```

Define

```text
C_L(n)=int f_L^2 U^n(f_L^2)dmu.                    (3.14)
```

Expanding the two independent lanes proves exactly

```text
a_(d,k)
 :=<U^(-M_d)h_L,|Q_RA_(d,k)|^2-1>
 =C_L(R-k+M_d)C_L(2R+k+epsilon_d+M_d)-1.           (3.15)
```

Equations (3.8)--(3.10) imply, uniformly for the finite set
`d<=D,k in K_d`,

```text
a_(d,k)=||h_L||_2^2+o_(L->infinity;D,R)(1).        (3.16)
```

Thus `L` can be chosen so that

```text
a_(d,k)>=gamma_*/3
       for every d<=D and every k in K_d.          (3.17)
```

Because of (3.2), the three physical role times

```text
-M_d,       R-k,       2R+k+epsilon_d             (3.18)
```

are pairwise more than `S` apart for every displayed term.  Hence the
stress does not hide a finite-row collision.

### 3.3 The far leaf cross survives

At the top depth put

```text
Y_k=|Q_RA_(D,k)|^2-1,       k in K_D.              (3.19)
```

The same estimate gives

```text
sup_(k in K_D)||Y_k-h_L||_2=o_(L->infinity;D,R)(1). (3.20)
```

Consequently every pair satisfies

```text
<Y_k,Y_l>=||h_L||_2^2+o(1).                        (3.21)
```

Choose two leaves whose paths differ at the newest available digit.  Their
index difference is at least `(3^(D-2)+1)/2`, yet (3.21) remains positive.
For the multiplicative graph map the cross term is the centered four-factor
correlation

```text
int [U^(R-k)f_L^2 U^(2R+k+epsilon_D)g_L^2-1]
    [U^(R-l)f_L^2 U^(2R+l+epsilon_D)g_L^2-1] dmu.  (3.22)
```

This is the finite graph realization of the locked-slope cross term
(1.12).  All times can be made numerically enormous and all graph identities
remain exact.  Qualitative fourfold mixing does not give a uniform estimate
because `f_L,g_L` were chosen after the cutoff and after `R`.

### 3.4 What happens when the finite data are really frozen

The scope loss can be quantified without invoking a rate of Bernoulli
mixing.  Freeze `R,L,f_L,g_L,h_L` and now let `d` grow.  Write

```text
x=M_d-k in W_(d-1).                                 (3.23)
```

Then (3.15) becomes

```text
a_(d,k)=C_L(R+x)C_L(2R+C_d-x)-1.                   (3.24)
```

Because `f_L` is a function of one block of length `L`, independence gives

```text
C_L(n)=1                  whenever |n|>=L.          (3.25)
```

Uniformly over `x in W_(d-1)`,

```text
2R+C_d-x>=2R+C_d-C_(d-1)=2R+3^(d-1).              (3.26)
```

Hence the second factor in (3.24) is one for every leaf at all sufficiently
large depths.  The first factor can differ from one only when

```text
x<L-R.                                              (3.27)
```

There are at most `max(L-R,0)` such integer addresses, independently of
`d`, while `|K_d|=2^(d-1)`.  Therefore

```text
|K_d|^(-1)sum_(k in K_d)|a_(d,k)| ->0.             (3.28)
```

This is the exact fixed-data conclusion needed for the scope statement.
It would be false to claim that every individual leaf vanishes: for example
the address `x=0` keeps the first displacement equal to `R`.  What vanishes
is its weight, and the weight of every other bounded exceptional address,
in the normalized packet.  The finite-cutoff construction obtains a
uniformly positive **density** only by choosing the block scale after `D`
and `R`.

---

## 4. Infinite paths and why divergence alone does not close the gate

Equip the finite leaf set with uniform measure.  Persistent barycenter
energy gives, by Lemma 2.1, a positive probability of large cross energy for
two independent random paths.  Passing to the Cantor path space preserves
the combinatorial statement after subsequence extraction: almost every two
independent paths differ infinitely often, and their ternary displacement
escapes along the successive differing levels.

What does not pass automatically is a fixed Hilbert test.  The response at
level `D` is a triangular array

```text
x_(D,z)=V^(-c_(D,z))H_q(xi_(L_(D,z))).             (4.1)
```

There is no established norm-tight terminal random variable
`x_infinity(path)` whose finite-level values converge strongly.  Weak
compactness only produces path- and subsequence-dependent weak limits, and
the scalar product is not jointly weakly continuous.  The identity

```text
e_n=V^(-n)e,       h_n=e_n,       <e_n,h_n>=||e||^2 (4.2)
```

is the elementary Hilbert firewall; (1.12) is its correctly typed
locked-slope version.

Infinitely many branch divergences therefore do not by themselves expose a
proper joining face.  Each cross term still contains both complete
conditional-square packets.  To turn path divergence into orthogonality one
must first prove one of:

```text
strong norm tightness of the path-response family;
a fixed finite response channel valid on the whole Cantor boundary;
an exact same-row release which deletes one full packet;
a cofinal graph-origin transfer uniform over the selected cross catalogue.
                                                               (4.3)
```

These are genuinely stronger than finite graph-cycle consistency.

---

## 5. Scope and remaining gate

The construction has all of the following properties at every prescribed
finite cutoff.

```text
one Bernoulli Z-action, mixing of every order;                 YES
one literal three-role graph row;                             YES
row separation greater than arbitrary prescribed S;          YES
correct remote graph law nu_R;                                YES
positive unital multiplicative graph map Q_R;                 YES
Q_R(U tensor U)=UQ_R;                                         YES
all role reroots/common translations/graph cycles;             YES
one fixed bounded data set for all d<=D and k in K_d;          YES
uniformly positive midpoint residual and far cross energy;     YES
each fixed correlation profile separately Rajchman;           YES
one data set independent of D,S;                                NO
product remote marginal at the finite row;                      NO
one cofinal fixed-data graph-WOT obstruction;                   NO
counterexample to multiple mixing;                              NO.
```

The finite construction rules out a proof which takes a finite set of
graph identities, invokes qualitative mixing without a uniformity source,
and concludes a depth-uniform scalar bound.  It does not rule out an
infinitary proof using the fixed-data cofinal chronology.

The sharpened open target is

### `G_infinite-branch-graph-consistency/transfer`

For one fixed payload, mark and cofinal separated graph compiler, use the
same-row origin identities uniformly on the positive-density far cross
catalogue forced by Lemma 2.1.  Prove either strong compact tightness of the
locked-slope responses, or transfer one complete cross term to a licensed
proper-face/lower-order endpoint without replacing the fixed cofinal data by
cutoff-dependent long blocks.

No such transfer is proved here.  No universal multiple-mixing theorem and
no graph-origin counterexample is claimed.

## Frozen input

```text
r781_antidiagonal_midpoint_graph_release_attack.md
```
