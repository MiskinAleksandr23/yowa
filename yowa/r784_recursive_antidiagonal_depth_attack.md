# R-784: recursive complement depths do not by themselves compactify the antidiagonal square

## 0. Verdict

There is an exact two-branch recursion for the midpoint indices.  With the
canonical orientation in which the newest digit of the start is zero,

```text
K_(d+1)=(K_d+a_d) disjoint_union (K_d+b_d),          (0.1)
a_d=M_(d+1)-M_d=C_d+epsilon_d,
b_d=a_d-3^(d-1)=C_(d-1)+epsilon_d.                  (0.2)
```

Here

```text
C_d=sum_(j<d)3^j,   epsilon_d=C_d mod 2=d mod 2,
M_d=(C_d-epsilon_d)/2.                              (0.3)
```

The recursion is not a closed averaging recursion for one fixed payload.
If `Q` intertwines the remote and source Koopman operators and

```text
A_k^r(xi)=Delta^*(U^(-k) tensor U^(k+r))xi,
H_d(xi)=|K_d|^(-1)sum_(k in K_d)
        (|Q A_k^(epsilon_d)(xi)|^2-int|Q A_k^(epsilon_d)(xi)|^2), (0.4)
```

then exactly

```text
H_(d+1)(xi)
 =1/2 V^(-a_d)H_d((I tensor U^(3^d))xi)
 +1/2 V^(-b_d)H_d((I tensor U^(3^(d-1)))xi).        (0.5)
```

Thus both children change the second tensor slot by a new, diverging
translation.  For `xi=f tensor g`, these are the payloads
`f tensor U^(3^d)g` and `f tensor U^(3^(d-1))g`.  For a symmetric
finite-projective `xi`, the same formula holds for the whole tensor; one
must not silently replace `(I tensor U^L)xi` by a symmetric translate.

There is a rigorous positive compactness lemma.  If the two moving branch
families on the right of (0.5) are norm precompact in `L2`, then mixing of
the marked source makes the marked scalar tend to zero.  The same is true
if they are uniformly bounded and asymptotically invariant under `V`.
This is a specialization of the already frozen R-771 strong compact-tight
branch, not a new origin theorem.

No arrow from literal graph provenance to either hypothesis was found.
The sets `K_d` are not Folner: translation by one retains exactly half of
their points.  The R-666 Haar anti-diagonal has Fourier coefficient one on
every sampled diagonal and therefore survives every recursion (0.1), even
though each coordinate section is Rajchman.  Its reflection operator fails
the commuting multiplication-orbit identity of a genuine one-`T` model,
so it is a sharp stress against every proof using only the recursion and
separate mixing, not a graph counterexample.

Actual same-`T` graph approximants do have the missing multiplicative
identity before the graph limit.  But they converge only weakly on each
fixed input; weak convergence is not uniform on the branch payloads in
(0.5), and conditional squares are not weakly continuous.  A Bernoulli
moving-vector example and a uniformly bounded finite-cutoff construction
make both failures quantitative.  The latter works at every prescribed
finite number of depths but chooses its fixed observables after that cutoff;
it therefore does not provide one cofinal counterexample.

The sharpened sufficient target is
`G_recursive-branch-graph-compactness/transfer`: retain the common finite
graph row and its multiplicative one-`T` identities uniformly over the two
moving payload branches, and obtain either strong compact tightness /
asymptotic invariance or an exact licensed same-row release.  This target is
open.  No universal multiple-mixing theorem and no counterexample is
claimed.

---

## 1. Exact complement and midpoint recursion

Let

```text
W_d={sum_(j<d)w_j3^j:w_j in {0,1}}.                 (1.1)
```

Complementation of all digits is the fixed-point-free involution

```text
s -> C_d-s.                                         (1.2)
```

Every edge has one endpoint whose newest digit `w_(d-1)` is zero.  Use that
endpoint as its canonical start.  It lies in the naturally embedded copy
`W_(d-1) subset W_d`, and hence

```text
K_d={M_d-x:x in W_(d-1)},          |K_d|=2^(d-1).   (1.3)
```

For `k=M_d-x`, the two endpoint times are

```text
s=M_d-k=x,
t=M_d+k+epsilon_d=C_d-x,
t-s=2k+epsilon_d.                                  (1.4)
```

The parity alternates:

```text
epsilon_(d+1)=1-epsilon_d.                          (1.5)
```

At the next depth, the canonical starts are all of `W_d`, which splits as

```text
W_d=W_(d-1) disjoint_union (W_(d-1)+3^(d-1)).       (1.6)
```

Substitution in (1.3) gives

```text
K_(d+1)
 ={M_(d+1)-x:x in W_(d-1)}
  disjoint_union
  {M_(d+1)-3^(d-1)-x:x in W_(d-1)}
 =(K_d+a_d) disjoint_union (K_d+b_d),               (1.7)
```

where

```text
a_d=M_(d+1)-M_d
   =(3^d+epsilon_d-epsilon_(d+1))/2
   =C_d+epsilon_d,

b_d=a_d-3^(d-1)
   =C_(d-1)+epsilon_d.                              (1.8)
```

In particular

```text
d even: (a_d,b_d)=(C_d,C_(d-1)),
d odd:  (a_d,b_d)=(C_d+1,C_(d-1)+1),               (1.9)
a_d-b_d=3^(d-1).                                   (1.10)
```

The first packets are

```text
K_1={0},
K_2={1,2},
K_3={2,3,5,6},
K_4={7,8,10,11,16,17,19,20}.                       (1.11)
```

These values also fix the orientation convention.  Reversing an edge sends

```text
k -> -k-epsilon_d,                                  (1.12)
```

which is outside the canonical packet in general.  For a symmetric pair
payload the physical vector is unchanged by (1.12), as in R-781, but the
canonical recursion should not include both orientations.

### 1.1 The packet is not an approximate-invariance average

For `d>=2`, exactly half the elements of `W_(d-1)` have units digit zero,
and precisely those remain in `W_(d-1)` after adding one.  Therefore

```text
|K_d intersect (K_d+1)|=|K_d|/2,
|K_d symmetric_difference (K_d+1)|=|K_d|.          (1.13)
```

If `mu_d` is uniform probability on `K_d`, then

```text
||mu_d-tau_1 mu_d||_(ell1)=1                       (1.14)
```

at every depth.  Thus there is no Folner or ordinary mean-ergodic argument
which makes the recursion approximately translation invariant.  The two
copies in (1.7) are also shifted copies rather than a nested filtration of
indices.

There is a second, independent obstruction even if the boundary were
smaller.  Covariance and a direct exponent check give

```text
V Phi_k^r(xi)=Phi_(k-1)^r((I tensor U^2)xi),
V H_d(xi)=|K_d|^(-1)sum_(j in K_d-1)
             Phi_j^(epsilon_d)((I tensor U^2)xi).             (1.15)
```

Thus translating the response changes both the index packet and the
payload.  Approximate invariance cannot be inferred from a symmetric-
difference estimate alone.

---

## 2. Exact functional and marked-scalar recursion

It is important to keep an arbitrary endpoint offset while changing
gauges.  For a projective tensor `xi` put

```text
A_k^r(xi)=Delta^*(U^(-k) tensor U^(k+r))xi.         (2.1)
```

For an elementary tensor this is

```text
A_k^r(f tensor g)=(U^(-k)f)(U^(k+r)g).             (2.2)
```

Let `Q` be the fixed conditional operator of the already clustered graph
joining and assume

```text
QU^n=V^nQ.                                          (2.3)
```

For every integers `k,c,r,r'`, a direct exponent calculation gives

```text
A_(k+c)^r'(xi)
 =U^(-c)A_k^r((I tensor U^(2c+r'-r))xi).           (2.4)
```

Indeed both sides put the first slot at exponent `-k-c`, while the second
slot on the right is at
`k+r+2c+r'-r-c=k+c+r'`.

Take `r=epsilon_d`, `r'=epsilon_(d+1)`.  Equations (1.8)--(1.10) imply

```text
2a_d+epsilon_(d+1)-epsilon_d=3^d,
2b_d+epsilon_(d+1)-epsilon_d=3^(d-1).              (2.5)
```

Hence the two exact child identities are

```text
A_(k+a_d)^(epsilon_(d+1))(xi)
 =U^(-a_d)A_k^(epsilon_d)((I tensor U^(3^d))xi),

A_(k+b_d)^(epsilon_(d+1))(xi)
 =U^(-b_d)A_k^(epsilon_d)((I tensor U^(3^(d-1)))xi). (2.6)
```

Define the centered conditional square

```text
Phi_k^r(xi)=|Q A_k^r(xi)|^2-int|Q A_k^r(xi)|^2,
H_d(xi)=|K_d|^(-1)sum_(k in K_d)Phi_k^(epsilon_d)(xi). (2.7)
```

Covariance (2.3) and invariance of the mean under `V` turn (2.6) into

```text
Phi_(k+a_d)^(epsilon_(d+1))(xi)
 =V^(-a_d)Phi_k^(epsilon_d)((I tensor U^(3^d))xi),

Phi_(k+b_d)^(epsilon_(d+1))(xi)
 =V^(-b_d)Phi_k^(epsilon_d)((I tensor U^(3^(d-1)))xi). (2.8)
```

Averaging over (1.7) proves (0.5).  This is the strongest closed algebraic
recursion supplied by the complement geometry.  It is not a recurrence in
the single sequence `H_d(xi)`.

Let

```text
m_d=V^(-M_d)m,
c_d(xi)=<m_d,H_d(xi)>.                              (2.9)
```

Since `M_(d+1)=M_d+a_d` and `a_d-b_d=3^(d-1)`, shifting both entries of the
two scalar products in (0.5) gives

```text
c_(d+1)(xi)=1/2 <V^(-M_d)m,
                    H_d((I tensor U^(3^d))xi)>
             +1/2 <V^(-(M_d+3^(d-1)))m,
                    H_d((I tensor U^(3^(d-1)))xi)>. (2.10)
```

The first branch resets the mark to the old midpoint gauge.  The second
adds one old newest-digit scale.  In both branches the test changes at the
same time.  Ordinary mixing controls either scalar only after the test is
fixed, uniformly Rajchman, or strongly compact-tight; it does not permit a
diagonal swap in (2.10).

---

## 3. Exact sufficient compactness and invariance statements

### Lemma 3.1 (compact tests against a moving mixing mark)

Let `V` be mixing on `L2_0`, let `m in L2_0`, let `|n_d|->infinity`, and
let `C subset L2` be norm precompact.  Then

```text
sup_(h in C)|<V^(-n_d)m,h>| ->0.                   (3.1)
```

**Proof.**  Mixing gives convergence to zero for each member of a finite
`eta`-net of `C`.  The error outside the net is at most `eta||m||_2`.
First take `d` large for the finite net and then `eta` small.  QED.

Consequently either of the following is sufficient for the R-784 scalar.

1. The family `{H_d(xi):d>=1}` is norm precompact.
2. The recursive branch catalogue

   ```text
   C_rec={H_d((I tensor U^(3^d))xi),
           H_d((I tensor U^(3^(d-1)))xi):d>=1}      (3.2)
   ```

   is norm precompact.

For (2), apply Lemma 3.1 to the two terms of (2.10); both mark exponents
tend to infinity.  A fixed finite-projective sum causes no difficulty: a
finite union of precompact response catalogues remains precompact, with
the cross terms included in the definition of each full square.

More generally it is enough that every member of (3.2) have distance
`o(1)` from one fixed compact set.  If the branch responses are `o(1)` from
`E(Z|F_d)` for fixed `Z in L2` and one monotone filtration, the `L2`
martingale convergence theorem supplies precisely this strong compactness.
No such filtration or fixed terminal variable is produced by (0.5): its
payload changes by `U^(3^d)`.

This lemma is the present antidiagonal specialization of R-771's
strong-`L2` compact-tight feature branch.  It must not be advertised as a
new proof that actual graph responses are compact.

### Lemma 3.2 (uniform approximate invariance is sufficient)

Let `m` be centered, let `H_d` be uniformly bounded in `L2`, and suppose

```text
||(V-I)H_d||_2->0.                                  (3.3)
```

Then, for arbitrary integers `n_d`,

```text
<V^(-n_d)m,H_d>->0.                                 (3.4)
```

**Proof.**  Let `E` be the spectral resolution of `V` and let
`B_eta={z:|z-1|<eta}`.  Since `m` is centered and mixing has no atom at
`1` on `L2_0`, `||E(B_eta)m||_2->0` as `eta->0`.  On the complement,

```text
||E(B_eta^c)H_d||_2<=eta^(-1)||(V-I)H_d||_2.       (3.5)
```

Splitting the scalar at `B_eta` gives, uniformly in `n_d`,

```text
|<V^(-n_d)m,H_d>|
 <=sup_d||H_d||_2 ||E(B_eta)m||_2
   +||m||_2 eta^(-1)||(V-I)H_d||_2.                (3.6)
```

First choose `eta`, then `d`.  QED.

Lemma 3.2 would close each term of (2.10) if both branch families were
asymptotically invariant.  Equation (1.13) shows that this does not follow
from the averaging sets, and (0.5) supplies no other invariance estimate.

### Lemma 3.3 (sampled amplitude compactness is sufficient)

On the `L_infinity` ball of radius `B`, the centered-square map

```text
S(q)=|q|^2-int|q|^2                                (3.7)
```

obeys

```text
||S(q)-S(r)||_2
 <=2|||q|^2-|r|^2||_2
 <=2(||q||_infinity+||r||_infinity)||q-r||_2
 <=4B||q-r||_2.                                    (3.8)
```

Therefore, if a sampled amplitude catalogue `K` is norm precompact in
`L2` and uniformly bounded by `B`, then `S(K)` is norm precompact.  Every
equal-weight average of members of `S(K)` belongs to its closed convex
hull, which is compact in a Hilbert space.  (For total boundedness,
approximate `S(K)` by a finite net and its convex hull by the corresponding
finite-dimensional compact polytope.)

Apply this to the complete recursive amplitude catalogue

```text
Q A_k^(epsilon_d)((I tensor U^(3^d))xi),
Q A_k^(epsilon_d)((I tensor U^(3^(d-1)))xi),
                    d>=1, k in K_d.                (3.9)
```

Norm precompactness of (3.9), or weighted strong-`L2` compact tightness in
one uniform `L_infinity` ball, implies the branch `H`-compactness in
Lemma 3.1.  A uniformly controlled finite-dimensional approximation of
these sampled amplitudes is a concrete sufficient version of the same
condition.

For the weighted extension, fix an error `eta` and choose one compact
amplitude set with weighted mean-square distance at most `eta^2`.  Pointwise metric
projection onto the complex disk of radius `B` is `L2`-Lipschitz, so the
compact approximants may be clipped into the same `L_infinity` ball without
increasing their errors.  Cauchy--Schwarz and (3.8) then put each averaged
`H` within `4B eta` of the compact closed convex hull of the clipped
`S`-image.  Letting `eta->0` proves total boundedness of the `H` family.

This conclusion concerns only the sampled, response-weighted catalogue.
It neither says that `Q` is compact nor makes a nonzero intertwiner compact
on its invariant cyclic envelope.  R-771S rules out precisely that stronger
global compact-intertwiner inference.

### 3.4 What the Hilbert energy expansion actually produces

There is an exact gain from expanding the average, but it stops at a moving
full-top cross term.  For one fixed parity write

```text
R_k(xi)=S(Q A_0^epsilon((I tensor U^(2k))xi)).       (3.10)
```

The common-gauge identity

```text
A_k^epsilon(xi)
 =U^(-k)A_0^epsilon((I tensor U^(2k))xi)            (3.11)
```

gives

```text
Phi_k^epsilon(xi)=V^(-k)R_k(xi),

||H_d(xi)||_2^2
 =|K_d|^(-2)sum_(k,l in K_d)
      <R_k(xi),V^(k-l)R_l(xi)>.                    (3.12)
```

Assume the amplitudes have one uniform `L_infinity` bound `B`.  The diagonal
terms in (3.12) contribute at most `4B^4/|K_d|`.  For every fixed `L`, at
most `(2L+1)|K_d|` ordered pairs have `|k-l|<=L`, so the entire near-pair
contribution is `O_B(L/|K_d|)`.  Consequently a lower bound
`||H_d||_2>=delta` forces a nonzero average of far cross terms.

There is no hidden opposite-end collision in those far pairs.  Indeed

```text
min K_d=M_d-C_(d-1)=(3^(d-1)+1-2epsilon_d)/4 ->infinity. (3.12a)
```

Thus `k+l+epsilon_d` escapes uniformly, while `|k-l|>L` controls the other
endpoint differences.  What remains is the replica/reader collision below,
not an arithmetic collision of the two physical edges.

It does not force a proper-face coefficient.  At a far pair the exact test
is

```text
<R_k,V^(k-l)R_l>,
R_k=S(Q[f U^(epsilon+2k)g])                       (3.13)
```

for an elementary payload.  Both readers move with the same pair whose
translation tends to infinity.  In the conditional relative-product
picture, (3.13) uses four remote replicas over one common source anchor:
two replicas form `|QA_k|^2` and two form `|QA_l|^2`.  Its covariance is a
full fiber-product top term, not automatically a proper-role face.

If the family `(R_k)` were uniformly Rajchman or norm precompact, the usual
near/far argument would close (3.12).  That is again Lemma 3.1/R-771, not a
consequence of twofold mixing.  Qualitative mixing controls
`<R,V^nR'>` for fixed `R,R'`; it does not control the diagonal (3.13).
Thus the tree/leaf energy expansion identifies the moving-payload cross
term but supplies no new release.

### 3.5 Weak compactness and Bessel marks are not substitutes

Every bounded sequence in `L2` is relatively weakly compact.  If
`e_d=V^(-n_d)m`, then `e_d` is weakly null under mixing but

```text
<e_d,e_d>=||m||_2^2.                                (3.14)
```

After recursive thinning the marks may also be Bessel.  Bessel control
kills a fixed finite or norm-precompact test catalogue, but not a test
which follows the same moving mark.  Therefore weak compactness,
reflexivity, pointwise Rajchman decay, and a Bessel mark family do not imply
(3.1) without strong compactness or another response-specific identity.

---

## 4. R-666 reflection stress survives every `K_d`

Let `nu` be the pushforward of Haar measure on the circle by

```text
z ->(z,z^(-1)).                                     (4.1)
```

Its Fourier table is

```text
hat(nu)(a,b)=1_(a=b).                               (4.2)
```

Each coordinate marginal is Haar, and for fixed `b` the coefficient tends
to zero as `|a|->infinity`, with the symmetric statement in the other
coordinate.  Nevertheless, for every depth and every nonempty `K_d`,

```text
|K_d|^(-1)sum_(k in K_d)hat(nu)(k,k)=1.             (4.3)
```

Thus recursion (0.1), positivity, finite total variation, Haar marginals,
rectangle domination and separate Rajchman decay cannot yield the desired
decay.

The stress has one exact defect.  On `L2(T)`, let

```text
(Uh)(z)=zh(z),             (Rh)(z)=h(bar z).        (4.4)
```

Then

```text
(U^n R U^(-n))e_k=e_(2n-k),                         (4.5)
```

and two different orbit conjugates of `R` do not commute.  Genuine Koopman
multiplication readers obey

```text
[U^aM_fU^(-a),U^bM_gU^(-b)]=0.                     (4.6)
```

Consequently (4.1) is not a multiplication-origin bimeasure of the required
one-`T` type.  Proving that the full commuting multiplication / graph
identity rules out its weak analogue is already the positive-cone synthesis
gap isolated in R-666; at order three it is equivalent to the first unknown
multiple-mixing implication.  R-784 therefore uses (4.1) only as a sharp
countertest to a soft recursive or separate-Rajchman proof.

One must also keep the level at which (4.6) is valid.  After clustering,
the marked reader has the compressed form `Q^*M_mQ`; its orbit conjugates
need not commute.  The commutation identity is available for the physical
multipliers in one common finite graph row, not as a new axiom for that
compressed operator.  Recovering its force after the cluster is part of the
same-row provenance problem, not a formal operator calculation.

---

## 5. What same-graph provenance gives before, but not after, the limit

At a finite off-diagonal graph row, the pullback map `G_j` is a unital
multiplicative graph homomorphism.  It is an isometry for that row's graph
law; this sentence does not identify all row laws with one fixed product
Hilbert norm.  On its bounded algebra,

```text
G_j(ab)=G_j(a)G_j(b),       G_jU^n=V^nG_j.          (5.1)
```

All physical orbit multipliers commute there, so (5.1) excludes the literal
reflection kernel of Section 4.  A graph cluster retains only pointwise weak
limits on each already fixed input,

```text
G_j h weakly_converges Qh.                          (5.2)
```

Neither multiplication nor squaring is continuous for this topology.  In
particular, (5.2) is uniform on a fixed finite catalogue but not on the
moving branch catalogue in (3.2).

The failure already occurs for genuine powers of one mixing Bernoulli
Koopman operator.  On `L2_0`, choose `n_j->infinity`.  Then

```text
U^(n_j) weakly_converges 0.                          (5.3)
```

For one fixed nonzero centered `x`, however, the moving inputs

```text
x_j=U^(-n_j)x
```

satisfy

```text
U^(n_j)x_j=x.                                       (5.4)
```

The maps in (5.3) are actual multiplicative same-`T` graph maps.  Equation
(5.4) does not violate the legal graph chronology: it says precisely that
one cannot recover a finite-row identity after the weak limit by choosing
the input on the same diagonal.  In the legal order the limit is taken
first and sends every centered fixed input to zero.

For R-784, using (5.1) to prove compactness of (0.5) would require one of:

```text
uniform strong convergence on the moving branch catalogue;
a response-retaining norm/compact envelope before the graph limit;
an exact same-row telescope that is never split into separate weak limits.
                                                               (5.5)
```

None follows from the statement that all maps use the same `T` and the same
cofinal sequence.

### 5.1 A uniformly bounded Bernoulli finite-cutoff stress

The lack of a qualitative uniformity modulus can be seen without abstract
operators.  Let `T` be the two-lane Bernoulli shift with independent fair
signs `(X_n,Y_n)`.  Put

```text
S_L^X=L^(-1/2)sum_(j=1)^L X_j,
S_L^Y=L^(-1/2)sum_(j=1)^L Y_j,
psi(t)=max(-1,min(1,t)).                             (5.6)
```

Let `c_L=||psi(S_L^X)||_2` and define

```text
f_L=psi(S_L^X)/c_L,        g_L=psi(S_L^Y)/c_L.      (5.7)
```

They are centered, have norm one, and are uniformly bounded for all large
`L`: by the central limit theorem and bounded convergence, `c_L` tends to
the positive number `||psi(Z)||_2` for a standard Gaussian `Z`.

The clipping map is one-Lipschitz.  For `|n|<L`, cancellation of the
overlapping block coordinates gives

```text
||U^n f_L-f_L||_2<=c_0^(-1)sqrt(2|n|/L),            (5.8)
```

where `c_0>0` is independent of large `L`; the same holds for `g_L`.
Take `Q=I` and

```text
h_L=f_L^2g_L^2-1,          m_L=h_L.                 (5.9)
```

The two lanes are independent, so every antidiagonal input

```text
A_k=(U^(-k)f_L)(U^(k+epsilon)g_L)                  (5.10)
```

has `int A_k^2=1`.  Uniform boundedness and (5.8) imply, for
`0<=k<=R`,

```text
||(A_k^2-1)-h_L||_2<=C sqrt((R+1)/L),
||V^(-n)h_L-h_L||_2<=C sqrt(R/L)       (0<=n<=R),  (5.11)
```

with one absolute `C` for all large `L`.  Moreover

```text
||h_L||_2^2=(int f_L^4)^2-1 -> c_*>0,              (5.12)
```

because `psi(Z)^2` is nonconstant.

Fix any cutoff depth `D` and take `R>=M_D+1`.  Choosing
`L` sufficiently larger than `R` makes, simultaneously for all `d<=D`,

```text
H_d(f_L tensor g_L)=h_L+o_(D)(1),
V^(-M_d)m_L=h_L+o_(D)(1),
<V^(-M_d)m_L,H_d> >=c_*/2.                          (5.13)
```

This uses one fixed `Q,f_L,g_L,m_L` throughout the chosen finite range,
and the ambient transformation is Bernoulli and mixing of every order.
It proves that qualitative mixing provides no depth-uniform modulus over a
uniformly bounded observable class and that no finite part of recursion (0.1)
forces compactification.

Its limitations are decisive.  The observables depend on `D`; one fixed
cofinal catalogue is not obtained.  Also `Q=I` is the diagonal graph
joining, not a pairwise-separated off-diagonal graph cluster.  Thus (5.13)
is a cutoff/non-WAP stress, not a counterexample to the target theorem.

### 5.2 Relation to R-781 and R-782

R-781's identity-action XOR and shared-slope stresses make every `H_d`
literally constant.  They confirm that stationarity, positivity, covariance
and translated pair cycles do not create compactness; their compact secret
is killed after genuine mixing provenance is imposed.

R-782 improves the stationary side by using a full diagonally mixing
joining and two genuine fixed reroot kernels, but its readers have a moving
phase and a fixed tail and are not the antidiagonal fixed-payload family
(2.1).  It therefore stresses the mirror transfer, not the missing arrow
from (0.5) to compactness.  Neither construction can be upgraded by simply
combining its favorable tags with the other one's favorable tags.

---

## 6. The sharpened graph-origin target

The exact recursion isolates one useful sufficient statement, but it does
not establish its necessity or exhaust all possible releases.

### `G_recursive-branch-graph-compactness/transfer`

Fix one actual previsible R-767/R-774/R-781 full-top term, its bounded
finite-projective tensor `xi`, centered mark `m`, and one cofinal sequence
of multiplicative same-`T` graph maps whose legal WOT cluster is `Q`.
Retain both child payloads and both gauges in (2.6)--(2.10).  Prove, without
interchanging a graph WOT limit with the growing depth, at least one of the
following sufficient outcomes.

1. **Strong recursive compactness.**  The complete branch response family
   (3.2), including all cross terms in the conditional square, is strongly
   compact-tight in the already fixed midpoint gauges displayed in (2.10),
   so both effective mark exponents still escape.  Lemma 3.1 then kills
   (2.10).  An independently chosen depth gauge which cancels a mark is not
   an admissible substitute.
2. **Uniform source invariance.**  Both branch response families are
   uniformly bounded and satisfy the asymptotic-invariance premise of
   Lemma 3.2.  This also kills (2.10).
3. **Same-row transfer/release.**  Before taking separate WOT limits, the
   multiplicative identities (5.1) transfer the complete marked response,
   with payload shifts `3^d,3^(d-1)`, readers, offsets, weights and mirror
   chart intact, to a registered proper-face, collision, common-root,
   reader-last/Bessel, compact-secret, or fully typed R-779/R-782 same-row
   mirror endpoint.

R-666 requires the proof to use the multiplication/graph identity, not just
the recursion and separate Rajchman decay.  Equations (5.3)--(5.4) require
it to respect the legal limit order, not just the fact that all
approximants come from one `T`.  R-771 shows that outcome 1 is a valid
sufficient analytic branch but supplies no literal-graph-to-compactness
arrow.  R-781 and R-782 leave outcome 3 open with the exact stated typing.

This is the noncompact, payload-changing remainder.  The gate remains open.

---

## 7. Final ledger

```text
canonical complement orientation
 -> K_d={M_d-x:x in W_(d-1)};                              PROVED

ternary digit split + midpoint parity
 -> K_(d+1)=(K_d+a_d) disjoint_union (K_d+b_d);             PROVED

QU=VQ + exact common gauge
 -> functional recursion (0.5) and marked recursion (2.10); PROVED

recursion for fixed xi
 -> closed recursion on H_d(xi);                             FALSE
                                      both child payloads move

uniform K_d averages
 -> Folner / approximate translation invariance;             FALSE
                                      boundary ratio is constant

norm-precompact recursive branch catalogue
 -> marked scalar tends to zero;                             PROVED
                                      R-771 specialization

norm-precompact uniformly bounded sampled amplitudes
 -> branch H catalogue is norm precompact;                   PROVED
                                      sampled response only, not compact Q

uniform asymptotic V-invariance of branch tests
 -> marked scalar tends to zero;                             PROVED

Hilbert expansion of a persistent H_d
 -> average of far cross correlations;                       PROVED

far cross correlations + qualitative mixing
 -> decay/release;                                            NO ARROW
                                      both full-top payload tests move

weak compactness / boundedness / Bessel marks
 -> marked scalar tends to zero against moving tests;         FALSE

recursion + separate Rajchman sections
 -> diagonal decay;                                          FALSE
                                      R-666 anti-diagonal

R-666 reflection kernel
 -> genuine multiplication-origin graph stress;              FALSE
                                      orbit conjugates do not commute

same cofinal multiplicative graph maps + pointwise WOT limit
 -> uniform convergence on moving branch payloads;            FALSE
                                      same-T moving-vector stress

fixed bounded Bernoulli data through any prescribed finite D
 -> persistent recursive marked scalar;                       PROVED
                                      data depend on D, Q not separated graph

actual cofinal graph compiler
 -> G_recursive-branch-graph-compactness/transfer;             OPEN.
```

No proof or counterexample to universal multiple mixing is obtained.

## Frozen inputs

```text
independent_mechanism_r666.md
r771_compact_feature_spray_attack.md
r771_anchored_incidence_spectral_channel_attack.md
r781_antidiagonal_midpoint_graph_release_attack.md
r782_invariant_reroot_mirror_tail_attack.md
r783_literal_coboundary_global_mirror_sum_attack.md
```
