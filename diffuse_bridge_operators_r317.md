# R-317 — Diffuse Kakutani bridges as orthogonal partial isometries
# and the finite-residue endpoint-information obstruction

## 0. Outcome

Let `T` be a nontrivial invertible mixing probability automorphism, let
`A` have measure `a>0`, let `S=T_A`, and let `b(q,x)` be the signed return
cocycle.  R-311 proves that, when `A` is proper and `S` is mixing, every
fixed-width return-sum cell is uniformly diffuse:

```text
sup_(q in Z) mu_A{b(q)-n in K} -> 0                 (0.1)
```

for every fixed finite `K` as `|n|->infinity`.  This note determines what
that statement does, and does not, imply for the whole R-251 bridge sum.

There are three exact conclusions.

1.  The bridge cells are the final spaces of an orthogonal
    partial-isometry decomposition

    ```text
    K_n=J^*U_T^nJ=sum_(q in Z) M_{ {b(q)=n} }U_S^q. (0.2)
    ```

    Here `J:L2(A,mu_A)->L2(X,mu)` is normalized extension by zero.
    Although every branch has vanishing carrier mass uniformly in `q`,
    the total `L2` energy does not vanish.  For every bounded `f`,

    ```text
    sup_q ||M_{ {b(q)=n} }U_S^q f||_2 ->0,
    sum_q ||M_{ {b(q)=n} }U_S^q f||_2^2
       -> a||f||_2^2.                                  (0.3)
    ```

    Thus the diffuse bridge sum is an energy-delocalized partial Koopman
    operator, not a uniformly integrable error.  It converges only weakly:

    ```text
    K_n -> a Pi_A weakly,                               (0.4)
    ```

    and fails strong convergence on every nonzero centered vector.

2.  For a finite abelian group `G`, a complete finite-residue theorem is
    available.  If `D:Omega->G` is a cocycle increment over a mixing
    automorphism, then its graph-cocycle laws

    ```text
    Law(x,sigma^n x,A_D(n,x))                          (0.5)
    ```

    converge to `P times P times Haar_G` unless some nontrivial character
    satisfies

    ```text
    chi(D)=c (u o sigma) conjugate(u).                 (0.6)
    ```

    Conversely, (0.6) gives a modulus-one endpoint detector for every
    `n`.  Hence finite return-count residues can retain endpoint
    information only through an explicitly classified compact coboundary
    mode.  Mixing of the original tower does not exclude such modes.

3.  There is a finite-state, mixing, indeed all-orders-mixing Markov tower
    over a Bernoulli induced map in which (0.1) holds with the explicit
    rate `O(|n|^(-1/2))`, but every nonempty exact bridge cell has maximal
    conditional endpoint correlation.  Cancellation between the even and
    odd return-count branches is indispensable:

    ```text
    sum_q |<h,K_(n,q)h>| -> a,
    |sum_q <h,K_(n,q)h>| ->0.                         (0.7)
    ```

    For every fixed finite arbitrary pairwise-separated signed time row,
    the exact bridge table has maximal atom tending to zero, while its
    parity vector determines all relative endpoint bits and asymptotically
    carries `(r-1)log 2` bits of information.

Consequently no argument based only on branch-mass tightness, uniform
integrability of bounded endpoint tests, orthogonality of different return
cells, entropy growth of the return index, cellwise conditional mixing, or
the sum of positive branch `L2` energies can remove the diffuse selector.  The
remaining R-251 sum requires a mechanism controlling the signed aggregate
of an alternating product of the compressed operators (0.2).  The results
below do not prove such a mechanism and do not claim a counterexample to
multiple mixing.

All statements and identities are two-sided.  Arbitrary signed time rows
are handled by a common translation and a fixed-ordering subsequence.

---

## 1. The bridge-operator decomposition

Let `mu_A=a^(-1)mu|A`.  The first-return roof and its signed cocycle are

```text
tau(x)=min{j>=1:T^j x in A},
b(q,x)=sum_(j=0)^(q-1)tau(S^j x),                 q>0,
b(0,x)=0,
b(q,x)=-sum_(j=q)^(-1)tau(S^j x),                q<0.       (1.1)
```

Put

```text
C_(n,q)={x in A:b(q,x)=n}.                            (1.2)
```

Because the roof is positive, `q |-> b(q,x)` is strictly increasing and
tends to both infinities.  For fixed `n`, the sets `C_(n,q)` are disjoint.
Their union is

```text
E_n={x in A:T^n x in A}.                              (1.3)
```

Indeed, on `E_n` there is a unique signed return index `q` for which
`S^q x=T^n x`, and then necessarily `b(q,x)=n`.

Define the isometry

```text
J:L2(A,mu_A)->L2(X,mu),
Jf=a^(-1/2)1_A f,                                    (1.4)
```

and use the Koopman convention `U_R f=f o R`.  Set

```text
K_n=J^*U_T^nJ,
K_(n,q)=M_(1_C_(n,q))U_S^q.                          (1.5)
```

### Theorem 1.1 (orthogonal partial-isometry resolution)

For every signed `n`,

```text
K_n=sum_(q in Z)K_(n,q)                              (1.6)
```

as a strong orthogonal sum.  More explicitly,

```text
(K_n f)(x)=1_A(T^n x)f(T^n x),                       (1.7)
(K_(n,q)f)(x)=1_C_(n,q)(x)f(S^q x).                  (1.8)
```

Each nonzero `K_(n,q)` is a partial isometry with final and initial
projections

```text
K_(n,q)K_(n,q)^*=M_(1_C_(n,q)),
K_(n,q)^*K_(n,q)=M_(1_(S^q C_(n,q))).                (1.9)
```

Both the final sets `C_(n,q)` and the initial sets `S^qC_(n,q)` are
pairwise disjoint as `q` varies.  Consequently

```text
K_(n,q)^*K_(n,q')=0,
K_(n,q)K_(n,q')^*=0,                   q!=q',        (1.10)
```

and

```text
||K_n f||_2^2=sum_q||K_(n,q)f||_2^2.                 (1.11)
```

#### Proof

Formula (1.7) follows directly from the normalization in (1.4).  On the
cell `C_(n,q)`, `T^n x=S^q x`; outside the union (1.3), the right side of
(1.7) is zero.  This proves (1.6)--(1.8), pointwise and hence strongly.

The adjoint of `M_CU_S^q` is `U_S^(-q)M_C`, which gives (1.9).  The final
sets are disjoint by strict monotonicity of `b`.  If
`y in S^qC_(n,q)`, then `T^(-n)y=S^(-q)y in A`; the point `T^(-n)y` is
fixed by `y,n`, and its return index to `y` is unique.  Hence the initial
sets are also disjoint.  Equations (1.10)--(1.11) follow.  QED.

The smallness of a carrier does not make its partial isometry small:

```text
||K_(n,q)||=1                                          (1.12)
```

whenever `mu_A(C_(n,q))>0`.

### Theorem 1.2 (weak limit and persistent diffuse energy)

If `T` is mixing, then, as `|n|->infinity`,

```text
K_n -> a Pi_A                       weakly,            (1.13)
K_n^*K_n=M_(1_A o T^(-n))          weakly -> aI,
K_nK_n^*=M_(1_A o T^n)             weakly -> aI,      (1.14)
```

where `Pi_A f=(int_A f dmu_A)1`.  For every `f in L2(mu_A)`,

```text
||K_n f||_2^2 ->a||f||_2^2.                            (1.15)
```

In particular, if `f` is centered and nonzero, then

```text
||(K_n-aPi_A)f||_2 ->sqrt(a)||f||_2>0.                 (1.16)
```

#### Proof

For `f,g in L2(mu_A)`, first bounded and then by approximation,

```text
<g,K_n f>_(mu_A)
 =a^(-1) int_X 1_A conjugate(g) U_T^n(1_A f)dmu
 ->a (int_A conjugate(g)dmu_A)(int_A f dmu_A),        (1.17)
```

which is (1.13).  Direct multiplication gives (1.14).  Testing the first
identity in (1.14) against `|f|^2`, with an `L1` truncation if needed,
gives (1.15).  Equation (1.16) follows when `Pi_Af=0`.  QED.

Now assume additionally that `0<a<1` and that `S=T_A` is mixing.  The
uniform dissipation theorem R-311, applied with `K={0}`, gives

```text
epsilon_n:=sup_q mu_A(C_(n,q))->0.                   (1.18)
```

For every bounded `f`, Theorems 1.1--1.2 give

```text
sup_q ||K_(n,q)f||_2^2<=||f||_infinity^2 epsilon_n->0, (1.19)
sum_q ||K_(n,q)f||_2^2=||K_nf||_2^2
   ->a||f||_2^2.                                      (1.20)
```

More quantitatively, for any sets `F_n subset Z` with `|F_n|<=M`,

```text
sum_(q in F_n)||K_(n,q)f||_2^2
 <=M||f||_infinity^2 epsilon_n->0.                    (1.21)
```

Thus no bounded number of branches captures any limiting energy, but the
complete diffuse family captures a positive amount.  This is the exact
failure of the proposed tightness/uniform-integrability step.

---

## 2. Alternating products and arbitrary physical rows

Let

```text
0=m_0<m_1<...<m_s,
d_j=m_j-m_(j-1).                                      (2.1)
```

For bounded `f_0,...,f_s` on `A`, extend them by zero off `A`.  Repeated
use of (1.7) gives the exact identity

```text
int_A conjugate(f_0(x)) product_(j=1)^s f_j(T^(m_j)x)dmu_A

=<f_0,
   K_(d_1) M_(f_1) K_(d_2) M_(f_2) ...
   K_(d_(s-1))M_(f_(s-1))K_(d_s)f_s>_(mu_A).         (2.2)
```

Expanding each `K_(d_j)` by (1.6) is precisely the full return-index
bridge table for the consecutive physical gaps.  Each table entry is a
composition of partial isometries cut by the exact equations

```text
b(q_j,S^(q_1+...+q_(j-1))x)=d_j.                     (2.3)
```

For an arbitrary signed tuple, translate by its least time and pass to
one of the finitely many subsequences on which the ordering of the fixed
labels is constant.  Pairwise separation of the original tuple is then
equivalent to

```text
min_j d_j->infinity.                                  (2.4)
```

Thus (2.2) includes every signed pairwise-separated configuration, not
only arithmetic progressions.

Mixing gives the weak convergence (1.13) for every individual gap.  Weak
operator convergence is not continuous under the alternating products in
(2.2), because the intervening multipliers and all the other `K_(d_j)`
move at the same time.  Equations (1.15)--(1.21) show that cell diffusion
does not improve `K_n-aPi_A` to strong, compact, Hilbert--Schmidt, or
operator-norm convergence.  In particular, orthogonality of the branch
carriers is already fully present in (1.11) and leaves the exact
alternating-product problem untouched.

Finite tower-level sections in R-251 merely replace `d_j` by
`d_j+l_(j-1)-l_j` and replace `f_j` by one of finitely many fixed section
functions.  The same decomposition and the same obstruction apply after
the uniform level truncation.

---

## 3. A finite-residue graph-cocycle theorem

The exact integer cell can diffuse while a finite quotient of its label
retains endpoint information.  The following theorem classifies that
phenomenon.

Let `(Omega,F,P,sigma)` be an invertible mixing probability automorphism,
let `G` be a finite abelian group, and let `D:Omega->G` be measurable.
Define the signed cocycle

```text
A_D(n,x)=sum_(j=0)^(n-1)D(sigma^j x),               n>0,
A_D(0,x)=0,
A_D(n,x)=-sum_(j=n)^(-1)D(sigma^j x),              n<0.     (3.1)
```

Write `m_G` for Haar probability on `G`.

### Theorem 3.1 (finite-residue endpoint dichotomy)

Exactly one of the following equivalent alternatives holds.

1.  For every nontrivial character `chi in G_hat`, there do not exist a
    measurable `u:Omega->S^1` and a constant `c in S^1` such that

    ```text
    chi(D(x))=c u(sigma x)conjugate(u(x))             (3.2)
    ```

    almost surely.  In this case

    ```text
    Law(x,sigma^n x,A_D(n,x))
       ->P times P times m_G                         (3.3)
    ```

    as `|n|->infinity`.  Equivalently, for all bounded `f,g` and every
    function `phi:G->C`,

    ```text
    int f(x)g(sigma^n x)phi(A_D(n,x))dP
     ->(int f dP)(int g dP)(int_G phi dm_G).          (3.4)
    ```

2.  There are a nontrivial `chi`, `u`, and `c` satisfying (3.2).  Then
    for every signed `n`,

    ```text
    chi(A_D(n,x))=c^n u(sigma^n x)conjugate(u(x)),    (3.5)
    int u(x)conjugate(u(sigma^n x))
           chi(A_D(n,x))dP=c^n.                      (3.6)
    ```

    In particular the modulus of the endpoint-residue correlation in
    (3.6) is one, and (3.3) fails along every escaping sequence.

#### Proof

Consider the graph-cocycle probabilities

```text
rho_n=Law(x,sigma^n x,A_D(n,x))                      (3.7)
```

on `Omega times Omega times G`.  Use a compact metrizable symbolic model
of the standard system which retains `D` as a coordinate; this is obtained
by coding the orbit of a Borel generator together with the finite symbol
`D`.  Along any `|n_k|->infinity`, pass to a weak cluster `rho`.  Mixing
gives product base marginal `P times P`.

The covariance identity

```text
A_D(n,sigma x)-A_D(n,x)=D(sigma^n x)-D(x)            (3.8)
```

shows that every `rho_n`, and hence `rho`, is invariant under

```text
R(x,y,h)=(sigma x,sigma y,h+D(y)-D(x)).              (3.9)
```

Disintegrate

```text
rho(dx,dy,dh)=P(dx)P(dy)kappa_(x,y)(dh).              (3.10)
```

For `chi in G_hat`, put

```text
F_chi(x,y)=sum_(h in G)chi(h)kappa_(x,y)({h}).        (3.11)
```

Invariance gives

```text
F_chi(sigma x,sigma y)
 =chi(D(y)-D(x))F_chi(x,y).                           (3.12)
```

The modulus of `F_chi` is invariant under `sigma times sigma` and hence is
constant, because mixing implies weak mixing and product ergodicity.  If
that constant is positive, divide by it and call the resulting unit-modulus
function `P_chi(x,y)`.  On `Omega^3`,

```text
P_chi(x,y)P_chi(y,z)conjugate(P_chi(x,z))             (3.13)
```

is invariant under `sigma^3`.  Finite Cartesian powers of a weakly mixing
map are ergodic, so (3.13) is one constant.  Dividing `P_chi` by that
constant and anchoring one variable gives

```text
P_chi(x,y)=constant * conjugate(u(x))u(y)             (3.14)
```

for a measurable `S^1`-valued `u`.  Substitute (3.14) in (3.12).  The
quantity

```text
u(sigma x)/[chi(D(x))u(x)]                            (3.15)
```

has the same value at two independent points and is therefore a constant
`c^(-1)`.  This is (3.2).

If (3.2) is excluded for every nontrivial character, then every nontrivial
Fourier coefficient (3.11) is zero.  Thus `kappa_(x,y)=m_G` almost
everywhere.  Every cluster of (3.7) is therefore
`P times P times m_G`, proving (3.3)--(3.4) along the full sequence.

Conversely, (3.5) follows from (3.2) by telescoping, for positive and
negative `n`.  Multiplying it by
`u(x)conjugate(u(sigma^n x))` gives (3.6).  Since a nontrivial character
has Haar mean zero, (3.6) excludes (3.3).  QED.

### Corollary 3.2 (return-count residues)

For a mixing `T` and a measurable `A`, define the signed visit cocycle

```text
N_A(n,y)=sum_(j=1)^n1_A(T^j y),                       n>0,  (3.16)
```

with the corresponding signed backward definition.  This is the cocycle
of the increment `D_A=1_A o T`.  For every finite modulus `d`, Theorem 3.1
gives an exact alternative:

```text
(y,T^n y,N_A(n,y) mod d) becomes endpoint-independent Haar;

or

some nontrivial character of 1_A o T is cohomologous
to a constant as in (3.2).                               (3.17)
```

When `y,T^n y in A`, the value `N_A(n,y)` is exactly the signed return
index in the bridge decomposition.  Thus (3.17) classifies every fixed
finite quotient of that index.  It does not approximate arbitrary bounded
functions on the escaping integer index: periodic functions are not
uniformly dense in `ell_infinity(Z)`.  The exact-cell bridge sum therefore
does not reduce to Theorem 3.1.

---

## 4. A finite-state all-orders-mixing stress

Let

```text
Omega=({0,1} times {0,1})^Z
```

with the fair iid product law, let `S` be the shift, and denote the two
coordinate processes by `(B_j,Z_j)`.  Define the positive integer roof

```text
tau(x)=3+2Z_0+B_1-B_0.                                  (4.1)
```

It takes values in `{2,3,4,5,6}` and has mean four.  Let `T` be its
Kakutani tower and let `A` be the level-zero section.  Then

```text
mu(A)=1/4,
T_A=S.                                                  (4.2)
```

### Lemma 4.1 (the tower is a finite-state mixing Markov shift)

The transformation `T` is isomorphic to an irreducible aperiodic
finite-state stationary Markov shift.  Consequently it is mixing of all
finite orders.

#### Proof

Write `v_j=(B_j,Z_j)`.  View the Bernoulli shift as the edge shift on the
complete directed graph with four vertices.  Replace an edge `(v,w)` by a
directed path of length

```text
3+2z(v)+b(w)-b(v).                                      (4.3)
```

The state records `(v,w)` and the current level of this path.  At the end
of the path the next vertex is chosen independently and uniformly.  This
is a finite Markov presentation of the tower.  The expanded graph is
irreducible because the underlying graph is complete.  Repeating the
self-edge at a vertex with `b=0,z=0` gives a cycle of length three, while
repeating the self-edge at a vertex with `b=0,z=1` gives a cycle of length
five.  The period therefore divides `gcd(3,5)=1`, so the chain is
aperiodic.  An irreducible aperiodic finite-state Markov shift has
exponentially decaying cylinder correlations; successive separation of
finitely many cylinder blocks proves mixing of every finite order, and
cylinder approximation proves it for all measurable sets.  QED.

The return cocycle telescopes exactly.  For every signed `q`, let `Z(q,x)`
be the signed additive cocycle of `Z_0`.  Then

```text
b(q,x)=3q+2Z(q,x)+B_q-B_0.                            (4.4)
```

### Lemma 4.2 (explicit uniform exact-cell diffusion)

There is a universal finite constant `C` such that

```text
sup_(q in Z)mu_A{b(q)=n}<=C(1+|n|)^(-1/2).            (4.5)
```

#### Proof

For `n>0`, a nonempty cell has `q>0`.  Since every roof value lies between
two and six,

```text
n/6<=q<=n/2.                                          (4.6)
```

Condition on `B_0,B_q`.  Equation (4.4) then asks the binomial variable
`Z_0+...+Z_(q-1)` to take one prescribed value.  The largest atom of a
fair binomial law is at most `C_0q^(-1/2)`.  Sum over the four boundary
values and use (4.6).  For `n<0`, apply the same argument to the signed
backward sum.  The finitely many remaining `n` are absorbed in `C`.  QED.

Put

```text
h(x)=(-1)^(B_0),              x in A.                 (4.7)
```

It is a centered sign under `mu_A`.  Equation (4.4) gives, for every
signed `q`,

```text
h(x)h(S^q x)=(-1)^(b(q,x)-3q).                        (4.8)
```

Therefore, on every nonempty exact bridge cell `C_(n,q)`,

```text
h(x)h(S^q x)=(-1)^(n-q),                               (4.9)
```

and hence

```text
<h,K_(n,q)h>_(mu_A)=(-1)^(n-q)mu_A(C_(n,q)).          (4.10)
```

Thus normalized conditional mixing fails maximally on every cell:

```text
|E[h(x)h(S^q x) | b(q)=n]|=1                          (4.11)
```

whenever the cell has positive measure, even though `S` is Bernoulli and
the cell masses satisfy (4.5).

Summing before and after taking absolute values gives different limits:

```text
sum_q |<h,K_(n,q)h>|
 =sum_q mu_A(C_(n,q))
 =mu_A{x in A:T^n x in A}->a=1/4,                    (4.12)

|sum_q <h,K_(n,q)h>|
 =|<h,K_nh>|->0.                                     (4.13)
```

Equation (4.13) is ordinary twofold mixing of the tower, while (4.12)
shows that taking branchwise absolute values or positive squares removes
the cancellation which proves it.  Similarly,

```text
sup_q||K_(n,q)h||_2^2->0,
sum_q||K_(n,q)h||_2^2->1/4.                           (4.14)
```

### 4.1 The compact mode responsible for the parity memory

For a tower point `y=(x,j)`, put

```text
u(y)=(-1)^(j+B_0),
D_A(y)=1_A(Ty).                                       (4.15)
```

An interior tower step has `u(Ty)/u(y)=-1` and `D_A(y)=0`; a top step has
`u(Ty)/u(y)=1` by (4.1) and `D_A(y)=1`.  Thus

```text
(-1)^(D_A(y))=-u(Ty)/u(y).                            (4.16)
```

This is exactly alternative (3.2), with `c=-1`.  Telescoping gives

```text
(-1)^(N_A(n,y))=(-1)^n u(T^n y)/u(y).                 (4.17)
```

On a base-to-base bridge, (4.17) is (4.9).  Hence the endpoint bit is not
an accidental failure of a local limit theorem; it is the precise compact
coboundary mode classified by Theorem 3.1.  The ambient tower is still
mixing of all orders.

### 4.2 Arbitrary separated rows retain all relative endpoint bits

Fix `r=s+1`.  Let

```text
t_0^(m),...,t_s^(m)
```

be any signed integer rows with all pairwise differences tending to
infinity.  Pass to a fixed-ordering subsequence, translate the least time
to zero, and write

```text
0=t_0<t_1<...<t_s,
d_j=t_j-t_(j-1)->infinity.                            (4.18)
```

Under `mu_A`, let

```text
E_m={T^(t_j)x in A for every j},                      (4.19)
```

and on `E_m` let `k_j` be the unique number of returns between the
`(j-1)`-st and `j`-th physical endpoint.  Put

```text
H_j=h(T^(t_j)x),
W_j=H_(j-1)H_j,
R_j=k_j mod 2.                                        (4.20)
```

Equation (4.17), applied on each consecutive interval, gives the exact
identity

```text
W_j=(-1)^(d_j-k_j).                                   (4.21)
```

Thus the residue vector `R=(R_1,...,R_s)` determines the complete vector
of relative endpoint signs `W=(W_1,...,W_s)`.

Every exact return-index table is nevertheless diffuse.  If
`q=(q_1,...,q_s)` is fixed, discard all bridge constraints except the
`j`-th one and use invariance to obtain

```text
mu_A(E_m intersection {k_1=q_1,...,k_s=q_s})
 <=sup_k mu_A{b(k)=d_j}.                               (4.22)
```

Taking the best `j` and using Lemma 4.2,

```text
sup_q mu_A(E_m intersection {k=q})->0.                (4.23)
```

On the other hand, all-order mixing of the finite Markov tower gives

```text
mu_A(E_m)->a^s>0,                                     (4.24)
```

and, conditional on `E_m`,

```text
(H_0,...,H_s) -> the uniform law on {+1,-1}^(s+1).    (4.25)
```

Indeed, the base atoms `{A and h=+1}` and `{A and h=-1}` each have ambient
measure `a/2`; apply all-order mixing to any prescribed endpoint-sign
pattern and divide by (4.24).  The map from `(H_0,...,H_s)` to
`(H_0,W_1,...,W_s)` is a bijection, so `W` tends to the uniform law on
`{+1,-1}^s`.  With Shannon entropy and mutual information under the
conditional law given `E_m`,

```text
H(W|R,E_m)=0,
H(W|E_m)->s log 2,
I(W;R|E_m)->s log 2.                                  (4.26)
```

Thus a bridge table whose maximal exact atom tends to zero retains the
maximal possible information about all relative endpoint bits.  This is a
literal one-fixed-transformation stress, valid for every finite order and
every arbitrary signed pairwise-separated row.  It is not a counterexample
to multiple mixing: the tower is a finite-state all-orders-mixing system,
and the full signed residue average cancels correctly.

---

## 5. Consequences for the diffuse-bridge route

The preceding theorems exclude the following proposed upgrades of R-311.

1. **Cellwise relative mixing.**  A statement of the form

   ```text
   int_(C_(n,q)) f(x)g(S^q x)dmu_A
      =mu_A(C_(n,q))mu_A(f)mu_A(g)+o(mu_A(C_(n,q)))
   ```

   uniformly over active cells is false even for the Bernoulli induced
   map in Section 4; equations (4.10)--(4.11) give relative error one.

2. **Maximal-atom entropy.**  The implication

   ```text
   sup_q P{Q_n=q}->0
      => I(Q_n; fixed endpoint data)->0
   ```

   is false.  Equations (4.23)--(4.26) give maximal relative endpoint
   information in a finite quotient of `Q_n`.

3. **Orthogonality or square summability.**  Different bridge branches
   already have orthogonal initial and final spaces.  Equations
   (1.19)--(1.21) show that orthogonality disperses rather than destroys
   the energy.  The operator norms of all nonzero branches remain one.

4. **Branchwise positivity.**  Equations (4.12) and (4.14) show that
   summing absolute branch correlations or positive branch `L2` energies
   can stay bounded away from zero although the signed aggregate tends to
   zero.  A positive R-299 detector is legitimate only after a separate
   shared-clock identity for the square of the **whole** sum; it cannot be
   obtained by squaring individual return cells.

5. **Finite-residue truncation.**  Theorem 3.1 completely classifies every
   fixed finite quotient.  Compact coboundary modes can occur inside a
   finite-state all-orders-mixing tower, and arbitrary functions of the
   escaping exact return index are not uniformly approximable by finite
   residues.

The strongest surviving formulation of the R-251 bridge problem is the
alternating compressed-operator identity (2.2).  Each factor has the weak
limit `aPi_A`, but retains norm and diffuse branch energy.  A successful
continuation must exploit a new compatibility between the signed
aggregates at several separated physical gaps.  It cannot use only
one-gap cell mass, branch orthogonality, endpoint information bounds, or a
positive sum over cells.

This classification is strictly weaker than the multiple-mixing
conjecture.  It proves an exact structural theorem and supplies a
realizable adversarial model; it does not factor the alternating product
in (2.2).

---

## 6. Quantifier and circularity audit

1. The return cocycle, visit cocycle, and all operator identities are
   signed.  Negative physical times require no new argument.
2. An arbitrary separated row is reduced only by a common translation and
   a finite-permutation subsequence.  Consecutive gaps then all escape.
3. R-311 is used only under its exact additional hypotheses: `A` is proper,
   both the tower `T` and the induced map `S` are mixing, and the endpoint
   decorations are fixed.  No assertion that arbitrary inducing preserves
   mixing is made.
4. The weak limit (1.13) uses only twofold mixing of `T`.  It is never
   promoted to strong convergence; (1.16) proves that such a promotion is
   false.
5. The finite-residue theorem uses only product ergodicity of finite powers,
   a consequence of weak mixing.  It does not use threefold mixing.
6. The finite-state stress is independently known to mix of all orders by
   its irreducible aperiodic Markov presentation.  It is used only to
   refute intermediate uniformity and information claims, not as a
   counterexample to the target statement.
7. Exact bridge cells vanish in absolute mass, but no normalization by
   their reciprocal mass is inserted as a fixed observable.  Equation
   (4.11) is explicitly a conditional stress, not an application of
   mixing.
8. The branchwise positive quantity (4.12) is not identified with the
   square of the aggregate (4.13).  Their discrepancy is the point of the
   example.
9. Formula (2.2) uses fixed functions.  No bridge selector depending on
   the moving row is passed off as a fixed test in the definition of
   mixing.
10. No pairwise-independent joining is assumed to be product, and no
    density-one, Cesaro, or subsequential conclusion replaces the required
    ordinary limits.

## 7. Registry verdict

The exact new positive results are the orthogonal partial-isometry
resolution (1.6)--(1.11), the persistent-energy theorem
(1.13)--(1.21), and the finite-residue endpoint dichotomy, Theorem 3.1.
The finite-state tower of Section 4 is a sharp realizable stress: exact
cells are uniformly diffuse, yet their return-index residues retain all
relative endpoint bits along every arbitrary separated row.

The unresolved step is the signed multi-gap compatibility of the whole
alternating product (2.2).  Vanishing branch masses do not yield any
uniform-integrability, entropy, compactness, or orthogonality estimate that
would factor it.  Reopen this branch only with an identity coupling the
signed aggregates across several gaps, not with another estimate on one
cell or on a positive sum of cells.
