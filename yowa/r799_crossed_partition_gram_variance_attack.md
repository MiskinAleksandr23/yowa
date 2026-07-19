# R-799: the complete crossed residual is a source-tensor variance and decays with packet size

## 0. Verdict

Grant only the centered same-row double-limit interchange isolated in
R-797/R-798.  After that interchange, the **complete** finite `i,j` sum in
R-794 does not cancel termwise.  It has the exact form

```text
R_d^fac=||S_d-E S_d||_(L2(mu tensor mu))^2,          (0.1)

S_d(z,w)=1/(2N_d)sum_i (J K_i)(z)(J H_i)(w).        (0.2)
```

Thus Hermitian symmetry, positivity, polarization, and the `K/H` swap make
the residual a nonnegative variance; they do not make it zero at a fixed
depth.  The full-sum `Z/3Z` stress still gives `36-16=20` (and a
nondegenerate swapped version gives `45/2-16=13/2`).

There is nevertheless a decisive asymptotic gain.  In the actual R-794
packet, `J W=VJ` and

```text
S_d=Sym (I tensor V^(C_d)) A_(X_d)(V tensor V^(-1)) Xi,
A_X(R)=|X|^(-1)sum_(x in X)R^x,                    (0.3)
```

for one fixed finite polarized source tensor `Xi`; `Sym=(I+Flip)/2`.
Since the source is mixing, `R=V tensor V^(-1)` is mixing.  For every set
of `N` distinct integers and every centered `xi`,

```text
||A_X(R)xi||_2^2
 <=omega_xi(L)+(2L+1)||xi||_2^2/N,                 (0.4)

omega_xi(L)=sup_(|n|>L)|<R^nxi,xi>| ->0.           (0.5)
```

The bound uses only that a fixed difference `n` has at most `N`
representations `x-y=n`.  Hence it is uniform over every distinct binary
packet, including the literal ternary packet and every recursively chosen
superincreasing packet.  Equations (0.1)--(0.5) give

```text
R_d^fac ->0.                                        (0.6)
```

This removes the need for an exact crossed-partition identity at each
finite depth.  R-794 Proposition 2.1 also admits the exact weakening

```text
E_d^inv ->0                                         (0.7)
```

in place of `E_d^inv=0`: a nonnegative Cesaro average with limit `E_d^inv`
has, arbitrarily far out, a constituent of squared norm at most
`E_d^inv+epsilon_d`.  Therefore, **conditional on centered interchange
identifying `E_d^inv=R_d^fac+o(1)`**, one can choose arbitrarily large
superincreasing next spacers and obtain `b_d->0`.

The chronology boundary is precise.  Formula (0.1) is a post-interchange
statement; it does not prove the same-row centered interchange for moving
literal graph tests.  Moreover, choosing the good physical spacer supplied
by the Cesaro argument can change the literal upstream ternary packet.  The
bound (0.4) also makes the residual small on the prescribed ternary
prefixes, but does not say that their prescribed next digit is a good
physical constituent.  A marked-scalar persistence/adaptive-continuation
bridge is still required unless the global construction was free to choose
the post-cluster packet.  No universal multiple-mixing theorem and no
graph-origin counterexample is claimed.

---

## 1. Exact complete Gram formula

Use the R-794 disintegration

```text
rho(dz,dA)=mu(dz)rho_z(dA),
(JH)(z)=int H(A)drho_z(A),                          (1.1)

eta(dA,dA')=int rho_z(dA)rho_z(dA')dmu(z),
m=rho_A tensor rho_A.                              (1.2)
```

At depth `d`, first take one polarized payload and let

```text
I_d=X_d times {0,1},             |I_d|=2N_d,

(K_(x,0),H_(x,0))=(A_x,B_x),
(K_(x,1),H_(x,1))=(B_x,A_x).                       (1.3)
```

Put

```text
k_i=J K_i,                  h_i=J H_i,
bar k_i=int k_i dmu,        bar h_i=int h_i dmu.   (1.4)
```

The constant part left after a licensed centered interchange is

```text
R_d^fac=1/(4N_d^2)sum_(i,j)
 [(int D_(i,j)deta)(int E_(i,j)deta)
  -(int D_(i,j)dm)(int E_(i,j)dm)],                (1.5)
```

with the actual R-794 normalization and

```text
D_(i,j)=K_i(A)conjugate(K_j(A')),
E_(i,j)=H_i(A)conjugate(H_j(A')).                  (1.6)
```

Conditional independence in (1.2) gives, with inner products linear in
the first slot,

```text
int D_(i,j)deta=<k_i,k_j>,
int E_(i,j)deta=<h_i,h_j>,                         (1.7)

int D_(i,j)dm=bar k_i conjugate(bar k_j),
int E_(i,j)dm=bar h_i conjugate(bar h_j).          (1.8)
```

Therefore

```text
1/(4N_d^2)sum_(i,j)<k_i,k_j><h_i,h_j>
 =||1/(2N_d)sum_i k_i tensor h_i||_2^2,            (1.9)

1/(4N_d^2)sum_(i,j)
 bar k_i conjugate(bar k_j)bar h_i conjugate(bar h_j)
 =|1/(2N_d)sum_i bar k_i bar h_i|^2.               (1.10)
```

The scalar in (1.10) is exactly `E S_d`.  Equations (1.5), (1.9), and
(1.10) prove (0.1).  This calculation occurs after the whole finite `i,j`
sum.  For a finite-projective payload, absorb its fixed complex coefficients
into the `K_i` entries (or carry the equivalent coefficient vector); all
polarized cross terms are still included in the one tensor norm.

The matrices

```text
D^eta=[<k_i,k_j>],              E^eta=[<h_i,h_j>]  (1.11)
```

are Hermitian positive semidefinite Gram matrices.  Their Hadamard product
is positive semidefinite, and its all-entry sum is (1.9).  Positivity thus
prevents a hidden signed cancellation; it supplies no zero theorem.

This is not an unconditional replacement of `P_eta` or `P_m` by constants
inside R-794 (2.8).  It is the constant expression obtained after the
physical same-row centered part has been legally interchanged and averaged.

---

## 2. What the swap and replica symmetries actually prove

Let `s(x,tau)=(x,1-tau)`.  The R-794 catalogue has

```text
H_i=K_(s(i)),                 h_i=k_(s(i)).         (2.1)
```

If `P_s` is the permutation matrix of `s`, then

```text
E^eta=P_s D^eta P_s^*,                             (2.2)
```

and the same identity holds under `m`.  On the tensor side,

```text
S_d=1/(2N_d)sum_(x in X_d)
 [J A_x tensor J B_x+J B_x tensor J A_x],          (2.3)

Flip S_d=S_d.                                      (2.4)
```

Thus the swap proves flip symmetry.  Exchangeability of the two conditional
replicas proves the Hermitian Gram identities (1.7).  Neither symmetry
splits one source label into two independent labels or makes `S_d`
constant.

There is an exact orthogonal-sector ledger.  Write

```text
k_i=bar k_i 1+k_i^0,

u_d=1/(2N_d)sum_i bar k_(s(i)) k_i^0,
t_d=1/(2N_d)sum_i k_i^0 tensor k_(s(i))^0.         (2.5)
```

Then

```text
S_d-E S_d=u_d tensor 1+1 tensor u_d+t_d,           (2.6)

R_d^fac=2||u_d||_2^2+||t_d||_2^2.                 (2.7)
```

The three terms in (2.6) lie in the mutually orthogonal sectors
`L2_0 tensor 1`, `1 tensor L2_0`, and `L2_0 tensor L2_0`.  Consequently
the exact finite-depth zero condition is

```text
u_d=0                 and                 t_d=0.    (2.8)
```

Polarization and the swap have already been fully used in (2.6)--(2.7);
they do not imply (2.8).

---

## 3. Full-sum finite stresses

Let `Z` be uniform on `Z/3Z`, put `h=(2,-1,-1)` and

```text
a(Z)=h(Z)^2=(4,1,1).                               (3.1)
```

For `N=1`, take both swap entries equal: `k_0=k_1=h_0=h_1=a`.  Then the
normalization in (1.9) gives

```text
eta factor=||a tensor a||_2^2=(E a^2)^2=6^2=36,
m factor=|(E a)^2|^2=2^4=16,
R^fac=20.                                          (3.2)
```

All four `i,j` terms are present; this is not a termwise stress.  The sector
decomposition is also exact.  Since `a=2+h`,

```text
a tensor a-E(a tensor a)
 =2h tensor 1+2(1 tensor h)+h tensor h,             (3.3)

20=8+8+4.                                          (3.4)
```

To make the swap nondegenerate, let `b=(1,4,1)` be a cyclic rotation of
`a`, and take

```text
(k_0,h_0)=(a,b),             (k_1,h_1)=(b,a).      (3.5)
```

Now

```text
D^eta=E^eta=[[6,3],[3,6]],
D^m=E^m=[[4,4],[4,4]],                             (3.6)

eta factor=45/2,                 m factor=16,
R^fac=13/2>0.                                        (3.7)
```

The functions in (3.1) arise by squaring the pure-full-top table
`p(A,B)=h(A+B)` whose source/role pairs are independent.  As in R-795, this
is a finite algebraic type stress, not a literal separated graph cluster.
It proves that the complete sum, PSD, swap, replica exchange, and proper-face
algebra do not force finite-depth cancellation.

The stress does not contradict the asymptotic result below: its static
`Z/3Z` source is not mixing and its packet has only one leaf scale.

---

## 4. Source-tensor orbit formula

For one elementary payload put

```text
p=JF,                         q=JG.                (4.1)
```

The intertwining `JW=VJ` and the R-794 definitions

```text
A_x=W^xF,                     B_x=W^(C_d-x)G       (4.2)
```

give

```text
J A_x=V^x p,                  J B_x=V^(C_d-x)q.    (4.3)
```

Let

```text
R=V tensor V^(-1),
A_(X_d)(R)=1/N_d sum_(x in X_d)R^x.                (4.4)
```

The first orientation in (2.3) is exactly

```text
1/N_d sum_x V^xp tensor V^(C_d-x)q
 =(I tensor V^(C_d))A_(X_d)(R)(p tensor q).         (4.5)
```

The second orientation is its flip, proving (0.3) with `Xi=p tensor q`.
For a fixed finite polarized payload, linearity before the norm replaces
`Xi` by the corresponding fixed finite sum of source tensors.  No endpoint
diagonal multiplication occurs in (4.5): both conditional expectations
have already been taken, and `J tensor J` is bounded.

Because `T` is mixing, `T times T^(-1)` is mixing.  Hence `R` is mixing on
the orthocomplement of constants and

```text
Fix(R)=span{1 tensor 1}.                            (4.6)
```

The moving terminal factor in (4.5) fixes constants and is unitary; `Sym`
is a contraction.  It remains only to estimate the distinct-time average.

---

## 5. Uniform diffuse-difference estimate

Let `X` be any set of `N` distinct integers.  For each integer `n`, the
equation `x-y=n` has at most `N` pairs in `X times X`, because `y` determines
`x=y+n`.  Therefore

```text
1/N^2 # {(x,y):|x-y|<=L}<=(2L+1)/N.                (5.1)
```

For `xi perpendicular 1 tensor 1`, expand the squared norm:

```text
||A_X(R)xi||_2^2
 =1/N^2 sum_(x,y in X)<R^(x-y)xi,xi>.              (5.2)
```

On `|x-y|>L`, mixing bounds the absolute coefficient by `omega_xi(L)`.
On the remaining pairs, Cauchy--Schwarz bounds it by `||xi||_2^2`.  This
proves (0.4).  First choose `L` so that (0.5) is small and then let
`N->infinity`.  Thus

```text
A_X(R)xi ->0                                       (5.3)
```

uniformly over all distinct `N`-point sets `X`.

Binary subset sums are distinct whenever the digits are superincreasing;
the literal powers `1,3,...,3^(d-1)` are distinct as well.  In both cases
`N_d=2^d`.  Apply (5.3) to the centered part of the fixed `Xi` in (4.5),
then use the unitary terminal factor and `Sym`.  Equations (0.1) and (4.6)
give (0.6).

This argument is stronger here than the adaptive Riesz lemma of R-790:
mixing of the **source** tensor makes every sufficiently diffuse distinct
packet good.  R-790 needed spectral adaptation for the arbitrary endpoint
unitary before the unbounded physical diagonal.  No such diagonal appears
in the post-interchange residual.

---

## 6. Weakening the R-794 recursive premise

R-794 proves

```text
lim_(M->infinity)1/M sum_(a=1)^M||b_(d+1)(a)||_2^2
 =E_d^inv.                                          (6.1)
```

The following replacement for its Proposition 2.1 is immediate but useful.

### Proposition 6.1 (vanishing-residual adaptive closure)

Suppose that along every recursively reached finite stage

```text
E_d^inv<=delta_d,                  delta_d->0.       (6.2)
```

Then for arbitrary lower bounds `L_d` and errors `epsilon_d->0`, one may
choose

```text
a_d>max(L_d,4sum_(j<d)a_j),
||b_(d+1)(a_d)||_2^2<=delta_d+epsilon_d.            (6.3)
```

Indeed, removing any fixed initial interval does not change the Cesaro
limit in (6.1).  If every `a` in that tail had squared norm larger than
`E_d^inv+epsilon_d`, the limit would have the same strict lower bound.
Choose one tail point below it and use (6.2).  Iteration proves `b_d->0`.

Now suppose the centered same-row interchange is available with errors
`o(1)` along the reached finite catalogues.  Sections 1--5 give

```text
E_d^inv=R_d^fac+o(1)=o(1),                          (6.4)
```

uniformly over the distinct recursively chosen packet.  Proposition 6.1
then applies.  The exact finite-depth identity `R_d^fac=0` is unnecessary.

This is a conditional physical closure, not yet the global contradiction.
The choice in (6.3) returns one new post-cluster packet.  If the nonzero
marked scalar is certified only for the original prescribed ternary packet,
one still needs a persistence bridge showing that the admissible good tail
contains a continuation retaining that scalar.  Conversely, if the global
compiler permits the packet to be selected after `Q`, (6.4) removes the
crossed-partition obstruction completely and leaves the centered interchange
as the analytic gate.

---

## 7. Final ledger

```text
complete post-interchange eta sum
 -> squared norm of S_d;                                      PROVED

complete post-interchange m sum
 -> squared modulus of E S_d;                                 PROVED

complete crossed residual
 -> ||S_d-E S_d||_2^2>=0;                                    PROVED

K/H swap + replica exchange + PSD
 -> S_d is constant;                                         FALSE
                                      full-sum stresses (3.2), (3.7)

JW=VJ + actual complement packet
 -> symmetrized source-tensor orbit formula (0.3);             PROVED

source mixing + N distinct packet times
 -> uniform bound (0.4) and R_d^fac->0;                        PROVED

literal ternary packet
 -> crossed residual R_d^fac->0 after interchange;             PROVED

R_d^fac->0 on prescribed prefixes
 -> prescribed next ternary digit has small physical norm;     FALSE
                                      Cesaro versus sparse point

E_d^inv->0
 -> adaptive physical b_d->0;                                 PROVED
                                      Proposition 6.1

centered same-row interchange
 -> E_d^inv=R_d^fac+o(1);                                     OPEN

adaptive good-spacer choice
 -> retains the upstream marked scalar;                        OPEN

complete crossed-partition identity at every finite depth
 -> required for the adaptive asymptotic route;                 FALSE
                                      vanishing residual suffices

global theorem
 -> centered interchange plus licensed persistent continuation; OPEN.
```

## Frozen inputs

```text
r795_literal_graph_invariant_release_attack.md
r794_direct_adaptive_physical_diagonal_attack.md
r790_adaptive_superincreasing_riesz_diagonal_attack.md
```

R-797/R-798 are the audited moving-row targets, not frozen closure inputs;
their scope is updated separately around this new asymptotic reduction.
