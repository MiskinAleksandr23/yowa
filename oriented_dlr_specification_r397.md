# R-397: oriented DLR/g-measure specification from proper-product rows

**Status:** completed audit.  The one-dimensional Gibbs route has a sharp
positive auxiliary theorem and a sharp provenance obstruction.  Every
proper-product `r`-joining admits an oriented Markov realization which
forgets its state after exactly two steps.  On a finite full-support
alphabet this realization has a unique finite-range DLR state and a unique
one-step `g`-measure, even at a hard Latin endpoint.  It realizes path
stars, not the same-row Hamming faces of the one-`T` hierarchy.  The missing
identity is precisely the equality of a copied depth-two response with a
second power of one stationary kernel (equivalently an adjacent-face
commuting square).  Nothing in the present off-diagonal origin supplies
that equality, a Dobrushin bound, or even one quasilocal specification on
the original orbit process.

This note keeps four assertions separate throughout:

```text
unique compatible DLR state,
extreme compatible DLR state,
shift ergodic / shift mixing state,
quasilocal or summable-influence specification.       (0.1)
```

None of these is silently substituted for another.

---

## 1. Setup and the unavoidable remote tail

Let `A` be a standard Borel alphabet, let `mu` be a probability on `A`,
and let

```text
lambda in Prob(A^I),             I={0,...,r-1},       (1.1)
```

be a proper-product joining:

```text
(pi_J)_*lambda=mu^J       for every J proper subset I. (1.2)
```

Write `kappa_x^[i]` for a regular conditional law of all roles except `i`
given `X_i=x`.  Thus

```text
lambda(dx_I)=mu(dx_i) kappa_(x_i)^[i](dx_(I\{i})).   (1.3)
```

The least-bad-order reduction supplies fixed bounded centered witnesses
`f_0,...,f_(r-1)` and mutually escaping times.  After a common translate,
take the anchor time to be zero and write

```text
V_m=product_(i=1)^(r-1) f_i(Z_(n_i(m))),
<f_0(Z_0),V_m> -> rho != 0,
min_i |n_i(m)| -> infinity.                          (1.4)
```

The same argument works for signed and superlacunary rows: order the
finitely many times, apply a common translate, and retain any subsequence
on which every nonanchor coordinate escapes.  A finite block coding only
changes the cutoff below by its fixed radius.

### Proposition 1.1 (bad rows produce a two-sided remote-tail vector)

Assume `||f_i||_infinity<=1`.  There is

```text
V in L2(T_rem),
T_rem=intersection_(N>=1) sigma(Z_k: |k|>=N),        (1.5)
```

such that

```text
<f_0(Z_0),V>=rho,       ||V||_2<=1,                  (1.6)

||E(f_0(Z_0)|T_rem)||_2 >= |rho|.                   (1.7)
```

#### Proof

The unit ball of `L2` is weakly compact, so pass to `V_m -> V` weakly.
For each fixed `N`, all sufficiently large `V_m` are measurable with
respect to

```text
F_N=sigma(Z_k: |k|>=N).
```

The closed subspace `L2(F_N)` is weakly closed.  Hence `V` lies in every
`L2(F_N)`, and the reverse-martingale theorem identifies their
intersection with `L2(T_rem)`.  Weak convergence gives (1.6).  Since `V`
is tail measurable,

```text
|rho|=|<E(f_0(Z_0)|T_rem),V>|
     <=||E(f_0(Z_0)|T_rem)||_2 ||V||_2,              (1.8)
```

which proves (1.7).  Without the normalization, divide the right side by
`product_(i>0)||f_i||_infinity`.  QED.

If the latest role is translated to time zero, all other roles lie in the
remote past.  The same proof then gives a vector in the one-sided past
tail

```text
T_- = intersection_N sigma(Z_k:k<=-N).               (1.9)
```

Thus any proposed one-sided `g`-model must account for a nontrivial past
tail; orientation does not erase the obstruction on the original process.

---

## 2. DLR extremality is not shift mixing

Let `gamma=(gamma_Lambda)` be a proper consistent specification on
`A^Z`, and let `G(gamma)` be its compatible states.  Under the usual
standard-Borel hypotheses,

```text
nu is extreme in G(gamma)
iff T_DLR=intersection_(Lambda finite) sigma(X_(Lambda^c))
    is nu-trivial.                                   (2.1)
```

For completeness, a nontrivial `T_DLR` event `B` splits `nu` into the two
compatible states `nu(.|B)` and `nu(.|B^c)`.  Conversely, the
Radon--Nikodym derivative of either member of a nontrivial compatible
convex decomposition is invariant under every finite-volume kernel;
reverse martingale convergence makes that derivative tail measurable.

Consequently Proposition 1.1 gives the following exact conditional
no-go.

### Corollary 2.1 (what any compatible DLR route must pay)

If the bad-row orbit law `nu` is compatible with one proper
specification `gamma`, then `nu` is not extreme in `G(gamma)`.  In
particular, `gamma` is not unique.

This says nothing by itself about shift ergodicity.  The DLR tail is an
outside-finite-sets tail; shift ergodicity concerns invariant events.
The shift can act nontrivially, even mixingly, on an infinite DLR-tail
factor.  Only an extra theorem which makes the phase label finite, compact,
or invariant would turn nonextremality into failure of shift mixing.

The separation is especially stark at zero entropy.  Let `P` be a finite
generating partition of an invertible zero-entropy system, and put

```text
F_N=sigma(P o T^n:n>=N).                              (2.2)
```

The entropy identity gives `H(P|F_1)=0`, hence `F_0=F_1`.  Translating this
identity gives `F_N=F_(N+1)` for every `N`.  Applying the same determinism
successively backwards puts every past name coordinate in `F_0`; the
two-sided generator property then gives `F_0=B` modulo null sets.  Therefore

```text
intersection_N F_N=B.                                (2.3)
```

For any nontrivial zero-entropy mixing transformation with such a
generator, its name process is shift mixing while its future tail, and
hence its outside-finite-sets tail, is the whole sigma algebra.  It is
maximally nonextreme for its completed conditional system.  This is why
"the original action is mixing" cannot serve as a Gibbs uniqueness lemma.

The logical ledger is:

```text
uniqueness of gamma  => every gamma-state is extreme;
extreme DLR state    <=> DLR-tail triviality;
shift mixing         => shift ergodicity;
shift mixing         -/-> DLR-tail triviality;
quasilocality        -/-> uniqueness;
uniqueness alone     -/-> a quantitative mixing rate. (2.4)
```

---

## 3. Exact oriented path construction

Fix two distinct roles `a,b`.  Collect the other `r-2` roles in `z`, and
write the coordinates of `lambda` as

```text
(x,x',z)=(X_a,X_b,X_(I\{a,b})).                     (3.1)
```

Set

```text
E=A x A^(r-2),       y=(x,z),
q=mu x mu^(r-2)=mu^(r-1).                            (3.2)
```

Disintegrate `lambda` over its `(a,I\{a,b})` proper marginal:

```text
lambda(dx,dx',dz)=q(dx,dz) K_(x,z)(dx').             (3.3)
```

No absolute continuity is assumed here.  Define the oriented transition
kernel on `E` by

```text
P((x,z),d(x',z'))=K_(x,z)(dx') mu^(r-2)(dz').        (3.4)
```

The old row generates the new spine coordinate `x'`; all coordinates
`z'` needed for the next row are fresh.  This refresh is exactly what will
make the construction a path model rather than a Hamming-plane model.

### Proposition 3.1 (`q`-invariance, with all coordinates shown)

For every bounded measurable `h` on `E`,

```text
integral_E q(dy) Ph(y)=integral_E q(dy)h(y).          (3.5)
```

#### Proof

Using (3.3), the left side is

```text
integral mu(dx)mu^(r-2)(dz) K_(x,z)(dx')
         mu^(r-2)(dz') h(x',z')

=integral lambda(dx,dx',dz) mu^(r-2)(dz')h(x',z').   (3.6)
```

The `b`-marginal of `lambda` is `mu`; after integrating `(x,z)`, (3.6)
becomes

```text
integral mu(dx')mu^(r-2)(dz')h(x',z')=q(h).          (3.7)
```

QED.

### Proposition 3.2 (two-step exact refresh, test-function form)

After changing `K` on a `q`-null set and saturating that null set under all
finite predecessor steps if necessary,

```text
P^2(y,.)=q(.)          for every y.                  (3.8)
```

Equivalently, for every bounded measurable `h`,

```text
P^2h(x,z)=q(h)          for every (x,z).              (3.9)
```

On a finite alphabet with `mu` of full support, no null-set modification
is needed.

#### Proof

Keep every coordinate and normalization visible:

```text
P^2h(x,z)
 =integral K_(x,z)(dx') mu^(r-2)(dz')
           K_(x',z')(dx'') mu^(r-2)(dz'') h(x'',z''). (3.10)
```

The `(a,b)` marginal of `lambda` is `mu^2`.  Disintegrating that marginal
using (3.3) says that for `mu`-a.e. `x'`,

```text
integral mu^(r-2)(dz') K_(x',z')(dx'')=mu(dx'').     (3.11)
```

Insert (3.11) in (3.10):

```text
P^2h(x,z)
 =integral K_(x,z)(dx') mu(dx'')mu^(r-2)(dz'')h(x'',z'')
 =q(h) integral K_(x,z)(dx')
 =q(h).                                              (3.12)
```

If `B` is the `mu`-null exceptional set of `x'` in (3.11), then
`qP=q` gives

```text
integral q(dy)K_y(B)=mu(B)=0,                        (3.12a)
```

so `K_y(B)=0` for `q`-a.e. starting state `y`; this justifies the insertion
above.  The last equality is the probability normalization of `K`.  This
first proves (3.8) off a `q`-null set `N_0`; a countable determining class for
the standard-Borel target makes `N_0` common to all measurable tests.
Since `qP=q`, each predecessor set

```text
N_(k+1)=N_k union {y:P(y,N_k)>0}                     (3.12b)
```

is still `q`-null.  Put `N=union_k N_k` and redefine `P(y,.)=q` on `N`
(equivalently set `K_(x,z)=mu` there).  States outside `N` never enter
`N`, so their two-step identity is unchanged; states in `N` satisfy
`P^2(y,.)=qP=q`.  Thus the selected version obeys (3.8) everywhere while
leaving `lambda` and `qP=q` unchanged.  Notice also that
the first proper-product identity used in (3.11) is the product marginal
on the two distinguished roles; (3.3) itself uses the product marginal on
the `r-1` conditioning roles.  No full-product assumption was used.  QED.

Writing `Qh=q(h)1`, the conclusion is

```text
P^2=Q,       PQ=QP=Q,       P^n=Q for n>=2.          (3.13)
```

### Corollary 3.3 (unique chain and exact psi-mixing)

The stationary Markov law `nu_P` with marginal `q` and transition `P` is
the unique stationary `P`-chain.  Indeed every stationary marginal `pi`
satisfies

```text
pi=pi P^2=q.                                         (3.14)
```

More strongly,

```text
sigma(Y_k:k<=n) is independent of sigma(Y_k:k>=n+2). (3.15)
```

Thus the state process is one-dependent and its strong-, absolute-, and
psi-mixing coefficients are exactly zero at gaps at least two.  The
associated edge process below is two-dependent, so its coefficients are
zero at gaps at least three.  This conclusion uses the exact refresh
(3.8), not generic DLR uniqueness.

The one-sided kernel

```text
g(dy_0|y_-1,y_-2,...)=P(y_-1,dy_0)                  (3.16)
```

therefore has a unique stationary `g`-measure, and that measure forgets
the entire past after two transitions.

---

## 4. Which row and star laws the path realizes

Write `Y_n=(X_n,Z_n)`.  Associate to the edge from `n` to `n+1` the
ordered `r`-tuple

```text
e_n=(X_n,X_(n+1),Z_n).                               (4.1)
```

Under `nu_P`,

```text
Law(e_n,dZ_(n+1))
 =q(dx_n,dz_n)K_(x_n,z_n)(dx_(n+1))mu^(r-2)(dz_(n+1))
 =lambda(de_n)mu^(r-2)(dz_(n+1)).                   (4.2)
```

Hence every edge has exactly the required proper-product row law, not an
approximation to it.

At the common spine variable `X_n=x`, the two incident rows have the exact
degree-two star law

```text
Law(dx,d(X_(n-1),Z_(n-1)),d(X_(n+1),Z_n))
 =mu(dx) kappa_x^[b](d(X_(n-1),Z_(n-1)))
          kappa_x^[a](d(X_(n+1),Z_n)).               (4.3)
```

The two arms are conditionally independent.  This follows directly by
factoring the stationary three-state density/kernel on either side of
`X_n`; the fresh `Z_n` severs the two edges.

There are two precise adjacent-star statements.

1. The star at `X_n` and the star at `X_(n+1)` literally share the same
   complete row `e_n`, with the two descriptions related by the Bayesian
   rerooting identity (1.3).
2. Conditional on `e_n`, the outer left and outer right rows are
   independent, with laws rerooted at `X_n` and `X_(n+1)`, respectively.

Thus the construction satisfies the Bethe product gluing for adjacent
stars **along the chosen path**.  Iterating gives every finite hypertree
law and every nested fresh-slab/projective law whose incidence graph is a
path or a tree.  It does not define, let alone verify, the coupling of the
parallel nonshared arms of two adjacent stars inside a Hamming plane.
Those arms reconnect at other grid cells and their joint law is additional
two-dimensional data.

This is already a decisive stress: local Bayesian consistency, all
rerootings, path projectivity, exact adjacent path-star gluing, uniqueness,
and psi-mixing coexist with a nonproduct row `lambda`.

---

## 5. The finite-alphabet DLR specification

Assume in this section that `A` is finite and `mu(x)>0` for every `x`.
Then even a hard row law is absolutely continuous with respect to `mu^r`:

```text
lambda(dx,dx',dz)=L(x,x',z)mu(dx)mu(dx')mu^(r-2)(dz), (5.1)
```

where `L>=0` may vanish.  The proper marginals say

```text
integral L(x,x',z)mu(dx')=1                 for every (x,z),
integral L(x,x',z)mu^(r-2)(dz)=1            for every (x,x'), (5.2)
```

and their rerooted analogues.  Formula (3.4) becomes

```text
P((x,z),d(x',z'))
 =L(x,x',z)mu(dx')mu^(r-2)(dz').                     (5.3)
```

The test-function calculation above is equivalently

```text
P^2((x,z),d(x'',z''))
 =mu(dx'')mu^(r-2)(dz'')
   integral mu(dx')mu^(r-2)(dz')
       L(x,x',z)L(x',x'',z')
 =q(d(x'',z'')),                                     (5.4)
```

because integrating `z'` in the second factor gives one by the
`(a,b)`-product marginal, then integrating `x'` in the first factor gives
one by the `(a,I\{a,b})`-product marginal.

For an interval `[m,n]` and boundary states `u=y_(m-1)`, `v=y_(n+1)`,
define the Markov bridge

```text
gamma_[m,n](dy_m...dy_n|u,v)
 =P(u,dy_m)P(y_m,dy_(m+1))...P(y_n,dv)
    /P^(n-m+2)(u,v).                                 (5.5)
```

Here kernel quotients mean the ordinary finite-state ratios.  By (3.13),

```text
P^(n-m+2)(u,v)=q(v)>0.                               (5.6)
```

Consequently (5.5) is defined for every boundary, including when `L` has
zeros.  Markov composition proves properness and projective consistency.
The one-site conditional is

```text
gamma_n(dy|u,v)=P(u,dy)P(y,dv)/q(v),                 (5.7)
```

or, relative to `q(dy)`,

```text
d gamma_n/dq (y|u,v)
 =L(x_u,x_y,z_u)L(x_y,x_v,z_y).                     (5.8)
```

### Proposition 5.1 (DLR uniqueness, including hard zeros)

The specification (5.5) has exactly one DLR state, `nu_P`.

#### Proof

For a fixed block `[-k,k]`, condition first on the boundary of
`[-N,N]`, where `N>=k+1`.  The bridge marginal on `[-k,k]` is

```text
P^(N+1-k)(u,dy_-k) P(y_-k,dy_(-k+1))...P(y_(k-1),dy_k)
 P^(N+1-k)(y_k,dv) / P^(2N+2)(u,v).                 (5.9)
```

Both boundary powers and the denominator equal `q` because
`N+1-k>=2`.
They cancel, leaving exactly the stationary Markov block

```text
q(dy_-k)P(y_-k,dy_(-k+1))...P(y_(k-1),dy_k),        (5.10)
```

independently of `u,v`.  Every compatible state has (5.10) as every finite
marginal, hence equals `nu_P`.  QED.

This is a finite-range specification.  On the discrete topology it is
quasilocal even with hard zeros.  Strict positivity is unnecessary here:
the much stronger two-step positivity `P^2(u,v)=q(v)>0` rules out phase
components.  Thus a deterministic Latin constraint on one edge is not, by
itself, a source of one-dimensional phase coexistence.

### 5.1 Genuinely singular standard-Borel rows

For a nonatomic alphabet, a hard Latin graph may be singular with respect
to `mu^r`; (5.1), (5.3), and density formula (5.8) must then not be used.
The disintegration formulas (3.3)--(3.4) remain valid and prove:

```text
one stationary Markov law nu_P,
P^2=Q for the selected measurable version,
exact one-dependence and psi-mixing,
regular finite-volume conditionals nu_P-a.s.          (5.11)
```

They yield an a.s. projective conditional system on the chain's admissible
support.  They do **not** automatically yield an everywhere-defined
topological DLR specification: conditional kernels have only a.e. versions,
the graph support need not be closed, and continuity in boundary conditions
has not been proved.  If the Latin kernel has an everywhere-defined
continuous version and the identities in (3.11) hold at every state, one
can restrict to the resulting closed admissible phase space and recover the
bridge/uniqueness proof there.  Without those regularity hypotheses, the
correct conclusion is the measure-theoretic Markov/g statement (5.11), not
global quasilocal DLR uniqueness.

---

## 6. Noisy parity and the hard Latin endpoint

Take `A={-1,+1}`, `mu` uniform, and let `z` have `r-2` sign coordinates.
For `|theta|<=1`, put

```text
L_theta(x,x',z)=1+theta x x' product_j z_j.          (6.1)
```

Every proper Walsh coefficient vanishes, so (6.1) is a proper-product row.
The transition is

```text
P_theta((x,z),(x',z'))
 =2^(-(r-1))(1+theta x x' product_j z_j).            (6.2)
```

For every `|theta|<=1`, including `theta=+/-1`,

```text
P_theta^2(y,y')=q(y')=2^(-(r-1)).                    (6.3)
```

At `|theta|=1`, the row is hard:

```text
x'=sign(theta) x product_j z_j,                      (6.4)
```

while `z'` is fresh.  Formula (6.3) shows pointwise that every state reaches
the full `q` law in two steps.  Hence this hard Latin chain has the unique
DLR state of Proposition 5.1 and is exactly psi-mixing; no hidden support
component remains.

At a spine variable define the two incident syndromes

```text
s_-=X_(n-1) product Z_(n-1),
s_+=X_(n+1) product Z_n.                             (6.5)
```

Bayes' rule gives the fully quantified two-arm posterior

```text
Pr(X_n=x|s_-,s_+)
 =(1+theta x s_-)(1+theta x s_+)
   /[2(1+theta^2 s_-s_+)],                           (6.6)

E(X_n|s_-,s_+)
 =theta(s_-+s_+)/(1+theta^2s_-s_+).                 (6.7)
```

These formulas apply whenever the displayed denominator is positive.  At
the hard endpoint, a boundary with `s_-=-s_+` has zero outside marginal
and admits no central spin; a regular conditional may be assigned
arbitrarily there.  This null-boundary caveat does not affect the
every-state `Y`-bridge specification, whose two-step denominator is always
`q(v)>0`: conditioning only on `X_n` fixes `Z_n` as part of the outside,
whereas the state bridge samples the full intermediate `Y_n`.

For a `k`-arm star and `|theta|<1`,

```text
Pr(X=x|s_1,...,s_k)
 =product_j(1+theta x s_j)
   /sum_(eps=+/-1) product_j(1+theta eps s_j),       (6.8)

log [Pr(X=1|s)/Pr(X=-1|s)]
 =2 atanh(theta) sum_j s_j.                          (6.9)
```

At `|theta|=1`, the likelihood formula (6.8) still applies on admissible
message configurations, with deterministic posterior and extended log
odds; inconsistent messages form a null outside event.

For `|theta|<1`, changing one arm has total-variation influence at most
`|theta|` (the bound is attained in a suitable neutral environment).
Thus a breadth-`k` Dobrushin sum is at most, and generically of order,
`k|theta|`; it is not uniformly below one as the star breadth grows.
Infinitely many sibling arms recover the anchor by the conditional strong
law, whereas a single oriented spine forgets it after two steps.  Breadth
and depth are opposite limits here.

---

## 7. The exact depth-two identity the path breaks

The path index counts freshly glued copies of `lambda`; it is not ordinary
time for the original transformation `T`.  This can be seen without any
asymptotics.  In the noisy-parity model take the centered state function

```text
h(x,z)=x.                                             (7.1)
```

Then

```text
P_theta h(x,z)=theta x product_j z_j,
P_theta^2h=Qh=0.                                     (7.2)
```

The all-depth face hierarchy copies a one-step response into the next
fresh face.  A stationary same-row interpretation would instead compose
the same kernel.  Already at depth two it would require

```text
copied depth-two response = P_theta h,
stationary depth-two response = P_theta^2h,
P_theta^2h=P_theta h.                                (7.3)
```

For `theta!=0`, (7.2) violates (7.3) by the exact norm

```text
||P_theta h-P_theta^2h||_2=|theta|.                  (7.4)
```

This is the one-dimensional shadow of the missing adjacent-face
commuting square.  Two adjacent path stars pass because their nonshared
branches are declared fresh.  A depth-two same-row Hamming face reuses the
same orbit variables at its other corners.  Equality of the two alternate
conditional paths around that face is not implied by either star.

The corresponding self-adjoint heat-bath formulation is exact.  If `C` is
the target-to-complement posterior channel, put

```text
R=C^*C,                 H=((r-1)I+R)/r.              (7.5)
```

Here `R` is a positive self-adjoint contraction.  Direct expansion gives

```text
r^2(H^2-H)=(R-I)(R+(r-1)I),                          (7.6)

||(H^2-H)f||_2 >=(r-1)/r^2 ||(I-R)f||_2,            (7.7)

H^2f=Hf   iff   Rf=f.                                (7.8)
```

Therefore the missing identification of copied depth two (`Hf`) with a
stationary second power (`H^2f`) is already endpoint-strength: it forces
deterministic recovery of `f` from the complementary roles.  It cannot be
inserted as a routine compactness convention.

In a literal Hamming grid the first absent law may equivalently be stated
as

```text
E_A E_B=E_(A intersection B)=E_B E_A                (7.9)
```

for two adjacent complete-face conditional expectations, or as equality
of the two conditional kernels obtained by traversing a square in the two
orders.  The current one-`T` star and slab package gives covariance and
single-face forward identities, not (7.9).  The auxiliary path enforces a
tree product instead of closing the square.

---

## 8. Why the one-`T` origin does not yet produce this specification

The path theorem is useful because it pinpoints what local conditional
data do and do not contain.

1. A one-`T` sum-grid star gives conditionally independent replicas around
   one cell and exact Bayesian rerooting on one complete shared row.
   It does not determine the coupling of the parallel nonshared arms of
   adjacent cells.
2. Proper-slab laws determine every fixed collection of distinct fresh
   slabs.  They do not identify the depth index with iterations of one
   time-stationary conditional kernel.
3. In (3.4), `Z_(n+1)` is freshly sampled.  In a Hamming square, coordinates
   of that type reappear on a second face.  Replacing reappearance by
   refresh is the unlicensed Bethe step.
4. Finite graph models are moving singular one-source graphs.  Their weak
   limit may have full support.  Convergence of fixed cylinders gives no
   uniform convergence of conditionals against growing boundary sigma
   fields; small denominators and changing supports remain uncontrolled.
5. The off-diagonal row correlation gives a nontrivial tail vector by
   Proposition 1.1.  It gives no numerical bound on single-site
   conditional influences and no continuous version of a conditional
   kernel on all orbit configurations.

Accordingly, the auxiliary `nu_P` is not the original orbit-name law.
Its edge `n` contains one copy of the bad joining locally; the bad joining
does not occur at `r` mutually escaping times of the chain.  Applying
Proposition 1.1 to `nu_P` would conflate these two indices.

The exact missing one-`T` clause is therefore:

```text
all-depth same-sequence face compatibility which identifies fresh copied
response with powers of one fixed stationary orbit kernel, equivalently
the alternate-path/commuting-square identity (7.9).                  (8.1)
```

If (8.1) is obtained, (7.6)--(7.8) give a legal descent to the hard
recoverable factor.  Without it, the path model is a concrete projective
countermodel to any deduction based only on oriented stars and fresh
slabs.

---

## 9. What a genuine uniqueness hypothesis would have to say

For a single-site DLR kernel define

```text
c_(ij)=sup{ ||gamma_i(.|omega)-gamma_i(.|omega')||_TV :
             omega_k=omega'_k for k!=j },
C=sup_i sum_(j!=i)c_(ij).                             (9.1)
```

If `C<1`, Dobrushin comparison gives a unique DLR state.  With the
influence matrix also spatially summable, the resolvent

```text
D=I+c+c^2+...                                        (9.2)
```

controls separated local covariances, and its off-diagonal tails vanish.
Splitting an `r`-tuple across its largest gap and iterating the covariance
bound gives mixing of every fixed finite order.  Hence a coded bad-row
process cannot be compatible with such a specification.

For a one-sided kernel the analogous sufficient hypothesis is

```text
b_k=sup{||g(.|x^-)-g(.|y^-)||_TV:
         x^- and y^- differ only at coordinate -k},
sum_(k>=1)b_k<1.                                     (9.3)
```

A coupling then gives uniqueness, past-tail triviality, and quantitative
mixing.  No rate or coefficient in (9.1) or (9.3) follows from the
off-diagonal origin.

Uniform nonnullness alone is far too weak.  For `p>1/2`, on binary pasts
put

```text
M(x^-)=limsup_N N^(-1)sum_(k=1)^N x_-k,
g(+1|x^-)=p       if M(x^-)>=0,
          =1-p    if M(x^-)<0.                       (9.4)
```

Both Bernoulli(`p`) and Bernoulli(`1-p`) are stationary `g`-measures by
the strong law.  The kernel is uniformly nonnull but discontinuous and
nonunique.  A tail selector is exactly what a uniqueness argument must
exclude rather than assume away.

---

## 10. Long-range one-dimensional coexistence stress

Quasilocality and absolute summability still do not imply uniqueness in
one dimension.  For the long-range Ising interaction

```text
Phi_{i,j}(sigma)=-beta J_|i-j| sigma_i sigma_j,
J_n=n^(-alpha),             1<alpha<=2,              (10.1)
```

the interaction is absolutely summable.  Its single-site conditional is

```text
gamma_i(sigma_i=x|omega)
 =exp(beta x h_i(omega))/(2 cosh(beta h_i(omega))),
h_i(omega)=sum_(j!=i) J_|i-j| omega_j,                (10.2)
```

and is quasilocal.  One has the influence estimate

```text
c_(ij)<=tanh(beta J_|i-j|).                           (10.3)
```

At high temperature

```text
2 sum_(n>=1)tanh(beta J_n)<1                         (10.4)
```

gives Dobrushin uniqueness.  At low temperature the Dyson model in the
range (10.1) has phase coexistence.  Thus even one-dimensional,
translation-invariant, absolutely summable, quasilocal interactions can
be nonunique; the small-influence inequality is substantive.

The same audit applies directly to signed and superlacunary bad-row
shapes.  For finite shapes `S_m subset Z`, `|S_m|=r`, consider

```text
H(sigma)=-sum_(m,t) beta_m product_(s in S_m)sigma_(t+s). (10.5)
```

Absolute control per site follows from

```text
r sum_m |beta_m|<infinity.                            (10.6)
```

The conditional field at zero is

```text
h_0(omega)=sum_m beta_m sum_(i in S_m)
              product_(s in S_m\{i}) omega_(s-i).    (10.7)
```

Counting the `r(r-1)` possible incidences of a flipped external site in
one row gives

```text
sum_(j!=0)c_(0j)
 <=r(r-1)sum_m tanh(|beta_m|).                        (10.8)
```

If the right side is below one, the resulting Gibbs state is unique and
mixing of all fixed orders, so it cannot carry persistent bad rows.  But
an off-diagonal correlation supplies neither coefficients `beta_m` nor
the summability/smallness in (10.6)--(10.8).  Superlacunarity separates
supports; it does not create a finite-range recurrence or a contraction.

If a bad orbit law were nevertheless shown compatible with a summable
long-range specification, Proposition 1.1 and (2.1) would say that this
particular state is nonextreme and has a nontrivial phase-boundary tail.
Shift mixing would not eliminate an infinite phase factor unless its
action were separately controlled.

---

## 11. Outcome ledger

### Exact positive theorem

Every proper-product joining has the disintegrated oriented path kernel
(3.4), with

```text
qP=q,       P^2=Q,                                   (11.1)
```

and exact row, rerooted degree-two star, adjacent path-star, and tree
projective laws.  Its stationary chain is unique and exactly psi-mixing.
For finite full-support alphabets its bridge specification is globally
defined, finite range, quasilocal, and DLR-unique, including hard Latin
zeros.

### Exact obstruction on the original process

A persistent signed bad row gives a nontrivial outside-finite-sets tail
vector.  Any DLR specification compatible with that orbit law therefore
has this law as a nonextreme state and cannot be unique.

### Failed implications

```text
off-diagonal origin -/-> a one-dimensional specification;
star/slab laws       -/-> Hamming-square compatibility;
quasilocality        -/-> uniqueness;
summable interaction -/-> uniqueness;
shift mixing         -/-> DLR extremality;
hard local Latin law -/-> phase coexistence.         (11.2)
```

### First missing identity

The legal descent begins exactly when the one-`T` graph origin proves that
the response copied through a new face is the second power of the same
stationary response operator, or equivalently proves the adjacent-face
commuting square (7.9).  Equations (7.6)--(7.8) then force posterior
idempotence/deterministic complementary recovery.  The currently lawful
one-`T` grid, star, rerooting, and proper-slab conditionals do not supply
that identity.

**R-397 verdict:** the oriented DLR/g-measure route is fully quantified as
an auxiliary path model, but it does not close the one-`T` Hamming face.
Its exceptional two-step uniqueness is a stress against local-only Gibbs
arguments, while the remote-tail theorem rules out any genuinely unique
specification compatible with the original bad process.  Further progress
requires the same-sequence depth-two face identity (8.1), not another
one-dimensional compactness or positivity lemma.
