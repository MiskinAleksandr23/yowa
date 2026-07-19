# R-453: additive grids, parastrophic roots, and the rematching-frame obstruction

## 0. Scope and conclusion

Let `r=s+1>=3`, let `W_d=[r]^d`, and put `N=r^d`.  R-449
decomposes the independently rematched persistent statistic into
`N^(s-1)` orthogonal translation matchings.  This note asks whether the
literal additive grids of one transformation, permutations of the depth
axes, Latin transversals, and all target-role parastrophes can realize those
matchings as a compatible positive family.

They do not.  There are three separate, exact obstructions.

1. On persistent word sectors every parastrophic adjoint is an equality
   filter.  It annihilates every nonzero translation matching.  Changing
   the root changes the direction of the same equality relation; it does
   not translate the word label.
2. Commutativity of the powers of `T` permutes depth axes, not row values.
   Even if independent depth-axis permutations in all remote roles are
   granted as physical operations (which the ordered limiting law does not
   in general grant), they reach only tuples of words having the same
   empirical letter counts.  The fraction of the independent-word energy
   in that support is

   ```text
   q_d=sum_n {d!/(prod_i n_i!) r^(-d)}^s
      =O_(r,s)(d^(-(r-1)(s-1)/2)) ->0.               (0.1)
   ```

3. Even in the symmetric parity model, where every translation matching
   really is obtained by a positive measure-preserving coordinate
   automorphism, positivity combines branches with probability weights.
   The Hilbert resolution needs amplitude `N^((1-s)/2)` on each of
   `N^(s-1)` branches.  The coefficients sum to `N^((s-1)/2)`, not one.
   The Markov average therefore gives only the attenuated vector
   `N^((1-s)/2)D`.  Jensen's inequality rules out any hidden positive
   normalization.

At depth two the only literal new symmetry is grid transposition.  On the
Latin transversal `i-a=c` it acts as the word translation `(c,-c)`, but
only on the `r` cells of that transversal, rather than on all `r^2` words.
The `r` partial pieces cannot be promoted to complete translation channels
without a value-dependent selector and a forbidden square-root
renormalization.

Thus the complete rematching frame is a Hilbert-space superposition, not a
classical positive mixture.  This note closes this proposed origin-specific
construction; it does not prove unrestricted multiple mixing.

---

## 1. The complete persistent translation frame

Fix a target role `a` and enumerate its `s` remote roles by
`j=1,...,s`.  Write

```text
H_d=L2_0(eta_d),
J_u:H_0 -> H_d,                         u in W_d,
J_u^*J_v=1_(u=v)I.                                   (1.1)
```

On

```text
K_0=H_0^(tensor s),       K_d=H_d^(tensor s)
```

put

```text
M_v=tensor_(j=1)^s J_(v_j),             v in W_d^s,
D_d=N^(-s/2)sum_(v in W_d^s)M_v.                      (1.2)
```

Identify `W_d` with the finite group `G_d=(Z/rZ)^d`.  For
`delta=(delta_2,...,delta_s) in G_d^(s-1)`, set `delta_1=0` and

```text
B_(delta,d)=N^(-1/2)sum_(u in G_d)
             M_(u,u+delta_2,...,u+delta_s).           (1.3)
```

### Proposition 1.1 (orthogonal one-factorization)

The maps in (1.3) are pairwise orthogonal isometries and

```text
B_(delta,d)^*B_(epsilon,d)=1_(delta=epsilon)I,

D_d=N^((1-s)/2)sum_(delta in G_d^(s-1))B_(delta,d).  (1.4)
```

Consequently, if `E subset G_d^(s-1)`, then for every `z in K_0`,

```text
||Proj_(span{Ran B_delta:delta in E})D_dz||_2^2
   =|E|N^(1-s)||z||_2^2.                              (1.5)
```

#### Proof

In the product defining `B_delta^*B_epsilon`, the reference role forces
the two summation words to agree.  Every remaining role then forces
`delta_j=epsilon_j`.  This proves orthogonality and isometry.  Every
`v=(v_1,...,v_s)` has the unique representation

```text
u=v_1,       delta_j=v_j-v_1,
```

so summing (1.3) over `delta` enumerates every `M_v` once.  Comparing the
normalizations gives (1.4), and Pythagoras gives (1.5).  QED.

For `s=2`, (1.4) is the standard one-factorization of the complete
bipartite graph by translation matchings.  For general `s`, it is the
analogous one-factorization of the complete `s`-partite `s`-uniform
hypergraph.

---

## 2. Every parastrophe is still the equality filter

Let

```text
C_(a,d):H_d -> H_d^(tensor s)
```

be the target-`a` cochannel.  R-442 proves, in every target orientation,

```text
C_(a,d)^*M_v=0                         if v is nonconstant,
C_(a,d)^*M_(u,...,u)=J_u C_(a,0)^*.                  (2.1)
```

Applying (2.1) to (1.3) gives the exact frame support formula

```text
C_(a,d)^*B_(delta,d)=
  A_d C_(a,0)^*                         if delta=0,
  0                                    if delta!=0,

A_d=N^(-1/2)sum_uJ_u.                                (2.2)
```

This is independent of the chosen target role.

There is a useful more general form.  Let
`sigma_j:W_d->W_d` be permutations, normalize `sigma_1=Id`, and define

```text
B_sigma=N^(-1/2)sum_u
          M_(u,sigma_2(u),...,sigma_s(u)),            (2.3)

F_sigma={u:sigma_2(u)=...=sigma_s(u)=u}.             (2.4)
```

Then (2.1) gives

```text
C_(a,d)^*B_sigma
 =N^(-1/2)sum_(u in F_sigma)J_uC_(a,0)^*,            (2.5)

||C_(a,d)^*B_sigma z||_2^2
 =(|F_sigma|/N)||C_(a,0)^*z||_2^2.                   (2.6)
```

A subsequent forward cochannel copies each surviving `u` to the same word
in every new remote role.  Hence an arbitrary finite circuit made from
forward cochannels, their Bayes adjoints, root changes, role reorderings,
and convex randomization can only copy an address or impose equality of
addresses.  No orientation of the equality tensor produces the affine
relation `v_j=u+delta_j` with `delta_j!=0`.

Equations (2.2)--(2.6) are stronger than a count of available roots: they
are an exact support theorem for every root, including circuits in which
the root is changed repeatedly.

---

## 3. What additive commutativity actually supplies

For finite scale parameters `m_1,...,m_d`, the physical word time is

```text
tau_m(u)=sum_(q=1)^d p_(u_q)(m_q).                    (3.1)
```

### 3.1 Depth one: row values cannot be translated by one power

The following elementary observation rules out a common orbit power as a
row-label translation.

### Lemma 3.1 (finite-set translation rigidity)

Let `q_0,...,q_(r-1)` be distinct integers.  If a permutation `pi` and an
integer `c` satisfy

```text
q_(pi(i))=q_i+c                 for every i,          (3.2)
```

then `c=0` and `pi=Id`.

#### Proof

Sum (3.2) over `i`.  The two sums of the `q_i` agree, so `rc=0` and
`c=0`.  Distinctness then forces `pi(i)=i`.  QED.

For all sufficiently large row indices the `p_i(m)` are distinct by
pairwise separation.  Thus no nontrivial cyclic label shift, or any other
row permutation, is implemented on every cell by one Koopman power.
Implementing `i mapsto i+delta` requires the cell-dependent exponent

```text
p_(i+delta)(m)-p_i(m),                               (3.3)
```

which is precisely an address selector.  A coordinate relabelling of
`X^r` is positive, but it sends the row joining to the permuted joining;
it is state preserving only if that invariance is separately proved.
Proper-product marginals do not prove it.

At depth one there is no depth axis to permute.  The `r^(s-1)` members of
the frame (1.3) therefore reduce, under the certified root operations, to
the single member `delta=0`.

### 3.2 Depth two: transpose and Latin transversals

Write a depth-two word as `(a,i) in (Z/rZ)^2` and set

```text
Z_(a,i)(M,m)=T^(p_a(M)+p_i(m))x.                     (3.4)
```

The sole literal axis identity is

```text
Z_(a,i)(M,m)=Z_(i,a)(m,M).                           (3.5)
```

Let `Theta(a,i)=(i,a)` and let

```text
L_c={(a,a+c):a in Z/rZ},              c in Z/rZ.     (3.6)
```

The `L_c` are disjoint Latin transversals which partition the grid.  On
one such transversal,

```text
Theta(a,a+c)=(a,a+c)+(c,-c).                         (3.7)
```

Thus transpose agrees with the translation `(c,-c)` only on the `r`
words of `L_c`, not on all `N=r^2` words.  For example, with two remote
roles,

```text
N^(-1/2)sum_u M_(u,Theta u)
 =N^(-1/2)sum_c sum_(u in L_c)M_(u,u+(c,-c)).         (3.8)
```

The `c`-summand has squared norm `r/N=1/r` on a unit payload.  It is a
partial translation matching, not `B_((c,-c),2)`, which has `N` terms and
unit norm.

For several remote roles, choose independently whether to transpose each
role.  On `L_c`, every relative offset is either `0` or `(c,-c)`.  The
union over all choices and all `c` still consists of partial matchings;
none is a complete nonzero translation matching.  If at least one role is
transposed, (2.5) retains only the fixed cells

```text
F_Theta=L_0,       |F_Theta|=r,
```

and its norm coefficient is `r^(-1/2)`.

For a scalar transversal average

```text
S_c(M,m)=r^(-1/2)sum_a
 h o T^(p_a(M)+p_(a+c)(m)),                           (3.9)
```

formula (3.5) gives only

```text
S_c(M,m)=S_(-c)(m,M).                                (3.10)
```

After taking the ordered hierarchy limit, the right side is the opposite
iterated limit.  Equality of those two marked limits is not a consequence
of mixing.  R-438 can commute the limits for the *complete uniform grid
sum* because the finite Koopman averaging polynomials commute; it does not
make the marked transversals (3.9) into state-preserving symmetries of the
full grid law.

### 3.3 General depth

For `gamma in S_d`, let it permute the depth coordinates of a word.  At
finite scales,

```text
tau_(gamma m)(gamma u)=tau_m(u),                     (3.11)
```

where the scale parameters are permuted together with the axes.  This is
an identity between two differently ordered grids, not an automorphism of
one ordered limiting law.  In particular it supplies no independent
row-value translations in the remote roles.

Even granting all such axis permutations as genuine independent physical
automorphisms gives too little support, as the next section quantifies.

---

## 4. The optimistic axis-permutation envelope has vanishing energy

For `u in [r]^d`, let

```text
type(u)=(n_0(u),...,n_(r-1)(u)),
n_i(u)=|{q:u_q=i}|.                                  (4.1)
```

Two words lie in the same `S_d` orbit exactly when they have the same
type.  Define

```text
E_d={v in W_d^s:type(v_1)=...=type(v_s)}.             (4.2)
```

### Proposition 4.1 (support invariant)

Start on a common-word persistent block.  Allow, more generously than the
physical hierarchy justifies,

* independent depth-axis permutations in every remote role;
* every forward and adjoint parastrophic cochannel;
* composition, role reordering, convex randomization, and tensoring on
  payload legs without adjoining a second independent word-address seed.

Every persistent remote word tuple in the resulting support belongs to
`E_d`.

#### Proof

A common tuple has one type in every role.  An axis permutation preserves
type.  A forward cochannel duplicates a word, and an adjoint cochannel
annihilates a tuple unless its words are exactly equal, by (2.1).  Both
operations preserve equality of types.  Tensoring, composition, role
reordering, and taking a linear combination do not introduce a word tuple
outside the union of the generator supports as long as the address network
remains connected to the one common input seed.  Induction on circuit
length proves the claim.  Adjoining a second independent address seed is
excluded because it changes the input law; with `s` independent seeds one
has inserted the independently rematched object rather than constructed a
map from the common one.  QED.

Let `Pi_(E_d)` be the projection onto the orthogonal persistent word
blocks indexed by `E_d`.  If

```text
m(n)=d!/(n_0!...n_(r-1)!),       sum_i n_i=d,
```

then Proposition 1.1 gives

```text
||Pi_(E_d)D_dz||_2^2=q_d||z||_2^2,

q_d=|E_d|/N^s
   =sum_(n_0+...+n_(r-1)=d)(m(n)/r^d)^s.             (4.3)
```

The numbers `m(n)/r^d` are the point probabilities of the multinomial
type of a uniform random word.  Hence

```text
q_d<=max_n(m(n)/r^d)^(s-1).                          (4.4)
```

Moving one unit from a larger count to a count smaller by at least two
increases the multinomial coefficient, so its maximum is attained at a
balanced type.  The elementary Stirling bounds at that type give a
constant `C_r<infinity` such that

```text
max_n m(n)/r^d <=C_r d^(-(r-1)/2).                   (4.5)
```

Combining (4.4)--(4.5) proves (0.1).

The first two depths are explicit:

```text
q_1=r^(1-s),                                         (4.6)

q_2={r+binom(r,2)2^s}/r^(2s).                        (4.7)
```

For (4.7), the `r` constant-word types have orbit size one and the
`binom(r,2)` two-distinct-letter types have orbit size two.

Thus even a fictitious physical action of every depth-axis permutation
captures `o(1)` of the independently rematched norm.  The actual certified
commutativity is weaker: it identifies only specially symmetric scalar
grid averages and does not supply those Markov automorphisms.

---

## 5. Probability mixtures cannot realize the Hilbert superposition

Put

```text
K=N^(s-1),       beta=K^(-1/2)=N^((1-s)/2).          (5.1)
```

Suppose, optimistically, that for every translation `delta` there is a
state-preserving positive unital map `P_delta` with

```text
P_delta F=B_(delta,d)z                              (5.2)
```

for one fixed centered input `F` and payload `z`.  If
`a_delta>=0` and `sum_delta a_delta=1`, then
`P=sum_delta a_delta P_delta` is again Markov.  Orthogonality and (1.4)
give the sharp formula

```text
||PF-D_dz||_2^2
 =sum_delta(a_delta-K^(-1/2))^2||z||_2^2
 >=(1-K^(-1/2))^2||z||_2^2.                         (5.3)
```

The minimum is attained at the uniform probability weights
`a_delta=1/K`, for which

```text
PF=K^(-1)sum_delta B_(delta,d)z
   =K^(-1/2)D_dz=beta D_dz.                          (5.4)
```

The desired Hilbert sum would instead use `K^(-1/2)` on every branch.
The coefficients have total mass `sqrt(K)`.  Indeed the formal operator

```text
R=K^(-1/2)sum_delta P_delta                          (5.5)
```

satisfies `R1=sqrt(K)1` and is not unital.  Resetting its action on
constants does not preserve positivity in general.

An external uniform label does not fix the normalization.  On the
enlarged space define

```text
QF(delta,omega)=P_delta F(omega).
```

This is a positive state-preserving way to retain one branch.  Forgetting
the label is conditional expectation and gives exactly (5.4).  Keeping
the label produces a mixture of frame members, not their simultaneous
normalized sum.

One could try to make the label depend on the observed data.  That is no
longer a construction from the frame symmetries alone; it is a nonlinear
address selector.  In the physical hierarchy at `r>=5`, R-438 gives, for
every nonzero bounded top payload `z`,

```text
E(B_(0,d)z)^4 ->3||z||_2^4,
E(D_dz)^4 ->E Z_z^4>3||z||_2^4.                      (5.6)
```

Conditional Jensen therefore excludes even such a selector if it is a
state-preserving positive map.  Quantitatively, R-426 gives a fixed
positive lower bound on

```text
||P_dB_(0,d)z-D_dz||_4                              (5.7)
```

for every Markov `P_d`.  Thus no compatible positive assembly of the
complete frame can exist on the physical uniform statistics produced by
a hypothetical bad joining.

---

## 6. Hard and noisy parity: maximal symmetry still attenuates

Take independent Rademacher variables

```text
xi_(j,u),       1<=j<=s, u in G_d,
```

and put

```text
F=N^(-1/2)sum_u product_j xi_(j,u),

D=product_(j=1)^s [N^(-1/2)sum_u xi_(j,u)].          (6.1)
```

For every `delta`, independently translate the word labels in role `j` by
`delta_j`.  This is a genuine measure-preserving coordinate automorphism
`P_delta`, and

```text
P_delta F=B_delta,
D=K^(-1/2)sum_delta B_delta.                         (6.2)
```

Hence this model grants the entire family denied by the generic ordered
one-`T` hierarchy.  Nevertheless its Markov average is still only
`beta D`, exactly as in (5.4).

There cannot be another positive unital state-preserving map `P` with
`PF=D` when `N>1`.  Indeed,

```text
E F^4=3-2/N,
E D^4=(3-2/N)^s>3-2/N,                               (6.3)
```

whereas Jensen would give `E(PF)^4<=E F^4`.  More strongly, R-449 proves

```text
E(D | sigma(product_j xi_(j,u):u in G_d))=beta F.    (6.4)
```

Thus arbitrary nonlinear processing of all aligned parities cannot supply
the missing square-root normalization.

For noisy parity, multiply the aligned conditional response by a fixed
`rho!=0`.  Both sides of (6.3) acquire the same factor `rho^4`, while the
coordinate translations and (6.4) are unchanged apart from the posterior
coefficient.  Strict softness supplies no rematching address and no
positive amplification.

The parity model is used only as an abstract probability stress.  It is
not asserted to be an off-diagonal limit of one mixing `Z`-automorphism.
Its role is exact: even full translation symmetry plus the full frame does
not turn a Hilbert superposition into a Markov operation.

---

## 7. One-`T` provenance and quantifier audit

If

```text
lambda=lim_m Law(x,T^(p_1(m))x,...,T^(p_(r-1)(m))x),
```

then a coordinate permutation of `lambda` is another off-diagonal cluster
after reanchoring:

```text
q_i(m)=p_(sigma(i))(m)-p_(sigma(0))(m).              (7.1)
```

It need not equal `lambda`.  Thus all parastrophic orientations are
available as typed views of the same correlation, but they are not
coordinate automorphisms of one fixed joining.  Equations (2.1)--(2.6)
record exactly what survives when those typed views are composed.

Likewise, (3.5) reverses the two scale variables.  Passing from it to an
axis automorphism of `eta_2` would exchange two ordered limits.  No such
exchange is made here.  The complete-grid scalar identities of R-438 are
used only in their proved permutation-invariant form.

All word calculations occur after a fixed finite hierarchy depth has been
constructed.  Negative physical times cause no change, since only
differences and commutativity of integer powers are used.  The asymptotic
in (0.1) is an ordinary depth asymptotic, not a density-one or Cesaro
statement.  No coordinate exchangeability, rank, entropy, spectral, or
quantitative-mixing hypothesis is inserted.

**Status.**  The additive-grid/Latin/parastrophe origin route to the
complete rematching frame is blocked by the exact equality support
(2.1), the axis-envelope energy bound (4.3)--(4.5), and the positive
normalization obstruction (5.3)--(5.7).  Reopening it would require a new
physical state-preserving operation that changes row values rather than
depth axes and is not a probabilistic mixture of address branches.  No
unrestricted order descent is claimed.
