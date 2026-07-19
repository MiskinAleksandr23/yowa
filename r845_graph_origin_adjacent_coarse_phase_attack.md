# R-845: an adjacent coarse phase needs joining equivariance, not a selector rotation alone

## 0. Verdict

**EXACT PHASE-ROTATION CLASSIFICATION / TWO POSITIVE CLOSURE CRITERIA /
CENTRALIZER AND STRICT-CHANNEL FIREWALLS / ORIGIN GATE OPEN.**

Retain the zero-entropy mixing attained graph branch and the uniform
circulant rank-two selector code from R-839:

```text
B(i,j)=s(j-i),             s=(1,1,-1,-1),
K=s(D),                    D=J-I mod 4.                 (0.1)
```

Use the exact factorization

```text
G_0=(1,0), G_1=(0,1), G_2=(-1,0), G_3=(0,-1),
H_0=(1,-1), H_1=(1,1), H_2=(-1,1), H_3=(-1,-1),

B(i,j)=G_i^T H_j.                                      (0.2)
```

Let

```text
R=[[0,-1],[1,0]],              R^4=I.                  (0.3)
```

Then `G_(i+1)=RG_i`, `H_(j+1)=RH_j`, and the desired adjacent phase is the
single fixed rotated tensor

```text
v_0(y,z)=G(y)^T H(z)=s(D),
v_1(y,z)=G(y)^T R^T H(z)=s(D-1).                       (0.4)
```

The other phases are `v_2=-v_0`, `v_3=-v_1`.  Moreover

```text
v_0v_1=-p(y)p(z),              p(i)=(-1)^i,            (0.5)
```

so, for uniform selector marginals, the product is a centered rank-one
remote top tensor.

R-845 obtains the following exact results.

1. A fixed Koopman time cannot implement the phase rotation on either
   coefficient packet.  More generally, no sequence of time translates
   can converge strongly to `RG` or `RH`: bounded times give a forbidden
   finite-dimensional invariant packet, while escaping times converge
   weakly to zero by mixing.  Thus merely shifting one exponent of the
   literal row cannot manufacture `v_1`.
2. There is a legal positive cyclic-module criterion.  If, as a bounded
   algebraic/projective tensor,

   ```text
   v_1=sum_t c_t (U^t tensor U^t)v_0                  (0.6)
   ```

   with finitely many coefficients, then the original attained rows give
   the fixed adjacent decoder

   ```text
   v_1(T^(a_j)x,T^(b_j)x)
       ->sum_t c_tU^tf(x)                             (0.7)
   ```

   strongly.  The rank-one product (0.5) then contradicts R-823.  However,
   (0.6) is impossible for a **contractive** Laurent polynomial
   `sum|c_t|<=1`: spectral norm equality forces the polynomial to be a
   unimodular monomial, and minimal-presentation uniqueness would make a
   finite coefficient packet Koopman invariant.  A noncontractive or
   matrix-valued compiler remains unproved.
3. A static measurable selector rotation is too weak.  Even a mixing
   zero-entropy transformation can have an order-four centralizer
   automorphism `S` satisfying `G(Sx)=RG(x)`.  An explicit construction is
   the fourfold product of any nonatomic mixing zero-entropy system with
   cyclic coordinate permutation.  Hence “finite selector cocycle” or
   “commuting phase symmetry” alone is not a contradiction.
4. A **joining-equivariant** phase symmetry is sufficient.  If there are
   centralizer maps `S_x,S_y` with `G(S_yy)=RG(y)` and

   ```text
   (S_x,S_y,Id)_*lambda=lambda,                         (0.8)
   ```

   then `v_1(y,z)=f(S_xx)` on the limiting joining.  Product marginal norm
   equality upgrades the graph weak limit to strong attainment, and (0.5)
   closes the branch by the rank-one theorem.

The literal adjacent pullback has its own exact trichotomy.  Put

```text
F_(1,j)(x)=v_1(T^(a_j)x,T^(b_j)x),
g(x)=E_lambda[v_1(y,z)|x],              rho=||g||_2.    (0.9)
```

Then `F_(1,j)` converges weakly to `g`, has asymptotic norm one, and is
asymptotically orthogonal to the attained `F_(0,j)->f`.  If `rho=1`,
conditional-expectation equality makes `v_1` root-measurable and the branch
closes.  For `0<=rho<1`, it is only a strict adjacent response.  Finite
pairwise-independent channel laws realize every `rho in [0,1)` exactly;
the R-834 period-eight zero-entropy firewall has `rho=0` and two opposite
adjacent paths above each decoded path.

The three-reroot Schmidt cycle does not select the phase: in this balanced
rank-two law its core is `Theta=(1/2)I_2`, which commutes with `R`.  Every
R-838 Gram, exterior, and time-polarization identity is therefore invariant
under the adjacent rotation.  Same-sequence row differences also cannot
give a fixed one-leg rotation without reopening the moving-carrier release.

Thus the precise remaining gate is

### `G_graph-origin-joining-equivariant-odd-phase`

Use the literal scalar-power graph origin to prove either (0.8), the cyclic
module identity (0.6), or `rho=1`; equivalently expose one fixed odd phase
of the coarse code.  R-845 proves none of these from mixing and zero entropy
alone, constructs no mixing zero-entropy coarse-private graph joining, and
does not prove multiple mixing or the theorem.

---

## 1. The exact two-dimensional phase algebra

Matrices (0.2)--(0.3) give

```text
G_(i+m)=R^mG_i,
H_(j+m)=R^mH_j,
v_m(i,j)=G_i^T(R^T)^mH_j=s(j-i-m).                    (1.1)
```

Since `R^2=-I`, the four phase sections span the real two-dimensional space
`span{v_0,v_1}`.  With uniform independent selectors,

```text
<v_0,v_0>=<v_1,v_1>=1,               <v_0,v_1>=0.     (1.2)
```

The pointwise table also gives

```text
-v_0v_1=(-1)^(j-i)=p(i)p(j),          p(i)=(-1)^i.    (1.3)
```

Both parity factors are fair and centered.  Consequently, if `v_0` and
`v_1` are attained root decoders along the same row sequence, their product
is an attained nonzero Schmidt-rank-one decoder: bounded strong convergence
allows multiplication, and R-823 excludes it at zero entropy.

This is why an **odd** phase is decisive.  The antipodal phase is only
`v_2=-v_0` and contains no new hidden information.

The linear automorphism group of either coefficient support in (0.2) is the
dihedral signed-permutation group `D_4`.  The element implementing the
ordered phase increment `i->i+1` is uniquely `R`; reflections implement
selector reversal and the remaining rotations are powers of `R`.  This is
a finite linear classification, not yet a dynamical implementation.

---

## 2. Fixed Koopman implementation is impossible

Let `E_G=span{G_1,G_2}` denote the two-dimensional coordinate-function
packet (and define `E_H` similarly).  Suppose for an integer `q`

```text
U^qG=RG.                                                (2.1)
```

If `q!=0`, (2.1) makes `E_G` invariant under `U^q`.  A nonzero power of a
weakly mixing transformation has no nonconstant finite-dimensional
invariant subspace.  If `q=0`, (2.1) and `R-I` invertible force `G=0`.
Thus (2.1) is impossible for the nonzero centered rank-two packet.  The
same proof applies to `H`; for `q!=0`, finite-packet invariance also rules
out any fixed invertible matrix in place of `R`.

There is no asymptotic escape route either.  If

```text
||U^(q_l)G-RG||_2->0,                                  (2.2)
```

then a bounded subsequence of `(q_l)` reduces to (2.1).  Along an unbounded
subsequence, mixing makes every coordinate of `U^(q_l)G` converge weakly to
zero, whereas strong convergence in (2.2) would give the nonzero weak limit
`RG`.  Contradiction.

Therefore neither a fixed shift nor a recurrent sequence of shifts of one
selector leg produces the adjacent coefficient packet.  If an equality
appears only after restriction to the moving singular carriers of the
literal rows, transferring it to (2.2) is exactly the R-823/R-838
moving-carrier gate, not ordinary mixing.

---

## 3. A diagonal cyclic-module criterion and its contractive obstruction

Let `W=U tensor U` act by common diagonal time translation on remote
tensors.  Because the original decoder is strongly attained,

```text
(W^tv_0)(T^(a_j)x,T^(b_j)x)
 =U^t[v_0(T^(a_j)x,T^(b_j)x)] ->U^tf                 (3.1)
```

strongly for every fixed `t`.  Consequently the bounded algebraic identity
(0.6) implies (0.7).  Norm equality follows automatically because the
left side has product-limit norm `||v_1||_2=1`; hence the adjacent tensor is
attained, not merely weakly decoded.

The bounded algebraic/projective typing in (0.6) is important.  Equality of
arbitrary `L2(mu^2)` representatives cannot be pulled back to singular
graphs.

There is a sharp obstruction for a contractive finite Laurent compiler.
Let `p(z)=sum_t c_tz^t` with finite support and `sum_t|c_t|<=1`, and suppose

```text
v_1=p(W)v_0                                              (3.2)
```

in `L2(mu^2)`.  Both sides have norm one.  If `sigma_v` is the spectral
measure of the nonzero centered vector `v_0` under `W`, then

```text
1=int |p|^2 dsigma_v<=int 1 dsigma_v=1.                 (3.3)
```

Thus `|p|=1` on the support of `sigma_v`.  The product transformation is
weakly mixing, so `sigma_v` is continuous and has infinite support.  The
trigonometric polynomial `|p|^2-1` vanishes on an infinite subset of the
circle and hence identically.  A Laurent polynomial unimodular on the
whole circle is

```text
p(z)=omega z^q,                 |omega|=1.              (3.4)
```

Formula (3.2) becomes `v_1=omega W^qv_0`.  Minimal rank-two presentation
uniqueness then expresses `U^qG` and `U^qH` through fixed invertible changes
of the original two coefficient packets.  For `q!=0` this gives forbidden
finite-dimensional invariance; for `q=0`, (1.2) rules out scalar equality
of `v_0,v_1`.  Hence (3.2) is impossible.

This does not exclude a finite polynomial with coefficient norm greater
than one, a matrix-valued multiplier acting on a higher cyclic
multiplicity, or an origin-specific nonlinear identity.  Those are exactly
the possible cyclic-module reopenings left by this section.

---

## 4. Measurable automorphisms: static, Koopman, and joining-equivariant

For uniform selector atoms, a static measure-space automorphism mapping
`I=i` to `I=i+1` can always be chosen on a nonatomic space.  Such a map has
no relation to time and gives no graph identity.

Requiring it to equal a Koopman power is impossible by Section 2.  Requiring
only a centralizer symmetry is not.  Let `(Y,nu,S_0)` be any nonatomic
mixing zero-entropy system and put

```text
X=Y^4,                T=S_0 tensor S_0 tensor S_0 tensor S_0. (4.1)
```

Let `S` cyclically permute the four coordinates.  Then `S^4=Id`, `ST=TS`,
and `T` remains mixing with zero entropy.  The finite action of `S` is free
almost everywhere.  Choose a measurable fundamental domain and define
`alpha:X->Z/4Z` by

```text
alpha(Sx)=alpha(x)+1.                                  (4.2)
```

Its marginal is uniform.  Setting `G(x)=G_(alpha(x))` gives

```text
G(Sx)=RG(x),                                           (4.3)
```

while the selector process `(alpha(T^nx))` is itself mixing and has zero
entropy as a factor of `T`.

Thus a finite centralizer/selector cocycle is compatible with the two
ambient hypotheses.  It does not construct complete coarse privacy or a
graph-origin joining; it refutes only the inference that a measurable
phase symmetry is automatically compact nonmixing.

The needed strengthening is symmetry of the full limiting joining.

### Theorem 4.1 (joining-equivariant adjacent phase)

Suppose `S_x,S_y` commute with the role transformations,
`G(S_yy)=RG(y)`, and (0.8) holds.  Then the adjacent phase is an attained
root decoder and the rank-two branch is impossible at zero entropy.

**Proof.**  On `lambda`, the original equality is `v_0(y,z)=f(x)`.  Apply
the joining-preserving map `(S_x,S_y,Id)`:

```text
v_1(y,z)=v_0(S_yy,z)=f(S_xx).                          (4.4)
```

The graph sequence tests the fixed bounded tensor `v_1` weakly against
source functions and therefore has weak limit `f o S_x`.  Its norms tend
to the product norm of `v_1`, which equals `||f o S_x||_2=1` after the
normalization (1.2).  Weak convergence plus convergence of norms is strong
convergence.  Multiplying the two bounded strongly attained decoders and
using (1.3) produces an attained nonzero centered rank-one tensor,
contradicting R-823.  `QED`

No invariance of `lambda` under a one-leg centralizer action is supplied by
pairwise marginals or complete output privacy.  This is a genuinely
three-role/origin condition.

---

## 5. The adjacent conditional-response trichotomy

Let `lambda` be the graph cluster and define `g,rho` by (0.9).  Graph
convergence on fixed bounded tensors gives

```text
F_(1,j) ->g                         weakly.              (5.1)
```

Ordinary within-row mixing and (1.2) give

```text
||F_(1,j)||_2^2->1,
<F_(0,j),F_(1,j)>-><v_0,v_1>_(mu^2)=0.                 (5.2)
```

Since `F_(0,j)->f` strongly, (5.2) also gives `<f,g>=0`.  Conditional
expectation is contractive, so `0<=rho<=1`.

If `rho=1`, equality in conditional expectation says that the sign-valued
`v_1` is measurable with respect to the root `x`.  Its weak limit has the
same norm as (5.2), so (5.1) is strong and Section 1 closes the branch.

If `rho<1`, the orthogonal residual norm is exactly

```text
||v_1-g(x)||_(L2(lambda))^2=1-rho^2.                   (5.3)
```

This is a strict adjacent channel.  R-825 shows why abstract common-root
amplification of such a channel does not preserve the required product
faces or literal source-power origin.

Every strict value is compatible with finite channel algebra.  Take
independent uniform `I,J in Z/4Z`, put `D=J-I`, and pass the hidden parity
`E=D mod 2` through an independent binary symmetric channel
`N=E+Z mod 2` with crossover `delta`.  Use the root variable

```text
X=(K,N),               K=s(D).                         (5.4)
```

Because the full difference `D` is independent of either uniform input,
`X` is independent of `I` and of `J`.  Yet

```text
E[v_1|X]=-K(1-2delta)(-1)^N,
rho=|1-2delta|.                                        (5.5)
```

Thus every `rho in [0,1]` occurs in a pairwise-independent one-time
channel; iid time copies give the complete-process version for
`rho<1`.  These copies have positive entropy and are not scalar-power graph
clusters.  At `rho=1`, both phases are root-decoded and the rank-one product
is visible, exactly as the positive theorem predicts.

---

## 6. Three reroots and same-sequence differences

For the balanced rank-two law, R-838 computes the normalized reroot cycle

```text
Theta=(1/2)I_2.                                        (6.1)
```

The phase matrix commutes with it:

```text
RTheta=Theta R.                                        (6.2)
```

Consequently replacing a coefficient packet by its adjacent rotation
preserves the same-row identity Gram, the crossed `Theta` Gram, every
exterior minor, and every time-window polarization.  The exact common-plus-
wanderer dilation from R-838 can be tensored with `R` and realizes the same
ledger.  Three reroots expose the scalar strict core; they do not choose a
preferred odd phase inside the isotropic two-dimensional packet.

Same-sequence row pairs give exponent differences
`(a_j-a_k,b_j-b_k)`.  A fixed nonzero difference is already excluded by
R-823.  In the residual thinning both differences escape.  On product
measure the associated coefficient packets become orthogonal, so they
cannot converge strongly to the fixed rotation `R`; on the moving graph
carrier they may still share the protected decoder.  Promoting that
carrier identity to a phase relation is precisely the unresolved
same-sequence release, not a new twofold-mixing consequence.

---

## 7. Exact absence firewalls

### 7.1 Complete iid strict-channel firewall

Construction (5.4)--(5.5) has exact proper pair marginals and complete
process privacy after iid replication.  It realizes every strict adjacent
response norm and shows that conditional covariance, all finite moments,
and the rank-two phase algebra do not force `rho=1`.  Its positive entropy
and non-graph origin are essential scope limitations.

### 7.2 Period-eight zero-entropy firewall

In the R-834 period-eight selector law, condition on a complete decoded
path `K`.  Exactly two adjacent paths `K'=s(D-1)` occur; they are pointwise
negatives and have equal conditional multiplicity.  Hence

```text
E[K'|K]=0.                                              (7.1)
```

The missing adjacent information is one global binary phase.  This is an
exact entropy-zero complete-privacy obstruction to decoding `K'` from
`K`, but the selector systems are finite cycles and not mixing.

### 7.3 Mixing zero-entropy centralizer firewall

Construction (4.1)--(4.3) shows that even an exact order-four phase
automorphism can coexist with mixing and zero entropy.  It is not a
coarse-private joining.  Its role is narrower: absence of a Koopman power
does not turn every measurable phase implementation into a forbidden
compact factor.

Together the firewalls leave one missing combination: a mixing zero-entropy
coarse-private joining with literal same-one-`T` graph origin.  None is
constructed here.

---

## 8. Final ledger

```text
rank-two circulant phase algebra v_0,v_1 and rotation R;       PROVED

v_0v_1 is the centered hidden rank-one parity tensor;          PROVED

fixed or strongly recurrent one-leg Koopman phase rotation;    IMPOSSIBLE

finite bounded diagonal cyclic-module identity ->adjacent
 attained decoder;                                            PROVED

contractive finite Laurent compiler for the adjacent phase;    IMPOSSIBLE

arbitrary/noncontractive or matrix-valued cyclic compiler;      OPEN

static measurable selector rotation ->graph decoder;           FALSE

mixing zero entropy forbids finite centralizer phase symmetry;  FALSE

joining-equivariant phase rotation ->adjacent decoder;          PROVED

adjacent conditional response rho=1 ->rank-one contradiction;  PROVED

abstract channel laws force rho=1;                              FALSE

three-reroot Theta=(1/2)I selects the odd phase;                 FALSE

period-eight zero-entropy law decodes the adjacent phase;        FALSE

literal graph origin forces joining equivariance or rho=1;       OPEN

fully lacunary finite-valued rank-two decoder;                    OPEN

threefold/multiple mixing theorem;                               OPEN

graph-origin counterexample;                                     NONE.
```

R-845 therefore narrows “find the adjacent phase” to a three-role symmetry
problem.  Linear coefficient rotation is explicit, but time powers cannot
implement it, a centralizer symmetry need not preserve the joining, and the
isotropic reroot cycle cannot choose it.  What would win is exactly an odd
phase identity at the joining or bounded cyclic-module level.
