# R-750 memo: the two-arm swap seminorm has one genuine component

## 0. Verdict

Assume the objects in R-749 really are atom-feature matrices for one fixed
retained catalogue.  The grouped conditional square has one matrix, while
the physical interleaving has distinct left and right arm matrices:

```text
A_d^g,A_d^L,A_d^R:C^(N_d) -> C^m,
e_d=N_d^(-1/2)(1,...,1).
```

The single-matrix `A_d^int` notation is not licensed physically: after the
first `b_1<->a_2` exchange the coefficient is bilinear.  A sufficient
two-arm vector condition would be

```text
||(A_d^L-A_d^g)e_d||_2+||(A_d^R-A_d^g)e_d||_2=o(1),

N_d^(-1/2)(||A_d^L-A_d^g||_HS
           +||A_d^R-A_d^g||_HS)=o(1).               (0.1)
```

Only the flat-vector line is a genuine new gate.

For the completed proper-face word vectors the second term follows directly
from Bessel's inequality.  At a common finite one-`T` realization it follows
after adding a legal summable Gram bound to the recursive choice of hierarchy
scales.  Rare-atom truncation makes the finitely many feature readers
uniformly `L2` bounded, and then

```text
N_d^(-1/2)(||A_d^L-A_d^g||_HS
           +||A_d^R-A_d^g||_HS)
 =O(sqrt(m/N_d))=o(1).                               (0.2)
```

Neither R-730's exact gap multiplicity nor R-742's additive-energy estimate
controls the remaining flat-response term.  An exact Bernoulli majority
stress can use the very same R-730 word times, has two atoms of mass `1/2`,
rank-two conditional expectation, bounded payload, and the R-742 Bernoulli
energy ledger, while its grouped feature matrix has rank one and the two
rectangular arm matrices vanish:

```text
A_d^L=A_d^R=0,
||A_d^g e_d||_2 ->sqrt(2/pi),
N_d^(-1/2)||A_d^g||_HS ->0.                          (0.3)
```

The weakest additional estimate needed for the R-749 scalar route is not
the two vector comparisons in (0.1).  Once (0.2) is installed, it is just
the one-sided **two-arm flat-energy retention** assertion

```text
Re <A_d^L e_d,A_d^R e_d>
 >=||A_d^g e_d||_2^2-o(1).                          (FER)
```

Indeed, (FER) is equivalent, up to `o(1)`, to the desired one-sided AFS
coefficient inequality.  For the final theorem route one can weaken it
further to

```text
liminf_d Re <A_d^L e_d,A_d^R e_d> > 0.
```

comparison with the exact grouped value is unnecessary.  No registered
identity proves either assertion.

The Bernoulli construction below is a mandatory implication stress, not an
actual R-425 adjacent exchange and not a counterexample to multiple mixing.

---

## 1. Atom features factor through a bounded analysis operator

Let `H` be an `L2` space and let `X_1,...,X_N in H` be the word payloads.
Write

```text
J_N:C^N -> H,                J_N delta_w=X_w,
G_N=J_N^*J_N.                                       (1.1)
```

For a partition `{B_gamma:gamma in Gamma}`, with atom probabilities
`p_gamma>0`, the conditional-mean feature convention of R-749 is

```text
z_w=(sqrt(p_gamma) E(X_w|B_gamma))_gamma,
A_N delta_w=z_w.                                    (1.2)
```

Put `h_gamma=1_(B_gamma)/sqrt(p_gamma)`.  The `h_gamma` are orthonormal and,
if

```text
C:H -> C^Gamma,             (Cf)_gamma=<f,h_gamma>,
```

then exactly

```text
A_N=CJ_N,                   C^*C=P_Gamma,            (1.3)
```

where `P_Gamma` is conditional expectation onto the atom-constant space.
Consequently

```text
||A_N||_HS^2
 =tr(P_Gamma J_NJ_N^*)
 <=rank(P_Gamma)||G_N||_op
 <=m||G_N||_op.                                     (1.4)
```

Deleting atoms only replaces `P_Gamma` by a subprojection.  Thus the bound
does not deteriorate on rare atoms.  The R-749 rare-atom deletion is needed
for the physical `L-infinity` catalogue, not for (1.4).

There is also a version which covers frozen grouped weights evaluated at a
nearby finite graph law.  If the retained atom readers are
`h_(gamma,N)^#` and

```text
sum_gamma ||h_(gamma,N)^#||_2^2<=C_atom             (1.5)
```

uniformly, define `C_N^# f=(<f,h_(gamma,N)^#>)_gamma`.  Then

```text
||C_N^#J_N||_HS^2
 =tr(C_N^#J_NJ_N^*(C_N^#)^*)
 <=||G_N||_op C_atom.                               (1.6)
```

After the R-749 deletion `p_gamma>=delta`, fixed cardinality and the bounded
atom indicators give (1.5), with a constant depending only on `m,delta`.
Hence exact equality of the grouped, left-arm and right-arm atom masses is
not required for the sidewise Hilbert--Schmidt conclusion.

On the completed hierarchy, the persistent-cell identity gives

```text
<X_u,X_w>=1_(u=w)||q||_2^2,                          (1.7)
```

so `||G_N||_op=||q||_2^2` exactly.  Formula (1.4) is then precisely the
finite-rank diagonal dilution already used on the grouped side of R-749.

---

## 2. A legal uniform Gram bound at the finite one-`T` level

The same bound can be made uniform before completion without any spectral
density hypothesis.  This matters if the two matrices are required in one
common finite-stage realization.

Let the depth-`d` word times be chosen recursively as in R-730, and let
`q in L2_0(mu)`.  If

```text
S_(d-1)={s_u:u in [r]^(d-1)},       n=N_(d-1),
X_(a,u)=U^(p_a(m_d)+s_u)q,                          (2.1)
```

then the depth-`d` Gram matrix has `r` diagonal blocks equal to `G_(d-1)`.
For `a!=b` its `(a,b)` block has entries

```text
<q,U^(p_b(m_d)-p_a(m_d)+s_v-s_u)q>.                 (2.2)
```

At stage `d`, all lower differences `s_v-s_u` form a fixed finite set, and
pairwise separation of the marked row makes every exponent in (2.2) escape.
Mixing therefore permits choosing `m_d` so late that

```text
max_(a!=b,u,v)|(2.2)|<=eta_d/n.                     (2.3)
```

This is one more finite requirement in the R-730 diagonal choice and is
compatible with its joining catalogue and recursive gap-separation
requirements.  Every off-diagonal block then has operator norm at most
`eta_d`, and the block Schur bound gives

```text
||G_d||_op
 <=||G_(d-1)||_op+(r-1)eta_d.                       (2.4)
```

Choose `sum_d eta_d<infinity`.  It follows that

```text
sup_d||G_d||_op<=C_q<infinity.                       (2.5)
```

The same argument handles a fixed finite catalogue of **centered** payloads
by imposing the finitely many cross-Gram estimates at (2.3).  Centering is
needed so that mixing makes every cross entry tend to zero.  The argument
uses qualitative mixing only after the lower stage is frozen; no uniform
Rajchman rate is assumed.

Now apply (1.6) separately to the grouped, left-arm and right-arm feature
realizations.  Since `m` and the retained reader bound are fixed before `d`
grows, for `alpha in {g,L,R}` one has

```text
||A_d^alpha||_HS<=C sqrt(m),

N_d^(-1/2)(||A_d^L-A_d^g||_HS
           +||A_d^R-A_d^g||_HS)
 <=C' sqrt(m/N_d)=o(1).                             (2.6)
```

In particular the physical interleaved word diagonal is bilinear, but
Cauchy--Schwarz gives automatically

```text
|N_d^(-1)<A_d^L,A_d^R>_HS|
 <=N_d^(-1)||A_d^L||_HS||A_d^R||_HS
 =O(m/N_d)=o(1).                                    (2.7)
```

Thus the Hilbert--Schmidt part of (0.1) does not need R-730 gap multiplicity
or R-742 additive energy.  It is a sidewise finite-rank Bessel consequence
once the declared matrices have literal atom-feature provenance.  If an
alleged arm matrix does not factor as in (1.3) or (1.6), it is not yet the
R-749 atom-feature object; that is an earlier provenance failure, not a
failure of (2.6)--(2.7).

---

## 3. The flat term is exactly the two-reader problem

Because `J_Ne_N=N^(-1/2)sum_wX_w=:v_N`, (1.3) gives

```text
||A_N^g e_N||_2^2=||P_Gamma v_N||_2^2.              (3.1)
```

After physical interleaving there are two completed readers, so the total
response is

```text
T_N^int=<A_N^L e_N,A_N^R e_N>,                      (3.2)
```

not the squared norm of one `A_N^int e_N`.  Hence the first line of (0.1)
is a convenient sufficient condition for stability of both moving readers;
the exact scalar issue is retention of the real part of (3.2).  Pairwise
Gram control says nothing about it: on the grouped side a unit reader may be
chosen from the flat itself and have coefficients of size `N^(-1/2)` in
every word direction.  Bessel then makes the word diagonal `O(N^(-1))`
while leaving the grouped total flat response of order one.  The two physical
readers can separately lose that alignment, or can retain large norms with
an unfavorable mutual phase.

R-730's bound `M_d(g)<=N_d` is consistent with this geometry.  It says a
fixed finite gap dictionary cannot carry a fixed flat angle.  The grouped
reader in (3.1) is spread over `Omega(N_d)` gap types, exactly as R-730
requires.

R-742 does not change this conclusion.  Its estimate uses the exact matched
linear identity

```text
F_d=sqrt(N_d) A_d^*f,
```

with a fixed bounded spectral density.  The R-749 reader is a nonlinear
function of the whole flat and has no registered representation in that
matched reverse-polynomial class.  The next section makes the separation
exact even on a Bernoulli system, where the base payload itself has Haar
spectral density one.

---

## 4. Mandatory R-730/R-742-compatible majority stress

Fix an odd arity `r` (the amplified route may take `r>=5`) and one of the
R-730 recursively separated word-time sets

```text
S_d={s_w:w in [r]^d},             N=r^d.             (4.1)
```

On the two-sided fair Bernoulli shift let `f(x)=x_0 in {-1,1}`.  Choose
translations `h_j` so that the finite sets `h_j+S_d` are pairwise disjoint,
and put

```text
X_(w,j)=U^(h_j+s_w)f,
V_j=N^(-1/2)sum_w X_(w,j),
L_j=sign(V_j),
P_j=E(.|sigma(L_j)).                               (4.2)
```

The `X_(w,j)` are independent signs.  Since `N` is odd, `L_j` is a binary
label with atom masses exactly `1/2`.  The conditional expectation `P_j`
has rank two, with range `span{1,L_j}`.  Permutation symmetry gives

```text
P_jX_(w,j)=beta_N L_j,
beta_N=E|sum_wX_(w,j)|/N=c_N/sqrt(N),
c_N ->sqrt(2/pi).                                   (4.3)
```

For the two atom rows, every grouped feature column is

```text
z_w=2^(-1/2)(beta_N,-beta_N).                       (4.4)
```

Thus the centered feature matrix itself has rank one, despite the rank-two
conditional expectation.

Consequently

```text
||A^(j,j)e_N||_2=c_N,
||A^(j,j)||_HS=c_N,
N^(-1)||A^(j,j)||_HS^2=c_N^2/N.                    (4.5)
```

If only the label index and payload index are decoupled, then for `k!=j`
the two Bernoulli blocks are independent and centered, so

```text
P_jX_(w,k)=0,                 A^(j,k)=0.             (4.6)
```

Take the synchronized grouped matrix to be `A^g=A^(j,j)`.  In the
rectangular local type, both physical arm readers use blocks independent of
their moving labels, so set

```text
A^L=A^R=0.

Re <A^L e_N,A^R e_N>=0,
||A^g e_N||_2^2=c_N^2 ->2/pi,

||(A^L-A^g)e_N||_2=||(A^R-A^g)e_N||_2=c_N,
N^(-1/2)||A^alpha-A^g||_HS=c_N/sqrt(N)->0
                                      (alpha=L,R).  (4.7)
```

The corresponding diagonal-to-rectangular averages make the failed
averaging step explicit.  Here, for this stress only, set
`A^L_(j,k)=A^R_(j,k)=A^(j,k)`:

```text
J^(-1)sum_(j<=J)||A^(j,j)e_N||_2^2=c_N^2,

J^(-2)sum_(j,k<=J)
 Re <A^(j,k)e_N,A^(j,k)e_N>=c_N^2/J.                (4.7a)
```

The grouped coefficient is entirely off-word:

```text
E_N^grp
 =||A^g e_N||_2^2-N^(-1)||A^g||_HS^2
 =c_N^2(1-1/N)
 =N^(-1)sum_(u!=w)<P_jX_(u,j),P_jX_(w,j)>.          (4.8)
```

This stress has all of the proposed soft repairs:

1. one all-orders-mixing Bernoulli transformation and literal powers of one
   bounded generator;
2. the exact R-730 times, hence `M_d(g)<=N`;
3. the exact R-742 Bernoulli additive-energy ledger
   `E_d/N^3<=theta_r^d` for the underlying linear matched polynomial;
4. a self-generated binary label, no rare atoms, a rank-two conditional
   expectation, and a rank-one centered feature matrix;
5. an `O(N^(-1))` word diagonal but an order-one synchronized response.

It is not a literal identification of the R-425 first exchange with the
rectangular type (4.6).  Such an identification would itself be an
origin/chronology theorem.  The construction is the exact mandatory local
stress any proposed derivation from rank, truncation, R-730 or R-742 must
exclude using additional graph-history information.

---

## 5. The minimal remaining estimate

For the grouped square put

```text
T_d^g=||A_d^g e_d||_2^2,
D_d^g=N_d^(-1)||A_d^g||_HS^2,
E_d^g=T_d^g-D_d^g.                                  (5.1)
```

For the physical interleaving the corresponding quantities are bilinear:

```text
T_d^int=<A_d^L e_d,A_d^R e_d>,
D_d^int=N_d^(-1)<A_d^L,A_d^R>_HS,
E_d^int=Re(T_d^int-D_d^int).                        (5.2)
```

Section 2 and Cauchy--Schwarz give

```text
D_d^g=o(1),                   |D_d^int|=o(1).        (5.3)
```

Therefore

```text
E_d^int-E_d^g
 =Re <A_d^L e_d,A_d^R e_d>-||A_d^g e_d||_2^2+o(1). (5.4)
```

The one-sided AFS target `E_d^int>=E_d^g-o(1)` is consequently equivalent,
in this fixed-catalogue regime, to the two-arm (FER):

```text
Re <A_d^L e_d,A_d^R e_d>
 >=||A_d^g e_d||_2^2-o(1).                         (5.5)
```

This is strictly weaker than the two vector comparisons in (0.1): the left
and right readers need not converge individually to the grouped reader,
provided their real cross response does not drop.  Conversely, the two-arm
vector condition in (0.1), together with bounded grouped response, implies
(5.5) by polarization.  Condition (5.5) is the weakest non-tautological
scalar statement which preserves the already proved grouped lower frame.

For merely obtaining a positive physical coefficient, the still weaker
origin-sensitive lemma

```text
liminf_d Re <A_d^L e_d,A_d^R e_d> > 0               (5.6)
```

would suffice by (5.3), without comparing it to the grouped value.  The
majority stress shows that neither (5.5) nor (5.6) follows from every
currently registered static, spectral-combinatorial, finite-rank and
rare-atom input.  What remains is precisely a same-sequence statement about
the actual `b_1<->a_2` graph histories.

**Status.**  This memo proves the sidewise Hilbert--Schmidt half of the
proposed two-arm swap control under literal atom-feature provenance, reduces
AFS to one-sided real cross-energy retention, and supplies a mandatory
R-730/R-742-compatible stress.  It proves neither the retention estimate nor
a multiple-mixing theorem/counterexample.
