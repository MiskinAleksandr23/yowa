# R-749 memo: frozen-prefix labels lose the flat response

## 0. Result

The finite quantized orbit-window projection gives a positive grouped
off-word coefficient with a label alphabet whose size is fixed before the
hierarchy depth.  It does not repair chronology.  In fact the literal
canonical frozen-prefix-face version is impossible for an exact reason
internal to the ordered one-`T` hierarchy.  This does not cover every
sigma-field which may be physically visible before a swap.

Let `r=s+1>=3`, let `eta_d` be the genuine ordered hierarchy, and put

```text
v_d=r^(-d/2)sum_(w in [r]^d)J_wq,        q in L2_0(mu).       (0.1)
```

If a label at depth `d` factors through the canonical registered face
`A_(k,d)` defined below, then

```text
<v_d,E(.|label)v_d>
 <=r^(-(d-k))||q||_2^2.                                  (0.2)
```

In particular, a canonical prefix-face label attached to `b_1` while it is
moved past `a_2,...,a_d` has retained response at most

```text
r^(1-d)||q||_2^2=o(1).                                  (0.3)
```

Thus a label factoring through the canonical frozen-prefix face cannot retain
the positive grouped coefficient.  The whole-depth orbit-window label is
necessarily a moving test at the first `b_1 <-> a_2` exchange.  The remaining
input is a new same-sequence averaged finite-window swap estimate, not a
better choice inside that canonical face.

## 1. The grouped finite-label coefficient

For the grouped quantization statement use the already licensed amplified
hierarchy with current arity `r>=5`, so that the R-438 physical fourth-moment
bound is available.  The prefix-projection lemma in Section 3 needs only
`r>=3`.

Fix a clipping level, a finite orbit window and a finite quantizer before
letting `d` grow.  Write

```text
L_d=(pi_eta(clip_K(U_d^n v_d)))_(|n|<=H) in Gamma,
m=|Gamma|,
P_d=E(.|sigma(L_d)).                                    (1.1)
```

The choices may be made so that

```text
||v_d-P_dv_d||_2<=epsilon,
T_d:=<v_d,P_dv_d> >=||q||_2^2-epsilon^2.               (1.2)
```

Since the vectors `{J_wq/||q||_2}` are orthonormal and `rank(P_d)<=m`,

```text
D_d:=r^(-d)sum_w||P_dJ_wq||_2^2
 <=m||q||_2^2/r^d=o(1).                                (1.3)
```

For the atoms `A_gamma={L_d=gamma}`, put

```text
p_gamma=eta_d(A_gamma),
a_(gamma,w)=int_(A_gamma)J_wq d eta_d.                 (1.4)
```

Discard zero-mass atoms.  Then

```text
T_d=sum_gamma p_gamma^(-1)
       |r^(-d/2)sum_w a_(gamma,w)|^2,                 (1.5)

D_d=r^(-d)sum_(w,gamma)
       p_gamma^(-1)|a_(gamma,w)|^2,                   (1.6)

E_d^grp:=T_d-D_d
 =r^(-d)sum_(u!=w,gamma)
       p_gamma^(-1)a_(gamma,u)conjugate(a_(gamma,w))  (1.7)
 >=||q||_2^2-epsilon^2-o(1).
```

Fixed cardinality alone does not bound the coefficients `p_gamma^(-1)`.
The physical fourth-moment bound supplies the required harmless rare-atom
truncation.  If `||v_d||_4<=C_4` and

```text
b_gamma=E(v_d|A_gamma),
```

then Holder gives

```text
p_gamma|b_gamma|^2
 =p_gamma^(-1)|int_(A_gamma)v_d|^2
 <=C_4^2 sqrt(p_gamma).                              (1.7a)
```

The total `T_d` carried by the at most `m` atoms with `p_gamma<delta` is at
most `mC_4^2sqrt(delta)`.  Since each atom contribution to `E_d^grp` is its
`T` contribution minus a nonnegative diagonal contribution, discarding all
such atoms lowers `E_d^grp` by at most the same amount.  After choosing one
fixed `delta>0`, the retained normalized atom indicators have
`L-infinity<=delta^(-1/2)` and every weight is at most `delta^(-1)`.  Thus
the open swap may be stated for a uniformly bounded finite catalogue; rare
atoms are not an additional gate.

More precisely, for `Gamma_(d,delta)={gamma:p_gamma>=delta}`, let

```text
E_(d,delta)^grp
 :=r^(-d)sum_(u!=w,gamma in Gamma_(d,delta))
       p_gamma^(-1)a_(gamma,u)conjugate(a_(gamma,w)).
```

Then

```text
E_(d,delta)^grp
 >=||q||_2^2-epsilon^2-m||q||_2^2/r^d
   -mC_4^2sqrt(delta).                              (1.7b)
```

This retained catalogue is only a bounded marked scalar sub-sum evaluated
on the same underlying probability graph row.  It is not itself a joining
or a proper-face probability law.

This is an exact grouped coefficient.  Its two copies have completed
histories

```text
(a_1,...,a_d), (b_1,...,b_d).                         (1.8)
```

The physical hierarchy has the order

```text
(a_1,b_1),...,(a_d,b_d).                              (1.9)
```

Already at depth two, (1.8) to (1.9) moves `b_1` past `a_2`.  The atom test
in (1.4) is a function of the completed flat and therefore depends on
`a_2`; ordinary WOT convergence is only for a fixed test.

## 2. Exact orientation of the prefix filtration

The word convention of the ordered hierarchy is

```text
w=(w_1,...,w_d): newest outer -> oldest inner,
t_w(m_1,...,m_d)=sum_(j=1)^d p_(w_j)(m_j),
p_0=0.                                                (2.1)
```

For `j in [r]`, let

```text
S_(d,j)=sigma{x_(u,j):u in [r]^(d-1)}                (2.2)
```

be the oldest/innermost `j`-slab.  The actual recursion says that each slab
has law `eta_(d-1)` and every proper family of the `r` such slabs has product
law.  Hence, because `r>=3`, `S_(d,0)` and `S_(d,j)` are independent for
`j!=0`.

This is deliberately the innermost-slab identity.  Complete newest faces at
positive depth need not be independent, and no such claim is used here.

For `1<=k<=d`, define

```text
A_(k,d)=sigma{x_(u,0^(d-k)):u in [r]^k}.             (2.3)
```

It is the pullback of the full depth-`k` state obtained by successively
fixing the oldest inner digits to zero.  At finite graph scale, every cell
in (2.3) has time

```text
sum_(j=1)^k p_(u_j)(m_j),                            (2.4)
```

so the test is independent of the future indices `m_(k+1),...,m_d`.
Consequently (2.3), rather than an assumed axis symmetry, is the literal
canonical frozen-prefix face in the registered cell ledger.  It is not
identified here with every sigma-algebra physically visible before a swap.

## 3. Prefix-projection lemma

### Lemma 3.1

Let `iota_(k,d)` denote the pullback from `eta_k` to the face (2.3).  Then

```text
E(v_d|A_(k,d))
 =r^(-(d-k)/2)iota_(k,d)v_k,                         (3.1)

||E(v_d|A_(k,d))||_2^2
 =r^(-(d-k))||q||_2^2.                              (3.2)
```

#### Proof

Group (0.1) by its oldest digit:

```text
Y_(d,j)=r^(-(d-1)/2)sum_(u in [r]^(d-1))J_(u,j)q,
v_d=r^(-1/2)sum_(j in [r])Y_(d,j).                   (3.3)
```

Every `Y_(d,j)` is centered and is measurable with respect to `S_(d,j)`.
The proper-slab product identity therefore gives

```text
E(Y_(d,j)|S_(d,0))=0          (j!=0),
E(Y_(d,0)|S_(d,0))=Y_(d,0).                          (3.4)
```

Thus

```text
E(v_d|S_(d,0))=r^(-1/2)Y_(d,0).                     (3.5)
```

Inside the zero slab the law is `eta_(d-1)` and `A_(k,d)` is the
corresponding pullback of `A_(k,d-1)`.  Iterating (3.5) and using the tower
property proves (3.1).

The physical word identity

```text
J_u^*J_w=1_(u=w)I                                   (3.6)
```

gives `||v_k||_2=||q||_2`.  Since `iota_(k,d)` is an isometry, (3.2)
follows.  QED.

### Corollary 3.2 (canonical frozen-prefix-face labels lose response)

Let `L` be any finite-valued label satisfying

```text
sigma(L) subset A_(k,d),       P_L=E(.|sigma(L)).    (3.7)
```

Then

```text
<v_d,P_Lv_d>=||P_Lv_d||_2^2
 <=r^(-(d-k))||q||_2^2.                              (3.8)
```

Indeed `P_Lv_d=P_LE(v_d|A_(k,d))`, and conditional expectation is a
contraction.  Finiteness of the label is not needed for this upper bound.
More generally, if a common-label channel is represented by a Hilbert
contraction `K` and reads only `A_(k,d)`, in the exact sense

```text
K=K E(.|A_(k,d)),                                    (3.9)
```

then its correlation operator `K^*K` obeys

```text
<v_d,K^*Kv_d>=||Kv_d||_2^2
 <=||E(v_d|A_(k,d))||_2^2.                           (3.10)
```

This includes a randomized Markov label whose kernel is measurable over the
prefix sigma-algebra; it is contraction/data processing after (3.9).

For the canonical registered prefix channel attached to the first replica
`b_1`, the relevant face is `A_(1,d)`; taking `k=1` in (3.8) proves (0.3).
No claim is made for a different physically visible pre-swap channel unless
it is proved to factor through this face or the contraction (3.9).

## 4. What remains open

The canonical frozen-prefix-face replacement therefore closes negatively:

```text
whole-depth finite orbit-window label -> positive grouped E_grp; PROVED
replace it by a canonical A_(k,d)-face label -> retain c>0;      CLOSED NO
```

Other physically visible adapted channels remain open unless they are proved
to factor through `A_(k,d)` or (3.9).  One explicit remaining route is an
origin-sensitive exchange statement for the nonadapted whole-depth atoms.
With the retained catalogue above, its schematic form is

```text
Re E_(d,delta)^int(L_d)
 >=E_(d,delta)^grp(L_d)-o(1),                        (4.1)
```

where every retained summand must be evaluated on one common unweighted
pairwise-separated levelwise interleaved proper-face graph row; their marked
scalar sum is not itself a joining and need not be manifestly real before
taking the displayed real part.  At `d=2`, (4.1) must legitimately move
`b_1` past `a_2` while the atom test depends on `a_2`.  No registered
fixed-test WOT, axis-permutation, finite-factor, or compactness identity
does this.

Equivalently, one would need a finite-state posterior/coupling theorem whose
state may be prepared before `a_2` without being measurable only in
`A_(1,d)`.  Such a state necessarily carries future-dependent information;
realizing it by an unweighted graph row, rather than an external or weighted
kernel, is exactly the open same-`T` input.

No multiple-mixing theorem and no counterexample is obtained.
