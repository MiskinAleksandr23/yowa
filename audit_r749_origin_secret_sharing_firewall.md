# Frozen audit of R-749: origin/secret-sharing firewall

## 0. Audit verdict and frozen inputs

**Verdict: ACCEPT.**  The frozen R-749 report is mathematically consistent
with the registered hierarchy and keeps every remaining origin claim open.
It proves a grouped marked coefficient and several exact no-go/firewall
statements; it proves neither AFS nor a graph-origin realization.

The audited frozen files are

```text
77e500507672840f1ca386a82e1edd702d8015d3bff037b1378dd8fe3785f50f
  origin_secret_sharing_firewall_r749.md

9ba8bd7601aff9b4858dab5bd3e7e02e5ef2323a44bbc1951e005dfb891e2eb4
  verify_r749_origin_secret_sharing_firewall.py

d57061e419addc4e96faf3e098807e8566e5c2c214007b9f16485000e4453276
  origin_secret_sharing_firewall_r749.sha256
```

The two auxiliary memos used only as scoped supporting audits are

```text
9455ffef67996bc60de03f23215541b5560ea369493658b89aa1b1f4b45eab94
  r749_filtration_adapted_label_memo.md

abcde1883ebadeb3ca4f00571e0b5848cd4639ac551feba48d3211c3e39c3be8
  r749_afs_hostile_memo.md
```

The primary manifest contains exactly the first two content hashes.  This
audit did not edit any of the five frozen inputs.

The primary checker was run independently and prints

```text
R-749 origin/secret-sharing firewall audit: PASS
finite-label trace and atom ledgers: PASS
Bernoulli moving-label chronology stress: PASS
canonical prefix-face decay and recursive incompatibility: PASS
entropy/KL inequality directions: PASS
verdict: AFS, label, graph+chron and split gates remain OPEN
```

The rest of this report rederives the claims rather than treating that output
as a proof.

---

## 1. Recursive full-proper incompatibility

At depths `d` and `d+1`, a canonical newest-digit block has `N_d=r^d`
coordinates, strictly fewer than `N_(d+1)=rN_d`.  If the depth-`d+1` law is
full-proper on leaves, that block marginal is product.  Projective hierarchy
compatibility simultaneously requires it to equal `eta_d`.  Thus it cannot
equal a nonproduct `eta_d`.

This proves exactly

```text
one-depth full-proper H_N family + nonproduct recursive block; CLOSED NO.
```

It does not rule out recursive laws with only the registered lower-order
properness.  In particular it does not apply to the affine pairwise stress,
whose large proper blocks are deliberately dependent.

---

## 2. Affine secret sharing and the graph-origin firewall

For

```text
Z_0=A,       Z_1=A+B,       Z_3=A+3B
```

every pair is Haar product: each corresponding integer `2 x 2` matrix has
nonzero determinant and hence induces a surjective torus homomorphism.  The
triple is nonproduct because

```text
2Z_0-3Z_1+Z_3=0 mod 1.
```

For a threshold `r`, evaluation of an integer polynomial of degree at most
`r-2` at any `r-1` distinct integer labels has a nonzero Vandermonde
determinant.  Hence every `r-1` tracks are Haar product, while `r` tracks lie
in a proper subtorus.  The report therefore correctly rejects any inference
from exact independence of all smaller coalitions to independence of the
secret-sharing coalition.

The coherent label sets

```text
S_d={sum_(j<d) delta_j 10^j: delta_j in {0,1,3}}
```

have the exact block recursion

```text
S_(d+1)=disjoint union_(c in {0,1,3})(c10^d+S_d).
```

The decoder proof is complete.  Equality of the fixed Q-independent payload
sums first produces a permutation `pi` of `S_d`.  Outside the null torsion
set, subtraction at labels zero and one forces `pi` to be affine.  Diameter
forces slope `+1` or `-1`; the positive slope is the identity and reflection
fails because `max(S_d)-1` has a forbidden terminal digit `2`.  Thus the flat
sum recovers `(A,B)` almost surely and the abstract conditional diagonal is
maximal.

This law has exact block marginals and pairwise word independence, but it is
not the full registered proper-slab hierarchy and is not a separated graph
cluster of its Bernoulli marginal.  A genuine separated one-`T` realization
of its nonproduct base triple would itself be a failure of threefold mixing.
R-749 correctly treats this as an implication stress, not as an embedding
lemma or a counterexample.

---

## 3. Finite-alphabet information theorem

Let `X=(X_1,...,X_N)` satisfy the hypotheses of Proposition 3.1 and put
`S=sum_i X_i`.  With total variation normalized as half the `l1` distance,

```text
|E(X_i|S=s)-E X_i| <=2B TV(P_(i,s),P_i).
```

Pinsker therefore gives

```text
||E(X_i|S)||_2^2 <=2B^2 I(X_i;S).                  (3.1)
```

The information identity and conditional entropy subadditivity give

```text
sum_i I(X_i;S)
 =TC(X)+H(X)-sum_i H(X_i|S)
 <=TC(X)+I(X;S).                                    (3.2)
```

Every `N-1` coordinates are independent, so

```text
H(X)>=(N-1)H(X_1),       TC(X)<=H(X_1).             (3.3)
```

The sum is a function of an `ell`-component count vector, hence

```text
H(S)<=log binom(N+ell-1,ell-1).                     (3.4)
```

Dividing (3.1)--(3.4) by `N` proves the displayed
`O_(B,ell)(log N/N)` bound with the stated constant.  If every share is
measurable from `S` and its variance is bounded below, the left side is
bounded below, so exact fixed-alphabet decoding is indeed impossible at
large `N`.

For a fixed orbit window `G_L`, the same proof uses

```text
I(X(0);G_L)<=H(G_L)<=sum_(|n|<=L)H(S_n),
```

and each `S_n` has at most the same number of count vectors.  This proves
the factor `(2L+1)` in R-749.  The bound vanishes also for
`L=o(N/log N)`.  It does not apply to the complete orbit without the uniform
martingale-tail interchange (3.12), and it does not apply to the fixed
continuum-valued Borel decoder of R-748.  Those limitations are explicit in
the frozen report.

---

## 4. Entropy ledger: exact direction and exact limitation

R-372 gives

```text
s^d h <=h_d<=r^d(h-i)+s^d i,       s=r-1.
```

For the `N_d=r^d` leaf vector,

```text
TC_d=N_dh-h_d,
```

so subtraction reverses the appropriate sides and yields

```text
(r^d-s^d)i <=TC_d<=(r^d-s^d)h.
```

For fixed `i>0` this permits an extensive information budget.  Substitution
into the universal inequality of Section 3 consequently cannot prove an
`o(N_d)` sum of label informations.  This is a no-go for that entropy-bound
method, not a claim that the affine stress has the full proper-slab origin.
The frozen report maintains that distinction.

---

## 5. Grouped finite-label coefficient

The R-438 fourth-moment estimate, in the explicitly stated amplified
`r>=5` scope, makes clipping uniform in depth.  A fixed finite grid then
gives a finite label `L_d`, an orthogonal Markov projection

```text
P_d=E(.|sigma(L_d)),        rank(P_d)<=m,
```

and

```text
||(I-P_d)v_d||_2<=epsilon.
```

Thus Pythagoras proves

```text
T_d=<v_d,P_dv_d>
   >=||q||_2^2-epsilon^2.                            (5.1)
```

The normalized persistent word vectors form an orthonormal family.  The
trace of a rank-`m` projection on any such family is at most `m`, giving

```text
D_d^lab=N_d^(-1)sum_w||P_dX_w||_2^2
       <=m||q||_2^2/N_d.                            (5.2)
```

If `a_(gamma,w)=E(X_w|A_gamma)`, direct expansion gives

```text
T_d=sum_gamma p_gamma
       |N_d^(-1/2)sum_w a_(gamma,w)|^2,

D_d^lab=N_d^(-1)sum_(gamma,w)
       p_gamma|a_(gamma,w)|^2,
```

and their difference is exactly the stated `u!=w` atom-cross sum.  The
equivalent integral convention replaces `p_gamma` by `p_gamma^(-1)`; the
primary report and its supporting memo each use their declared convention
consistently.

For `b_gamma=E(v_d|A_gamma)`, Holder gives

```text
p_gamma|b_gamma|^2
 =p_gamma^(-1)|int_(A_gamma)v_d|^2
 <=||v_d||_4^2 sqrt(p_gamma).                       (5.3)
```

Deleting at most `m` atoms of mass below `delta` removes at most
`mC_4^2sqrt(delta)` from total response.  Since the deleted diagonal is
nonnegative, it cannot lower the retained deleted coefficient by more than
that amount.  This verifies (6.9c).

The provenance scopes are essential and correct:

* the **full, untruncated** label partition defines the positive
  coarsened-anchor probability law and inherits proper faces by privacy;
* rare-atom deletion leaves only a bounded marked scalar sub-sum, not a
  joining or a proper-face law;
* the grouped atom tests can be evaluated on the completed grouped graph
  rows, but the label has not been compiled into an unweighted interleaved
  graph cluster;
* the finite-rank full-label law is not thereby invariant or graph-origin.

Thus `grouped fixed finite-label marked coefficient; PROVED` is accepted
only with these firewalls.

---

## 6. Canonical prefix-face projection

Group the flat by its oldest digit:

```text
v_d=r^(-1/2)sum_j Y_(d,j).
```

The sigma-fields of any two distinct oldest slabs are independent because
two slabs form a proper family for `r>=3`.  Every `Y_(d,j)` is centered, so

```text
E(v_d|S_(d,0))=r^(-1/2)Y_(d,0).                    (6.1)
```

The canonical face `A_(k,d)` lies inside the zero slab and pulls back
`A_(k,d-1)`.  Iterating (6.1) gives

```text
E(v_d|A_(k,d))
 =r^(-(d-k)/2)iota_(k,d)v_k.                        (6.2)
```

Persistent-word orthogonality gives `||v_k||_2=||q||_2`, hence

```text
||E(v_d|A_(k,d))||_2^2
 =r^(-(d-k))||q||_2^2.                              (6.3)
```

Every label or Markov contraction that factors through this face obeys the
same response bound by conditional-expectation contractivity.  Taking `k=1`
proves the exact `r^(1-d)` decay for the canonical first-prefix repair.

This is not a theorem about every sigma-field that could be physically
visible before a swap.  R-749 explicitly leaves every channel not proved to
factor through this face or its Markov bottleneck open.  The claimed
`CLOSED NO` scope is therefore accepted.

---

## 7. Moving-label stress and AFS

For odd `N` iid fair signs at block index `m`, permutation symmetry gives

```text
E(X_(w,m)|sign(S_m))=beta_N sign(S_m),
beta_N=E|S_m|/N=c_N/sqrt(N).
```

It follows exactly that

```text
T_N=c_N^2,
D_N=c_N^2/N,
E_N^grp=c_N^2(1-1/N).
```

If the label block `m` and payload block `n` differ, independence and
centering make every conditional projection zero.  Hence the synchronized
average remains `E_N^grp`, whereas the rectangular average is
`E_N^grp/J`.  This proves only that finite alphabet, finite rank and
self-generation do not license a moving-test swap.  The report explicitly
does not identify this rectangular stress with the actual R-425
interleaving and therefore does not claim a counterexample to AFS.

For atom features `z_w`, the identities

```text
T=N||zbar||^2,
D=N^(-1)||A||_HS^2,
E_grp=(N-1)||zbar||^2
      -N^(-1)sum_w||z_w-zbar||^2
```

follow by one variance expansion.  If grouped and interleaved arm matrices
have bounded response and normalized Hilbert--Schmidt energy, expansion of
their polarized inner products shows that

```text
sum_(sharp=L,R)[||(A^(int,sharp)-A^grp)e_N||_2
 +N^(-1/2)||A^(int,sharp)-A^grp||_HS]=o(1)
```

implies `Re E_int=E_grp+o(1)`.  This validates (6.31) as a sufficient
response-weighted chronology target.  No such estimate is proved.

---

## 8. Final scope table

The frozen report supports exactly the following terminal ledger:

```text
recursive full-proper shortcut;                    CLOSED NO
fixed finite-alphabet fixed-window D>=c shortcut;  CLOSED NO
fixed proper-correlation shortcut;                 CLOSED NO
grouped finite-label marked lower frame;            PROVED
canonical prefix-face fixed-response repair;        CLOSED NO
moving-label grouped-to-interleaved AFS;             OPEN
origin-sensitive complete-orbit label dilution;     OPEN
same-sequence interleaved graph coefficient;         OPEN
normalized edge splitting;                          OPEN.
```

In the registered gate notation, `G_AFS`, `G_label`, `G_graph+chron` and
`G_split` all remain open.  AFS is only one sufficient scalar route inside
`G_graph+chron`.  R-749 gives no off-diagonal graph counterexample and no
new mixing order.

