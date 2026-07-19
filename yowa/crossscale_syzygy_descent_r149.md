# R-149: cross-scale Laurent syzygies, common-binomial load, and the finite-prefix soundness barrier

## 0. Scope and verdict

Work after the homogeneous cyclic-root reduction.  Thus `T` is one fixed
mixing automorphism, `G` is one fixed balanced sign, and

```text
p_m=sum_(a in A_m)u^a in F_2[u,u^(-1)],
|A_m|=r,       min_(a!=b in A_m)|a-b| -> infinity,
b_m:=E X_(p_m) -> rho !=0,                              (0.1)
X_q:=product_(a in supp(q)) G o T^a.
```

At a least failed order all proper separated subchecks tend to zero.  This
note tests whether relations between *different* `p_m` can turn (0.1) into
a lower-order coefficient without a rate of mixing.

There are two exact conclusions.

1. Every finite collection of filters has a common binomial multiple.  If
   several biased-filter presentations of that binomial are compared in
   one common mixing process, their total quotient load must satisfy the
   sharp inequality (2.8) below.  This is a genuine cross-scale consequence,
   but it weights a presentation by its full Hamming cost.  In a Frobenius
   AP chain those costs grow exponentially down the chain, and the whole
   inequality gives no improvement over the familiar two-row ceiling
   `|rho|<=1/2`.
2. A completely general finite-prefix soundness bound explains why one
   cannot repair that loss by taking arbitrarily many translates after
   fixing finitely many scales.  A source flip at one logical site violates
   at most `r` translated checks of each filter type.  Hence every network
   made from `M` fixed filters has relative logical coset distance at most
   `rM/|E|`.  Positive soundness therefore requires the number of moving
   filter types to grow proportionally with the network.  Ordinary mixing
   and the ergodic theorem give concentration only after the finite family
   has been fixed; they give no estimate uniform in precisely this growing
   family.

These statements retain the one-dimensional cyclic origin and all exact
Laurent syzygies.  They do not establish the desired descent.  The remaining
step would have to turn the unbounded moving-type network into a fixed-test
estimate, or prove a new cross-scale soundness inequality not defeated by a
localized source flip.  That step is theorem-strength relative to the
homogeneous multiple-mixing assertion.

All polynomials are Laurent polynomials over `F_2`.  Multiplying by a
monomial is harmless throughout and deals with arbitrary negative times.

## 1. Exact cross-filter ledger

The orbit-lamp map is a homomorphism:

```text
X_(q+q')=X_q X_(q'),          X_(u^tq)=U^tX_q.          (1.1)
```

For the syndrome process `Y^m_t=X_(u^t p_m)`, commutativity gives the
Koszul identity

```text
product_(a in A_l) Y^m_a
 =X_(p_mp_l)
 =product_(a in A_m) Y^l_a.                            (1.2)
```

The two sides use `r` complete rows.  If `m` is fixed and `l->infinity`,
the left side is an `r`-fold correlation of the fixed factor process
`Y^m`; least-order minimality supplies only orders `<r`.  If both indices
move, both observables in (1.2) move.  Thus (1.2) is an exact identity but
not an order-lowering estimate.

For a finite family `p_1,...,p_M`, its joint cellular output is one gcd
output.  If `d=gcd(p_1,...,p_M)`, `p_j=dq_j`, and
`d=sum_j a_jp_j`, then

```text
Phi_dX=sum_j Phi_(a_j)Phi_(p_j)X,
Phi_(p_j)X=Phi_(q_j)Phi_dX.                            (1.3)
```

This is exact reconstruction with potentially large Laurent supports.  It
does not propagate soft expectations through the Bezout sum.

For tail gcds

```text
(d_M)=(p_m:m>=M),                                     (1.4)
```

one has `d_M|d_(M+1)`.  The chain may stabilize, or its span may diverge.
The Frobenius family in Section 3 realizes the latter alternative with
`d_M=p_M`.  Noetherian stabilization of *prefix* ideals therefore gives no
tail-complexity bound.

## 2. The common-binomial load inequality

We first record the elementary algebra with all quantifiers.

### Lemma 2.1 (a common binomial for every finite family)

For nonzero Laurent polynomials `p_1,...,p_M` there is `L>=1` such that

```text
p_j | 1+u^L                  for every j<=M.            (2.1)
```

If a family contains normalized polynomials of spans tending to infinity,
then every corresponding sequence of common exponents `L` tends to
infinity.

#### Proof

Normalize a polynomial to have nonzero constant term.  In the finite ring
`F_2[u]/(p_j)`, the class of `u` is a unit, hence has finite multiplicative
order `ell_j`; consequently `p_j|1+u^(ell_j)`.  Take a common multiple of
the finitely many `ell_j`.  The identity

```text
(1+v)(1+v+...+v^(k-1))=1+v^k                         (2.2)
```

shows that divisibility persists at a multiple.  Finally, if a normalized
`p` divides `1+u^L`, then `deg p<=L`; this proves the last assertion.  QED.

Fix a finite index set `J` and a common binomial

```text
B=1+u^L=p_jq_j,              C_j=wt(q_j).              (2.3)
```

The quotient is unique.  Let `s_j=sign(b_j)` when `b_j!=0`, and orient
every translated row sign by

```text
A_(j,t)=s_j X_(u^t p_j),
P(A_(j,t)=-1)=(1-|b_j|)/2.                             (2.4)
```

Multiplying the occurrences in `q_j` gives

```text
product_(t in supp(q_j)) A_(j,t)
 =eta_j X_B,
eta_j=s_j^(C_j) in {+1,-1}.                            (2.5)
```

### Theorem 2.2 (common-binomial load)

For either sign `eta`, put `J_eta={j in J:eta_j=eta}`.  Then

```text
|J_eta| P(eta X_B=-1)
 <=(1/2)sum_(j in J_eta) C_j(1-|b_j|).                 (2.6)
```

Consequently, suppose `J=J_M` exhausts infinitely many increasingly
separated filters, choose a nonempty sign class with
`|J_(M,eta)|>=|J_M|/2`, and let the common exponent satisfy
`L_M->infinity`.  After passage to a fixed sign subsequence, mixing and
centering give

```text
P(eta X_(1+u^(L_M))=-1)->1/2,                          (2.7)
```

and hence

```text
liminf_M [1/|J_(M,eta)|]
 sum_(j in J_(M,eta)) C_(j,M)(1-|b_j|) >=1.            (2.8)
```

In particular, if `|b_j|>=a` on the selected family, then

```text
liminf_M [1/|J_(M,eta)|]sum_j C_(j,M)>=1/(1-a).        (2.9)
```

#### Proof

On the event `eta X_B=-1`, equation (2.5) says that, for every
`j in J_eta`, at least one of the `C_j` oriented row occurrences is `-1`.
Thus pointwise

```text
|J_eta| 1_{eta X_B=-1}
 <=sum_(j in J_eta)sum_(t in supp(q_j))
                         1_{A_(j,t)=-1}.               (2.10)
```

Taking expectations and using (2.4) proves (2.6).  For (2.7),
`X_B=G(G o T^L)` and ordinary twofold mixing gives expectation zero as
`|L|->infinity`; a sign of mean tending to zero is asymptotically fair.
Equations (2.8)--(2.9) follow.  QED.

For one representation, (2.8) is precisely the bounded-certificate
inequality

```text
|rho|<=1-1/C.                                         (2.11)
```

The point of (2.8) is that it compares arbitrarily many scales in one
measure.  Its limitation is equally exact: long quotients are charged in
full, and Laurent algebra supplies no scale-free upper bound on that load.

## 3. Frobenius/AP computation

Put

```text
N_j=2^j,
p_j=1+u^(N_j)+u^(2N_j)=(1+u+u^2)^(N_j).               (3.1)
```

For `0<=j<=M`, the binomial

```text
B_M=1+u^(3N_M)                                        (3.2)
```

is a common multiple.  Its quotient by `p_j` is

```text
q_(j,M)=(1+u^(N_j))
          sum_(a=0)^(2^(M-j)-1) u^(3aN_j).            (3.3)
```

The two summands occupy residues `0` and `1` modulo `3`, so there is no
cancellation and

```text
C_(j,M)=wt(q_(j,M))=2^(M-j+1).                        (3.4)
```

Thus the all-scale load is exponential:

```text
sum_(j=0)^M C_(j,M)=2^(M+2)-2.                        (3.5)
```

Theorem 2.2 therefore becomes weaker, not stronger, when all earlier scales
are adjoined.  Keeping only `j=M` gives the genuine identity

```text
(1+u^(N_M))p_M=1+u^(3N_M)                              (3.6)
```

and the sharp conclusion `|rho|<=1/2`.

Sharpness of the *probability inequality* below that threshold is literal.
For every `|rho|<=1/2`, two signs `A,B` have the law

```text
P(A=a,B=b)=1/4(1+rho a+rho b),                         (3.7)
```

which is nonnegative, has `EA=EB=rho`, and has `EAB=0`.  Hence the
two-row identity alone cannot force the endpoint coefficient away from zero
for small bias.  The finite Gibbs constructions for the filters (3.1)
realize every finite hierarchy inside a mixing Markov process; their mixing
threshold simply moves past the largest displayed endpoint.  They do not
give one common infinite mixing law.

## 4. Finite-prefix logical soundness is necessarily zero

The next lemma is independent of AP geometry and retains arbitrary signed
translations.

Let `P={p_1,...,p_M}` be distinct nonzero filters with
`wt(p_j)<=r`.  Let `E` be a finite set of distinct labelled occurrences

```text
e=(j,t),             a_e=u^t p_j.                     (4.1)
```

On the finite union of their sites together with the support of a chosen
logical character, regard an input as a bit vector `x` and write

```text
(A_Ex)_e=<a_e,x> in F_2.                              (4.2)
```

For a nonzero logical character `b` supported on this finite set, define the
scalar coset soundness

```text
delta_E(b)=min{wt(A_Ex)/|E|:<b,x>=1}.                  (4.3)
```

No assumption that `b` belongs to the row span is needed.

### Theorem 4.1 (localized-flip bound)

For every nonzero `b`, every site `s in supp(b)` gives

```text
delta_E(b)
 <=deg_E(s)/|E|
 <=rM/|E|,                                             (4.4)
```

where `deg_E(s)` is the number of displayed row occurrences containing
`s`.  Consequently, for a fixed finite filter family and any sequence of
networks with `|E|->infinity`,

```text
delta_E(b)->0                                          (4.5)
```

uniformly in the logical character `b`.

#### Proof

Take the input `x=1_{s}`.  Since `s in supp(b)`, one has `<b,x>=1`.
The syndrome coordinate `(A_Ex)_e` equals one exactly when the row
occurrence `a_e` contains `s`, proving the first inequality.  For a fixed
filter `p_j`, and for each `a in supp(p_j)`, there is at most one translate
`t=s-a` whose occurrence contains `s`.  Hence at most `wt(p_j)<=r`
occurrences of type `j` contain `s`.  Summing over `M` types proves (4.4).
QED.

Repeated copies of the same labelled occurrence do not evade the theorem:
they are the same random variable and give no new mixing or concentration.
Equivalently, in a weighted test the numerator in (4.4) is the total weight
incident to `s`; duplicating a row duplicates both its deterministic vote
and its probabilistic error cost.

### Corollary 4.2 (the exact order-of-limits barrier)

Suppose a proposed descent fixes `M` filters, then takes more and more
translated checks in order to invoke Birkhoff or ordinary mixing for those
fixed check observables.  No pointwise logical soundness constant survives:
it is at most `rM/|E|`.

Conversely, maintaining `delta_E(b)>=delta>0` forces

```text
M>=delta |E|/r.                                        (4.6)
```

Thus the number of moving filters must grow with the test.  Qualitative
mixing supplies, for each fixed finite family, a threshold after that family
has been fixed; it gives no threshold uniform over (4.6).  This is exactly
the forbidden exchange

```text
for every M there exists N(M)
       versus
there exists N controlling an unbounded M.             (4.7)
```

The bound is a property of one-dimensional translated Laurent rows, not an
abstract CSP estimate.  It applies equally to AP, Sidon, superlacunary, and
resonant filters.

## 5. Stress tests against a claimed cross-scale descent

### 5.1 Noisy one-filter law

For a fixed nonmonomial `p`, the canonical mixing cellular law with iid
syndrome of mean `theta`, `0<|theta|<1`, has Fourier transform

```text
E X_f=0                    if p does not divide f,
E X_(pq)=theta^(wt(q)).                                  (5.1)
```

If `pq=1+u^L` and `wt(q)->infinity`, the endpoint coefficient tends to
zero.  Thus no cross-scale argument may replace the full quotient load in
(2.8) by its number of endpoints, degree, or gcd rank.

### 5.2 Frobenius hierarchy

Equations (3.3)--(3.5) exhibit the two possible mistakes simultaneously.
The source boundary has only two endpoints, but its presentation uses
exponentially many earlier row occurrences.  Treating those occurrences as
independent would require a mixing estimate for a family growing with `M`;
fixing the family first leaves the logical soundness bounded by Theorem 4.1.

### 5.3 Symmetric simplex/Frobenius grids

In the symmetric common-scale complex the incidence operator is
multiplication by `L=x_0+...+x_(r-1)`.  Every nonzero boundary has weight at
least `r`, and the weight-`r` boundaries are precisely translated Frobenius
rows.  Hence bounded-depth syzygies return the original unavailable arity,
not a proper one.  The coherent full-support noisy simplex tower realizes
all of these identities while retaining the soft top coefficient.  Its
failure to lie on one cyclic axis is not repaired by (2.8) or (4.4).

### 5.4 Sidon and superlacunary rows

For rows such as

```text
{0,B_m,B_m^2,...,B_m^(r-1)},       B_m->infinity,       (5.2)
```

every preassigned bounded-depth multiset evaluation is collision-free.
Thus no bounded syzygy lowers support.  An unbounded Laurent certificate
eventually exists because every one-variable polynomial divides a binomial,
but its check family lies in the growing-type/growing-load regime measured
by (2.8) and (4.6).

### 5.5 Finite Markov realizability

For every finite filter list, the positive finite-range Gibbs potential
`lambda sum_j X_(p_j)` has a primitive mixing Markov equilibrium and can
make every selected top coefficient arbitrarily close to one.  When the
finite gcd is nontrivial, convolution symmetry kills every character
outside its ideal, including the proper subchecks in the Frobenius test.
Therefore no theorem using only finitely many cross-scale syzygies can
contradict mixing.  The measure must remain fixed while the family grows.

## 6. What survives and the exact missing step

The valid chain is

```text
one fixed mixing law with infinitely many biased separated rows
  => every finite tail has exact gcd/Koszul/binomial syzygies
  => common-binomial quotient loads obey (2.8)
  => any fixed-filter translated soundness network obeys (4.4).
                                                               (6.1)
```

Neither arrow yields a proper nonzero coefficient.  There are only two
ways left inside this mechanism.

1. Prove a new algebraic theorem that every separated `r`-sparse sequence
   has cross-scale presentations with a soundness/load profile contradicting
   (2.8), uniformly even for Frobenius and superlacunary tails.  Equations
   (3.4) and Theorem 4.1 rule out the direct versions of such a theorem.
2. Prove a dynamical theorem which controls a network whose number of
   filter types grows as in (4.6), using only ordinary twofold mixing and the
   fact that all rows come from powers of one fixed `T` applied to one fixed
   `G`.  This would be a new rate-free cross-scale uniformity theorem.

The second statement, if it forced a proper coefficient for every possible
separated sequence, is exactly an order-lowering theorem for the homogeneous
least failed order.  It cannot be inserted as a routine diagonal argument.

## 7. Quantifier and configuration audit

1. A monomial normalization is the only use of an origin; negative and
   interlaced original times remain valid Laurent exponents.
2. The use of mixing in (2.7) concerns the fixed observable `G` at the
   explicit endpoint lag `L_M->infinity`.  No moving row observable is
   passed through mixing.
3. Theorem 4.1 is pointwise and finite.  It uses neither Cesaro convergence
   nor a probabilistic independence assumption.
4. Frobenius/AP is a stress family, not a restriction of the target
   theorem.  Sidon/superlacunary rows audit the opposite collision regime.
5. Exact Koszul identities use `r` complete rows.  Factoring their
   expectation would invoke the first unavailable mixing order.
6. The noisy recurrence and finite Gibbs laws are adversarial finite or
   special models only; none is asserted to be a counterexample to the
   original conjecture.
7. The results do not assume that pairwise-independent joinings are product,
   do not close soft expectations under an ideal, and do not replace an
   unbounded quotient by a bounded certificate.
