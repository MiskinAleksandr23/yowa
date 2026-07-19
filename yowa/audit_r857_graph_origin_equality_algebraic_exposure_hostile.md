# R-861: hostile audit of graph-origin equality exposure R-857

## 0. Verdict

**ACCEPTED / NO MATHEMATICAL REPAIR / TWO SCOPE QUALIFIERS.**

The frozen R-857 bundle survives independent hostile audit.  A bounded
common equality reshapes canonically into a Hilbert--Schmidt operator `A`;
the literal packets

```text
Z_j=M_(U^(-b_j)f)U^(-(b_j-a_j))
```

converge to `A` in WOT without evaluating the product-`L2` kernel on a
singular graph.  The iterated limit and countable diagonal selector are
legal and produce

```text
Z_(i_l)^*Z_(k_l) -> A^*A                              (0.1)
```

with all four relative packet addresses pairwise separated.  The limit is
positive trace class and has trace exactly `||h||_2^2`.  The recurrent-row
theorem and Hilbert--Schmidt covariance-wandering theorem are also correct.

The collision and iid firewalls have the claimed scope.  A positive
rank-one WOT limit of `M_fU^nM_f` is caused by fixed-test/address collisions
and does not realize the four-address chronology in (0.1).  The R-852 iid
path joinings cannot be separated graph clusters of their own Bernoulli
marginal: fixed graph cylinders factor exactly once their three address
windows are disjoint.

No counterexample to a stated R-857 theorem was found.  Two quantifier/scope
boundaries should remain explicit.

1. The diagonal argument separates the four packet addresses
   `{-b_i,-d_i,-b_k,-d_k}`.  It can simultaneously make the four original
   addresses `{a_i,b_i,a_k,b_k}` internally separated, but it does **not**
   guarantee separation of the union of all eight addresses.  For example
   `b_j=-a_j` gives the persistent cross-family collision `a_j=-b_j`.
   R-857's proof needs only the packet four-tuple and does not claim the
   eight-address property; a future release argument must not silently add
   it.
2. Zero entropy is inherited from the global localized theorem branch.  It
   is not a consequence of the displayed assumptions (0.1)--(0.2) in R-857.
   All new operator and recurrent-row conclusions are entropy-free; every
   use of zero entropy in the residual gate is conditional on that inherited
   hypothesis.

The typed C3/C4 separation is genuine.  C3 concerns `Q^*Q` and leaf
covariances on the full remote top tensor space.  R-857 begins only after an
eigenvalue-one equality vector exists, reshapes that vector, and forms a
rolewise partial trace `A^*A` on one role.  These are different operators on
different spaces; no identity merges the two gates.

Thus the all-separated trace-class release remains open.  R-857/R-861 does
not prove threefold mixing, universal multiple mixing, or a same-one-`T`
graph-origin counterexample.

---

## 1. Frozen provenance

The primary manifest
`graph_origin_equality_algebraic_exposure_r857.sha256` has SHA-256

```text
8230e5d01757e6cbb0e49a48e74abab215698163c51405a5d2445f8a0f6868fe.
```

It freezes

```text
aa2ea7b1bfb936187ebdb8277a5db587a604768870d329698498fcb5841b0f24
  r857_graph_origin_equality_algebraic_exposure_attack.md

a00dd8f8fd08f898cfca49c71e7636051dd9bf3fa494910cea8849edf80e6232
  verify_r857_graph_origin_equality_algebraic_exposure_attack.py
```

and pins the audited R-819, R-823, R-838 and R-852 bundles.  The primary
manifest and primary checker pass unchanged.  R-861 did not edit a primary
artifact.

The independent checker has SHA-256

```text
baf2f7d7fd6c354aab02533d3e3b180abd280be11e2d8d37329d4438c63d5889
  verify_audit_r857_graph_origin_equality_algebraic_exposure_hostile.py
```

and does not import the primary checker.

---

## 2. Bounded binary equality and Hilbert--Schmidt reshaping

Let

```text
h(Y,Z)=f(X),
Eh=Ef=0,
s=||h||_2^2=||f||_2^2>0.                              (2.1)
```

The remote marginal is `mu^2`, so the kernel operator

```text
(Au)(z)=integral h(y,z)u(y)dmu(y)                      (2.2)
```

is Hilbert--Schmidt and

```text
||A||_HS^2=||h||_(L2(mu^2))^2=s.                      (2.3)
```

Since `(X,Y)` and `(X,Z)` are product and `f` is centered,

```text
E[h(Y,Z)|Y]=E[h(Y,Z)|Z]=0.                            (2.4)
```

Under (2.2), these are precisely `A^*1=0` and `A1=0` (up to the harmless
choice of which kernel variable is the input).  Hence all nonzero singular
vectors lie in `L2_0`.

If `|h|<=C`, then

```text
|(Au)(z)|<=C||u||_2.                                  (2.5)
```

Thus every nonzero output singular vector is bounded by `C/sigma_r`; the
adjoint estimate gives the same conclusion for input singular vectors.  No
uniform bound as `sigma_r->0` is asserted or needed.

Complete section privacy is stronger than centering.  Conditional on either
remote role, `h(Y,Z)` has the law of `f(X)`, because it equals `f(X)` and
that source is independent of the named role.  Therefore

```text
integral |h(y,z)|^2dmu(z)=s,
integral |h(y,z)|^2dmu(y)=s                            (2.6)
```

almost everywhere.  Parseval in the Schmidt expansion turns (2.6) into the
two pointwise spherical identities in R-857.  This remains true for an
unbalanced two-valued centered secret; constant modulus is unnecessary.  The
independent checker includes such an unbalanced finite shadow.

Pointwise common-factor functional calculus and operator calculus remain
properly separated.  Bounded Borel functions of finitely many translated
common variables `h_n` are again common, and pairwise privacy makes their
centered versions pure top.  A spectral projection of `A^*A`, by contrast,
is an operator on one role and is not automatically a pointwise function of
the random variable `h`.

---

## 3. Exact packet formula and WOT limit

Write `d_j=b_j-a_j` and use `Uu=u compose T`.  Then

```text
Z_j=M_(U^(-b_j)f)U^(-d_j).                            (3.1)
```

For bounded `u,w`, substitute `r=T^(b_j)x`:

```text
<w,Z_ju>
 =integral conjugate(w(T^(b_j)x))f(x)u(T^(a_j)x)dmu(x).
                                                               (3.2)
```

The right side is a fixed bounded product test on the original graph
joining.  Passing to its cluster and using (2.1) gives

```text
lim_j<w,Z_ju>
 =integral conjugate(w(z))h(y,z)u(y)dmu(y)dmu(z)
 =<w,Au>.                                               (3.3)
```

Uniform boundedness `||Z_j||<=||f||_infinity` and density extend (3.3) to
all `u,w in L2`.  This proves `Z_j->A` in WOT.

Crucially, (3.2)--(3.3) never writes
`h(T^(a_j)x,T^(b_j)x)`.  The representative `h` appears only after the
limit, integrated against the nonsingular product marginal.  R-852's graph
restriction firewall is therefore not violated.

The adjoint and same-row identities also have the correct signs:

```text
Z_j^*=M_(U^(-a_j)conjugate(f))U^(d_j),
Z_j^*Z_j=M_(U^(-a_j)|f|^2).                            (3.4)
```

They follow from `U^nM_g=M_(U^ng)U^n` and
`d_j-b_j=-a_j`.

---

## 4. Legal all-separated selector

For fixed `i`, WOT convergence of `Z_k` gives

```text
Z_i^*Z_k -> Z_i^*A                                    (4.1)
```

in WOT.  Sending `i` later gives, coefficient by coefficient,

```text
<u,Z_i^*Av>=<Z_iu,Av> -> <Au,Av>=<u,A^*Av>.           (4.2)
```

This is an iterated limit, not an illicit multiplication of two synchronized
weak limits.

Choose a countable dense catalogue of pairs `(u_m,v_m)`.  At stage `l`,
first choose `i_l` beyond all prior indices so that (4.2) is accurate on the
first `l` pairs and

```text
|a_(i_l)|,|b_(i_l)|,|d_(i_l)|>l.                      (4.3)
```

Then keep `i_l` fixed and choose `k_l>i_l` so late that (4.1) is accurate on
the same finite catalogue.  At this second choice require `-b_(k_l)` and
`-d_(k_l)` to avoid the radius-`l` neighborhoods of the two old packet
addresses.  This is possible because `|b_k|,|d_k|->infinity`; their mutual
gap is

```text
|-b_k-(-d_k)|=|a_k|->infinity.                         (4.4)
```

The old mutual gap is `|a_(i_l)|`.  Hence

```text
min pairwise gap in
{-b_(i_l),-d_(i_l),-b_(k_l),-d_(k_l)} ->infinity.      (4.5)
```

Uniform operator bounds promote convergence on the dense catalogue to WOT:

```text
Z_(i_l)^*Z_(k_l) ->A^*A.                              (4.6)
```

The identical finite-avoidance reasoning can make the four original
addresses `{a_i,b_i,a_k,b_k}` internally separated at the same selected
pairs.  It does not make every original address separated from every packet
address.  The eight-address property is neither stated nor used in deriving
(4.6).  The audit checker records the exact counterexample `b_j=-a_j` to any
stronger interpretation.

Finally, direct multiplication gives the typed identity

```text
Z_i^*Z_k
 =M_(U^(-a_i)conjugate(f))
   U^(d_i-d_k)M_(U^(-a_k)f).                           (4.7)
```

Equivalently, its matrix coefficient is the four-time correlation
`<Z_iu,Z_kv>` at precisely the addresses in (4.5).  Freezing either moving
multiplier before applying mixing would change the quantifiers and assume
the desired release.

---

## 5. Positivity and trace normalization

Since `A` is Hilbert--Schmidt,

```text
K=A^*A>=0,
K is trace class,
Tr K=||A||_HS^2=s.                                     (5.1)
```

If

```text
A phi_r=sigma_r psi_r,                                 (5.2)
```

then `K phi_r=sigma_r^2phi_r`.  Thus on every fixed finite singular
catalogue

```text
P_R K|_(E_R)=diag(sigma_1^2,...,sigma_R^2),
Tr(P_RK)=sum_(r<=R)sigma_r^2 upward s.                 (5.3)
```

No continuity of trace under WOT is being invoked.  The trace in (5.1) is
computed independently from the Hilbert--Schmidt limit `A`, while (4.6)
identifies the WOT limit operator.  Cross packets themselves need not be
positive or trace class.  This distinction removes a common false shortcut.

In finite rank, normalizing (5.3) by `s` gives the R-838 weight matrix
`Theta`.  In infinite rank, the finite compressions exhaust a trace-class
probability operator, but no one finite compression contains all its trace.

---

## 6. Covariance conjugacy and wandering

For the translated common kernel

```text
h_n(y,z)=h(T^ny,T^nz),                                 (6.1)
```

change variables in the kernel integral to obtain

```text
A_n=U^nAU^(-n),
K_n=A_n^*A_n=U^nKU^(-n).                               (6.2)
```

Let `H=L2_0(mu)`.  For rank-one operators `R=|u><v|` and `S=|p><q|` on
`H`, the Hilbert--Schmidt coefficient of `U^nRU^(-n)` against `S` is a
product of two Koopman coefficients.  Mixing of `T` sends those coefficients
to zero.  Finite-rank density and the unitarity of conjugation extend this to
all of `HS(H)`.

The operator `K` kills constants and is trace class, hence lies in `HS(H)`.
Therefore

```text
<K,U^nKU^(-n)>_HS ->0,
||K-U^nKU^(-n)||_HS^2 ->2||K||_HS^2.                  (6.3)
```

A nonzero orbit cannot be Hilbert--Schmidt precompact: any norm-convergent
subsequence would also converge weakly, while (6.3) makes the whole orbit
weakly null and preserves its nonzero norm.  Invariant and periodic cases
are included.  Equivalently, a nonzero finite-dimensional spectral subspace
of an invariant compact positive `K` would contradict weak mixing.

This is a covariance-frame theorem, not recurrence of a pointwise common
secret.  Complete process equivariance supplies every conjugate; mixing
forces the frame to wander rather than to return.

---

## 7. Rank-free recurrent-row exclusion

Suppose cofinal pairs satisfy

```text
a_i-a_k=p,
b_i-b_k=q,                                             (7.1)
```

with fixed `(p,q)!=(0,0)`.  Define

```text
S_(p,q)(x,y,z)=(x,T^py,T^qz).                          (7.2)
```

The finite graph joinings obey exactly

```text
lambda_i=(S_(p,q))_*lambda_k.                          (7.3)
```

Both cofinal sides converge to the same cluster, so `lambda` is invariant
under `S_(p,q)`.

If `p,q` are nonzero, disintegrate over `x`:

```text
lambda=integral delta_x tensor nu_x dmu(x).             (7.4)
```

Uniqueness of disintegration and (7.2) make `nu_x` invariant under
`T^p x T^q` almost surely.  Mixing implies weak mixing, hence `mu^2` is
ergodic for every product of two nonzero powers.  It is therefore extreme
among the invariant probability measures.  Since the remote marginal gives

```text
integral nu_x dmu(x)=mu^2,                              (7.5)
```

extremality forces `nu_x=mu^2` almost surely.  Thus
`lambda=mu tensor mu^2`.

If `p=0,q!=0`, disintegrate instead over `(x,y)`.  Every conditional law of
`z` is `T^q`-invariant; its barycenter is the ergodic measure `mu`, so it is
`mu` almost surely.  The base `(x,y)` marginal is already product.  The case
`q=0,p!=0` is symmetric.

This proof uses neither `h`, finite rank nor entropy.  If row displacements
range over a bounded finite set, a subsequence fixes `(p,q)` and the same
argument applies.  A fully lacunary row can avoid every such recurrence, so
the theorem does not prove (4.6) has zero limit.

---

## 8. Weighted-normalizer collision firewall

Let `f` be a centered real sign and put

```text
W_n=M_fU^nM_f.                                         (8.1)
```

For fixed `p,q in L2`, boundedness of `f` and mixing give

```text
<p,W_nq>
 =integral conjugate(p)f U^n(fq)dmu
 ->(integral conjugate(p)f)(integral fq)
 =<p,f><f,q>.                                          (8.2)
```

Hence `W_n->|f><f|` in WOT.  The limit is nonzero positive rank one,
trace one, and supported on `L2_0`.  Mixing zero-entropy transformations
exist, so positivity, trace class, binary weights, normalizer syntax and
zero entropy cannot alone force a zero WOT limit.

The survival in (8.2) groups each `f` with a fixed outer test.  These are
fixed-address collisions.  In (4.7), both multipliers move and the four
packet addresses satisfy (4.5).  Applying (8.2) to (4.7) would require
freezing a moving multiplier, exactly the unavailable four-time release.
Thus the firewall is valid and is not a common-secret or graph-origin
counterexample.

---

## 9. Iid joining firewall versus graph origin

For a cylinder test in three Bernoulli paths, let its finite time windows be
`F_0,F_1,F_2`.  On a scalar graph row `(0,a_j,b_j)`, the test reads one base
path at

```text
F_0,             F_1+a_j,             F_2+b_j.          (9.1)
```

Pairwise separation of `0,a_j,b_j` makes these finite sets disjoint for all
large `j`.  The iid base then factors the cylinder moment exactly.  Density
of cylinders gives

```text
(Id,T^(a_j),T^(b_j))_*mu ->mu^3.                       (9.2)
```

Therefore the nonproduct R-852 circle/discrete iid self-joinings cannot be
off-diagonal graph clusters of their Bernoulli marginal.  This is an exact
origin obstruction independent of their positive/infinite entropy.  They
remain valid abstract joining firewalls only.

---

## 10. Spectral truncation does not expose a common observable

For `epsilon>0`, compactness of `K=A^*A` makes

```text
P_epsilon=1_[epsilon,infinity)(K)                       (10.1)
```

finite rank, and `AP_epsilon` is a finite-rank approximation to `A` as the
threshold tends to zero.  But (10.1) acts on one role.  Operator composition
integrates an internal role variable, whereas the multiplicative domain is
closed under pointwise Borel operations on `h(Y,Z)`.  No identity says the
kernel of `AP_epsilon` equals a source observable on the joining.

Thus trace-class compactness supplies finite-rank operator approximants but
not a finite-rank member of the common equality algebra.  This is the same
exact-versus-moving distinction audited in R-852, now in spectral form.

---

## 11. The typed C3/C4 separation

Upstream C3 uses

```text
Q:H_top=L2_top(Y x Z)->L2_0(X),
D_Q^2=I-Q^*Q                                            (11.1)
```

and leaf covariances

```text
K_d^leaf=sum_x w_x|h_x><h_x|             on H_top.      (11.2)
```

Its defect is `Tr(D_Q^2K_d^leaf)`.  This decides whether a moving leaf
family concentrates in the equality sector of the source/remote channel.

R-857 assumes that step has already produced one

```text
h in ker D_Q.                                          (11.3)
```

It then applies the linear reshaping

```text
Rcal:H_Y tensor H_Z ->HS(H_Y,H_Z),
h |->A,                                                (11.4)
```

and takes the role covariance

```text
K_role=A^*A                                            (11.5)
```

on `H_Y`.  For a family, the sum of (11.5) is a rolewise partial trace of
(11.2), but it is not the covariance (11.2) itself and is not
`D_Q^2K_d^leaf`.  In finite dimensions the matrices even have different
sizes; the independent checker records a `6 x 6` top covariance and a
`2 x 2` role covariance from the same equality vector.

Consequently the strict spectral sector eliminated by C3 cannot be
identified with the nonzero spectrum of `A^*A`.  A new uniform inequality
through the moving leaf and graph chronology would be needed to connect
them.  R-857 correctly treats C3 and C4 as serial rather than merged gates.

---

## 12. Entropy and final scope

Equations (2.1)--(11.5), including the recurrent theorem, require mixing but
not zero entropy.  The initial displayed R-857 assumptions do not state
`h(T)=0`, so zero entropy is inherited only when the report is inserted into
the globally localized zero-entropy branch.  In that branch the complete
common output process is a factor of `T` and therefore has zero entropy.

The collision firewall can also be realized over a mixing zero-entropy
system, showing that entropy plus the abstract operator class does not close
the gate.  The R-852 iid firewalls instead have positive/infinite entropy and
fail graph origin already by Section 9.

The audited ledger is

```text
bounded common equality -> centered Hilbert--Schmidt A;          PASS

literal Z_j -> A in WOT without graph evaluation of h;           PASS

iterated/diagonal four-address selector;                          PASS

Z_i^*Z_k -> A^*A, positive trace class, trace s;                  PASS

separation of all original+packet eight addresses;               NOT CLAIMED / FALSE

fixed nonzero row displacement -> product cluster;               PASS

nonzero role covariance -> HS-wandering conjugacy orbit;         PASS

positive trace-class normalizer limit -> zero;                    FALSE
                                                     collision firewall

R-852 iid joining -> separated graph cluster;                     FALSE

spectral projection of A^*A -> pointwise common observable;       NO ARROW

C3 channel covariance = C4 role covariance;                       TYPE ERROR

fully lacunary all-separated trace-class release;                 OPEN

threefold/universal multiple mixing;                              OPEN

same-one-T graph-origin counterexample;                           NONE.
```

The hostile-audit verdict is **ACCEPTED**.  The exact residual remains
`G_graph-origin-equality-trace-class-release`, with the four-address and
inherited-zero-entropy quantifiers stated above.
