# R-747: Response-marked anchor compression and the exact bare-square no-go

## 0. Verdict

R-746 left open whether the positive response-weighted square could be
retained inside the unweighted R-425 arm square after deleting the word
diagonal.  On the completed persistent common-word sector the answer is
exactly **no**.

Let `K_d=C_d^*` be the completed remote-to-anchor operator and let

```text
F_w=J_w^(tensor t)z,
b_d=B_[d]z=N_d^(-1/2)sum_(w in W_d)F_w,
q=K_0z.
```

The registered persistent adjoint identity gives

```text
K_dF_w=J_wq.                                         (0.1)
```

The vectors on the right are mutually orthogonal.  Consequently the literal
unweighted square `K_d^*K_d` is exactly word-diagonal on this family: its
total flat energy equals its word diagonal, and its deleted off-diagonal
coefficient is zero.  Thus the abstract `K=I` warning in R-746 is realized
by the genuine completed cochannel itself.  The old bare form of `G_anchor`
is **CLOSED NO**, not a lemma waiting for a sharper estimate.

The external rank-one response square remains positive.  Its complement in
`K_d^*K_d` has exactly the opposite deleted coefficient, so positivity of
the full Gram operator cannot prevent cancellation.  This is the exact
response-residual diagnosis.

There is a clean abstract repair.  A positive anchor projection `P_d` which
retains the flat response and has small effective diagonal creates the
required off-diagonal lower frame.  A uniformly finite partition of a
bounded response supplies such a projection algebraically.  However:

```text
finite-rank graph provenance; CLOSED NO
compact graph provenance;     CLOSED NO.             (0.2)
```

Indeed every graph-cluster law is invariant, hence its arm operator commutes
with the remote Koopman unitary.  A compact commuting positive operator has
pure-point nonzero range, whereas `b_d` has the exact Rajchman spectrum of
the fixed centered payload.  It therefore cannot retain positive `b_d`
energy.  This strengthens the earlier R-085/R-549 warning: the finite-factor
relative square is not merely absent from the registered construction; an
exact compact invariant realization retaining this response is impossible.

The surviving first gate must use a **noncompact**, continuous-spectrum
anchor mixer, or an invariant diffuse residual which approximates the
finite-factor coefficients without canceling their deleted mass.  Its exact
minimal ledger is a positive total response together with a vanishing
effective diagonal on the persistent word family.  No registered one-`T`
operation supplies it.

```text
noncompact response-retaining physical mixer;        G_graph OPEN
grouped coefficient -> interleaved hierarchy;        G_chron OPEN
physical edge -> normalized pair-flat/CI entrance;   G_split OPEN.
```

No unrestricted theorem and no counterexample is proved.

---

## 1. The bare R-425 word Gram is exactly diagonal

Let `W_d` be the depth-`d` word set, `N=N_d=|W_d|`, and take one fixed
centered top payload `z`.  The word embeddings satisfy

```text
J_u^*J_v=1_(u=v)I.                                   (1.1)
```

R-372, R-402, R-449 and R-549 give the adjoint persistent-word identity

```text
K_d J_w^(tensor t)z=J_wK_0z=J_wq.                   (1.2)
```

Thus

```text
<K_dF_u,K_dF_v>=1_(u=v)||q||_2^2.                   (1.3)
```

For an operator `L` on the complete remote arm define the deleted flat
functional

```text
Phi(L)=<b_d,Lb_d>
       -N^(-1)sum_w<F_w,LF_w>.                       (1.4)
```

Using (1.3),

```text
<b_d,K_d^*K_db_d>=||q||_2^2,
N^(-1)sum_w<F_w,K_d^*K_dF_w>=||q||_2^2,
Phi(K_d^*K_d)=0.                                     (1.5)
```

This is an exact physical identity, not an implication stress.  R-549's
positive sibling Rayleigh coefficient and R-457's upper certificate are
consistent with (1.5): the complete-sibling energy may be wholly on the
persistent word diagonal.  R-457 proves that a desired pair response forces
sibling energy, not the converse.

At every finite graph row the complete-remote-to-anchor pullback is unitary,
so its same-space square is also `K=I`.  The useful R-425 operator occurs only
after the paired ordered WOT construction; multiplication is not WOT
continuous.  Neither finite graph multiplicativity nor the completed
relative square favors a positive deleted mask.

---

## 2. The marked square and its exact cancelling residual

Let `g_d` be a nonzero bounded anchor test with

```text
|<g_d,K_db_d>|>=c_*>0,
||g_d||_2<=G,                                        (2.1)
```

as furnished after the R-745 finite-payload reduction.  Put

```text
P_d=|g_d><g_d|/||g_d||_2^2,
alpha_w=<g_d,K_dF_w>.                                (2.2)
```

Then

```text
Phi(K_d^*P_dK_d)
 =[|<g_d,K_db_d>|^2-N^(-1)sum_w|alpha_w|^2]
   /||g_d||_2^2.                                     (2.3)
```

The vectors `J_wq/||q||_2` are orthonormal when `q!=0`, so Bessel gives

```text
sum_w|alpha_w|^2<=||q||_2^2||g_d||_2^2.              (2.4)
```

Equations (2.1)--(2.4) yield

```text
Phi(K_d^*P_dK_d)>=c_*^2/G^2-O(N^(-1))>0.             (2.5)
```

The full Gram splits algebraically as

```text
K_d^*K_d=K_d^*P_dK_d+K_d^*(I-P_d)K_d.               (2.6)
```

Combining (1.5) and (2.6),

```text
Phi(K_d^*(I-P_d)K_d)=-Phi(K_d^*P_dK_d).              (2.7)
```

Thus the unmarked residual cancels the response-weighted rank-one mass
exactly.  Any proposed residual diagonal-excess inequality with the opposite
sign is false on the very completed sector to which it would be applied.

### Fixed-clipping `K=I` stress

This cancellation needs no exotic spectrum.  Let `F_1,...,F_N` be iid
orthonormal Walsh signs in one Bernoulli representation, put

```text
b_N=N^(-1/2)sum_wF_w,
g_N=clip_1(b_N).                                     (2.8)
```

This is one fixed clipping at every odd `N`.  Permutation symmetry gives

```text
<g_N,F_w>=<g_N,b_N>/sqrt(N).                         (2.9)
```

The positive number `<g_N,b_N>=E min(b_N^2,|b_N|)` stays bounded away from
zero along `N` (by the ordinary sign-sum central limit theorem, with the
finitely many initial values positive).  Hence

```text
Phi(P_(g_N))
 =(|<g_N,b_N>|^2/||g_N||_2^2)(1-1/N)>c>0,
Phi(I-P_(g_N))=-Phi(P_(g_N)).                        (2.10)
```

All marked functions may be placed on disjoint Bernoulli tracks and have
exact Haar spectrum.  This is a spectral/Schur-mask stress, not a bad
off-diagonal cluster and not a counterexample.

---

## 3. An abstract finite-rank repair

The preceding no-go concerns the unweighted `P_d=I`.  Algebraically, a
response-retaining low-rank anchor projection has the opposite behavior.

### Proposition 3.1 (finite-rank marked lower frame)

Assume (2.1).  Let `P_d` now denote an orthogonal conditional-expectation
projection on the anchor space, and suppose there is
`tilde(g_d) in Ran(P_d)` with

```text
||g_d-tilde(g_d)||_2<=epsilon,
epsilon||z||_2<=c_*/2,
rank(P_d)=m_d.                                       (3.1)
```

Then

```text
<K_db_d,P_dK_db_d>
 >=c_*^2/[4(G+epsilon)^2],                           (3.2)

N^(-1)sum_w<K_dF_w,P_dK_dF_w>
 <=m_d||q||_2^2/N.                                  (3.3)
```

Consequently, if

```text
rank(P_d)=o(N_d),                                    (3.4)
```

then

```text
Phi(K_d^*P_dK_d)
 >=c_*^2/[4(G+epsilon)^2]-o(1)>0.                   (3.5)
```

#### Proof

Since `||K_db_d||_2<=||b_d||_2=||z||_2`,

```text
|<tilde(g_d),K_db_d>|
 >=c_*-epsilon||z||_2>=c_*/2.
```

Projection and Cauchy--Schwarz give (3.2).  For (3.3), normalize the
orthogonal family `K_dF_w=J_wq`.  The trace of a rank-`m_d` orthogonal
projection on any orthonormal family is at most `m_d`.  Subtracting (3.3)
from (3.2) proves (3.5).  QED.

Because `g_d` is uniformly bounded, a fixed value quantization gives
`tilde(g_d)` with arbitrarily small uniform `L2` error and a fixed number of
atoms.  Conditional expectation onto its finite sigma-algebra is a positive,
unital Markov projection.  Thus Proposition 3.1 is an exact analytic repair,
not merely a Hilbert rank-one construction.

### The coarsened-anchor probability law

Disintegrate the marked joining as

```text
lambda_d(dx,dy)=nu_d(dx)kappa_x(dy),                 (3.6)
```

where `y` contains the `t` complete remote roles.  For a finite anchor
partition `G_d={A_l}` put

```text
p_l=nu_d(A_l),
bar(kappa)_l=p_l^(-1)int_(A_l)kappa_x dnu_d(x),
rho_(G_d)=sum_l p_l bar(kappa)_l tensor bar(kappa)_l. (3.7)
```

Its complete-arm operator is

```text
M_(G_d)=K_d^*E(.|G_d)K_d.                            (3.8)
```

Every proper-face marginal of (3.7) is product.  Indeed any proper subset of
the two complete arms leaves at least one arm incomplete; the corresponding
conditional marginal of `kappa_x` is the fixed product marginal, independent
of `x` and hence of the atom `A_l`.  If the other arm is complete, integrating
over `l` gives its product remote marginal as well.

Thus positivity and proper faces are not the missing properties.  The
missing property is unweighted invariant graph origin.

---

## 4. Exact compact-provenance obstruction

Let `W_d` be the remote diagonal Koopman unitary.  R-745 gives, for the fixed
centered payload `z`,

```text
<W_d^hb_d,b_d>=<V^hz,z> ->0 as |h|->infinity.        (4.1)
```

Thus `b_d` has Rajchman, in particular continuous, spectral measure.

### Proposition 4.1 (no compact invariant marked square)

Let `M_d` be a positive compact operator commuting with `W_d`.  Then

```text
<b_d,M_db_d>=0.                                      (4.2)
```

#### Proof

Every nonzero eigenspace of the compact self-adjoint operator `M_d` is
finite dimensional.  Commutation makes it `W_d`-invariant, so the unitary
restriction has an eigenbasis.  Equation (4.1) makes `b_d` orthogonal to
every Koopman eigenvector (and centeredness makes it orthogonal to constants).
The spectral decomposition of `M_d` now gives (4.2).  QED.

If (3.7) were an invariant joining, its Markov operator (3.8) would commute
with `W_d`.  It has rank at most `|G_d|`, while (3.2) says its quadratic form
on `b_d` is positive.  Proposition 4.1 is a contradiction.  Therefore the
exact finite-partition law (3.7) cannot be an invariant graph-cluster law
retaining the R-745 response.

This also explains R-085's orbital ledger.  A finite conditional square can
be realized by a bounded atom-matching weight on separated graph rows, but
that weight changes the source to a noninvariant measure.  Removing it gives
the ordinary unweighted limit and loses the finite square.  R-549 likewise
licenses finite-factor projection only as a post-limit observable
consequence, not as a new off-diagonal joining.

The conclusion is exact but narrow: finite-rank graph provenance; CLOSED NO,
and compact graph provenance; CLOSED NO.  It does not exclude a noncompact
invariant operator, nor an approximate finite-catalog simulation accompanied
by an infinite-rank diffuse residual.

---

## 5. Anchor variants and their earliest failures

### 5.1 Retaining or weighting the literal anchor

The genuine retained two-star has law

```text
nu_d(dx)kappa_x(dy^0)kappa_x(dy^1).                 (5.1)
```

An anchor multiplier `h(x)` gives the lawful scalar form

```text
<F_1,K_d^*M_hK_dF_0>.                               (5.2)
```

But retaining `x` leaves the old nonproduct marginal `(x,y^0)`, so (5.1) is
not a proper-product endpoint.  Hoeffding subtraction of tests does not
change that marginal law.  On a nonatomic anchor, multiplication and finite
polarization remain in the multiplication algebra and cannot create a
nonzero rank-one projection.

Let `h` be bounded and centered and choose `epsilon` so that
`1+epsilon h>=0`.  Deleting the anchor after reweighting by this density
changes a complete one-arm marginal by `epsilon K_d^*h`.  In particular,
`<h,K_db_d>!=0` implies `K_d^*h!=0`, so a response-retaining choice fails the
required proper marginal.  This is a marked scalar identity, not a new
proper-product graph joining.

### 5.2 Lawful fixed hidden-anchor offsets

One must not overstate the preceding failure.  For fixed `k in Z`, the
anchor-deleted law

```text
rho_k(dy^0,dy^1)
 =int kappa_x(dy^0)kappa_(T^k x)(dy^1)dnu_d(x)       (5.3)
```

has arm operator `K_d^*U_d^kK_d`, up to replacing `k` by `-k` when the two
arms are swapped.  The ordinary ordered two-row construction
can realize it with all retained remote times pairwise separated, and the
privacy identities give proper faces.  It is therefore a lawful offset
channel.

It does not mix persistent words.  Since

```text
U_d^kJ_vq=J_vU_0^kq,
<J_uq,U_d^kJ_vq>=1_(u=v)<q,U_0^kq>,                 (5.4)
```

its deleted word coefficient is again zero.  Every fixed finite linear or
convex combination of offset channels remains word-diagonal.  Thus the
correct statement is not that bounded offsets are forbidden; they are
licensed but ineffective for this gate.

### 5.3 Extra conditional squares

Applying R-425 to the retained multi-star is outside the proper-product
hypothesis: a proper marginal still contains an old nonproduct arm.  Applying
R-425 lawfully to the deleted proper-product output merely produces the next
unmarked Gram/box energy.  Without an additional response-specific mixer it
repeats the same diagonal and chronology problem.  No universal impossibility
beyond these typing statements is claimed.

---

## 6. The sharp surviving noncompact target

Proposition 3.1 used finite rank only to prove a small diagonal.  The truly
minimal analytic condition is instead the **effective diagonal** ledger.
Find a positive contraction `R_d` on the anchor such that

```text
<K_db_d,R_dK_db_d>=c_0>0,                            (6.1)

D_d:=N_d^(-1)sum_w
     <K_dF_w,R_dK_dF_w>=o(1).                        (6.2)
```

Then

```text
Phi(K_d^*R_dK_d)>=c_0-o(1)>0.                        (6.3)
```

For graph provenance the resulting complete-arm operator must be invariant;
Proposition 4.1 forces it to be noncompact on the continuous spectral sector.

There is an exact Hilbert model for the required scale.  On
`direct_sum_(w in W_d)J_wH_0`, define

```text
S_d=(N_d^(-1) 1 1^*) tensor I_(H_0).                 (6.4)
```

It is the projection onto the flat diagonal copy.  It commutes with the
coordinatewise Koopman unitary, is noncompact when `H_0` is infinite
dimensional, retains `N_d^(-1/2)sum_wJ_wq`, and satisfies

```text
N_d^(-1)sum_w<J_wq,S_dJ_wq>=||q||_2^2/N_d.          (6.5)
```

What is missing is a positive unital extension of this word symmetrizer with
ordinary one-`T` off-diagonal graph provenance.  Arbitrary word permutations
or resampling are not licensed symmetries of the physical hierarchy; R-739
and R-740 explicitly firewall that shortcut.

The smallest surviving first lemma is therefore:

> Construct, along infinitely many completed depths, a genuine unweighted
> one-`T` proper-product two-arm graph cluster whose invariant arm operator
> has the response-retention and effective-diagonal bounds (6.1)--(6.2) on
> one fixed bounded finite payload catalogue; or produce an equivalent
> finite-catalog approximation whose diffuse invariant residual has
> nonnegative deleted functional.

This is `G_graph OPEN`.  Even after it is proved, the grouped coefficient
must still cross `G_chron OPEN` and then the exact R-738/R-733 normalization
gate `G_split OPEN`.  After those gates the registered CI endpoint supplies
the contradiction.

R-747 proves no full multiple-mixing theorem and constructs no counterexample
to the Rokhlin problem.
