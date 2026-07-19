# Hostile audit of R-733: moving local payload uniformity

## 0. Verdict

**ACCEPT, with one binding scope qualification.**  The frozen R-733 theorem
is correct for the canonical flat physical address aggregate and for the
payload class written in (0.1)--(0.2).  The actual one-cell factors, their
finite decomposition, and the target role may change after each hierarchy
depth has been completed.  The constants remain uniform provided that all
three quantities are fixed before depth moves:

```text
number of summands K,
coefficient ell1 mass sum_a |c_(i,d,a)|,
factor L-infinity bounds.                            (0.1)
```

The qualification is that this does **not** turn the canonical flat address
mask into an arbitrary depth-dependent address weight.  It also does not
license mere bounded tensor rank with unbounded coefficient variation.  Thus
the phrases ``uniformly bounded finite-rank class'' in R-733 Section 0 and
``bounded cell-projective complexity'' in its status must be read by the
formal definition (0.1)--(0.2) and Firewall 2 of the frozen report.  With
that reading, the Route A weakening is exact:

```text
fixed dictionary of local factors
        may be replaced by
completed-depth-moving local factors with uniform (0.1),

but the flat physical mask, finite physical cut state,
and literal chronological hierarchy are unchanged.             (0.2)
```

No localization/lower-frame arrow is proved.  No weighted collision theorem,
arbitrary-mask nuclear estimate, active-row moving-test substitution, or full
multiple-mixing conclusion is smuggled into the result.

---

## 1. Frozen input and audit boundary

The audited files were frozen as

```text
663dc256bbd96a946ec73bc2cb797afe0b296b0711f63cf58ef11edf92e0c029
  moving_local_payload_uniformity_r733.md

b402430eb39fcf5a1ec06561543aa53d7a11ee2beb8ccd7fcfb1c01bb872da72
  verify_r733_moving_local_payload_uniformity.py

35c8dc8db133b7b1f3475a4851f62a7c8db2f5f0418fad143923cf6387bd789e
  moving_local_payload_uniformity_r733.sha256
```

The upstream manifest and checker pass.  This audit did not modify any of
those files.  It independently checked the four requested points:

1. the quantifier upgrade imported from R-478/R-506/R-516;
2. role-dependent pair-synthesis isometries and the single-cochannel budget;
3. the flat-mask boundary versus arbitrary address weights;
4. the exact amount by which Route A is weakened.

---

## 2. R-478 is genuinely uniform on the stated bounded class

R-478 Lemma 3.1 does not merely say that a moment tends to a limit for each
fixed tuple.  It applies multilinear uniform boundedness to the forms

```text
L_d(q_1,...,q_k)
 =int_(eta_d) product_(j<=k) A_d q_j,
k<=2r-1,                                             (2.1)
```

on `L_infinity,0(mu)`.  Consequently

```text
sup_d ||L_d|| < infinity.                            (2.2)
```

R-478 Lemma 4.1 then obtains the same type of uniform estimate for the
canonical injective source-cell statistic by a finite partition-lattice
identity.  This licenses a different bounded tuple at each completed depth;
it does not require compactness or convergence of that tuple.

For one elementary polarized payload, every source-line function is a
product of at most `r` bounded occurrence factors.  Centering it costs at
most a factor two in `L-infinity`, still controlled solely by `r` and the
common factor bound.  The incidence ledger is exactly

```text
t=0: N_d^(v/2-r),
t=1: N_d^((v+1)/2-r),  v<=r+1,
t=2: N_d^(2-r).                                     (2.3)
```

For `r>=5` and `v<2r`, every exponent is at most `-1/2`.  There are only
finitely many incidence and polarization types at fixed `r`.  Multiplying
by the finite coefficient variation from (0.1) therefore gives the claimed
`C_(r,K,B) r^(-d/2)` envelope.

This is a canonical-sum theorem.  The partition-lattice cancellation bounds
the unweighted injective `U`-statistic; it is neither a termwise estimate nor
an absolute-value estimate.  If arbitrary weights are inserted before the
source-address regrouping, R-478 supplies no corresponding conclusion.

---

## 3. Role-dependent pair isometries are sound

Let `xi` be any symmetric pure two-cell vector and let `K_e xi` be its copy
on an unordered persistent edge.  If `e!=e'`, the union uses at most four
cells.  Since `r>=5`, those cells have product law.  For disjoint edges the
inner product factors through the zero mean of `xi`; for intersecting edges,
one integrates a cell occurring in only one copy and uses the zero
one-coordinate conditional expectation.  Hence

```text
<K_e xi,K_(e')xi>=0  (e!=e'),
||K_e xi||_2=||xi||_2.                              (3.1)
```

The argument is internal to each physical role.  Therefore each role may
choose its own normalized `xi_(i,d)` and its own choice may change with
completed depth.  Composing the one completed physical cochannel with these
rolewise isometries cannot increase its operator norm.  Non-normalized
payloads contribute only the product of their `L2` norms, which is uniformly
bounded after expanding (0.1)--(0.2).

No cross-role orthogonality is asserted or needed.  There is also no family
of separately budgeted history-dependent contractions: one first forms the
single depth-`d` physical cochannel and only then compresses it in each role.

The audit checker enumerates a finite product model and verifies (3.1)
exactly for two different pure symmetric pair vectors.  This independently
tests both overlap geometries (one shared endpoint and four disjoint cells).

---

## 4. R-506 permits completed-depth-moving bounded factors

R-506 Proposition 1.1 is explicitly polarized.  For arbitrary bounded
centered `f_1,...,f_t`, `t<r`, it gives

```text
J_a^* product_x J_((b_x,u_x)) f_x
 =1_(all b_x=a) product_x J_(u_x) f_x.              (4.1)
```

Its proof uses twofold mixing only after every additional translate inside
the `f_x` has been frozen.  Thus the mixing threshold may depend on the
payload selected for a completed depth.  It may not depend on a test which
changes with the row index currently tending to infinity.  R-733 Firewall 1
states exactly this boundary.

The four-state support automaton is combinatorial once (4.1) is available.
Its zero pattern and alphabet bound do not depend on the numerical choice of
the bounded factors.  The remaining Cauchy--Schwarz step uses the single
role-compressed Hilbert--Schmidt budget from Section 3, so the constant is
controlled by the product of the occurrence `L2` norms.  This validates the
uniform R-506 early-separation estimate for the class (0.1).

---

## 5. R-516 is payload-free only on its typed address mask

For each fixed suffix partition `pi`, R-516 selects one physical target role
`a(pi)`.  It depends on `pi`, but not on a digit map, depth, or moving row.
The set of partitions and target roles is finite.  Its deterministic
chronological mask satisfies

```text
||W_(F_(d,ell,pi))||_(S_1)
 <=r |pi|! r^(-(ell-1)/2).                          (5.1)
```

The right side contains no payload.  Pairing (5.1) against the rolewise
compression of the one completed cochannel gives the R-733 late estimate,
with the product of local payload norms as the only additional factor.
Combining it with the uniform R-506 early estimate gives the same positive
`kappa_r` as R-516.  A finite cut/target state may therefore be selected
anew at each depth without changing the envelope.

The words ``payload-free mask'' must not be inverted.  They mean that the
norm of this **specific canonical mask** is independent of the payload, not
that every entrywise bounded address mask has the same trace norm.  A sharp
finite stress is supplied by an `n by n` Hadamard matrix `H`:

```text
W_flat=J/n:       ||W_flat||_(S_1)=1,
W_sign=H/n:       ||W_sign||_(S_1)=sqrt(n),
B=H/sqrt(n):      ||B||=1,
<B,W_sign>=sqrt(n).                                 (5.2)
```

Thus arbitrary signs can destroy the nuclear budget by an unbounded factor
even though every entry has the same modulus as the flat mask.  The audit
checker verifies (5.2) exactly for a Sylvester matrix of order sixteen.
Any weighted extension needs a separately typed Schur-multiplier or atomic
variation hypothesis; it is not part of R-733.

---

## 6. Exact Route A consequence

The licensed sufficient implication is

```text
positive response in the canonical physical flat arm,
with a finite physical cut/target state and, at each completed depth,
a pair payload satisfying uniform K, coefficient ell1, and L-infinity bounds

 -> uniform R-478 collision decay
 -> uniform R-506/R-516 complete-injective decay
 -> contradiction.                                  (6.1)
```

Compared with frozen R-729 Route A, the local functions and finite
decomposition no longer have to come from one depth-independent dictionary.
That is the genuine improvement.  The following remain open and are not
consequences of R-733:

```text
R-445 role-top response -> a payload satisfying the hypotheses of (6.1);
response weights -> the canonical flat physical address mask;
bounded tensor rank without bounded coefficient variation -> (6.1);
arbitrary entangled L2 pair vectors -> uniform R-478/R-506 decay;
any completed-depth choice -> an active-row moving test.          (6.2)
```

In particular, the headline phrase ``finite-rank'' is not a standalone
hypothesis.  If a coefficient variation `A_d` grows, it multiplies the
endpoint envelope and can cancel its decay even at rank one.  The formal
conditions (0.1)--(0.2) and R-733 Firewall 2 correctly prevent this.

The result is therefore a strict but honest weakening of the sufficient
localization target, not the missing localization theorem itself.

---

## 7. Reproducibility

The companion checker verifies:

1. all frozen hashes and the upstream manifest/checker;
2. the full R-478 exponent ledger for a range of arities;
3. exact pair-synthesis Gram orthogonality for role-dependent payloads;
4. finite expansion bounds with fixed coefficient variation;
5. positivity of the inherited R-516 balancing exponent;
6. the canonical-flat versus Hadamard-weight nuclear-norm firewall;
7. the presence of every chronology, rank, norm, mask, and Route A scope
   condition used in this verdict.

Status: hostile audit completed; R-733 accepted in the scope (0.1)--(0.2)
and (6.1), with the frozen primary left untouched.
