# Independent hostile audit of R-760G: sliding-window endpoint fusion

## 0. Verdict

**INDEPENDENT AUDIT ACCEPT, AFTER A MATERIAL SCOPE REPAIR.**  The frozen
R-760G primary correctly proves that the canonical near-full prefix decoder
cannot provide the missing endpoint fusion.  Its current response can stay
positive only when the decoder depth is within `O(1)` of the current
hierarchy depth, while the same frozen decoder loses energy by the exact
factor `r^(-(n-d))` at a later depth.  Thus the canonical window table has

```text
ell_d^win=a_(d,d),
```

and fails response triangularity whenever the current responses have a
uniform positive lower bound.

The finite-rank, reversal, linear-tail, blocking, finite-state-fibre and
sorting arguments are also valid with their declared scope.  They close
those specific compactification attempts; they do not prove that every
possible origin-sensitive tight extension is impossible.

During hostile review, the former wording of the final suffix condition was
found to be too strong.  A positive best current suffix after a fixed prefix
is only necessary, not sufficient: independently optimized suffixes can be
incompatible and can erase every frozen old response.  The primary and its
checker were refrozen after adding the countably branching counterexample
and replacing that claim by the correct joint condition: the *same* legal
laws must be prefix-tight, have a uniform current lower bound, and preserve
the whole old-response vector with one-sided losses tending to zero.

The frozen inputs audited here are

```text
3c9eaf75ecba7223536e90ae0e787796e2d8e820528a47ca86d38fada816282c
  r760_sliding_window_fusion_firewall.md

14361411583450a5172bb42f029cbfa65e440674d40088cac3835001780f9a2e
  verify_r760_sliding_window_fusion_firewall.py
```

No proof or counterexample for Rokhlin multiple mixing is claimed.  The
actual joint legal-prefix response-vector extension remains open.

---

## 1. Exact transport and the window loss

On the canonical depth-`k` face of the depth-`n` flat, the registered
orthogonal word count gives

```text
E(v_n|A_(k,n))=r^(-(n-k)/2)iota_(k,n)v_k.           (1.1)
```

If a label `L` is measurable on that face, the tower property commutes with
its conditional expectation.  Since the pullback is isometric,

```text
||E(v_n|L)||_2^2=r^(-(n-k))||E(v_k|L)||_2^2.        (1.2)
```

This justifies both directions used in the primary.  A current lower bound
`a_(d,d)>=c` forces `d-k<=log_r(Q^2/c)`.  After freezing the decoder, (1.2)
instead gives

```text
a_(n,d)=r^(-(n-d))a_(d,d),
inf_(n>=d)a_(n,d)=0,
ell_d^win=a_(d,d).                                  (1.3)
```

There is no hidden dominated-convergence step or varying normalization.
The majority example only witnesses that a fixed finite label can attain a
positive near-full current energy; the no-go itself is the exact identity
(1.3).

---

## 2. Flag, tail and finite-state checks

After normalizing the canonical face embeddings, their Gram kernel is

```text
<f_j,f_k>=rho^|j-k|,              rho=r^(-1/2).     (2.1)
```

The Toeplitz row-sum bound is `(1+rho)/(1-rho)`.  For a rank-`M`
projection `P`, cyclicity of the finite trace therefore gives

```text
sum_(k<=D)||Pf_k||_2^2
 <=M(1+rho)/(1-rho).                               (2.2)
```

This is sufficient for the claimed fixed finite-state obstruction.  The
argument does not cover a state alphabet whose effective rank grows without
bound, and the primary does not claim that it does.

For `j<N`, direct pairing with every `f_n`, `n>=N`, verifies

```text
Proj_(closure span{f_n:n>=N})f_j=rho^(N-j)f_N.      (2.3)
```

Letting `N` grow and using density in the closed span proves that its linear
tail is zero.  This says nothing automatic about a nonlinear tail
sigma-field; the primary explicitly leaves that as a new source-adaptation
hypothesis.  Fixed or variable blocking merely replaces the exponent by the
total intervening physical depth and cannot stop (1.3).

A finite label alphabet compactifies only its pushforward.  Uniform
tightness of the physical countable endpoints additionally requires uniform
tightness inside every finite-state fibre.  The finite-union argument in
R-760G is exact.

---

## 3. Reversal, sorting and the repaired suffix scope

Finite reversal fails the projective identity because deleting the last
coordinate before reversal is not deletion of the last coordinate after
reversal.  Likewise, commutativity of the same-`T` level operators makes the
*current* `K_d` invariant under a level permutation, but an old cylinder
`K_j o pi_j` reads one designated `j`-subset.  Point-dependent sorting can
replace it by a different subset.  Sorting commutes with the natural prefix
only when every appended level lies after all frozen levels, which is the
still-open conditional-extension demand.

The repaired logical firewall is indispensable.  On a countably branching
tree, put

```text
H_d(x_(d,m))=1_(m=d).                               (3.1)
```

Every depth has a response-one continuation after the root.  The maximizing
vertices have distinct first children, their point masses are not tight,
and a branch with first child `m` is positive only at depth `m`.  Moreover a
fresh depth-`d` maximizer makes every old `H_j`, `j<d`, equal to zero, so its
one-sided old loss is one.  Therefore a nodewise best-suffix limsup cannot
be combined formally with independently constructed R-760E rectangles.

The sufficient remaining assertion is exactly a joint one:

```text
one family of R-730-legal endpoint laws
+ uniform natural-prefix tightness
+ one uniform positive current mean
+ simultaneous old-response losses ell_j->0.        (3.2)
```

R-758 then supplies a direct endpoint-response branch.  R-760G proves no
instance of (3.2); it correctly identifies it as open.

---

## 4. Audited ledger

```text
canonical near-full prefix window
 -> positive current response may survive;                    PROVED

same frozen window at later depths
 -> exact energy attenuation and ell_d=current response;      PROVED

fixed finite-state/reversal/linear-tail/block/sorting repairs
 -> missing joint tight fusion;                               CLOSED NO
                                                               for those
                                                               mechanisms

nodewise positive best suffix
 -> compatible response branch;                               FALSE

joint legal tight response-vector extension
 -> direct DER branch;                                        PROVED by R-758

actual one-T hierarchy
 -> that joint extension;                                     OPEN.
```

The accompanying independent checker verifies the frozen hashes, reruns the
primary checker, and separately checks exact attenuation, the Toeplitz flag
and tail identities, blocking, reversal/sorting noncommutation, the
finite-state fibre criterion, the incompatible-best-suffix counterexample,
and the repaired scope guards.
