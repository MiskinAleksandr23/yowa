# Independent R-756P hostile audit: the marked PSD-identification firewall

## 0. Verdict

**ACCEPT after one material correction.**  The original finite-stage mark
`L=sgn(x)` is generally not centered and therefore is not pure top with
respect to the `2t` colour tracks.  The corrected snapshot uses

```text
mu=E L,       psi=L-mu.
```

This preserves the response because `E x=0`, gives
`E[psi x]=E|x|`, and makes the mark conditionally centered on every proper
collection of colour tracks.  The atom coefficients and the polarization
baseline have also been corrected accordingly.

With that correction, the report proves exactly the advertised finite
algebraic firewall:

```text
typed finite PSD catalogue -> positive PSD term;              PROVED
soft polarization -> a same-cut protected R-519 catalogue;    CLOSED NO
actual completed origin -> such a protected catalogue;         OPEN.
```

The Bernoulli construction shows that a centered full-role pure-top moving
mark can put all of a positive normalized bilinear response into conditional
covariance over the natural full-product source.  It does not rule out an
arbitrary R-519 source or cut, does not construct a completed inherited graph
mark, and is not a counterexample to multiple mixing.

Audited snapshots:

```text
5c6de954a9fbe9213a346071050508adb3b6d68dee2705ec8dc4afd2a50a0133  r756_psd_identification.md
cbb3d9999b843dff80eaec87fe6d472e8f47c31320c5091cec4c357a9984da64  verify_r756_psd_identification.py
```

---

## 1. Finite selection and polarization typing

If `q_j>=0` and `s=sum_j c_jq_j>0`, the positive part of the sum is at
least `s`.  Hence one positive term is at least `s/J`, and

```text
s<=sum_j |c_j|q_j<=(max_j q_j)sum_j|c_j|.
```

Both finite-selection inequalities in the primary are exact.

For direct-sum vectors scaled by `M^(-1/4)`, real polarization gives

```text
||X+Y||^2-||X-Y||^2
 =4M^(-1/2)sum_e Re<X_e,Y_e>.
```

The same real and imaginary identities give the usual finite complex
catalogue.  This resolves phase and catalogue size only.  The norm is still
the norm of the original coupled ket/bra law; it is not the conditional
square of one arm-local input at a protected physical cut.

For the corrected Bernoulli mark, the exact coupled-law baseline is

```text
M^(-1/2)sum_e E[(A_e +/- psi B_e)^2]
 =sqrt(M)(1+E psi^2) +/- 2Q_all^bil.
```

Thus the difference is the desired `4Q_all^bil`, while either positive
square may be dominated by a baseline of order `sqrt(M)`.  No positive
protected full-role Gram coefficient follows from selecting that square.

---

## 2. The centered Bernoulli firewall

The `2t` tracks and the word columns are independent fair signs.  Therefore

```text
F_w=product_(a=1)^(2t) epsilon_(a,w)
```

are iid fair signs, and with `M=binom(N,2)`,

```text
x=M^(-1/2)sum_(u<v)F_uF_v
  =[(sum_wF_w)^2-N]/sqrt(2N(N-1)).
```

One has `E x=0` and `E x^2=1`.  The equation `x=0` would require the
integer square `(sum_wF_w)^2=N`; hence nonsquare `N` makes `L=sgn(x)`
two-valued.  Both signs occur, so `sigma(psi)=sigma(L)`, and
`||psi||_infinity<=2`.

The exact fourth moment is

```text
E x^4
 =[60N^4-312N^3+524N^2-272N]
   /[4N^2(N-1)^2]
 <=15.
```

Interpolation therefore yields `E|x|>=1/sqrt(15)`.  On the all-equal edge
address, `A_eB_e=F_uF_v`, and centering does not change the response:

```text
Q_all^bil=E[psi x]=E[Lx]-mu E x=E|x|.
```

For `C_l={L=l}`, the corrected atom contribution is

```text
Q_l=(l-mu)E[1_(C_l)x]
   =(1-l mu)E[1_(C_l)|x|]>=0.
```

The two contributions sum to `E|x|`, so one is at least
`1/(2sqrt(15))`.  Atom selection therefore preserves a positive normalized
coupled response but does not create a product of conditional arm means.

Finally, condition on any proper set of complete colour tracks.  At least
one hidden track remains, so the conditional vector `(F_w)_w` is again iid
fair.  Consequently `E(L|mathcal H_I)=E L` and

```text
E(psi|mathcal H_I)=0.
```

This is the required full-role pure-top statement.  It would be false for
the uncentered `L` whenever `E L!=0` (already `N=3` supplies a witness).

---

## 3. Arm blindness, flips, and the source firewall

For an arbitrary ket edge tuple, choose one role and one endpoint of that
role's edge.  Flip that ket coordinate together with a coordinate of an
auxiliary bra colour at the same endpoint.  Every `F_w` is fixed: exactly
two colours change in the selected column.  The ket character changes sign
exactly once because the auxiliary colour does not occur in it.

Repeated edges and shared endpoints among other roles cause no problem:
their coordinates have different colour labels and are not flipped.  The
same argument with the arms reversed applies to every bra tuple.  Hence

```text
E(A_bold e|mathcal F)=E(B_bold f|mathcal F)=0,
mathcal F=sigma(F_w:w in W).
```

The tower property propagates these zero means to every
`mathcal C subset mathcal F`, including every atom of `L`.  For the
conditional-covariance identity itself the mark must be measurable, so the
correct range is

```text
sigma(psi) subset mathcal C subset mathcal F.
```

On those sources, the product-of-conditional-means term is zero and the
whole positive response is conditional covariance.

This conclusion is deliberately not asserted for a source which reveals
individual colour coordinates outside `mathcal F`.  Such a source need not
be preserved by the flip.  In particular, the stress says nothing about all
possible physical R-519 cuts.  The primary now states this firewall
explicitly.

The word times `s_w=L_0 2^w` are literal powers of one vector-valued
Bernoulli shift; their positive pair gaps are distinct by 2-adic valuation.
This verifies the claimed finite-stage one-`T` syntax.  It does not supply a
compatible infinite nonproduct hierarchy, a fixed inherited mark, or the
actual R-519 source on that hierarchy.

---

## 4. Address support and surviving gates

At `pi_all`, all `2t` role-edge labels equal one edge.  On the internally
endpoint-disjoint protected R-519 pair support, the ket and bra labels in
pair `i` agree, but the `t` arm edges have `2t` distinct endpoints.  For
`t>=2`, these supports are disjoint, so

```text
<v_(pi_all),b_pair^disj>=0.
```

The internal-disjointness qualifier is essential: the unrestricted
`pi_pair` support does contain the all-equal tuple.  Thus the identity is a
support firewall, not a statement that abstract `pi_all` and `pi_pair`
vectors are always orthogonal.

The report also keeps the two logical gates separate.  A future
`G_PSD-identification` lemma must first carry positive physical DER response
into one same-row protected Gram field at its all-equal diagonal.  A later
`G_diagonal-spread` lemma must then move enough positive diagonal mass to
the internally disjoint pair support.  Neither gate is proved or refuted by
this finite-stage audit.

