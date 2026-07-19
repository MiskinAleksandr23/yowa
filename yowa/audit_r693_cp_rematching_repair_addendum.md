# R-693 hostile-audit repair addendum

## Verdict on the repaired primary

**ACCEPT as an exact conditional frontier report.**  This does not mean
that R-693 proves the universal multiple-mixing implication.  It means that
the theorem-level defect recorded in `audit_r693_cp_rematching.md` has been
repaired without strengthening the available hypotheses.

The accepted primary is

```text
ba1372e3e8edc1ddf03f2f3a304eced64fbf565de73a279c07dc1131bce222f5
  cp_rematching_equality_r693.md
6341d578ec33cf9441ae237b5231e538cad09e53119dec36256100c54734422e
  verify_r693_cp_rematching.py
```

The old REJECT audit remains the discovery record for the missing
faithfulness premise and must not be read as a rejection of this new hash.

## Exact repaired scope

Proposition 3.1 now makes the following unconditional assertion only.  If
the two face-copy families coexist as almost-sure relations in one common
commuting square, then for every remote role

```text
b_i=a_0 tensor a_i+a_i tensor a_0
```

belongs to the deterministic-character kernel

```text
K={b: chi_b is almost surely constant under the one-role square marginal}.
```

This follows legally: multiply the two face relations in the common law,
cancel the target, and use product law of the remote roles to make every
one-role factor constant.

The stronger conclusion

```text
b_i=0, hence a_i=a_0,
```

is now explicitly conditional on residual Walsh faithfulness, namely that
none of these particular residual vectors belongs nontrivially to `K`.
Full support is correctly offered only as a sufficient example.  The text
also states that positivity and proper-productness do not imply this
condition and lists exclusion of the residual deterministic-character
kernel as a new missing theorem.  This is the minimal repair requested by
the hostile audit.

Once `b_i=0` is licensed, the tensor-line step is correct for all `r>=3`:
nonzero `a tensor c=c tensor a` vectors span the same one-dimensional line,
and over `F_2` they are equal.  The contradiction with global injectivity
applies to the complete-address role edges, which are pairwise disjoint.
It does not manufacture an identification for a single coordinate
projection.

## Other repaired points

The one-level even-parity paragraph now says that a proper marginal is the
product of the corresponding role laws, four laws in the displayed maximal
proper marginal.  It no longer describes the nonproduct full five-role law
as product.

The realignment bound now reads correctly

```text
367/100-1/4000=14679/4000>1467/400.
```

The weaker last number is still more than enough for the simultaneous-cut
violation.  Equation numbering after the repaired proposition is
consistent.

The primary continues to reject the forbidden inferences:

1. `L(K)=1` for the crossed functional is not a contraction equality,
   because that functional has norm greater than one on the selected cut
   ball;
2. a common square is not supplied by two separate ordered limits;
3. no fixed P/Q cycle, payload, and injective selector have been extracted
   from one signed bad row;
4. the `r=3,4` mask constants do not extend the physical R-494/R-499
   package below its `r>=5` scope.

## Reverification

The following all completed successfully on the repaired primary:

```text
verify_audit_r693_cp_rematching.py
verify_r664_rematching_lyapunov.py
verify_r693_cp_rematching.py
```

The R-693 checker correctly limits its tensor-line test to the implication
after a residual vector has independently been proved zero.  It does not
claim to test residual faithfulness.

**Final repaired status:** accepted no-go/frontier result; no complete proof
of twofold mixing implying mixing of all finite orders.
