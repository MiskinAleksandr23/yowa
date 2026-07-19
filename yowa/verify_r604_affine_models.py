#!/usr/bin/env python3
"""Exact F_2 checks for the simultaneous affine stresses in R-604.

The variables are indexed by *formal time addresses* in two copies of
Z^(r-1).  Thus equal affine expressions are literally the same variable.
The Haar code imposes the even-parity simplex rule only in the positive
direction.  It simultaneously contains the m/m, l/l, m/l, and l/m grids
for coefficients +1 and -1.

No floating point arithmetic and no random sampling are used.
"""

from itertools import combinations, permutations


def rref(rows, ncols):
    """Return independent RREF bit rows and their pivot columns."""
    rows = list({row for row in rows if row})
    pivot_row = 0
    pivots = []
    for col in range(ncols):
        pivot = next(
            (j for j in range(pivot_row, len(rows)) if (rows[j] >> col) & 1),
            None,
        )
        if pivot is None:
            continue
        rows[pivot_row], rows[pivot] = rows[pivot], rows[pivot_row]
        for j in range(len(rows)):
            if j != pivot_row and ((rows[j] >> col) & 1):
                rows[j] ^= rows[pivot_row]
        pivots.append(col)
        pivot_row += 1
        if pivot_row == len(rows):
            break
    return rows[:pivot_row], pivots


def nullspace_basis(checks, ncols):
    """A basis, encoded by bit masks, of ker(checks) over F_2."""
    reduced, pivots = rref(checks, ncols)
    pivot_set = set(pivots)
    basis = []
    for free in range(ncols):
        if free in pivot_set:
            continue
        vector = 1 << free
        for row, pivot in zip(reduced, pivots):
            if (row >> free) & 1:
                vector |= 1 << pivot
        basis.append(vector)
    return basis, len(pivots)


def vector_rank(vectors):
    """Rank of integer-encoded column vectors over F_2."""
    basis = {}
    for value in vectors:
        while value:
            pivot = value.bit_length() - 1
            if pivot in basis:
                value ^= basis[pivot]
            else:
                basis[pivot] = value
                break
    return len(basis)


def columns_of_generator(generator, ncols):
    return [
        sum(((row >> col) & 1) << j for j, row in enumerate(generator))
        for col in range(ncols)
    ]


def projection_rank(columns, coords):
    return vector_rank([columns[c] for c in dict.fromkeys(coords)])


def add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def add4(u, v, w, z):
    return tuple(a + b + c + d for a, b, c, d in zip(u, v, w, z))


def atom(r, block, role, coefficient):
    d = r - 1
    value = [0] * (2 * d)
    if role:
        value[block * d + role - 1] = coefficient
    return tuple(value)


def build_catalogue(r, constrained_directions=frozenset({1})):
    """Build one shared m/m, l/l, m/l, l/m affine catalogue."""
    grid_types = ((0, 0, "mm"), (1, 1, "ll"), (0, 1, "ml"), (1, 0, "lm"))
    addresses = set()
    grids = {}
    lines = []

    for first, second, name in grid_types:
        for a in (-1, 1):
            for b in (-1, 1):
                grid = {
                    (i, j): add(atom(r, first, i, a), atom(r, second, j, b))
                    for i in range(r)
                    for j in range(r)
                }
                addresses.update(grid.values())
                grids[name, a, b] = grid
                for i in range(r):
                    lines.append((name, "row", b, tuple(grid[i, j] for j in range(r))))
                for j in range(r):
                    lines.append((name, "col", a, tuple(grid[i, j] for i in range(r))))

    addresses = sorted(addresses)
    index = {address: j for j, address in enumerate(addresses)}
    checks = []
    for _, _, direction, line in lines:
        if direction not in constrained_directions:
            continue
        check = 0
        for address in line:
            check ^= 1 << index[address]
        checks.append(check)

    generator, check_rank = nullspace_basis(checks, len(addresses))
    columns = columns_of_generator(generator, len(addresses))
    return {
        "r": r,
        "addresses": addresses,
        "index": index,
        "grids": grids,
        "lines": lines,
        "checks": checks,
        "generator": generator,
        "columns": columns,
        "check_rank": check_rank,
    }


def coords(model, addresses):
    return [model["index"][address] for address in addresses]


def rank_on(model, addresses):
    return projection_rank(model["columns"], coords(model, addresses))


def check_formal_time_identities(model):
    r = model["r"]
    grids = model["grids"]

    # Reversing the two independent scales is exactly transposition.
    for a in (-1, 1):
        for b in (-1, 1):
            ml = grids["ml", a, b]
            lm = grids["lm", b, a]
            for i in range(r):
                for j in range(r):
                    assert ml[i, j] == lm[j, i]

    # Every displayed grid retains its finite-stage parallelograms.
    for grid in grids.values():
        for i, ip in combinations(range(r), 2):
            for j, jp in combinations(range(r), 2):
                assert add(grid[i, j], grid[ip, jp]) == add(grid[i, jp], grid[ip, j])

    # On a synchronized grid the coordinate diagonal is (a+b)v.
    for block, name in ((0, "mm"), (1, "ll")):
        for a in (-1, 1):
            for b in (-1, 1):
                grid = grids[name, a, b]
                for i in range(r):
                    assert grid[i, i] == atom(r, block, i, a + b)


def check_positive_direction_model(r):
    model = build_catalogue(r)
    addresses = model["addresses"]
    columns = model["columns"]
    check_formal_time_identities(model)

    d = r - 1
    assert len(addresses) == 8 * d * d + 4 * d + 1
    assert model["check_rank"] == 8 * r - 7
    assert len(model["generator"]) == 4 * d * (2 * d - 1)

    # Every two genuinely different formal addresses are independent fair bits.
    assert all(columns)
    assert len(set(columns)) == len(columns)

    # Positive simplex lines are exactly uniform even-parity codes.  Reflected
    # lines are fully uniform.  Proper subfamilies of every line are product.
    seen_lines = set()
    for _, _, direction, line in model["lines"]:
        if line in seen_lines:
            continue
        seen_lines.add(line)
        expected = r - 1 if direction == 1 else r
        assert rank_on(model, line) == expected
        if direction == 1:
            mask = sum(1 << model["index"][address] for address in line)
            assert all((word & mask).bit_count() % 2 == 0 for word in model["generator"])
        for size in range(1, r):
            for subset in combinations(line, size):
                assert rank_on(model, subset) == size

    # Independent-scale grids have the full ordered-limit ledger, in fact in
    # both orientations: proper line families factor and all transversals are iid.
    for name in ("ml", "lm"):
        for a in (-1, 1):
            for b in (-1, 1):
                grid = model["grids"][name, a, b]
                for size in range(1, r):
                    for chosen in combinations(range(r), size):
                        rows = tuple(grid[i, j] for i in chosen for j in range(r))
                        cols = tuple(grid[i, j] for j in chosen for i in range(r))
                        assert rank_on(model, rows) == size * (r - 1 if b == 1 else r)
                        assert rank_on(model, cols) == size * (r - 1 if a == 1 else r)
                for permutation in permutations(range(r)):
                    transversal = tuple(grid[i, permutation[i]] for i in range(r))
                    assert rank_on(model, transversal) == r

    # Same-scale diagonals sharply differ from the independent-scale ones.
    for name in ("mm", "ll"):
        for a in (-1, 1):
            for b in (-1, 1):
                grid = model["grids"][name, a, b]
                diagonal = tuple(grid[i, i] for i in range(r))
                if a + b == 0:
                    assert len(set(diagonal)) == 1  # exact inverse cancellation
                    assert rank_on(model, diagonal) == 1
                elif a == b == 1:
                    assert rank_on(model, diagonal) == r - 1
                else:
                    assert a == b == -1
                    assert rank_on(model, diagonal) == r

    # Every independent-scale coordinatewise sum or difference is product.
    for name in ("ml", "lm"):
        for a in (-1, 1):
            for b in (-1, 1):
                grid = model["grids"][name, a, b]
                assert rank_on(model, tuple(grid[i, i] for i in range(r))) == r

    return model


def check_triple_two_sided_hard_boundary():
    """Both hard orientations create a forbidden pair relation at r=3."""
    model = build_catalogue(3, constrained_directions=frozenset({-1, 1}))
    columns = model["columns"]
    assert all(columns)
    collisions = {}
    for address, column in zip(model["addresses"], columns):
        collisions.setdefault(column, []).append(address)
    collisions = [group for group in collisions.values() if len(group) > 1]
    assert collisions

    # The polynomial reason is (1+u+v)+(uv+u+v)=1+uv over F_2.
    positive = {(0, 0), (1, 0), (0, 1)}
    reflected_after_uv = {(1, 1), (1, 0), (0, 1)}
    assert positive.symmetric_difference(reflected_after_uv) == {(0, 0), (1, 1)}
    return collisions


def check_higher_arity_two_sided_hard_boundary():
    """The same finite signed catalogue has no pair collapse for r>=4."""
    summaries = []
    for r in range(4, 8):
        model = build_catalogue(r, constrained_directions=frozenset({-1, 1}))
        columns = model["columns"]
        assert all(columns)
        assert len(columns) == len(set(columns))
        summaries.append((r, model["check_rank"], len(model["generator"])))
    return summaries


def main():
    summaries = []
    for r in range(3, 8):
        model = check_positive_direction_model(r)
        summaries.append(
            (r, len(model["addresses"]), model["check_rank"], len(model["generator"]))
        )
    collisions = check_triple_two_sided_hard_boundary()
    signed_summaries = check_higher_arity_two_sided_hard_boundary()
    print("R-604 simultaneous affine F_2 checks passed")
    for r, sites, check_rank, dimension in summaries:
        print(f"  r={r}: sites={sites}, check-rank={check_rank}, code-dimension={dimension}")
    print(f"  r=3 two-sided-hard audit: {len(collisions)} forced equality classes")
    print(
        "  r=4,...,7 two-sided-hard audit: no pair collapse; "
        + ", ".join(f"r={r} rank={rank}" for r, rank, _ in signed_summaries)
    )


if __name__ == "__main__":
    main()
