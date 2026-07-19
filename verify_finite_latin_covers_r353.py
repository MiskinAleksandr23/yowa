#!/usr/bin/env python3
"""Verify the finite certificates displayed in R-353, Sections 5--6."""

SETS = [
    [[0, 2], [1, 3], [2, 3], [0, 1]],
    [[2, 3], [0, 2], [0, 1], [1, 3]],
    [[0, 1], [1, 3], [0, 2], [2, 3]],
    [[1, 3], [0, 2], [1, 3], [0, 2]],
]

L0 = [
    [5, 1, 7, 3, 6, 4, 2, 0],
    [1, 5, 3, 7, 4, 6, 0, 2],
    [7, 4, 5, 1, 2, 0, 6, 3],
    [4, 7, 1, 5, 0, 2, 3, 6],
    [3, 0, 6, 2, 5, 1, 7, 4],
    [0, 3, 2, 6, 1, 5, 4, 7],
    [6, 2, 4, 0, 7, 3, 5, 1],
    [2, 6, 0, 4, 3, 7, 1, 5],
]

L1 = [
    [4, 0, 6, 2, 7, 5, 3, 1],
    [0, 4, 2, 6, 5, 7, 1, 3],
    [6, 5, 4, 0, 3, 1, 7, 2],
    [5, 6, 0, 4, 1, 3, 2, 7],
    [2, 1, 7, 3, 4, 0, 6, 5],
    [1, 2, 3, 7, 0, 4, 5, 6],
    [7, 3, 5, 1, 6, 2, 4, 0],
    [3, 7, 1, 5, 2, 6, 0, 4],
]

L2 = [
    [0, 4, 2, 6, 5, 7, 1, 3],
    [4, 0, 6, 2, 7, 5, 3, 1],
    [5, 6, 0, 4, 1, 3, 2, 7],
    [6, 5, 4, 0, 3, 1, 7, 2],
    [1, 2, 3, 7, 0, 4, 5, 6],
    [2, 1, 7, 3, 4, 0, 6, 5],
    [3, 7, 1, 5, 2, 6, 0, 4],
    [7, 3, 5, 1, 6, 2, 4, 0],
]

L3 = [
    [1, 5, 3, 7, 4, 6, 0, 2],
    [5, 1, 7, 3, 6, 4, 2, 0],
    [4, 7, 1, 5, 0, 2, 3, 6],
    [7, 4, 5, 1, 2, 0, 6, 3],
    [0, 3, 2, 6, 1, 5, 4, 7],
    [3, 0, 6, 2, 5, 1, 7, 4],
    [2, 6, 0, 4, 3, 7, 1, 5],
    [6, 2, 4, 0, 7, 3, 5, 1],
]


def is_latin(square):
    symbols = set(range(8))
    return all(set(row) == symbols for row in square) and all(
        {square[row][column] for row in range(8)} == symbols
        for column in range(8)
    )


def main():
    incidence = [
        [[int(z in SETS[x][y]) for z in range(4)] for y in range(4)]
        for x in range(4)
    ]
    assert all(
        sum(incidence[x][y][z] for z in range(4)) == 2
        for x in range(4)
        for y in range(4)
    )
    assert all(
        sum(incidence[x][y][z] for y in range(4)) == 2
        for x in range(4)
        for z in range(4)
    )
    assert all(
        sum(incidence[x][y][z] for x in range(4)) == 2
        for y in range(4)
        for z in range(4)
    )

    squares = [L0, L1, L2, L3]
    assert all(is_latin(square) for square in squares)

    # Equation (5.6): L0 alone gives the triple cover with block counts 2A.
    counts = [[[0] * 4 for _ in range(4)] for _ in range(4)]
    for u in range(8):
        for v in range(8):
            counts[u // 2][v // 2][L0[u][v] // 2] += 1
    assert all(
        counts[x][y][z] == 2 * incidence[x][y][z]
        for x in range(4)
        for y in range(4)
        for z in range(4)
    )

    # Equation (6.3): the four squares partition the fine lift of A=1.
    for u in range(8):
        for v in range(8):
            expected = {
                2 * z + epsilon
                for z in SETS[u // 2][v // 2]
                for epsilon in (0, 1)
            }
            assert {square[u][v] for square in squares} == expected

    tau = lambda z: 2 * (3 - z // 2) + z % 2
    all_squares = squares + [
        [[tau(value) for value in row] for row in square]
        for square in squares
    ]
    assert all(is_latin(square) for square in all_squares)
    assert all(
        {square[u][v] for square in all_squares} == set(range(8))
        for u in range(8)
        for v in range(8)
    )

    # Build F from (6.6), verify all four division directions, and check (6.7).
    operation = [[[None] * 8 for _ in range(8)] for _ in range(8)]
    for output, square in enumerate(all_squares):
        for u in range(8):
            for v in range(8):
                w = square[u][v]
                assert operation[u][v][w] is None
                operation[u][v][w] = output

    symbols = set(range(8))
    assert all(
        set(operation[u][v]) == symbols for u in range(8) for v in range(8)
    )
    assert all(
        {operation[u][v][w] for u in range(8)} == symbols
        for v in range(8)
        for w in range(8)
    )
    assert all(
        {operation[u][v][w] for v in range(8)} == symbols
        for u in range(8)
        for w in range(8)
    )
    assert all(
        (operation[u][v][w] < 4)
        == bool(incidence[u // 2][v // 2][w // 2])
        for u in range(8)
        for v in range(8)
        for w in range(8)
    )
    print("R-353 finite certificates: verified")


if __name__ == "__main__":
    main()
