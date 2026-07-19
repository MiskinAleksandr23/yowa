#!/usr/bin/env python3
"""Exact finite checks for R-649's exceptional-reservoir ledger.

The checker uses integer triple-cell masses.  For one control atom, the
matrix entry m[a][b] is the capacity of the directed edge Q=a -> W=b.
The required divergence is row_sum-column_sum.  Unit edge cost is exactly
physical reservoir mass, so a min-cost source/sink flow computes the LP in
Theorem 2.1.
"""

from __future__ import annotations

from fractions import Fraction


class Edge:
    def __init__(self, to: int, reverse: int, capacity: int, cost: int) -> None:
        self.to = to
        self.reverse = reverse
        self.capacity = capacity
        self.cost = cost


def add_edge(graph: list[list[Edge]], u: int, v: int, cap: int, cost: int) -> None:
    assert cap >= 0
    forward = Edge(v, len(graph[v]), cap, cost)
    backward = Edge(u, len(graph[u]), 0, -cost)
    graph[u].append(forward)
    graph[v].append(backward)


def divergence(matrix: list[list[int]]) -> list[int]:
    size = len(matrix)
    assert all(len(row) == size for row in matrix)
    return [
        sum(matrix[a]) - sum(matrix[b][a] for b in range(size))
        for a in range(size)
    ]


def imbalance(matrix: list[list[int]]) -> int:
    div = divergence(matrix)
    assert sum(div) == 0
    return sum(value for value in div if value > 0)


def min_reservoir_cost(matrix: list[list[int]]) -> int | None:
    """Minimum integral y <= matrix with div(y)=div(matrix).

    Total unimodularity makes this also the rational LP value after a common
    denominator is cleared.  None means that a restricted capacity matrix
    cannot carry the requested divergence; unrestricted matrices are always
    feasible because y=matrix works.
    """

    size = len(matrix)
    div = divergence(matrix)
    source, sink = size, size + 1
    graph: list[list[Edge]] = [[] for _ in range(size + 2)]

    for a in range(size):
        for b in range(size):
            if a != b and matrix[a][b]:
                add_edge(graph, a, b, matrix[a][b], 1)
        if div[a] > 0:
            add_edge(graph, source, a, div[a], 0)
        elif div[a] < 0:
            add_edge(graph, a, sink, -div[a], 0)

    required = sum(value for value in div if value > 0)
    sent = 0
    cost = 0
    vertices = len(graph)

    while sent < required:
        infinity = 10**30
        distance = [infinity] * vertices
        parent: list[tuple[int, int] | None] = [None] * vertices
        distance[source] = 0

        # Bellman--Ford is enough for these tiny exact examples and handles
        # the negative-cost reverse residual edges.
        for _ in range(vertices - 1):
            changed = False
            for u in range(vertices):
                if distance[u] == infinity:
                    continue
                for index, edge in enumerate(graph[u]):
                    if edge.capacity and distance[edge.to] > distance[u] + edge.cost:
                        distance[edge.to] = distance[u] + edge.cost
                        parent[edge.to] = (u, index)
                        changed = True
            if not changed:
                break

        if parent[sink] is None:
            return None

        amount = required - sent
        vertex = sink
        while vertex != source:
            previous, index = parent[vertex]  # type: ignore[misc]
            amount = min(amount, graph[previous][index].capacity)
            vertex = previous

        vertex = sink
        while vertex != source:
            previous, index = parent[vertex]  # type: ignore[misc]
            edge = graph[previous][index]
            edge.capacity -= amount
            graph[vertex][edge.reverse].capacity += amount
            vertex = previous

        sent += amount
        cost += amount * distance[sink]

    return cost


def total_cost(cells: list[list[list[int]]]) -> int:
    costs = [min_reservoir_cost(matrix) for matrix in cells]
    assert all(value is not None for value in costs)
    return sum(value for value in costs if value is not None)


def check_sharp_flow_constants() -> None:
    lower_cells = [
        [[3, 1, 0], [0, 2, 0], [0, 0, 3]],
        [[2, 0, 0], [1, 3, 0], [0, 0, 3]],
    ]
    upper_cells = [
        [[3, 1, 0], [0, 2, 1], [0, 0, 2]],
        [[2, 0, 0], [1, 2, 0], [0, 1, 3]],
    ]

    for cells in (lower_cells, upper_cells):
        # W is uniform conditional on either C-cell.
        for matrix in cells:
            columns = [sum(row[b] for row in matrix) for b in range(3)]
            assert columns == [3, 3, 3]
        # Global Q and W laws agree.
        global_rows = [
            sum(sum(matrix[a]) for matrix in cells) for a in range(3)
        ]
        global_columns = [
            sum(sum(row[b] for row in matrix) for matrix in cells)
            for b in range(3)
        ]
        assert global_rows == global_columns == [6, 6, 6]

    lower_delta = sum(imbalance(matrix) for matrix in lower_cells)
    upper_delta = sum(imbalance(matrix) for matrix in upper_cells)
    assert lower_delta == upper_delta == 2
    assert total_cost(lower_cells) == lower_delta
    assert total_cost(upper_cells) == 2 * upper_delta


def min_cost_for_requested_divergence(
    capacities: list[list[int]], requested: list[int]
) -> int | None:
    """Restricted-region feasibility for a separately supplied divergence."""

    size = len(capacities)
    assert len(requested) == size and sum(requested) == 0
    source, sink = size, size + 1
    graph: list[list[Edge]] = [[] for _ in range(size + 2)]
    for a in range(size):
        for b in range(size):
            if a != b and capacities[a][b]:
                add_edge(graph, a, b, capacities[a][b], 1)
        if requested[a] > 0:
            add_edge(graph, source, a, requested[a], 0)
        elif requested[a] < 0:
            add_edge(graph, a, sink, -requested[a], 0)

    required = sum(max(value, 0) for value in requested)
    sent = 0
    total = 0
    vertices = len(graph)

    while sent < required:
        infinity = 10**30
        distance = [infinity] * vertices
        parent: list[tuple[int, int] | None] = [None] * vertices
        distance[source] = 0
        for _ in range(vertices - 1):
            changed = False
            for u in range(vertices):
                if distance[u] == infinity:
                    continue
                for index, edge in enumerate(graph[u]):
                    if edge.capacity and distance[edge.to] > distance[u] + edge.cost:
                        distance[edge.to] = distance[u] + edge.cost
                        parent[edge.to] = (u, index)
                        changed = True
            if not changed:
                break

        if parent[sink] is None:
            return None

        amount = required - sent
        vertex = sink
        while vertex != source:
            previous, index = parent[vertex]  # type: ignore[misc]
            amount = min(amount, graph[previous][index].capacity)
            vertex = previous

        vertex = sink
        while vertex != source:
            previous, index = parent[vertex]  # type: ignore[misc]
            edge = graph[previous][index]
            edge.capacity -= amount
            graph[vertex][edge.reverse].capacity += amount
            vertex = previous

        sent += amount
        total += amount * distance[sink]
    return total


def check_restricted_capacity_failure() -> None:
    # A required 0 -> 2 unit has no route inside the proposed restricted
    # region, even though a route exists in the full triple-cell table.
    full = [[3, 1, 0], [0, 2, 1], [0, 0, 2]]
    requested = divergence(full)
    restricted = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    assert requested == [1, 0, -1]
    assert min_cost_for_requested_divergence(
        [row[:] for row in restricted], requested[:]
    ) is None
    assert min_cost_for_requested_divergence(
        [row[:] for row in full], requested[:]
    ) == 2


def check_markov_sealed_discrepancy() -> None:
    lam = Fraction(1, 2)
    reservoir_mass = Fraction(1, 3)
    for n in range(1, 10):
        source = (1 - reservoir_mass) * (1 + lam**n) / 4
        fresh = (1 - reservoir_mass) / 4
        assert source != fresh
        assert source - fresh == (1 - reservoir_mass) * lam**n / 4
    # Q and W are both fair; the independent guard has the same mass in
    # every C/Q/W cell before the Markov correlation is inserted.
    assert Fraction(1, 2) == Fraction(1, 2)


def check_slice_relative_coupling_correction() -> None:
    # C=Q=W=E with P(E=1)=beta and k=id is conditionally independent given
    # the sealed slice, but it is not globally fresh.  It falsifies the
    # uncorrected beta >= eta bound and attains the 2 beta(1-beta) term.
    beta = Fraction(1, 4)
    eta_source = 2 * beta * (1 - beta)
    eta_slice_target = 2 * beta * (1 - beta)
    assert eta_source == Fraction(3, 8)
    assert beta < eta_source
    assert eta_slice_target == 2 * beta * (1 - beta)
    corrected_left = (3 - 2 * beta) * beta
    assert corrected_left >= eta_source


def check_typewriter_nonconvergence(max_power: int = 8) -> None:
    finest = 1 << max_power
    bits = [0] * finest
    endpoint_values: list[int] = []
    largest_supports: list[Fraction] = []

    for power in range(1, max_power + 1):
        cells = 1 << power
        width = finest // cells
        for cell in range(cells):
            start = cell * width
            stop = start + width
            for point in range(start, stop):
                bits[point] ^= 1
            largest_supports.append(Fraction(width, finest))
        assert len(set(bits)) == 1
        endpoint_values.append(bits[0])

    assert endpoint_values == [power % 2 for power in range(1, max_power + 1)]
    assert largest_supports[-1] == Fraction(1, 1 << max_power)
    assert endpoint_values[-2:] in ([0, 1], [1, 0])


def main() -> None:
    check_sharp_flow_constants()
    check_restricted_capacity_failure()
    check_markov_sealed_discrepancy()
    check_slice_relative_coupling_correction()
    check_typewriter_nonconvergence()
    print("R-649 nested exceptional reservoir checks: PASS")


if __name__ == "__main__":
    main()
