#!/usr/bin/env python3
"""Finite exact checks for R-637's adversarial fusion scheduler.

This is a quantifier/scheduling model, not a simulated transformation.
At stage s, a block with start a and length parameter L is admissible iff

    a >= tau_s(L),       tau_s(L) = A_s + L.

Consecutive blocks obey a_next = a + L + 1.  Thus the largest legal L is
a-A_s and the exact largest next start is 2*a-A_s+1.  Although every fixed
L has a finite eventual threshold, superexponential A_s eventually defeats
every finite initial start.
"""

from __future__ import annotations

from dataclasses import dataclass


def threshold(stage: int, length: int) -> int:
    assert stage >= 1
    assert length >= 0
    return (1 << (1 << stage)) + length


def base_threshold(stage: int) -> int:
    return threshold(stage, 0)


def admissible(stage: int, start: int, length: int) -> bool:
    return start >= threshold(stage, length)


def legal_lengths(stage: int, start: int) -> range:
    maximum = start - base_threshold(stage)
    return range(maximum + 1) if maximum >= 0 else range(0)


def next_start(start: int, length: int) -> int:
    return start + length + 1


def greedy_next(stage: int, start: int) -> int | None:
    """Largest next start among all legal stage-s blocks."""
    maximum = start - base_threshold(stage)
    if maximum < 0:
        return None
    return next_start(start, maximum)


def brute_next(stage: int, start: int) -> int | None:
    candidates = [next_start(start, length) for length in legal_lengths(stage, start)]
    return max(candidates) if candidates else None


@dataclass(frozen=True)
class TraceRow:
    stage: int
    start: int
    base: int
    max_length: int | None
    next_start: int | None


def greedy_trace(initial_start: int, stages: int) -> list[TraceRow]:
    assert initial_start >= 0
    assert stages >= 0
    rows: list[TraceRow] = []
    start = initial_start
    for stage in range(1, stages + 1):
        base = base_threshold(stage)
        following = greedy_next(stage, start)
        rows.append(
            TraceRow(
                stage=stage,
                start=start,
                base=base,
                max_length=(start - base if following is not None else None),
                next_start=following,
            )
        )
        if following is None:
            break
        start = following
    return rows


def check_fixed_window_thresholds(max_stage: int = 8, max_length: int = 40) -> None:
    """Every fixed (stage, length) is good at and after its finite threshold."""
    for stage in range(1, max_stage + 1):
        for length in range(max_length + 1):
            tau = threshold(stage, length)
            assert not admissible(stage, tau - 1, length)
            assert admissible(stage, tau, length)
            assert admissible(stage, tau + 10_000, length)
            # Refining the target (larger L) can only make admissibility harder.
            if length:
                assert threshold(stage, length - 1) <= tau


def check_exact_recurrence(max_stage: int = 5, max_start: int = 400) -> None:
    """Brute force verifies L <= a-A_s and the greedy next-start formula."""
    for stage in range(1, max_stage + 1):
        for start in range(max_start + 1):
            assert brute_next(stage, start) == greedy_next(stage, start)
            following = greedy_next(stage, start)
            if following is None:
                assert start < base_threshold(stage)
            else:
                assert following == 2 * start - base_threshold(stage) + 1
                assert following <= 2 * start + 1


def check_closed_form_growth(initial_starts: tuple[int, ...] = (0, 4, 10, 10**6)) -> None:
    """Any live prefix obeys a_s+1 <= 2^(s-1)(a_1+1)."""
    for initial in initial_starts:
        for row in greedy_trace(initial, stages=24):
            bound = (1 << (row.stage - 1)) * (initial + 1)
            assert row.start + 1 <= bound


def check_every_finite_start_dies(initial_starts: tuple[int, ...] = (4, 10, 10**6, 10**30)) -> None:
    """The maximal-growth schedule dies, hence every legal schedule dies."""
    for initial in initial_starts:
        trace = greedy_trace(initial, stages=256)
        assert trace
        assert trace[-1].next_start is None
        dead = trace[-1]
        assert dead.start < dead.base


def check_finite_dynamic_program() -> None:
    """For small instances, propagate every reachable start and compare maxima."""
    for initial in range(4, 80):
        reachable = {initial}
        greedy = initial
        for stage in range(1, 5):
            next_reachable: set[int] = set()
            for start in reachable:
                for length in legal_lengths(stage, start):
                    next_reachable.add(next_start(start, length))

            greedy_following = greedy_next(stage, greedy)
            if not next_reachable:
                assert greedy_following is None
                break

            assert greedy_following is not None
            greedy = greedy_following
            assert greedy == max(next_reachable)
            reachable = next_reachable


def main() -> None:
    check_fixed_window_thresholds()
    check_exact_recurrence()
    check_closed_form_growth()
    check_every_finite_start_dies()
    check_finite_dynamic_program()
    print("R-637 adversarial threshold scheduler: PASS")


if __name__ == "__main__":
    main()
