"""Finite exact-arithmetic and matrix checks for processed splitting formulas."""

from fractions import Fraction
from itertools import combinations, permutations, product

import numpy as np


def smallest_bipartite_deletion(n, edges):
    """Return a minimum deletion set and the two color classes left behind."""
    for size in range(n + 1):
        for deleted in combinations(range(n), size):
            remaining = set(range(n)).difference(deleted)
            adjacency = {v: [] for v in remaining}
            for u, v in edges:
                if u in remaining and v in remaining:
                    adjacency[u].append(v)
                    adjacency[v].append(u)
            color = {}
            conflict = False
            for start in sorted(remaining):
                if start in color:
                    continue
                color[start] = 0
                pending = [start]
                while pending and not conflict:
                    u = pending.pop()
                    for v in adjacency[u]:
                        if v not in color:
                            color[v] = 1 - color[u]
                            pending.append(v)
                        elif color[v] == color[u]:
                            conflict = True
                            break
                if conflict:
                    break
            if not conflict:
                left = [v for v in sorted(color) if color[v] == 0]
                right = [v for v in sorted(color) if color[v] == 1]
                return list(deleted), left, right
    raise AssertionError("Deleting every vertex must leave a bipartite graph")


def pulse_word(deleted, left, right):
    """Construct the recurring word and its symmetric representative."""
    start = [(v, Fraction(1, 2)) for v in left]
    split = [(v, Fraction(1, 2)) for v in deleted]
    center = [(v, Fraction(1)) for v in right]
    middle = split + center + split[::-1]
    recurring = [(v, Fraction(1)) for v in left] + middle
    symmetric = start + middle + start[::-1]
    processor = [Fraction(1, 2) if v in left else Fraction(0)
                 for v in range(len(deleted) + len(left) + len(right))]
    return recurring, symmetric, processor


def bch_coefficients(word, edges):
    """Give the oriented BCH coefficients for [X_u, X_v] on each edge."""
    coefficients = dict.fromkeys(edges, Fraction(0))
    for index, (u, amplitude_u) in enumerate(word):
        for v, amplitude_v in word[index + 1:]:
            if (u, v) in coefficients:
                coefficients[u, v] += amplitude_u * amplitude_v / 2
            elif (v, u) in coefficients:
                coefficients[v, u] -= amplitude_u * amplitude_v / 2
    return coefficients


def check_small_graphs():
    graph_count = 0
    for n in range(1, 6):
        possible_edges = list(combinations(range(n), 2))
        for kept in product((False, True), repeat=len(possible_edges)):
            edges = [edge for edge, exists in zip(possible_edges, kept) if exists]
            deleted, left, right = smallest_bipartite_deletion(n, edges)
            recurring, symmetric, processor = pulse_word(deleted, left, right)
            assert len(recurring) == n + len(deleted)
            assert all(sum(t for u, t in recurring if u == v) == 1 for v in range(n))
            coefficients = bch_coefficients(recurring, edges)
            assert all(c - processor[u] + processor[v] == 0
                       for (u, v), c in coefficients.items())
            assert all(c == 0 for c in bch_coefficients(symmetric, edges).values())
            graph_count += 1
    assert graph_count == 1099
    print(f"Graph words: exact BCH cancellation on {graph_count} graphs (1–5 vertices)")


def cycle_edges(n):
    return [(v, (v + 1) % n) for v in range(n)]


def check_three_round_supports():
    rounds_by_mask = {
        mask: [j for j in range(3) if mask & (1 << j)]
        for mask in range(1, 7)
    }
    for n, expected_count in ((3, 6), (5, 60), (7, 420)):
        edges = cycle_edges(n)
        count = 0
        minimum = None
        for supports in product(rounds_by_mask, repeat=n):
            if any(supports[u] & supports[v] for u, v in edges):
                continue
            count += 1
            # A repeated bond is bordered by single pulses in its missing round,
            # so both incident contributions cancel in the oriented sum.
            repeated = {v for v, mask in enumerate(supports) if len(rounds_by_mask[mask]) == 2}
            once_edges = [(u, v) for u, v in edges if u not in repeated and v not in repeated]
            assert len(once_edges) == n - 2 * len(repeated)
            orientation_sum = sum(1 if supports[u] < supports[v] else -1 for u, v in once_edges)
            assert orientation_sum % 2 == 1
            for fraction in (Fraction(1, 2), Fraction(3, 7), Fraction(-1, 2)):
                schedule = []
                for bond, mask in enumerate(supports):
                    weights = [Fraction(1)] if bond not in repeated else [fraction, 1 - fraction]
                    schedule.extend((round_id, bond, time)
                                    for round_id, time in zip(rounds_by_mask[mask], weights))
                schedule.sort()
                word = [(bond, time) for _, bond, time in schedule]
                actual_sum = 2 * sum(bch_coefficients(word, edges).values())
                assert actual_sum == orientation_sum
            magnitude = abs(orientation_sum)
            minimum = magnitude if minimum is None else min(minimum, magnitude)
        assert count == expected_count and minimum == 1
        print(f"C{n}: {count} legal three-round supports, minimum unsigned circulation |s| = 1")


def bond_hamiltonians(n, phi):
    bonds = []
    for u, v in cycle_edges(n):
        bond = np.zeros((n, n), dtype=complex)
        bond[u, v] = np.exp(1j * phi)
        bond[v, u] = np.exp(-1j * phi)
        bonds.append(bond)
    return bonds


def propagator(eigensystem, time):
    energy, basis = eigensystem
    return (basis * np.exp(-1j * time * energy)) @ basis.conj().T


def multiply_word(word, bond_eigensystems, step):
    result = np.eye(len(bond_eigensystems), dtype=complex)
    for v, coefficient in word:
        result = result @ propagator(bond_eigensystems[v], step * float(coefficient))
    return result


def check_phased_ring():
    n = 5
    phi = np.pi / 4
    bonds = bond_hamiltonians(n, phi)
    eigensystems = [np.linalg.eigh(bond) for bond in bonds]
    target_eigensystem = np.linalg.eigh(sum(bonds))
    momenta = (2 * np.pi / n) * np.arange(n)
    plane_waves = np.exp(1j * np.outer(np.arange(n), momenta)) / np.sqrt(n)
    commutators = []
    for u, v in cycle_edges(n):
        commutator = bonds[u] @ bonds[v] - bonds[v] @ bonds[u]
        commutators.append(commutator)
        actual = np.diag(plane_waves.conj().T @ commutator @ plane_waves)
        assert np.allclose(actual, 2j * np.sin(2 * (momenta + phi)) / n, atol=1e-14)
    assert np.linalg.matrix_rank(np.array(commutators).reshape(n, n * n)) == n
    assert np.all(np.diff(target_eigensystem[0]) > 1e-8)

    recurring, symmetric, _ = pulse_word([0], [1, 3], [2, 4])
    assert len(recurring) == 6
    assert len(recurring) + 2 == len(symmetric)
    step_sizes = (0.04, 0.02, 0.01, 0.005)
    local_errors = []
    global_errors = []
    spectral_errors = []
    for step in step_sizes:
        full_pulses = [propagator(eigensystem, step) for eigensystem in eigensystems]
        target_angles = np.sort(-step * target_eigensystem[0])
        best_spectral_error = np.inf
        for order in permutations(range(n)):
            unitary = np.eye(n, dtype=complex)
            for v in order:
                unitary = unitary @ full_pulses[v]
            angles = np.sort(np.angle(np.linalg.eigvals(unitary)))
            best_spectral_error = min(best_spectral_error, np.max(np.abs(angles - target_angles)))

        symmetric_step = multiply_word(symmetric, eigensystems, step)
        recurring_step = multiply_word(recurring, eigensystems, step)
        processor = multiply_word([(1, Fraction(1, 2)), (3, Fraction(1, 2))],
                                  eigensystems, step)
        assert np.allclose(symmetric_step, processor.conj().T @ recurring_step @ processor,
                           atol=2e-14, rtol=0)
        local_error = np.linalg.norm(symmetric_step - propagator(target_eigensystem, step), ord=2)
        repetitions = round(1 / step)
        global_error = np.linalg.norm(np.linalg.matrix_power(symmetric_step, repetitions)
                                      - propagator(target_eigensystem, 1), ord=2)
        local_errors.append(local_error)
        global_errors.append(global_error)
        spectral_errors.append(best_spectral_error)
        print(f"C5 h={step:.3f}: one-use spectral/h^2={best_spectral_error / step**2:.6f}, "
              f"processed local/h^3={local_error / step**3:.6f}, "
              f"processed T=1 error/h^2={global_error / step**2:.6f}")

    for errors, expected_order in ((local_errors, 3), (global_errors, 2), (spectral_errors, 2)):
        measured_order = np.log2(errors[-2] / errors[-1])
        assert abs(measured_order - expected_order) < 0.03
    assert abs(spectral_errors[-1] / step_sizes[-1]**2 - 1 / n) < 1e-3


if __name__ == "__main__":
    check_small_graphs()
    check_three_round_supports()
    check_phased_ring()
    print("All finite verification checks passed.")
