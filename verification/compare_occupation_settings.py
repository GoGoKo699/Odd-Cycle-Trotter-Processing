"""Finite-time error and circuit cost for frozen schedules on odd hopping rings."""
import argparse

import numpy as np
from scipy.linalg import eigh
from scipy.special import jv


def ring_evolution(length, seam, time):
    hamiltonian = np.zeros((length, length), dtype=complex)
    for bond in range(length):
        neighbor = (bond + 1) % length
        phase = seam if bond == length - 1 else 1
        hamiltonian[bond, neighbor] = phase
        hamiltonian[neighbor, bond] = phase.conjugate()
    energies, eigenvectors = eigh(hamiltonian)
    return (eigenvectors * np.exp(-1j * time * energies)) @ eigenvectors.conj().T


def round_matrix(length, bonds, angle, seam):
    round_unitary = np.eye(length, dtype=complex)
    for bond in bonds:
        neighbor = (bond + 1) % length
        phase = seam if bond == length - 1 else 1
        round_unitary[bond, bond] = round_unitary[neighbor, neighbor] = np.cos(angle)
        round_unitary[bond, neighbor] = -1j * np.sin(angle) * phase
        round_unitary[neighbor, bond] = -1j * np.sin(angle) * phase.conjugate()
    return round_unitary


def one_period(length, seam, step_size, order):
    even_bonds = tuple(range(0, length - 1, 2))
    odd_bonds = tuple(range(1, length - 1, 2))
    seam_bond = (length - 1,)
    forward = [(even_bonds, 1), (odd_bonds, 1), (seam_bond, 1)]
    schedules = {
        "forward": forward,
        "reverse": forward[::-1],
        "symmetric": [(even_bonds, 0.5), (seam_bond, 0.5), (odd_bonds, 1),
                      (seam_bond, 0.5), (even_bonds, 0.5)],
    }
    step = np.eye(length, dtype=complex)
    for bonds, fraction in schedules[order]:
        step = step @ round_matrix(length, bonds, fraction * step_size, seam)
    return step


def circuit_transition(length, seam, time, steps, order):
    if order == "fresh":
        channel = np.zeros((length ** 2, length ** 2), dtype=complex)
        for direction in ("forward", "reverse"):
            unitary = one_period(length, seam, time / steps, direction)
            channel += 0.5 * np.kron(unitary, unitary.conj())
        diagonal = np.arange(length) * (length + 1)
        return np.linalg.matrix_power(channel, steps)[np.ix_(diagonal, diagonal)].real
    step = one_period(length, seam, time / steps, order)
    return abs(np.linalg.matrix_power(step, steps)) ** 2


def period_matched_line(length, time):
    sites = np.arange(length)
    distances = (sites[:, None] - sites[None, :]) % length
    result = np.zeros((length, length))
    # The omitted square terms are bounded by summing
    # e^(2*time^2) |time|^(2*abs(n)) / (abs(n)!)^2.
    number_of_images = max(12, int(4 * abs(time)) + 12)
    for image in range(-number_of_images, number_of_images + 1):
        result += jv(distances + image * length, 2 * time) ** 2
    return result


def density_error(estimate, reference):
    """Maximum absolute error over one readout and all diagonal fillings."""
    error = estimate - reference
    positive = np.maximum(error, 0).sum(axis=1)
    negative = np.maximum(-error, 0).sum(axis=1)
    return max(positive.max(), negative.max())


def run(time, lengths, repeat_counts):
    forward = "forward"
    reverse = "reverse"
    symmetric = "symmetric"
    fresh = "fresh"
    cases = [
        ("three_real_forward", [(1, forward, 1)]),
        ("three_real_FR", [(1, forward, 0.5), (1, reverse, 0.5)]),
        ("three_imaginary_FR", [(1j, forward, 0.5), (1j, reverse, 0.5)]),
        ("three_imaginary_phase_order", [
            (phase, order, 0.25) for phase in (1j, -1j) for order in (forward, reverse)
        ]),
        ("three_mixed_phase_order", [(1, reverse, 0.5), (1j, forward, 0.25), (-1j, forward, 0.25)]),
        ("three_real_fresh_FR", [(1, fresh, 1)]),
        ("three_imaginary_fresh_FR", [(1j, fresh, 1)]),
        ("three_imaginary_phase_fresh_FR", [(1j, fresh, 0.5), (-1j, fresh, 0.5)]),
        ("four_real", [(1, symmetric, 1)]),
        ("four_imaginary_phase_pair", [(1j, symmetric, 0.5), (-1j, symmetric, 0.5)]),
    ]
    print("time,length,steps,method,primitive_settings,schedule_sequences,rounds_per_shot,"
          "bond_calls_per_shot,expected_rounds_after_merge,expected_bond_calls_after_merge,"
          "line_bias_exact_ring,step_bias,total_line_error")
    for length in lengths:
        line = period_matched_line(length, time)
        for label, settings in cases:
            exact = sum(weight * abs(ring_evolution(length, seam, time)) ** 2
                        for seam, _, weight in settings)
            finite_size = density_error(exact, line)
            for steps in repeat_counts:
                estimate = sum(weight * circuit_transition(length, seam, time, steps, order)
                               for seam, order, weight in settings)
                step_bias = density_error(estimate, exact)
                total_bias = density_error(estimate, line)
                uses_symmetric_order = settings[0][1] == symmetric
                uses_fresh_order = settings[0][1] == fresh
                rounds = 4 * steps + 1 if uses_symmetric_order else 3 * steps
                calls = ((length + 1) * steps + (length - 1) // 2
                         if uses_symmetric_order else length * steps)
                primitive_settings = len(settings)
                schedule_sequences = len(settings)
                expected_rounds = rounds
                expected_calls = calls
                if uses_fresh_order:
                    primitive_settings *= 2
                    schedule_sequences *= 2 ** steps
                    expected_rounds -= (steps - 1) / 2
                    expected_calls -= (steps - 1) * (1 + (length - 1) // 2) / 4
                print(f"{time},{length},{steps},{label},{primitive_settings},{schedule_sequences},"
                      f"{rounds},{calls},{expected_rounds},{expected_calls},"
                      f"{finite_size:.12g},{step_bias:.12g},{total_bias:.12g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--time", type=float, default=1.0)
    parser.add_argument("--lengths", type=int, nargs="+", default=[5, 7, 9])
    parser.add_argument("--steps", type=int, nargs="+", default=[16, 32, 64])
    args = parser.parse_args()
    if any(length < 5 or length % 2 == 0 for length in args.lengths):
        parser.error("lengths must be odd and at least five")
    if any(step <= 0 for step in args.steps):
        parser.error("repeat counts must be positive")
    run(args.time, args.lengths, args.steps)
