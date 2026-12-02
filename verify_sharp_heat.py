"""Verify the sharp, energy-pinched internal-energy convention. Requires NumPy."""

import numpy as np


IDENTITY = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
BETA = 0.83


def spectral_blocks(operator):
    """Return one isometry per distinct numerical eigenvalue."""
    values, vectors = np.linalg.eigh(operator)
    cuts = 1 + np.flatnonzero(np.diff(values) > 1e-10)
    return [(float(values[group].mean()), vectors[:, group])
            for group in np.split(np.arange(len(values)), cuts)]


def matrix_function(operator, function):
    values, vectors = np.linalg.eigh(operator)
    return (vectors * function(values)) @ vectors.conj().T


def evolution(hamiltonian, time):
    return matrix_function(hamiltonian, lambda energy: np.exp(-1j * energy * time))


def example():
    # Two qubits with an exchange interaction, a level crossing at the
    # initial setting, and a drive acting exclusively on the first qubit.
    angle = 0.59
    vectors = np.eye(4)
    vectors[1:3, 1:3] = [[np.cos(angle), -np.sin(angle)],
                          [np.sin(angle), np.cos(angle)]]
    initial = (vectors * np.array([0, 0, 2, 4])) @ vectors.T
    middle = initial + np.kron(0.61 * Y - 0.29 * Z, IDENTITY)
    final = initial + np.kron(0.77 * X + 0.13 * Z, IDENTITY)
    drive = evolution(final, 0.27) @ evolution(middle, 0.91)
    return initial, final, drive


def endpoint(hamiltonian):
    gibbs = matrix_function(hamiltonian, lambda energy: np.exp(-BETA * energy))
    # H_R = 0, so Z_R = 2. Operators are ordered system then reservoir.
    reduced = np.trace(gibbs.reshape(2, 2, 2, 2), axis1=1, axis2=3)
    local_energy = matrix_function(reduced / 2, lambda eigen: -np.log(eigen) / BETA)
    lifted = np.kron(local_energy, IDENTITY)
    energy_blocks = spectral_blocks(hamiltonian)
    joint = []
    for energy, basis in energy_blocks:
        compressed = basis.conj().T @ lifted @ basis
        for internal_energy, vectors in spectral_blocks(compressed):
            subspace = basis @ vectors
            joint.append((energy, internal_energy, subspace @ subspace.conj().T))
    return gibbs / np.trace(gibbs), np.trace(gibbs).real, lifted, energy_blocks, joint


def joint_law(first, last, drive, partition):
    work = np.empty((len(first), len(last)))
    heat = np.empty_like(work)
    probability = np.empty_like(work)
    for n, (initial_energy, initial_internal, initial_projector) in enumerate(first):
        state = drive @ initial_projector @ drive.conj().T
        for m, (final_energy, final_internal, final_projector) in enumerate(last):
            work[n, m] = final_energy - initial_energy
            heat[n, m] = final_internal - initial_internal - work[n, m]
            weight = np.exp(-BETA * initial_energy) / partition
            probability[n, m] = weight * np.trace(final_projector @ state).real
    return work, heat, probability


def hold_average(operator, energy_blocks, duration):
    """Mean of forward free evolution of the input operator, for t uniform on [0,T]."""
    out = np.zeros_like(operator, dtype=complex)
    for left_energy, left in energy_blocks:
        for right_energy, right in energy_blocks:
            gap = left_energy - right_energy
            if gap == 0:
                factor = 1
            elif duration is None:
                continue
            else:
                half_phase = duration * gap / 2
                factor = np.exp(-1j * half_phase) * np.sinc(half_phase / np.pi)
            block = left.conj().T @ operator @ right
            out += factor * left @ block @ right.conj().T
    return out


def jordan_series(state, internal, blocks, frequency, duration):
    # The signed local operation is the Jordan product with the *unpinched*
    # internal observable. Each insertion has a fresh independent waiting time.
    term = hold_average(state, blocks, duration)
    total = term.copy()
    for order in range(1, 37):
        insertion = (internal @ term + term @ internal) / 2
        term = (1j * frequency / order) * hold_average(insertion, blocks, duration)
        total += term
    bound = abs(frequency) * np.linalg.norm(internal, 2)
    assert bound < 3  # omitted tail <= exp(3) 3^37 / 37! < 1e-24
    return total


def reconstructed_characteristic(initial_h, final_h, initial, final, drive, u, v, duration):
    rho, _, first_internal, first_blocks, _ = initial
    _, _, last_internal, last_blocks, _ = final
    tagged = jordan_series(rho, first_internal, first_blocks, -v, duration)
    # e^{i(u W + v Q)} uses (u-v) for the total-work factor.
    cross = (drive @ evolution(initial_h, u - v) @ tagged
             @ drive.conj().T @ evolution(final_h, v - u))
    final_series = jordan_series(cross, last_internal, last_blocks, v, duration)
    return np.trace(final_series)


def noisy_effect_idle_probability(endpoint_data):
    _, partition, lifted, blocks, _ = endpoint_data
    local = spectral_blocks(lifted)
    probability = 0.0
    for energy, basis in blocks:
        for a, (_, left) in enumerate(local):
            first = basis.conj().T @ left @ left.conj().T @ basis
            for b, (_, right) in enumerate(local):
                if a != b:
                    last = basis.conj().T @ right @ right.conj().T @ basis
                    probability += np.exp(-BETA * energy) / partition * np.trace(last @ first).real
    return probability


def main():
    initial_h, final_h, drive = example()
    initial = endpoint(initial_h)
    final = endpoint(final_h)
    first_states, last_states = initial[4], final[4]
    assert [basis.shape[1] for _, basis in initial[3]] == [2, 1, 1]
    assert len({round(k, 7) for energy, k, _ in first_states if abs(energy) < 1e-9}) == 2
    assert np.linalg.norm(initial_h @ initial[2] - initial[2] @ initial_h) > 0.1
    work, heat, forward = joint_law(first_states, last_states, drive, initial[1])
    reverse_work, reverse_heat, reverse = joint_law(last_states, first_states, drive.conj().T, final[1])
    for probabilities in (forward, reverse):
        assert probabilities.min() >= -1e-14
        np.testing.assert_allclose(probabilities.sum(), 1, atol=1e-13)
    np.testing.assert_allclose(work, -reverse_work.T, atol=1e-13)
    np.testing.assert_allclose(heat, -reverse_heat.T, atol=1e-13)
    free_energy = -np.log(final[1] / initial[1]) / BETA
    crooks = np.max(np.abs(forward - reverse.T * np.exp(BETA * (work - free_energy))))
    assert crooks < 1e-13
    # Independent work marginal from the original full energy blocks (unrefined TPM).
    work_error = 0.0
    for ei, vi in initial[3]:
        for ef, vf in final[3]:
            expected = np.exp(-BETA * ei) / initial[1] * np.linalg.norm(vf.conj().T @ drive @ vi) ** 2
            n = [j for j, (en, _, _) in enumerate(first_states) if abs(en - ei) < 1e-10]
            m = [j for j, (en, _, _) in enumerate(last_states) if abs(en - ef) < 1e-10]
            work_error = max(work_error, abs(forward[np.ix_(n, m)].sum() - expected))
    assert work_error < 1e-13
    print("Initial energy multiplicities 2, 1, 1. Its degenerate block splits into two sharp internal energies.")
    print(f"Sharp law normalization {forward.sum():.12f}, work-marginal error {work_error:.2e}.")
    print(f"Detailed forward/reverse Crooks error, all {forward.size} endpoint pairs: {crooks:.2e}.")
    exact_errors = []
    finite_errors = []
    for h0, h1, a, b, unitary, w, q, prob in (
        (initial_h, final_h, initial, final, drive, work, heat, forward),
        (final_h, initial_h, final, initial, drive.conj().T, reverse_work, reverse_heat, reverse),
    ):
        for u, v in [(0.23, -0.61), (-0.81, 0.47), (0.0, 0.68), (0.42, 0.0)]:
            expected = np.sum(prob * np.exp(1j * (u * w + v * q)))
            for duration, errors in ((None, exact_errors), (1e6, finite_errors)):
                inferred = reconstructed_characteristic(h0, h1, a, b, unitary, u, v, duration)
                errors.append(abs(inferred - expected))
    assert max(exact_errors) < 1e-12
    assert max(finite_errors) < 1e-5
    print(f"Forward/reverse bivariate Fourier check at 8 points. Infinite-hold error {max(exact_errors):.2e}.")
    print(f"Uniform finite holds on [0, 1e6], maximum characteristic-function error {max(finite_errors):.2e}.")
    idle_w, idle_q, idle = joint_law(first_states, first_states, np.eye(4), initial[1])
    false_heat = idle[(np.abs(idle_q) > 1e-9) | (np.abs(idle_w) > 1e-9)].sum()
    assert abs(false_heat) < 1e-13
    noisy = noisy_effect_idle_probability(initial)
    assert 0.01 < noisy < 1
    print(f"Zero-duration idle, nonzero heat probability: sharp {abs(false_heat):.2e}, noisy compressed effects {noisy:.8f}.")
    print("PASS")


if __name__ == "__main__":
    main()
