"""Numerical checks of PC-349 on a correlated two-qubit model. Requires NumPy."""

import numpy as np


I = np.eye(2)
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
BETA = 0.73
TOL = 3e-11


def check_close(label, actual, expected):
    err = np.max(np.abs(np.asarray(actual) - expected))
    if not np.isfinite(err) or err > TOL:
        raise AssertionError(f"{label}: error {err}")
    return err


def spectral_function(h, function):
    energies, basis = np.linalg.eigh(h)
    return (basis * function(energies)) @ basis.conj().T


def evolution(h, duration):
    return spectral_function(h, lambda energy: np.exp(-1j * duration * energy))


def measure(h):
    """Spectral values and complete eigenspace projectors, including degeneracies."""
    energies, basis = np.linalg.eigh(h)
    result = []
    for group in np.split(np.arange(len(energies)), np.where(np.diff(energies) > 1e-10)[0] + 1):
        block = basis[:, group]
        result.append((energies[group].mean(), block @ block.conj().T))
    return result


def partial_trace_r(operator):
    return np.trace(operator.reshape(2, 2, 2, 2), axis1=1, axis2=3)


def gibbs(h):
    boltzmann = spectral_function(h, lambda energy: np.exp(-BETA * energy))
    partition = np.trace(boltzmann).real
    return boltzmann / partition, partition


def propagated(unitary, state):
    return unitary @ state @ unitary.conj().T


def dephase_by_waiting(h, state):
    # For this known finite model an equal mixture of waits 0 and pi/gap
    # annihilates that gap. Composing over all positive gaps exactly pinches.
    energies = [energy for energy, _ in measure(h)]
    for k, energy in enumerate(energies):
        for lower in energies[:k]:
            unitary = evolution(h, np.pi / (energy - lower))
            state = (state + propagated(unitary, state)) / 2
    return state


def model():
    # Coordinates are dimensionless, hbar = 1. S is the first tensor factor.
    generator = (0.41 * np.kron(X, X) + 0.53 * np.kron(Y, Z)
                 + 0.24 * np.kron(I, X) + 0.32 * np.kron(X, I))
    basis = evolution(generator, 1.0)
    initial = propagated(basis, np.diag([-1.0, -1.0, 0.75, 2.0]))
    final_drive = 0.85 * Y + 0.32 * Z
    drive = [(0.23, np.zeros((2, 2))), (0.42, 0.9 * X - 0.11 * Z),
             (0.37, final_drive)]
    unitary = np.eye(4, dtype=complex)
    for duration, local in drive:
        unitary = evolution(initial + np.kron(local, I), duration) @ unitary
    return initial, drive, unitary


def local_instrument(difference):
    rate = np.linalg.norm(difference, ord=2)
    if rate == 0:
        return rate, np.zeros((16, 16))
    direction = difference / rate
    plus = (I + direction) / 2
    minus = (I - direction) / 2
    remainder = (I - direction @ direction) / 2
    zero = spectral_function(remainder, lambda x: np.sqrt(np.maximum(x, 0)))
    check_close("instrument completeness", plus @ plus + minus @ minus + zero @ zero, I)
    k_plus, k_minus = np.kron(plus, I), np.kron(minus, I)
    # e^Lambda cancels the no-event attenuation. The remaining generator
    # uses the two signed instrument maps. A zero outcome has score zero.
    jump = -1j * np.kron(k_plus.conj(), k_plus) + 1j * np.kron(k_minus.conj(), k_minus)
    return rate, jump


def branch_control(schedule, t):
    for duration, local in schedule:
        t -= duration
        if t < 0:
            return local
    raise AssertionError("branch time outside schedule")


def protocol_map(initial, drive, u):
    """Build the mean local-instrument map from the midpoint and signed jumps."""
    # Left branch waits first, right branch waits last.
    left = [(u, np.zeros((2, 2)))] + drive
    right = drive + [(u, drive[-1][1])]
    ends = np.unique(np.round(np.r_[0, np.cumsum([t for t, _ in left]),
                                     np.cumsum([t for t, _ in right])], 12))
    full_identity = np.eye(4)
    output = np.eye(16, dtype=complex)
    for t0, t1 in zip(ends[:-1], ends[1:]):
        left_drive = branch_control(left, (t0 + t1) / 2)
        right_drive = branch_control(right, (t0 + t1) / 2)
        middle = initial + np.kron((left_drive + right_drive) / 2, I)
        rate, jump = local_instrument(left_drive - right_drive)
        generator = (-1j * (np.kron(full_identity, middle) - np.kron(middle.T, full_identity))
                     + rate * jump)
        check_close("Hermitian i times generator", 1j * generator, (1j * generator).conj().T)
        output = evolution(1j * generator, t1 - t0) @ output
    return output


def joint_weights(initial_levels, final_levels, rho, unitary, initial_tags, final_tags):
    shape = (len(initial_levels), len(final_levels), len(initial_tags), len(final_tags))
    weights = np.zeros(shape)
    work = np.zeros(shape[:2])
    tpm = np.zeros_like(work)
    disturbed = np.zeros_like(work)
    for n, (en, pn) in enumerate(initial_levels):
        sector = pn @ rho @ pn
        locally_measured = sum(q @ sector @ q for q in initial_tags)
        for m, (em, pm) in enumerate(final_levels):
            work[n, m] = em - en
            tpm[n, m] = np.trace(pm @ propagated(unitary, sector)).real
            disturbed[n, m] = np.trace(pm @ propagated(unitary, locally_measured)).real
            for a, qa in enumerate(initial_tags):
                # Apply the square-root instrument of the compressed effect.
                root = spectral_function(pn @ qa @ pn, lambda x: np.sqrt(np.maximum(x, 0)))
                tagged_state = propagated(root, rho)
                for b, qb in enumerate(final_tags):
                    weights[n, m, a, b] = np.trace(pm @ qb @ pm @ propagated(unitary, tagged_state)).real
    return weights, work, tpm, disturbed


def check_cyclic_benchmark():
    beta = 0.8
    coupling = np.kron(X, Z)
    endpoint = np.kron(Z, I) + coupling
    levels = measure(endpoint)
    unitary = evolution(coupling, np.pi / 2)
    check_close("benchmark pi pulse", unitary, -1j * coupling)
    boltzmann = spectral_function(endpoint, lambda e: np.exp(-beta * e))
    rho = boltzmann / np.trace(boltzmann)
    # Z_R=2 since H_R=0. Calculate the local HMF and its compressed
    # observable independently before comparing to the analytic affine law.
    hmf = spectral_function(partial_trace_r(boltzmann) / 2, lambda x: -np.log(x) / beta)
    sharp = dephase_by_waiting(endpoint, np.kron(hmf, I))
    polarization = np.tanh(beta * np.sqrt(2))
    eta = np.arctanh(polarization / np.sqrt(2)) / beta
    check_close("benchmark pinned HMF", sharp, np.trace(hmf) / 2 * np.eye(4) + eta * endpoint / 2)
    tags = [np.kron(q, I) for _, q in measure(hmf)]
    _, work, tpm, _ = joint_weights(levels, levels, rho, unitary, tags, tags)
    probabilities = [tpm[1, 0], np.trace(tpm), tpm[0, 1]]
    check_close("work peaks", [work[1, 0], work[0, 1]], [-2 * np.sqrt(2), 2 * np.sqrt(2)])
    check_close("work peak probabilities", probabilities,
                [(1 - polarization) / 4, 0.5, (1 + polarization) / 4])
    sharp_levels = measure(sharp)
    for (value, projector), (energy, shell) in zip(sharp_levels, levels):
        check_close("sharp benchmark projectors", projector, shell)
        check_close("sharp benchmark values", value, np.trace(hmf) / 2 + eta * energy / 2)
    sharp_values = np.array([value for value, _ in sharp_levels])
    check_close("sharp internal energy change", sharp_values[None, :] - sharp_values[:, None],
                eta * work / 2)
    idle, _, _, _ = joint_weights(levels, levels, rho, np.eye(4), tags, tags)
    mismatch = idle[:, :, 0, 1].sum() + idle[:, :, 1, 0].sum()
    check_close("idle compressed-tag disagreement", mismatch, 0.25)
    # For U=I, sharp joint TPM admits only transitions within the same
    # energy shell and both W and the sharp internal-energy change vanish.
    sharp_heat = sharp_values[None, :] - sharp_values[:, None] - work
    idle_work_weights = idle.sum(axis=(2, 3))
    check_close("idle sharp heat", np.sum(np.abs(sharp_heat) * idle_work_weights), 0.0)
    print("Cyclic benchmark work probabilities (down, zero, up) "
          + ", ".join(f"{p:.8f}" for p in probabilities))
    print(f"Sharp internal-energy change / nonzero work {eta / 2:.8f}; "
          f"idle tag disagreement {mismatch:.8f}, idle sharp heat zero")


def main():
    initial, drive, unitary = model()
    final = initial + np.kron(drive[-1][1], I)
    rho, zi = gibbs(initial)
    final_gibbs, zf = gibbs(final)
    initial_levels, final_levels = measure(initial), measure(final)
    rho_s = partial_trace_r(rho)
    rho_final_s = partial_trace_r(final_gibbs)
    initial_spectrum, final_spectrum = measure(rho_s), measure(rho_final_s)
    initial_tags = [np.kron(q, I) for _, q in initial_spectrum]
    final_tags = [np.kron(q, I) for _, q in final_spectrum]
    ranks = [round(np.trace(p).real) for _, p in initial_levels]
    if ranks != [2, 1, 1] or len(initial_tags) != 2 or len(final_tags) != 2:
        raise AssertionError("example must have a degenerate energy and nondegenerate local tags")
    comm_i = np.linalg.norm(initial @ initial_tags[0] - initial_tags[0] @ initial)
    comm_f = np.linalg.norm(final @ final_tags[0] - final_tags[0] @ final)
    ground = initial_levels[0][1]
    compressed = ground @ initial_tags[0] @ ground
    nonscalar = np.linalg.norm(compressed - np.trace(compressed) * ground / 2)
    if min(comm_i, comm_f, nonscalar) < 0.01:
        raise AssertionError("example lacks noncommuting tags or structure within a degenerate sector")
    print(f"Global initial energy multiplicities {ranks}; endpoint commutator norms {comm_i:.6f}, {comm_f:.6f}")
    print(f"Tag deviation from scalar on the rank-two initial sector {nonscalar:.6f}")

    weights, work, tpm, disturbed = joint_weights(initial_levels, final_levels, rho, unitary,
                                                  initial_tags, final_tags)
    if np.min(weights) < -TOL:
        raise AssertionError("negative tagged probability")
    check_close("normalization", weights.sum(), 1)
    margin_error = check_close("TPM marginal", weights.sum(axis=(2, 3)), tpm)
    # Work gaps are distinct in this model, so this is TV for the actual work law.
    if len(np.unique(np.round(work, 9))) != work.size:
        raise AssertionError("repeated work gap; aggregate the distribution before computing TV")
    tv = np.sum(np.abs(tpm - disturbed)) / 2
    if tv < 0.01:
        raise AssertionError("the example must show work disturbance due to the sharp local measurement")
    print(f"Tagged law {weights.size} weights, minimum {weights.min():.8f}, TPM marginal error {margin_error:.2e}")
    print(f"Work-law total variation after unread initial sharp local measurement {tv:.8f}")

    fourier_error = 0.0
    for u in [0.0, 0.13, 0.59, 1.31]:
        cross_map = protocol_map(initial, drive, u)
        direct = np.einsum("nm,nmab->ab", np.exp(1j * u * work), weights)
        for a, qa in enumerate(initial_tags):
            # Two signed local filters implement the Jordan insertion.
            plus, minus = (np.eye(4) + qa) / 2, (np.eye(4) - qa) / 2
            signed = propagated(plus, rho) - propagated(minus, rho)
            start = dephase_by_waiting(initial, signed)
            tagged = (cross_map @ start.ravel(order="F")).reshape((4, 4), order="F")
            tagged = dephase_by_waiting(final, tagged)
            for b, qb in enumerate(final_tags):
                err = check_close("tagged Fourier component", np.trace(qb @ tagged), direct[a, b])
                fourier_error = max(fourier_error, err)
    print(f"All 16 tagged Fourier comparisons passed, maximum absolute error {fourier_error:.2e}")

    weighted_final = np.zeros((2, 2), dtype=complex)
    for probe in [I, X, Y, Z]:
        # A binary tomographic probe can be measured after final global-energy
        # dephasing. The real signal is the difference of its two outcome weights.
        signal = 0.0
        for n, (_, pn) in enumerate(initial_levels):
            evolved = propagated(unitary, pn @ rho @ pn)
            for m, (_, pm) in enumerate(final_levels):
                signal += (np.exp(-BETA * work[n, m]) *
                           np.trace(np.kron(probe, I) @ pm @ evolved @ pm).real)
        weighted_final += signal * probe / 2
    partition_ratio = np.trace(weighted_final).real
    check_close("Jarzynski partition ratio", partition_ratio, zf / zi)
    matrix_error = check_close("matrix Jarzynski", weighted_final, (zf / zi) * rho_final_s)
    inferred_gibbs = weighted_final / partition_ratio
    check_close("inferred final reduced equilibrium state", inferred_gibbs, rho_final_s)
    free_energy = -np.log(partition_ratio) / BETA
    # H* has an endpoint-independent scalar ambiguity if Z_R is unknown.
    # Choosing the same Z_R convention for both leaves cross-endpoint gaps invariant.
    true_i = -np.log([prob for prob, _ in initial_spectrum]) / BETA - np.log(zi) / BETA
    true_f = -np.log([prob for prob, _ in final_spectrum]) / BETA - np.log(zf) / BETA
    delta = (free_energy + (np.log(np.linalg.eigvalsh(rho_s))[:, None]
                            - np.log(np.linalg.eigvalsh(inferred_gibbs))[None, :]) / BETA)
    check_close("inferred HMF differences", delta, true_f[None, :] - true_i[:, None])
    heat = delta[None, None, :, :] - work[:, :, None, None]
    mean_heat = np.sum(heat * weights)
    evolved = propagated(unitary, rho)
    final_after_readout = partial_trace_r(dephase_by_waiting(final, evolved))
    final_populations = np.array([np.trace(q @ final_after_readout).real
                                  for _, q in final_spectrum])
    initial_populations = np.array([p for p, _ in initial_spectrum])
    check_close("initial tag marginal", weights.sum(axis=(0, 1, 3)), initial_populations)
    check_close("final tag marginal", weights.sum(axis=(0, 1, 2)), final_populations)
    mean_work = np.trace(final @ evolved - initial @ rho).real
    expected_mean_heat = final_populations @ true_f - initial_populations @ true_i - mean_work
    check_close("mean heat for the stated endpoint convention", mean_heat, expected_mean_heat)
    print(f"Matrix Jarzynski error {matrix_error:.2e}, inferred Zf/Zi {partition_ratio:.8f}")
    print(f"Tagged mean heat into S {mean_heat:.8f}")
    check_cyclic_benchmark()
    print("PASS")


if __name__ == "__main__":
    main()
