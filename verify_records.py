"""Simulate local measurement records for the cyclic two-qubit benchmark."""

import numpy as np


TRIALS = 131_072
SEED = 3492026
BETA = 0.8
U = 0.35
V = 0.45
TAU = np.pi / 2


def main():
    rng = np.random.default_rng(SEED)
    polarization = np.tanh(BETA * np.sqrt(2))
    eta = np.arctanh(polarization / np.sqrt(2)) / BETA
    endpoint_mean = abs(V) * eta
    indices = np.arange(TRIALS)
    # The reservoir Z label is conserved. Drawing a sector uniformly and an
    # energy eigenstate conditionally is an exact ensemble for the joint Gibbs state.
    bath = rng.choice([-1, 1], size=TRIALS)
    energy_sign = np.where(rng.random(TRIALS) < (1 - polarization) / 2, 1, -1)
    z = energy_sign / np.sqrt(2)
    bloch = np.column_stack([bath * z, np.zeros(TRIALS), z])
    weights = np.ones(TRIALS, dtype=complex)

    def evolve(rows, z_field, dt):
        # Rodrigues rotation for the exact Hamiltonian bath*X + z_field*Z.
        norm = np.hypot(1, z_field)
        axis = np.column_stack([bath[rows], np.zeros(len(rows)), np.full(len(rows), z_field)]) / norm
        vector = bloch[rows]
        angle = np.broadcast_to(2 * norm * dt, (len(rows),))[:, None]
        parallel = np.sum(axis * vector, axis=1, keepdims=True) * axis
        bloch[rows] = parallel + np.cos(angle) * (vector - parallel) + np.sin(angle) * np.cross(axis, vector)

    def read_z(rows, phase):
        # Physical Born probability and post-measurement state of the actual run.
        prob_plus = (1 + bloch[rows, 2]) / 2
        if np.any((prob_plus < -1e-12) | (prob_plus > 1 + 1e-12)):
            raise AssertionError("invalid physical measurement probability")
        sign = np.where(rng.random(len(rows)) < prob_plus, 1, -1)
        bloch[rows, :2] = 0
        bloch[rows, 2] = sign
        weights[rows] *= phase * sign

    def pinch(rows):
        # The sole gap is 2*sqrt(2). A 0 or pi/gap wait with equal probability
        # annihilates its Fourier coefficient exactly.
        waiting = rows[rng.random(len(rows)) < 0.5]
        evolve(waiting, 1.0, np.pi / (2 * np.sqrt(2)))

    def endpoint(initial):
        counts = rng.poisson(endpoint_mean, TRIALS)
        for k in range(counts.max()):
            rows = indices[counts > k]
            if initial:
                read_z(rows, -1j * np.sign(V))
                pinch(rows)
            else:
                pinch(rows)
                read_z(rows, 1j * np.sign(V))

    def middle_interval(difference_sign):
        # Unit Poisson rate. Sample every event time continuously. Advance each
        # surviving record from its previous event to its next event or the boundary.
        remaining = np.full(TRIALS, U)
        active = indices
        while len(active):
            to_event = rng.exponential(size=len(active))
            is_event = to_event < remaining[active]
            evolve(active, 0.5, np.minimum(to_event, remaining[active]))
            active = active[is_event]
            remaining[active] -= to_event[is_event]
            read_z(active, -1j * difference_sign)

    endpoint(initial=True)
    middle_interval(+1)
    evolve(indices, 0.0, TAU - U)
    middle_interval(-1)
    endpoint(initial=False)
    # Both endpoint scalars cancel for a cycle. The normalized endpoint
    # observable is Z. All signed projective outcomes have modulus one.
    bound_per_trial = np.exp(2 * U + 2 * endpoint_mean)
    estimate = bound_per_trial * np.mean(weights)
    phase = 2 * np.sqrt(2) * (U + V * eta / 2)
    analytic = 0.5 + (1 + polarization) * np.exp(1j * phase) / 4
    analytic += (1 - polarization) * np.exp(-1j * phase) / 4
    error = abs(estimate - analytic)
    rms_bound = bound_per_trial / np.sqrt(TRIALS)
    # For bounded real/imaginary parts, a union of Hoeffding bounds gives
    # P(|error| > 8 * rms_bound) <= 4 exp(-16).
    if not np.isfinite(error) or error > 8 * rms_bound:
        raise AssertionError(f"simulated characteristic outside sampling tolerance: {error}")
    print(f"Simulated local measurement records {TRIALS}, NumPy RNG seed {SEED}, u={U}, v={V}")
    print(f"Estimated joint characteristic {estimate.real:.8f} {estimate.imag:+.8f}i")
    print(f"Analytic joint characteristic  {analytic.real:.8f} {analytic.imag:+.8f}i")
    print(f"Absolute error {error:.8f}, RMS error bound {rms_bound:.8f}")
    print("PASS")


if __name__ == "__main__":
    main()
