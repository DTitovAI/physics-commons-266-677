"""Explicit density-matrix checks for the shield-channel loss theorem."""

import json
import numpy as np


def entropy(matrix):
    assert np.allclose(matrix, matrix.conj().T) and np.isclose(np.trace(matrix), 1)
    eigenvalues = np.linalg.eigvalsh(matrix)
    assert eigenvalues[0] > -2e-12
    positive = eigenvalues[eigenvalues > 1e-14]
    return float(-positive @ np.log2(positive))


def on_last(matrix, kraus):
    """Apply a channel to the last tensor factor, preserving all preceding factors."""
    dimension = kraus[0].shape[1]
    prefix = matrix.shape[0] // dimension
    blocks = matrix.reshape(prefix, dimension, prefix, dimension)
    output = sum(np.einsum("ui,aibj,vj->aubv", op, blocks, op.conj()) for op in kraus)
    size = prefix * kraus[0].shape[0]
    return output.reshape(size, size)


def capacity_at(omega, kraus):
    assert np.allclose(sum(k.conj().T @ k for k in kraus), np.eye(len(omega)))
    environment = np.array([[np.trace(x @ omega @ y.conj().T) for y in kraus]
                            for x in kraus])
    return entropy(omega) + entropy(environment) - entropy(on_last(omega, kraus))


def phase_witness(omega):
    """Build the global state in tensor order B, A, R, a."""
    d = len(omega)
    labels = d**2
    values, vectors = np.linalg.eigh(omega)
    reference = np.eye(d)
    psi = sum(np.sqrt(max(v, 0)) * np.kron(reference[j], vectors[:, j])
              for j, v in enumerate(values))
    state = np.zeros((labels**2 * d**2,) * 2, dtype=complex)
    for j in range(labels):
        shift, phase = divmod(j, d)
        u = np.roll(reference, shift, axis=0) @ np.diag(np.exp(2j*np.pi*phase*np.arange(d)/d))
        phases = np.exp(2j*np.pi*j*np.arange(labels)/labels) / np.sqrt(labels)
        phi = np.diag(phases).reshape(-1)
        vector = np.kron(phi, np.kron(u, reference) @ psi)
        state += np.outer(vector, vector.conj()) / labels
    return state


def reverse_hash(matrix, bob):
    alice = matrix.shape[0] // bob
    return entropy(np.trace(matrix.reshape(bob, alice, bob, alice), axis1=0, axis2=2)) - entropy(matrix)


def evaluate(omega, kraus):
    rho = phase_witness(omega)
    labels = len(omega)**2
    before = reverse_hash(rho, labels)
    after = reverse_hash(on_last(rho, kraus), labels)
    cap = capacity_at(omega, kraus)
    assert abs(before - after - cap) < 2e-11
    return dict(before=round(before, 10), after=round(after, 10), loss=round(cap, 10))


def verify_mixed_examples(kraus):
    """Independent tests on mixed, generally nonextremal one-sided register states."""
    rng = np.random.default_rng(266)
    slack = []
    # A two-value copied label, a two-dimensional reference and a qubit shield.
    copy = np.zeros((16, 8))
    for i in range(2):
        copy[(2*i+i)*4:(2*i+i+1)*4, i*4:(i+1)*4] = np.eye(4)
    for _ in range(12):
        m = rng.normal(size=(8, 4)) + 1j*rng.normal(size=(8, 4))
        m = m @ m.conj().T
        m /= np.trace(m)
        omega = np.trace(m.reshape(4, 2, 4, 2), axis1=0, axis2=2)
        state = copy @ m @ copy.T
        loss = reverse_hash(state, 2) - reverse_hash(on_last(state, kraus), 2)
        slack.append(capacity_at(omega, kraus) - loss)
    assert min(slack) >= -2e-12
    return round(min(slack), 10)


if __name__ == "__main__":
    identity = np.eye(2)
    x = np.array([[0, 1], [1, 0]])
    z = np.diag([1, -1])
    y = 1j*x@z
    noise = [.61, .21, .13, .05]
    pauli = [np.sqrt(p)*op for p, op in zip(noise, (identity, x, y, z))]
    gamma = .31
    amplitude = [np.diag([1, np.sqrt(1-gamma)]), np.array([[0, np.sqrt(gamma)], [0, 0]])]
    trace = [np.array([[1, 0]]), np.array([[0, 1]])]
    mixed = identity / 2
    omega = np.array([[.62, .13+.08j], [.13-.08j, .38]])
    erasure = [np.sqrt(.63)*np.vstack([identity, np.zeros((1, 2))])]
    for row in identity:
        erasure.append(np.sqrt(.37)*np.vstack([np.zeros((2, 2)), row]))
    output = {
        "identity": evaluate(mixed, [identity]),
        "discard_qubit": evaluate(mixed, trace),
        "erasure_0.37": evaluate(mixed, erasure),
        "qubit_pauli": evaluate(mixed, pauli),
        "amplitude_damping_nonuniform_input": evaluate(omega, amplitude),
        "minimum_slack_twelve_random_mixed_states": verify_mixed_examples(amplitude),
    }
    assert output["discard_qubit"]["loss"] == 2
    assert output["erasure_0.37"]["loss"] == .74
    assert np.isclose(output["qubit_pauli"]["loss"], entropy(np.diag(noise)))
    print(json.dumps(output, indent=2))
