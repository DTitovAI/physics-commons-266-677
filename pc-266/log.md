# Research log, 3 December 2026

Read the founding statement, the IQOQI open problem, the leakage paper, the premeasurement equality, the hashing and relative-entropy bounds and the entanglement-assisted capacity theorem.

Started with operator-valued maximally correlated blocks with a one-sided shield. Hashing and dephasing compute both operational rates exactly. Tracing one qubit can lose two bits when its partner and the erased system store one of four phase-correction flags. An entropy bound alone did not show sharpness for other local noise.

Used the complementary environment and conditional mutual information to bound arbitrary local channels for reverse-hashing-saturating inputs. Twirling the reference of a purification while encoding its Weyl index into orthogonal Fourier-phase Bell states attained the bound for each prescribed input marginal. Checked explicitly that the witness need not be an ordinary maximally correlated state.

Ran **python3 -B verify.py** with NumPy. The density-matrix computation covers a noiseless channel, complete discard, flagged erasure, Pauli noise and amplitude damping, followed by twelve mixed-state checks. See the saved output for all rates. The proof is analytic. The catalog routes this problem to expert review.
