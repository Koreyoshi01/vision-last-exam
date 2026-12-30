"""Monochromatic sky survey with unresolved optical path biases and line wavelength."""

import numpy as np


def survey(stars, seed=790285):
    B = np.array([[8.81, 2.27, -3.1], [-2.24, 9.21, 2.57], [2.63, -2.76, 10.93]])
    D = np.vstack((B, B[0] + B[1], B[1] + B[2], B[2] + B[0]))
    gen = np.random.default_rng(seed)
    bias = gen.uniform(-0.5, 0.5, 6)
    bias[0] = abs(bias[0])
    frequency = gen.uniform(0.96, 1.04)
    strain = gen.uniform(-0.00054, 0.00054, (3, 3))
    strain = np.tril(strain) + np.tril(strain, -1).T
    strain -= np.eye(3) * np.trace(strain) / 3
    dilation = frequency * np.eye(3) + strain
    values = np.cos(2 * np.pi * (D @ dilation @ stars.T + bias[:, None]))
    return np.stack([gen.permutation(row) for row in gen.permutation(values)])
