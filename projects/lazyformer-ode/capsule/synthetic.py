"""Deterministic synthetic coupled trajectories for the public demo."""

from __future__ import annotations

import numpy as np


def coupled_system(
    samples: int = 64,
    steps: int = 12,
    features: int = 8,
    seed: int = 17,
) -> np.ndarray:
    if min(samples, steps, features) <= 0:
        raise ValueError("samples, steps, and features must be positive")
    rng = np.random.default_rng(seed)
    trajectories = np.zeros((samples, steps, features), dtype=np.float32)
    trajectories[:, 0] = rng.normal(0.0, 0.7, size=(samples, features))

    interaction = rng.normal(0.0, 0.08, size=(features, features))
    interaction -= np.diag(np.diag(interaction))
    damping = np.linspace(0.08, 0.22, features, dtype=np.float32)
    intervention = np.zeros(features, dtype=np.float32)
    intervention[0] = 0.12
    if features > 3:
        intervention[3] = -0.08

    for time in range(steps - 1):
        state = trajectories[:, time]
        coupled = np.tanh(state) @ interaction
        periodic = 0.03 * np.sin((time + 1) / 2.0)
        derivative = -damping * state + coupled + intervention + periodic
        trajectories[:, time + 1] = state + derivative
    return trajectories
