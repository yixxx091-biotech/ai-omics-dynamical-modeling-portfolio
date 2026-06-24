from __future__ import annotations

import sys
import unittest
from pathlib import Path

import torch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from constraints import derivative_loss, semigroup_loss
from model import LazyFormerODECapsule, ModelConfig, signed_log_score
from synthetic import coupled_system


class CapsuleTests(unittest.TestCase):
    def setUp(self) -> None:
        torch.manual_seed(17)
        self.config = ModelConfig(
            features=6,
            hidden=12,
            refine_steps=2,
            max_time=16,
        )
        self.model = LazyFormerODECapsule(self.config)
        self.mask = torch.tensor([1, 1, 0, 1, 1, 0], dtype=torch.float32)

    def test_signed_log_is_finite_and_sign_preserving(self) -> None:
        values = torch.tensor([-1e8, -2.0, 0.0, 3.0, float("inf")])
        scores = signed_log_score(values)
        self.assertTrue(torch.isfinite(scores).all())
        self.assertLess(scores[0], 0)
        self.assertGreater(scores[3], 0)

    def test_forward_shape_mask_and_backward(self) -> None:
        values = torch.randn(4, 6, requires_grad=True)
        output = self.model(
            values,
            self.mask,
            time_index=torch.tensor([0, 1, 2, 3]),
            step_scale=0.5,
        )
        self.assertEqual(output.shape, values.shape)
        torch.testing.assert_close(output[:, self.mask == 0], torch.zeros(4, 2))
        output.square().mean().backward()
        self.assertIsNotNone(values.grad)

    def test_rollout_is_deterministic_for_fixed_model(self) -> None:
        initial = torch.randn(2, 6)
        first = self.model.rollout(initial, self.mask, 4, step_scale=0.5)
        second = self.model.rollout(initial, self.mask, 4, step_scale=0.5)
        torch.testing.assert_close(first, second)

    def test_derivative_loss_is_zero_for_identical_trajectories(self) -> None:
        trajectory = torch.randn(3, 5, 6)
        loss = derivative_loss(trajectory, trajectory, self.mask)
        torch.testing.assert_close(loss, torch.tensor(0.0))

    def test_semigroup_loss_is_finite(self) -> None:
        state = torch.randn(3, 6)
        loss = semigroup_loss(
            self.model,
            state,
            self.mask,
            torch.tensor([0, 1, 2]),
            subdivisions=2,
        )
        self.assertTrue(torch.isfinite(loss))
        self.assertGreaterEqual(float(loss.detach()), 0.0)

    def test_synthetic_generator_is_reproducible(self) -> None:
        first = coupled_system(samples=3, steps=4, features=6, seed=9)
        second = coupled_system(samples=3, steps=4, features=6, seed=9)
        self.assertEqual(first.shape, (3, 4, 6))
        self.assertTrue((first == second).all())


if __name__ == "__main__":
    unittest.main()
