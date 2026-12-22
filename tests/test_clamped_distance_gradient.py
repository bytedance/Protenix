import unittest

import torch

from protenix.tfg.potentials import _distance_value_and_grad


class TestClampedDistanceGradient(unittest.TestCase):
    def test_manual_gradient_matches_returned_clamped_distance(self):
        distances = (0.0, 5e-9, 1e-8, 2e-8, 1.0)
        coords = torch.tensor(
            [[[distance, 0, 0], [0, 0, 0]] for distance in distances],
            dtype=torch.float64,
            requires_grad=True,
        )
        index = torch.tensor([[0], [1]])
        value, manual = _distance_value_and_grad(coords, index, need_grad=True)
        (expected,) = torch.autograd.grad(value.sum(), coords)
        torch.testing.assert_close(manual.squeeze(-2), expected)
        no_grad_value, no_grad = _distance_value_and_grad(coords, index, need_grad=False)
        torch.testing.assert_close(no_grad_value, value)
        self.assertIsNone(no_grad)
