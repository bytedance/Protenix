import unittest

import torch

from protenix.tfg.potentials import _angle_value_and_grad


class TestAngleGradient(unittest.TestCase):
    def test_manual_gradient_matches_stabilized_angle(self):
        cases = [
            [[1e-4, 0, 0], [0, 0, 0], [0, 1e-4, 0]],
            [[1.3, 0.1, 0.2], [0.2, -0.2, 0.1], [-0.4, 0.8, 0.3]],
            [[1, 0, 0], [0, 0, 0], [2, 0, 0]],
            [[1, 0, 0], [0, 0, 0], [-2, 0, 0]],
            [[0, 0, 0], [0, 0, 0], [1, 0, 0]],
        ]
        coords = torch.tensor(cases, dtype=torch.float64, requires_grad=True)
        index = torch.tensor([[0], [1], [2]])
        value, manual = _angle_value_and_grad(coords, index, need_grad=True)
        (expected,) = torch.autograd.grad(value.sum(), coords)
        torch.testing.assert_close(manual.squeeze(-2), expected)
        no_grad_value, no_grad = _angle_value_and_grad(coords, index, need_grad=False)
        torch.testing.assert_close(no_grad_value, value)
        self.assertIsNone(no_grad)
