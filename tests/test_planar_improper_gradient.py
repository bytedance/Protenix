import unittest

import torch

from protenix.tfg.potentials import _planar_improper_value_and_grad


class TestPlanarImproperGradient(unittest.TestCase):
    def test_excluded_and_valid_gradients(self):
        coords = torch.tensor(
            [
                [[1, 0, 0], [0, 1, 0], [0, 0, 0], [1, 1, 0.7]],
                [[0, 0, 0], [0, 1, 0], [0, 0, 0], [1, 1, 0.7]],
                [[1, 0, 0], [2, 0, 0], [0, 0, 0], [1, 1, 0.7]],
                [[1, 0, 0], [0, 1, 0], [0, 0, 0], [0, 0, 1]],
            ],
            dtype=torch.float64,
            requires_grad=True,
        )
        index = torch.tensor([[0], [1], [2], [3]])
        energy, manual = _planar_improper_value_and_grad(coords, index, True)
        (automatic,) = torch.autograd.grad(energy.sum(), coords)
        self.assertTrue(torch.isfinite(automatic).all())
        self.assertTrue(torch.isfinite(manual).all())
        torch.testing.assert_close(manual.squeeze(-2), automatic, rtol=1e-8, atol=1e-8)
        torch.testing.assert_close(energy[1:3], torch.zeros_like(energy[1:3]))

        # Central differences independently check the ordinary nondegenerate case.
        base = coords.detach()[0:1]
        finite_difference = torch.zeros_like(base)
        step = 1e-6
        for atom in range(4):
            for axis in range(3):
                delta = torch.zeros_like(base)
                delta[0, atom, axis] = step
                plus, _ = _planar_improper_value_and_grad(base + delta, index, False)
                minus, _ = _planar_improper_value_and_grad(base - delta, index, False)
                finite_difference[0, atom, axis] = (plus - minus) / (2 * step)
        torch.testing.assert_close(manual[0].squeeze(-2), finite_difference[0], rtol=1e-5, atol=1e-7)
