import math
import unittest

import torch
import torch.nn.functional as F

from protenix.tfg.potentials import VinaStericPotential


class TestVinaMixedPrecision(unittest.TestCase):
    def test_float32_radii_are_not_narrowed_for_bfloat16_coordinates(self):
        feats = {
            "asym_id": torch.tensor([0, 1]),
            "atom_to_token_idx": torch.tensor([0, 0, 1, 1]),
            "ref_element": F.one_hot(torch.tensor([7, 7, 7, 7]), 128),
        }
        coords = torch.tensor(
            [[0, 0, 0], [20, 0, 0], [3.09375, 0, 0], [-20, 0, 0]],
            dtype=torch.bfloat16,
            requires_grad=True,
        )
        potential = VinaStericPotential()
        _, eq = potential._get_collision_candidates(feats)
        self.assertEqual(eq.dtype, torch.float32)
        self.assertGreater(eq[0].item(), 3.09375)
        energy, manual = potential.energy_and_grad(coords, feats, {"buffer": 0.0})
        reference_diff = 3.09375 - eq[0].item()
        g1 = -0.0356 * math.exp(-((reference_diff / 0.5) ** 2))
        g2 = -0.00516 * math.exp(-(((reference_diff - 3.0) / 2.0) ** 2))
        expected_energy = g1 + g2 + 0.840 * reference_diff**2
        expected_d = -4.0 * g1 * (reference_diff / 0.5) - 0.5 * g2 * (reference_diff - 3.0) + 1.680 * reference_diff
        self.assertAlmostEqual(energy.item(), expected_energy, places=7)
        self.assertAlmostEqual(manual[0, 0].item(), -expected_d, places=6)
        self.assertEqual(energy.dtype, torch.float32)
        self.assertEqual(manual.dtype, torch.float32)
        (autograd,) = torch.autograd.grad(potential.energy(coords, feats, {"buffer": 0.0}), coords)
        torch.testing.assert_close(manual, autograd.float(), rtol=1e-2, atol=1e-5)

        far_coords = coords.detach().clone()
        far_coords[2, 0] = 8
        empty_energy, empty_grad = potential.energy_and_grad(far_coords, feats, {"buffer": 0.0})
        self.assertEqual(empty_energy.dtype, torch.float32)
        self.assertEqual(empty_grad.dtype, torch.float32)
        self.assertEqual(empty_energy.item(), 0)
        self.assertEqual(empty_grad.count_nonzero().item(), 0)
