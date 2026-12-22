import unittest

import torch

from protenix.model.sample_confidence import calculate_chain_based_ptm


class TestChainPartnerMean(unittest.TestCase):
    def test_partner_is_counted_once_independent_of_frames(self):
        asym_id = torch.tensor([0, 0, 1, 1, 2, 2])
        has_frame = torch.tensor([True, True, True, True, False, False])
        pae_prob = torch.zeros((1, 6, 6, 2), dtype=torch.float64)
        pair_probs = {(0, 1): 0.1, (0, 2): 0.9, (1, 2): 0.3}
        for i in range(6):
            for j in range(6):
                pair = tuple(sorted((int(asym_id[i]), int(asym_id[j]))))
                prob = pair_probs.get(pair, 0.5)
                pae_prob[0, i, j] = torch.tensor([prob, 1 - prob])
        pae_prob.requires_grad_()
        result = calculate_chain_based_ptm(
            pae_prob, has_frame, asym_id, torch.zeros(6, dtype=torch.bool), 0.0, 10.0, 2
        )
        scores = result["chain_pair_iptm"][0]
        self.assertFalse(torch.isclose(scores[0, 1], scores[0, 2]).item())
        expected = (scores[0, 1] + scores[0, 2]) / 2
        actual = result["chain_iptm"][0, 0]
        torch.testing.assert_close(actual, expected)
        (actual_grad,) = torch.autograd.grad(actual, pae_prob, retain_graph=True)
        (expected_grad,) = torch.autograd.grad(expected, pae_prob)
        torch.testing.assert_close(actual_grad, expected_grad)

        all_frames = calculate_chain_based_ptm(
            pae_prob, torch.ones(6, dtype=torch.bool), asym_id,
            torch.zeros(6, dtype=torch.bool), 0.0, 10.0, 2,
        )
        scores = all_frames["chain_pair_iptm"][0]
        torch.testing.assert_close(
            all_frames["chain_iptm"][0, 0], (scores[0, 1] + scores[0, 2]) / 2
        )
        no_frames = calculate_chain_based_ptm(
            pae_prob, torch.zeros(6, dtype=torch.bool), asym_id,
            torch.zeros(6, dtype=torch.bool), 0.0, 10.0, 2,
        )
        torch.testing.assert_close(no_frames["chain_iptm"], torch.zeros_like(no_frames["chain_iptm"]))
