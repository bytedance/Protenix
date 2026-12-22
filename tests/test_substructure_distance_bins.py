import types
import unittest
from unittest.mock import patch

import torch

from protenix.data.constraint.constraint_featurizer import SubStructureFeaturizer


class TestSubstructureDistanceBins(unittest.TestCase):
    def test_selected_close_pairs_use_first_bin(self):
        featurizer = object.__new__(SubStructureFeaturizer)
        featurizer.asymid = torch.zeros(4, dtype=torch.long)
        featurizer.pad_value = 0
        featurizer.token_array = types.SimpleNamespace(get_annotation=lambda name: [0, 1, 2, 3])
        featurizer.atom_array = types.SimpleNamespace(coord=[[0., 0, 0], [3, 0, 0], [8, 0, 0], [20, 0, 0]])
        featurizer.generator = None
        featurizer.distance_bins = torch.tensor([0, 4, 8, 16, torch.inf])
        selected = torch.tensor([True, True, True, False])

        with patch.object(featurizer, "_get_generation_basics"), \
             patch.object(featurizer, "get_valid_substructure_feature", return_value=torch.tensor([0])), \
             patch.object(featurizer, "_get_constraint_size", return_value=1), \
             patch.object(featurizer, "_sample_substructure", return_value=selected):
            feature, constrained = featurizer.generate(
                mol_type_pairs={}, feature_type="one_hot", size=1,
                ratios={}, coord_noise_scale=0,
            )

        self.assertEqual(constrained, {0, 1, 2})
        torch.testing.assert_close(feature[0, 1], torch.tensor([1., 0, 0, 0]))
        torch.testing.assert_close(feature[1, 2], torch.tensor([0., 1, 0, 0]))
        torch.testing.assert_close(feature[0, 3], torch.zeros(4))
