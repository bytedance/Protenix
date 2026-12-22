import types
import unittest
from unittest.mock import patch

import numpy as np
import torch

from protenix.data.constraint import constraint_featurizer as constraint


class Tokens:
    def __init__(self):
        self.tokens = [types.SimpleNamespace(atom_indices=[0]), types.SimpleNamespace(atom_indices=[1])]

    def __len__(self):
        return len(self.tokens)


class EmptyFeaturizer:
    def __init__(self, **kwargs):
        pass

    def generate_spec_constraint(self, *args, **kwargs):
        return torch.zeros((2, 2, 2)), set()


class EmptySubstructure(EmptyFeaturizer):
    def generate_spec_constraint(self, *args, **kwargs):
        return torch.zeros((2, 2, 4))


class TestAtomContactChannels(unittest.TestCase):
    def test_json_matches_training_channel_order(self):
        tokens, atoms = Tokens(), [object(), object()]
        pair = {"contact_type": "atom_contact", "id1": [0, 0, 0, "A"], "id2": [1, 0, 0, "B"], "min_distance": 0.0, "max_distance": 8.0}

        def atom_mask(atom_array, entity_id, copy_id, position, atom_name):
            return np.array([entity_id == 0, entity_id == 1])

        def expand(token_array, atom_array, pairs, atom_to_token, full_atom_array):
            return token_array, atom_array, pairs, {}, full_atom_array

        with patch.object(constraint.ConstraintFeatureGenerator, "_canonicalize_contact_format", side_effect=lambda sequences, p: p), \
             patch.object(constraint.ConstraintFeatureGenerator, "expand_tokens", side_effect=expand), \
             patch.object(constraint.ConstraintFeatureGenerator, "_log_constraint_feature"), \
             patch.object(constraint.ContactAtomFeaturizer, "_get_base_info"), \
             patch.object(constraint, "get_atom_mask_by_name", side_effect=atom_mask), \
             patch.object(constraint, "ContactFeaturizer", EmptyFeaturizer), \
             patch.object(constraint, "PocketFeaturizer", EmptyFeaturizer), \
             patch.object(constraint, "SubStructureFeaturizer", EmptySubstructure):
            result, _, _ = constraint.ConstraintFeatureGenerator.generate_from_json(tokens, atoms, [], {"contact": [pair]})

        # Training emits (min, max), which this atom featurizer maps into [max, min].
        featurizer = constraint.ContactAtomFeaturizer(token_array=tokens, atom_array=types.SimpleNamespace(asym_id_int=[0, 1], is_ligand=[0, 0], is_protein=[1, 1]))
        training, _ = featurizer.generate_spec_constraint([(0, 1, 0.0, 8.0)], "continuous", (2, 2, 2))
        torch.testing.assert_close(result["contact_atom"], training)
