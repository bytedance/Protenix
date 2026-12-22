# Copyright 2024 ByteDance and/or its affiliates.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#      http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

import unittest

import numpy as np
import torch
from biotite.structure import AtomArray

from protenix.data.constraint.constraint_featurizer import ConstraintFeatureGenerator
from protenix.data.tokenizer import Token, TokenArray

LOGGER_NAME = "protenix.data.constraint.constraint_featurizer"

BINDER = {"entity": 2, "copy": 1}
RESOLVED_RESIDUE = {"entity": 1, "copy": 1, "position": 2}
UNRESOLVED_RESIDUE = {"entity": 1, "copy": 1, "position": 99}
MAX_DISTANCE = 6.0
TOKEN_CONTACT = {
    "entity1": 1,
    "copy1": 1,
    "position1": 1,
    "entity2": 2,
    "copy2": 1,
    "position2": 1,
    "max_distance": 8,
}


def make_inputs() -> tuple[TokenArray, AtomArray]:
    """
    Build a protein chain (entity 1) with three residues of two atoms each,
    and a ligand chain (entity 2) with two atoms.

    Tokens 0-2 are the protein residues. Tokens 3-4 are the ligand atoms.
    """
    atom_array = AtomArray(8)
    atom_array.chain_id = np.array(["A"] * 6 + ["B"] * 2)
    atom_array.res_id = np.array([1, 1, 2, 2, 3, 3, 1, 1])
    atom_array.res_name = np.array(["ALA"] * 6 + ["LIG"] * 2)
    atom_array.atom_name = np.array(["N", "CA"] * 3 + ["C1", "C2"])
    atom_array.set_annotation("label_entity_id", np.array(["1"] * 6 + ["2"] * 2))
    atom_array.set_annotation("copy_id", np.ones(8, dtype=int))
    atom_array.set_annotation("asym_id_int", np.array([0] * 6 + [1] * 2))
    atom_array.set_annotation("is_protein", np.array([True] * 6 + [False] * 2))
    atom_array.set_annotation("is_ligand", np.array([False] * 6 + [True] * 2))

    tokens = []
    for atom_indices, centre_atom_index in [
        ([0, 1], 1),
        ([2, 3], 3),
        ([4, 5], 5),
        ([6], 6),
        ([7], 7),
    ]:
        token = Token(0)
        token.atom_indices = atom_indices
        token.centre_atom_index = centre_atom_index
        tokens.append(token)
    return TokenArray(tokens), atom_array


def generate_pocket_feature(constraint_param: dict) -> torch.Tensor:
    token_array, atom_array = make_inputs()
    feature_dict, _, _ = ConstraintFeatureGenerator.generate_from_json(
        token_array=token_array,
        atom_array=atom_array,
        sequences=[],
        constraint_param=constraint_param,
    )
    return feature_dict["pocket"]


class TestPocketConstraintFromJson(unittest.TestCase):
    def setUp(self):
        self.pocket = {
            "binder_chain": dict(BINDER),
            "contact_residues": [dict(RESOLVED_RESIDUE), dict(UNRESOLVED_RESIDUE)],
            "max_distance": MAX_DISTANCE,
        }
        # Only the resolved residue (token 1) gets a constraint to the two
        # binder tokens (tokens 3 and 4).
        self.expected = torch.zeros(5, 5, 1)
        self.expected[3:5, 1, 0] = MAX_DISTANCE

    def test_unresolved_pocket_residue_without_contact(self):
        with self.assertLogs(LOGGER_NAME, level="INFO") as logs:
            pocket_feature = generate_pocket_feature({"pocket": self.pocket})

        self.assertTrue(torch.equal(pocket_feature, self.expected))
        message = f"Pocket residue 1 not found: {UNRESOLVED_RESIDUE}"
        self.assertTrue(any(message in line for line in logs.output), logs.output)

    def test_unresolved_pocket_residue_with_contact(self):
        with self.assertLogs(LOGGER_NAME, level="INFO") as logs:
            pocket_feature = generate_pocket_feature(
                {"contact": [dict(TOKEN_CONTACT)], "pocket": self.pocket}
            )

        self.assertTrue(torch.equal(pocket_feature, self.expected))
        message = f"Pocket residue 1 not found: {UNRESOLVED_RESIDUE}"
        self.assertTrue(any(message in line for line in logs.output), logs.output)

    def test_unresolved_binder_chain(self):
        binder = {"entity": 3, "copy": 1}
        self.pocket["binder_chain"] = binder
        with self.assertLogs(LOGGER_NAME, level="INFO") as logs:
            pocket_feature = generate_pocket_feature({"pocket": self.pocket})

        self.assertTrue(torch.equal(pocket_feature, torch.zeros(5, 5, 1)))
        message = f"Binder does not exist: {binder}"
        self.assertTrue(any(message in line for line in logs.output), logs.output)


if __name__ == "__main__":
    unittest.main()
