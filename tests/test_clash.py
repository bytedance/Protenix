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

import torch

from protenix.metrics.clash import Clash
from protenix.model.sample_confidence import calculate_clash


class TestAF3Clash(unittest.TestCase):
    def test_calculate_clash_forwards_af3_threshold(self):
        """calculate_clash must forward threshold to Clash(af3_clash_threshold=...)."""
        # Two 2-atom polymer chains separated by 1.5 A (> default 1.1 A, < 2.0 A).
        coords_1_5 = torch.tensor(
            [[[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [1.5, 0.0, 0.0], [11.5, 0.0, 0.0]]],
            dtype=torch.float32,
        )
        asym_id = torch.tensor([0, 0, 1, 1], dtype=torch.long)
        atom_to_token_idx = torch.tensor([0, 1, 2, 3], dtype=torch.long)
        is_polymer = torch.ones(4, dtype=torch.long)

        # At threshold=2.0 A, both atom pairs clash (relative_clash = 2/2 = 1.0 > 0.5).
        has_clash = calculate_clash(
            coords_1_5, asym_id, atom_to_token_idx, is_polymer, threshold=2.0
        )
        self.assertEqual(has_clash.tolist(), [True])

        # Reverse direction: pairs at 0.8 A (< default 1.1 A) with stricter threshold=0.5 A.
        coords_0_8 = torch.tensor(
            [[[0.0, 0.0, 0.0], [10.0, 0.0, 0.0], [0.8, 0.0, 0.0], [10.8, 0.0, 0.0]]],
            dtype=torch.float32,
        )
        has_clash_strict = calculate_clash(
            coords_0_8, asym_id, atom_to_token_idx, is_polymer, threshold=0.5
        )
        self.assertEqual(has_clash_strict.tolist(), [False])

    def test_af3_clash_details_preserves_counts_and_ratios(self):
        """af3_clash_details must store float counts and ratios, not booleans."""
        # Two 4-atom polymer chains with 2 clashing pairs at 0.5 A (< 1.1 A):
        # total_clash = 2.0, relative_clash = 2 / 4 = 0.5.
        coords = torch.tensor(
            [
                [
                    [0.0, 0.0, 0.0],
                    [10.0, 0.0, 0.0],
                    [20.0, 0.0, 0.0],
                    [30.0, 0.0, 0.0],
                    [0.5, 0.0, 0.0],
                    [10.5, 0.0, 0.0],
                    [50.0, 0.0, 0.0],
                    [60.0, 0.0, 0.0],
                ]
            ],
            dtype=torch.float32,
        )
        asym_id = torch.tensor([0, 0, 0, 0, 1, 1, 1, 1], dtype=torch.long)
        atom_to_token_idx = torch.arange(8, dtype=torch.long)
        zeros = torch.zeros(8, dtype=torch.long)
        ones = torch.ones(8, dtype=torch.long)

        clash = Clash(
            af3_clash_threshold=1.1,
            compute_af3_clash=True,
            compute_vdw_clash=False,
        )
        out = clash(coords, asym_id, atom_to_token_idx, zeros, ones, zeros, zeros)
        details = out["details"]["af3_clash"]

        self.assertEqual(details.dtype, torch.float32)
        self.assertTrue(torch.allclose(details[0, 0, 1], torch.tensor([2.0, 0.5])))
        self.assertTrue(torch.allclose(details[0, 1, 0], torch.tensor([2.0, 0.5])))
        self.assertFalse(bool(out["summary"]["af3_clash"][0, 0, 1]))


if __name__ == "__main__":
    unittest.main()
