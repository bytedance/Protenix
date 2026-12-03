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

import json
import tempfile
import unittest
from types import SimpleNamespace

import numpy as np
from biotite.structure import AtomArray

from protenix.data.msa.msa_featurizer import InferenceMSAFeaturizer
from protenix.data.template.template_featurizer import InferenceTemplateFeaturizer


def _make_atom_array(chain_lengths: list[tuple[str, int]]) -> AtomArray:
    """Build a minimal AtomArray with one centre atom per residue/ion."""
    total = sum(n for _, n in chain_lengths)
    arr = AtomArray(total)
    chain_ids = []
    res_ids = []
    asym_ids = []
    for asym_idx, (cid, length) in enumerate(chain_lengths):
        chain_ids.extend([cid] * length)
        res_ids.extend(range(1, length + 1))
        asym_ids.extend([asym_idx] * length)
    arr.chain_id = np.array(chain_ids)
    arr.res_id = np.array(res_ids, dtype=int)
    arr.set_annotation("asym_id_int", np.array(asym_ids, dtype=int))
    arr.set_annotation("centre_atom_mask", np.ones(total, dtype=int))
    return arr


class TestInferenceIonFeatures(unittest.TestCase):
    UNPAIRED_A3M = ">query\nACDEF\n>homolog\nGCDEY\n"

    def test_msa_ion_after_protein(self):
        """Ion following a protein gets UNK (20), not the protein's C-terminus."""
        arr = _make_atom_array([("A", 5), ("B", 1), ("C", 1)])
        bio = [
            {
                "proteinChain": {
                    "sequence": "ACDEF",
                    "count": 1,
                    "unpairedMsa": self.UNPAIRED_A3M,
                }
            },
            {"ion": {"ion": "MG", "count": 2}},
        ]
        msa = InferenceMSAFeaturizer.make_msa_feature(bio, arr)
        # Residue IDs: A=0, C=4, D=3, E=6, F=13, G=7, Y=18, X(UNK)=20
        self.assertEqual(msa["msa"][0].tolist(), [0, 4, 3, 6, 13, 20, 20])
        self.assertEqual(msa["msa"][-1].tolist(), [7, 4, 3, 6, 18, 20, 20])
        self.assertAlmostEqual(float(msa["profile"][-1, 20]), 1.0)
        self.assertAlmostEqual(float(msa["profile"][-2, 20]), 1.0)

    def test_msa_ion_before_protein(self):
        """Ion preceding a protein must not shift asym_id mapping for the protein."""
        arr = _make_atom_array([("A", 1), ("B", 5)])
        bio = [
            {"ion": {"ion": "ZN", "count": 1}},
            {
                "proteinChain": {
                    "sequence": "ACDEF",
                    "count": 1,
                    "unpairedMsa": self.UNPAIRED_A3M,
                }
            },
        ]
        msa = InferenceMSAFeaturizer.make_msa_feature(bio, arr)
        self.assertEqual(msa["msa"][0].tolist(), [20, 0, 4, 3, 6, 13])
        self.assertEqual(msa["msa"][-1].tolist(), [20, 7, 4, 3, 6, 18])
        self.assertAlmostEqual(float(msa["profile"][0, 20]), 1.0)

    def test_template_handles_ion_before_and_after_protein(self):
        """Template featurizer must map ions to gap (31) with empty atom mask."""
        stub_hit = {
            "template_aatype": np.array([0, 4, 3, 6, 13], dtype=np.int32),
            "template_all_atom_masks": np.ones((5, 37), dtype=np.float64),
            "template_all_atom_positions": np.zeros((5, 37, 3), dtype=np.float64),
            "template_domain_names": b"1abc_A",
            "template_release_date": b"2020-01-01",
            "template_sequence": b"ACDEF",
        }
        stub_featurizer = SimpleNamespace(
            parse_json_templates=lambda _json, _seq: SimpleNamespace(
                features=[stub_hit]
            )
        )

        with tempfile.NamedTemporaryFile("w", suffix=".json") as f:
            json.dump([], f)
            f.flush()

            arr_first = _make_atom_array([("A", 1), ("B", 5)])
            bio_first = [
                {"ion": {"ion": "ZN", "count": 1}},
                {
                    "proteinChain": {
                        "sequence": "ACDEF",
                        "count": 1,
                        "templatesPath": f.name,
                    }
                },
            ]
            tmpl_first = InferenceTemplateFeaturizer.make_template_feature(
                bio_first,
                arr_first,
                use_template=True,
                online_template_featurizer=stub_featurizer,
            )
            self.assertEqual(
                tmpl_first["template_aatype"][0].tolist(), [31, 0, 4, 3, 6, 13]
            )
            self.assertFalse(bool(tmpl_first["template_atom_mask"][0, 0].any()))

            arr_last = _make_atom_array([("A", 5), ("B", 1)])
            bio_last = [
                {
                    "proteinChain": {
                        "sequence": "ACDEF",
                        "count": 1,
                        "templatesPath": f.name,
                    }
                },
                {"ion": {"ion": "ZN", "count": 1}},
            ]
            tmpl_last = InferenceTemplateFeaturizer.make_template_feature(
                bio_last,
                arr_last,
                use_template=True,
                online_template_featurizer=stub_featurizer,
            )
            self.assertEqual(
                tmpl_last["template_aatype"][0].tolist(), [0, 4, 3, 6, 13, 31]
            )
            self.assertFalse(bool(tmpl_last["template_atom_mask"][0, -1].any()))

    def test_ion_only_input_does_not_crash(self):
        """Ion-only input must match ligand-only MSA and template features."""
        arr = _make_atom_array([("A", 1)])
        bio_ion = [{"ion": {"ion": "ZN", "count": 1}}]
        bio_lig = [{"ligand": {"ligand": "CCD_ZN", "count": 1}}]

        msa = InferenceMSAFeaturizer.make_msa_feature(bio_ion, arr)
        msa_ref = InferenceMSAFeaturizer.make_msa_feature(bio_lig, arr)
        self.assertEqual(msa["msa"].tolist(), msa_ref["msa"].tolist())
        self.assertTrue(bool((msa["msa"] == 20).all()))

        tmpl = InferenceTemplateFeaturizer.make_template_feature(
            bio_ion, arr, use_template=False
        )
        tmpl_ref = InferenceTemplateFeaturizer.make_template_feature(
            bio_lig, arr, use_template=False
        )
        self.assertEqual(tmpl["template_aatype"].shape, (4, 1))
        self.assertEqual(
            tmpl["template_aatype"].tolist(), tmpl_ref["template_aatype"].tolist()
        )
        self.assertFalse(bool(tmpl["template_atom_mask"].any()))


if __name__ == "__main__":
    unittest.main()
