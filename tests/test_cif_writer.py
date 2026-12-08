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

import os
import tempfile
import unittest
from unittest.mock import patch

import biotite.structure as struc
import numpy as np
from biotite.structure.io import pdbx

from protenix.data.utils import CIFWriter


def _make_atom(
    coord,
    chain_id: str,
    label_asym_id: str,
    label_entity_id: str,
    res_id: int,
    res_name: str,
    atom_name: str,
    element: str,
    hetero: bool,
) -> struc.Atom:
    return struc.Atom(
        coord=coord,
        chain_id=chain_id,
        res_id=res_id,
        res_name=res_name,
        atom_name=atom_name,
        element=element,
        hetero=hetero,
        label_asym_id=label_asym_id,
        label_entity_id=label_entity_id,
    )


def _build_complex_atom_array(with_bonds: bool = False) -> struc.AtomArray:
    """Build a synthetic complex with polymer, single ligand, 2 branched glycan copies, and water."""
    atoms = [
        # Entity 1: polymer chain A (2 residues)
        _make_atom([0.0, 0.0, 0.0], "A", "A", "1", 1, "ASN", "N", "N", False),
        _make_atom([1.4, 0.0, 0.0], "A", "A", "1", 1, "ASN", "CA", "C", False),
        _make_atom([2.0, 1.2, 0.0], "A", "A", "1", 1, "ASN", "ND2", "N", False),
        _make_atom([3.0, 0.0, 0.0], "A", "A", "1", 2, "GLY", "N", "N", False),
        _make_atom([4.4, 0.0, 0.0], "A", "A", "1", 2, "GLY", "CA", "C", False),
        # Entity 2: branched glycan copy 1 (chain B, 3 residues: NAG-NAG-BMA with auth res_id 101..103)
        _make_atom([2.0, 2.6, 0.0], "B", "B", "2", 101, "NAG", "C1", "C", True),
        _make_atom([2.8, 3.4, 0.0], "B", "B", "2", 101, "NAG", "O4", "O", True),
        _make_atom([3.6, 4.2, 0.0], "B", "B", "2", 102, "NAG", "C1", "C", True),
        _make_atom([4.4, 5.0, 0.0], "B", "B", "2", 102, "NAG", "O4", "O", True),
        _make_atom([5.2, 5.8, 0.0], "B", "B", "2", 103, "BMA", "C1", "C", True),
        # Entity 2: branched glycan copy 2 (chain C, 3 residues: NAG-NAG-BMA with auth res_id 1..3)
        _make_atom([12.0, 2.6, 0.0], "C", "C", "2", 1, "NAG", "C1", "C", True),
        _make_atom([12.8, 3.4, 0.0], "C", "C", "2", 1, "NAG", "O4", "O", True),
        _make_atom([13.6, 4.2, 0.0], "C", "C", "2", 2, "NAG", "C1", "C", True),
        _make_atom([14.4, 5.0, 0.0], "C", "C", "2", 2, "NAG", "O4", "O", True),
        _make_atom([15.2, 5.8, 0.0], "C", "C", "2", 3, "BMA", "C1", "C", True),
        # Entity 3: single-component non-polymer ligand (chain D, 1 residue: ATP)
        _make_atom([20.0, 0.0, 0.0], "D", "D", "3", 1, "ATP", "PG", "P", True),
        _make_atom([21.5, 0.0, 0.0], "D", "D", "3", 1, "ATP", "O1G", "O", True),
        # Entity 4: solvent/water chain (chain E, 2 HOH residues)
        _make_atom([30.0, 0.0, 0.0], "E", "E", "4", 1, "HOH", "O", "O", True),
        _make_atom([33.0, 0.0, 0.0], "E", "E", "4", 2, "HOH", "O", "O", True),
    ]
    arr = struc.array(atoms)
    bonds = struc.BondList(len(arr))
    if with_bonds:
        # Polymer-glycan covalent link (ASN ND2 [2] - NAG C1 [5])
        bonds.add_bond(2, 5, struc.BondType.SINGLE)
        # Glycan-glycan links (NAG O4 [6] - NAG C1 [7], NAG O4 [8] - BMA C1 [9])
        bonds.add_bond(6, 7, struc.BondType.SINGLE)
        bonds.add_bond(8, 9, struc.BondType.SINGLE)
    arr.bonds = bonds
    return arr


class TestCIFWriterBranchedEntities(unittest.TestCase):
    def test_save_to_cif_emits_branched_metadata_and_normalized_label_seq_id(self):
        arr = _build_complex_atom_array(with_bonds=True)
        entity_poly_type = {"1": "polypeptide(L)"}

        with tempfile.TemporaryDirectory() as tmpdir:
            out_path = os.path.join(tmpdir, "test_complex.cif")
            with patch("protenix.data.utils.biotite_load_ccd_cif", return_value={}):
                writer = CIFWriter(atom_array=arr, entity_poly_type=entity_poly_type)
                writer.save_to_cif(out_path, entry_id="test_complex", include_bonds=False)

            cif = pdbx.CIFFile.read(out_path)
            block = cif.block

            # 1. _entity.type must distinguish polymer, branched, non-polymer, and water
            entity = block["entity"]
            entity_map = dict(
                zip(entity["id"].as_array(str), entity["type"].as_array(str))
            )
            self.assertEqual(
                entity_map,
                {
                    "1": "polymer",
                    "2": "branched",
                    "3": "non-polymer",
                    "4": "water",
                },
            )

            # 2. _pdbx_entity_branch / _pdbx_entity_branch_list / _pdbx_branch_scheme
            self.assertIn("pdbx_entity_branch", block)
            self.assertIn("pdbx_entity_branch_list", block)
            self.assertIn("pdbx_branch_scheme", block)

            eb = block["pdbx_entity_branch"]
            self.assertEqual(eb["entity_id"].as_array(str).tolist(), ["2"])
            self.assertEqual(eb["type"].as_array(str).tolist(), ["oligosaccharide"])

            ebl = block["pdbx_entity_branch_list"]
            self.assertEqual(ebl["entity_id"].as_array(str).tolist(), ["2", "2", "2"])
            self.assertEqual(ebl["num"].as_array(str).tolist(), ["1", "2", "3"])
            self.assertEqual(ebl["comp_id"].as_array(str).tolist(), ["NAG", "NAG", "BMA"])

            bs = block["pdbx_branch_scheme"]
            self.assertEqual(
                bs["asym_id"].as_array(str).tolist(),
                ["B", "B", "B", "C", "C", "C"],
            )
            self.assertEqual(
                bs["num"].as_array(str).tolist(),
                ["1", "2", "3", "1", "2", "3"],
            )
            self.assertEqual(
                bs["auth_seq_num"].as_array(str).tolist(),
                ["101", "102", "103", "1", "2", "3"],
            )

            # 3. _atom_site.label_seq_id must be integer for polymer and '.' for non-polymeric entities
            atom_site = block["atom_site"]
            eids = atom_site["label_entity_id"].as_array(str)
            label_seqs = atom_site["label_seq_id"].as_array(str)
            auth_seqs = atom_site["auth_seq_id"].as_array(str)

            self.assertEqual(label_seqs[eids == "1"].tolist(), ["1", "1", "1", "2", "2"])
            self.assertTrue(np.all(label_seqs[eids != "1"] == "."))
            # Author sequence numbers must remain preserved for branched entities
            self.assertEqual(
                auth_seqs[eids == "2"].tolist(),
                ["101", "101", "102", "102", "103", "1", "1", "2", "2", "3"],
            )

            # 4. _struct_conn partner label_seq_id must be '.' for non-polymeric chains
            #    while preserving author sequence identifiers for multi-residue branched bonds
            struct_conn = block.get("struct_conn")
            self.assertIsNotNone(struct_conn)
            for ptnr in ("ptnr1", "ptnr2"):
                asyms = struct_conn[f"{ptnr}_label_asym_id"].as_array(str)
                seqs = struct_conn[f"{ptnr}_label_seq_id"].as_array(str)
                auth_seqs_conn = struct_conn[f"{ptnr}_auth_seq_id"].as_array(str)
                self.assertTrue(np.all(seqs[asyms == "B"] == "."))
                self.assertTrue(np.all(seqs[asyms == "A"] == "1"))
                self.assertTrue(
                    set(auth_seqs_conn[asyms == "B"].tolist()).issubset({"101", "102", "103"})
                )

            # 5. Round-trip via Biotite preserves atom count and coordinates
            rt = pdbx.get_structure(cif, model=1)
            self.assertEqual(len(rt), len(arr))
            self.assertTrue(np.allclose(rt.coord, arr.coord, atol=1e-3))

    def test_single_residue_nonpolymer_has_no_branch_categories(self):
        atoms = [
            _make_atom([0.0, 0.0, 0.0], "A", "A", "1", 1, "ALA", "CA", "C", False),
            _make_atom([5.0, 0.0, 0.0], "B", "B", "2", 1, "ZN", "ZN", "ZN", True),
        ]
        arr = struc.array(atoms)
        arr.bonds = struc.BondList(len(arr))

        with tempfile.TemporaryDirectory() as tmpdir:
            out_path = os.path.join(tmpdir, "single_lig.cif")
            with patch("protenix.data.utils.biotite_load_ccd_cif", return_value={}):
                CIFWriter(arr, {"1": "polypeptide(L)"}).save_to_cif(
                    out_path, entry_id="single_lig"
                )
            block = pdbx.CIFFile.read(out_path).block
            entity = block["entity"]
            self.assertEqual(
                dict(zip(entity["id"].as_array(str), entity["type"].as_array(str))),
                {"1": "polymer", "2": "non-polymer"},
            )
            self.assertNotIn("pdbx_entity_branch", block)
            self.assertNotIn("pdbx_entity_branch_list", block)
            self.assertNotIn("pdbx_branch_scheme", block)

    def test_branched_only_structure_with_empty_entity_poly_type(self):
        atoms = [
            _make_atom([0.0, 0.0, 0.0], "A", "A", "1", 1, "GCS", "C1", "C", True),
            _make_atom([2.0, 0.0, 0.0], "A", "A", "1", 2, "GCS", "C1", "C", True),
        ]
        arr = struc.array(atoms)
        arr.bonds = struc.BondList(len(arr))

        cif_str = CIFWriter.to_mmcif_string(
            atom_array=arr, entity_poly_type={}, entry_id="glycan_only"
        )
        block = pdbx.CIFFile.read(
            __import__("io").StringIO(cif_str)
        ).block
        self.assertEqual(block["entity"]["type"].as_array(str).tolist(), ["branched"])
        self.assertIn("pdbx_branch_scheme", block)
        self.assertEqual(
            block["atom_site"]["label_seq_id"].as_array(str).tolist(), [".", "."]
        )


if __name__ == "__main__":
    unittest.main()
