import unittest

import numpy as np

from protenix.data.constants import PROTEIN_CHAIN
from protenix.data.msa.msa_utils import MSACore


class TestA3MInsertionGaps(unittest.TestCase):
    def test_insertion_gaps_do_not_count_as_inserted_residues(self):
        sequences = ["ADE", "AcDE", "Ac.DE", "A..c..DE"]
        msa, deletions = MSACore.sequences_to_array(sequences, PROTEIN_CHAIN)
        for row in range(1, len(sequences)):
            np.testing.assert_array_equal(msa[row], msa[0])
            np.testing.assert_array_equal(deletions[row], [0, 1, 0])
