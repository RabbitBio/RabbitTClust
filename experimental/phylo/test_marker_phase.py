from collections import Counter
from pathlib import Path
import tempfile
import unittest

import numpy as np

from marker_phase import (aligned_phases, cds_coordinates, hmm_map,
                          matched_random_mask, unanimous_phases, validate_cds, select_phase12,
                          select_codon_columns)


class PhaseTests(unittest.TestCase):
    def test_coding_orientation_not_genomic_modulo(self):
        sequence = 'ATGGCTTAA'
        for location, coordinates in [('101..109', list(range(100,109))),
                                       ('complement(101..109)', list(range(108,99,-1)))]:
            header = f'x [location={location}] [gbkey=CDS]'
            self.assertEqual(validate_cds(header, sequence), coordinates)
            self.assertEqual(aligned_phases(sequence, sequence).tolist(), [1,2,3]*3)

    def test_join_complement_and_gap_mapping(self):
        self.assertEqual(cds_coordinates('complement(join(10..12,20..25))'),
                         [24,23,22,21,20,19,11,10,9])
        self.assertEqual(aligned_phases('A-TG---GCT.', 'ATGGCT').tolist(),
                         [1,0,2,3,0,0,0,1,2,3,0])

    def test_incomplete_ambiguous_and_wrong_provenance_rejected(self):
        for header, seq in [('x [location=<1..9] [gbkey=CDS]', 'ATGGCTTAA'),
                            ('x [location=1..9] [gbkey=CDS] [codon_start=2]', 'ATGGCTTAA'),
                            ('x [location=1..9] [gbkey=CDS] [partial=true]', 'ATGGCTTAA'),
                            ('x [location=1..9] [gbkey=CDS]', 'ATGGCTNAA'),
                            ('x [location=1..10] [gbkey=CDS]', 'ATGGCTTAA')]:
            with self.assertRaises(ValueError): validate_cds(header, seq)
        with self.assertRaises(ValueError): aligned_phases('ACGT', 'AGCT')
        with self.assertRaises(ValueError): cds_coordinates('join(1..6,4..9)')

    def test_strict_phase_consensus_and_low_support(self):
        phase, votes = unanimous_phases([[1,2,3,0,1], [1,3,3,0,0], [0,2,3,0,0]])
        self.assertEqual(phase.tolist(), [1,0,3,0,0])
        self.assertEqual(votes[1].tolist(), [0,2,1])

    def test_hmm_map_is_not_profile_index_modulo_three(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary)/'model.hmm'
            content = ('HMMER3/f\nLENG 3\nALPH DNA\nMAP yes\nHMM A C G T\n'
                       ' 1 0 0 0 0 1 A - - -\n 2 0 0 0 0 5 T - - -\n 3 0 0 0 0 9 G - - -\n//\n')
            path.write_text(content)
            self.assertEqual(hmm_map(path).tolist(), [0,4,8])
            path.write_text(content.replace('MAP yes', 'MAP no'))
            with self.assertRaises(ValueError): hmm_map(path)

    def test_random_control_exact_per_marker_missingness_and_count(self):
        phase = np.array([1,2,3,0,1,3,2,3,1,2,3,0])
        counts = np.array([9,9,9,9,8,8,7,7,6,6,6,6])
        markers = [dict(start=0,stop=6),dict(start=6,stop=12)]
        selected = matched_random_mask(phase, counts, markers, 42)
        np.testing.assert_array_equal(selected, matched_random_mask(phase, counts, markers, 42))
        self.assertFalse(selected[phase==0].any())
        for m in markers:
            region = np.arange(m['start'],m['stop'])
            target = region[np.isin(phase[region],[1,2])]
            random = region[selected[region]]
            self.assertEqual(Counter(counts[target]), Counter(counts[random]))

    def test_projection_preserves_constants_and_missing_bases(self):
        rows,mask=select_phase12(['ACGTAC','a-gt-c'],[1,2,3,0,2,3])
        self.assertEqual(rows,['ACA','A--'])
        self.assertEqual(mask.tolist(),[True,True,False,False,True,False])
        with self.assertRaises(ValueError): select_phase12(['--G'],[1,2,3])
        with self.assertRaises(ValueError): select_phase12(['ACG'],[1,2])

    def test_not3_keeps_unknown_columns_without_imputing_bases(self):
        rows=['ACGTAC','a-g?-c'];phase=[1,2,3,0,2,3]
        selected,mask=select_codon_columns(rows,phase,'not3')
        self.assertEqual(selected,['ACTA','A-?-'])
        self.assertEqual(mask.tolist(),[True,True,False,True,True,False])
        strict,_=select_phase12(rows,phase)
        self.assertEqual(strict,['ACA','A--'])
        self.assertEqual(select_codon_columns(['--G'],[3,3,0],'not3')[0],['G'])
        with self.assertRaises(ValueError): select_codon_columns(['ACG'],[1,2,3],'all')
        with self.assertRaises(ValueError): select_codon_columns(['---'],[1,2,0],'not3')

    def test_unknown_retention_is_disjoint_union_of_unchanged_columns(self):
        phase=np.array([1,2,3,0,1,0,2,3])
        source='AC-TGNA-'
        strict,oldmask=select_phase12([source],phase)
        new,newmask=select_codon_columns([source],phase,'not3')
        np.testing.assert_array_equal(newmask,oldmask|(phase==0))
        self.assertFalse((oldmask&(phase==0)).any())
        self.assertEqual(''.join(c for c,p in zip(new[0],phase[newmask]) if p!=0),strict[0])


if __name__ == '__main__': unittest.main()
