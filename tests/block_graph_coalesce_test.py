"""Tiny path/CIGAR arithmetic fixtures, NOT simulated-genome stress tests."""
import gzip
import pathlib
import subprocess
import sys
import tempfile
import unittest

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]/'benchmark/233_block_graph'))
from external_benchmark import rc
from real_graph_compare import native
from verify_coalescing import verify

BINARY = sys.argv.pop(1)


def decode(reference, cigar, edits):
    import re
    r = e = 0; out = ''
    for n, op in re.findall(r'(\d+)([=XID])', cigar):
        n = int(n)
        if op == '=': out += reference[r:r+n]
        if op in 'XI': out += edits[e:e+n]; e += n
        if op != 'I': r += n
    assert r == len(reference) and e == len(edits)
    return out


class CoalescingChecks(unittest.TestCase):
    def run_case(self, sequences, paths, count, packed=False):
        with tempfile.TemporaryDirectory(prefix='block-coalesce-') as directory:
            root = pathlib.Path(directory); source = root/'source'; source.mkdir()
            cuts = [0]
            for s in sequences: cuts.append(cuts[-1]+len(s))
            with gzip.open(source/'blocks.fa.gz', 'wt') as f:
                for i, s in enumerate(sequences):
                    parent,lo,hi = (0,cuts[i],cuts[i+1]) if packed else (i,0,len(s))
                    f.write(f'>b{i} parent={parent} range={lo}:{hi}\n{s}\n')
            names = {}; metadata = ['contig\tgenome\tname\tlength\tfnv1a64']; occurrences = 0
            with gzip.open(source/'intervals.tsv.gz', 'wt') as f:
                for i, path in enumerate(paths):
                    original = ''
                    for b, strand, cigar, edits in path:
                        import re
                        first,last = b if isinstance(b,tuple) else (b,b)
                        self.assertTrue(packed or first == last)
                        reference = ''.join(sequences[first:last+1])
                        decoded = decode(reference, cigar, edits)
                        if strand == '-': decoded = rc(decoded)
                        start = len(original); original += decoded
                        parent,lo,hi = (0,cuts[first],cuts[last+1]) if packed else (first,0,len(reference))
                        f.write(f'{i}\t{start}\t{len(original)}\t{parent}\t{lo}\t{hi}\t{strand}\t{cigar}\t{edits or "."}\n')
                        used = set(); r = cuts[first]
                        for n,op in re.findall(r'(\d+)([=XID])',cigar):
                            n = int(n)
                            if op != 'D':
                                positions = [min(r,cuts[last+1]-1)] if op == 'I' else range(r,r+n)
                                import bisect
                                used.update(bisect.bisect_right(cuts,x)-1 for x in positions)
                            if op != 'I': r += n
                        occurrences += len(used)
                    h = 14695981039346656037
                    for c in original: h = ((h ^ ord(c))*1099511628211) % 2**64
                    metadata.append(f'{i}\t{i}\ts{i}\t{len(original)}\t{h}')
                    names[f's{i}'] = (len(original), '')
            (source/'contigs.tsv').write_text('\n'.join(metadata)+'\n')
            (source/'metrics.tsv').write_text(f'metric\tvalue\noccurrences\t{occurrences}\n')
            (source/'manifest.tsv').write_text('genome\tfile\n')
            (source/'format.tsv').write_text('key\tvalue\ninput_unit\trecord\n')
            before, _ = native(source, names)
            result = subprocess.run([BINARY, '--coalesce', str(source), '-o', str(root/'out'), '-t', '2'], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn('matching_reference\tactual-representative', (root/'out'/'format.tsv').read_text())
            after, stats = native(root/'out', names)
            self.assertEqual(stats['blocks'], count)
            verify(source, root/'out', before, after)
            result = subprocess.run([BINARY, '--coalesce', str(root/'out'), '-o', str(root/'again'), '-t', '2'], capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertIn('matching_reference\tactual-representative', (root/'again'/'format.tsv').read_text())
            again, second = native(root/'again', names)
            self.assertEqual(second['blocks'], count)
            verify(root/'out', root/'again', after, again)

    def test_forward_reverse_and_edits(self):
        self.run_case(['ACGT', 'TGCA'], [[(0,'+','4=',''), (1,'+','4=','')],
            [(1,'-','1=1I3=','A'), (0,'-','1=1X1D1=','T')]], 1)

    def test_reverse_oriented_member(self):
        self.run_case(['ACGT', 'TGCA'], [[(0,'+','4=',''), (1,'-','1X3=','A')],
            [(1,'+','1=1I3=','C'), (0,'-','4=','')]], 1)

    def test_branch(self):
        self.run_case(['AAAA','CCCC','GGGG'], [[(0,'+','4=',''),(1,'+','4=','')],
            [(0,'+','4=',''),(2,'+','4=','')]], 3)

    def test_path_end(self):
        self.run_case(['AAAA','CCCC'], [[(0,'+','4=',''),(1,'+','4=','')], [(0,'+','4=','')]], 2)

    def test_repeated_occurrences(self):
        self.run_case(['AAAA','CCCC'], [[(0,'+','4=',''),(1,'+','4=',''),(0,'+','4=',''),(1,'+','4=','')]], 1)

    def test_self_repeat(self):
        self.run_case(['AAAA'], [[(0,'+','4=',''),(0,'+','4=','')]], 1)

    def test_deleted_reference_columns(self):
        self.run_case(['AAAA','CCCC'], [[(0,'+','4=',''),(1,'+','4=','')],
            [(0,'+','1=2D1=',''),(1,'+','1I4D','G')]], 1)

    def test_deletion_only_physical_block(self):
        self.run_case(['AAAA','CCCC','GGGG'], [[((0,2),'+','12=','')],
            [((0,2),'-','4=4D4=','')]], 3, packed=True)

    def test_storage_packing_preserves_branch_boundaries(self):
        self.run_case(['AAAA','CCCC','GGGG'], [[(0,'+','4=',''),(1,'+','4=','')],
            [(0,'+','4=',''),(2,'+','4=','')]], 3, packed=True)

    def test_inconsistent_orientation(self):
        self.run_case(['AAAA','CCCC'], [[(0,'+','4=',''),(1,'+','4=','')],
            [(0,'+','4=',''),(1,'-','4=','')]], 2)


if __name__ == '__main__': unittest.main()
