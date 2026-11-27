"""Small independent oracles for external graph adapters and runner guards."""
import collections
import gzip
import hashlib
import io
import json
import pathlib
import random
import sys
import tempfile
import unittest
from unittest.mock import patch

from external_benchmark import convert, measured, environment, legacy_command, historical_search_command
from external_quality import gfa, maf, pangraph, score
from external_reconstruct import check_fasta


class ExternalTests(unittest.TestCase):
    def test_historical_profiles_are_explicit_only_for_new_binaries(self):
        old = ['native', '-i', 'input.list', '-o', 'graph']
        with patch('external_benchmark._supports_explicit_legacy_defaults', return_value=False):
            self.assertEqual(legacy_command(old), old)
        with patch('external_benchmark._supports_explicit_legacy_defaults', return_value=True), \
                patch('external_benchmark._native_help', return_value='--no-representative-consensus'):
            command = legacy_command(old)
            self.assertIn('--no-representative-consensus', command)
            self.assertEqual(command[command.index('--sketch') + 1], 'none')
            self.assertEqual(command[command.index('--batch-matching') + 1], 'whole')
            self.assertEqual(command[command.index('--rescue-anchor-scale') + 1], '0')
            self.assertEqual(command[command.index('--terminal-window') + 1], '0')
            explicit = old + ['--representative-consensus', '--sketch=bindash',
                              '--batch-matching', 'verified', '--rescue-anchor-scale', '8',
                              '--terminal-window', '64', '--sketch-bins', '64']
            self.assertEqual(legacy_command(explicit), explicit)

    def test_historical_search_profiles_do_not_inherit_new_defaults(self):
        command = ['native', '-i', 'input.list', '-o', 'graph']
        with patch('external_benchmark._native_help', return_value='old help'):
            self.assertEqual(historical_search_command(command), command)
        with patch('external_benchmark._native_help', return_value='--no-endpoint-search'):
            self.assertEqual(historical_search_command(command), command + ['--no-endpoint-search'])
        with patch('external_benchmark._native_help',
                   return_value='--no-endpoint-search --no-preserve-evidence'):
            self.assertEqual(historical_search_command(command),
                             command + ['--no-endpoint-search', '--no-preserve-evidence'])
            endpoint = command + ['--endpoint-search']
            self.assertEqual(historical_search_command(endpoint), endpoint + ['--no-preserve-evidence'])
            preserved = endpoint + ['--preserve-evidence']
            self.assertEqual(historical_search_command(preserved), preserved)
            self.assertEqual(historical_search_command(historical_search_command(command)),
                             historical_search_command(command))

    def test_hybrid_tool_threads_are_not_pinned_to_master_cpu(self):
        binary = pathlib.Path('/isolated/bin/tool')
        for tool in ['pangraph', 'pggb']:
            env = environment(tool, binary, 128)
            self.assertEqual(env['OMP_PROC_BIND'], 'false')
            self.assertNotIn('OMP_PLACES', env)
            self.assertNotIn('GOMP_CPU_AFFINITY', env)
            self.assertEqual(env['OMP_NUM_THREADS'], '128')
        self.assertEqual(environment('native', binary, 128)['OMP_PROC_BIND'], 'spread')

    def test_pair_score_is_split_invariant_and_not_copy_orthology(self):
        names = ['a', 'b', 'c']
        truth = [[['X', 0], ['X', 1]], [['X', 0], ['X', 1]], [['X', 0], ['X', 0]]]
        columns = {1: [('a', 0), ('b', 0), ('c', 0), ('c', 1)], 2: [('a', 1), ('b', 1)]}
        result = score(columns, names, truth)
        self.assertEqual(result['true_pairs'], 6)
        self.assertEqual(result['precision'], 1)
        self.assertEqual(result['recall'], 1)
        self.assertEqual(score({('arbitrary', k): v for k, v in columns.items()}, names, truth), result)
        with self.assertRaises(ValueError):
            score({1: [('a', 0)], 2: [('a', 0)]}, names, truth)
        wrong = score({1: [('a', 0), ('b', 1)]}, names, truth)
        self.assertEqual(wrong['wrong_pairs'], 1)
        same_assembly = score({1: [('g0#1#a', 0), ('g0#1#b', 0), ('g1#1#a', 0)]},
                              ['g0#1#a', 'g0#1#b', 'g1#1#a'], [[['X', 0]]] * 3)
        self.assertEqual(same_assembly['true_pairs'], 2)
        self.assertEqual(same_assembly['correct_pairs'], 2)

    def test_pangraph_indels_reverse_and_path_names(self):
        # Consensus ACGT -> insert T before C, substitute C->G, delete G: ATGT.
        graph = dict(paths={'12': dict(id=12, name='foo', circular=False, tot_len=4, nodes=[7]),
                            '91': dict(id=91, name='bar', circular=False, tot_len=4, nodes=[9])},
                     blocks={'8': dict(id=8, consensus='ACGT', alignments={
                         '7': dict(subs=[dict(pos=1, alt='G')], dels=[dict(pos=2, len=1)], inss=[dict(pos=1, seq='T')]),
                         '9': dict(subs=[], dels=[], inss=[])})},
                     nodes={'7': dict(id=7, block_id=8, path_id=12, strand='-', position=[0, 4]),
                            '9': dict(id=9, block_id=8, path_id=91, strand='+', position=[0, 4])})
        with tempfile.TemporaryDirectory() as tmp:
            path = pathlib.Path(tmp) / 'graph.json.gz'
            with gzip.open(path, 'wt') as f:
                json.dump(graph, f)
            sequences, columns, summary = pangraph(path)
            self.assertEqual(sequences, {'foo': 'ACAT', 'bar': 'ACGT'})
            self.assertEqual(columns[(8, 0)], [('foo', 3), ('bar', 0)])
            self.assertEqual(columns[(8, 1)], [('foo', 1), ('bar', 1)])
            self.assertEqual(columns[(8, 2)], [('bar', 2)])
            self.assertEqual(summary['blocks'], 1)

    def test_dense_pair_expansion_is_bounded(self):
        names = ['a', 'b']
        result = score({}, names, [[['X', 0]] * 4500] * 2)
        self.assertEqual(result['true_pairs'], 20_250_000)
        truth = [[['X', i] for i in range(4500)] for _ in names]
        collapsed = {0: [(name, i) for name in names for i in range(4500)]}
        result = score(collapsed, names, truth)
        self.assertEqual(result['predicted_pairs'], 20_250_000)
        self.assertEqual(result['correct_pairs'], 4500)

    def test_counting_matches_explicit_pair_oracle(self):
        rng = random.Random(9373)
        for trial in range(200):
            names = ['g0#1#a', 'g0#1#b', 'g1#1#a', 'g2#1#a']
            truth = [[(rng.choice('ABX'), rng.randrange(8)) for _ in range(15)] for _ in names]
            cols = collections.defaultdict(list)
            for g, name in enumerate(names):
                for p in range(15):
                    if rng.randrange(5):
                        cols[rng.randrange(10)].append((name, p))
            points = [(g, p) for g in range(4) for p in range(15)]
            def pairs(points):
                return {tuple(sorted((a, b))) for i, a in enumerate(points) for b in points[i + 1:]
                        if names[a[0]].split('#')[0] != names[b[0]].split('#')[0]}
            expected = {pair for pair in pairs(points) if truth[pair[0][0]][pair[0][1]] == truth[pair[1][0]][pair[1][1]]}
            predicted = set().union(*(pairs([(names.index(name), p) for name, p in column]) for column in cols.values()))
            result = score(cols, names, truth)
            self.assertEqual(result['true_pairs'], len(expected))
            self.assertEqual(result['predicted_pairs'], len(predicted))
            self.assertEqual(result['correct_pairs'], len(expected & predicted))
            self.assertEqual(result['wrong_pairs'], len(predicted - expected))

    def test_gfa_reverse_repeated_nodes_and_overlap_guard(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = pathlib.Path(tmp) / 'graph.gfa'
            path.write_text('H\tVN:Z:1.0\nS\t1\tAAC\nS\t2\tT\nL\t1\t+\t2\t+\t0M\nL\t2\t+\t1\t-\t0M\nP\ta\t1+,2+,1-\t*\nP\tb\t1-\t*\n')
            sequences, columns, _ = gfa(path)
            self.assertEqual(sequences, {'a': 'AACTGTT', 'b': 'GTT'})
            self.assertEqual(columns[('1', 0)], [('a', 0), ('a', 6), ('b', 2)])
            path.write_text('S\t1\tAAC\nP\ta\t1+,1+\t1M\n')
            with self.assertRaises(ValueError):
                gfa(path)
            path.write_text('S\t1\tAAC\nP\ta\t1+,1+\t*\n')
            with self.assertRaisesRegex(ValueError, 'inconsistent with graph links'):
                gfa(path)

    def test_conversion_duplicate_names_preserves_assembly(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            a, b = root / 'a.fa', root / 'b.fa.gz'
            a.write_text('>duplicate info\nacg\ntn\n>duplicate\nT\n')
            with gzip.open(b, 'wt') as f:
                f.write('>duplicate\nGG\n')
            result = convert([a, b], root / 'data', dict(test=True))
            self.assertEqual((result['genomes'], result['contigs'], result['bases']), (2, 3, 8))
            self.assertIn('>g000000#1#c000001\nT\n', (root / 'data' / 'input.fa').read_text())
            with self.assertRaises(FileExistsError):
                convert([a, b], root / 'data', {})

    def test_maf_reverse_and_reject_invalid_padding(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = pathlib.Path(tmp) / 'graph.maf'
            path.write_text('##maf version=1\n\na\ns a 0 3 + 3 A-CG\ns b 0 4 - 4 ATCG\n')
            cols = maf(path, {'a': 'ACG', 'b': 'CGAT'})
            self.assertEqual(cols[(0, 0)], [('a', 0), ('b', 3)])
            self.assertEqual(cols[(0, 1)], [('b', 2)])
            path.write_text('a\ns a 0 3 + 3 NACG\n')
            with self.assertRaisesRegex(ValueError, 'sequence/coordinate mismatch'):
                maf(path, {'a': 'ACG'})

    def test_runner_failure_timeout_and_no_overwrite(self):
        import os
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            result = measured([sys.executable, '-c', 'raise SystemExit(17)'], root / 'fail', os.environ, 2, 1)
            self.assertEqual(result['status'], 'failed')
            self.assertEqual(result['returncode'], 17)
            result = measured([sys.executable, '-c', 'import time; time.sleep(20)'], root / 'timeout', os.environ, .15, 1)
            self.assertEqual(result['status'], 'timeout')
            self.assertLess(result['runner_wall_seconds'], 3)
            with self.assertRaises(FileExistsError):
                measured(['true'], root / 'timeout', os.environ, 1, 1)

    def test_streamed_reconstruction(self):
        expected = {'a': (4, hashlib.sha256(b'ACGT').hexdigest()), 'b': (1, hashlib.sha256(b'N').hexdigest())}
        result = check_fasta(io.BytesIO(b'>b\nN\n>a\nac\ngt\n'), expected)
        self.assertEqual((result['contigs'], result['bases']), (2, 5))
        for text in [b'>a\nACGT\n', b'>a\nACGA\n>b\nN\n', b'>a\nACGT\n>a\nACGT\n>b\nN\n']:
            with self.assertRaises(ValueError):
                check_fasta(io.BytesIO(text), expected)


if __name__ == '__main__':
    unittest.main()
