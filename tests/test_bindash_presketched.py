#!/usr/bin/env python3
"""Native FASTA -> saved BinDash -> clustering parity and input validation."""
import argparse
import random
import re
import shutil
import struct
import subprocess
import tempfile
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--binary', required=True)
    parser.add_argument('--mode', choices=['greedy', 'mst'], required=True)
    args = parser.parse_args()
    binary = str(Path(args.binary).resolve())
    with tempfile.TemporaryDirectory(prefix='bindash-persistence-') as temp:
        root = Path(temp)
        rng = random.Random(8101)
        first = ''.join(rng.choice('ACGT') for _ in range(9000))
        second = ''.join(rng.choice('ACGT') for _ in range(5000))
        changed = list(first)
        for i in range(0, len(changed), 67):
            changed[i] = 'ACGT'[('ACGT'.index(changed[i]) + 1) % 4]
        sequences = [second, 'A' * 30, first, ''.join(changed), first, 'N' * 700,
                     second, first[:6000], 'N' * 700]
        files = []
        fasta = root / 'sequences.fa'
        fasta.write_text(''.join('>seq{} comment {}\n{}\n'.format(i, i, seq)
                                 for i, seq in enumerate(sequences)))
        for i, seq in enumerate(sequences):
            path = root / ('genome{}.fa'.format(i))
            path.write_text('>seq{} comment {}\n{}\n'.format(i, i, seq))
            files.append(str(path))
        listing = root / 'input.list'
        listing.write_text('\n'.join(files) + '\n')
        invocation = 0

        def run(options, ok=True):
            nonlocal invocation
            invocation += 1
            work = root / ('run{}'.format(invocation))
            work.mkdir()
            output = work / 'clusters'
            proc = subprocess.run([binary, '-o', str(output)] + list(map(str, options)),
                                  cwd=str(work), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                  universal_newlines=True, timeout=90)
            if (proc.returncode == 0) != ok:
                raise AssertionError('command failed expectations: {}\n{}'.format(options, proc.stderr))
            return proc, output, work

        baseline_cache = None

        def memberships(path):
            groups = []
            for line in path.read_text().splitlines():
                if line.startswith('the cluster'):
                    groups.append(set())
                elif line.startswith('\t'):
                    groups[-1].add(int(line.split()[1]))
            return {frozenset(group) for group in groups}

        for by_file in (True, False):
            source = ['-l', '-i', listing] if by_file else ['-i', fasta]
            base = ['--sketch', 'bindash', '-k', '21', '-s', '128', '-m', '100', '-t', '4']
            fresh, fresh_output, work = run(base + source + ['-d', '0.05'])
            match = re.search(r'saved native BinDash sketches into: (.+)', fresh.stderr)
            assert match, fresh.stderr
            cache = work / match.group(1).strip()
            payload = (cache / 'hash.sketch').read_bytes()
            assert struct.unpack_from('<I', payload)[0] == 7
            assert struct.unpack_from('<Q', payload, 36)[0] == len(sequences) - 1
            if by_file:
                baseline_cache = cache
            loaded, loaded_output, _ = run(['--presketched', cache, '-t', '4', '-d', '0.05'])
            assert fresh_output.read_bytes() == loaded_output.read_bytes(), 'round-trip changed clusters'
            assert 'storage=flat-prepared' in loaded.stderr
            assert ('NUMA replicas:' in fresh.stderr) == ('NUMA replicas:' in loaded.stderr)
            if args.mode == 'mst':
                assert 'search mode=threshold-forest cutoff=0.05' in fresh.stderr
                assert 'search mode=threshold-forest cutoff=0.05' in loaded.stderr

            # Independent native object construction must serialize the same
            # signatures/occupancy/IDs as the fused metadata-only path.
            direct, direct_output, direct_work = run(base + source + ['-d', '0.05', '--no-inverted-index'])
            direct_cache = direct_work / re.search(r'saved native BinDash sketches into: (.+)', direct.stderr).group(1).strip()
            assert payload == (direct_cache / 'hash.sketch').read_bytes(), 'fused/native signature mismatch'
            assert (cache / 'info.sketch').read_bytes() == (direct_cache / 'info.sketch').read_bytes()
            assert fresh_output.read_bytes() == direct_output.read_bytes(), 'indexed/direct cluster mismatch'

            for threshold in ('0', '0.05', '0.1'):
                for threads in ('1', '4'):
                    _, expected, _ = run(base[:-2] + source + ['-e', '-d', threshold, '-t', threads])
                    _, actual, _ = run(['--presketched', cache, '-d', threshold, '-t', threads])
                    assert expected.read_bytes() == actual.read_bytes(), 'threshold/thread parity failure'
            # The legacy FASTA tuner rejects d=1. Exercise that valid kernel
            # boundary using the native object path as an independent oracle.
            _, indexed_one, _ = run(['--presketched', cache, '-d', '1', '-t', '4'])
            _, direct_one, _ = run(['--presketched', cache, '-d', '1', '-t', '4', '--no-inverted-index'])
            # Different valid MSTs can visit members in different BFS order.
            assert memberships(indexed_one) == memberships(direct_one), 'distance-one fallback mismatch'
            for option in (['--no-inverted-index'], ['--bindash-numa', 'on']):
                a, expected, _ = run(base + source + ['-e', '-d', '0.05'] + option)
                b, actual, _ = run(['--presketched', cache, '-t', '4', '-d', '0.05'] + option)
                assert expected.read_bytes() == actual.read_bytes(), 'execution-path parity failure'
                assert ('NUMA replicas:' in a.stderr) == ('NUMA replicas:' in b.stderr)
            if args.mode == 'mst':
                _, expected, _ = run(base + source + ['-e', '-d', '0.05', '--dense'])
                _, actual, _ = run(['--presketched', cache, '-t', '4', '-d', '0.05', '--dense'])
                assert expected.read_bytes() == actual.read_bytes(), 'density-path parity failure'

        for extra in (['-k', '24'], ['-s', '1024'], ['--sketch', 'minhash'], ['--fast'],
                      ['--append', str(listing)], ['--save-rep'], ['--db', str(root/'db'), '--build']):
            run(['--presketched', baseline_cache, '-t', '2'] + extra, ok=False)

        original = (baseline_cache / 'hash.sketch').read_bytes()
        record_size = 8 + 128 * 2
        corruptions = {
            'magic': lambda b: b.__setitem__(slice(4, 12), b'BADMAGIC'),
            'version': lambda b: struct.pack_into('<I', b, 12, 99),
            'bits': lambda b: struct.pack_into('<I', b, 20, 8),
            'count': lambda b: struct.pack_into('<Q', b, 36, 123456),
            'occupancy': lambda b: struct.pack_into('<I', b, 52, 129),
            'duplicate-id': lambda b: b.__setitem__(slice(48 + record_size, 52 + record_size), b[48:52]),
            'truncated': lambda b: b.pop(),
        }
        for name, mutate in corruptions.items():
            bad = root / ('bad-' + name)
            shutil.copytree(str(baseline_cache), str(bad))
            payload = bytearray(original)
            mutate(payload)
            (bad / 'hash.sketch').write_bytes(payload)
            run(['--presketched', bad, '-t', '2'], ok=False)
        bad = root / 'bad-metadata'
        shutil.copytree(str(baseline_cache), str(bad))
        metadata = bytearray((bad / 'info.sketch').read_bytes())
        struct.pack_into('<I', metadata, 9, 0xffffffff)
        (bad / 'info.sketch').write_bytes(metadata)
        run(['--presketched', bad, '-t', '2'], ok=False)
        print('{} native BinDash persistence checks passed ({} invocations)'.format(args.mode, invocation))


if __name__ == '__main__':
    main()
