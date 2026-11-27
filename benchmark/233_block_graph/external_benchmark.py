"""Reproducible external baselines. Run cases sequentially, never overwrite outputs.

Input conversion is measured separately and charged to tools requiring merged
FASTA. Assembly and contig counts are deliberately separate. A timed-out graph
is not a completed result. No containers or shared environments are modified.
"""
import argparse
import collections
import csv
import datetime
import gzip
import functools
import hashlib
import json
import os
import pathlib
import random
import resource
import shutil
import signal
import subprocess
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parents[2]


@functools.lru_cache(maxsize=None)
def _native_help(binary):
    result = subprocess.run([str(binary), '--help'], capture_output=True, text=True, check=True)
    return result.stdout


def _supports_explicit_legacy_defaults(binary):
    """Old frozen executables predate the opt-out flag; do not pass it to them."""
    return '--no-representative-consensus' in _native_help(str(binary))


def historical_search_command(command):
    """Freeze omitted endpoint/evidence switches to their historical off values.

    Explicit arm switches always win. Check each frozen executable's help so an
    old baseline is never passed an opt-out that did not exist in that release.
    This is a benchmark adapter, not the current production quality preset.
    """
    command = list(map(str, command))
    explicit = {arg.split('=', 1)[0] for arg in command}
    help_text = _native_help(command[0])
    for positive, negative in (('--endpoint-search', '--no-endpoint-search'),
                               ('--preserve-evidence', '--no-preserve-evidence')):
        if positive not in explicit and negative not in explicit and negative in help_text:
            # An explicit preserve request relies on endpoint search being on.
            if positive == '--endpoint-search' and '--preserve-evidence' in explicit:
                continue
            command.append(negative)
    return command


def legacy_command(command):
    """Keep historical benchmark recipes explicit after the production default changes.

    This is only for historical benchmark/control builders, not a production
    preset. Explicit options (including consensus-on experiments) always win.
    The actual normalized command is recorded by measured().
    """
    command = list(map(str, command))
    if not _supports_explicit_legacy_defaults(command[0]):
        return command
    for flag, value in (('--sketch', 'none'), ('--sketch-bins', '4096'),
                        ('--batch-matching', 'whole'), ('--rescue-anchor-scale', '0'),
                        ('--terminal-window', '0')):
        if not any(arg == flag or arg.startswith(flag + '=') for arg in command):
            command.extend((flag, value))
    if not any(arg.split('=', 1)[0] in ('--representative-consensus',
                                       '--no-representative-consensus') for arg in command):
        command.append('--no-representative-consensus')
    return historical_search_command(command)
COMP = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')


def rc(s):
    return s.translate(COMP)[::-1]


def dump(path, obj):
    path.write_text(json.dumps(obj, indent=2) + '\n')


def sha(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def fasta(path):
    opener = gzip.open if str(path).endswith('.gz') else open
    name = None
    parts = []
    with opener(path, 'rt') as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(parts).upper()
                name, parts = line[1:].strip(), []
            elif line.strip():
                if name is None:
                    raise ValueError('sequence before FASTA header')
                parts.append(''.join(line.split()))
    if name is not None:
        yield name, ''.join(parts).upper()


def convert(paths, output, selection):
    start = time.monotonic()
    output.mkdir(parents=True, exist_ok=False)
    (output / 'input.list').write_text(''.join(str(p) + '\n' for p in paths))
    contigs = bases = 0
    with (output / 'input.fa').open('w') as out, (output / 'contigs.tsv').open('w') as mapping:
        writer = csv.writer(mapping, delimiter='\t')
        writer.writerow(['contig', 'genome', 'name', 'original_name', 'length', 'sha256'])
        for genome, path in enumerate(paths):
            count = 0
            for original, sequence in fasta(path):
                if not sequence:
                    raise ValueError(f'empty record: {path}: {original}')
                name = f'g{genome:06d}#1#c{count:06d}'
                out.write('>' + name + '\n' + sequence + '\n')
                writer.writerow([contigs, genome, name, original, len(sequence),
                                 hashlib.sha256(sequence.encode()).hexdigest()])
                contigs += 1
                count += 1
                bases += len(sequence)
            if not count:
                raise ValueError(f'empty FASTA: {path}')
    conversion = time.monotonic() - start
    metadata = dict(selection=selection, genomes=len(paths), contigs=contigs, bases=bases,
                    conversion_seconds=conversion, conversion_maxrss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                    fasta_sha256=sha(output / 'input.fa'), list_sha256=sha(output / 'input.list'),
                    coordinates='0-based, half-open, original linear contigs',
                    naming='PanSN: sample#haplotype#contig; one haplotype per assembly',
                    note='FASTA conversion only; provenance hashing and selection are not timed construction work.')
    dump(output / 'dataset.json', metadata)
    return metadata


def prepare(a):
    paths = [pathlib.Path(s).resolve() for s in pathlib.Path(a.input).read_text().splitlines() if s and not s.startswith('#')]
    if a.single_contig_metadata:
        counts = collections.Counter()
        with open(a.single_contig_metadata) as f:
            for row in csv.DictReader(f, delimiter='\t'):
                counts[int(row['genome'])] += 1
        paths = [p for i, p in enumerate(paths) if counts[i] == 1]
    if len(paths) < a.count:
        raise ValueError(f'only {len(paths)} eligible assemblies, requested {a.count}')
    print(json.dumps(convert(paths[:a.count], pathlib.Path(a.output).resolve(),
          dict(input=str(pathlib.Path(a.input).resolve()), count=a.count,
               policy='single-record assemblies, not certified complete chromosomes' if a.single_contig_metadata else 'preserve fixed input order; retain every contig'))), flush=True)


def synthetic(a):
    root = pathlib.Path(a.output).resolve()
    root.mkdir(parents=True, exist_ok=False)
    rng = random.Random(a.seed)
    raw = {name: ''.join(rng.choice('ACGT') for _ in range(length * a.scale)) for name, length in
           [('A', 1800), ('B', 2200), ('C', 1700), ('X', 700), ('Y', 500)]}
    arrangements = [['A', 'B', 'C'], ['A', 'X', 'B', 'C'], ['A', 'X', 'B', 'C'],
                    ['A', 'X', 'X', 'B', 'C'], ['A', '-B', 'C'], ['Y', 'A', 'B', 'C']]
    sequences, truth = [], []
    for genome, arrangement in enumerate(arrangements):
        seq, mapping = '', []
        for token in arrangement:
            name = token.lstrip('-')
            part, coords = raw[name], [(name, i) for i in range(len(raw[name]))]
            if genome == 2:
                part = ''.join('ACGT'[('ACGT'.index(c) + 1) % 4] if i % 113 == 37 else c for i, c in enumerate(part))
            if token.startswith('-'):
                part, coords = rc(part), coords[::-1]
            seq += part
            mapping += coords
        sequences.append(seq)
        truth.append(mapping)
    base, mapping = sequences[0], truth[0]
    ins, deletion, after, partial_lo, partial_hi = (v * a.scale for v in [2150, 2910, 2917, 213, 4917])
    sequences += [base[:ins] + 'GTC' + base[ins:deletion] + base[after:], rc(base[partial_lo:partial_hi])]
    truth += [mapping[:ins] + [('new_indel', i) for i in range(3)] + mapping[ins:deletion] + mapping[after:], mapping[partial_lo:partial_hi][::-1]]
    if a.edge_cases:
        sequences += ['ACGTRYSWKMBDHVN', 'ACGT']
        truth += [[('amb', i) for i in range(15)], [('short', i) for i in range(4)]]
    paths = []
    for i, sequence in enumerate(sequences):
        path = root / f'{i}.fa'
        path.write_text('>duplicate_name\n' + sequence + '\n')
        paths.append(path)
    convert(paths, root / 'dataset', dict(seed=a.seed, length_scale=a.scale, fixture='block_graph_integration.py',
            truth='ancestral family coordinate, not copy-resolved orthology'))
    dump(root / 'dataset' / 'truth.json', truth)
    print(root / 'dataset', flush=True)


def descendants_rss(pid):
    """A conservative sampled budget, not the reported GNU-time peak metric."""
    total, pending = 0, [pid]
    while pending:
        child = pending.pop()
        try:
            for row in pathlib.Path(f'/proc/{child}/status').read_text().splitlines():
                if row.startswith('VmRSS:'):
                    total += int(row.split()[1])
            # Forks may be created by any worker thread, not only the main one.
            children = set()
            for task in pathlib.Path(f'/proc/{child}/task').iterdir():
                children.update(map(int, (task / 'children').read_text().split()))
            pending.extend(children)
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            pass
    return total


def environment(tool, binary, threads):
    env = dict(os.environ, OMP_WAIT_POLICY='PASSIVE', OMP_NUM_THREADS=str(threads),
               RAYON_NUM_THREADS=str(threads))
    for key in ['GOMP_CPU_AFFINITY', 'KMP_AFFINITY', 'OMP_PLACES']:
        env.pop(key, None)
    if tool == 'native':
        env.update(OMP_PROC_BIND='spread', OMP_PLACES='cores')
    else:
        # libgomp binds its initial thread during loading. In hybrid programs,
        # subsequently created std::threads can inherit that *single CPU* mask.
        # Keep the external tools' worker pools free to use all allowed CPUs.
        env['OMP_PROC_BIND'] = 'false'
    env['PATH'] = str(binary.parent) + os.pathsep + env.get('PATH', '')
    return env


def measured(command, folder, env, timeout, memory_gib):
    folder.mkdir(parents=True, exist_ok=False)
    dump(folder / 'command.json', command)
    start = time.monotonic()
    status, sampled_peak = 'success', 0
    with (folder / 'stdout.log').open('w') as stdout, (folder / 'stderr.log').open('w') as stderr:
        proc = subprocess.Popen(['/usr/bin/time', '-v', '-o', str(folder / 'time.txt'), *command],
                                stdout=stdout, stderr=stderr, env=env, start_new_session=True)
        while proc.poll() is None:
            rss = descendants_rss(proc.pid)
            sampled_peak = max(sampled_peak, rss)
            if time.monotonic() - start > timeout:
                status = 'timeout'
            elif rss > memory_gib * 1024 * 1024:
                status = 'memory_budget'
            if status != 'success':
                # Only this benchmark's newly created process group is stopped.
                try:
                    os.killpg(proc.pid, signal.SIGTERM)
                except ProcessLookupError:
                    pass
                try:
                    proc.wait(timeout=10)
                except subprocess.TimeoutExpired:
                    pass
                # Descendants can survive their parent; always clean this group.
                try:
                    os.killpg(proc.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                break
            try:
                proc.wait(timeout=0.1)
            except subprocess.TimeoutExpired:
                pass
        code = proc.wait()
    wall = time.monotonic() - start
    if code and status == 'success':
        status = 'failed'
    stats = {}
    if (folder / 'time.txt').exists():
        for line in (folder / 'time.txt').read_text().splitlines():
            if ': ' in line:
                key, val = line.strip().rsplit(': ', 1)
                stats[key] = val
    result = dict(status=status, returncode=code, runner_wall_seconds=wall, time=stats,
                  sampled_process_tree_peak_rss_kib=sampled_peak, timeout_seconds=timeout,
                  memory_budget_gib=memory_gib)
    elapsed = stats.get('Elapsed (wall clock) time (h:mm:ss or m:ss)')
    if elapsed:
        seconds = 0.0
        for part in elapsed.split(':'):
            seconds = seconds * 60 + float(part)
        result['gnu_wall_seconds'] = seconds
    dump(folder / 'result.json', result)
    return result


def run(a):
    dataset, out = pathlib.Path(a.dataset).resolve(), pathlib.Path(a.output).resolve()
    meta = json.loads((dataset / 'dataset.json').read_text())
    if sha(dataset / 'input.list') != meta['list_sha256']:
        raise ValueError('input list changed after preparation')
    if a.tool != 'native' and sha(dataset / 'input.fa') != meta['fasta_sha256']:
        raise ValueError('merged FASTA changed after preparation')
    binary = pathlib.Path(a.binary).resolve()
    if not binary.is_file():
        raise FileNotFoundError(binary)
    out.mkdir(parents=True, exist_ok=False)
    harness = out / 'harness'
    harness.mkdir()
    for name in ['external_benchmark.py', 'external_quality.py', 'external_reconstruct.py',
                 'external_report.py', 'test_external.py']:
        shutil.copy2(pathlib.Path(__file__).with_name(name), harness / name)
    env = environment(a.tool, binary, a.threads)
    temporary = out / 'tmp'
    temporary.mkdir()
    env['TMPDIR'] = str(temporary)
    provenance = dict(tool=a.tool, binary=str(binary), binary_sha256=sha(binary),
                      dataset=str(dataset), dataset_metadata=meta, arguments=vars(a),
                      timestamp_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                      nice=os.getpriority(os.PRIO_PROCESS, 0), allowed_cpus=sorted(os.sched_getaffinity(0)),
                      environment={k: env.get(k) for k in ['PATH', 'TMPDIR', 'OMP_PROC_BIND', 'OMP_PLACES', 'OMP_WAIT_POLICY', 'OMP_NUM_THREADS', 'RAYON_NUM_THREADS']},
                      runner_sha256=sha(__file__))
    if a.tool == 'native':
        provenance['source_sha256'] = {s: sha(ROOT / s) for s in
            ['src/block_graph.cpp', 'src/block_graph.h', 'src/block_graph_index.h', 'src/block_graph_main.cpp',
             'src/block_graph_sketch.cpp', 'src/block_graph_sketch.h', 'src/block_graph_projection.h',
             'src/block_graph_terminal.h', 'RabbitSketch/src/BinDash.cpp',
             'RabbitSketch/src/BinDash.h', 'RabbitSketch/src/Kssd.cpp', 'RabbitSketch/src/Sketch.h',
             'RabbitSketch/src/shuffle.cpp']}
    else:
        version = subprocess.run([str(binary), '--version'], capture_output=True, text=True, env=env, timeout=30)
        provenance['version'] = (version.stdout + version.stderr).strip()
        records = binary.parent.parent / 'conda-meta'
        if records.is_dir():
            provenance['packages'] = [
                {k: record.get(k) for k in ['name', 'version', 'build', 'channel', 'sha256']}
                for record in (json.loads(p.read_text()) for p in sorted(records.glob('*.json')))]
    dump(out / 'provenance.json', provenance)
    if a.tool == 'native':
        command = [str(binary), '-i', str(dataset / 'input.list'), '-o', str(out / 'graph'),
                   '-t', str(a.threads), '--batch', str(a.batch),
                   '--batch-matching', a.batch_matching, '--max-edits', str(a.max_edits)]
        if a.diagnose_search: command += ['--diagnose-search']
        if a.rescue_anchor_scale: command += ['--rescue-anchor-scale', str(a.rescue_anchor_scale)]
        if a.terminal_window: command += ['--terminal-window', str(a.terminal_window),
                                          '--terminal-identity', str(a.terminal_identity)]
        if a.trace_search: command += ['--trace-search']
        if not a.full_paths:
            command += ['--compact-paths']
        if a.synthetic_parameters:
            command += ['--anchor-scale', '8', '--tile-scale', '256', '--max-tile', '1024',
                        '--min-match', '80', '--identity', '.95', '--max-postings', '0']
        if a.sketch != 'none':
            command += ['--sketch', a.sketch, '--sketch-k', str(a.sketch_k),
                        '--sketch-bins', str(a.sketch_bins), '--sketch-candidates', str(a.sketch_candidates),
                        '--sketch-postings', str(a.sketch_postings), '--kssd-subk', str(a.kssd_subk),
                        '--kssd-drlevel', str(a.kssd_drlevel)]
            if a.sketch_empty_fallback:
                command += ['--sketch-empty-fallback']
        command = legacy_command(command)
    elif a.tool == 'pangraph':
        command = [str(binary), 'build', str(dataset / 'input.fa'), '-o', str(out / 'graph.json.gz'),
                   '-j', str(a.threads), '--verify', '--no-progress-bar', '--verbosity', 'info']
    else:
        prep = measured(['samtools', 'faidx', str(dataset / 'input.fa')], out / 'faidx', env, 300, a.memory_gib)
        if prep['status'] != 'success':
            dump(out / 'result.json', dict(status='preprocess_failed', faidx=prep))
            return
        command = [str(binary), '-i', str(dataset / 'input.fa'), '-o', str(out / 'graph'),
                   '-t', str(a.threads), '-T', str(a.threads), '-n', str(meta['genomes']),
                   '-p', '95', '-v']
        if a.sparse:
            command += ['-x', a.sparse]
        if a.synthetic_parameters:
            command += ['-s', '100', '-l', '100', '-k', '19', '-G', '100,200']
        if a.write_maf:
            command += ['-M']
        if a.poa_length:
            command += ['-G', a.poa_length]
        if a.poa_padding is not None:
            command += ['-O', str(a.poa_padding)]
    print('START', a.tool, meta['genomes'], 'assemblies', meta['contigs'], 'contigs', out, flush=True)
    result = measured(command, out / 'build', env, a.timeout, a.memory_gib)
    result['input_conversion_seconds'] = 0 if a.tool == 'native' else meta['conversion_seconds']
    result['input_index_seconds'] = prep['runner_wall_seconds'] if a.tool == 'pggb' else 0
    result['total_wall_seconds'] = result['runner_wall_seconds'] + result['input_conversion_seconds'] + result['input_index_seconds']
    result['tool'], result['genomes'], result['contigs'] = a.tool, meta['genomes'], meta['contigs']
    result['graph_files'] = [str(p.relative_to(out)) for p in ([out / 'graph.json.gz'] if a.tool == 'pangraph'
                             else sorted((out / 'graph').glob('*final.gfa')) if a.tool == 'pggb'
                             else sorted((out / 'graph').glob('*'))) if p.is_file()]
    result['graph_output_bytes'] = sum((out / p).stat().st_size for p in result['graph_files'])
    result['directory_bytes'] = sum(p.stat().st_size for p in out.rglob('*') if p.is_file())
    if result['status'] == 'success' and not result['graph_files']:
        result['status'] = 'missing_graph'
    if a.tool == 'native' and result['status'] == 'success':
        with (out / 'graph' / 'metrics.tsv').open() as f:
            result['native_metrics'] = {r['metric']: float(r['value']) for r in csv.DictReader(f, delimiter='\t')}
        if result['native_metrics'].get('verified') != 1:
            raise ValueError('native verification missing')
        for key, expected in [('genomes', meta['genomes']), ('contigs', meta['contigs']),
                              ('input_bases', meta['bases']), ('threads', a.threads),
                              ('batch_size', a.batch), ('compact_paths', int(not a.full_paths))]:
            if result['native_metrics'].get(key) != expected:
                raise ValueError('native dataset/configuration mismatch: ' + key)
    if a.tool == 'pggb' and result['status'] == 'success':
        if len(result['graph_files']) != 1:
            raise ValueError('expected one final GFA')
        audit = measured([sys.executable, '-B', str(pathlib.Path(__file__).with_name('external_reconstruct.py')),
                          '--odgi', str(binary.parent / 'odgi'), '--graph', str(out / result['graph_files'][0]),
                          '--dataset', str(dataset), '--threads', str(a.threads)], out / 'verification', env,
                          a.timeout, a.memory_gib)
        result['external_verification'] = audit
        result['total_wall_seconds'] += audit['runner_wall_seconds']
        if audit['status'] != 'success':
            result['status'] = 'verification_' + audit['status']
    dump(out / 'result.json', result)
    print('DONE', json.dumps({k: result[k] for k in ['tool', 'genomes', 'contigs', 'status',
          'runner_wall_seconds', 'total_wall_seconds', 'graph_output_bytes']}), flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest='action', required=True)
    q = sub.add_parser('prepare')
    q.add_argument('--input', required=True)
    q.add_argument('--output', required=True)
    q.add_argument('--count', type=int, required=True)
    q.add_argument('--single-contig-metadata')
    q = sub.add_parser('synthetic')
    q.add_argument('--output', required=True)
    q.add_argument('--edge-cases', action='store_true', help='Also test 15bp IUPAC and 4bp records; separate from homology fixture')
    q.add_argument('--scale', type=int, default=1, help='Multiply ancestral block lengths and structural coordinates, retain 3bp insertion')
    q.add_argument('--seed', type=int, default=7137)
    q = sub.add_parser('run')
    q.add_argument('--tool', choices=['native', 'pangraph', 'pggb'], required=True)
    q.add_argument('--binary', required=True)
    q.add_argument('--dataset', required=True)
    q.add_argument('--output', required=True)
    q.add_argument('--threads', type=int, default=128)
    q.add_argument('--batch', type=int, default=32)
    q.add_argument('--batch-matching', choices=['whole', 'local', 'verified'], default='whole')
    q.add_argument('--max-edits', type=int, default=128)
    q.add_argument('--diagnose-search', action='store_true')
    q.add_argument('--rescue-anchor-scale', type=int, default=0)
    q.add_argument('--terminal-window', type=int, default=0)
    q.add_argument('--terminal-identity', type=float, default=.8)
    q.add_argument('--trace-search', action='store_true')
    q.add_argument('--timeout', type=float, default=900)
    q.add_argument('--memory-gib', type=float, default=96)
    q.add_argument('--full-paths', action='store_true')
    q.add_argument('--synthetic-parameters', action='store_true')
    q.add_argument('--sketch', choices=['none', 'bindash', 'kssd'], default='none')
    q.add_argument('--sketch-k', type=int, default=20)
    q.add_argument('--sketch-bins', type=int, default=4096)
    q.add_argument('--sketch-candidates', type=int, default=16)
    q.add_argument('--sketch-postings', type=int, default=256)
    q.add_argument('--kssd-drlevel', type=int, default=1)
    q.add_argument('--kssd-subk', type=int, default=4)
    q.add_argument('--sketch-empty-fallback', action='store_true')
    q.add_argument('--sparse', help='PGGB mapping fraction, e.g. auto; omitted is tool default')
    q.add_argument('--write-maf', action='store_true', help='Also retain PGGB POA alignment columns for quality evaluation')
    q.add_argument('--poa-length', help='PGGB POA target lengths; quality diagnostic only')
    q.add_argument('--poa-padding', type=float, help='PGGB POA padding; quality diagnostic only')
    a = p.parse_args()
    if a.action == 'prepare' and a.count < 1:
        p.error('positive assembly count required')
    if a.action == 'synthetic' and a.scale < 1:
        p.error('positive length scale required')
    if a.action == 'run' and (a.threads < 1 or a.timeout <= 0 or a.memory_gib <= 0):
        p.error('positive threads, timeout and memory budget required')
    globals()[a.action](a)


if __name__ == '__main__':
    main()
