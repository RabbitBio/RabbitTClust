"""Real FASTA-record ordering experiment; no simulation or homology-truth claims.

Input: an existing external_benchmark dataset (merged FASTA + source mapping).
KSSD k20/subk6/dr2,3 orders whole records; local matching stays BinDash64.
The exact dense distance/MST control is capped at 512 records, not a scalable
MST implementation. Run sequentially; all results and inputs are immutable.
"""
import argparse
import csv
import gzip
import json
import os
import pathlib
import resource
import statistics
import subprocess
import sys
import time

from external_benchmark import dump, legacy_command, measured, sha, environment
from order_ablation import FLAGS, mst_order
from kssd_order_ablation import nearest_order

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]


def rows(path):
    with pathlib.Path(path).open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def metrics(path):
    return {r['metric']: float(r['value']) for r in rows(path/'metrics.tsv')}


def offsets(path):
    result = []
    with path.open('rb') as f:
        while True:
            pos = f.tell()
            line = f.readline()
            if not line:
                break
            if line.startswith(b'>'):
                if result:
                    result[-1]['end'] = pos
                result.append(dict(start=pos, name=line[1:].split()[0].decode()))
        if result:
            result[-1]['end'] = f.tell()
    return result


def prepare(source, locations, mapping, order, target):
    """Seek/copy whole records; never join contigs or write thousands of files."""
    started = time.monotonic()
    target.mkdir(parents=True, exist_ok=False)
    with source.open('rb') as src, (target/'input.fa').open('wb') as out:
        for i in order:
            item = locations[i]
            src.seek(item['start'])
            payload = src.read(item['end']-item['start'])
            if len(payload) != item['end']-item['start']:
                raise ValueError('source truncated')
            out.write(payload)
            if not payload.endswith(b'\n'):
                out.write(b'\n')
    (target/'input.list').write_text(str(target/'input.fa')+'\n')
    with (target/'sequence_provenance.tsv').open('w') as f:
        writer = csv.DictWriter(f, delimiter='\t', fieldnames=['input_unit', 'original_record', *mapping[0]])
        writer.writeheader()
        writer.writerows(dict(input_unit=new, original_record=old, **mapping[old])
                         for new, old in enumerate(order))
    elapsed = time.monotonic()-started
    dump(target/'preparation.json', dict(seconds=elapsed,
         driver_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
         order=order, input_sha256=sha(target/'input.fa')))
    return elapsed


def checked(command, folder, env, timeout, memory):
    result = measured(command, folder, env, timeout, memory)
    if result['status'] != 'success':
        raise RuntimeError(f"{result['status']}: {folder}; see stderr.log")
    return result


def graph_command(binary, listing, graph, threads, batch):
    return legacy_command([str(binary), '-i', str(listing), '-o', str(graph), '-t', str(threads),
            '--batch', str(batch), '--input-unit', 'record', '--compact-paths', *FLAGS])


def packaging_check(a, source, locations, mapping, out, env):
    """Real-sequence interface check: split files vs one multi-record file."""
    n = min(3, len(mapping))
    merged = out/'packaging_merged'
    prepare(source, locations, mapping, list(range(n)), merged)
    split = out/'packaging_split'
    split.mkdir()
    paths = []
    with source.open('rb') as f:
        for i in range(n):
            path = split/f'{i}.fa'
            f.seek(locations[i]['start'])
            path.write_bytes(f.read(locations[i]['end']-locations[i]['start']))
            paths.append(path)
    (split/'input.list').write_text(''.join(str(p)+'\n' for p in paths))
    for target in [merged, split]:
        command = graph_command(a.binary, target/'input.list', target/'graph', a.threads, 2)
        # Check that record mode is the actual default, not just an opt-in mode.
        index = command.index('--input-unit')
        del command[index:index+2]
        checked(command, target/'build', env, a.timeout, a.memory_gib)
        m = metrics(target/'graph')
        if m['contigs'] != n or m['input_units'] != n or m['input_unit_records'] != 1:
            raise ValueError('record input unit mismatch')
    for name in ['blocks.fa.gz', 'intervals.tsv.gz']:
        with gzip.open(merged/'graph'/name, 'rb') as x, gzip.open(split/'graph'/name, 'rb') as y:
            while True:
                left, right = x.read(1 << 20), y.read(1 << 20)
                if left != right:
                    raise ValueError(f'file packaging changed graph payload: {name}')
                if not left:
                    break
    sources = rows(merged/'graph'/'sequence_sources.tsv')
    if [(int(r['source_file']), int(r['source_record'])) for r in sources] != [(0, i) for i in range(n)]:
        raise ValueError('lost record provenance')
    checked([sys.executable, '-B', str(HERE/'audit.py'), str(merged/'graph'), '--genomes', str(n)],
            merged/'audit', env, a.timeout, a.memory_gib)
    checked([str(a.binary), '--expand', str(merged/'graph'), '-o', str(merged/'expanded'),
             '-t', str(a.threads)], merged/'expand', env, a.timeout, a.memory_gib)
    for name in ['sequence_sources.tsv', 'input_files.tsv']:
        if (merged/'graph'/name).read_bytes() != (merged/'expanded'/name).read_bytes():
            raise ValueError('expansion lost record provenance')
    if metrics(merged/'expanded')['input_unit_records'] != 1:
        raise ValueError('expansion lost record-unit semantics')
    checked([sys.executable, '-B', str(HERE/'audit.py'), str(merged/'expanded'), '--genomes', str(n)],
            merged/'expanded_audit', env, a.timeout, a.memory_gib)
    # A legacy file-unit run on single-record files must give the same payload.
    command = graph_command(a.binary, split/'input.list', split/'legacy_graph', a.threads, 2)
    command[command.index('--input-unit')+1] = 'file'
    checked(command, split/'legacy_build', env, a.timeout, a.memory_gib)
    for name in ['blocks.fa.gz', 'intervals.tsv.gz']:
        with gzip.open(split/'graph'/name, 'rb') as x, gzip.open(split/'legacy_graph'/name, 'rb') as y:
            if x.read() != y.read():
                raise ValueError('legacy single-record file graph changed')
    for dr in [2, 3]:
        matrices = []
        for target, threads in [(merged, 1), (split, min(a.threads, 8))]:
            folder = target/f'kssd_dr{dr}_verify'
            checked([str(a.distance_binary), str(target/'input.list'), str(threads),
                     '--drlevel', str(dr), '--verify'], folder, env, a.timeout, a.memory_gib)
            sketch = json.loads((folder/'stdout.log').read_text())
            if len(sketch['units']) != n or not sketch['verified_pairwise']:
                raise ValueError('KSSD record verification incomplete')
            matrices.append((sketch['distances'], sketch['sketch_sizes']))
        if matrices[0] != matrices[1]:
            raise ValueError('KSSD record sketches depend on file packaging or threads')
    dump(out/'record_unit_check.json', dict(real_records=n, split_vs_merged_equal=True,
         legacy_single_record_equal=True, provenance_preserved=True, reconstruction=True,
         expanded_provenance_and_reconstruction=True,
         kssd_dr2_dr3_pairwise_verified=True, kssd_packaging_and_thread_equal=True))


def run(a):
    out = a.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    a.binary, a.distance_binary = a.binary.resolve(), a.distance_binary.resolve()
    dataset = a.dataset.resolve()
    meta = json.loads((dataset/'dataset.json').read_text())
    source = dataset/'input.fa'
    if sha(source) != meta['fasta_sha256']:
        raise ValueError('dataset FASTA changed')
    mapping = rows(dataset/'contigs.tsv')
    locations = offsets(source)
    if len(mapping) != len(locations) or not 1 <= len(mapping) <= 512:
        raise ValueError('requires 1..512 real FASTA records with complete metadata')
    for m, item in zip(mapping, locations):
        if m['name'] != item['name']:
            raise ValueError('source order/name mismatch')
    sources = [a.binary, a.distance_binary, pathlib.Path(__file__).resolve(), HERE/'audit.py',
               HERE/'kssd_order_distances.cpp', HERE/'order_ablation.py', HERE/'kssd_order_ablation.py',
               HERE/'external_benchmark.py', ROOT/'src/block_graph.cpp', ROOT/'src/block_graph.h',
               ROOT/'src/block_graph_main.cpp', ROOT/'src/block_graph_sketch.cpp',
               ROOT/'RabbitSketch/src/Kssd.cpp', ROOT/'RabbitSketch/src/Sketch.h']
    fingerprints = {str(p): sha(p) for p in sources}
    source_paths = (dataset/'input.list').read_text().splitlines()
    dump(out/'experiment.json', dict(dataset=str(dataset), dataset_metadata=meta,
         source_files=source_paths, source_mapping_sha256=sha(dataset/'contigs.tsv'),
         fingerprints=fingerprints, input_unit='record', records=len(mapping),
         threads=a.threads, batch=a.batch, graph_flags=FLAGS,
         scope='real E. coli records; no simulated sequences and no homology-coordinate truth',
         limitations='Single-record assemblies are not all certified complete chromosomes. '
         'Exact dense MST is a <=512-record control, not the scalable production MST.',
         timing='Starts with the existing merged FASTA; includes guide sketch/index/distance, '
         'order traversal, reordered input materialization and graph build/export. '
         'Original dataset conversion/selection and independent verification are separate. '
         'Every arm is charged a full guide computation; shared-machine single-run timings.'))
    env = environment('native', a.binary, a.threads)
    packaging_check(a, source, locations, mapping, out, env)
    if a.checks_only:
        dump(out/'completion.json', dict(complete=True, real_interface_checks_only=True, simulation_runs=0))
        return
    listing = out/'source.list'
    listing.write_text(str(source)+'\n')
    arms = [('original', list(range(len(mapping))), 0., 0, None)]
    for dr in [3, 2]:
        folder = out/f'kssd_dr{dr}'
        result = checked([str(a.distance_binary), str(listing), str(a.threads),
                          '--drlevel', str(dr), '--input-unit', 'record'],
                         folder, env, a.timeout, a.memory_gib)
        sketch = json.loads((folder/'stdout.log').read_text())
        if len(sketch['units']) != len(mapping) or sketch['input_unit'] != 'record':
            raise ValueError('KSSD used the wrong input unit')
        for m, unit in zip(mapping, sketch['units']):
            if m['name'] != unit['name'] or int(m['length']) != unit['bases']:
                raise ValueError('KSSD input records differ from graph input')
        dump(folder/'sketch_summary.json', dict(drlevel=dr, half_subk=6,
             sketch_min=min(sketch['sketch_sizes']), sketch_median=statistics.median(sketch['sketch_sizes']),
             sketch_max=max(sketch['sketch_sizes']), empty_sketches=sketch['empty_sketches'],
             packed_feature_bytes=4*sum(sketch['sketch_sizes']),
             total_seconds=result['gnu_wall_seconds'], peak_rss_kib=int(result['time']['Maximum resident set size (kbytes)']),
             phases={k: v for k, v in sketch.items() if k.endswith('_seconds')},
             posting_keys=sketch['posting_keys'], posting_visits=sketch['posting_visits']))
        for kind in ['mst', 'nn']:
            start = time.monotonic()
            order = mst_order(sketch['distances']) if kind == 'mst' else nearest_order(sketch['distances'])
            elapsed = time.monotonic()-start
            dump(folder/f'{kind}.json', order)
            arms.append((f'kssd_dr{dr}_{kind}', order['order'], result['gnu_wall_seconds']+elapsed,
                         int(result['time']['Maximum resident set size (kbytes)']), dr))
    results = []
    for name, order, guide_time, guide_rss, dr in arms:
        if any(sha(p) != digest for p, digest in fingerprints.items()):
            raise ValueError('source/binary changed during experiment')
        target = out/name
        prep = prepare(source, locations, mapping, order, target)
        print('START', name, len(order), 'real records', flush=True)
        built = checked(graph_command(a.binary, target/'input.list', target/'graph', a.threads, a.batch),
                        target/'build', env, a.timeout, a.memory_gib)
        m = metrics(target/'graph')
        graph_rows = rows(target/'graph'/'contigs.tsv')
        if m['verified'] != 1 or m['input_unit_records'] != 1 or m['contigs'] != len(order):
            raise ValueError('graph was not verified on all records')
        if [r['name'] for r in graph_rows] != [mapping[i]['name'] for i in order]:
            raise ValueError('graph record identity/order differs')
        audit = checked([sys.executable, '-B', str(HERE/'audit.py'), str(target/'graph'),
                         '--genomes', str(len(order))], target/'audit', env, a.timeout, a.memory_gib)
        checked_graph = json.loads((target/'audit'/'stdout.log').read_text())
        if not checked_graph['exact_reconstruction'] or checked_graph['bases'] != meta['bases']:
            raise ValueError('independent reconstruction failed')
        row = dict(order=name, records=len(order), bases=int(m['input_bases']), drlevel=dr,
                   sketch_guide_seconds=guide_time, reorder_seconds=prep,
                   graph_seconds=built['gnu_wall_seconds'],
                   total_seconds=guide_time+prep+built['gnu_wall_seconds'],
                   graph_peak_rss_kib=int(built['time']['Maximum resident set size (kbytes)']),
                   pipeline_stage_peak_rss_kib=max(guide_rss, int(built['time']['Maximum resident set size (kbytes)']),
                       resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),
                   representatives=int(m['representatives']), blocks=int(m['blocks']),
                   representative_bases=int(m['representative_bases']),
                   gzip_bytes=sum(p.stat().st_size for p in (target/'graph').glob('*.gz')),
                   terminal_trimmed=int(m['terminal_trimmed']), terminal_rejected=int(m['terminal_rejected']),
                   full_reconstruction=True, independent_audit_seconds=audit['gnu_wall_seconds'])
        results.append(row)
        dump(out/'summary.json', results)
        with (out/'summary.tsv').open('w') as f:
            writer = csv.DictWriter(f, fieldnames=list(row), delimiter='\t')
            writer.writeheader(); writer.writerows(results)
        print('DONE', json.dumps(row), flush=True)
    if any(sha(p) != digest for p, digest in fingerprints.items()):
        raise ValueError('source/binary changed during experiment')
    dump(out/'completion.json', dict(complete=True, runs=len(results), all_records_reconstructed=True,
         simulation_runs=0, homology_precision_recall_available=False, fingerprints_unchanged=True))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dataset', type=pathlib.Path, required=True)
    parser.add_argument('--output', type=pathlib.Path, required=True)
    parser.add_argument('--binary', type=pathlib.Path, required=True)
    parser.add_argument('--distance-binary', type=pathlib.Path, required=True)
    parser.add_argument('--threads', type=int, default=128)
    parser.add_argument('--batch', type=int, default=32)
    parser.add_argument('--timeout', type=int, default=900)
    parser.add_argument('--memory-gib', type=float, default=32)
    parser.add_argument('--checks-only', action='store_true', help='Only real-record input/expansion/KSSD interface checks')
    run(parser.parse_args())
