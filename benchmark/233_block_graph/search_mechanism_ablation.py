"""Bounded, predeclared search-budget ablations on the now-development ALF case.

No truth enters construction. Keep BinDash, postings, anchor density, acceptance,
terminal checks and graph submission fixed. Unlimited means all *generated*
candidates, not exhaustive homology search. Never overwrite prior experiments.
"""
import argparse
import csv
import datetime
import gzip
import json
import pathlib
import sys

from external_benchmark import dump, environment, legacy_command, measured, sha
from public_alf_compare import score_maps
from real_graph_compare import expected_records, native, require, rows

HERE = pathlib.Path(__file__).resolve().parent
ARMS = {
    'baseline': {},
    'all_sketch_candidates': {'--sketch-candidates': '0'},
    'all_generated_chains': {'--candidates': '4294967295'},
    'both_budgets_removed': {'--sketch-candidates': '0', '--candidates': '4294967295'},
}


def replace_flags(flags, changes):
    result = list(flags)
    for key, value in changes.items():
        if value is None:
            require(key.startswith('--') and key not in result, 'invalid added flag: '+key)
            result.append(key)
            continue
        require(key in result, 'unknown changed option: ' + key)
        result[result.index(key) + 1] = str(value)
    return result


def evaluate_graph(graph, dataset, truth, binary, out):
    audit = measured([sys.executable, str(HERE/'audit.py'), str(graph), '--genomes',
                      str(len(expected_records(dataset)))], out/'reconstruction',
                     environment('external', binary, 128), 600, 16)
    require(audit['status'] == 'success', 'independent reconstruction failed')
    mapping, structure = native(graph, expected_records(dataset))
    quality = score_maps(truth, mapping)
    dump(out/'quality.json', quality)
    dump(out/'structure.json', structure)
    with gzip.open(out/'coordinates.json.gz', 'wt', compresslevel=1) as f:
        json.dump(mapping, f, separators=(',', ':'))
    metrics = {r['metric']: float(r['value']) for r in rows(graph/'metrics.tsv')}
    dump(out/'metrics.json', metrics)
    return quality['totals'], structure, metrics


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--baseline', required=True, type=pathlib.Path)
    p.add_argument('--output', required=True, type=pathlib.Path)
    p.add_argument('--resume', action='store_true', help='Reuse completed arms after a harness interruption')
    p.add_argument('--arms-file', type=pathlib.Path, help='Predeclared JSON arms and hypothesis; null values add boolean flags')
    a = p.parse_args()
    base, out = a.baseline.resolve(), a.output.resolve()
    out.mkdir(parents=True, exist_ok=a.resume)
    frozen = json.loads((base/'protocol.json').read_text())
    dataset = base/'dataset'
    custom=json.loads(a.arms_file.read_text()) if a.arms_file else None
    arms=custom['arms'] if custom else ARMS
    require(arms.get('baseline')=={},'an unchanged baseline is required')
    binary = base/'frozen/native'
    require(sha(binary) == frozen['frozen_binaries']['native']['sha256'], 'binary changed')
    protocol = dict(created=datetime.datetime.now().astimezone().isoformat(),
                    dataset_role='PAM3 is now development/diagnostic data, NOT independent validation of any ensuing change',
                    binary=str(binary), binary_sha256=sha(binary),
                    input_sha256=sha(dataset/'input.fa'),
                    truth_sha256=sha(dataset/'truth_coordinates.json.gz'),
                    baseline_flags=frozen['native_flags'], arms=arms,
                    constraints='No change to bins, postings, minimum length, anchor density, acceptance, terminal guard or graph submission',
                    interpretation=custom['hypothesis'] if custom else 'Single-factor contrasts and their interaction; all sketch candidates still require a retained shared sketch feature; all chains still subject to chain-generation heuristics',
                    stop_rule='Run the predeclared arms once, at most 600 seconds / 16 GiB each; no automatic parameter sweep',
                    speed_note='One timing per arm, not a performance significance estimate',
                    future_validation='Freeze any proposed mechanism before scoring untouched public cases; retain and report negative outcomes')
    if a.resume:
        previous = json.loads((out/'protocol.json').read_text())
        require(all(previous[k] == protocol[k] for k in protocol if k != 'created'),
                'resumed protocol differs')
    else:
        dump(out/'protocol.json', protocol)
    with gzip.open(dataset/'truth_coordinates.json.gz', 'rt') as f:
        truth = json.load(f)
    summary = {}
    for name, changes in arms.items():
        arm = out/name
        arm.mkdir(exist_ok=a.resume)
        command = legacy_command([str(binary), '-i', str(dataset/'input.list'), '-o', str(arm/'graph'),
                   *replace_flags(frozen['native_flags'], changes)])
        print(json.dumps(dict(starting=name)), flush=True)
        if a.resume and (arm/'build/result.json').exists():
            require(json.loads((arm/'build/command.json').read_text()) == command, 'resumed command differs')
            result = json.loads((arm/'build/result.json').read_text())
        else:
            result = measured(command, arm/'build', environment('native', binary, 128), 600, 16)
        if result['status'] != 'success':
            summary[name] = {'status': result['status']}
        else:
            if a.resume and (arm/'metrics.json').exists():
                require(json.loads((arm/'reconstruction/result.json').read_text())['status'] == 'success',
                        'resumed reconstruction failed')
                quality = json.loads((arm/'quality.json').read_text())['totals']
                structure = json.loads((arm/'structure.json').read_text())
                metrics = json.loads((arm/'metrics.json').read_text())
            else:
                quality, structure, metrics = evaluate_graph(arm/'graph', dataset, truth, binary, arm)
            summary[name] = dict(status='success', **quality,
                construct_seconds=result['gnu_wall_seconds'],
                peak_rss_gib=int(result['time']['Maximum resident set size (kbytes)'])/2**20,
                blocks=structure['blocks'], block_n50=structure['block_length_n50'],
                alignments=metrics['alignment_calls'], aligned_bases=metrics['alignment_input_bases'],
                exact_reconstruction=True)
        dump(out/'summary.json', summary)
        print(json.dumps(dict(arm=name, result=summary[name])), flush=True)
    old = json.loads((base/'native_quality.json').read_text())['totals']
    require(all(summary['baseline'].get(k) == v for k, v in old.items()),
            'baseline quality differs from frozen original run')
    fields = ['arm', *summary['baseline'].keys()]
    with (out/'summary.tsv').open('x') as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        for name, result in summary.items():
            writer.writerow(dict(arm=name, **result))


if __name__ == '__main__':
    main()
