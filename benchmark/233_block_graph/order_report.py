"""Audit an order matrix and charge the COMPLETE ordering CLI to construction.

The matrix's ordering_seconds is the inner algorithm timer. GNU time additionally
charges Python startup and JSON serialization; keep both, but use the latter for
end-to-end comparisons. Evaluator-only truth remapping is not construction work.
"""
import argparse
import csv
import json
import pathlib
import statistics

from external_benchmark import dump
from order_ablation import SEEDS, RANDOM_SEEDS, analyze


def audit(folder):
    rows = json.loads((folder/'summary.json').read_text())
    expected = {(s, o, b) for s in SEEDS for o in ['original', 'mst'] +
                [f'random{r}' for r in RANDOM_SEEDS] for b in [1, 32]}
    actual = {(r['seed'], r['order'], r['batch']) for r in rows}
    if actual != expected or len(rows) != len(expected):
        raise ValueError('incomplete or duplicate matrix')
    for r in rows:
        quality = json.loads((pathlib.Path(r['case'])/'quality.json').read_text())
        if not quality['reconstructed']:
            raise ValueError('reconstruction failed')
        order = r['order']
        if order == 'original':
            r['ordering_process_seconds'] = 0
        else:
            resources = json.loads((folder/f'{r["seed"]}_{order}_ordering'/'resources.json').read_text())
            if resources['status'] != 'success':
                raise ValueError('failed ordering process')
            r['ordering_process_seconds'] = resources['gnu_wall_seconds']
        r['build_plus_order_seconds'] = r['graph_seconds'] + r['ordering_process_seconds']
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('matrix')
    a = p.parse_args()
    folder = pathlib.Path(a.matrix).resolve()
    for name in ['full_summary.json', 'full_summary.tsv', 'full_analysis.json']:
        if (folder/name).exists(): raise FileExistsError(folder/name)
    rows = audit(folder)
    dump(folder/'full_summary.json', rows)
    with (folder/'full_summary.tsv').open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader(); writer.writerows(rows)
    results = analyze(rows)
    results['timing_note'] = __doc__
    dump(folder/'full_analysis.json', results)
    for entry in results['aggregates']:
        print(json.dumps(entry))
    print('MST vs random:')
    for entry in results['per_seed_mst_vs_random']: print(json.dumps(entry))
    print('Original 8-seed paired baseline:')
    for r in rows:
        if r['order'] == 'original':
            print(f'| {r["seed"]} | {r["batch"]} | {100*r["precision"]:.4f} | '
                  f'{100*r["recall"]:.4f} | {100*r["f1"]:.4f} | '
                  f'{r["recall_b1_minus_b32_pp"]:+.4f} | {r["representatives"]} | '
                  f'{r["blocks"]} | {r["compressed_payload_bytes"]/1024:.2f} | '
                  f'{r["terminal_trimmed"]}/{r["terminal_rejected"]} |')
    print('Order overhead:')
    for kind in ['mst', 'random']:
        subset = [r for r in rows if r['order'].startswith(kind) and r['batch'] == 32]
        print(kind, {key: (min(r[key] for r in subset), statistics.median(r[key] for r in subset),
                          max(r[key] for r in subset))
                     for key in ['ordering_seconds', 'ordering_process_seconds', 'ordering_rss_kib']})


if __name__ == '__main__':
    main()
