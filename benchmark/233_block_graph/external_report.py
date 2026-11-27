"""Collate completed, failed and budget-limited trials without inventing speedups."""
import argparse
import json
import os
import pathlib


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('root')
    p.add_argument('--output', required=True)
    a = p.parse_args()
    root, output = pathlib.Path(a.root).resolve(), pathlib.Path(a.output)
    if output.exists():
        raise FileExistsError(output)
    rows, qualities, results, quality_files = [], [], [], []
    for directory, dirs, files in os.walk(root):
        dirs[:] = [d for d in dirs if d not in ('tools', 'graph', '__pycache__')]
        for name in files:
            path = pathlib.Path(directory) / name
            if name == 'result.json':
                results.append(path)
            elif name.startswith('quality') and name.endswith('.json'):
                quality_files.append(path)
    for path in sorted(results):
        if not (path.parent / 'provenance.json').exists():
            continue
        result = json.loads(path.read_text())
        provenance = json.loads((path.parent / 'provenance.json').read_text())
        timing = result.get('time', {})
        gnu_wall = result.get('gnu_wall_seconds')
        if gnu_wall is None and 'Elapsed (wall clock) time (h:mm:ss or m:ss)' in timing:
            gnu_wall = 0
            for part in timing['Elapsed (wall clock) time (h:mm:ss or m:ss)'].split(':'):
                gnu_wall = gnu_wall * 60 + float(part)
        success = result['status'] == 'success'
        verification_seconds = result.get('external_verification', {}).get('gnu_wall_seconds', 0)
        affinity_bad = provenance['tool'] == 'pggb' and provenance['environment'].get('OMP_PROC_BIND') == 'spread'
        meta = provenance['dataset_metadata']
        rows.append(dict(case=str(path.parent.relative_to(root)), tool=provenance['tool'],
                         genomes=meta['genomes'], contigs=meta['contigs'], bases=meta['bases'],
                         threads=provenance['arguments']['threads'], status=result['status'],
                         performance_eligible=success and not affinity_bad,
                         performance_exclusion='exploratory PGGB run with inherited single-CPU thread affinity; superseded by unbound rerun' if affinity_bad else None,
                         build_seconds=gnu_wall if success else None,
                         observed_attempt_seconds=result.get('runner_wall_seconds'),
                         input_conversion_seconds=result.get('input_conversion_seconds', 0),
                         input_index_seconds=result.get('input_index_seconds', 0),
                         external_verification_seconds=verification_seconds,
                         complete_total_seconds=(gnu_wall + result.get('input_conversion_seconds', 0) + result.get('input_index_seconds', 0) + verification_seconds) if success and gnu_wall is not None else None,
                         peak_rss_gib=float(timing['Maximum resident set size (kbytes)']) / 1048576 if 'Maximum resident set size (kbytes)' in timing else None,
                         sampled_process_tree_peak_rss_gib=result.get('sampled_process_tree_peak_rss_kib', 0) / 1048576,
                         graph_output_bytes=result.get('graph_output_bytes'),
                         export_seconds=result.get('native_metrics', {}).get('export_paths_seconds'),
                         quality_files=[str(p.relative_to(root)) for p in sorted(path.parent.glob('quality*.json'))]))
    for path in sorted(quality_files):
        data = json.loads(path.read_text())
        if 'precision' in data:
            qualities.append(dict(case=str(path.parent.relative_to(root)), source=str(path.relative_to(root)), **data))
    output.write_text(json.dumps(dict(cases=rows, quality=qualities, caveats=[
        'Sequential single trials on shared hardware; no statistical speedup or scaling claim.',
        'Assembly and FASTA-record counts differ; single100 is a distinct unfragmented subset, not a prefix.',
        'Native compact paths, Pangraph compressed JSON and PGGB GFA have different representations.',
        'Failure or timeout is not a completed build; its observed wall time is not a runtime estimate.',
        'Quality configuration and homology relation must match before comparing speed at accuracy.',
        'PGGB GFA shared-node recall is not equivalent to homology-column recall; MAF requires validation.',
        'GNU time peak is maximum child RSS; sampled process-tree sum is a separate conservative budget metric.',
    ]), indent=2) + '\n')
    for row in rows:
        print(row['case'], row['status'], row['complete_total_seconds'], row['peak_rss_gib'])


if __name__ == '__main__':
    main()
