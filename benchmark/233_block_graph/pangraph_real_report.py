"""Collate completed same-data real-record PanGraph/native comparisons.

No timeout is treated as a completed build or a speed ratio. Agreement with
PanGraph is not truth-based accuracy. Timings start from prepared input FASTA.
"""
import argparse
import csv
import json
import pathlib

from external_benchmark import dump, sha


def read(path):
    return json.loads(path.read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pangraph-run', type=pathlib.Path, required=True)
    parser.add_argument('--native-run', type=pathlib.Path, required=True)
    parser.add_argument('--agreement-directory', default='coordinate_agreement',
                        help='Relative analysis directory; default retains the predeclared pair sample')
    parser.add_argument('--report-stem', default='comparison')
    a = parser.parse_args()
    p, native = a.pangraph_run.resolve(), a.native_run.resolve()
    result = read(p/'result.json')
    provenance = read(p/'provenance.json')
    native_meta = read(native/'experiment.json')
    assert provenance['dataset_metadata']['fasta_sha256'] == native_meta['dataset_metadata']['fasta_sha256']
    if result['status'] != 'success':
        dump(p/(a.report_stem+'.json'), dict(complete=False, pangraph_status=result['status'],
             reason='A complete graph and verified reconstruction are required; no speedup ratio computed.'))
        return
    pan_stats = read(p/'analysis_pangraph'/'structure.json')
    assert pan_stats['independent_reconstruction_passed']
    agreement = read(p/a.agreement_directory/'summary.json')
    assert provenance['arguments']['threads'] == native_meta['threads'] == 128
    names = dict(original='本方法：原序', kssd_dr3_nn='本方法：KSSD dr3近邻',
                 kssd_dr2_nn='本方法：KSSD dr2近邻', kssd_dr3_mst='本方法：KSSD dr3 MST',
                 kssd_dr2_mst='本方法：KSSD dr2 MST')
    rows = []
    def cpu_cores(timing):
        return (float(timing['time']['User time (seconds)'])+float(timing['time']['System time (seconds)']))/timing['gnu_wall_seconds']
    for row in read(native/'summary.json'):
        kind = row['order']; stats = read(p/('analysis_native_'+kind)/'structure.json')
        timing = read(native/kind/'build'/'result.json')
        actual = agreement['comparisons']['analysis_native_'+kind]
        assert stats['records'] == pan_stats['records'] and stats['input_bases'] == pan_stats['input_bases']
        assert stats['source_mapping_sha256'] == pan_stats['source_mapping_sha256']
        assert row['full_reconstruction']
        rows.append(dict(method=names[kind], order=kind, build_seconds=row['graph_seconds'],
             prepared_input_pipeline_seconds=row['total_seconds'],
             graph_rss_gib=row['graph_peak_rss_kib']/1048576,
             guide_rss_gib=read(native/f"kssd_dr{row['drlevel']}"/'sketch_summary.json')['peak_rss_kib']/1048576 if row['drlevel'] else 0,
             mean_cpu_cores=cpu_cores(timing), gzip_payload_mib=row['gzip_bytes']/1048576,
             blocks=stats['blocks'], consensus_bases=stats['consensus_bases'],
             block_median_bp=stats['block_length_median'], block_n50_bp=stats['block_length_n50'],
             below100_fraction=stats['blocks_below_100']/stats['blocks'],
             path_visits=stats['path_visits_total'], path_visits_median=stats['path_visits_median'],
             shared_input_base_fraction=stats['original_bases_in_shared_blocks_fraction'],
             all_sequences_reconstructed=True, **actual))
    pan = dict(method='PanGraph 1.4.0', order='default_neighbor_joining', build_seconds=result['gnu_wall_seconds'],
        prepared_input_pipeline_seconds=result['gnu_wall_seconds'],
        graph_rss_gib=int(result['time']['Maximum resident set size (kbytes)'])/1048576,
        guide_rss_gib=None, mean_cpu_cores=cpu_cores(result), gzip_payload_mib=result['graph_output_bytes']/1048576,
        blocks=pan_stats['blocks'], consensus_bases=pan_stats['consensus_bases'],
        block_median_bp=pan_stats['block_length_median'], block_n50_bp=pan_stats['block_length_n50'],
        below100_fraction=pan_stats['blocks_below_100']/pan_stats['blocks'],
        path_visits=pan_stats['path_visits_total'], path_visits_median=pan_stats['path_visits_median'],
        shared_input_base_fraction=pan_stats['original_bases_in_shared_blocks_fraction'],
        all_sequences_reconstructed=True,
        **{k: None for k in ['candidate_pairs', 'pangraph_pairs', 'common_pairs', 'candidate_only', 'pangraph_only',
                            'candidate_supported_fraction', 'pangraph_covered_fraction', 'jaccard', 'dice']})
    rows.append(pan)
    output = dict(complete=True, records=pan_stats['records'], input_bases=pan_stats['input_bases'],
         input_fasta_sha256=provenance['dataset_metadata']['fasta_sha256'], rows=rows,
         coordinates=agreement, pangraph_version=provenance['version'],
         pangraph_binary_sha256=provenance['binary_sha256'], graph_sha256=sha(p/'graph.json.gz'),
         native_source_snapshot=str(native/'snapshot'),
         report_driver_sha256=sha(__file__),
         hardware=read(p/'hardware.json') if (p/'hardware.json').exists() else None,
         interpretation=[
           'Real E. coli single-record assemblies; not all independently certified complete chromosomes.',
           'One record per input unit in both tools; linear, unchanged sequences, 128 configured threads, built-in verification enabled.',
           'Native local Sketch is BinDash64; KSSD k20/subk6/dr2 or dr3 only orders input records.',
           'Native matching min128, identity.95, max128edits, rescue8, terminal64/.8; PanGraph default minimap2/asm10, minblock100, alpha100, beta10.',
           'Prepared-input pipeline = complete guide/sketch/index/distance + reordered input writing + graph build/export; PanGraph guide work is inside build.',
           'Historical common dataset conversion and independent audits are excluded from both build timings. Native original order includes an avoidable copy from the order harness.',
           'Shared-machine single runs in separate time windows; graph peak RSS not simultaneous process-tree peak. 128 jobs is not 128 effective cores.',
           'Output formats differ: native compressed interval graph versus PanGraph compressed JSON; size is not an information-equivalence or accuracy test.',
           'Block median/N50 are representation fragmentation, not accuracy; final native cuts may be below min matching length.',
           (f"Coordinate agreement is over all {agreement['record_pairs']} distinct real-record pairs, NOT truth-based precision/recall."
            if agreement.get('exhaustive') else
            f"Coordinate agreement is over the predeclared {agreement['record_pairs']} real-record pairs covering all 100 records, not all 4950 pairs and NOT truth-based precision/recall."),
           'Consensus insertion bases reconstruct exactly but are not implicitly paired between members. Repeats retain all cross-record copies.',
           'No simulated/stress genomes were generated or benchmarked in this comparison. No 1000/10000 PanGraph result is implied.'
         ])
    dump(p/(a.report_stem+'.json'), output)
    with (p/(a.report_stem+'.tsv')).open('w') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t')
        writer.writeheader(); writer.writerows(rows)
    print('| 方法 | 构图/s | 含排序和重排/s | 构图峰值/GiB | gzip/MiB | 块数 | 块长中位数/bp | N50/bp |')
    print('|---|---:|---:|---:|---:|---:|---:|---:|')
    for r in rows:
        print(f"| {r['method']} | {r['build_seconds']:.2f} | {r['prepared_input_pipeline_seconds']:.2f} | "
              f"{r['graph_rss_gib']:.3f} | {r['gzip_payload_mib']:.2f} | {r['blocks']:,} | "
              f"{r['block_median_bp']:g} | {r['block_n50_bp']:,} |")
    print('\n| 方法 | 本方法对应获PanGraph支持/% | 覆盖PanGraph对应/% | 对应集合Jaccard/% |')
    print('|---|---:|---:|---:|')
    for r in rows[:-1]:
        print(f"| {r['method']} | {100*r['candidate_supported_fraction']:.4f} | "
              f"{100*r['pangraph_covered_fraction']:.4f} | {100*r['jaccard']:.4f} |")


if __name__ == '__main__':
    main()
