"""Reproducible real-graph coalescing, reconstruction and all-position audit."""
import argparse
import json
import pathlib
import shutil
import sys
from external_benchmark import dump, sha
from real_graph_compare import require
from real_pair_diagnose import execute


def main(a):
    require(not a.output.exists(), 'refuse existing run')
    a.output.mkdir(parents=True)
    here = pathlib.Path(__file__).resolve().parent
    command = [str(a.binary.resolve()), '--coalesce', str(a.source.resolve()), '-o', str((a.output/'graph').resolve()), '-t', str(a.threads)]
    execute(command, a.output, 'coalescing')
    execute([sys.executable, '-B', str(here/'audit.py'), str((a.output/'graph').resolve()), '--genomes', '100'], a.output, 'reconstruction')
    execute([sys.executable, '-B', str(here/'verify_coalescing.py'), '--source', str(a.source.resolve()),
             '--graph', str((a.output/'graph').resolve()), '--before-coordinates', str((a.before/'coordinates.json.gz').resolve()),
             '--dataset', str(a.dataset.resolve()), '--output', str((a.output/'verification').resolve())], a.output, 'columns')
    old = json.loads((a.before/'structure.json').read_text())
    new = json.loads((a.output/'verification/structure.json').read_text())
    verification = json.loads((a.output/'verification/verification.json').read_text())
    metrics = dict(line.rstrip('\n').split('\t') for line in (a.output/'graph/metrics.tsv').read_text().splitlines()[1:])
    def sizes(path):
        core = sum((path/name).stat().st_size for name in ('blocks.fa.gz','intervals.tsv.gz'))
        total = sum(f.stat().st_size for f in path.iterdir() if f.is_file())
        return dict(core_gzip_bytes=core, all_graph_files_bytes=total)
    source = a.output/'source_snapshot'; source.mkdir()
    root = here.parents[1]
    for path in [pathlib.Path(__file__).resolve(), here/'verify_coalescing.py', here/'real_graph_compare.py',
                 here/'audit.py', here/'external_benchmark.py', here/'real_pair_diagnose.py',
                 root/'src/block_graph.cpp',root/'src/block_graph_coalesce.inc',root/'src/block_graph.h',root/'src/block_graph_main.cpp']:
        shutil.copy2(path,source/path.name)
    result = dict(before=old,after=new,before_sizes=sizes(a.source),after_sizes=sizes(a.output/'graph'),
        metrics=metrics,verification=verification,full_reconstruction=json.loads((a.output/'reconstruction.stdout').read_text()),
        binary_sha256=sha(a.binary),source_sha256={p.name:sha(p) for p in source.iterdir()},
        original_order=True,retrieval_parameters_changed=False,quality_truth=False,
        interpretation='Strict lossless compaction. All pair correspondences and previous PanGraph agreement fractions are unchanged. Audit costs are separate from coalescing time.')
    dump(a.output/'result.json',result)
    print(json.dumps({k:result[k] for k in ('before_sizes','after_sizes','metrics','verification')}),flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('source','dataset','before','binary','output'): p.add_argument('--'+name,type=pathlib.Path,required=True)
    p.add_argument('--threads',type=int,default=128)
    main(p.parse_args())
