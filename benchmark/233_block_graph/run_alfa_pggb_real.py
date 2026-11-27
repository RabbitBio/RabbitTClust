"""Pinned real-record external comparison; never tunes against observed quality.

Stages run sequentially so the 128-thread competitors do not compete with each
other. Resource budgets apply only to our own process groups. Existing results
are not overwritten. The prepared FASTA is common to all four tool families.
"""
import argparse
import json
import pathlib
import shutil
import subprocess
import time

from external_benchmark import ROOT, dump, environment, measured, sha


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--output', required=True)
    p.add_argument('--threads', type=int, default=128)
    p.add_argument('--timeout', type=int, default=7200)
    p.add_argument('--memory-gib', type=int, default=96)
    a = p.parse_args()
    out = pathlib.Path(a.output).resolve()
    out.mkdir(parents=True, exist_ok=False)
    base = ROOT / 'benchmark/233_block_graph'
    tools = base / 'external_20261126/tools'
    source = tools / 'AlfaPang'
    binary = source / 'build/AlfaPang'
    pggb_source = tools / 'pggb-source-0.7.4'
    bindir = tools / 'pggb-env/bin'
    original = base / 'external_20261126/single100/input.fa'
    assert sha(original) == 'bfa77632209aad1fe0b64690cb9364a91e6f5ba992a0e5f004a3b7b62ff50f7d'
    env = environment('external', bindir / 'pggb', a.threads)
    git = lambda d, *args: subprocess.check_output(['git', '-C', str(d), *args], text=True).strip()
    versions = {}
    for name, arg in [('pggb', '--version'), ('smoothxg', '--version'),
                      ('gfaffix', '--version'), ('wfmash', '--version'),
                      ('seqwish', '--version'), ('odgi', 'version')]:
        r = subprocess.run([str(bindir/name), arg], env=env, capture_output=True, text=True)
        versions[name] = dict(returncode=r.returncode, stdout=r.stdout, stderr=r.stderr,
                              executable_sha256=sha(bindir/name))
    protocol = dict(input=str(original), fasta_sha256=sha(original), records=100,
        sequence_unit='each FASTA record; identical fixed order, no reselection',
        source=dict(alfapang_commit=git(source, 'rev-parse', 'HEAD'),
                    alfapang_submodules=git(source, 'submodule', 'status', '--recursive'),
                    alfapang_binary_sha256=sha(binary),
                    pggb_commit=git(pggb_source, 'rev-parse', 'HEAD'),
                    pggb_source_script_sha256=sha(pggb_source/'pggb'),
                    pggb_installed_script_sha256=sha(bindir/'pggb')),
        versions=versions, threads=a.threads, memory_budget_gib=a.memory_gib,
        timeout_seconds_per_arm=a.timeout,
        alfapang_k=47, alfapang_k_rationale='official E. coli README example, frozen without outcome tuning; not a reproduction of the paper data',
        alfapang_plus='README smoothxg -r 100 -V with default smoothing parameters, then gfaffix; threads explicit',
        pggb='v0.7.4, -n 100 -p 95 -v; sparse -x auto and full default mapping separately',
        accounting='start from the same prepared FASTA; required faidx included; writing included; source build, provenance, evaluation and optional storage gzip excluded',
        quality='cross-record original-coordinate position pairs; identical strand-normalized ACGT only for all graph types; no absolute accuracy truth',
        reconstruction='original character identity and IUPAC-to-N identity reported separately',
        native_and_pangraph='reuse completed frozen original-order single100 runs; no rerun or retuning',
        planned_arms=['AlfaPang raw', 'AlfaPang+ README pipeline', 'PGGB sparse auto', 'PGGB full'])
    dump(out/'protocol.json', protocol)
    stages = {}
    def run(name, cmd, timeout=None):
        print(json.dumps(dict(starting=name, command=list(map(str, cmd)))), flush=True)
        result = measured(list(map(str, cmd)), out/name, env,
                          a.timeout if timeout is None else max(1, timeout), a.memory_gib)
        stages[name] = result
        dump(out/'stages.json', stages)
        print(json.dumps(dict(finished=name, result=result)), flush=True)
        return result
    raw = out/'alfapang.raw.gfa'
    r = run('alfapang_raw', [binary, original, raw, '47'])
    if r['status'] == 'success':
        remaining = a.timeout-r['runner_wall_seconds']
        (out/'alfa_tmp').mkdir()
        r = run('alfapang_smooth', [bindir/'smoothxg', '-g', raw, '-r', '100', '-V',
                '-t', a.threads, '-T', a.threads, '-b', out/'alfa_tmp', '-o', out/'alfapang.smooth.gfa'], remaining)
        remaining -= r['runner_wall_seconds']
        if r['status'] == 'success' and remaining > 0:
            run('alfapang_affix', [bindir/'gfaffix', out/'alfapang.smooth.gfa',
                '-p', a.threads, '-o', out/'alfapang.plus.gfa'], remaining)
    # Task-private input: faidx may create files next to its input.
    start = time.monotonic()
    shutil.copyfile(original, out/'input.fa')
    dump(out/'input_copy.json', dict(seconds=time.monotonic()-start,
                                    bytes=original.stat().st_size, charged=False,
                                    reason='benchmark isolation copy, no input transformation'))
    index = run('pggb_faidx', [bindir/'samtools', 'faidx', out/'input.fa'])
    if index['status'] == 'success':
        for arm, extra in [('pggb_sparse', ['-x', 'auto']), ('pggb_full', [])]:
            run(arm, [bindir/'pggb', '-i', out/'input.fa', '-o', out/(arm+'_graph'),
                      '-t', a.threads, '-T', a.threads, '-n', '100', '-p', '95', '-v', *extra],
                a.timeout-index['runner_wall_seconds'])
    dump(out/'finished.json', dict(stages={k:v['status'] for k,v in stages.items()}))


if __name__ == '__main__':
    main()
