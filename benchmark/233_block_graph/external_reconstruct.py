"""Stream PGGB GFA paths through ODGI; check every original-contig digest.

No reconstructed FASTA is written and only one FASTA line is held at a time.
This is a full reconstruction check, not a homology-quality evaluation.
"""
import argparse
import csv
import hashlib
import json
import pathlib
import subprocess


def check_fasta(stream, expected):
    seen, name, length, bases = set(), None, 0, 0
    digest = hashlib.sha256()

    def finish():
        if name is not None:
            if name in seen or name not in expected:
                raise ValueError(f'unexpected or duplicate path: {name}')
            if (length, digest.hexdigest()) != expected[name]:
                raise ValueError(f'reconstructed path differs: {name}')
            seen.add(name)

    for line in stream:
        if line.startswith(b'>'):
            finish()
            name = line[1:].split()[0].decode()
            digest, length = hashlib.sha256(), 0
        else:
            if name is None:
                raise ValueError('sequence before header')
            sequence = b''.join(line.split()).upper()
            digest.update(sequence)
            length += len(sequence)
            bases += len(sequence)
    finish()
    if seen != set(expected):
        raise ValueError(f'missing {len(set(expected) - seen)} input paths')
    return dict(reconstructed=True, contigs=len(seen), bases=bases, method='all path lengths and SHA256 digests')


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--odgi', required=True)
    p.add_argument('--graph', required=True)
    p.add_argument('--dataset', required=True)
    p.add_argument('--threads', type=int, default=128)
    a = p.parse_args()
    expected = {}
    with (pathlib.Path(a.dataset) / 'contigs.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            if row['name'] in expected:
                raise ValueError('duplicate input name')
            expected[row['name']] = (int(row['length']), row['sha256'])
    subprocess.run([a.odgi, 'validate', '-i', a.graph, '-t', str(a.threads)], check=True)
    proc = subprocess.Popen([a.odgi, 'paths', '-i', a.graph, '-f', '-t', str(a.threads)], stdout=subprocess.PIPE)
    try:
        result = check_fasta(proc.stdout, expected)
        result['path_topology_validated'] = True
        proc.stdout.close()
        if proc.wait():
            raise ValueError('ODGI path extraction failed')
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait()
    print(json.dumps(result))


if __name__ == '__main__':
    main()
