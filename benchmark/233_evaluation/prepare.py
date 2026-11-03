import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess

REPO = Path(__file__).resolve().parents[2]
ROOT = REPO.parent / 'experiments/RabbitTClust_233_20261102'
DATA = ROOT / 'data'
DATA.mkdir(parents=True, exist_ok=True)

def truth(path):
    values = {}
    duplicate = 0
    with Path(path).open() as stream:
        rows = csv.reader(stream, delimiter='\t')
        next(rows)
        for row in rows:
            if not row:
                continue
            key, label = row[:2]
            if key in values:
                duplicate += 1
                if values[key] != label:
                    raise ValueError(f'Conflicting truth: {path} {key}')
            values[key] = label
    return values, duplicate

species_path = Path('/home/bigssd/zt/ref/233_species_groundtruth')
genus_path = Path('/home/bigssd/zt/ref/233_genus_groundtruth')
species, species_duplicates = truth(species_path)
genus, genus_duplicates = truth(genus_path)
rows = []
seen = set()
errors = []
for index, line in enumerate((REPO / '233.list').read_text().splitlines()):
    text = line.strip()
    if not text:
        errors.append(f'Empty list entry {index}')
        continue
    path = Path(text)
    if not path.is_absolute():
        path = REPO / path
    match = re.search(r'GC[AF]_\d+\.\d+', path.name)
    if match is None:
        errors.append(f'No accession: {text}')
        continue
    accession = match.group()
    if accession in seen or not path.is_file() or accession not in species or accession not in genus:
        errors.append(f'Duplicate, missing file or missing truth: {accession} {path}')
        continue
    seen.add(accession)
    fold = int(hashlib.sha256(('rtc233-genus-split-v1:' + genus[accession]).encode()).hexdigest()[:8], 16) % 10
    split=('validation' if fold < 3 else 'calibration') if genus[accession].isdigit() and int(genus[accession])>0 else 'unclassified'
    rows.append((index, str(path), accession, species[accession], genus[accession], path.stat().st_size, split))
if errors:
    (DATA / 'audit_errors.json').write_text(json.dumps(errors, indent=2))
    raise RuntimeError(f'{len(errors)} input errors; see audit_errors.json')
with (DATA / 'manifest.tsv').open('w', newline='') as stream:
    writer = csv.writer(stream, delimiter='\t')
    writer.writerow(['index', 'path', 'accession', 'species', 'genus', 'bytes', 'split'])
    writer.writerows(rows)
(DATA / 'genomes.absolute.list').write_text(''.join(row[1] + '\n' for row in rows))
hashes = {str(p): hashlib.sha256(p.read_bytes()).hexdigest() for p in [REPO / '233.list', species_path, genus_path, Path(__file__).with_name('PROTOCOL.md')]}
report = {'genomes': len(rows), 'input_bytes': sum(row[5] for row in rows),
          'species': len({r[3] for r in rows if r[3].isdigit() and int(r[3])>0}),
          'genera': len({r[4] for r in rows if r[4].isdigit() and int(r[4])>0}),
          'unclassified_genus_genomes':sum(r[6]=='unclassified' for r in rows),
          'calibration_genomes': sum(r[6] == 'calibration' for r in rows),
          'validation_genomes': sum(r[6] == 'validation' for r in rows),
          'truth_duplicate_rows': {'species': species_duplicates, 'genus': genus_duplicates},
          'input_sha256': hashes, 'affinity_cpus': sorted(os.sched_getaffinity(0)),
          'git_head': subprocess.check_output(['git','rev-parse','HEAD'], cwd=REPO, text=True).strip(),
          'submodules': subprocess.check_output(['git','submodule','status','--recursive'], cwd=REPO, text=True)}
(DATA / 'audit.json').write_text(json.dumps(report, indent=2) + '\n')
print(json.dumps({k: v for k, v in report.items() if k not in ('input_sha256','affinity_cpus','submodules')}, indent=2))
