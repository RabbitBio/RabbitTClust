"""Select actual 233.list inputs using species ground truth, without taxonomy leakage into construction."""
import argparse
import collections
import csv
import json
import pathlib

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--list',default='233.list')
    p.add_argument('--truth',default='/home/bigssd/zt/233_species_groundtruth')
    p.add_argument('--output',required=True)
    p.add_argument('--count',type=int,default=10000)
    a=p.parse_args(); out=pathlib.Path(a.output);out.mkdir(parents=True,exist_ok=False)
    labels={};names={}
    with open(a.truth) as f:
        for row in csv.DictReader(f,delimiter='\t'):
            accession=row['assembly_accession'];species=row['species_taxid']
            if accession in labels and labels[accession]!=species:raise ValueError('conflicting species: '+accession)
            labels[accession]=species;names.setdefault(species,row['organism_name'])
    groups=collections.defaultdict(list); entries=[];missing=[];seen=set()
    for line in pathlib.Path(a.list).read_text().splitlines():
        if not line or line.startswith('#'):continue
        path=pathlib.Path(line)
        if not path.exists():path=pathlib.Path(a.list).parent/path
        if not path.is_file():raise FileNotFoundError(path)
        accession='_'.join(path.name.split('_')[:2])
        if accession in seen:raise ValueError('duplicate assembly in input: '+accession)
        seen.add(accession);path=str(path.absolute());species=labels.get(accession)
        entries.append((path,accession,species))
        if species is None:missing.append(accession)
        else:groups[species].append((path,accession,species))
    ranked=sorted(groups,key=lambda s:(-len(groups[s]),s));chosen=ranked[0]
    subsets={'first10000':entries[:a.count],'same_species10000':groups[chosen][:a.count]}
    for name,subset in subsets.items():
        (out/(name+'.list')).write_text(''.join(row[0]+'\n' for row in subset))
        with (out/(name+'.tsv')).open('w') as f:
            writer=csv.writer(f,delimiter='\t');writer.writerow(['path','assembly_accession','species_taxid']);writer.writerows(subset)
    report={'input_list':str(pathlib.Path(a.list).absolute()),'ground_truth':a.truth,'input_count':len(entries),
            'matched_labels':len(entries)-len(missing),'missing_labels':missing,'species_count':len(groups),
            'selected_species_taxid':chosen,'selected_species_name_example':names[chosen],
            'selected_species_available':len(groups[chosen]),'selected_species_count':len(subsets['same_species10000']),
            'selection':'largest species by matching accession; preserve 233.list order; labels used for selection only',
            'first10000_species_count':len(set(r[2] for r in subsets['first10000'])),
            'top_species':[(s,len(groups[s]),names[s]) for s in ranked[:10]]}
    (out/'selection.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='missing_labels'},indent=2))
    print('missing_labels_count:',len(missing))

if __name__=='__main__':main()
