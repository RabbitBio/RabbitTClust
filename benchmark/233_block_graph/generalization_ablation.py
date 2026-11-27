"""One frozen, species-independent min-span tiling ablation on real records.

Selection and pair plans are written before either graph arm is executed.
Held-out outcomes must not be used for within-run parameter tuning.
"""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import pathlib
import re
import shutil
import sys
import time
from external_benchmark import dump,fasta,rc,sha,environment,legacy_command,measured
from order_ablation import FLAGS
from real_graph_compare import expected_records,native,relation_segments,require
from real_pair_diagnose import execute,delta_segments,multiple_targets,union,subtract
from real_bridge_diagnose import count,intersect,compose,invert,payload_sha,points

HERE=pathlib.Path(__file__).resolve().parent
ROOT=HERE.parents[1]


def exact_union(segments):
    """Also remove the single-point crossing of opposite diagonal runs."""
    segments=union(segments)
    positive=[s for s in segments if s[2]==1];negative=[s for s in segments if s[2]==-1]
    return union(positive+subtract(negative,positive))


def accession(path):
    return re.search(r'GCF_[0-9]+\.[0-9]+',str(path)).group()


def canonical_sha(sequence):
    return min(hashlib.sha256(sequence.encode()).hexdigest(),hashlib.sha256(rc(sequence).encode()).hexdigest())


def unambiguous_pairs(segments, first, second):
    """Drop any coordinate touching non-ACGT, identically for WGA and graph."""
    masks=[[[m.start(),m.end(),1,0] for m in re.finditer('[^ACGT]+',s)] for s in (first,second)]
    return subtract(segments,exact_union(compose(masks[0],segments)+compose(segments,masks[1])))


def prepare(a):
    require(not a.output.exists(),'refuse existing experiment')
    paths={accession(p):p.resolve() for p in map(pathlib.Path,a.input.read_text().splitlines()) if str(p)}
    groups=collections.defaultdict(list)
    with a.taxonomy.open() as f:
        for r in csv.DictReader(f,delimiter='\t'):
            if r['assembly_accession'] in paths:
                groups[r['species_taxid']].append(r['assembly_accession'])
    dev_paths=a.development/'input.list'
    excluded={accession(p) for p in dev_paths.read_text().splitlines()}
    dev_tax=next(k for k,v in groups.items() if accession(dev_paths.read_text().splitlines()[0]) in v)
    transfer=sorted((k for k in groups if k!=dev_tax),key=lambda k:(-len(groups[k]),int(k)))[0]
    seen={canonical_sha(seq) for _,seq in fasta(a.development/'input.fa')}
    a.output.mkdir(parents=True)
    plan=dict(policy='Exactly one baseline and one min-span arm; no threshold/density/Sketch changes, no outcome-driven reselection or reruns. Feature stays default-off regardless of these outcomes.',
        holdout_policy='64 assemblies per species, SHA256(accession) order; exclude development accessions and identical/RC-identical record sequences; use each assembly longest record, first record on length ties. Second species is most abundant available non-development species, selected only from taxonomic counts.',
        pair_policy='Eight disjoint pairs per holdout: SHA256(pair-plan-v1|record_name) order then adjacent pairing of first16. Development only rechecks the already diagnosed pair16/84.',
        parameters=list(FLAGS),batch=32,threads=128,min_match=128,max_tile=4096,
        arms=['baseline','min_span'],min_span_flag='--min-span-tiles',
        input_sha256=sha(a.input),taxonomy_sha256=sha(a.taxonomy),
        outcome_constraints='Report all predefined pairs, supported gains AND losses, ambiguity, reconstruction, time/memory. WGA support is not precision, coverage is not biological recall. Held-out data are previously undiagnosed here, not a permanent untouched final test set.',
        datasets={})
    dump(a.output/'preselection_policy.json',plan)
    for tax in (dev_tax,transfer):
        folder=a.output/('heldout_tax'+tax);folder.mkdir()
        chosen=[]
        for acc in sorted(set(groups[tax])-excluded,key=lambda x:hashlib.sha256(x.encode()).hexdigest()):
            records=list(fasta(paths[acc]));require(records,'empty assembly')
            idx=max(range(len(records)),key=lambda j:len(records[j][1]))
            original,seq=records[idx];fingerprint=canonical_sha(seq)
            if fingerprint in seen:continue
            seen.add(fingerprint);chosen.append((acc,idx,original,seq,fingerprint,len(records)))
            if len(chosen)==64:break
        require(len(chosen)==64,'insufficient disjoint real records')
        with (folder/'input.fa').open('w') as out,(folder/'contigs.tsv').open('w') as f:
            w=csv.writer(f,delimiter='\t');w.writerow(['contig','genome','name','original_name','length','sha256'])
            provenance=[]
            for i,(acc,idx,original,seq,fingerprint,nrecords) in enumerate(chosen):
                name=f'g{i:06d}#1#c000000';out.write('>'+name+'\n'+seq+'\n')
                w.writerow([i,i,name,original,len(seq),hashlib.sha256(seq.encode()).hexdigest()])
                provenance.append(dict(name=name,accession=acc,source=str(paths[acc]),record_ordinal=idx,
                    assembly_record_count=nrecords,canonical_sequence_sha256=fingerprint))
        (folder/'input.list').write_text(str((folder/'input.fa').resolve())+'\n')
        dump(folder/'provenance.json',provenance)
        dump(folder/'dataset.json',dict(selection=plan['holdout_policy'],species_taxid=tax,genomes=64,contigs=64,
            bases=sum(len(r[3]) for r in chosen),fasta_sha256=sha(folder/'input.fa'),
            note='One actual FASTA record per assembly; longest record is not a certified complete chromosome. Taxonomy is grouping metadata, not homology truth.'))
        names=[p['name'] for p in provenance]
        order=sorted(names,key=lambda n:hashlib.sha256(('pair-plan-v1|'+n).encode()).hexdigest())
        pairs=[[order[i],order[i+1]] for i in range(0,16,2)]
        plan['datasets'][folder.name]=dict(path=str(folder.resolve()),pairs=pairs,fasta_sha256=sha(folder/'input.fa'),holdout=True)
    plan['datasets']['development100']=dict(path=str(a.development.resolve()),pairs=[['g000016#1#c000000','g000084#1#c000000']],
        fasta_sha256=sha(a.development/'input.fa'),holdout=False)
    dump(a.output/'protocol.json',plan)
    print(json.dumps(dict(cohorts=list(plan['datasets']),transfer_taxid=transfer,plan_sha256=sha(a.output/'protocol.json'))),flush=True)


def build(a):
    protocol=json.loads((a.output/'protocol.json').read_text());env=environment('native',a.binary,protocol['threads'])
    require(not (a.output/'build_summary.json').exists(),'refuse existing build summary')
    freeze=a.output/'implementation_freeze.json'
    require(not freeze.exists(),'refuse rerun after implementation freeze')
    dump(freeze,dict(binary_sha256=sha(a.binary),protocol_sha256=sha(a.output/'protocol.json'),
        source_sha256={name:sha(ROOT/name) for name in ('src/block_graph_tiling.h','src/block_graph.cpp',
                                                     'src/block_graph.h','src/block_graph_main.cpp')}))
    results={}
    # Development first, but never use its outcome to change the held-out arms.
    for cohort in ['development100']+[k for k in protocol['datasets'] if k!='development100']:
        info=protocol['datasets'][cohort];dataset=pathlib.Path(info['path'])
        require(sha(dataset/'input.fa')==info['fasta_sha256'],'dataset changed')
        for arm in protocol['arms']:
            directory=a.output/'runs'/cohort/arm;directory.mkdir(parents=True)
            listing=directory/'input.list';listing.write_text(str(dataset/'input.fa')+'\n')
            command=[str(a.binary.resolve()),'-i',str(listing.resolve()),'-o',str((directory/'graph').resolve()),
                     '--input-unit','record','--batch',str(protocol['batch']),'-t',str(protocol['threads']),
                     '--compact-paths',*protocol['parameters']]
            if arm=='min_span':command.append(protocol['min_span_flag'])
            command=legacy_command(command)
            result=measured(command,directory/'build',env,1800,32)
            require(result['status']=='success','graph arm failed: '+str(directory))
            mappings,structure=native(directory/'graph',expected_records(dataset))
            with gzip.open(directory/'coordinates.json.gz','wt',compresslevel=1) as f:json.dump(mappings,f,separators=(',',':'))
            # Count storage representative lengths, not final split physical blocks.
            rep_lengths=collections.Counter()
            for h,seq in fasta(directory/'graph'/'blocks.fa.gz'):
                parent=h.split()[1].split('=')[1];rep_lengths[parent]+=len(seq)
            structure.update(representatives=len(rep_lengths),short_representatives=sum(n<128 for n in rep_lengths.values()),
                             short_representative_bases=sum(n for n in rep_lengths.values() if n<128),
                             core_gzip_bytes=sum((directory/'graph'/n).stat().st_size for n in ('blocks.fa.gz','intervals.tsv.gz')))
            dump(directory/'structure.json',structure)
            results[cohort+'/'+arm]=dict(performance=result,structure=structure)
            print(cohort,arm,json.dumps(dict(blocks=structure['blocks'],short_representatives=structure['short_representatives'],
                                           wall=result.get('gnu_wall_seconds'),reconstruction=True)),flush=True)
    original=HERE/'real_record_20261127/original/graph'
    frozen={n:payload_sha(original/n) for n in ('blocks.fa.gz','intervals.tsv.gz')}
    require(all(payload_sha(a.output/'runs/development100/baseline/graph'/n)==h for n,h in frozen.items()),
            'default-off graph changed frozen baseline')
    dump(a.output/'build_summary.json',dict(results=results,binary_sha256=sha(a.binary),protocol_sha256=sha(a.output/'protocol.json'),
         default_off_baseline_payload_unchanged=frozen,simulation_used=False))


def evaluate(a):
    require(not (a.output/'evaluation.json').exists(),'refuse existing holdout evaluation')
    protocol=json.loads((a.output/'protocol.json').read_text());summary={}
    for cohort,info in protocol['datasets'].items():
        dataset=pathlib.Path(info['path']);seqs={h.split()[0]:s for h,s in fasta(dataset/'input.fa')}
        maps={}
        for arm in protocol['arms']:
            with gzip.open(a.output/'runs'/cohort/arm/'coordinates.json.gz','rt') as f:maps[arm]=json.load(f)
        pairs=[];totals=collections.Counter()
        for index,(first,second) in enumerate(info['pairs']):
            folder=a.output/'wga'/cohort/str(index);folder.mkdir(parents=True,exist_ok=True)
            for label,name in [('reference',first),('query',second)]:
                path=folder/(label+'.fa');content='>'+name+'\n'+seqs[name]+'\n'
                if path.exists():require(path.read_text()==content,'resumed WGA input changed')
                else:path.write_text(content)
            command=[str(a.mummer.resolve()),'--maxmatch','-l','20','-c','65','-t','8','-p',str((folder/'whole').resolve()),
                     str((folder/'reference.fa').resolve()),str((folder/'query.fa').resolve())]
            if (folder/'whole.delta').exists():
                require(json.loads((folder/'nucmer.command.json').read_text())==command,'resumed command changed')
                require('Exit status: 0' in (folder/'nucmer.stderr').read_text(),'cannot reuse incomplete WGA')
            else:execute(command,folder,'nucmer')
            wga,alignment_stats=delta_segments(folder/'whole.delta',(seqs[first],seqs[second]),allow_ambiguous=True)
            raw_wga=exact_union(wga);wga=unambiguous_pairs(raw_wga,seqs[first],seqs[second])
            ma,mb=multiple_targets(wga),multiple_targets(invert(wga))
            repeated=union(compose(ma,wga)+compose(wga,mb));unique=subtract(wga,repeated)
            raw_relation={arm:exact_union(relation_segments(mp[first],mp[second])) for arm,mp in maps.items()}
            relation={arm:unambiguous_pairs(rel,seqs[first],seqs[second]) for arm,rel in raw_relation.items()}
            gained=subtract(relation['min_span'],relation['baseline']);lost=subtract(relation['baseline'],relation['min_span'])
            record=dict(first=first,second=second,wga_pairs=count(wga),unique_wga_pairs=count(unique),
                wga_ambiguous_pairs_excluded=count(raw_wga)-count(wga),
                added_pairs=count(gained),added_supported=count(intersect(gained,wga)),
                removed_pairs=count(lost),removed_supported=count(intersect(lost,wga)),
                added_unique_supported=count(intersect(gained,unique)),removed_unique_supported=count(intersect(lost,unique)))
            for arm,rel in relation.items():
                record[arm+'_pairs']=count(rel);record[arm+'_supported']=count(intersect(rel,wga))
                record[arm+'_unique_supported']=count(intersect(rel,unique))
                record[arm+'_ambiguous_pairs_excluded']=count(raw_relation[arm])-count(rel)
            for k,v in record.items():
                if isinstance(v,int):totals[k]+=v
            pairs.append(record)
            # Preserve the interrupted run's older, ACGT-only pair outputs.
            if (folder/'comparison.json').exists():
                old=json.loads((folder/'comparison.json').read_text())
                require(all(record[k]==v for k,v in old.items()),'previously successful pair changed')
            target=folder/'comparison_acgt.json'
            if target.exists():require(json.loads(target.read_text())==record,'resumed pair changed')
            else:dump(target,record)
            dump(folder/'delta_audit.json',dict(alignments=len(alignment_stats),
                ambiguity_error_bounds_checked=True,
                alignments_with_ambiguous_columns=sum(s['ambiguous_aligned_columns']>0 for s in alignment_stats),
                alignments_with_literal_error_discrepancy=sum(s['literal_edit_distance']!=s['edit_distance'] for s in alignment_stats)))
            print(cohort,index,json.dumps(record),flush=True)
        result=dict(holdout=info['holdout'],totals=dict(totals),pairs=pairs,
                    pairs_with_unique_coverage_gain=sum(r['min_span_unique_supported']>r['baseline_unique_supported'] for r in pairs),
                    pairs_with_unique_coverage_loss=sum(r['min_span_unique_supported']<r['baseline_unique_supported'] for r in pairs))
        summary[cohort]=result
    dump(a.output/'evaluation.json',dict(cohorts=summary,protocol_sha256=sha(a.output/'protocol.json'),mummer_sha256=sha(a.mummer),
        default_changed=False,homology_truth=False,
        ambiguity_policy='Exclude pairs with non-ACGT at either original position from both WGA and both graph arms; verify delta errors exactly on known columns and within explicit bounds on ambiguous columns. Pinned MUMmer randomizes reference N; alignment paths can still depend on that preprocessing.',
        note='All predefined real pairs reported, no tuning after holdout evaluation. WGA support/coverage are agreement, not precision/recall.'))


def finalize(a):
    """Seal complete, unchanged arms and every predefined pair, including losses."""
    require(not (a.output/'completion.json').exists(),'refuse completed audit')
    protocol=json.loads((a.output/'protocol.json').read_text())
    freeze=json.loads((a.output/'implementation_freeze.json').read_text())
    builds=json.loads((a.output/'build_summary.json').read_text())
    evaluation=json.loads((a.output/'evaluation.json').read_text())
    require(sha(a.binary)==freeze['binary_sha256']==builds['binary_sha256'],'production binary changed')
    require(sha(a.output/'protocol.json')==freeze['protocol_sha256']==evaluation['protocol_sha256'],
            'predefined protocol changed')
    for name,h in freeze['source_sha256'].items():require(sha(ROOT/name)==h,'production source changed: '+name)
    dev=pathlib.Path(protocol['datasets']['development100']['path'])
    accessions={accession(p) for p in (dev/'input.list').read_text().splitlines()}
    sequence_ids={canonical_sha(s) for _,s in fasta(dev/'input.fa')}
    records_total=0;pair_total=0;report=[]
    for cohort,info in protocol['datasets'].items():
        dataset=pathlib.Path(info['path'])
        require(sha(dataset/'input.fa')==info['fasta_sha256'],'input changed')
        seqs={h.split()[0]:s for h,s in fasta(dataset/'input.fa')};records_total+=len(seqs)
        if info['holdout']:
            provenance=json.loads((dataset/'provenance.json').read_text())
            require(len(provenance)==len(seqs)==64,'holdout size changed')
            for r in provenance:
                digest=canonical_sha(seqs[r['name']])
                require(r['accession'] not in accessions and digest not in sequence_ids,'holdout leakage')
                require(digest==r['canonical_sequence_sha256'],'holdout sequence changed')
                accessions.add(r['accession']);sequence_ids.add(digest)
        results=evaluation['cohorts'][cohort];rows=results['pairs'];pair_total+=len(rows)
        require([[r['first'],r['second']] for r in rows]==info['pairs'],'pair plan changed')
        recomputed=collections.Counter()
        for i,r in enumerate(rows):
            require(json.loads((a.output/'wga'/cohort/str(i)/'comparison_acgt.json').read_text())==r,
                    'pair artifact changed')
            for suffix,add,remove in [('pairs','added_pairs','removed_pairs'),
                                     ('supported','added_supported','removed_supported'),
                                     ('unique_supported','added_unique_supported','removed_unique_supported')]:
                require(r['min_span_'+suffix]-r['baseline_'+suffix]==r[add]-r[remove],
                        'gain/loss conservation failed')
            for k,v in r.items():
                if isinstance(v,int):recomputed[k]+=v
        require(dict(recomputed)==results['totals'],'pooled count mismatch')
        for arm in protocol['arms']:
            folder=a.output/'runs'/cohort/arm;result=builds['results'][cohort+'/'+arm]
            require(result['performance']['status']=='success','missing successful build')
            require(json.loads((folder/'structure.json').read_text())==result['structure'],'structure changed')
            command=json.loads((folder/'build'/'command.json').read_text())
            expected=[str(a.binary.resolve()),'-i',str((folder/'input.list').resolve()),'-o',str((folder/'graph').resolve()),
                      '--input-unit','record','--batch',str(protocol['batch']),'-t',str(protocol['threads']),
                      '--compact-paths',*protocol['parameters']]
            if arm=='min_span':expected.append(protocol['min_span_flag'])
            expected=legacy_command(expected)
            require(command==expected,'arm parameters changed')
            st=result['structure'];perf=result['performance'];t=results['totals']
            report.append(dict(cohort=cohort,arm=arm,records=len(seqs),evaluated_pairs=len(rows),
                wall_seconds=perf['gnu_wall_seconds'],peak_rss_kib=int(perf['time']['Maximum resident set size (kbytes)']),
                blocks=st['blocks'],block_n50=st['block_length_n50'],short_representatives=st['short_representatives'],
                core_gzip_bytes=st['core_gzip_bytes'],path_visits=st['path_visits_total'],
                wga_supported_fraction=t[arm+'_supported']/t[arm+'_pairs'] if t[arm+'_pairs'] else None,
                unique_wga_coverage=t[arm+'_unique_supported']/t['unique_wga_pairs'] if t['unique_wga_pairs'] else None,
                added_unique_supported=t['added_unique_supported'],removed_unique_supported=t['removed_unique_supported']))
    for name,h in builds['default_off_baseline_payload_unchanged'].items():
        require(payload_sha(a.output/'runs/development100/baseline/graph'/name)==h,'default-off payload changed')
    require('100% tests passed, 0 tests failed out of 7' in (a.output/'ctest.log').read_text(),'missing regression tests')
    control=json.loads((a.control/'result.json').read_text());manifest=json.loads((a.control/'manifest.json').read_text())
    require(sha(a.probe_binary)==control['binary_sha256'],'paired-control binary changed')
    require(control['canonical_replay_identical'] and control['graph_updates']==0,'paired control changed semantics')
    for name in ('panel','requests'):
        path=a.control/('panel.fa' if name=='panel' else 'requests.tsv')
        require(sha(path)==manifest[name+'_sha256'],'control inputs changed')
    with (a.output/'summary.tsv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(report[0]),delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(report)
    source_names=['CMakeLists.txt','src/block_graph.cpp','src/block_graph.h','src/block_graph_main.cpp',
        'src/block_graph_tiling.h','src/block_graph_interval_probe.inc','src/block_graph_sketch.cpp',
        'src/block_graph_sketch.h','src/block_graph_index.h','src/block_graph_projection.h','src/block_graph_terminal.h',
        'src/block_graph_snapshot_probe.inc','src/block_graph_bridge_probe.inc','src/block_graph_coalesce.inc',
        'tests/block_graph_tiling_test.cpp']
    source_names+=['benchmark/233_block_graph/'+n for n in (
        'generalization_ablation.py','representative_control.py','interval_probe_main.cpp',
        'test_generalization_helpers.py','real_pair_diagnose.py','real_bridge_diagnose.py',
        'real_pair_trace_analysis.py','real_graph_compare.py','real_remaining_diagnose.py','external_benchmark.py','order_ablation.py')]
    source_hashes={}
    for name in source_names:
        destination=a.output/'source'/name;destination.parent.mkdir(parents=True,exist_ok=True)
        require(not destination.exists(),'source archive already exists')
        shutil.copy2(ROOT/name,destination);source_hashes[name]=sha(destination)
    mummer_files=[a.mummer,a.mummer.parent/'.libs/nucmer',a.mummer.parent/'src/umd/nucmer.cc']
    mummer_hashes={str(p.resolve()):sha(p) for p in mummer_files}
    control_hashes={str(p.relative_to(a.control)):sha(p) for p in sorted(a.control.rglob('*')) if p.is_file()}
    artifacts={str(p.relative_to(a.output)):sha(p) for p in sorted(a.output.rglob('*')) if p.is_file()}
    dump(a.output/'completion.json',dict(status='complete',production_default_changed=False,
        production_source_and_binary_frozen=True,protocol_sha256=sha(a.output/'protocol.json'),
        records_per_arm=records_total,reconstruction_checks=records_total*len(protocol['arms']),
        predefined_pairs_evaluated=pair_total,all_gains_and_losses_reported=True,holdout_disjointness_verified=True,
        regression_test_suites=7,biological_stress_tests_used=False,
        source_sha256=source_hashes,mummer_sha256=mummer_hashes,artifact_sha256=artifacts,
        paired_control=dict(path=str(a.control.resolve()),artifact_sha256=control_hashes),
        evaluation_repair='Pinned MUMmer reference-N randomization required opt-in bounded error verification and symmetric non-ACGT masking. Existing successful WGA files were reused, and previous successful ACGT pair counts remained identical. Invalid executable-path launch preserved under wga_launch_error; no pair was removed or replaced.',
        decision='Keep optional, default-off. Representation benefit transfers, but pooled quality gains are small and some predefined pairs lose supported correspondence. No parameter tuning or additional algorithm choices from held-out outcomes.'))
    print(json.dumps(dict(status='complete',records_per_arm=records_total,predefined_pairs=pair_total)),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('action',choices=['prepare','build','evaluate','finalize']);p.add_argument('--output',type=pathlib.Path,required=True)
    for n in ('input','taxonomy','development','binary','mummer','control','probe-binary'):p.add_argument('--'+n,type=pathlib.Path)
    a=p.parse_args()
    for n in dict(prepare=['input','taxonomy','development'],build=['binary'],evaluate=['mummer'],
                  finalize=['binary','mummer','control','probe_binary'])[a.action]:
        if getattr(a,n) is None:p.error('--'+n+' is required')
    {'prepare':prepare,'build':build,'evaluate':evaluate,'finalize':finalize}[a.action](a)
