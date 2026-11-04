"""Serial exact-output comparison against the previous optimized binary."""
import argparse
import json
import os
import optimize_facility as study

PREVIOUS=study.ROOT
ROOT=study.REPO.parent/'experiments/RabbitTClust_233_facility_refined_20261103'
study.ROOT=ROOT
study.BUILD=ROOT/'build'
study.OLD=ROOT/'baseline'


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('-K','--budget',type=int,choices=[2000,20000],default=2000)
    parser.add_argument('--passive',action='store_true')
    parser.add_argument('--raw',action='store_true')
    parser.add_argument('--label',default='')
    parser.add_argument('--bind',choices=['close','spread'])
    parser.add_argument('--interleave',action='store_true')
    args=parser.parse_args()
    if args.passive:
        os.environ['OMP_WAIT_POLICY']='PASSIVE';os.environ['GOMP_SPINCOUNT']='0'
    if args.bind:
        os.environ['OMP_PROC_BIND']=args.bind;os.environ['OMP_PLACES']='cores'
    name='baseline'
    if args.bind:name+='_'+args.bind
    if args.interleave:name+='_interleave'
    if args.label:name+='_'+args.label
    name+=('_passive' if args.passive else '')+('_raw' if args.raw else '')+f'_k{args.budget}'
    folder=ROOT/'runs'/name;folder.mkdir(parents=True,exist_ok=True)
    environment={key:os.environ.get(key) for key in ['OMP_WAIT_POLICY','GOMP_SPINCOUNT','OMP_PROC_BIND','OMP_PLACES']}
    record=folder/'environment.json'
    if record.exists():assert json.loads(record.read_text())==environment
    else:record.write_text(json.dumps(environment,indent=2)+'\n')
    prefix=['numactl','--interleave=all'] if args.interleave else []
    study.run(name,args.budget,['--progress'],baseline=True,raw=args.raw,prefix=prefix)
    reference=PREVIOUS/'runs'/f'optimized_v2_{"raw_" if args.raw else ""}all_k{args.budget}'
    checks=study.compare(reference,folder)
    (folder/'equivalence.json').write_text(json.dumps(checks,indent=2)+'\n')
    print('All six output files are byte-identical to the previous version.',flush=True)


if __name__=='__main__':main()
