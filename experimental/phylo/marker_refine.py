"""Optional bounded site-likelihood NNI; never uses a reference topology.

This is an F81 / F81+CAT4 research prototype, NOT full GTR+Gamma ML search,
not a branch support estimator and not a guaranteed species-tree correction.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys
import time
import dendropy
from dna_distance import read_alignment

sys.path.insert(0,str(Path(__file__).resolve().parent/'_build'))
from _marker_refine import refine


def refine_tree(labels,sequences,initial,output,threads=1,rounds=2,candidates=64,categorical=False):
    started=time.perf_counter()
    tree=dendropy.Tree.get(path=str(initial),schema='newick',preserve_underscores=True,rooting='force-unrooted')
    tree.deroot();tree.suppress_unifurcations()
    found=[n.taxon.label for n in tree.leaf_node_iter()]
    if len(set(labels))!=len(labels) or len(found)!=len(labels) or set(found)!=set(labels):
        raise ValueError('Alignment and starting tree must have identical unique leaves')
    nodes=list(tree.preorder_node_iter()); ids={n:i for i,n in enumerate(nodes)}; lookup={s:i for i,s in enumerate(labels)}
    leaves=[lookup[n.taxon.label] if n.is_leaf() else -1 for n in nodes]
    edges=[(ids[n.parent_node],ids[n],float(n.edge_length or 0)) for n in nodes if n.parent_node is not None]
    counts=Counter(''.join(sequences).upper());total=sum(counts[b] for b in 'ACGT')
    if not total: raise ValueError('No observed DNA')
    frequencies=[(counts[b]+.5)/(total+2) for b in 'ACGT']
    result=refine(sequences,leaves,edges,frequencies,threads,rounds,candidates,categorical)
    adj=[[] for _ in nodes]
    for u,v,t in result['edges']: adj[u].append((v,t));adj[v].append((u,t))
    root=next(i for i,x in enumerate(leaves) if x<0)
    rebuilt=[dendropy.Node() for _ in nodes]
    for i,leaf in enumerate(leaves):
        if leaf>=0: rebuilt[i].taxon=dendropy.Taxon(label=labels[leaf])
    stack=[(root,-1)]
    while stack:
        u,parent=stack.pop()
        for v,t in adj[u]:
            if v!=parent:
                rebuilt[v].edge_length=t;rebuilt[u].add_child(rebuilt[v]);stack.append((v,u))
    output_tree=dendropy.Tree(seed_node=rebuilt[root],is_rooted=False)
    output_tree.write(path=str(output),schema='newick',suppress_rooting=True,unquoted_underscores=True)
    check=dendropy.Tree.get(path=str(output),schema='newick',preserve_underscores=True)
    if sorted(n.taxon.label for n in check.leaf_node_iter())!=sorted(labels): raise ValueError('Output leaf mismatch')
    result.pop('edges');result.update(seconds=time.perf_counter()-started,taxa=len(labels),columns=len(sequences[0]),
        frequencies=frequencies,threads=threads,round_budget=rounds,candidate_budget=candidates,
        reference_topology_used=False,mode='experimental, not a production default')
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--alignment',type=Path,required=True);p.add_argument('--initial',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--threads',type=int,default=1)
    p.add_argument('--rounds',type=int,default=2);p.add_argument('--candidates',type=int,default=64)
    p.add_argument('--categorical-rates',action='store_true',help='Four fixed rate classes; hard assignment on initial tree, NOT Gamma marginalization')
    args=p.parse_args()
    if args.output.exists(): p.error('Refusing to overwrite an existing tree')
    labels,seqs=read_alignment(args.alignment)
    result=refine_tree(labels,seqs,args.initial,args.output,args.threads,args.rounds,args.candidates,args.categorical_rates)
    args.output.with_suffix('.metrics.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2),flush=True)
