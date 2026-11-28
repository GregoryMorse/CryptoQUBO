"""Finite ANY-zero literal-subcube descent, not a search for new auxiliaries."""
from pathlib import Path
from collections import deque
import argparse
import hashlib
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.existential_literal_restriction import admissible_literals,restrict_literal
from compiler.partial_alias_gauges import best_capped_gauge
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,metrics,inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def compose(old,new):
    return [(None,b,0)if i is None else(new[i][0],b+s*new[i][1],s*new[i][2])for i,b,s in old]


def canonical_key(mapping):
    classes={};answer=[]
    for i,b,s in mapping:
        if i is None:
            answer.append((None,b,0));continue
        if i not in classes:
            classes[i]=(len(classes),b,s)
        j,c,t=classes[i];answer.append((j,b+s*c,s*t))
    return tuple(answer)


def run(source,output,depth=2):
    if output.exists()or not 0<=depth<=3:
        raise ValueError('fresh bounded literal descent required')
    began=time.monotonic();data=json.loads(source.read_bytes())
    root=next(e for e in data['entries']if e['modulus']==81)
    if root['variables']not in(12,13):raise ValueError('frozen pre-retirement unit81 source required')
    audit=verify_shared_leaf(root);root=dict(root,verification=audit,
        search_root_aliases=[(i,0,1)for i in range(root['variables'])])
    queue=deque([(root,0)]);seen={canonical_key(root['search_root_aliases'])};records=[]
    best=None;bestQ2=None
    report=dict(format='cryptoqubo.existential-literal-subcube-frontier.v1',status='running',
        source_catalog_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        source_root_fingerprint=inverse_leaf_fingerprint(root),source_root=root,
        maximum_retirements=depth,records=records,production_catalog_mutated=False,
        scope='literal coordinate restrictions of one verified source energy,allowing redundant zeros to be discarded;not all encodings or coefficient vectors')
    def rank(x):
        m=metrics(x)
        return(x['variables'],x['auxiliary_bits'],m['maxQ'],int(sorted(x['left_weights'])!=sorted(x['right_weights'])),m['nnz'],m['L1'])
    def polish(leaf,cap):
        answer=best_capped_gauge(leaf,cap=cap)
        candidate=answer['candidate']
        if candidate is not None:
            mask=candidate['selected_complement_gauge_word']
            candidate['search_root_aliases']=compose(leaf['search_root_aliases'],
                [(i,mask>>i&1,1-2*(mask>>i&1))for i in range(leaf['variables'])])
            candidate['verification']=verify_shared_leaf(candidate);candidate['metrics']=metrics(candidate)
        return candidate
    while queue:
        if len(records)>=512 or time.monotonic()-began>50:
            report['status']='bounded_literal_descent_unfinished_NOT_infeasibility';break
        leaf,level=queue.popleft();fresh=verify_shared_leaf(leaf)
        for cap in(64,2):
            candidate=polish(leaf,cap)
            if candidate is None:continue
            if best is None or rank(candidate)<rank(best):best=candidate
            if cap==2 and(bestQ2 is None or rank(candidate)<rank(bestQ2)):bestQ2=candidate
        choices=admissible_literals(leaf,fresh)
        records.append(dict(level=level,variables=leaf['variables'],zero_states=len(fresh['all_zero_words']),
                            admissible_literals=choices,root_aliases=leaf['search_root_aliases']))
        if level<depth:
            for literal in choices:
                child=restrict_literal(leaf,literal)
                if child['auxiliary_bits']:continue
                immediate=child['literal_restriction_history'][-1]['parent_to_child_aliases']
                child['search_root_aliases']=compose(leaf['search_root_aliases'],immediate)
                key=canonical_key(child['search_root_aliases'])
                if key in seen:continue
                seen.add(key);child['verification']=verify_shared_leaf(child)
                queue.append((child,level+1))
        report.update(seconds=time.monotonic()-began,best_certificate=best,best_Q2_certificate=bestQ2)
        atomic_json(output,report)
    else:report['status']='all_admissible_literal_restrictions_through_requested_depth_checked'
    report.update(seconds=time.monotonic()-began,best_certificate=best,best_Q2_certificate=bestQ2,
        remaining_queued_states=len(queue),source_zero_cube_completely_reverified=True)
    atomic_json(output,report)
    print(root['variables'],report['status'],rank(best),rank(bestQ2)if bestQ2 else None,report['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('source','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.output)
