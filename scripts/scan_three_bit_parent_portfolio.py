"""Replay selected parent proofs and measure their full three-bit correction."""

import argparse
import json
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))

from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_three_bit_tangent_module import run as seed
from scripts.probe_three_bit_weighted_rewrite import run as compress


def run(a):
    index={inverse_leaf_fingerprint(p):p for p in json.loads(a.catalog.read_bytes())['entries']}
    request=list(index) if a.all else a.fingerprints
    if a.output.exists() or not 0<=len(request)<=8 or not 0<=a.best<=2:
        raise ValueError('new bounded parent scan required')
    result=dict(status='running',cases=[],compiled_witnesses_explicit=True,uniform_recurrence=False)
    atomic_json(a.output,result)
    def compress_row(row,d):
        fp=row['fingerprint'];out=a.output.parent/f'rewrite_{fp[:12]}.json'
        try:compress(a.catalog,d,out,'hub',a.seconds,30,False,False)
        except (ValueError,AssertionError) as exc:row['compression_error']=str(exc)
        else:
            q=json.loads(out.read_bytes());row.update(compressed_count=q['constructed_variable_count'],
                rewrite=out.as_posix(),verified_pairs=q['decoder_replay']['unit_pairs'])
    for key in request:
        fp=next(i for i in index if i.startswith(key));p=index[fp];m=p['modulus'];width=p['variables']
        d=a.output.parent/f'seed_{fp[:12]}.json';start=time.monotonic();row=dict(fingerprint=fp,parent_modulus=m,
            child_modulus=8*m,parent_variables=width,allowed_cells=(51 if m==16384 else 48)-width-3)
        try:seed(a.catalog,m,d,fp)
        except (ValueError,AssertionError) as exc:row.update(status='unavailable',reason=str(exc))
        else:
            v=json.loads(d.read_bytes());pr=v.get('projected_odd_majority',{})
            row.update(status='candidate_seed' if 'constructed_variable_count'in v else 'outside_scoped_basis',
                all_stages=v['stages'],initial_constructed_count=v.get('constructed_variable_count'),
                projected_odd_witness=pr.get('best_witness_count'),seed=d.as_posix())
            if a.compress and row['status']=='candidate_seed':
                compress_row(row,d)
        row['seconds']=time.monotonic()-start;result['cases'].append(row);atomic_json(a.output,result)
        print('PARENT',fp[:12],m,width,row['status'],row.get('initial_constructed_count'),row.get('compressed_count'),flush=True)
    if a.best:
        feasible=[r for r in result['cases'] if r['status']=='candidate_seed' and 'compressed_count' not in r]
        feasible.sort(key=lambda x:(x['initial_constructed_count'],x['projected_odd_witness'] or 0))
        for row in feasible[:a.best]:
            compress_row(row,Path(row['seed']));atomic_json(a.output,result)
            print('FRONTIER',row['fingerprint'][:12],row.get('compressed_count'),flush=True)
    result['status']='finished';atomic_json(a.output,result)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--catalog',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--fingerprints',nargs='+');g.add_argument('--all',action='store_true')
    p.add_argument('--compress',action='store_true');p.add_argument('--best',type=int,default=0)
    p.add_argument('--seconds',type=int,default=78);run(p.parse_args())
