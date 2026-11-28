#!/usr/bin/env python3
"""Census/audit forced alias quotients; never modify legacy radix catalogs."""
from __future__ import annotations
import argparse
from pathlib import Path
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_cache import load_modular_cache
from sat_qubo.shared_inverse_leaf import quotient_candidate,metrics,verify_shared_leaf
from scripts.polish_streaming_fixed_leaf import atomic_json


def audit(output,seconds,verify_moduli):
    begin=time.monotonic();entries=[];cache=load_modular_cache()
    report=dict(format='cryptoqubo.shared-inverse-leaf-census.v1',entries=entries,
        status='running',legacy_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    for (modulus,target,square),source in sorted(cache.items(),key=lambda item:(item[0][0],str(item[0][1]),item[0][2])):
        if target!=1 or square or source[7]:continue
        leaf=quotient_candidate(modulus,source);leaf['metrics']=metrics(leaf)
        if modulus in verify_moduli:
            try:leaf['verification']=verify_shared_leaf(leaf,deadline=begin+seconds)
            except (TimeoutError,ValueError) as error:leaf['verification']={'status':'not_verified','reason':str(error)}
        else:leaf['verification']={'status':'metadata_candidate_only'}
        entries.append(leaf);atomic_json(output,report)
        print({'n':modulus,'source_vars':leaf['source_variables'],'joint_vars':leaf['variables'],
            'aux':leaf['auxiliary_bits'],'metrics':leaf['metrics'],'status':leaf['verification']['status']},flush=True)
        if time.monotonic()-begin>=seconds:break
    report.update(status='finished',seconds=time.monotonic()-begin);atomic_json(output,report)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--seconds',type=float,default=120);p.add_argument('--verify',type=int,nargs='*',default=[])
    a=p.parse_args();audit(a.output,a.seconds,set(a.verify))
