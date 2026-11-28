"""Record the exact finite1024 guard structure and its hardware tradeoffs."""
from collections import Counter
from pathlib import Path
import argparse
import hashlib
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_offset_routed_inverse_leaf import offset_geometry
from scripts.search_routed_copy_inverse_leaf import HalfCubeOracle
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.offset_guard_qubo import compile_two_pin_guard
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from sat_qubo.modular_cache import _zero_auxiliary_terms,load_modular_cache


def hardware_metrics(q,n):
    c,linear,pairs=_zero_auxiliary_terms(q,n);degree=Counter();fields=[v/2 for v in linear]
    couplers=0
    for (i,j),value in pairs.items():
        if not value:continue
        couplers+=1;degree[i]+=1;degree[j]+=1;fields[i]+=value/4;fields[j]+=value/4
    return dict(variables=n,max_abs_Q=max(map(abs,q)),nonzero_coefficients=sum(bool(v) for v in q),
        coefficient_L1=sum(map(abs,q)),quadratic_terms=couplers,max_logical_degree=max(degree.values(),default=0),
        max_abs_Ising_h=max(map(abs,fields),default=0),max_abs_Ising_J=max((abs(v)/4 for v in pairs.values()),default=0),
        minor_embedding_tested=False,hardware_success_claimed=False)


def run(source,output):
    data=json.loads(source.read_text());case=offset_geometry(1024,data['seed_source']);n=case['original_core_variables']
    q=restrict_coefficients(data['best_core_coefficients'],
        tuple((i,0,1) for i in range(n))+((None,1,0),(None,1,0)),n)
    bad,audit=HalfCubeOracle(case['unpinned_case']).scan(q,exact=True)
    if bad:raise AssertionError('fixed odd face did not pass full integer audit')
    u=[0]*n;v=[0]*n;u[6]=1;u[9]=u[15]=-1;v[7]=1
    result=compile_two_pin_guard(q,u,v,audit)
    if result['coefficients']!=tuple(data['best_core_coefficients']):raise AssertionError('guard identity does not reconstruct certificate')
    full=data['best_certificate'];current=load_modular_cache()[(1024,1,False)]
    if tuple(current[6])!=tuple(full['coefficients']):raise AssertionError('catalog does not contain the analysed point')
    report=dict(format='cryptoqubo.two-offset-guard-pattern.v1',source=source.relative_to(ROOT).as_posix(),
        source_SHA256=hashlib.sha256(source.read_bytes()).hexdigest(),modulus=1024,target=1,
        core_nonnegative_integer_audit=audit,restricted_core_coefficients=q,guard=result,
        identity='G=Q+2-2AB+(A-1)(z6-z9-z15)+(B-1)z7',
        zero_implication='z6+z7-z9-z15<=1 on all64 zeros of the18-bit core',
        proof='u,v<=1 everywhere. Single wrong pin has G>=Q+1. Both wrong pins have G>=Q; whenQ>=1 the gap follows,whenQ=0 the zero implication gives G>=1. Both correct pins give G=Q.',
        full_counted_interface_metrics=hardware_metrics(full['coefficients'],full['existing_variables']),
        reuse_scope='Generic guard identity is solver-free once a nonnegative core and its zero implication are certified. In this leaf the two ports are the ALREADY COUNTED radix offset digits;no hidden auxiliary bits.',
        unresolved='The18-bit core itself was coefficient-synthesized. This result does not construct that core uniformly across widths and does not prove O(r) modular inverse or factorization.',
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False)
    atomic_json(output,report);print(report['full_counted_interface_metrics'],flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source.resolve(),a.output)
