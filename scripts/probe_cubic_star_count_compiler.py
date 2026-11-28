"""Exact solver-free count compilation from the frontier cubic common-pair pattern."""
from pathlib import Path
import argparse,json,sys,time
import xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.cubic_star_count_compiler import search
from scripts.probe_multioutput_count_top import source
from scripts.current_cell_source import EXPECTED
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,SHARED_CATALOG


def run(output):
    if output.exists() or sha(SHARED_CATALOG)!=EXPECTED:raise ValueError('fresh source-bound cubic-star compiler checkpoint required')
    suites=list(ET.parse(output.parent/'controls.xml').getroot().iter('testsuite'))
    if (sum(int(s.get('tests',0)) for s in suites)<4 or
            any(int(s.get(k,0)) for s in suites for k in ('failures','errors','skipped'))):
        raise ValueError('all four count-discovery/reuse/phase native controls required')
    started=time.monotonic();current,parent,B,carry,_=source(32768);n=parent['variables']
    result=search(B,carry,maximum_new_outputs=current['variables']-n-2,maximum_count_bits=6)
    report=dict(status=result['status'],source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent),current_fingerprint=inverse_leaf_fingerprint(current),
        complete_parent_rows=len(B),result=result,point=None,solver_calls_in_compiler=0,
        catalog_mutated=False,uniform_linear_compiler_proved=False)
    if result['point'] is not None:
        p=result['point'];A=np.column_stack((np.ones(len(B),dtype=np.int64),B));m=parent['modulus']
        original_count=p['source_count_offset']+B@np.asarray(p['source_aggregate_weights'],dtype=np.int64)
        digits=[(original_count>>(w.bit_length()-1))&1 for w in p['weights']]
        left=parent['left_offset']+B@np.asarray(parent['left_weights'],dtype=np.int64)
        right=parent['right_offset']+B@np.asarray(parent['right_weights'],dtype=np.int64)
        all_digits=sum(digits,np.zeros(len(B),dtype=np.int64));inactive=sum((d for d,a in zip(digits,p['output_mask']) if not a),np.zeros(len(B),dtype=np.int64))
        pairs=set()
        for orbit in (0,1):
            L=(left+m*(A@np.asarray(p['phase'],dtype=np.int64)+all_digits+orbit))%(2*m)
            R=(right+m*(inactive+orbit))%(2*m)
            if np.any(L*R%(2*m)!=1):raise ValueError('cubic-star count arithmetic lift failed')
            pairs.update(zip(map(int,L),map(int,R)))
        if pairs!={(x,pow(x,-1,2*m)) for x in range(1,2*m,2)}:raise ValueError('cubic-star lift misses inverse unit pairs')
        report.update(status='FULL_CARE_SOLVER_FREE_STAR_COUNT_GAIN_NEEDS_public_typed_composition',
            point=dict(**p,physical_variable_count=n+len(p['weights'])+1,
                circuit_intermediate_outputs=sum(not a for a in p['output_mask']),
                all_physical_outputs_charged=True,complete_arithmetic_unit_pairs_verified=len(pairs)),
            public_typed_certificate_required_before_catalog=True)
    report['seconds']=time.monotonic()-started;atomic_json(output,report)
    print('CUBIC_STAR',report['status'],'common',result['common_coordinates'],
          'aggregates',len(result['aggregates']),'gain',report['point'] is not None,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.output.resolve())
