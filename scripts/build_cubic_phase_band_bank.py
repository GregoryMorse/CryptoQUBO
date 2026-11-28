"""Build a targeted free-phase bank from exact quadratic/cubic correlations."""
from pathlib import Path
import argparse,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.parity_phase_spectrum import rank
from compiler.current_care_technology import pack
from scripts.probe_multioutput_count_top import source
from scripts.current_cell_source import EXPECTED
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.publish_signed_trit_circuit_gain import sha
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,SHARED_CATALOG


def run(output):
    if output.exists() or sha(SHARED_CATALOG)!=EXPECTED:raise ValueError('fresh pinned phase bank required')
    started=time.monotonic();current,parent,B,carry,_=source(32768);n=parent['variables'];rows=len(B);full=(1<<rows)-1
    cols=list(map(pack,B.T));spectrum=rank(cols,carry,rows,support_sizes=(2,3),limit=24)
    candidates=[];direct=None
    for item in spectrum['candidates']:
        phase=[0]*(n+1);labels=carry
        for i in item['indices']:phase[i+1]=1;labels^=cols[i]
        if labels>(labels^full):labels^=full;phase[0]^=1
        if item['direct_affine_phase']:
            direct=dict(phase=phase,physical_variable_count=n+1,complete_carry_phase_identity_verified=labels==0)
            break
        if not item['absolute_numerator']:continue
        candidates.append(dict(prefix_index=-1,name='free_phase_'+','.join(map(str,item['indices'])),gamma=0,
            phase=phase,retained=[],physical_variable_cost=n+3,
            score=item['absolute_numerator']/rows,ranking='exact_phase_correlation_NOT_feasibility'))
    raw=np.asarray(B,dtype=np.uint64);words=np.sum(raw*(np.uint64(1)<<np.arange(n,dtype=np.uint64)),axis=1)
    lookup={int(w):i for i,w in enumerate(words)};mask=(1<<n)-1
    permutation=[lookup.get(int(w)^mask,-1) for w in words]
    polarity='not_antipodal'
    if all(i>=0 for i in permutation):
        H=np.unpackbits(np.frombuffer(carry.to_bytes((rows+7)//8,'little'),dtype=np.uint8),bitorder='little')[:rows]
        polarity='odd' if np.array_equal(H[permutation],1-H) else 'even' if np.array_equal(H[permutation],H) else 'mixed'
    result=dict(status='exact_small_support_phase_bank_complete',source_catalog_sha256=EXPECTED,
        parent_fingerprint=inverse_leaf_fingerprint(parent),current_fingerprint=inverse_leaf_fingerprint(current),
        raw_carry_antipodal_polarity=polarity,phase_spectrum=spectrum,selected_candidates=candidates,
        point=direct,moment_census_complete=True,
        census_scope='Complete exact support2/3phase correlations,NOT a repeated second-moment or feasibility census.',
        catalog_mutated=False,uniform_linear_compiler_proved=False,seconds=time.monotonic()-started)
    atomic_json(output,result)
    print('PHASE_BANK','scanned',spectrum['scanned'],'nonzero',spectrum['nonzero_correlations'],
          'selected',len(candidates),'raw_polarity',polarity,'direct',direct is not None,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.output.resolve())
