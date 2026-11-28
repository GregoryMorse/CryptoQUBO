"""Enumerate nine small arithmetic-preserving collective swap candidates.

No LP or full cube is run here. Exact minors identify conditional swaps
which cannot release ANY old zero equality; the rest remain proposals,
not QUBO constructions or claims of global feasibility.
"""
from itertools import combinations
from pathlib import Path
import argparse
import json
import sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_collective_alias_chart import paired_alias_chart,check_prefix_chart,swap_word
from scripts.diagnose_quadratic_zero_face import cut_rows,modular_pivots,replay
from scripts.diagnose_complement_zero_redundancy import exact_determinant
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(face_proof,direction,output):
    face=json.loads(face_proof.read_text());d=json.loads(direction.read_text());z=face['zero_face']
    selected=tuple(z['selected_zero_words']);n=z['width'];base=face['core_decoder'];replay(selected,z)
    pairs,bits,_C=cut_rows(selected,n);indices={w:i for i,w in enumerate(pairs)};mask=(1<<n)-1
    N=np.asarray(z['integer_row_relations'],dtype=np.int64);cases=[]
    for i,j in combinations(range(n),2):
        if base['right_weights'][i] or base['right_weights'][j] or not base['left_weights'][i] or (base['left_weights'][i]-base['left_weights'][j])%base['modulus']:continue
        proposals={w:swap_word(w,i,j) for w in d['released_antipodal_pair_words']}
        chart=paired_alias_chart(selected,d['released_antipodal_pair_words'],proposals,n);check_prefix_chart(base,chart)
        missing=set(selected)-set(chart);removed=tuple(sorted({indices[min(w,mask^w)] for w in missing}))
        row=dict(swap=[i,j],equal_left_weight=base['left_weights'][i],changed_old_words=len(missing),
            changed_antipodal_pairs=len(removed),status='identical_chart' if not removed else 'not_excluded_by_minor_test')
        if removed:
            kept=tuple(k for k in range(len(pairs)) if k not in removed)
            spin_witness=tuple(kept[k] for k in modular_pivots((2*bits[list(kept)]-1).T))
            dependency_witness=modular_pivots(N[:,removed].T)
            if len(spin_witness)==n and len(dependency_witness)==len(removed):
                a=exact_determinant((2*bits[list(spin_witness)]-1).tolist())
                b=exact_determinant(N[np.ix_(dependency_witness,removed)].tolist())
                if not a or not b:raise AssertionError('modular full-rank minor did not replay over integers')
                row.update(status='exact_old_zero_equality_release_noop',
                    certificate=dict(removed_pair_indices=removed,spin_pair_indices=spin_witness,spin_determinant=a,
                        dependency_row_indices=dependency_witness,dependency_determinant=b))
        cases.append(row)
    report=dict(format='cryptoqubo.collective-equal-weight-swap-candidates.v1',face_proof=face_proof.as_posix(),
        direction=direction.as_posix(),cases=cases,
        useful_face_release_proposals=[r['swap'] for r in cases if r['status']=='not_excluded_by_minor_test'],
        noop_does_NOT_prove_general_infeasibility_or_rule_out_extra_valid_zeros=True,
        new_QUBO_or_uniform_compiler_NOT_claimed=True)
    atomic_json(output,report);print(cases,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--face-proof',type=Path,required=True)
    p.add_argument('--direction',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.face_proof,a.direction,a.output)
