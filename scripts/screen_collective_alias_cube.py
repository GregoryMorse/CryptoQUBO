"""Exact native-cube screen of the concrete collective8192 alias chart."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_collective_alias_chart import paired_alias_chart,check_prefix_chart
from scripts.search_counted_half_state_merges import find_parity_cube_obstruction,replay_farkas
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(face_proof,direction,crossings,output):
    started=time.monotonic();face=json.loads(face_proof.read_text());d=json.loads(direction.read_text());trace=json.loads(crossings.read_text())
    base=dict(face['core_decoder']);old=tuple(face['zero_face']['selected_zero_words'])
    proposals={r['original_word']:r['new_word'] for r in trace['records'] if r['new_word'] is not None}
    base['selected']=paired_alias_chart(old,d['released_antipodal_pair_words'],proposals,base['width'])
    check_prefix_chart(base,base['selected']);new=tuple(w for w in base['selected'] if w not in set(old))
    proof=find_parity_cube_obstruction(base,maximum_triples=2100000,maximum_width=25,origins=new,require_all_invalid=False)
    result=dict(format='cryptoqubo.collective-alias-native-cube-screen.v1',
        status='exact_fixed_alias_chart_obstruction' if proof else 'no_obstruction_in_scanned_cube_grammar',
        case=base,new_zero_words=new,proof=proof,seconds=time.monotonic()-started,
        source_SHA256={p.as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in (face_proof,direction,crossings)},
        no_global_leaf_infeasibility_or_new_QUBO_claim=True)
    if proof:result['independent_replay']=replay_farkas(base,proof)
    atomic_json(output,result);print(dict(status=result['status'],seconds=result['seconds'],
        positive_rhs=proof['positive_rhs'] if proof else None),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--face-proof',type=Path,required=True)
    p.add_argument('--direction',type=Path,required=True);p.add_argument('--crossings',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.face_proof,a.direction,a.crossings,a.output)
