"""Reconstruct a saved alias-objective dual without rerunning its LP."""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_collective_alias_chart import recover_alias_objective_obstruction,check_prefix_chart
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,face_proof,output):
    started=time.monotonic();data=json.loads(source.read_text());face=json.loads(face_proof.read_text())
    if data['source_face_sha256']!=hashlib.sha256(face_proof.read_bytes()).hexdigest():raise ValueError('different frozen face')
    base=dict(face['core_decoder'],selected=tuple(face['zero_face']['selected_zero_words']));chart=tuple(data['selected_zero_words'])
    check_prefix_chart(base,chart)
    report=dict(format='cryptoqubo.exact-alias-objective-dual-recovery.v1',source=source.as_posix(),
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),source_face_sha256=data['source_face_sha256'],
        selected_zero_words=chart,status='recovering_exact_zero_row_projection',public_catalog_mutated=False)
    atomic_json(output,report)
    proof=recover_alias_objective_obstruction(base,chart,data['objective_dual_word_proposal'])
    report.update(status='exact_fixed_alias_chart_obstruction' if proof is not None else 'unresolved_exact_recovery',
        exact_alias_chart_obstruction=proof,seconds=time.monotonic()-started,
        no_general_leaf_infeasibility_or_uniform_compiler_claim=True)
    atomic_json(output,report);print(dict(status=report['status'],seconds=report['seconds'],
        rhs=proof['positive_rhs'] if proof else None,zero_rows=len(proof['zero_word_weights']) if proof else None),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--face-proof',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.source,a.face_proof,a.output)
