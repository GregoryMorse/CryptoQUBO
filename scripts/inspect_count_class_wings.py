"""Read-only exact class-wing diagnostic on the archived, hash-bound geometry."""
from pathlib import Path
import json
import sys
import time
from itertools import combinations_with_replacement
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.odd_count_characteristic import prepare as characteristic,verify_class
from compiler.count_class_wing_geometry import prepare,all_differences,one_wing_class,wing_classes
from scripts.refreshed_count_source import CURRENT_FP


def main():
    started=time.monotonic();base=ROOT/'research_results/compact_campaign_20261001'
    archived=json.loads((base/'round2356/directions.json').read_bytes())
    if archived['source_fingerprint']!=CURRENT_FP:raise ValueError('archived source changed')
    g=archived['compact_quadratic_geometry']
    q=characteristic(g['q'],g['width'],g['old'],g['wanted'],archived['difference_bank'])
    c=verify_class(q,1092)
    p=prepare(g['q'],g['width'],g['old'],g['wanted'],q['U'],c)
    feasible=[];excluded=0
    for u in all_differences(p)[1:]:
        result=one_wing_class(p,u)
        if result['feasible']:feasible.append(dict(difference=u,**result))
        else:excluded+=1
    cases=[]
    for k,prefix in ((2,64),(3,24)):
        values=archived['difference_bank'][:prefix];hits=[];tested=0
        for indices in combinations_with_replacement(range(len(values)),k):
            result=wing_classes(p,[values[i] for i in indices]);tested+=1
            if result['feasible'] and len(hits)<3:hits.append(dict(indices=indices,**result))
        cases.append(dict(wing_classes=k,directions=len(values),tested=tested,first_hits=hits))
    print(json.dumps(dict(source_fingerprint=CURRENT_FP,envelope_rank=p['envelope_rank'],
        characteristic_alone_spans_target=p['target_in_single_characteristic_envelope'],
        one_wing_class_feasible_differences=len(feasible),exact_dual_excluded_differences=excluded,
        first_feasible=feasible[:3],other_cases=cases,seconds=time.monotonic()-started,
        scope='Archivedgeometrydiagnosticonly;notfreshcareadmissionorinteger-countfeasibility.')))


if __name__=='__main__':main()
