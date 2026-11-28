"""Independent scalar full-alias domains and contextual moment-certificate replay.

Does not certify numerical LP points or imply infeasibility of a full window.
Exact exclusions apply only to their chosen chart AND positive old-release
context, never to the general modular relation.
"""
from pathlib import Path
import argparse
import hashlib
import json
import sys
import time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.verify_collective_alias_benders import scalar_window_aliases
from scripts.search_counted_half_state_merges import replay_farkas
from scripts.probe_collective_alias_chart import check_prefix_chart
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,face_proof,direction,primal,output):
    started=time.monotonic();data=json.loads(source.read_text());face=json.loads(face_proof.read_text())
    d=json.loads(direction.read_text());p=json.loads(primal.read_text());face_hash=hashlib.sha256(face_proof.read_bytes()).hexdigest()
    if data['source_face_sha256']!=face_hash or p['source_face_sha256']!=face_hash:raise ValueError('different frozen face')
    base=face['core_decoder'];mask=(1<<base['width'])-1;representatives=d['released_antipodal_pair_words']
    positive={w for a in representatives for w in (a,mask^a)};fixed=set(face['zero_face']['selected_zero_words'])-positive
    if set(p['released_words'])!=positive or set(p['retained_zero_words'])!=fixed:raise ValueError('different retained/released context')
    axes=tuple(i for i,w in enumerate(base['right_weights']) if not w)
    if len(data['domains'])!=len(representatives):raise ValueError('an affected inverse pair was omitted')
    for a,domain in zip(representatives,data['domains']):
        expected=tuple(w for w in scalar_window_aliases(base,a,axes,maximum_axes=18) if w!=a)
        if tuple(domain)!=expected:raise ValueError('full alias domain omitted,added,or reordered a native word')
    certificates=[];seen=set()
    for row in [*data.get('inherited_exact_conditional_charts',()),*data['records']]:
        proof=row.get('exact_conditional_fixed_chart_obstruction',row.get('proof'))
        if proof is None:continue
        chosen=tuple(row['chosen_words'])
        if len(chosen)!=len(representatives) or any(w not in domain for w,domain in zip(chosen,data['domains'])):
            raise ValueError('conditional chart lies outside the declared full alias grammar')
        chart=tuple(sorted(fixed|{w for a in chosen for w in (a,mask^a)}));check_prefix_chart(base,chart)
        result=replay_farkas(dict(base,selected=chart),proof,positive_words=positive)
        if chosen not in seen:certificates.append(dict(chosen_words=chosen,rhs=result['rhs'],all_native_quadratic_moments_zero=True));seen.add(chosen)
    result=dict(format='cryptoqubo.independent-full-alias-descent.v1',status='full_domains_and_conditional_certificates_verified',
        source=source.as_posix(),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        complete_left_only_axes=axes,complete_domains=list(map(len,data['domains'])),
        exact_conditional_certificates=certificates,positive_word_context=sorted(positive),retained_zeros=len(fixed),
        coefficient_bounds_NOT_used_in_certificates=True,numeric_points_and_general_leaf_feasibility_NOT_certified=True,
        seconds=time.monotonic()-started)
    atomic_json(output,result);print(dict(status=result['status'],domains=result['complete_domains'],
        certificates=len(certificates),seconds=result['seconds']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','face-proof','direction','primal','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.source,a.face_proof,a.direction,a.primal,a.output)
