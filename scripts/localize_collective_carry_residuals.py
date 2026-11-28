"""Localize actual carry-output subsets modulo the complete physical affine span.

Do not prescribe new output labels. Determine only whether a parity residual
of3/4known outputs is a function of a certified five-input window,up to affine
phase. Such a match defines a small multi-output ANY-cell synthesis target.
All fiber identities are replayed on every actual parent care input.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.mine_conditioned_facet_carry_coordinates import bit_column


def run(source,output):
    started=time.monotonic();saved=json.loads(source.read_text());data=json.loads((ROOT/saved['source']).read_text())
    if hashlib.sha256((ROOT/saved['source']).read_bytes()).hexdigest()!=saved['source_sha256']:raise ValueError('original care source changed')
    words=data['input_words'];n=data['inputs'];bank=saved['coordinate_bank'];known=saved['known_bank_indices'];N=len(words)
    affine=((1<<N)-1,*(sum(((w>>j)&1)<<i for i,w in enumerate(words))for j in range(n)))
    targets=[]
    for count in(3,4):
        for positions in combinations(range(len(known)),count):
            column=0
            for j in positions:column^=bank[known[j]]['column']
            targets.append((positions,column))
    cases=[];seen=set();windows=0
    for group_index,group in enumerate(saved['coordinate_feature_groups']):
        if len(group['forms'])!=5:continue
        windows+=1;patterns=group['patterns'];observed=sorted(set(patterns));columns=tuple(bit_column([int(p==x)for p in patterns])for x in observed)
        span=BinarySpan((*affine,*columns))
        for replaced,target in targets:
            rem,mask=span.reduce(target)
            if rem:continue
            phase=tuple(mask>>i&1 for i in range(n+1));f=sum((mask>>(n+1+j)&1)<<j for j in range(len(observed)))
            key=(replaced,tuple(patterns),f,phase)
            if key in seen:continue
            seen.add(key)
            for i,w in enumerate(words):
                local=f>>observed.index(patterns[i])&1;phi=phase[0]
                for j,p in enumerate(phase[1:]):phi^=p*(w>>j&1)
                if local^phi!=target>>i&1:raise ValueError('collective fiber-affine identity failed exact replay')
            cases.append(dict(replaced_output_positions=replaced,new_output_target=len(replaced)-1,
                group_index=group_index,input_forms=group['forms'],observed_input_patterns=observed,
                parity_function=f,global_affine_phase=phase,old_parent_rows_replayed=N))
    result=dict(format='cryptoqubo.localized-collective-carry-parity-targets.v1',
        status='exact_small_multioutput_targets_found'if cases else'no_targets_in_this_five_input_window_grammar',
        source=source.as_posix(),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        original_care_source=saved['source'],inputs=n,complete_care_rows=N,windows=windows,
        original_output_subsets=len(targets),matches=len(cases),cases=cases,
        no_new_output_labels_prescribed=True,all_global_native_affine_phase_choices_tested_by_span_membership=True,
        general_QUBO_or_wider_window_infeasibility_NOT_claimed=True,public_modular_catalog_mutated=False,seconds=time.monotonic()-started)
    atomic_json(output,result);print({k:result[k]for k in('status','windows','original_output_subsets','matches','seconds')},flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.source,a.output)
