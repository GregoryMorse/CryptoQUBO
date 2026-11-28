"""Bind an affine decoder to the exact current phase; audit redundant states."""
from pathlib import Path
from collections import Counter
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.native_inverse_decoder import rephase,valid_core_words
from sat_qubo.dyadic_decoder_gauge import normalize_common_half
from scripts.synthesize_native_zero_basis import nearby_words
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(reference,kernel,master,output):
    began=time.monotonic();d=json.loads(reference.read_text());k=json.loads(kernel.read_text());r=json.loads(master.read_text())
    if output.exists()or r['kernel_sha256']!=hashlib.sha256(kernel.read_bytes()).hexdigest():raise ValueError('fresh source-bound semantic decoder required')
    n=k['core_variables'];kept=k['source_query']['retained_input_axes'];inputs=n-1-len(kept)
    if(n!=40 or d['replaced_outputs']!=k['source_query']['pair']or d['retained_current_outputs']!=kept
       or d['source_problem_sha256']!=k['source_problem_sha256']or d['carry_sha256']!=k['carry_sha256']):
        raise ValueError('reference compiler and current kernel use different arithmetic coordinates')
    leaf,difference=rephase(d['shared_leaf'],d['selected_phase_mask'],k['source_query']['phase_mask'],inputs,n-1)
    if len(leaf['left_weights'])!=n+3:raise ValueError('explicit three-free-high-bit interface required')
    raw=dict(modulus=leaf['modulus'],width=n+3,left_offset=leaf['left_offset'],right_offset=leaf['right_offset'],
             left_weights=leaf['left_weights'],right_weights=leaf['right_weights'],selected=())
    normalized,gauge=normalize_common_half(raw)
    decoder={key:normalized[key]for key in('modulus','left_offset','right_offset','left_weights','right_weights')};decoder['target']=1
    zeros=k['complete_good_zero_words'];m=decoder['modulus'];units=set()
    if not np.all(valid_core_words(zeros,decoder,n)):raise ValueError('a required semantic pair was lost')
    for word in zeros:
        for high in range(8):
            full=word|(high<<n)
            x=(decoder['left_offset']+sum(v*(full>>i&1)for i,v in enumerate(decoder['left_weights'])))%m
            y=(decoder['right_offset']+sum(v*(full>>i&1)for i,v in enumerate(decoder['right_weights'])))%m
            if x*y%m!=1:raise ValueError('literal full free-orbit arithmetic verification failed')
            units.add(x)
    if units!=set(range(1,m,2)):raise ValueError('not every odd unit has a required zero witness')
    retained_valid=valid_core_words(r['invalid_words'],decoder,n)
    W,formerly_invalid=nearby_words(zeros,n);valid_local=0
    for start in range(0,W.size,32768):
        local=valid_core_words(W.flat[start:start+32768],decoder,n)
        valid_local+=int(np.sum(local&formerly_invalid.flat[start:start+32768]))
    global_categories=Counter()
    for event in r['global_counterexamples']:
        valid=bool(valid_core_words([event['word']],decoder,n)[0]);energy=event['energy_numerator']
        category=('valid_arithmetic'if valid else'invalid_arithmetic')+('_negative_energy'if energy<0 else'_nonnegative_gap_below_one')
        global_categories[category]+=1
    result=dict(status='source_bound_native_affine_decoder_and_semantic_census_verified',
                source_reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),kernel_sha256=hashlib.sha256(kernel.read_bytes()).hexdigest(),
                source_master_sha256=hashlib.sha256(master.read_bytes()).hexdigest(),source_query=k['source_query'],
                core_bits=n,free_high_bits=3,decoder=decoder,old_reference_phase=d['selected_phase_mask'],current_phase=k['source_query']['phase_mask'],
                phase_XOR_difference=difference,common_half_gauge=list(gauge),required_core_zero_words=zeros,
                all_required_free_orbit_pairs_replayed=True,distinct_odd_units_covered=len(units),
                disjoint_decoder_ports=2+sum(map(bool,(*decoder['left_weights'],*decoder['right_weights']))),
                retained_rows=len(retained_valid),retained_rows_actually_arithmetic_valid=int(retained_valid.sum()),
                local_positivity_rows_actually_arithmetic_valid_with_duplicates=valid_local,
                local_rows_with_duplicates=W.size,global_counterexample_categories=dict(global_categories),
                correct_threshold_rule='0 for every arithmetic-valid native word,1 for every arithmetic-invalid native word;required selected zeros stay exactly zero for completeness',
                existing_catalog_entries_NOT_invalidated=True,strict_teacher_search_was_a_sufficient_restricted_family_NOT_the_full_arithmetic_search=True,
                energy_encoding_or_uniform_compiler_NOT_proved=True,public_catalog_mutated=False,seconds=time.monotonic()-began)
    atomic_json(output,result);print(result['status'],len(units),int(retained_valid.sum()),valid_local,dict(global_categories),result['seconds'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','kernel','master','output'):p.add_argument('--'+name,type=Path,required=True)
    v=p.parse_args();run(v.reference,v.kernel,v.master,v.output)
