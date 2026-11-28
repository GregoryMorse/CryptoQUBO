"""Independent scalar integer replay of a fixed-teacher dual certificate."""
from pathlib import Path
from itertools import combinations
import argparse
import json
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.search_offset_routed_inverse_leaf import offset_geometry
from scripts.polish_streaming_fixed_leaf import atomic_json


def replay_data(data):
    certificate=data['integer_certificate']
    if certificate is None:raise ValueError('integer weighted-row proof required')
    # The claim is conditional on the stated teacher zeros, not on whether
    # the old polynomial is nonnegative. No large cube audit is needed to
    # verify this finite linear identity. All witness labels are recomputed.
    if data.get('state_axis') is not None:
        from scripts.split_counted_state_digit import split_state_case
        case=split_state_case(data['state_axis'],source=data['seed_source'],digit_weights=data.get('digit_weights'))
    else:case=offset_geometry(4096,source=data['seed_source'],frontier=True)
    n=case['width']
    if tuple(case['seed'])!=tuple(data['seed_core_coefficients']):raise ValueError('source geometry changed')
    if tuple(case['selected'])!=tuple(data['teacher_zero_words']):raise ValueError('teacher witnesses changed')
    teachers=set(case['selected']);weighted=[0]*len(case['seed']);rhs=0
    def vector(word):
        if type(word) is not int or not 0<=word<1<<n:raise ValueError('bounded exact word required')
        bits=tuple(word>>i&1 for i in range(n))
        F=(*bits,*(bits[i]*bits[j] for i in range(n) for j in range(i+1,n)),1)
        left=(case['left_offset']+sum(w*b for w,b in zip(case['left_weights'],bits)))%4096
        right=(case['right_offset']+sum(w*b for w,b in zip(case['right_weights'],bits)))%4096
        return F,int(left*right%4096!=1)
    for word,multiplier in certificate['inequality_word_weights']:
        if type(multiplier) is not int or multiplier<0:raise ValueError('nonnegative integer inequality multiplier required')
        F,gap=vector(word);rhs+=multiplier*gap
        for i,v in enumerate(F):weighted[i]+=multiplier*v
    for word,multiplier in certificate['zero_word_weights']:
        if word not in teachers or type(multiplier) is not int:raise ValueError('stated teacher equality required')
        F,gap=vector(word)
        if gap:raise AssertionError('an equality witness is not arithmetically valid')
        for i,v in enumerate(F):weighted[i]+=multiplier*v
    if tuple(weighted)!=tuple(certificate['full_weighted_coefficients']) or rhs!=certificate['rhs']:
        raise AssertionError('weighted quadratic identity failed scalar integer replay')
    columns=tuple(data.get('graph_columns',range(len(weighted))));restricted=sum(abs(weighted[i]) for i in columns);full=sum(map(abs,weighted))
    if restricted!=certificate.get('restricted_weighted_coefficient_l1',restricted) or full!=certificate['full_weighted_coefficient_l1']:
        raise AssertionError('norm bound accounting differs')
    nonzero=[(i,v) for i,v in enumerate(weighted) if v];forced=None
    if len(nonzero)==1:
        index,multiplier=nonzero[0]
        if n<=index<len(weighted)-1 and multiplier==1:
            forced=dict(ports=list(combinations(range(n),2))[index-n],minimum_coefficient=rhs,invalid_gap_normalization=1)
    digit_replay=None
    if data.get('digit_label_pruning') is not None:
        split=case['state_split']
        if len(split['axes'])!=1:raise ValueError('one-digit certificate required')
        axis=split['axes'][0];clone=split['clones'][0];original=case['original_offset_case']['left_weights'][axis]
        rows_with_bits=[(tuple(word>>i&1 for i in range(n)),multiplier) for word,multiplier in certificate['inequality_word_weights']]
        for word,multiplier in certificate['zero_word_weights']:
            if ((word>>axis)^(word>>clone))&1:raise AssertionError('teacher equality changes with the digit')
        survivors=[]
        for digit in range(1,4096):
            if digit==original:continue
            weights=list(case['left_weights']);weights[axis]=(original-digit)%4096;weights[clone]=digit
            value=0
            for bits,multiplier in rows_with_bits:
                x=(case['left_offset']+sum(w*b for w,b in zip(weights,bits)))%4096
                y=(case['right_offset']+sum(w*b for w,b in zip(case['right_weights'],bits)))%4096
                value+=multiplier*int(x*y%4096!=1)
            if value<=2*full:survivors.append(digit)
        if survivors!=data['digit_label_pruning']['candidate_digits']:
            raise AssertionError('direct full decoder sum disagrees with digit exception formula')
        digit_replay=dict(admissible_digits=4094,candidate_digits=survivors,
            pruned_digits=4094-len(survivors),independent_direct_decoder_sums=True)
    return dict(exact_scalar_integer_identity_verified=True,rhs=rhs,
        restricted_weighted_coefficient_l1=restricted,full_weighted_coefficient_l1=full,
        forced_single_coupling=forced,inequality_witnesses=len(certificate['inequality_word_weights']),
        teacher_equalities=len(certificate['zero_word_weights']),
        exact_digit_family_replay=digit_replay,
        scope='All quadratic coefficients allowed, but stated teacher zeros must be retained and invalid energies are at least1',
        all_transversal_or_all_radix_claim=False)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=replay_data(json.loads(a.source.read_text()));atomic_json(a.output,result);print(result,flush=True)
