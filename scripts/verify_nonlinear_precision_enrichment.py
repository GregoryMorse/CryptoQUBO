"""Independent source-parity enumeration of nonlinear precision witnesses.

The producer enumerates Boolean pivot assignments. This replay enumerates
literal GF(2) parity masks instead and derives minimum scales from exact
odd-minor residuals. It checks reported histograms, concrete upgrade rows,
and dependent-coordinate witnesses without a QUBO or coefficient solver.
"""
from pathlib import Path
import argparse,hashlib,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.modular_qubo import compile_full_rank_power_two_quotient
from sat_qubo.shared_inverse_leaf import verify_shared_leaf,inverse_leaf_fingerprint
from scripts.polish_streaming_fixed_leaf import atomic_json


def minimum_scales(B,quotient,truth,modulus):
    inverse=np.asarray(quotient.inverse_pivot_matrix,dtype=np.int64)
    coefficients=inverse@truth[list(quotient.pivot_rows)]%modulus
    residual=(truth-B@coefficients)%modulus;combined=np.bitwise_or.reduce(residual,axis=0)
    return np.asarray([1 if value==0 else modulus//(int(value)&-int(value))for value in combined],dtype=np.int64)


def precision_statistics(bits,h,modulus):
    bits=np.asarray(bits,dtype=np.int64);h=np.asarray(h,dtype=np.int64)
    augmented=np.column_stack((bits,h));B=np.column_stack((np.ones(len(bits),dtype=np.int64),bits))
    E=np.column_stack((np.ones(len(bits),dtype=np.int64),augmented))
    old=compile_full_rank_power_two_quotient(B.tolist(),modulus)
    new=compile_full_rank_power_two_quotient(E.tolist(),modulus)
    normalized=augmented^augmented[0];n=bits.shape[1];new_counts={};all_counts={};upgraded=0
    for start in range(1,1<<(n+1),256):
        masks=np.arange(start,min(start+256,1<<(n+1)),dtype=np.int64)
        patterns=(masks[:,None]>>np.arange(n+1))&1
        truth=normalized@patterns.T&1
        a=minimum_scales(B,old,truth,modulus);b=minimum_scales(E,new,truth,modulus)
        if np.any(b>=modulus):raise ValueError('an enriched parity has no nonzero dyadic scale')
        is_new=(masks>>n)&1
        upgraded+=int(np.count_nonzero((is_new==0)&(b<a)))
        for value in b:all_counts[int(value)]=all_counts.get(int(value),0)+1
        for value in b[is_new!=0]:new_counts[int(value)]=new_counts.get(int(value),0)+1
    return dict(old_functions_with_strictly_improved_precision=upgraded,
                new_truth_minimum_scale_counts=new_counts,all_minimum_scale_counts=all_counts)


def verify_upgrade(B,E,old,new,proof,modulus):
    scale=proof['new_scale'];coefficients=proof['coefficients']
    if(type(scale)is not int or not 0<scale<modulus or len(coefficients)!=E.shape[1]or
       any(type(c)is not int or not 0<=c<modulus for c in coefficients)):
        raise ValueError('exact scaled Boolean upgrade required')
    values=E@np.asarray(coefficients,dtype=np.int64)%modulus
    if np.any((values!=0)&(values!=scale)):raise ValueError('upgrade is not Boolean at its claimed scale')
    truth=(values//scale).astype(np.int8)
    if hashlib.sha256(truth.tobytes()).hexdigest()!=proof['truth_sha256']:raise ValueError('upgrade truth changed')
    a=int(minimum_scales(B,old,truth[:,None],modulus)[0]);b=int(minimum_scales(E,new,truth[:,None],modulus)[0])
    if a!=proof['old_scale']or b!=scale or not a>b:raise ValueError('strict minimum-scale upgrade overclaimed')
    return True


def replay(report,source_loader=None):
    raws=[]
    for ref in report['source_refs']:
        raw=source_loader(ref['path'])if source_loader else(ROOT/ref['path']).read_bytes()
        if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('precision diagnostic source changed')
        raws.append(raw)
    source,screen,negative=map(json.loads,raws);parent=source['source_parent']
    if inverse_leaf_fingerprint(parent)!=report['source_fingerprint']or inverse_leaf_fingerprint(report['source_parent'])!=report['source_fingerprint']:
        raise ValueError('precision source parent changed')
    audit=verify_shared_leaf(parent);n=parent['variables'];m=parent['modulus']
    bits=(np.asarray(audit['all_zero_words'],dtype=np.int64)[:,None]>>np.arange(n))&1
    B=np.column_stack((np.ones(len(bits),dtype=np.int64),bits));old=compile_full_rank_power_two_quotient(B.tolist(),m)
    triples=[]
    for row in negative['records']:
        q=screen['records'][row['source_record_index']];index=q['representative_inventory_index']
        axes=source['window_inventory'][index]['removed_native_coordinates']
        if axes not in triples:triples.append(axes)
    expected=([dict(kind='majority3',axes=axes)for axes in triples]+
              [dict(kind='AND2',axes=[axes[0],axes[-1]])for axes in triples])[:6]
    if [r['spec']for r in report['records']]!=expected:raise ValueError('obstruction-guided specs changed')
    cache={};witnesses=dependent=0
    for row in report['records']:
        axes=row['spec']['axes'];kind=row['spec']['kind']
        h=(bits[:,axes].sum(axis=1)>=2).astype(np.int64)if kind=='majority3'else np.prod(bits[:,axes],axis=1)
        h=h^h[0];digest=hashlib.sha256(h.tobytes()).hexdigest()
        if digest!=row['h_truth_sha256']:raise ValueError('nonlinear coordinate truth changed')
        if row['status']=='already_in_old_GF2_span':
            phase=row['exact_GF2_phase']
            if len(phase)!=n+1 or np.any(B@np.asarray(phase,dtype=np.int64)%2!=h):raise ValueError('dependent enrichment witness false')
            dependent+=1;continue
        E=np.column_stack((B,h));new=compile_full_rank_power_two_quotient(E.tolist(),m)
        if digest not in cache:cache[digest]=precision_statistics(bits,h,m)
        statistics=cache[digest]
        if statistics['old_functions_with_strictly_improved_precision']!=row['old_functions_with_strictly_improved_precision']:
            raise ValueError('precision upgrade count changed')
        if statistics['new_truth_minimum_scale_counts']!={int(k):v for k,v in row['new_truth_minimum_scale_counts'].items()}:
            raise ValueError('new-function precision histogram changed')
        if statistics['all_minimum_scale_counts']!={int(k):v for k,v in row['enriched_module_metadata']['minimum_scale_counts'].items()}:
            raise ValueError('complete enriched precision histogram changed')
        for proof in row['best_precision_upgrades']:verify_upgrade(B,E,old,new,proof,m);witnesses+=1
        parity=np.bitwise_xor.reduce(bits[:,axes],axis=1);parity=parity^parity[0]
        if(int(minimum_scales(B,old,parity[:,None],m)[0])!=row['window_parity_old_scale']or
           int(minimum_scales(E,new,parity[:,None],m)[0])!=row['window_parity_enriched_scale']):
            raise ValueError('window parity precision changed')
    return dict(unique_nonlinear_enrichments_independently_enumerated=len(cache),
        dependent_enrichment_witnesses_checked=dependent,exact_strict_precision_upgrade_witnesses_checked=witnesses,
        independent_literal_parity_masks_NOT_producer_pivot_patterns=True,
        physical_QUBO_or_uniform_compiler_NOT_claimed=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=replay(json.loads(a.source.read_bytes()));atomic_json(a.output,result);print(result)
