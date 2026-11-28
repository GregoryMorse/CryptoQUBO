"""Scalar affine-identity/teacher/Farkas replay, independent of pivot producer."""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.search_counted_half_state_merges import replay_farkas
from sat_qubo.modular_qubo import _covered_residues


def verify_alias_census(case,domains,census):
    """Independent subset-sum counts + scalar validity prove pool completeness."""
    n=case['width'];m=case['modulus'];mask=(1<<n)-1
    right=tuple(i for i,v in enumerate(case['right_weights']) if v);rightmask=sum(1<<i for i in right)
    left=tuple(i for i in range(n) if i not in right);counts=[0]*m;counts[0]=1
    for axis in left:
        weight=case['left_weights'][axis]
        counts=[counts[r]+counts[(r-weight)%m] for r in range(m)]
    expected={}
    for digit in range(1<<len(right)):
        fixed=sum((digit>>j&1)<<i for j,i in enumerate(right))
        x=(case['left_offset']+sum(v*(fixed>>i&1) for i,v in enumerate(case['left_weights'])))%m
        y=(case['right_offset']+sum(v*(fixed>>i&1) for i,v in enumerate(case['right_weights'])))%m
        expected[fixed]=counts[(pow(y,-1,m)-x)%m]
    actual={};seen=set()
    for domain in domains:
        for a in domain:
            for word in (a,mask^a):
                if word in seen:raise ValueError('duplicate native alias in declared complete pool')
                seen.add(word);fixed=word&rightmask;actual[fixed]=actual.get(fixed,0)+1
                x=(case['left_offset']+sum(v*(word>>i&1) for i,v in enumerate(case['left_weights'])))%m
                y=(case['right_offset']+sum(v*(word>>i&1) for i,v in enumerate(case['right_weights'])))%m
                if x*y%m!=1:raise ValueError('arithmetically invalid native alias in pool')
    if actual!=expected:raise ValueError('independent per-fiber subset-sum count differs')
    if (len(seen)!=census['valid_aliases_including_complements'] or
            hashlib.sha256(json.dumps(domains).encode()).hexdigest()!=census['pool_sha256']):
        raise ValueError('declared alias census or pool hash changed')
    return dict(all_native_valid_aliases=len(seen),all_inverse_prefixes=len(expected),
        per_fiber_count_min=min(expected.values()),per_fiber_count_max=max(expected.values()),
        exact_DP_count_and_scalar_validity_and_no_duplicates=True,pool_completeness_proved_by_cardinality=True)


def verify_record(base,forms,record):
    n=base['width'];m=base['modulus'];child=record['case'];count=child['width']
    if child['modulus']!=m or len(forms) not in (1,2) or any(len(row)!=n for _,row in forms):raise ValueError('decoder dimensions changed')
    if record['target_counted_variables']!=8+sum(bool(v) for v in child['left_weights'])+sum(bool(v) for v in child['right_weights']):
        raise ValueError('missing counted semantic ports')
    if any(not l and not r for l,r in zip(child['left_weights'],child['right_weights'])):raise ValueError('hidden auxiliary state')
    for side in ('left','right'):
        if len(child[side+'_weights'])!=count:raise ValueError('child decoder dimensions changed')
        weights=child[side+'_weights'];high=(m//8,m//4,m//2)
        if side=='left':high=tuple(-v%m for v in high)
        if _covered_residues(m,(child[side+'_offset'],*weights,*high))!=frozenset(range(m)):
            raise ValueError('child full-residue interface incomplete')
    for derivation in record['derivations']:
        active_forms=derivation.get('forms',forms)
        pivots=derivation['pivots'];retired=derivation['retired_axes'];kept=derivation['kept_old_axes']
        if (len(pivots)!=len(active_forms) or len(set(pivots))!=len(pivots) or len(kept)!=count or len(set(kept))!=count
                or set(kept)&set(retired) or set(kept)|set(retired)!=set(range(n))):raise ValueError('incomplete coordinate accounting')
        def new_values(bits):
            values=list(bits)
            for axis,(constant,row) in zip(pivots,active_forms):values[axis]=constant+sum(a*b for a,b in zip(row,bits))
            return tuple(values[i] for i in kept)
        # These n+1 scalar evaluations certify the entire affine identity,
        # not just the mapped teacher or a random sample.
        for word in (0,*(1<<i for i in range(n))):
            old=[word>>i&1 for i in range(n)];new=new_values(old)
            for side in ('left','right'):
                a=base[side+'_offset']+sum(v*b for v,b in zip(base[side+'_weights'],old))
                b=child[side+'_offset']+sum(v*z for v,z in zip(child[side+'_weights'],new))
                if (a-b)%m:raise ValueError('exact affine decoding identity failed')
        mapped=[]
        for word in base['selected']:
            values=new_values([word>>i&1 for i in range(n)])
            if any(v not in (0,1) for v in values):raise ValueError('nonbinary root coordinate on required zero')
            mapped.append(sum(v<<i for i,v in enumerate(values)))
        if set(mapped)!=set(child['selected']):raise ValueError('projected teacher was changed')
    for word in child['selected']:
        values=[(child[s+'_offset']+sum(v*(word>>i&1) for i,v in enumerate(child[s+'_weights'])))%m for s in ('left','right')]
        if values[0]*values[1]%m!=1:raise ValueError('child required zero is arithmetically invalid')
    if record.get('exact_proof') is not None:replay_farkas(child,record['exact_proof'])
    return dict(derivations_verified=len(record['derivations']),retained_zeros=len(child['selected']),
        target_counted_variables=record['target_counted_variables'],affine_identity_on_all_integer_assignments=True,
        both_full_residue_interfaces_DP_verified=True)


def run(source,reference,face_proof,mode_proof,phase,output,*,all_fiber_search=None):
    data=json.loads(source.read_text());face=json.loads(face_proof.read_text());mode=json.loads(mode_proof.read_text());lp=json.loads(phase.read_text())
    if (data['source_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()
            or face['source_sha256']!=data['source_sha256'] or data['source_face_sha256']!=hashlib.sha256(face_proof.read_bytes()).hexdigest()
            or lp['source_sha256']!=hashlib.sha256(source.read_bytes()).hexdigest()):raise ValueError('different frozen sources')
    base=dict(face['core_decoder']);base['selected']=tuple(sorted(set(face['zero_face']['selected_zero_words'])-set(mode['released_words'])))
    checks=[verify_record(base,data['forms'],record) for record in data['cases']]
    record=next(r for r in data['cases'] if r['id']==lp['case_id'])
    if lp['case']!=record['case'] or lp['status']!='exact_retained_rechart_teacher_infeasible':raise ValueError('different or unresolved teacher phase')
    proof=replay_farkas(record['case'],lp['exact_proof'])
    result=dict(format='cryptoqubo.independent-collective-release-rechart.v1',status='rechart_arithmetic_and_partial_teacher_exclusion_verified',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),phase_sha256=hashlib.sha256(phase.read_bytes()).hexdigest(),
        records=checks,exact_partial_teacher_Farkas=proof,
        global_radix_infeasibility_or_uniform_lower_bound_NOT_claimed=True,public_catalog_mutated=False)
    if all_fiber_search is not None:
        from scripts.search_recharted_all_fiber_energy import all_pair_domains
        search=json.loads(all_fiber_search.read_text())
        if search['case']!=record['case'] or search['case_id']!=record['id']:raise ValueError('different all-fiber search geometry')
        domains,_,census=all_pair_domains(record['case'])
        if census!=search['alias_census']:raise ValueError('search pool changed')
        result['all_fiber_pool']=verify_alias_census(record['case'],domains,census)
        result['all_fiber_search_sha256']=hashlib.sha256(all_fiber_search.read_bytes()).hexdigest()
    atomic_json(output,result);print(result,flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('source','reference','face-proof','mode-proof','phase','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--all-fiber-search',type=Path);a=p.parse_args()
    run(a.source,a.reference,a.face_proof,a.mode_proof,a.phase,a.output,all_fiber_search=a.all_fiber_search)
