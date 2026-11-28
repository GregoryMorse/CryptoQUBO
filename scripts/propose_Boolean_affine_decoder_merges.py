"""Exact Boolean-affine coordinate dictionary and two-column projections.

Enumerate ALL Boolean functions in the affine span of a small unit code,
up to output NOT. The code may use old energy zeros or a complete section
of arithmetic-valid words with POSITIVE old energy. Try replacing two old columns by one dictionary
coordinate when a retired coefficient is a unit modulo the modulus. This
is an arithmetic proposal, not a claim that quadratic energies are closed
under projection. Every proposed chart needs a fresh separator solve.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,math,sys,time
import numpy as np
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import (
    SHARED_CATALOG,SHARED_MAXQ2_CATALOG,inverse_leaf_fingerprint,verify_shared_leaf)
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_small_NAE_merge_charts import canonical_chart,chart_key,run as separate
from compiler.modular_boolean_dictionary import Boolean_modular_affine_family


def Boolean_affine_family(bits):
    B=sp.Matrix(np.column_stack((np.ones(len(bits),dtype=np.int64),bits)))
    columns=list(B.rref()[1]);basis=B[:,columns];pivots=list(basis.T.rref()[1]);d=len(columns)
    if not 1<=d<=16:raise ValueError('exact dictionary guard: at most16 independent coordinates')
    inverse=basis[pivots,:].inv();evaluation=basis*inverse
    D=math.lcm(*(int(v.q)for v in inverse),*(int(v.q)for v in evaluation))
    if D>=10**8:raise ValueError('dictionary exact arithmetic envelope exceeded')
    A=np.asarray(inverse*D,dtype=np.int64);E=np.asarray(evaluation*D,dtype=np.int64)
    if max(np.abs(A).sum(axis=1).max(),np.abs(E).sum(axis=1).max())>=2**50:
        raise ValueError('unsafe dictionary int64 envelope')
    answer=[]
    for start in range(0,1<<d,256):
        patterns=((np.arange(start,min(start+256,1<<d),dtype=np.int64)[:,None]>>np.arange(d))&1).T
        values=E@patterns
        keep=np.all((values==0)|(values==D),axis=0)&(values[0]==0)&np.any(values!=0,axis=0)
        numerators=A@patterns[:,keep]
        for k,truth in enumerate((values[:,keep]//D).T):
            coefficient=np.zeros(B.shape[1],dtype=np.int64);coefficient[columns]=numerators[:,k]
            answer.append((coefficient,truth.astype(np.int8)))
    answer.sort(key=lambda r:(int(np.count_nonzero(r[0][1:])),int(np.abs(r[0]).sum()),tuple(r[0])))
    metadata=dict(affine_span_rank=d,source_coordinate_basis_columns=columns,pivot_rows=pivots,
        coefficient_denominator=D,Boolean_functions_up_to_NOT=len(answer),
        Boolean_function_enumeration_complete_in_source_affine_span=True,
        coefficient_representations_complete=bool(d==B.shape[1]))
    return answer,metadata


def hypothesis_words(parent,audit,mode='all'):
    words=audit['all_zero_words']
    if mode=='all':return list(words)
    if mode not in('one_per_unit','complement_section','arithmetic_section','arithmetic_complement_section'):
        raise ValueError('unknown hypothesis domain')
    m=parent['modulus'];n=parent['variables'];groups={}
    if mode.startswith('arithmetic_'):
        if n>15:raise ValueError('arithmetic section oracle limited to15 coordinates')
        all_words=np.arange(1<<n,dtype=np.int64)
        bits=((all_words[:,None]>>np.arange(n))&1)
        X=(parent['left_offset']+bits@np.asarray(parent['left_weights']))%m
        Y=(parent['right_offset']+bits@np.asarray(parent['right_weights']))%m
        words=all_words[X*Y%m==1].tolist()
    for word in words:
        a=(parent['left_offset']+sum(w*(word>>i&1)for i,w in enumerate(parent['left_weights'])))%m
        groups.setdefault(a,[]).append(word)
    selected={};mask=(1<<n)-1
    for a in sorted(groups):
        if a in selected:continue
        word=min(groups[a],key=lambda w:(w.bit_count(),w));selected[a]=word
        opposite=(-a)%m
        if mode in('complement_section','arithmetic_complement_section')and opposite!=a and opposite not in selected:
            selected[opposite]=word^mask if word^mask in groups[opposite]else min(
                groups[opposite],key=lambda w:(w.bit_count(),w))
    return sorted(selected.values())


def collapse_hypothesis_aliases(bits,columns,offsets,modulus):
    """Only decoder arithmetic is transported; no polynomial is projected."""
    groups={};values=[];weights=[];aliases=[];offsets=offsets.copy()
    for i in range(bits.shape[1]):
        phase=int(bits[0,i]);canonical=bits[:,i]^phase
        offsets=(offsets+phase*columns[i])%modulus
        if not np.any(canonical):aliases.append((None,phase,0));continue
        key=canonical.tobytes()
        if key not in groups:
            groups[key]=len(values);values.append(canonical);weights.append(np.zeros(2,dtype=np.int64))
        g=groups[key];weights[g]=(weights[g]+(1-2*phase)*columns[i])%modulus
        aliases.append((g,phase,1-2*phase))
    if not weights:return np.empty((len(bits),0),dtype=np.int64),np.empty((0,2),dtype=np.int64),offsets,aliases,[]
    weights=np.asarray(weights);keep=np.flatnonzero(np.any(weights!=0,axis=1))
    return np.column_stack(values)[:,keep],weights[keep],offsets,aliases,keep.tolist()


def proposals_for_parent(parent,excluded=(),maximum=96,care_words=None,allow_arithmetic_words=False,
                         modular_coefficients=False):
    n=parent['variables'];m=parent['modulus']
    if not 2<=n<=15:raise ValueError('bounded parent: two through15 variables required')
    audit=verify_shared_leaf(parent);words=audit['all_zero_words']if care_words is None else sorted(set(care_words))
    source_words=set(audit['all_zero_words'])
    if any(type(w)is not int or not 0<=w<1<<n or(not allow_arithmetic_words and w not in source_words)for w in words):
        raise ValueError('hypothesis words must be exact source zeros')
    covered={(parent['left_offset']+sum(w*(word>>i&1)for i,w in enumerate(parent['left_weights'])))%m for word in words}
    if len(covered)!=audit['unit_pairs']:raise ValueError('hypothesis requires complete unit coverage')
    bits=((np.asarray(words,dtype=np.int64)[:,None]>>np.arange(n))&1)
    family,metadata=(Boolean_modular_affine_family(bits,m)if modular_coefficients else Boolean_affine_family(bits))
    D=metadata['coefficient_denominator']
    columns=np.asarray(list(zip(parent['left_weights'],parent['right_weights'])),dtype=np.int64)
    offsets=np.asarray([parent['left_offset'],parent['right_offset']],dtype=np.int64)
    decoded=(offsets+bits@columns)%m
    if np.any(decoded[:,0]*decoded[:,1]%m!=1):raise ValueError('hypothesis contains an arithmetically invalid word')
    seen=set(excluded);proposals=[];tested=0
    def emit(new_columns,new_offsets,new_bits,details,construction):
        new_bits,new_columns,new_offsets,aliases,kept=collapse_hypothesis_aliases(new_bits,new_columns,new_offsets,m)
        if not 0<len(new_columns)<n:return
        if np.any((new_offsets+new_bits@new_columns)%m!=decoded):
            raise AssertionError('Boolean-affine projection changed decoded arithmetic')
        L,R=new_columns.T.tolist();lo,ro=map(int,new_offsets)
        mapped=sorted({sum(int(b)<<r for r,b in enumerate(row))for row in new_bits})
        proposal=dict(modulus=m,source_population='verified_Boolean_affine_dictionary_parent',
            source_fingerprint=inverse_leaf_fingerprint(parent),source_variables=n,
            proposed_variables=len(new_columns),construction_type=construction,
            left_offset=lo,right_offset=ro,left_weights=L,right_weights=R,
            mapped_source_zero_words=mapped,semantic_pairs_preserved=audit['unit_pairs'],
            source_coordinate_hypothesis_words=words,
            source_hypothesis_uses_only_old_energy_zeros=set(words)<=source_words,
            all_parent_zero_words_used_for_coordinate_hypothesis=words==audit['all_zero_words'],
            post_projection_aliases=aliases,retained_projected_group_indices=kept,
            separator_constructed=False,quadraticity_NOT_assumed=True,**details)
        key=chart_key(canonical_chart(proposal))
        if key not in seen:seen.add(key);proposals.append(proposal)
    emit(columns,offsets,bits,dict(merged_pair=None),
        'arithmetic_hypothesis_boolean_alias_projection_and_new_separator')
    for index,(numerator,truth)in enumerate(family):
        # Use D*z=A0+sum(Ai*bi) WITHOUT dividing modulo m. This also works
        # when D is a nonunit (notably half-integral dyadic coordinates).
        divisor=math.gcd(D,*(int(a)for a in numerator))
        denominator=D//divisor;reduced=numerator//divisor
        alpha=reduced%m;support=np.flatnonzero(alpha[1:]).tolist()
        for j,k in combinations(support,2):
            tested+=1
            anchor=j if math.gcd(int(alpha[j+1]),m)==1 else k
            if math.gcd(int(alpha[anchor+1]),m)!=1:continue
            v=columns[anchor]*pow(int(alpha[anchor+1]),-1,m)%m
            if np.any(alpha[j+1]*v%m!=columns[j])or np.any(alpha[k+1]*v%m!=columns[k]):continue
            retained=[r for r in range(n)if r not in(j,k)]
            new_columns=np.vstack(((columns[retained]-alpha[np.asarray(retained)+1,None]*v)%m,denominator*v%m))
            new_offsets=(offsets-alpha[0]*v)%m
            new_bits=np.column_stack((bits[:,retained],truth))
            emit(new_columns,new_offsets,new_bits,dict(merged_pair=[j,k],
                Boolean_family_index=index,affine_numerator=reduced.tolist(),affine_denominator=denominator,
                coefficient_identity_modulus=m if modular_coefficients else None,
                ),('prime_field_Boolean_coordinate_projection_and_new_separator'if modular_coefficients else
                    'Boolean_affine_coordinate_projection_with_modular_two_column_readout_and_alias_cleanup'))
            if len(proposals)>=maximum:
                return proposals,dict(metadata,status='arithmetic_proposal_limit_reached',
                    two_column_readouts_tested=tested,projection_enumeration_complete=False)
    return proposals,dict(metadata,status='finite_unit_retired_coefficient_projection_scan_complete',
        two_column_readouts_tested=tested,projection_enumeration_complete=True,
        nonunit_retired_coefficients_NOT_exhausted=True)


def run(output,moduli,candidate_sources=(),exclude_proposals=(),maximum=96,hypothesis_modes=('all',),
        modular_coefficients=False):
    if output.exists():raise ValueError('fresh immutable Boolean-affine proposal report required')
    parents=[];excluded=set();seen=set();records=[];proposals=[];portfolio=[];started=time.monotonic()
    for source in exclude_proposals:
        for p in json.loads(source.read_bytes())['proposals']:
            if p['proposed_variables']<=14:excluded.add(chart_key(canonical_chart(p)))
    for path in(SHARED_CATALOG,SHARED_MAXQ2_CATALOG):
        data=json.loads(path.read_bytes());parents.extend(data['entries']);parents.extend(data.get('coefficient_frontier_variants',[]))
    for path in candidate_sources:
        data=json.loads(path.read_bytes());parents.extend(r['candidate']for r in data['records']if r['candidate']is not None)
    for parent in parents:
        if parent['modulus']not in moduli or not 2<=parent['variables']<=15:continue
        identity=inverse_leaf_fingerprint(parent)
        if identity in seen:continue
        seen.add(identity)
        audit=verify_shared_leaf(parent);domains=set();retained_parent=False
        for mode in hypothesis_modes:
            care=hypothesis_words(parent,audit,mode)
            if tuple(care)in domains:continue
            domains.add(tuple(care))
            found,metadata=proposals_for_parent(parent,excluded,maximum,care_words=care,
                allow_arithmetic_words=mode.startswith('arithmetic_'),modular_coefficients=modular_coefficients)
            for p in found:excluded.add(chart_key(canonical_chart(p)))
            if found and not retained_parent:portfolio.append(parent);retained_parent=True
            proposals.extend(found)
            row=dict(modulus=parent['modulus'],variables=parent['variables'],source_fingerprint=identity,
                source_hypothesis_mode=mode,source_hypothesis_words=len(care),
                new_arithmetic_charts=len(found),**metadata);records.append(row)
            atomic_json(output,dict(status='in_progress',source_points_examined=records,proposals=proposals))
            print(parent['modulus'],parent['variables'],mode,metadata['Boolean_functions_up_to_NOT'],len(found),metadata['status'],flush=True)
    result=dict(status='finite_Boolean_affine_decoder_projection_proposals_complete',
        source_catalog_sha256=hashlib.sha256(SHARED_CATALOG.read_bytes()).hexdigest(),
        verified_candidate_parent_portfolio=portfolio,source_points_examined=records,proposals=proposals,
        polynomial_feasibility_NOT_established=True,prime_field_dictionary_used=modular_coefficients,
        seconds=time.monotonic()-started)
    atomic_json(output,result);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--moduli',type=int,nargs='+',required=True)
    p.add_argument('--candidate-source',type=Path,action='append',default=[])
    p.add_argument('--exclude-proposals',type=Path,action='append',default=[])
    p.add_argument('--maximum-per-parent',type=int,default=96)
    p.add_argument('--modular-coefficients',action='store_true',
        help='enumerate Boolean functions in the prime-field, rather than real, affine span')
    p.add_argument('--hypothesis-mode',nargs='+',choices=('all','one_per_unit','complement_section',
        'arithmetic_section','arithmetic_complement_section'),default=['all'])
    p.add_argument('--separator-output',type=Path);p.add_argument('--seconds',type=float,default=65)
    a=p.parse_args();run(a.output,set(a.moduli),a.candidate_source,a.exclude_proposals,a.maximum_per_parent,
        a.hypothesis_mode,a.modular_coefficients)
    if a.separator_output:separate(a.output,a.separator_output,a.seconds)
