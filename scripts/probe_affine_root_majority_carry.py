"""Complete one/two AND/Maj search on an explicit finite affine-root pool.

Enumerate root triples, not pairs of triples. A random XOR-linear64-bit
fingerprint permits sorted meet-in-the-middle in linear storage; EVERY
potential match is replayed against the full exact truth vector. Hashes do
not certify identities. No coefficient bound and no new input variables.
Conditional graph penalties still require an independent off-parent repair.
"""
from pathlib import Path
from itertools import combinations, combinations_with_replacement
from random import Random
import argparse, hashlib, json, math, sys, time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.probe_affine_root_product_carry import prepare_inputs, affine_and_penalty
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.compile_conditional_promoted_carry import promoted_port_accounting
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.modular_cache import _zero_auxiliary_vector
from compiler.affine_root_qubo import affine_count_gate_penalty


def fingerprint(vector,masks):
    return sum(((vector&mask).bit_count()&1)<<i for i,mask in enumerate(masks))


def affine_majority_penalty(forms,output,width):
    if len(forms)!=3 or any(len(row)!=len(forms[0][1]) for _,row in forms):
        raise ValueError('three aligned exact affine input forms required')
    n=len(forms[0][1]);linear=[0]*width;pairs={};constant=0
    if not n<=output<width or any(type(v) is not int for c,row in forms for v in (c,*row)):
        raise ValueError('exact affine forms and fresh output required')
    for (c,a),(d,b) in combinations(forms,2):
        constant+=c*d
        for i in range(n):
            linear[i]+=c*b[i]+d*a[i]+a[i]*b[i]
            for j in range(i+1,n):
                value=a[i]*b[j]+a[j]*b[i]
                if value:pairs[i,j]=pairs.get((i,j),0)+value
    linear[output]=3-2*sum(c for c,_ in forms)
    for i in range(n):
        value=-2*sum(row[i] for _,row in forms)
        if value:pairs[i,output]=value
    return tuple(_zero_auxiliary_vector(constant,linear,pairs))


def minimum_activation_phase(base,g,vector):
    n=base['width'];free=tuple(i for i in range(n+1) if i==n or base['left_weights'][i])
    charged=tuple(i for i in range(n) if not base['left_weights'][i])
    if len(charged)>8:raise ValueError('finite eight-activation phase grammar exceeded')
    mask=(1<<len(g['words']))-1
    for size in range(len(charged)+1):
        for chosen in combinations(charged,size):
            axes=(*free,*chosen);span=BinarySpan((mask,*(g['columns'][i] for i in axes)))
            remainder,code=span.reduce(vector)
            if remainder:continue
            phase=[0]*(n+2);phase[0]=code&1
            for j,i in enumerate(axes):phase[i+1]=code>>(j+1)&1
            return tuple(phase)
    raise ValueError('identity has no affine phase in the complete existing column span')


def run(reference,geometry,library,output,*,case_index=0,seconds=100,and_shortlist=5000,complete_roots=None):
    if not 10<=seconds<=150 or not 0<=and_shortlist<=10000:raise ValueError('finite root-majority search limits required')
    started=time.monotonic();deadline=started+seconds
    source,base,g,roots,columns=prepare_inputs(reference,geometry,library,case_index)
    if complete_roots is not None:
        census=json.loads(complete_roots.read_text())
        current={k:base[k] for k in ('modulus','width','left_offset','right_offset','left_weights','right_weights','selected')}
        if (census['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()
                or census['status']!='complete_exact_integer_affine_root_enumeration'
                or census['case']!=json.loads(json.dumps(current))):raise ValueError('matching complete spectral root census required')
        full=[(c,(*row,0)) for c,row in census['root_functions']]+[(0,(*([0]*base['width']),1))]
        if not set(roots)<=set(full):raise ValueError('spectral pool lost a previously verified root')
        roots=full;columns=[]
        for c,row in roots:
            values=[c+sum(v*(w>>i&1) for i,v in enumerate(row)) for w in g['words']]
            if any(v not in (0,1) for v in values):raise ValueError('complete root failed Boolean parent-care replay')
            columns.append(sum(v<<j for j,v in enumerate(values)))
    span=g['span'];target=span.reduce(g['carry'])[0];N=len(roots);count=math.comb(N,3)
    if N>=512 or count>11000000:raise ValueError('finite eleven-million-triple RAM guard reached')
    rng=Random(7478192);masks=tuple(rng.getrandbits(len(g['words'])) for _ in range(64))
    target_hash=fingerprint(target,masks);pair_values=[[0]*N for _ in range(N)];pair_hash=np.zeros((N,N),dtype=np.uint64)
    AND={}
    for i,j in combinations_with_replacement(range(N),2):
        value=span.reduce(columns[i]&columns[j])[0];pair_values[i][j]=pair_values[j][i]=value
        pair_hash[i,j]=pair_hash[j,i]=fingerprint(value,masks)
        if value and value not in AND:AND[value]=('and',(i,j))
    report=dict(format='cryptoqubo.affine-root-majority-carry.v1',status='searching',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),case_index=case_index,
        parent_modulus=base['modulus'],next_modulus=g['modulus'],roots=N,triple_proposals=count,
        fingerprint_bits=64,fingerprints_are_NOT_identity_certificates=True,all_matches_full_truth_replayed=True,
        all_root_inputs_Boolean_on_parent_care=True,root_input_auxiliary_states_added=0,
        source_active_cube_audit=base['independent_active_cube_audit'],public_catalog_mutated=False,
        full_spectral_root_pool_used=complete_roots is not None,
        uniform_linear_compiler_proved=False,complete_one_two_pool_grammar=False,
        old_coordinate_literals_transported_before_rechart=True,
        AND_cosets=len(AND),and_shortlist=and_shortlist,
        scope='Known finite root pool,unrestricted affine phase,complete one/two AND2/Maj3 outputs;optional one Maj plus two shortlisted AND outputs')
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    save()
    winner=None
    if target in AND:winner=[AND[target]]
    if winner is None:
        for value,cell in AND.items():
            if target^value in AND:winner=[cell,AND[target^value]];break
    keys=np.empty(count,dtype=np.uint64);codes=np.empty(count,dtype=np.uint32);position=0
    for i in range(N-2):
        j,k=np.triu_indices(N-i-1,1);j+=i+1;k+=i+1;length=len(j)
        keys[position:position+length]=pair_hash[i,j]^pair_hash[i,k]^pair_hash[j,k]
        codes[position:position+length]=np.uint32(i)|(j.astype(np.uint32)<<9)|(k.astype(np.uint32)<<18)
        position+=length
    if position!=count:raise ValueError('root-triple enumeration incomplete')
    order=np.argsort(keys,kind='stable');keys=keys[order];codes=codes[order];del order
    def triple(code):
        code=int(code);return code&511,(code>>9)&511,(code>>18)&511
    def value_for(code):
        i,j,k=triple(code);return pair_values[i][j]^pair_values[i][k]^pair_values[j][k]
    def matching_codes(key,value):
        lo=int(np.searchsorted(keys,np.uint64(key),'left'));hi=int(np.searchsorted(keys,np.uint64(key),'right'))
        for index in range(lo,hi):
            if value_for(codes[index])==value:yield int(codes[index])
    one=next(matching_codes(target_hash,target),None)
    if one is not None:winner=[('majority',triple(one))]
    if winner is None:
        for value,cell in AND.items():
            wanted=target^value;code=next(matching_codes(fingerprint(wanted,masks),wanted),None)
            if code is not None:winner=[cell,('majority',triple(code))];break
    scanned=0
    if winner is None:
        for start in range(0,count,200000):
            if time.monotonic()>=deadline:report['status']='finite_deadline_NOT_infeasibility';break
            stop=min(start+200000,count);queries=keys[start:stop]^np.uint64(target_hash)
            indices=np.searchsorted(keys,queries);valid=indices<count;indices=np.minimum(indices,count-1)
            possible=np.flatnonzero(valid&(keys[indices]==queries))
            for offset in possible:
                a=int(codes[start+int(offset)]);first=value_for(a)
                b=next(matching_codes(int(queries[offset]),target^first),None)
                if b is not None:
                    winner=[('majority',triple(a)),('majority',triple(b))];break
            scanned=stop
            if winner is not None:break
        else:report['status']='complete_known_root_pool_one_two_gate_no_match';report['complete_one_two_pool_grammar']=True
    report['two_majority_queries_scanned']=scanned
    queries3=0
    if winner is None and report['complete_one_two_pool_grammar'] and and_shortlist:
        items=sorted(AND.items(),key=lambda item:(sum(abs(v) for i in item[1][1] for v in (roots[i][0],*roots[i][1])),item[0]))[:and_shortlist]
        hashes=np.asarray([fingerprint(value,masks) for value,_ in items],dtype=np.uint64)
        for i,(first,first_cell) in enumerate(items):
            if time.monotonic()>=deadline:
                report['status']='finite_three_gate_deadline_NOT_infeasibility';break
            wanted=hashes[i+1:]^hashes[i]^np.uint64(target_hash)
            indices=np.searchsorted(keys,wanted);valid=indices<count;indices=np.minimum(indices,count-1)
            possible=np.flatnonzero(valid&(keys[indices]==wanted))
            queries3+=len(wanted)
            for offset in possible:
                j=i+1+int(offset);value=target^first^items[j][0]
                code=next(matching_codes(int(wanted[offset]),value),None)
                if code is not None:
                    winner=[first_cell,items[j][1],('majority',triple(code))];break
            if winner is not None:break
        else:report['status']='complete_one_two_and_finite_three_shortlist_no_match'
    report['three_gate_pair_queries']=queries3
    if winner is not None:
        parity=0;cell_forms=[]
        for kind,axes in winner:
            cs=[columns[i] for i in axes]
            parity^=(cs[0]&cs[1]) if kind=='and' else ((cs[0]&cs[1])^(cs[0]&cs[2])^(cs[1]&cs[2]))
            cell_forms.append((kind,tuple(roots[i] for i in axes)))
        if span.reduce(g['carry']^parity)[0]:raise ValueError('fingerprint match failed exact carry truth replay')
        phase=minimum_activation_phase(base,g,g['carry']^parity);inputs=base['width']+1;k=len(winner);width=inputs+k
        terms=[affine_count_gate_penalty(forms,inputs+j,width) for j,(kind,forms) in enumerate(cell_forms)]
        q=tuple(sum(v) for v in zip(*terms));accounting=promoted_port_accounting(base,phase,k)
        report.update(status='exact_affine_root_gate_carry_identity',cells=cell_forms,phase=phase,
            port_accounting=accounting,local_cell_maxQ=max(map(abs,q)),
            cell_record=dict(source=source,input_axes=tuple(range(inputs)),outputs=k,affine_phase=phase,
                integer_cell=dict(coefficients=q),
                parity_by_live_pattern=tuple((w,parity>>j&1) for j,w in enumerate(g['words'])),
                nonnegative_affine_root_graph_sum=[dict(kind=kind,forms=forms) for kind,forms in cell_forms]),
            global_cell_nonnegativity_by_integer_root_lemma=True,parent_multiplier_required=1,
            identity_is_NOT_yet_a_compiled_leaf=True)
    save();print(dict(status=report['status'],roots=N,triples=count,scanned=scanned,
        port_accounting=report.get('port_accounting'),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','geometry','library','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--case-index',type=int,default=0);p.add_argument('--seconds',type=float,default=100)
    p.add_argument('--and-shortlist',type=int,default=5000);p.add_argument('--complete-roots',type=Path);a=p.parse_args()
    run(a.reference,a.geometry,a.library,a.output,case_index=a.case_index,seconds=a.seconds,and_shortlist=a.and_shortlist,complete_roots=a.complete_roots)
