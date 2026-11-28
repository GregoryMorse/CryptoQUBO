"""Boolean-affine virtual ports for multi-output cells, with integer safety.

An affine expression may be Boolean only on the inherited ground chart.
The known integer-domain extension is REQUIRED before substituting such
ports into a generic CUT7 cell; native Boolean positivity alone is not a
composition proof. All physical outputs are counted, all readouts replayed.
"""
from itertools import combinations,product
import math
import numpy as np
from compiler.six_cell_pair_graphs import truth_table,verify_graph
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector


def root_bank(bits):
    B=np.asarray(bits,dtype=np.int64)
    if(B.ndim!=2 or not 1<=len(B)<=2048 or not 4<=B.shape[1]<=24 or np.any((B!=0)&(B!=1))):
        raise ValueError('bounded complete Boolean source chart required')
    n=B.shape[1];roots=[];seen=set()
    def offer(c,row,kind):
        values=c+B@np.asarray(row,dtype=np.int64)
        if np.any((values!=0)&(values!=1)):raise ValueError('virtual input is not Boolean on every original source zero')
        if values[0]:c=1-c;row=tuple(-v for v in row);values=1-values
        key=np.packbits(values.astype(np.uint8),bitorder='little').tobytes()
        if key in seen or not np.any(values):return
        seen.add(key);roots.append(dict(offset=int(c),weights=list(map(int,row)),kind=kind,values=values))
    for j in range(n):offer(0,tuple(int(i==j)for i in range(n)),'native')
    native=len(roots)
    for size in(2,3):
        for axes in combinations(range(n),size):
            patterns=np.unique(B[:,axes],axis=0)
            # A global sign is a free output NOT;fix the first coefficient positive.
            for tail in product((-1,1),repeat=size-1):
                signs=(1,*tail);values=patterns@np.asarray(signs,dtype=np.int64);low,high=int(values.min()),int(values.max())
                if high-low!=1:continue
                row=[0]*n
                for i,v in zip(axes,signs):row[i]=v
                offer(-low,tuple(row),'Boolean_affine_support_'+str(size))
    return roots,native


def candidate(parent,projection,C,extra,forms,entry):
    base=projection['bits'].shape[1];n=base+2;m=parent['modulus']
    if len(forms)!=4 or any(len(r)!=base for _,r in forms):raise ValueError('four aligned retained affine input forms required')
    values=np.column_stack([c+projection['bits']@np.asarray(r,dtype=np.int64)for c,r in forms])
    if np.any((values!=0)&(values!=1)):raise ValueError('virtual ports are not Boolean on the complete inherited care')
    verify_graph(entry['graph_code'],entry['coefficients'])
    F=truth_table(entry['graph_code'])[(values*(1<<np.arange(4))).sum(axis=1)]
    C=np.asarray(C,dtype=np.int64)%m;extra=np.asarray(extra,dtype=np.int64)%m
    if C.shape!=(base+1,2)or extra.shape!=(2,2)or np.any((projection['prepared']['A']@C+F@extra-projection['prepared']['T'])%m):
        raise ValueError('both exact original arithmetic labels must survive the new virtual-port cell')
    complete_forms=[(int(c),tuple(map(int,r))+(0,0))for c,r in forms]
    complete_forms.extend([(0,tuple(int(i==base+j)for i in range(n)))for j in range(2)])
    local,weights=extend_on_affine_forms(entry['coefficients'],complete_forms)
    proof=verify_integer_safe_substitution(entry['coefficients'],complete_forms,local,weights)
    c,L,P=_zero_auxiliary_terms(projection['energy_coefficients'],base);old=_zero_auxiliary_vector(c,[*L,0,0],P)
    q=[int(a+b)for a,b in zip(old,local)];d=math.gcd(*q)or 1;q=[v//d for v in q]
    left=[*map(int,C[1:,0]),*map(int,extra[:,0])];right=[*map(int,C[1:,1]),*map(int,extra[:,1])]
    care=[int(w)|sum(int(F[k,j])<<(base+j)for j in range(2))for k,w in enumerate(projection['words'])]
    return dict(modulus=m,target=1,variables=n,auxiliary_bits=sum(not a and not b for a,b in zip(left,right)),
        left_offset=int(C[0,0]),right_offset=int(C[0,1]),left_weights=left,right_weights=right,coefficients=q,
        mapped_source_zero_words=sorted(care),separator_required_zero_words_before_final_complement=sorted(care),
        construction_type='exact_joint_minimum_plus_integer_safe_affine_port_multi_output_cell',
        relation_cell=dict(id=entry['id'],graph_code=entry['graph_code'],input_forms=forms,
            integer_domain_weights=weights,integer_substitution_verification=proof),
        exact_minimum_certificates=projection['eliminations'],original_retained_coordinates=projection['kept'],
        original_arithmetic_labels_preserved=True,coefficient_solver_used=False,
        uniform_linear_compiler_proved=False,global_minimality_proved=False)
