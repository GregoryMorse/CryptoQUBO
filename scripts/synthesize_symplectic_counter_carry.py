"""Root-aware seven-input counter cells with optional high-bit reuse.

A seven-input count has y=bit1(S),z=bit2(S). The adjacent-root penalty
(S-2y-4z)(S-2y-4z-1)/2 is globally nonnegative. If z is an existing
integer-affine Boolean root,no new z is allocated. This is a larger cell
alphabet than parallel AND2/Maj3 outputs,not a uniform compiler theorem.

Candidate rank-six planes are found by symplectic cliques in the current
alternating rowspace. After each choice the residual may be changed by ANY
exact parent-care quadratic relation. Search budgets and beam limits are
explicit;failure is not an infeasibility or rank-minimum certificate.
"""
from itertools import combinations
from pathlib import Path
from random import Random
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_root_qubo import adjacent_root_penalty,affine_count_gate_penalty
from scripts.probe_affine_root_product_carry import prepare_inputs
from scripts.probe_affine_root_majority_carry import minimum_activation_phase
from scripts.probe_carry_quadratic_rank import (
    relation_coset,matrix_rows,matrix_code,rank,wedge,gate_bank_for_rowspace)
from scripts.probe_residual_rank_root_carry import descend_coset,gate_plane
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.compile_conditional_promoted_carry import promoted_port_accounting


def inverse_binary(rows):
    n=len(rows);work=[int(v)|(1<<(n+i))for i,v in enumerate(rows)]
    for i in range(n):
        pivot=next((j for j in range(i,n)if work[j]>>i&1),None)
        if pivot is None:raise ValueError('nonsingular exact binary matrix required')
        work[i],work[pivot]=work[pivot],work[i]
        for j in range(n):
            if j!=i and work[j]>>i&1:work[j]^=work[i]
    if any(v&((1<<n)-1)!=1<<i for i,v in enumerate(work)):raise ValueError('binary inverse replay failed')
    return tuple(v>>n for v in work)


def counter_plane(indices,roots,width):
    vectors=[sum((a&1)<<j for j,a in enumerate(roots[i][1]))for i in indices]
    result=0;accumulated=0
    for v in vectors:result^=wedge(v,accumulated,width);accumulated^=v
    return result


def cliques(adjacency,size,*,deadline,maximum=2000):
    """Literal bounded clique generator;each emitted set is pairwise replayed."""
    found=0;nodes=0
    def visit(chosen,candidates):
        nonlocal found,nodes
        nodes+=1
        if found>=maximum or nodes%256==0 and time.monotonic()>=deadline:return
        if len(chosen)==size:
            found+=1;yield tuple(chosen);return
        while candidates.bit_count()>=size-len(chosen):
            bit=candidates&-candidates;i=bit.bit_length()-1;candidates^=bit
            yield from visit((*chosen,i),candidates&adjacency[i])
            if found>=maximum or time.monotonic()>=deadline:return
    yield from visit((),(1<<len(adjacency))-1)


def counter_subtractions(rows,roots,*,deadline,maximum=2000,arity=7):
    """Find reviewed odd-counter planes lowering rank by arity-1.

For a reviewed odd arity5/7,the arity-1 differences from an anchor must
have pairwise symplectic product1 under B^{-1}. Their even-dimensional
Gram matrix is I+J,which is nonsingular and its own inverse. The counter
removes an arity-1 dimensional nondegenerate summand. Replay the global
rank drop directly. Defaultarity7 preserves the original caller behavior.
"""
    if type(arity)is not int or arity not in(5,7):
        raise ValueError('reviewed five/seven-input counter required')
    drop=arity-1;width=len(rows);r=rank(rows)
    if r<drop:return
    raw=BinarySpan(tuple(rows));basis=tuple(raw.basis[p][0]for p in sorted(raw.basis));R=BinarySpan(basis)
    exterior=tuple(wedge(a,b,width)for a,b in combinations(basis,2))
    rem,code=BinarySpan(exterior).reduce(matrix_code(rows))
    if rem:raise ValueError('form outside exterior square of its rowspace')
    inverse=inverse_binary(matrix_rows(code,r));groups={}
    for i,(_,row)in enumerate(roots):
        rem,c=R.reduce(sum((a&1)<<j for j,a in enumerate(row)))
        groups.setdefault(rem,[]).append((i,c))
    seen=set();emitted=0
    for group in groups.values():
        if len(group)<arity:continue
        for anchor,(index,coordinate)in enumerate(group[:-drop]):
            choices=[(i,c^coordinate)for i,c in group[anchor+1:]]
            def symplectic(a,b):
                transformed=sum(((row&b).bit_count()&1)<<j for j,row in enumerate(inverse))
                return (a&transformed).bit_count()&1
            adjacency=[sum(symplectic(a,b)<<j for j,(_,b)in enumerate(choices)if j!=i)
                for i,(_,a)in enumerate(choices)]
            for clique in cliques(adjacency,drop,deadline=deadline,maximum=maximum-emitted):
                indices=(index,*(choices[i][0]for i in clique))
                if indices in seen:continue
                seen.add(indices);plane=counter_plane(indices,roots,width)
                if rank(matrix_rows(matrix_code(rows)^plane,width))!=r-drop:
                    raise ValueError('symplectic counter did not remove its reviewed rank')
                emitted+=1;yield indices,plane
                if emitted>=maximum:return
            if time.monotonic()>=deadline:return


def count_truths(indices,columns,care_rows):
    low=0;high=0
    for j in range(care_rows):
        count=sum(columns[i]>>j&1 for i in indices)
        low|=((count>>1)&1)<<j;high|=((count>>2)&1)<<j
    return low,high


def counter_penalty(forms,output,width,*,high_form=None):
    if len(forms)!=7:raise ValueError('seven Boolean affine count inputs required')
    n=len(forms[0][1]);row=[0]*width;c=sum(f[0]for f in forms)
    if any(len(a)!=n for _,a in forms)or not n<=output<width:raise ValueError('aligned existing inputs and fresh output required')
    for _,a in forms:
        for i,v in enumerate(a):row[i]+=v
    row[output]=-2
    if high_form is None:
        if output+1>=width:raise ValueError('unreused high carry needs a second fresh counted output')
        row[output+1]=-4
    else:
        d,a=high_form
        if len(a)!=n:raise ValueError('existing high-root dimensions changed')
        c-=4*d
        for i,v in enumerate(a):row[i]-=4*v
    return adjacent_root_penalty(c,row)


def run(reference,geometry,library,complete_roots,rank_report,output,*,seconds=110,seed=786,maximum_outputs=4,
        initial_neighbors=1500):
    if not 10<=seconds<=150 or not 1<=maximum_outputs<=6 or not 0<=initial_neighbors<=5000:
        raise ValueError('finite counter-cell budget required')
    started=time.monotonic();deadline=started+seconds;rng=Random(seed)
    saved=json.loads(rank_report.read_text());refhash=hashlib.sha256(reference.read_bytes()).hexdigest()
    if saved['reference_sha256']!=refhash:raise ValueError('rank source differs')
    source,base,g,prior,_=prepare_inputs(reference,geometry,library,saved['case_index'])
    census=json.loads(complete_roots.read_text());n=len(g['columns'])
    expected={k:base[k]for k in ('modulus','width','left_offset','right_offset','left_weights','right_weights','selected')}
    if (census['reference_sha256']!=refhash or census['case']!=json.loads(json.dumps(expected))
            or census['status']!='complete_exact_integer_affine_root_enumeration'):raise ValueError('matching complete root census required')
    roots=[(c,(*row,0))for c,row in census['root_functions']]+[(0,(*([0]*base['width']),1))]
    if not set(prior)<=set(roots):raise ValueError('previous Boolean roots missing')
    columns=[];fullmask=(1<<len(g['words']))-1;high_roots={0:(0,(0,)*n),fullmask:(1,(0,)*n)}
    for form in roots:
        c,row=form;values=[c+sum(a*(w>>i&1)for i,a in enumerate(row))for w in g['words']]
        if any(v not in (0,1)for v in values):raise ValueError('root failed full promoted-care Boolean replay')
        v=sum(b<<j for j,b in enumerate(values));columns.append(v);high_roots[v]=form
        high_roots[v^fullmask]=(1-c,tuple(-a for a in row))
    quadratic=tuple(g['span'].reduce(g['columns'][i]&g['columns'][j])[0]for i,j in combinations(range(n),2))
    target=g['span'].reduce(g['carry'])[0];rem,_,kernel,_=relation_coset(quadratic,target)
    code=int(saved['best_pair_mask']);truth=0
    for j,col in enumerate(quadratic):
        if code>>j&1:truth^=col
    if rem or truth!=target:raise ValueError('initial form failed exact carry replay')
    K=[matrix_rows(v,n)for v in kernel]
    report=dict(format='cryptoqubo.symplectic-counter-carry.v1',status='searching',reference_sha256=refhash,
        complete_root_census_sha256=hashlib.sha256(complete_roots.read_bytes()).hexdigest(),
        parent_modulus=base['modulus'],next_modulus=g['modulus'],maximum_outputs=maximum_outputs,
        gate_alphabet='AND2,MAJ3,and seven-input two-output count with verified existing high-bit reuse',
        public_catalog_mutated=False,uniform_linear_compiler_proved=False,trace=[],
        counters_screened=0,counters_with_existing_high_root=0,seed=seed,
        finite_heuristic_NOT_general_QUBO_infeasibility=True)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    # Root-counter availability depends on the global representative,not
    # only its rank. Search equal/lower-rank one/two-kernel neighbors BEFORE
    # committing to the first greedy representative's empty counter bank.
    seeds={code};counter_seeds=[];examined=0;base_rank=rank(matrix_rows(code,n))
    for size in (1,2):
        if not initial_neighbors:break
        for indices in combinations(range(len(kernel)),size):
            candidate=code
            for i in indices:candidate^=kernel[i]
            if candidate in seeds:continue
            rows=matrix_rows(candidate,n)
            if rank(rows)>base_rank:continue
            seeds.add(candidate);examined+=1
            hits=list(counter_subtractions(rows,roots,deadline=min(deadline,time.monotonic()+1),maximum=30))
            if hits:counter_seeds.append(candidate)
            if examined>=initial_neighbors or len(counter_seeds)>=12 or time.monotonic()>=deadline:break
        if examined>=initial_neighbors or len(counter_seeds)>=12 or time.monotonic()>=deadline:break
    report.update(initial_care_equivalent_rank_neighbors_examined=examined,
        initial_neighbors_with_rank_six_counter=len(counter_seeds),
        initial_neighbor_search_is_bounded_NOT_all_care_equivalent_forms=True)
    nodes=[(v,[],0)for v in (counter_seeds[:12] or [code])];winner=None
    for step in range(maximum_outputs+1):
        next_nodes={};layer=[]
        for code,cells,cost in nodes:
            if time.monotonic()>=deadline:break
            # Retain an explicitly discovered counter-friendly representative:
            # minimizing its NNZ could throw that new architecture away again.
            rows=matrix_rows(code,n)
            initial_counter=next(counter_subtractions(rows,roots,deadline=deadline,maximum=1),None)
            if initial_counter is None:code,rows,quality=descend_coset(code,K,kernel,n,rng,deadline)
            else:quality=(rank(rows),code.bit_count())
            if quality[0]==0:winner=cells;break
            layer.append(dict(rank=quality[0],outputs=cost))
            if cost==maximum_outputs:continue
            options=[]
            for indices,plane in counter_subtractions(rows,roots,deadline=deadline):
                low,high=count_truths(indices,columns,len(g['words']));reuse=high_roots.get(high)
                charge=1 if reuse is not None else 2;report['counters_screened']+=1
                report['counters_with_existing_high_root']+=int(reuse is not None)
                if cost+charge>maximum_outputs:continue
                if g['span'].reduce(low)[0] != __import__('functools').reduce(int.__xor__,
                        (v for j,v in enumerate(quadratic)if plane>>j&1),0):
                    raise ValueError('counter plane failed full low-bit truth replay')
                cell=dict(kind='counter7',indices=indices,high_form=reuse,charge=charge)
                trial=code^plane;options.append((rank(matrix_rows(trial,n)),charge,trial.bit_count(),trial,cell))
            bank,_,_=gate_bank_for_rowspace(rows,roots)
            for cell in bank.values():
                plane=gate_plane(cell,roots,n);trial=code^plane;r=rank(matrix_rows(trial,n))
                if r>quality[0]-2:continue
                options.append((r,1,trial.bit_count(),trial,dict(cell,charge=1)))
            options.sort(key=lambda v:(v[0]+2*(cost+v[1]),v[0],v[2]))
            # Keep several equivalent-cost architectures rather than only the
            # smallest polynomial representative of a single residual rank.
            for r,charge,terms,trial,cell in options[:12]:
                key=(trial,cost+charge)
                if key not in next_nodes:next_nodes[key]=(trial,[*cells,cell],cost+charge)
        report['trace'].append(dict(step=step,states_examined=layer,candidate_residuals=len(next_nodes)))
        save()
        if winner is not None or not next_nodes or time.monotonic()>=deadline:break
        nodes=sorted(next_nodes.values(),key=lambda v:(rank(matrix_rows(v[0],n))+2*v[2],v[2],v[0].bit_count()))[:12]
    report['status']='finite_symplectic_counter_beam_no_identity_NOT_infeasibility'
    if winner is not None:
        count=sum(c['charge']for c in winner);width=n+count;terms=[];parity=0;descriptors=[];position=0;aux=[]
        for cell in winner:
            forms=tuple(roots[i]for i in cell['indices']);values=[columns[i]for i in cell['indices']]
            if cell['kind']=='counter7':
                low,high=count_truths(cell['indices'],columns,len(g['words']));parity^=low
                terms.append(counter_penalty(forms,n+position,width,high_form=cell['high_form']))
                if cell['high_form'] is None:aux.append(position+1)
                descriptor=dict(kind='counter7',forms=forms,high_form=cell['high_form'],charge=cell['charge'],output_position=position)
            else:
                value=values[0]&values[1]
                if cell['kind']=='majority':value^=(values[0]&values[2])^(values[1]&values[2])
                parity^=value;terms.append(affine_count_gate_penalty(forms,n+position,width))
                descriptor=dict(kind=cell['kind'],forms=forms,charge=1,output_position=position)
            descriptors.append(descriptor);position+=cell['charge']
        if g['span'].reduce(g['carry']^parity)[0]:raise ValueError('complete counter-cell carry identity failed')
        phase=minimum_activation_phase(base,g,g['carry']^parity);q=tuple(sum(v)for v in zip(*terms))
        accounting=promoted_port_accounting(base,phase,count)
        accounting.update(new_semantic_output_ports=count-len(aux),new_true_auxiliary_outputs=len(aux),
            auxiliary_output_positions=aux,total_count_includes_true_auxiliaries=True)
        report.update(status='exact_counter_cell_carry_identity',cells=descriptors,phase=phase,
            port_accounting=accounting,local_cell_maxQ=max(map(abs,q)),global_cell_nonnegativity_by_integer_root_lemma=True,
            full_parent_care_truth_replayed=True,parent_multiplier_required=1,identity_is_NOT_yet_a_compiled_leaf=True,
            cell_record=dict(source=source,input_axes=tuple(range(n)),outputs=count,affine_phase=phase,
                integer_cell=dict(coefficients=q),nonnegative_affine_count_cell_sum=descriptors,
                parity_by_live_pattern=tuple((w,parity>>j&1)for j,w in enumerate(g['words']))))
    save();print(dict(status=report['status'],counters=report['counters_screened'],
        reusable_high_bits=report['counters_with_existing_high_root'],port_accounting=report.get('port_accounting'),
        seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','geometry','library','complete-roots','rank-report','output'):
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=110);p.add_argument('--seed',type=int,default=786)
    p.add_argument('--maximum-outputs',type=int,default=4)
    p.add_argument('--initial-neighbors',type=int,default=1500)
    a=p.parse_args();run(a.reference,a.geometry,a.library,a.complete_roots,a.rank_report,a.output,
        seconds=a.seconds,seed=a.seed,maximum_outputs=a.maximum_outputs,initial_neighbors=a.initial_neighbors)
