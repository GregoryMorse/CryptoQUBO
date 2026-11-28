"""Finite carry-cell beam search with care-equivalent residual resynthesis.

Unlike a decomposition of ONE fixed global quadratic form, after selecting
each real root-AND/Maj gate we may add ANY exact quadratic care relation to
the remaining form. Its rowspace is then recomputed. Greedy rank descent
and the bounded beam are heuristics, never rank minima or UNSAT certificates.

Every positive result is replayed on all parent-care rows, and its cell is a
sum of globally nonnegative integer adjacent-root penalties. A cell identity
is not a complete next-modulus leaf or a uniform recurrence.
"""
from itertools import combinations
from pathlib import Path
from random import Random
import argparse, hashlib, json, sys, time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.affine_root_qubo import affine_count_gate_penalty
from scripts.probe_affine_root_product_carry import prepare_inputs
from scripts.probe_affine_root_majority_carry import minimum_activation_phase
from scripts.probe_carry_quadratic_rank import (
    relation_coset,matrix_rows,rank,wedge,gate_bank_for_rowspace)
from scripts.compile_conditional_promoted_carry import promoted_port_accounting
from scripts.polish_streaming_fixed_leaf import atomic_json


def gate_plane(cell,roots,width):
    masks=[sum((a&1)<<i for i,a in enumerate(roots[j][1]))for j in cell['indices']]
    if cell['kind']=='and' and len(masks)==2:return wedge(*masks,width)
    if cell['kind']=='majority' and len(masks)==3:
        a,b,c=masks;return wedge(a^b,a^c,width)
    raise ValueError('exact root AND2/Maj3 descriptor required')


def descend_coset(code,kernel_rows,kernel,width,rng,deadline,*,restarts=2):
    """Return a care-equivalent heuristic rank/NNZ improvement, not a bound."""
    def quality(rows):return rank(rows),sum(v.bit_count()for v in rows)//2
    best=code;best_rows=matrix_rows(code,width);best_score=quality(best_rows)
    for restart in range(restarts):
        if time.monotonic()>=deadline:break
        current=best
        if restart and kernel:
            for i in rng.sample(range(len(kernel)),min(3,len(kernel))):current^=kernel[i]
        rows=matrix_rows(current,width)
        for _ in range(12):
            score=quality(rows);chosen=None;order=list(range(len(kernel)));rng.shuffle(order)
            for i in order:
                trial=tuple(a^b for a,b in zip(rows,kernel_rows[i]));q=quality(trial)
                if q<score:score=q;chosen=(current^kernel[i],trial)
                if time.monotonic()>=deadline:break
            if chosen is None:break
            current,rows=chosen
            if score<best_score:best,best_rows,best_score=current,rows,score
            if not best_score[0] or time.monotonic()>=deadline:break
    return best,best_rows,best_score


def run(reference,geometry,library,complete_roots,rank_report,output,*,
        seconds=100,seed=780,beam_width=6,branches=6,maximum_outputs=5):
    if (not 10<=seconds<=150 or not 1<=beam_width<=12 or not 1<=branches<=12
            or not 1<=maximum_outputs<=6):raise ValueError('finite residual-beam budget required')
    started=time.monotonic();deadline=started+seconds;rng=Random(seed)
    saved=json.loads(rank_report.read_text());refhash=hashlib.sha256(reference.read_bytes()).hexdigest()
    if saved['reference_sha256']!=refhash:raise ValueError('rank form belongs to another source')
    source,base,g,prior,columns=prepare_inputs(reference,geometry,library,saved['case_index'])
    census=json.loads(complete_roots.read_text())
    expected={k:base[k]for k in ('modulus','width','left_offset','right_offset','left_weights','right_weights','selected')}
    if (census['reference_sha256']!=refhash or census['case']!=json.loads(json.dumps(expected))
            or census['status']!='complete_exact_integer_affine_root_enumeration'):
        raise ValueError('matching complete integer-affine root census required')
    n=len(g['columns']);roots=[(c,(*row,0))for c,row in census['root_functions']]
    roots.append((0,(*([0]*base['width']),1)))
    if not set(prior)<=set(roots):raise ValueError('complete census omitted known Boolean root')
    columns=[]
    for c,row in roots:
        values=[c+sum(a*(w>>i&1)for i,a in enumerate(row))for w in g['words']]
        if any(v not in (0,1)for v in values):raise ValueError('root not Boolean on complete promoted care')
        columns.append(sum(v<<j for j,v in enumerate(values)))
    pairs=tuple(combinations(range(n),2))
    quadratic=tuple(g['span'].reduce(g['columns'][i]&g['columns'][j])[0]for i,j in pairs)
    target=g['span'].reduce(g['carry'])[0]
    rem,particular,kernel,dimension=relation_coset(quadratic,target)
    code=int(saved['best_pair_mask']);check=0
    for i,col in enumerate(quadratic):
        if code>>i&1:check^=col
    if rem or check!=target:raise ValueError('initial quadratic form failed exact parent-care replay')
    K=[matrix_rows(v,n)for v in kernel]
    report=dict(format='cryptoqubo.residual-rank-root-carry.v1',status='searching',
        reference_sha256=refhash,rank_report_sha256=hashlib.sha256(rank_report.read_bytes()).hexdigest(),
        complete_root_census_sha256=hashlib.sha256(complete_roots.read_bytes()).hexdigest(),
        parent_modulus=base['modulus'],next_modulus=g['modulus'],root_functions=len(roots),
        quadratic_care_kernel_dimension=len(kernel),quadratic_quotient_dimension=dimension,
        maximum_outputs=maximum_outputs,beam_width=beam_width,branches=branches,seed=seed,
        residual_reoptimized_over_full_care_kernel_after_each_gate=True,trace=[],nodes_resynthesized=0,
        partial_two_gate_rank6_states=[],
        heuristic_NOT_complete_gate_search_or_rank_lower_bound=True,public_catalog_mutated=False,
        uniform_linear_compiler_proved=False)
    def save():report['seconds']=time.monotonic()-started;atomic_json(output,report)
    beam=[(code,[],0)];winner=None;save()
    for depth in range(maximum_outputs+1):
        next_nodes={};layer=[]
        for code,cells,cost in beam:
            if time.monotonic()>=deadline:break
            code,rows,quality=descend_coset(code,K,kernel,n,rng,deadline)
            report['nodes_resynthesized']+=1
            if len(cells)==2 and quality[0]==6:
                parity=0;descriptors=[]
                for cell in cells:
                    cs=[columns[i]for i in cell['indices']]
                    value=cs[0]&cs[1]
                    if cell['kind']=='majority':value^=(cs[0]&cs[2])^(cs[1]&cs[2])
                    parity^=value
                    descriptors.append(dict(kind=cell['kind'],forms=[roots[i]for i in cell['indices']]))
                residual=0
                for i,column in enumerate(quadratic):
                    if code>>i&1:residual^=column
                if g['span'].reduce(g['carry']^parity^residual)[0]:
                    raise ValueError('partial two-gate residual lost exact care identity')
                report['partial_two_gate_rank6_states'].append(dict(known_cells=descriptors,
                    residual_pair_mask=code,residual_alternating_matrix_rows=rows,
                    residual_rank=6,full_parent_care_identity_mod_affine_replayed=True))
            # A rank-zero alternating form has no quadratic terms: the exact
            # target residual is affine on the parent care and costs no gate.
            if quality[0]==0:winner=cells;break
            layer.append(dict(rank=quality[0],terms=quality[1],outputs=len(cells)))
            if depth==maximum_outputs:continue
            bank,_,profile=gate_bank_for_rowspace(rows,roots)
            options=[];used={(v['kind'],tuple(v['indices']))for v in cells}
            for cell in bank.values():
                key=(cell['kind'],tuple(cell['indices']))
                if key in used:continue
                plane=gate_plane(cell,roots,n);trial=code^plane
                r=rank(matrix_rows(trial,n))
                if r>quality[0]-2:continue
                options.append((r,trial.bit_count(),cell['cost'],key,trial,cell))
            options.sort(key=lambda v:v[:4])
            for r,terms,gatecost,key,trial,cell in options[:branches]:
                item=(trial,[*cells,cell],cost+gatecost)
                if trial not in next_nodes or item[2]<next_nodes[trial][2]:next_nodes[trial]=item
        report['trace'].append(dict(depth=depth,states_examined=layer,
            candidate_residuals=len(next_nodes),deadline_reached=time.monotonic()>=deadline))
        save()
        if winner is not None or not next_nodes or time.monotonic()>=deadline:break
        beam=sorted(next_nodes.values(),key=lambda v:(rank(matrix_rows(v[0],n)),v[0].bit_count(),v[2]))[:beam_width]
    report['status']='finite_residual_beam_no_identity_NOT_infeasibility'
    if winner is not None:
        parity=0;descriptors=[];k=len(winner);width=n+k;terms=[]
        for j,cell in enumerate(winner):
            values=[columns[i]for i in cell['indices']]
            value=values[0]&values[1]
            if cell['kind']=='majority':value^=(values[0]&values[2])^(values[1]&values[2])
            parity^=value;forms=tuple(roots[i]for i in cell['indices'])
            descriptors.append(dict(kind=cell['kind'],forms=forms))
            terms.append(affine_count_gate_penalty(forms,n+j,width))
        if g['span'].reduce(g['carry']^parity)[0]:raise ValueError('candidate failed complete carry truth replay')
        if not winner:raise ValueError('unexpected affine-only carry must be checked separately')
        phase=minimum_activation_phase(base,g,g['carry']^parity);q=tuple(sum(v)for v in zip(*terms))
        report.update(status='exact_resynthesized_root_carry_identity',cells=descriptors,phase=phase,
            port_accounting=promoted_port_accounting(base,phase,k),local_cell_maxQ=max(map(abs,q)),
            global_cell_nonnegativity_by_integer_root_lemma=True,parent_multiplier_required=1,
            full_parent_care_truth_replayed=True,identity_is_NOT_yet_a_compiled_leaf=True,
            cell_record=dict(source=source,input_axes=tuple(range(n)),outputs=k,affine_phase=phase,
                integer_cell=dict(coefficients=q),nonnegative_affine_root_graph_sum=descriptors,
                parity_by_live_pattern=tuple((w,parity>>j&1)for j,w in enumerate(g['words']))))
    save();print(dict(status=report['status'],nodes=report['nodes_resynthesized'],
        port_accounting=report.get('port_accounting'),seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','geometry','library','complete-roots','rank-report','output'):
        p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--seconds',type=float,default=100);p.add_argument('--seed',type=int,default=780)
    p.add_argument('--beam-width',type=int,default=6);p.add_argument('--branches',type=int,default=6)
    p.add_argument('--maximum-outputs',type=int,default=5)
    a=p.parse_args();run(a.reference,a.geometry,a.library,a.complete_roots,a.rank_report,a.output,
        seconds=a.seconds,seed=a.seed,beam_width=a.beam_width,branches=a.branches,maximum_outputs=a.maximum_outputs)
