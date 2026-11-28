"""Optimizer-free source-bound screening of contextual local-section masters.

Native Farkas identities must be verified by the caller before reuse. Their
zero WORDS, not their old selector clauses, are projected into each context.
SAT means only 'not excluded by this cut bank', never QUBO feasibility.
"""
import hashlib
import json
from threading import Timer
from compiler.local_pair_section_master import prepare,local_clause,chosen_words
from scripts.search_dyadic_sat_lp_any import verify_rup_proof
from scripts.certify_affine_root_enumeration import explicit_empty_step


def rule_coordinates(p):
    """Map selectors to independent matching-edge choices, including pairing."""
    assigned={};free=0;flip=(1<<len(p['axes']))-1
    for a,b in p['edges']:
        if a in assigned:
            if b not in assigned or assigned[a][0]!=assigned[b][0]or assigned[a][1]==assigned[b][1]:
                raise ValueError('inconsistent matching choice coordinates')
            continue
        updates={a:(free,0),b:(free,1)}
        if p['paired_section']:
            for v,value in tuple(updates.items()):
                opposite=v^flip
                if opposite in updates and updates[opposite]!=value:return None
                updates[opposite]=value
        assigned.update(updates);free+=1
    if 1<<free!=p['possible_local_rules']:raise ValueError('matching rule count changed')
    return {p['variables'][v]:value for v,value in assigned.items()},free


def exhaustive_rules(p,clauses,model_cap):
    """Two exact implementations on at most65536 matching-rule assignments."""
    import numpy as np
    coordinates=rule_coordinates(p)
    if coordinates is None:
        return dict(surviving_rules_count_exact=0,candidate_models=[],candidate_model_count_is_lower_bound=False,
                    proof_kind='paired_matching_self_opposite_edge',status='THIS_context_rule_family_excluded_by_exact_native_cuts')
    mapping,free=coordinates
    if free>16:raise ValueError('exact bitparallel rule screen limited to16 independent choices')
    raw=np.arange(1<<free,dtype=np.uint32);alive=np.ones(len(raw),dtype=bool);constraints=set()
    for clause in clauses:
        false_bits={};tautology=False
        for literal in clause:
            axis,wanted=mapping[abs(literal)];false=1-wanted if literal>0 else wanted
            if axis in false_bits and false_bits[axis]!=false:tautology=True;break
            false_bits[axis]=false
        if tautology:continue
        mask=sum(1<<a for a in false_bits);value=sum(b<<a for a,b in false_bits.items())
        constraints.add((mask,value))
    for mask,value in constraints:alive&=(raw&mask)!=value
    # Independent Python-bigint truth-table evaluator; no NumPy masks or
    # solver statuses are trusted by this second implementation.
    count=len(raw);all_bits=(1<<count)-1;columns=[]
    for axis in range(free):
        block=1<<axis;column=((1<<block)-1)<<block;length=2*block
        while length<count:column|=column<<length;length*=2
        columns.append(column&all_bits)
    truth=all_bits
    for clause in clauses:
        accepted=0
        for literal in clause:
            axis,wanted=mapping[abs(literal)];bits=columns[axis]if wanted else all_bits^columns[axis]
            accepted|=bits if literal>0 else all_bits^bits
        truth&=accepted
    packed=np.packbits(alive,bitorder='little').tobytes()
    independent=truth.to_bytes((count+7)//8,'little')
    if packed!=independent:raise ValueError('independent exact matching-rule CNF evaluators disagree')
    models=[]
    for word in map(int,raw[alive][:model_cap]):
        positive={var for var,(axis,wanted)in mapping.items()if(word>>axis&1)==wanted}
        chosen_words(p,positive)
        models.append(sorted(v for v,var in p['variables'].items()if var in positive))
    survivors=int(alive.sum())
    return dict(status=('THIS_context_rule_family_excluded_by_exact_native_cuts'if not survivors else
        'all_remaining_SAT_rules_enumerated_NOT_QUBOs'if survivors<=model_cap else
        'context_rules_survive_cut_bank_NOT_QUBO_feasible'),
        independent_choices=free,matching_rules_exhaustively_checked=count,surviving_rules_count_exact=survivors,
        candidate_models=models,candidate_model_count_is_lower_bound=survivors>len(models),
        proof_kind='independent_NumPy_and_Python_integer_matching_truth_tables',
        satisfying_rule_bitset_sha256=hashlib.sha256(independent).hexdigest())


def master(chart,contexts,proofs,*,paired=False,unit_context_bits=()):
    if len(proofs)>2048:raise ValueError('bounded native cut bank required')
    p=prepare(chart,contexts,paired,unit_context_bits=unit_context_bits)
    blocks={}
    for word,code in p['local_codes'].items():blocks.setdefault(code,[]).append(word)
    partition=dict(native_partition=p['exact_partition_key'],paired=paired,
                   selector_blocks=sorted(sorted(words)for words in blocks.values()))
    p['selector_partition_key']=hashlib.sha256(json.dumps(partition,separators=(',',':')).encode()).hexdigest()
    cuts=sorted({tuple(local_clause(p,proof['zero_rows'],proof))for proof in proofs})
    clauses=[*p['base_CNF'],*[list(c)for c in cuts]]
    identity=dict(axes=p['axes'],edges=p['edges'],paired=paired,clauses=clauses,
                  exact_partition_key=p['exact_partition_key'])
    digest=hashlib.sha256(json.dumps(identity,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    return p,clauses,digest


def screen(chart,contexts,proofs,*,paired=False,seconds=.3,model_cap=16,unit_context_bits=()):
    from pysat.solvers import Solver
    if not .05<=seconds<=2 or not 1<=model_cap<=64:raise ValueError('bounded tiny SAT screen required')
    p,clauses,digest=master(chart,contexts,proofs,paired=paired,unit_context_bits=unit_context_bits)
    report=dict(status='context_cut_screen_timeout_NOT_exclusion',context_axes=list(contexts),paired=paired,
        source_CNF_sha256=digest,clauses=len(clauses),selector_variables=len(p['variables']),
        selector_partition_key=p['selector_partition_key'],
        unit_context_bits=p['unit_context_bits'],selector_contexts_are_NOT_new_physical_variables=True,
        possible_local_rules=p['possible_local_rules'],candidate_models=[],
        candidate_model_count_is_lower_bound=True,QUBO_feasibility_claimed=False)
    if p['possible_local_rules']<=1<<16:
        report.update(exhaustive_rules(p,clauses,model_cap));return report
    blocks=[]
    with Solver(name='g4',bootstrap_with=clauses,with_proof=True)as solver:
        for _ in range(model_cap):
            timer=Timer(seconds,solver.interrupt);timer.start()
            try:answer=solver.solve_limited(expect_interrupt=True)
            finally:timer.cancel();timer.join();solver.clear_interrupt()
            if answer is None:break
            if answer is False:
                # Incremental model-blocking may simplify clauses using
                # learned units not retained in a backend's proof stream.
                # Rebuild the entire declared CNF for the portable proof.
                with Solver(name='g4',bootstrap_with=[*clauses,*blocks],with_proof=True)as verifier:
                    timer=Timer(seconds,verifier.interrupt);timer.start()
                    try:resolved=verifier.solve_limited(expect_interrupt=True)
                    finally:timer.cancel();timer.join();verifier.clear_interrupt()
                    if resolved is not False:break
                    lines=explicit_empty_step(verifier.get_proof())
                if len(lines)>12000:break
                try:checked=verify_rup_proof([*clauses,*blocks],lines)
                except ValueError:
                    report['status']='native_SAT_UNSAT_proof_unrecovered_NOT_exclusion';break
                report.update(proof_lines=lines,independent_RUP=checked,
                    candidate_model_count_is_lower_bound=False,
                    status='THIS_context_rule_family_excluded_by_exact_native_cuts'if not blocks else
                    'all_remaining_SAT_rules_enumerated_NOT_QUBOs')
                break
            positive={v for v in solver.get_model()if v>0}
            patterns=sorted(v for v,var in p['variables'].items()if var in positive)
            chosen_words(p,positive) # Check complete original-unit representation.
            report['candidate_models'].append(patterns)
            block=[-var if var in positive else var for var in p['variables'].values()]
            blocks.append(block);solver.add_clause(block)
            report['status']='context_rules_survive_cut_bank_NOT_QUBO_feasible'
    return report
