"""Exact small LOCAL-section master for a repeated native ambiguity cell.

If every unit has two words and their varying coordinates form <=4 bits,
whose local ambiguity graph is a matching, use one choice per local edge.
This is at most256 section rules, NOT the unrestricted ANY problem. Exact
Farkas cuts may forbid several local rules at once. No coefficient cap.
"""
from threading import Timer
import time
from compiler.inverse_witness_groups import census
from compiler.lazy_fixed_chart_lp import solve_chart as fixed_section
from scripts.audit_real_coordinate_conflicts import replay as scalar_conflict
from scripts.search_dyadic_sat_lp_any import verify_rup_proof
from scripts.certify_affine_root_enumeration import explicit_empty_step


def prepare(chart,context_axes=(),paired=False,*,unit_context_bits=()):
    groups=census(chart)
    if any(len(g)!=2 for g in groups['groups']):raise ValueError('exactly two native representatives per unit required')
    mask=0
    for a,b in groups['groups']:mask|=a^b
    ambiguous=[i for i in range(chart['variables'])if mask>>i&1]
    if not 1<=len(ambiguous)<=4:raise ValueError('ambiguity must be confined to at most4 coordinates')
    contexts=list(context_axes)
    if (len(contexts)>2 or len(contexts)!=len(set(contexts))or any(type(i)is not int
            or not 0<=i<chart['variables']or i in ambiguous for i in contexts)):
        raise ValueError('at most two distinct non-ambiguous context coordinates required')
    semantic=[tuple(v)for v in unit_context_bits];m=chart['modulus']
    if (len(contexts)+len(semantic)>2 or len(semantic)!=len(set(semantic))
            or any(len(v)!=2 or v[0]not in('left','right')or type(v[1])is not int
                   or not 1<=v[1]<m.bit_length()-1 for v in semantic)
            or semantic and m&(m-1)):
        raise ValueError('at most two dyadic unit-residue bits above the fixed odd bit required')
    # These are predicates selecting existing native zeros, NOT new physical
    # variables or nonlinear operand readouts. Each is constant on a unit
    # fiber. For odd a, every bit j>=1 of -a mod2^r is complemented.
    labels={w:a for a,g in zip(groups['unit_labels'],groups['groups'])for w in g}
    physical_axes=[*ambiguous,*contexts]
    axes=[*physical_axes,*[f'{side}_unit_bit_{bit}'for side,bit in semantic]]
    def code(w):
        raw=sum((w>>i&1)<<j for j,i in enumerate(physical_axes))
        for j,(side,bit)in enumerate(semantic,len(physical_axes)):
            value=labels[w]if side=='left'else pow(labels[w],-1,m)
            raw|=(value>>bit&1)<<j
        return raw
    edges=sorted({tuple(sorted(map(code,g)))for g in groups['groups']})
    if len(edges)>8*(1<<(len(contexts)+len(semantic))) or len({v for e in edges for v in e})!=2*len(edges):
        raise ValueError('local ambiguity graph must be a disjoint matching')
    variables={v:i+1 for i,v in enumerate(sorted(v for e in edges for v in e))}
    clauses=[]
    for a,b in edges:clauses.extend(([variables[a],variables[b]],[-variables[a],-variables[b]]))
    if type(paired)is not bool:raise ValueError('literal paired-section flag required')
    possible=1<<len(edges)
    if paired:
        m=chart['modulus']
        if any((2*chart[s+'_offset']+sum(chart[s+'_weights']))%m for s in('left','right')):
            raise ValueError('paired local rules require exact complement-to-negation transport')
        flip=(1<<len(axes))-1;edge_set=set(edges);orbits=set();impossible=False
        for a,b in edges:
            opposite=tuple(sorted((a^flip,b^flip)))
            if opposite not in edge_set:raise ValueError('native local matching lost complement symmetry')
            if opposite==(a,b):impossible=True
            orbits.add(min((a,b),opposite))
        for v,var in variables.items():
            opposite=v^flip
            if opposite not in variables:raise ValueError('native local code lost its complement')
            if v<opposite:clauses.extend(([-var,variables[opposite]],[var,-variables[opposite]]))
        possible=0 if impossible else 1<<len(orbits)
    return dict(axes=axes,ambiguous_axes=ambiguous,context_axes=contexts,unit_context_bits=[list(v)for v in semantic],
        selector_contexts_are_NOT_new_physical_variables=True,
        edges=edges,variables=variables,base_CNF=clauses,groups=groups['groups'],
        exact_partition_key=groups['exact_partition_key'],local_codes={w:code(w)for g in groups['groups']for w in g},
        possible_local_rules=possible,paired_section=paired,unrestricted_ANY_equivalence_claimed=False)


def chosen_words(prepared,positive_variables):
    chosen=[w for g in prepared['groups']for w in g if prepared['variables'][prepared['local_codes'][w]]in positive_variables]
    if len(chosen)!=len(prepared['groups']):raise ValueError('local rule failed one representative per original unit')
    return sorted(chosen)


def local_clause(prepared,selected,proof):
    if not set(proof['zero_rows'])<=set(selected):raise ValueError('cut uses a zero outside the chosen local rule')
    return sorted({-prepared['variables'][prepared['local_codes'][w]]for w in proof['zero_rows']})


def solve(chart,environment,*,seconds=35,context_axes=(),seed_conflicts=(),paired=False,unit_context_bits=()):
    from pysat.solvers import Solver
    if not 1<=seconds<=60:raise ValueError('finite local-cell master budget required')
    p=prepare(chart,context_axes,paired,unit_context_bits=unit_context_bits);started=time.monotonic();deadline=started+seconds;cuts=[]
    if len(seed_conflicts)>1024:raise ValueError('bounded exact prior-cut bank required')
    for old in seed_conflicts:
        proof=old['proof']
        checked=scalar_conflict(dict(chart=chart,care_words=proof['zero_rows'],exact_farkas=proof))
        # Rebuild selectors from the literal native zero words. Adding a
        # context bit can split an old selector into two; the old clause
        # itself is NOT reused or assumed equivalent.
        clause=local_clause(p,proof['zero_rows'],proof)
        cuts.append(dict(clause=clause,proof=proof,independent_scalar_Farkas=checked,source='replayed_prior_native_cut'))
    report=dict(status='local_cell_section_search_unresolved',candidate=None,axes=p['axes'],edges=p['edges'],
        possible_local_rules=p['possible_local_rules'],exact_partition_key=p['exact_partition_key'],iterations=[],
        ambiguous_axes=p['ambiguous_axes'],context_axes=p['context_axes'],initial_checked_cuts=len(cuts),
        unit_context_bits=p['unit_context_bits'],selector_contexts_are_NOT_new_physical_variables=True,
        paired_section=paired,
        learned_conflicts=cuts,scope='ALLlocalmatching-sectionrulesONLY;NOTallcontext-dependentANYsections',
        unrestricted_ANY_equivalence_claimed=False,coefficient_cap_before_feasibility=False)
    preferred=set(chart.get('mapped_source_zero_words',()));counts={v:0 for v in p['variables']}
    for w in preferred:
        if w in p['local_codes']:counts[p['local_codes'][w]]+=1
    phases=[]
    for a,b in p['edges']:
        winner=min((a,b),key=lambda v:(-counts[v],v))
        phases.extend(p['variables'][v]if v==winner else-p['variables'][v]for v in(a,b))
    with Solver(name='g4',bootstrap_with=[*p['base_CNF'],*[c['clause']for c in cuts]],with_proof=True)as master:
        master.set_phases(phases)
        for _ in range(min(1024,p['possible_local_rules']+1)):
            remaining=deadline-time.monotonic()
            if remaining<.2:break
            timer=Timer(min(2,remaining),master.interrupt);timer.start()
            try:answer=master.solve_limited(expect_interrupt=True)
            finally:timer.cancel();timer.join();master.clear_interrupt()
            if answer is None:break
            if answer is False:
                lines=explicit_empty_step(master.get_proof())
                if len(lines)>12000:break
                checked=verify_rup_proof([*p['base_CNF'],*[c['clause']for c in cuts]],lines)
                report.update(status='THIS_decoder_ALL_LOCAL_cell_rules_exactly_infeasible',proof_lines=lines,independent_RUP=checked)
                break
            positive={v for v in master.get_model()if v>0};selected=chosen_words(p,positive)
            result=fixed_section(chart,environment,seconds=min(2,max(.2,remaining)),care=selected,
                                 exact_vertex=True,active_row_limit=16384)
            row=dict(selected_local_patterns=sorted(v for v,var in p['variables'].items()if var in positive),
                     result=result);report['iterations'].append(row)
            if result['candidate']is not None:
                report.update(status='integer_verified_LOCAL_cell_section_separator',candidate=result['candidate']);break
            proof=result['exact_farkas']
            if proof is None:
                report['status']='local_cell_subproblem_unresolved_NO_cut';break
            checked=scalar_conflict(dict(chart=chart,care_words=selected,exact_farkas=proof))
            clause=local_clause(p,selected,proof)
            cuts.append(dict(clause=clause,proof=proof,independent_scalar_Farkas=checked))
            master.add_clause(clause)
    report.update(seconds=time.monotonic()-started,iterations_completed=len(report['iterations']))
    return report
