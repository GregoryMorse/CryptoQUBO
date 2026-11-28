"""Exact next-carry preflight from a composition-proved parent,not a cube scan.

The finite16384 proof is independently replayed first. Its complete zero
set and global positivity are inherited coefficientwise, avoiding a2^32
parent scan. This profiles the next care quotient;it is NOT a32768 QUBO.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.verify_seeded_frontier_composition import run as replay,polynomial
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry,direct_gate_bank
from scripts.probe_carry_quadratic_rank import relation_coset,matrix_rows,rank
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase


def composed_base_identity(base):
    """Bind algebra/complete care,not run-dependent timing or tuple/list form."""
    keys=('modulus','width','left_offset','right_offset','left_weights','right_weights','seed','selected')
    return json.loads(json.dumps({k:base[k]for k in keys}))


def run(reference,carry,proof,output):
    started=time.monotonic();audited=replay(reference,carry,proof,output.with_suffix('.parent-replay.json'))
    built=json.loads(proof.read_text());leaf=built['shared_leaf'];physical=built['disjoint_leaf'];n=leaf['variables']-3
    if leaf['modulus']!=16384 or not 30<=n<=34:raise ValueError('explicit finite composition-proved16384 parent required')
    poly=polynomial(leaf['coefficients'],n+3)
    if any(mask>>n for mask in poly):raise ValueError('parent energy has a hidden free-high-coordinate term')
    masks=[*(1<<i for i in range(n)),*((1<<i)|(1<<j)for i,j in combinations(range(n),2)),0]
    coefficients=tuple(poly.get(mask,0)for mask in masks)
    ln=[i for i,w in enumerate(leaf['left_weights'])if w];rn=[i for i,w in enumerate(leaf['right_weights'])if w]
    lp={i:j+1 for j,i in enumerate(ln)};rp={i:len(ln)+2+j for j,i in enumerate(rn)}
    home=[lp.get(i,rp.get(i))for i in range(n)]
    selected=sorted({sum((word>>p&1)<<i for i,p in enumerate(home))for word in physical['verification']['all_zero_words']})
    base=dict(modulus=16384,width=n,left_offset=leaf['left_offset'],right_offset=leaf['right_offset'],
        left_weights=leaf['left_weights'][:n],right_weights=leaf['right_weights'][:n],seed=coefficients,selected=selected,
        independent_active_cube_audit=dict(status='verified_by_exact_nonnegative_component_composition',
            full_cube_enumeration_NOT_claimed=True,source_replay=audited))
    if len(selected)!=1024:raise ValueError('complete1024prefix parent zero chart required')
    g=promoted_geometry(base);target=g['span'].reduce(g['carry'])[0]
    pairs=tuple(combinations(range(n+1),2))
    columns=tuple(g['span'].reduce(g['columns'][i]&g['columns'][j])[0]for i,j in pairs)
    rem,particular,kernel,dimension=relation_coset(columns,target)
    if not rem:
        check=0
        for i,col in enumerate(columns):
            if particular>>i&1:check^=col
        if check!=target:raise ValueError('exact next carry representation failed replay')
    bank,physical_gates=direct_gate_bank(g['columns'],g['span'])
    result=dict(format='cryptoqubo.composed-parent-next-carry-preflight.v1',
        status='exact_next_parallel_quadratic_carry_exists'if not rem else'exact_next_carry_outside_this_parallel_quadratic_span',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),carry_sha256=hashlib.sha256(carry.read_bytes()).hexdigest(),
        parent_proof_sha256=hashlib.sha256(proof.read_bytes()).hexdigest(),parent_modulus=16384,next_modulus=32768,
        parent_actual_disjoint_ports=physical['existing_variables'],parent_native_core_states=n,
        complete_parent_zeroes=len(selected),promoted_input_care_rows=len(g['words']),quadratic_columns=len(pairs),
        exact_quadratic_care_quotient_dimension=dimension,complete_kernel_dimension=len(kernel),
        one_particular_quadratic_terms=None if rem else particular.bit_count(),
        one_particular_alternating_rank=None if rem else rank(matrix_rows(particular,n+1)),
        particular_rank_is_NOT_minimum=True,particular_pair_mask=None if rem else particular,
        complete_direct_AND2_Maj3_physical_gates=physical_gates,direct_gate_quotient_classes=len(bank),
        parent_fresh_full_cube_scan_NOT_required=True,parent_compositional_replay_independent=True,
        four_output_budget_if_a_cell_exists=balance_promoted_top_phase(base,(0,)*(n+2),4)['child_disjoint_ports'],
        source_base=base,quadratic_kernel=kernel,
        new_leaf_NOT_constructed=True,uniform_linear_compiler_proved=False,public_catalog_mutated=False,
        seconds=time.monotonic()-started)
    atomic_json(output,result)
    print({k:result[k]for k in('status','parent_native_core_states','promoted_input_care_rows','exact_quadratic_care_quotient_dimension',
        'one_particular_quadratic_terms','one_particular_alternating_rank','four_output_budget_if_a_cell_exists','seconds')},flush=True)
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','carry','proof','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.reference,a.carry,a.proof,a.output)
