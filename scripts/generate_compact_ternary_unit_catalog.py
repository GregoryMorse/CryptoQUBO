#!/usr/bin/env python3
"""Publish independently audited finite ternary cells and81/243 tradeoffs."""
from pathlib import Path
import sys
import argparse
import json

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_radix_qubo import (direct_ternary81_compact_affine_unit_product_qubo,
    direct_ternary81_alias_affine_unit_product_qubo,TERNARY_MIXED_DIGIT_PRODUCT_CELL,TERNARY_ALIAS_REUSE_CELL,
    ternary_precision_carry_product_coefficients,ternary_precision_carry_zero_bits,TERNARY_PRECISION_CARRY_DECODER,
    direct_ternary243_merged_affine_unit_product_qubo,TERNARY243_MERGED_CORRECTION_CELL,
    TERNARY243_MERGED_CORRECTION_DECODER,direct_ternary243_recharted_affine_unit_product_qubo,
    TERNARY243_RECHARTED_CORRECTION_CELL,TERNARY243_RECHARTED_CORRECTION_DECODER)
from sat_qubo.modular_cache import _zero_auxiliary_terms
from scripts.search_ternary_mixed_digit_cell import verify_integer_cell,verify_forced_zero_farkas
from scripts.verify_affine_streaming_leaf import verify_affine_leaf
from scripts.wrap_affine_unit_leaf import compile_wrapped_affine_leaf,exact_sparse_affine_audit
from scripts.compile_ternary243_merged_leaf import verify_full_cell
from scripts.promote_streaming_leaf import verified_streaming_entry
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_qubo_mod_maxq2_cache import _atomic_write
from scripts.search_ternary_alias_reuse_cell import verify_alias_cell


def generate_cells(proof_directory):
    cell=verify_integer_cell(TERNARY_MIXED_DIGIT_PRODUCT_CELL,'product',0)
    if cell is None:raise AssertionError('technology cell failed independent integer oracle')
    cell.update(source='round150/product0.json',global_coefficient_optimality_proved=False,
        coefficient_order='linears, lexicographic pairs, constant LAST')
    negatives=[]
    for offset in (0,1,2):
        source=ROOT/f'research_results/compact_campaign_20261001/round153/product{offset}.json'
        proof=json.loads(source.read_text())['exact_forced_singleton_zero_certificate']
        if not verify_forced_zero_farkas(proof,'product',offset,2):
            raise AssertionError('cap-free two-port lower-bound certificate failed')
        negatives.append(dict(output_offset=offset,certificate=proof))
    cell.update(minimum_exposed_ports_in_specified_decoder_family=3,
        state_minimality_scope='All32 arbitrary raw five-input words must be accepted; nonzero mod3 output weights and arbitrary constant output offset; no additional input-dependent affine decoder term or hidden auxiliary. NOT a lower bound for the weaker ANY18-trit-semantic leaf contract',
        cap_free_two_output_farkas_certificates=negatives)
    alias_cell=verify_alias_cell(TERNARY_ALIAS_REUSE_CELL,2,(1,1,0,2,0,2,2,2))
    if alias_cell is None:raise AssertionError('alias-reuse cell failed independent integer oracle')
    alias_cell.update(source='round157/cell.json',hidden_auxiliaries=0,
        input_semantics='18(a,t,u) fibers with t=b+c-1,u=d+e-1; one raw alias suffices',
        relation='Mt=Maj(a,b,c), Mu=Maj(a,d,e), (1-2a)*t*u=1+a-c-e+2Mt+2Mu+Z mod3',
        global_coefficient_optimality_proved=False,coefficient_order='linears, lexicographic pairs, constant LAST',
        fixed_original_zero_chart_coefficient_optimum=dict(maxQ=7,nnz=29,L1=86))
    precision_q=ternary_precision_carry_product_coefficients();precision_zeros=ternary_precision_carry_zero_bits()
    precision_cell=dict(coefficients=precision_q,decoder_coefficients=TERNARY_PRECISION_CARRY_DECODER,
        input_variables=5,exposed_output_ports=4,existing_majority_ports=2,new_exposed_ports=2,
        total_variables=9,hidden_auxiliaries=0,decoder_exact_integer=True,
        relation='Mt=Maj(a,b,c), Mu=Maj(a,d,e), H=Maj(a,Mt,Mu), (1-2a)*t*u=1-2a-c-e-Mt-Mu+Z+3H EXACTLY; t=b+c-1,u=d+e-1',
        source='solver-free:ternary_precision_carry_product_coefficients()',
        input_semantics='18(a,t,u) fibers with ANY raw aliases, not every32 redundant input code',
        coefficient_order='linears, lexicographic pairs, constant LAST',
        max_abs_coefficient=max(map(abs,precision_q)),nonzero_coefficients=sum(v!=0 for v in precision_q),
        coefficient_l1=sum(map(abs,precision_q)),uniform_linear_recurrence_proved=False,
        global_coefficient_optimality_proved=False,
        composition_warning='Independent cells sharing the same raw trit bits cover only50of54 semantic groups in this fixed chart; test context compatibility, do not infer a243 leaf',
        verification=dict(assignments=512,semantic_trit_groups=18,independent_entire_integer_cube=True,
            exact_integer_decoder=True,minimum_invalid_energy=1,
            raw_zero_words=[sum(v<<i for i,v in enumerate(row)) for row in precision_zeros]))
    merged_audit,_valid=verify_full_cell(TERNARY243_MERGED_CORRECTION_CELL,TERNARY243_MERGED_CORRECTION_DECODER)
    merged_cell=dict(coefficients=TERNARY243_MERGED_CORRECTION_CELL,
        decoder_coefficients=TERNARY243_MERGED_CORRECTION_DECODER,input_variables=7,exposed_output_ports=5,
        reused_low_product_ports=3,new_exposed_ports=2,total_variables=12,hidden_auxiliaries=0,
        relation='W=(1-2a)*(2*t*u+3*u^2+6*t*v) mod9; t=b+c-1,u=d+e-1,v=f+g-1; fixed22-zero ANY low-product chart',
        source='solver-free:TERNARY243_MERGED_CORRECTION_CELL; discovery round174/seed.json; polish round175; assembled-lex refinement round187',
        coefficient_order='linears, lexicographic pairs, constant LAST; decoder constant FIRST',
        max_abs_coefficient=max(map(abs,TERNARY243_MERGED_CORRECTION_CELL)),
        nonzero_coefficients=sum(v!=0 for v in TERNARY243_MERGED_CORRECTION_CELL),
        coefficient_l1=sum(map(abs,TERNARY243_MERGED_CORRECTION_CELL)),verification=merged_audit,
        uniform_linear_recurrence_proved=False,global_coefficient_optimality_proved=False,
        composition_warning='Shared semantics verified jointly for this W cell, not arbitrary independent product-cell composition')
    rechart_audit,_valid=verify_full_cell(TERNARY243_RECHARTED_CORRECTION_CELL,TERNARY243_RECHARTED_CORRECTION_DECODER)
    recharted_cell=dict(coefficients=TERNARY243_RECHARTED_CORRECTION_CELL,
        decoder_coefficients=TERNARY243_RECHARTED_CORRECTION_DECODER,input_variables=7,exposed_output_ports=5,
        reused_low_product_ports=3,new_exposed_ports=2,total_variables=12,hidden_auxiliaries=0,
        relation="W=s*(2tu+3u^2+6tv) mod9; H1'=H1+c-Mt; fixed22-zero ANY low-product chart",
        state_coordinate_rechart="H1'=H1+c-Mt",
        source='solver-free:TERNARY243_RECHARTED_CORRECTION_CELL; discovery round191; polish round192',
        coefficient_order='linears, lexicographic pairs, constant LAST; decoder constant FIRST',
        max_abs_coefficient=max(map(abs,TERNARY243_RECHARTED_CORRECTION_CELL)),
        nonzero_coefficients=sum(v!=0 for v in TERNARY243_RECHARTED_CORRECTION_CELL),
        coefficient_l1=sum(map(abs,TERNARY243_RECHARTED_CORRECTION_CELL)),verification=rechart_audit,
        uniform_linear_recurrence_proved=False,global_coefficient_optimality_proved=False)
    cells=[cell,alias_cell,precision_cell,merged_cell,recharted_cell]
    # Public cache bytes are canonical across Windows/Linux, like its TXT.
    _atomic_write(ROOT/'sat_qubo/data/qubo_ternary_mixed_digit_cells.json',json.dumps(dict(
        format='cryptoqubo.ternary-multioutput-cell-cache.v1',entries=cells),indent=2)+'\n')
    _atomic_write(ROOT/'sat_qubo/data/qubo_ternary_mixed_digit_cells.txt',
        '# Existing-port multi-output ternary relations, independently integer verified\n'
        'inputs=5 outputs=3 aux=0 relation=(1-2a)*(b+c-1)*(d+e-1)=u+v+w mod3 '
        f"maxQ={cell['max_abs_coefficient']} nnz={cell['nonzero_coefficients']} L1={cell['coefficient_l1']} "
        'minimum_output_ports=3 status=exact-fixed-ALL32-input-decoder-family\n'
        'inputs=5 outputs=3 reused_majorities=2 new_radix_ports=1 aux=0 semantic_trit_groups=18 '
        'raw_zeros=22 ANY_input_alias=true relation=s*t*u=1+a-c-e+2Mt+2Mu+Z mod3 '
        'maxQ=7 nnz=29 L1=86 status=integer-verified-fixed-original-chart\n'
        'inputs=5 outputs=4 reused_majorities=2 new_radix_ports=2 aux=0 semantic_trit_groups=18 '
        'raw_zeros=22 ANY_input_alias=true H=Maj(a,Mt,Mu) relation=s*t*u=1-2a-c-e-Mt-Mu+Z+3H EXACT_INTEGER '
        f'maxQ={precision_cell["max_abs_coefficient"]} nnz={precision_cell["nonzero_coefficients"]} L1={precision_cell["coefficient_l1"]} '
        'status=solver-free-circuit-and-entire-integer-cube-verified shared-alias-compatibility=NOT-automatic\n'
        'inputs=7 outputs=5 reused_low_product_ports=3 new_radix_ports=2 aux=0 semantic_trit_groups=54 '
        'raw_zeros=64 ANY_input_alias=true relation=W=s*(2tu+3u^2+6tv)_mod9 '
        f'maxQ={merged_cell["max_abs_coefficient"]} nnz={merged_cell["nonzero_coefficients"]} L1={merged_cell["coefficient_l1"]} '
        'status=integer-entire4096-cube-verified jointly-encodes-243-inverse-correction\n'
        'inputs=7 outputs=5 reused_low_product_ports=3 new_radix_ports=2 aux=0 semantic_trit_groups=54 '
        "raw_zeros=64 ANY_input_alias=true state_rechart=H1'=H1+c-Mt "
        f'maxQ={recharted_cell["max_abs_coefficient"]} nnz={recharted_cell["nonzero_coefficients"]} L1={recharted_cell["coefficient_l1"]} '
        'status=integer-entire4096-cube-verified recharted-243-inverse-correction\n')
    return cells


def generate(proof_directory):
    generate_cells(proof_directory)
    old_problem,old_encoding=direct_ternary81_compact_affine_unit_product_qubo()
    atomic_json(proof_directory/'ternary81_superseded18_affine_certificate.json',dict(
        status='sat',modulus=81,target=1,auxiliary_bits=0,variables=old_problem.n,
        left_offset=old_problem.left_offset,left_basis=old_problem.left_basis,
        right_offset=old_problem.right_offset,right_basis=old_problem.right_basis,
        coefficients=old_encoding.coefficients,source='solver-free:direct_ternary81_compact_affine_unit_product_qubo()',
        disposition='Preserved prior18/maxQ6 alternative; new17/maxQ5 ANY-alias alternative dominates literal metrics'))
    problem,encoding=direct_ternary81_alias_affine_unit_product_qubo()
    row=dict(status='sat',mode='product',modulus=81,target=1,left_offset=problem.left_offset,
        left_basis=problem.left_basis,right_offset=problem.right_offset,right_basis=problem.right_basis,
        variables=problem.n,existing_variables=problem.n,auxiliary_bits=0,coefficients=encoding.coefficients,
        max_abs_coefficient=max(map(abs,encoding.coefficients)),nonzero_coefficients=sum(v!=0 for v in encoding.coefficients),
        coefficient_l1=sum(map(abs,encoding.coefficients)),uniform_linear_recurrence_proved=False,
        global_variable_minimality_proved=False,source='solver-free:direct_ternary81_alias_affine_unit_product_qubo()',
        raw_input_aliases_need_not_all_be_accepted=True,semantic_unit_pairs=54,
        supersedes_affine_compact_alternative=dict(variables=18,maxQ=6,nnz=52,L1=126))
    row['verification']=verify_affine_leaf(row)
    c,linear,pairs=_zero_auxiliary_terms(encoding.coefficients,problem.n)
    fields=[2*v for v in linear];degrees=[0]*problem.n
    for (i,j),v in pairs.items():
        if v:fields[i]+=v;fields[j]+=v;degrees[i]+=1;degrees[j]+=1
    row['logical_Ising_metrics']=dict(max_abs_h=max(map(abs,fields))/4,
        max_abs_J=max(map(abs,pairs.values()))/4,interaction_edges=sum(v!=0 for v in pairs.values()),maximum_degree=max(degrees))
    wrapped=compile_wrapped_affine_leaf(row,independent_source_oracle=True)
    key,entry,audit=verified_streaming_entry(wrapped)
    if set(audit['all_zero_words'])!=set(wrapped['verification']['all_zero_words']):
        raise AssertionError('full wrapper and compositional audits disagree')
    wrapped['verification']['independent_entire_wrapper_integer_verified']=True
    atomic_json(proof_directory/'ternary81_alias_zero_offset_certificate.json',wrapped)
    row['zero_offset_alternative']=dict(variables=wrapped['existing_variables'],maxQ=max(map(abs,entry[6])),
        assignments=1<<wrapped['existing_variables'],minimum_invalid_energy=audit['minimum_invalid_energy'])
    problem243,encoding243=direct_ternary243_recharted_affine_unit_product_qubo()
    row243=dict(status='sat',mode='product',modulus=243,target=1,variables=23,existing_variables=23,
        auxiliary_bits=0,left_offset=problem243.left_offset,left_basis=problem243.left_basis,
        right_offset=problem243.right_offset,right_basis=problem243.right_basis,coefficients=encoding243.coefficients,
        max_abs_coefficient=max(map(abs,encoding243.coefficients)),nonzero_coefficients=sum(v!=0 for v in encoding243.coefficients),
        coefficient_l1=sum(map(abs,encoding243.coefficients)),semantic_unit_pairs=162,
        source='solver-free:direct_ternary243_recharted_affine_unit_product_qubo()',
        discovery_certificate='research_results/compact_campaign_20261001/round191/integer_shears.json',
        polished_full_cube_certificate='research_results/compact_campaign_20261001/round193/ternary243_public_affine_certificate.json',
        coefficient_polish_certificate='research_results/compact_campaign_20261001/round192/polished_rechart.json',
        state_coordinate_rechart="H1'=H1+c-Mt",
        replaced_affine_alternative=dict(variables=23,maxQ=16,nnz=85,L1=289,
            certificate='research_results/compact_campaign_20261001/round188/ternary243_public_affine_certificate.json'),
        raw_input_aliases_need_not_all_be_accepted=True,uniform_linear_recurrence_proved=False,
        global_variable_minimality_proved=False,global_coefficient_optimality_proved=False,
        zero_offset_alternative=dict(variables=25,primary_cache_eligible=False,
            reason='exceeds unchanged3*ceil(log2(243))=24 variable density ceiling'))
    row243['verification']=exact_sparse_affine_audit(row243,maximum_width=24)
    expected=sorted(sum(b<<i for i,b in enumerate(word)) for _,word,_ in encoding243.zero_witnesses)
    if expected!=row243['verification']['all_zero_words']:
        raise AssertionError('published243 constructor and entire8388608-word oracle disagree')
    row243['verification']['independent_compositional_zero_set_agrees']=True
    _c,lin,pair=_zero_auxiliary_terms(encoding243.coefficients,23);fields=[2*v for v in lin];degrees=[0]*23
    for (i,j),value in pair.items():
        if value:fields[i]+=value;fields[j]+=value;degrees[i]+=1;degrees[j]+=1
    row243['logical_Ising_metrics']=dict(max_abs_h=max(map(abs,fields))/4,
        max_abs_J=max(map(abs,pair.values()))/4,interaction_edges=sum(v!=0 for v in pair.values()),maximum_degree=max(degrees))
    atomic_json(proof_directory/'ternary243_public_affine_certificate.json',row243)
    rows=[row,row243]
    _atomic_write(ROOT/'sat_qubo/data/qubo_mod_n_eq_k_affine_ternary_compact.json',json.dumps(dict(
        format='cryptoqubo.affine-ternary-compact-unit-cache.v1',entries=rows,
        scope='Finite modulo81/243 ANY-input-alias unit alternatives; offsets essential; no all-width recurrence'),indent=2)+'\n')
    summary=['# Finite compact ANY-trit-alias unit leaves, offsets essential, no all-width claim']
    for record in rows:
        metric=record['logical_Ising_metrics']
        summary.append(f"n={record['modulus']} k=1 Lo={record['left_offset']} L={tuple(record['left_basis'])} Ro={record['right_offset']} "
            f"R={tuple(record['right_basis'])} vars={record['variables']} aux=0 max|Q|={record['max_abs_coefficient']} "
            f"nnz={record['nonzero_coefficients']} L1={record['coefficient_l1']} edges={metric['interaction_edges']} "
            f"maxdegree={metric['maximum_degree']} maxh={metric['max_abs_h']} maxJ={metric['max_abs_J']}")
    _atomic_write(ROOT/'sat_qubo/data/qubo_mod_n_eq_k_affine_ternary_compact.txt','\n'.join(summary)+'\n')
    return row


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--proof-directory',type=Path,required=True)
    parser.add_argument('--cells-only',action='store_true')
    args=parser.parse_args()
    if args.cells_only:
        cells=generate_cells(args.proof_directory);print(dict(verified_relation_cells=len(cells)))
    else:
        row=generate(args.proof_directory)
        print({key:row[key] for key in ('variables','max_abs_coefficient','nonzero_coefficients','logical_Ising_metrics','zero_offset_alternative')})
