"""Expose a verified maxQ2 two-output primitive for all3-input affine classes.

Outputs enter the dyadic radix with equal high weights, so their sum is their
XOR modulo2m. Affine input terms are absorbed by high-bit weight/offset lifts.
This is NOT a zero-cost observable XOR gate, nor an all-width inverse compiler.
"""
from pathlib import Path
import sys
import json
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.relation_cell_catalog import maxq2_vector_relation_cells
from scripts.derive_dyadic_vector_cell_lift import xor_table
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_modular_feasibility_tree import atomic_text


def affine_tables():
    return {mask:sum(((mask&1)^((word&(mask>>1)).bit_count()%2))<<word for word in range(8))
            for mask in range(16)}


def build():
    affine=affine_tables();best={}
    for cell in maxq2_vector_relation_cells():
        truth=xor_table(cell.code);representative=min(truth^a for a in affine.values())
        states=sum(len({(w>>bit)&1 for w in cell.output_words})>1 for bit in (0,1))
        score=(states,cell.coefficient_bound,cell.nnz,cell.l1_norm,cell.code)
        if representative not in best or score<best[representative][0]:
            best[representative]=score,cell
    if len(best)!=16:raise AssertionError('all16affine classes require verified representatives')
    records=[];covered=set()
    for representative,(score,cell) in sorted(best.items()):
        cell.audit();truth=xor_table(cell.code)
        mask=next(mask for mask,a in affine.items() if truth^a==representative)
        truths=sorted(truth^a for a in affine.values());covered.update(truths)
        records.append(dict(canonical_affine_class=representative,vector_cell_code=cell.code,
            xor_output_truth_table=truth,affine_adjustment_mask=mask,
            affine_mask_order='bit0 constant;bits1..3 input0..2',
            input_truth_tables_covered=truths,input_bits=3,output_bits=2,
            nonconstant_output_bits=score[0],maximum_absolute_coefficient=cell.coefficient_bound,
            nnz=cell.nnz,L1=cell.l1_norm,output_words_lsb_first=cell.output_words,
            coefficient_vector_constant_first=cell.coefficients,verified_full_cube_assignments=32))
    if covered!=set(range(256)):raise AssertionError('uncovered Boolean carry truth table')
    return dict(format='cryptoqubo.affine-dyadic-carry-cell-catalog.v1',entries=records,
        verified_three_input_truth_tables=256,affine_classes=16,maximum_new_state_bits=2,
        maximum_cell_coefficient=2,hidden_auxiliary_bits=0,
        description='State parity in an affine dyadic high-bit decoder, not a separately observable Boolean output gate.',
        interpretation='For parent m=2^r, both output states have weight m. An affine input correction is absorbed into old high-bit radix weights/offset.',
        coefficient_order='constant,input0,input1,input2,output0,output1,pairs in lexicographic index order',
        zero_auxiliary_cell_scope=True,global_minimality_proved=False,
        arbitrary_leaf_carry_has_three_coordinate_window_proved=False,
        uniform_linear_inverse_compiler_proved=False,
        parent_coefficient_accumulation_controlled=False)


def main():
    payload=build();path=ROOT/'sat_qubo/data/qubo_dyadic_affine_carry_cells_maxQ2.json'
    atomic_json(path,payload)
    lines=['# Verified 3-input affine dyadic carry classes; NOT modular leaves or observable-output XOR gates.',
           '# All256truth tables covered modulo affine input/offset correction;16classes;at most2new radix states;cell maxQ<=2.',
           '# Equal output weights m implement parity modulo2m; assembled coefficients may accumulate.',
           '# Q order: constant,a,b,c,s,t,ab,ac,as,at,bc,bs,bt,cs,ct,st.']
    for entry in payload['entries']:
        lines.append(f"class={entry['canonical_affine_class']:02x} xor={entry['xor_output_truth_table']:02x} "
            f"states={entry['nonconstant_output_bits']} maxQ={entry['maximum_absolute_coefficient']} "
            f"nnz={entry['nnz']} L1={entry['L1']} affine_mask={entry['affine_adjustment_mask']:x} "
            f"outputs={tuple(entry['output_words_lsb_first'])} Q={tuple(entry['coefficient_vector_constant_first'])}")
    atomic_text(path.with_suffix('.txt'),'\n'.join(lines)+'\n')
    print(json.dumps(dict(classes=16,truth_tables=256,max_new_radix_states=2,max_cell_Q=2,
                         uniform_leaf_recurrence_proved=False)))


if __name__=='__main__':main()
