#!/usr/bin/env python3
"""Generate and independently audit the finite balanced-ternary unit catalog."""
import argparse
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.ternary_radix_qubo import direct_power_three_affine_unit_product_qubo_q2,ternary_majority_program
from sat_qubo.modular_cache import _zero_auxiliary_terms
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.generate_qubo_mod_maxq2_cache import _atomic_write
from scripts.verify_affine_streaming_leaf import verify_affine_leaf

DEFAULT_OUTPUT=ROOT/'sat_qubo/data/qubo_mod_n_eq_k_affine_ternary.json'


def generate(output=DEFAULT_OUTPUT):
    entries=[]
    for exponent in (2,3,4):
        problem,encoding=direct_power_three_affine_unit_product_qubo_q2(exponent)
        row=dict(status='sat',mode='product',modulus=problem.modulus,target=1,
            left_offset=problem.left_offset,left_basis=problem.left_basis,
            right_offset=problem.right_offset,right_basis=problem.right_basis,
            variables=problem.n,existing_variables=problem.n,auxiliary_bits=0,
            coefficients=encoding.coefficients,max_abs_coefficient=max(map(abs,encoding.coefficients)),
            nonzero_coefficients=sum(v!=0 for v in encoding.coefficients),
            coefficient_l1=sum(map(abs,encoding.coefficients)),
            majority_gates=ternary_majority_program(exponent),
            construction='finite balanced-ternary inverse series; equality/majority cells plus exact Boolean gauge',
            uniform_linear_recurrence_proved=False,global_variable_minimality_proved=False,
            source=f'solver-free:direct_power_three_affine_unit_product_qubo_q2({exponent})',
            physical_Ising_ranges_and_graph_unchanged_by_gauge=True)
        adapter_problem,adapter_encoding=direct_power_three_affine_unit_product_qubo_q2(exponent,wrapper_ready=True)
        row['adapter_ready_alternative']=dict(status='sat',mode='product',modulus=adapter_problem.modulus,target=1,
            left_offset=adapter_problem.left_offset,left_basis=adapter_problem.left_basis,
            right_offset=adapter_problem.right_offset,right_basis=adapter_problem.right_basis,
            variables=adapter_problem.n,existing_variables=adapter_problem.n,auxiliary_bits=0,
            coefficients=adapter_encoding.coefficients,max_abs_coefficient=max(map(abs,adapter_encoding.coefficients)),
            source=f'solver-free:direct_power_three_affine_unit_product_qubo_q2({exponent},wrapper_ready=True)',
            uniform_linear_recurrence_proved=False)
        row['verification']=verify_affine_leaf(row)
        if len(row['verification']['all_zero_words'])!=len(encoding.zero_witnesses):
            raise AssertionError('compositional and exhaustive zero counts differ')
        c,linear,pairs=_zero_auxiliary_terms(encoding.coefficients,problem.n)
        fields=[2*v for v in linear];degrees=[0]*problem.n
        for (i,j),v in pairs.items():
            if v:fields[i]+=v;fields[j]+=v;degrees[i]+=1;degrees[j]+=1
        row['logical_Ising_metrics']=dict(max_abs_h=max(map(abs,fields))/4,
            max_abs_J=max(map(abs,pairs.values()),default=0)/4,
            interaction_edges=sum(v!=0 for v in pairs.values()),maximum_degree=max(degrees))
        entries.append(row)
    payload=dict(format='cryptoqubo.affine-ternary-unit-cache.v1',
        semantics='X=Lo+L.bits, Y=Ro+R.bits mod n; unit-target relation only. Retarget BOTH Ro and R by k.',
        coefficient_order='all left/right linears, lexicographic quadratic pairs, constant LAST',
        scope='finite powers3**2,3**3,3**4; zero auxiliaries; literal maxQ<=2',
        optimality_warning='These low-coefficient alternatives do not replace smaller variable-first main incumbents',entries=entries)
    atomic_json(output,payload)
    lines=['# Finite solver-free balanced-ternary unit leaves, aux=0 (generated)',
           '# Unit interfaces only; affine offsets are essential. NOT an all-width O(r) recurrence.']
    for row in entries:
        metric=row['logical_Ising_metrics']
        lines.append(f"n={row['modulus']} k=1 Lo={row['left_offset']} L={tuple(row['left_basis'])} "
            f"Ro={row['right_offset']} R={tuple(row['right_basis'])} vars={row['variables']} aux=0 "
            f"max|Q|={row['max_abs_coefficient']} nnz={row['nonzero_coefficients']} L1={row['coefficient_l1']} "
            f"edges={metric['interaction_edges']} maxdegree={metric['maximum_degree']} "
            f"maxh={metric['max_abs_h']} maxJ={metric['max_abs_J']} majority={len(row['majority_gates'])} "
            f"status=finite-constructive source={row['source']}")
    _atomic_write(output.with_suffix('.txt'),'\n'.join(lines)+'\n')
    return payload


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,default=DEFAULT_OUTPUT)
    args=parser.parse_args();data=generate(args.output)
    print([(r['modulus'],r['variables'],r['max_abs_coefficient']) for r in data['entries']])
