"""Publish a compact, replayable multi-output TECHNOLOGY catalogue,not leaves."""
from pathlib import Path
import argparse,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.six_cell_pair_graphs import truth_table,verify_graph
from compiler.zero_field_relation_cells import material
from scripts.probe_affine_relation_ports import technology
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.shared_inverse_leaf import restrict_coefficients
from sat_qubo.modular_cache import _zero_auxiliary_terms


def score(q):return(max(map(abs,q)),sum(v!=0 for v in q),sum(map(abs,q)))


def verify_catalog(data):
    if data.get('schema')!='cryptoqubo.finite-multi-output-arithmetic-technology.v1':raise ValueError('explicit finite technology schema required')
    entries=data['entries'];seen=set()
    for entry in entries:
        if entry['id']in seen:raise ValueError('duplicate integer-affine cell class')
        seen.add(entry['id']);verify_graph(entry['graph_code'],entry['coefficients'])
        row=material(entry['graph_code'],entry['coefficients'],truth_table=truth_table(entry['graph_code']))
        if row['key']!=entry['id']or score(entry['coefficients'])!=tuple(entry[k]for k in('maxQ','nnz','L1')):
            raise ValueError('technology coefficients,truth table or integer-span identity changed')
        if[[int(v)for v in line]for line in row['B'].tolist()]!=entry['integer_carry_lattice_basis']:
            raise ValueError('published integer-affine output lattice changed')
    return dict(technology_classes=len(entries),full_native_assignments_checked=64*len(entries),
        integer_affine_lattice_identities_replayed=True,private_auxiliaries=0,explicit_outputs_per_cell=2,
        modular_leaf_gain_NOT_claimed=True,all_six_variable_graph_completeness_NOT_claimed=True)


def generate(output):
    if output.exists()or output.with_suffix('.txt').exists():raise ValueError('fresh technology catalogue destination required')
    entries,hashes=technology();result=[]
    for old in entries:
        variants=[]
        for phase in range(4):
            aliases=[(i,(phase>>(i-4)&1)if i>=4 else 0,1-2*((phase>>(i-4)&1)if i>=4 else 0))for i in range(6)]
            q=list(map(int,restrict_coefficients(old['coefficients'],aliases,6)))
            code=old['graph_code']^sum(phase<<(2*x)for x in range(16));variants.append((score(q),phase,code,q))
        cost,phase,code,q=min(variants);row=material(code,q,truth_table=truth_table(code))
        if row['key']!=old['id']:raise ValueError('free output phase changed the integer-affine arithmetic span')
        result.append(dict(id=row['key'],graph_code=code,coefficients=q,variables=6,input_variables=4,
            explicit_output_variables=2,private_auxiliaries=0,maxQ=cost[0],nnz=cost[1],L1=cost[2],
            output_NOT_phase=phase,integer_carry_lattice_basis=[[int(v)for v in line]for line in row['B'].tolist()],
            verification=verify_graph(code,q)))
    data=dict(schema='cryptoqubo.finite-multi-output-arithmetic-technology.v1',entries=sorted(result,key=lambda e:(e['maxQ'],e['id'])),
        source_technology_hashes=hashes,classes=153,
        scope='Four inputs and two EXPLICIT counted outputs;finite positive technology catalogue. NOT modular inverse leaves.',
        coefficient_order='linear6,pairs15_lexicographic,constant',
        graph_code='Two output bits per input assignment0..15;input x1 is least significant.',
        free_output_NOT_optimization_exhaustive=True,coefficient_optimality_NOT_claimed=True,
        all_six_variable_graph_completeness_NOT_claimed=True,uniform_linear_compiler_proved=False)
    if len(result)!=153:raise ValueError('reviewed technology census changed')
    data['verification']=verify_catalog(data);atomic_json(output,data)
    lines=['FINITE FOUR-INPUT/TWO-OUTPUT QUBO TECHNOLOGY CELLS',
        '153 integer-affine arithmetic-span classes;NOT153 modular catalog entries.',
        'Each cell:6 physical variables=4 inputs+2 explicit outputs;0 private auxiliaries.',
        'All64 native assignments verified per cell;input/output reuse is allowed,but outputs must be counted.',
        'Input assignment is x1+2*x2+4*x3+8*x4;graph code stores x5+2*x6 in successive2-bit fields.',
        'Finite positive alphabet,NOT all6-variable graphs;coefficient optimality NOT claimed.',
        'Output NOT phases polished exhaustively;integer-affine output-span identities replayed.',
        'Integer-affine virtual substitution requires compiler/integer_safe_boolean_cells.py;Boolean positivity alone is insufficient.','']
    for e in data['entries']:
        c,L,P=_zero_auxiliary_terms(e['coefficients'],6);terms=([str(c)]if c else[])
        terms.extend(f'{v:+d}*x{i+1}'for i,v in enumerate(L)if v)
        terms.extend(f'{v:+d}*x{i+1}*x{j+1}'for(i,j),v in P.items()if v)
        lines.append(f'id={e["id"][:16]} graph={e["graph_code"]:08x} vars=6 outputs=2 private_aux=0 maxQ={e["maxQ"]} nnz={e["nnz"]} Q='+''.join(terms))
    output.with_suffix('.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(data['verification'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args();generate(a.output.resolve())
