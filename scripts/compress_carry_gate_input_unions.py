"""Try replacing two actual carry gates on their shared input union.

Enumerate ALL physical affine phases that are functions of this input union,
not only the five obvious input literals. Check each candidate function with
the complete published six-coordinate facet closure;never build a huge LP.
Positive cells are integer-safe compiled on full parent care before export.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.conditional_six_cell_functions import synthesize_five_input_function
from scripts.derive_dyadic_quadratic_gate_lift import BinarySpan
from scripts.probe_carry_quadratic_rank import relation_coset
from scripts.mine_conditioned_facet_carry_coordinates import bit_column
from scripts.search_sparse_care_relation_atoms import load_atlas,hydrate,compile_solution
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(source,output,*,seconds=45):
    started=time.monotonic();deadline=started+seconds;data=json.loads(source.read_text());words=data['input_words'];n=data['inputs'];N=len(words)
    atlas=load_atlas(ROOT/'compiler/data/six_coordinate_facets.npz');B=np.asarray([[(w>>j)&1 for j in range(n)]for w in words],dtype=np.int64)
    affine=((1<<N)-1,*(bit_column(B[:,j])for j in range(n)));root_ids={};forms=[];values=[];gates=[];gate_columns=[]
    for j in range(8):
        item=data['atoms'][j*data['outputs']];group=data['feature_groups'][item['feature']];ids=[];raw=[]
        for c,row in group['forms']:
            row=tuple(row);v=c+B@np.asarray(row,dtype=np.int64);raw.append(v)
            if np.any((v!=0)&(v!=1)):raise ValueError('actual source gate input is not Boolean')
            if v[0]:c=1-c;row=tuple(-a for a in row);v=1-v
            key=bit_column(v)
            if key not in root_ids:root_ids[key]=len(forms);forms.append((int(c),row));values.append(v.astype(np.uint8))
            ids.append(root_ids[key])
        gates.append(ids);gate_columns.append(bit_column(sum(raw)>=2))
    original=bit_column(data['carry_bits'])
    for col in gate_columns:original^=col
    declared=0
    for p,col in zip(data['phase_hint'],affine):
        if p:declared^=col
    if original!=declared:raise ValueError('source eight-gate affine carry upper bound changed')
    examined=[];winning=None
    for a,b in combinations(range(8),2):
        axes=sorted(set((*gates[a],*gates[b])))
        if len(axes)>5:continue
        F=[forms[j]for j in axes];P=sum(values[j]<<i for i,j in enumerate(axes))
        F.extend((0,(0,)*n)for _ in range(5-len(F)));observed=sorted(set(map(int,P)));care=sum(1<<x for x in observed)
        representatives={x:int(np.flatnonzero(P==x)[0])for x in observed};target=gate_columns[a]^gate_columns[b]
        f=sum((target>>representatives[x]&1)<<x for x in observed)
        if bit_column([(f>>int(p))&1 for p in P])!=target:raise ValueError('gate-pair parity is not a function of its own inputs')
        onehot=tuple(bit_column(P==x)for x in observed);local_span=BinarySpan(onehot)
        quotient=tuple(local_span.reduce(col)[0]for col in affine);_,_,kernel,_=relation_coset(quotient,0)
        phase_basis={}
        for coefficients in kernel:
            column=0
            for j,col in enumerate(affine):
                if coefficients>>j&1:column^=col
            local=sum((column>>representatives[x]&1)<<x for x in observed);value=local;physical=coefficients
            for pivot in sorted(phase_basis,reverse=True):
                if value>>pivot&1:value^=phase_basis[pivot][0];physical^=phase_basis[pivot][1]
            if value:phase_basis[value.bit_length()-1]=(value,physical)
        basis=list(phase_basis.values());complete=True;tested=0;phase_function=0;physical=0;previous=0
        for number in range(1<<len(basis)):
            if time.monotonic()>=deadline:complete=False;break
            gray=number^(number>>1);diff=gray^previous
            if diff:
                j=diff.bit_length()-1;phase_function^=basis[j][0];physical^=basis[j][1]
            previous=gray;truth=f^phase_function;cell=synthesize_five_input_function(atlas,care,truth);tested+=1
            if cell is None:continue
            new_column=bit_column([(truth>>int(p))&1 for p in P]);phase=[v^(physical>>j&1)for j,v in enumerate(data['phase_hint'])]
            remaining=[j for j in range(8)if j not in(a,b)];groups=list(data['feature_groups']);gid=len(groups)
            groups.append(dict(forms=F,patterns=[int(p)for p in P]));items=[];columns=[]
            for i,j in enumerate(remaining):
                old=data['atoms'][j*data['outputs']];items.append(dict(kind='integer_adjacent_root',feature=old['feature'],output_axes=[i]));columns.append(gate_columns[j])
            items.append(dict(kind='compiled_six_cell',feature=gid,output_axes=[6],**cell));columns.append(new_column)
            codes=[sum((col>>i&1)<<j for j,col in enumerate(columns))for i in range(N)]
            candidate=dict(data,outputs=7,feature_groups=groups,atoms=items,phase_hint=phase,label_hint=codes,known_eight_gate_positive_control=False)
            atoms,X=hydrate(candidate,atlas);solution=dict(selected_atoms=list(range(7)),labels=codes,affine_phase=phase)
            winning=dict(replaced_original_gates=[a,b],candidate_codebook=candidate,solution=solution,
                compiled_carry=compile_solution(candidate,atlas,atoms,X,solution));break
        examined.append(dict(original_gates=[a,b],distinct_input_roots=len(axes),observed_input_patterns=len(observed),
            all_physical_affine_phase_function_dimension=len(basis),phase_functions_tested=tested,complete=complete))
        if winning is not None or not complete:break
    result=dict(format='cryptoqubo.actual-carry-gate-union-compression.v1',
        status='new_seven_output_carry_REQUIRES_complete_leaf'if winning is not None else'no_reduction_in_examined_five_input_unions',
        source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),examined=examined,
        six_input_unions_NOT_tested=True,parent_repaired_nonlocal_quadratics_NOT_excluded=True,
        public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,winning=winning,seconds=time.monotonic()-started)
    atomic_json(output,result);print(dict(status=result['status'],unions=len(examined),phases=sum(e['phase_functions_tested']for e in examined),seconds=result['seconds']),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--seconds',type=float,default=45);a=p.parse_args();run(a.source,a.output,seconds=a.seconds)
