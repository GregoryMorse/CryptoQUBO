"""Strip output-root primitives from full native zero relations and cells."""
from pathlib import Path
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.partial_root_cover import extract_output_partial_roots
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(kernel,checkpoint,cells,output):
    started=time.monotonic();bank=json.loads(kernel.read_text());source=json.loads(checkpoint.read_text());discovered=json.loads(cells.read_text())
    if output.exists()or source['kernel_sha256']!=hashlib.sha256(kernel.read_bytes()).hexdigest()or discovered['checkpoint_sha256']!=hashlib.sha256(checkpoint.read_bytes()).hexdigest():
        raise ValueError('fresh source-bound root extraction required')
    n=source['core_variables'];words=source['complete_good_zero_words'];bits=[[w>>i&1 for i in range(n)]for w in words]
    inputs=[row[:-1]for row in bits];targets=[row[-1]for row in bits];seen=set();roots=[]
    proposals=[('mined_cell',i,row['native_coefficients'])for i,row in enumerate(discovered['cells'])]
    proposals.extend(('basis_row',i,row)for i,row in enumerate(bank['basis']))
    for kind,index,q in proposals:
        for root in extract_output_partial_roots(q,inputs,targets):
            form=root['form']
            if form in seen:continue
            seen.add(form);roots.append(dict(source_kind=kind,source_index=index,**root))
    union=sorted(set(i for root in roots for i in root['covered_rows']))
    if 18 in union:raise ValueError('new primitive conflicts with the independently proved fixed-chart root-cover obstruction')
    result=dict(format='cryptoqubo.native-output-root-stripping.v1',status='exact_partial_native_roots_extracted_NOT_full_leaf',
                kernel_sha256=hashlib.sha256(kernel.read_bytes()).hexdigest(),checkpoint_sha256=hashlib.sha256(checkpoint.read_bytes()).hexdigest(),
                mined_cells_sha256=hashlib.sha256(cells.read_bytes()).hexdigest(),roots=roots,covered_rows=union,remaining_rows=[i for i in range(len(bits))if i not in union],
                good_rows=len(bits),wrong_row18_still_uncovered=True,public_modular_catalog_mutated=False,uniform_linear_compiler_proved=False,
                seconds=time.monotonic()-started)
    atomic_json(output,result);print(result['status'],'roots',len(roots),'covered',len(union),'scores',[(r['coefficient_max'],r['native_active_variables'],len(r['covered_rows']))for r in roots],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('kernel','checkpoint','cells','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.kernel,a.checkpoint,a.cells,a.output)
