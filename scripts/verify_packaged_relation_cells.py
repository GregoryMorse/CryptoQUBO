"""Check the installed-path finite relation catalogue without a solver."""
from pathlib import Path
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.finite_relation_cells import FiniteRelationCellCatalog
from scripts.polish_streaming_fixed_leaf import atomic_json


def run(output):
    started=time.monotonic();catalog=FiniteRelationCellCatalog();counts=[len(catalog.cells(n)[0])for n in range(1,7)]
    data=json.loads((ROOT/'compiler/data/six_coordinate_relation_cells.json').read_text());examples=[]
    for entry in data['entries']:
        if entry['family']not in(6,8):continue
        mask=sum(1<<w for w in entry['zero_patterns']);before=time.monotonic();result=catalog.synthesize(mask,6);elapsed=time.monotonic()-before
        if result['status']!='verified'or result['maxQ']!=1 or result['coefficients']!=tuple(entry['coefficients']):raise ValueError('known non-root maxQ1relation failed solver-free compilation')
        examples.append(dict(family=entry['family'],seconds=elapsed,result=result))
    report=dict(status='verified_packaged_solver_free_relation_cell_catalog',facet_counts_by_arity=counts,
        examples=examples,cache_sha256=hashlib.sha256((ROOT/'compiler/data/six_coordinate_facets.npz').read_bytes()).hexdigest(),
        no_Gurobi_or_SAT_solver_used=True,seconds=time.monotonic()-started)
    atomic_json(output,report);print(report,flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.output)
