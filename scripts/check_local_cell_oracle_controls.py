"""Check the actual local LP/recovery backend on known non-root cells."""
from pathlib import Path
from itertools import combinations
import argparse,json,sys
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.small_cut_facets import cut_to_quadratic
from scripts.local_boolean_cell_oracle import LocalBooleanCellOracle,verify_local_cell
from scripts.polish_streaming_fixed_leaf import atomic_json,features


def run(output):
    import gurobipy as gp
    data=json.loads((ROOT/'compiler/data/smapo_cut7_orbit_representatives.json').read_text());rep=data['representatives'][0]
    q=cut_to_quadratic(rep['coefficients'],rep['rhs'],7);_,F=features(range(64),6);E=F.astype(np.int64)@np.asarray(q,dtype=np.int64);results=[]
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for arity in(7,8):
            patterns=[w for w in range(1<<arity)if E[w&63]==0];mask=sum(1<<w for w in patterns);bad=next(w for w in range(64)if E[w]>0)
            oracle=LocalBooleanCellOracle(arity,env);cell=oracle.solve(mask,bad,seconds=5)
            if cell is None:raise ValueError('actual local feasibility/recovery backend missed a known non-root zero-lift')
            check=verify_local_cell(cell['coefficients'],oracle.F,patterns,bad)
            results.append(dict(arity=arity,teacher_patterns=len(patterns),integer_coefficients=cell['coefficients'],
                full_cube_check=check,solver_status_counts=dict(oracle.status_counts)))
    report=dict(status='both_actual_local_LP_and_integer_recovery_controls_verified',results=results)
    atomic_json(output,report);print(report,flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args();run(a.output)
