"""Exact CUT6 V-to-H worker; run with python -S and isolated wheel directory."""
from pathlib import Path
from itertools import combinations,product
from math import gcd
import argparse,json,sys,time


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--dependency-path',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    root=Path(__file__).resolve().parents[1];deps=a.dependency_path.resolve();output=a.output.resolve()
    if not deps.is_relative_to(root/'research_results')or not output.is_relative_to(root/'research_results')or output.exists():
        raise ValueError('fresh task-owned dependency and proof destinations required')
    sys.path.insert(0,str(deps));import ppl,gmpy2,cysignals
    for module in(ppl,gmpy2,cysignals):
        if not Path(module.__file__).resolve().is_relative_to(deps):raise ValueError('polyhedral dependency leaked from shared environment')
    started=time.monotonic();edges=list(combinations(range(6),2));system=ppl.Generator_System()
    for word in range(32):
        system.insert(ppl.point(ppl.Linear_Expression([((word<<1)>>i&1)^((word<<1)>>j&1)for i,j in edges],0)))
    poly=ppl.C_Polyhedron(system);inequalities=[]
    for row in poly.minimized_constraints():
        if row.is_equality():raise ValueError('unexpected cut hull equation')
        values=[int(row.inhomogeneous_term()),*map(int,row.coefficients())];divisor=gcd(*values)
        inequalities.append([v//divisor for v in values])
    if len(inequalities)!=368:raise ValueError('unexpected exact CUT6 facet count')
    from importlib.metadata import version
    receipt=dict(status='exact_rational_CUT6_hull_enumerated',vertices=32,dimension=15,facets=len(inequalities),
        inequalities=sorted(inequalities),seconds=time.monotonic()-started,
        packages={name:version(name)for name in('pplpy','gmpy2','cysignals')},
        shared_site_packages_disabled=bool(sys.flags.no_site),all_dependencies_loaded_from_task_directory=True,
        floating_point_hull_used=False)
    output.parent.mkdir(parents=True,exist_ok=True);temporary=output.with_suffix('.tmp')
    temporary.write_text(json.dumps(receipt,indent=2)+'\n');temporary.replace(output)
    print('ISOLATED_EXACT_CUT6_HULL',len(inequalities),receipt['seconds'],receipt['packages'],flush=True)


if __name__=='__main__':main()
