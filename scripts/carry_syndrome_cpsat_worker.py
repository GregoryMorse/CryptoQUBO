"""Dependency-isolated native-XOR worker;never imports the research package.

The parent builds and independently audits the exact syndrome. This worker
only selects indices. Separate processes prevent the solver's newer NumPy
from being mixed with the host SciPy binary ABI.
"""
from pathlib import Path
import argparse,json,sys,time


def isolated_package_paths(paths,modules):
    """Keep stdlib/extensions,but exclude ALL host third-party packages."""
    return [str(modules.resolve()),*(p for p in paths
        if not {'site-packages','dist-packages'}.intersection(Path(p).parts))]


def run(modules,source,output):
    sys.path[:]=isolated_package_paths(sys.path,modules)
    import ortools,numpy
    from ortools.sat.python import cp_model
    data=json.loads(source.read_text());A=data['A'];b=data['b'];maximum=data['maximum']
    n=data['columns'];hint=data.get('hint');seconds=data['seconds']
    if (not 0<len(A)<=512 or len(A)!=len(b)or not 0<n<=4000 or not 1<=maximum<=6
            or not 0<seconds<=120 or any(len(row)!=n for row in A)
            or any(type(v)is not int or v not in(0,1)for row in A for v in row)
            or any(type(v)is not int or v not in(0,1)for v in b)):
        raise ValueError('bounded literal syndrome matrix required')
    model=cp_model.CpModel();x=[model.new_bool_var(f'g{i}')for i in range(n)]
    for row,rhs in zip(A,b):
        literals=[x[i]for i,v in enumerate(row)if v]
        if not rhs:literals.append(True)
        model.add_bool_xor(literals)
    model.add(sum(x)<=maximum);model.minimize(sum(x))
    if hint is not None:
        if (len(set(hint))!=len(hint)or len(hint)>maximum or any(type(i)is not int or not 0<=i<n for i in hint)
                or any(sum(row[i]for i in hint)%2!=rhs for row,rhs in zip(A,b))):
            raise ValueError('known hint failed exact parity audit')
        for i,v in enumerate(x):model.add_hint(v,int(i in hint))
    engine=cp_model.CpSolver();engine.parameters.max_time_in_seconds=seconds
    engine.parameters.num_search_workers=1;engine.parameters.random_seed=data['seed']
    engine.parameters.max_memory_in_mb=1200;engine.parameters.stop_after_first_solution=True
    if hint is not None:engine.parameters.cp_model_presolve=False
    started=time.monotonic();status=engine.solve(model);chosen=None
    if status in(cp_model.OPTIMAL,cp_model.FEASIBLE):chosen=[i for i,v in enumerate(x)if engine.value(v)]
    if chosen is not None and (len(chosen)>maximum or any(sum(row[i]for i in chosen)%2!=rhs for row,rhs in zip(A,b))):
        raise ValueError('solver assignment failed exact integer syndrome audit')
    report=dict(format='cryptoqubo.isolated-cpsat-syndrome.v1',solver='cpsat',numeric_status=int(status),
        status_name=engine.status_name(status),selected_indices=chosen,runtime=time.monotonic()-started,
        package_version=ortools.__version__,numpy_version=numpy.__version__,
        presolve_disabled_for_verified_complete_hint=hint is not None,
        isolated_from_research_numpy_scipy_process=True,external_infeasibility_certificate=False)
    temporary=output.with_suffix(output.suffix+'.tmp');temporary.write_text(json.dumps(report,indent=2)+'\n')
    temporary.replace(output)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('modules','source','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.modules,a.source,a.output)
