from pathlib import Path
import numpy as np
import pytest
from sat_qubo.modular_cache import load_modular_cache,DEFAULT_MODULAR_CACHE
from scripts.polish_streaming_fixed_leaf import side_residues,separate
from scripts.probe_streaming_lattice_recovery import integer_lattice_repair


def test_feasible_lattice_start_can_be_optimized_not_just_returned():
    gp=pytest.importorskip('gurobipy')
    try:
        env=gp.Env(empty=True);env.setParam('OutputFlag',0);env.start();env.dispose()
    except gp.GurobiError:pytest.skip('licensed native optimizer required')
    e=load_modular_cache(DEFAULT_MODULAR_CACHE)[3,1,False];unit=np.asarray(e[6],dtype=np.int64)
    L=side_residues(e[2],3);R=side_residues(e[3],3);n=e[0]+e[1]
    q,status=integer_lattice_repair(dict(modulus=3,left_basis=e[2],right_basis=e[3]),L,R,
        unit[None,:],2*unit,set(range(1<<n)),cap=2*max(map(abs,unit)),radius=2,
        timeout=3,threads=1,minimize_maximum=True)
    assert q is not None and max(map(abs,q[:-1]))==max(map(abs,unit[:-1]))
    bad,audit=separate(q,L,R,3,1,exact=True)
    assert not bad and audit['status']=='verified'
