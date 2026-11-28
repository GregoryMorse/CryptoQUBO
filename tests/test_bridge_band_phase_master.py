from itertools import product
import numpy as np
from pysat.solvers import Solver
from compiler.bridge_band_phase_master import build


def test_phase_master_covers_exactly_all_affine_phases_and_three_plus_selectors():
    B=np.asarray([[w>>j&1 for j in range(3)]for w in range(8)],dtype=np.int64)
    A=np.column_stack((np.ones(8,dtype=np.int64),B))
    h=(B.sum(axis=1)>=2).astype(np.int64)
    old=np.column_stack((h,h,h))  # Repeated synthetic control,NOTcatalogdata.
    master=build(A,old,np.arange(8)^7)
    with Solver(name='m22',bootstrap_with=master['clauses'])as solver:
        for bits in product((0,1),repeat=7):
            beta=np.asarray(bits)
            truth=master['matrix']@beta%2
            expected=sum(bits[4:])>=3 and np.all(truth==truth[np.arange(8)^7])
            assumptions=[(j+1)*(1 if value else-1)for j,value in enumerate(bits)]
            assumptions += [label*(1 if value else-1)for label,value in zip(master['labels'],truth)]
            assert solver.solve(assumptions=assumptions)==bool(expected)
