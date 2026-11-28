"""Solver-free eight-port mux/product/full-counter technology cell.

Inputs d,e,f,g,h; exposed outputs D,S,C.  The exact zero set is
 D=d*e and S+2*C=h+g+D+(1-d)*f.
The sum is always in0..3 because the two selected products are exclusive.
When D is already needed elsewhere this eliminates a separate mux-output
coordinate. It is NOT by itself a compact modular inverse construction.
"""
from __future__ import annotations
from functools import lru_cache
from .zero_auxiliary_relation_qubo import ZeroAuxiliaryRelationQubo

CELL_ID='mux_counter_with_exposed_selected_product'
PORTS=('d','e','f','g','h','D','S','C')
# Constant,8linear terms,then lexicographic pairs. Certified on all256words.
COEFFICIENTS=(0,0,0,1,3,3,6,1,6,1,-1,-2,-2,-4,2,4,
    0,0,0,-2,0,0,2,2,2,-2,-4,4,4,-4,-8,4,-4,-8,-4,-8,8)


def mux_counter_output_words():
    result=[]
    for raw in range(32):
        d,e,f,g,h=((raw>>j)&1 for j in range(5))
        product=d*e;count=h+g+product+(1-d)*f
        result.append(product+2*(count%2)+4*(count//2))
    return tuple(result)


@lru_cache(maxsize=1)
def compile_mux_counter_cell():
    """Return the complete verified cell without an LP, ILP or search."""
    result=ZeroAuxiliaryRelationQubo('sat',5,3,mux_counter_output_words(),COEFFICIENTS,
        8,29,106,1,None,0,'verified eight-port cell; finite solver-reported lexicographic optimum')
    if not result.verify():raise AssertionError('cached mux-counter certificate failed')
    return result


def cell_metadata():
    return dict(id=CELL_ID,ports=list(PORTS),hidden_auxiliaries=0,
        relation='D=d*e; S+2*C=h+g+D+(1-d)*f',
        integer_cube_assignments_verified=256,
        provenance='round235: full-cube LP then integer maxQ,nnz,L1 polish',
        reuse_condition='D is exposed; savings versus a mux-output cascade depend on reusing this product')
