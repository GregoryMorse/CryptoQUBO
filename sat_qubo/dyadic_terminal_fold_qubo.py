"""A finite 4096 inverse chart with a collectively folded terminal state.

The cell has eight raw inputs, eleven existing majority outputs and F.
F=Maj(a,b,c)+D-Maj(a,b,D) is Boolean. Its decoder replaces two half-weight
states by one without changing any unit pair. A supplied cell polynomial
must be independently verified on its ENTIRE 20-bit cube before compilation.
No all-width recurrence or optimality is implied by this finite constructor.
"""
from __future__ import annotations

from functools import lru_cache
import itertools
import json
from pathlib import Path

import numpy as np

from .modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from .modular_qubo import (AffineModularMultiplicationProblem, ModularQuboEncoding,
                          qubo_energy)

CELL_FILE = Path(__file__).with_name('data') / 'qubo_dyadic_terminal_fold_cells.json'
LEFT = (2730,3276,3640,240,992,4032,3968,3840,3584,3072,2048,
        2496,384,256,1536,3072,3328,1024,2560,1024,2048,2048,2048)
RIGHT = tuple(1 << (i+1) for i in range(11))
PARENT_GATES = ((0,1,2),(0,1,3),(0,1,4),(0,1,5),(0,1,6),
                (0,2,3),(0,2,5),(1,2,4),(3,4,8),(0,1,7),(0,2,6))


def folded_bits(raw):
    """Independent scalar evaluation in local numbering, not solver rows."""
    states=[]
    for nodes in PARENT_GATES:
        signals=(*raw[:8],*states)
        states.append(int(sum(signals[i] for i in nodes)>=2))
    a,b,c=raw[0],raw[3],raw[5];d=states[8]
    f=int(a+b+c>=2)+d-int(a+b+d>=2)
    if f not in (0,1):raise AssertionError('non-Boolean folded state')
    return (*raw[:8],*states,f)


@lru_cache(maxsize=4)
def verify_cell(coefficients):
    """Sparse exact oracle, independent of dense LP feature generation."""
    if (len(coefficients)!=211 or any(type(v) is not int for v in coefficients)
            or max(map(abs,coefficients),default=0)>10000):
        raise ValueError('finite integer 20-bit cell coefficients required')
    c,linear,pairs=_zero_auxiliary_terms(coefficients,20)
    linear=[(i,v) for i,v in enumerate(linear) if v]
    pairs=[(i,j,v) for (i,j),v in pairs.items() if v]
    expected={sum(bit<<i for i,bit in enumerate(folded_bits(
        tuple((word>>j)&1 for j in range(8))))) for word in range(256)}
    actual=[];gap=None
    for start in range(0,1<<20,16384):
        words=np.arange(start,min(start+16384,1<<20),dtype=np.uint64)
        bits=[((words>>i)&1).astype(np.int64) for i in range(20)]
        energy=np.full(len(words),c,dtype=np.int64)
        for i,v in linear:energy+=v*bits[i]
        for i,j,v in pairs:energy+=v*bits[i]*bits[j]
        valid=np.isin(words,np.asarray(sorted(expected),dtype=np.uint64))
        if np.any(energy[valid]) or np.any(energy[~valid]<1):
            raise ValueError('complete integer cell oracle failed')
        actual.extend(map(int,words[energy==0]))
        invalid=int(energy[~valid].min());gap=invalid if gap is None else min(gap,invalid)
    if set(actual)!=expected:raise ValueError('cell zero chart changed')
    return dict(assignments=1<<20,zero_words=tuple(actual),invalid_gap=gap,
                sparse_integer_oracle=True,complete_feature_matrix_allocated=False)


def global_coefficients(cell):
    """Embed the cell and eleven copy equalities coefficientwise."""
    c,local_linear,local_pairs=_zero_auxiliary_terms(cell,20)
    nodes=(*range(8),*range(11,23));linear=[0]*34;pairs={}
    for i in range(11):
        linear[i]+=1;linear[23+i]+=1;pairs[i,23+i]=-2
    for i,v in enumerate(local_linear):linear[nodes[i]]+=v
    for (i,j),v in local_pairs.items():
        edge=tuple(sorted((nodes[i],nodes[j])));pairs[edge]=pairs.get(edge,0)+v
    return tuple(_zero_auxiliary_vector(c,linear,pairs))


def compile_affine(cell=None,target=1):
    """Solver-free AFTER a finite cell is certified; always revalidate it."""
    if cell is None:
        payload=json.loads(CELL_FILE.read_text(encoding='utf-8'))
        cell=tuple(payload['entries'][0]['coefficients'])
    cell=tuple(cell);verify_cell(cell)
    target%=4096
    if target%2!=1:raise ValueError('the finite inverse chart needs an odd target')
    problem=AffineModularMultiplicationProblem(4096,target,1,LEFT,target,
        tuple(target*w%4096 for w in RIGHT),_coverage_proved=True)
    q=global_coefficients(cell);witnesses=[]
    for word in range(2048):
        raw=tuple((word>>i)&1 for i in range(11));local=folded_bits(raw)
        bits=(*raw,*local[8:],*raw)
        semantic=problem.residues(bits)
        if qubo_energy(q,bits)!=0 or semantic[0]*semantic[1]%4096!=target:
            raise AssertionError('complete inverse chart or cell composition failed')
        witnesses.append((semantic,bits,()))
    if {s for s,_,_ in witnesses}!={(a,target*pow(a,-1,4096)%4096) for a in range(1,4096,2)}:
        raise AssertionError('not every unit pair has a zero witness')
    return problem,ModularQuboEncoding(n=34,nsubs=0,coefficients=q,
        message='finite20-bit collectively folded4096 cell plus eleven copy equalities',
        zero_witnesses=tuple(witnesses))


def compile_zero_offset(cell=None,target=1):
    """Two radix ports, not auxiliaries: E_new=E_old+1-A*B."""
    from .modular_qubo import ExistentialModularMultiplicationProblem
    old,encoding=compile_affine(cell,target)
    left=(1,*old.left_basis);right=(target%4096,*old.right_basis)
    # Twelve valuation-distinct weights already cover every residue; the
    # remaining state weights cannot reduce coverage. Enumerate that subcube.
    for basis in ((1,*LEFT[:11]),right):
        covered={sum(w*((word>>i)&1) for i,w in enumerate(basis))%4096 for word in range(4096)}
        if covered!=set(range(4096)):raise AssertionError('full-residue wrapper interface failed')
    record=dict(left_basis=old.left_basis,right_basis=old.right_basis,coefficients=encoding.coefficients)
    # Use the existing exact four-restriction audit without its dense-cube
    # source verifier. The independently verified20-bit cell plus COPYs is
    # the complete34-bit source proof.
    from scripts.wrap_affine_unit_leaf import wrapped_coefficients
    q=wrapped_coefficients(record)
    problem=ExistentialModularMultiplicationProblem(4096,target,left,right)
    witnesses=[]
    for semantic,bits,_ in encoding.zero_witnesses:
        wrapped=(1,*bits[:23],1,*bits[23:])
        if qubo_energy(q,wrapped)!=0 or problem.residues(wrapped)!=semantic:
            raise AssertionError('affine wrapper changed a semantic zero')
        witnesses.append((semantic,wrapped,()))
    return problem,ModularQuboEncoding(n=36,nsubs=0,coefficients=q,
        message='finite verified folded4096 cell with exact1-A*B full-residue wrapper',
        zero_witnesses=tuple(witnesses))
