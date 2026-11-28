from itertools import product
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pytest

from compiler.two_bit_tangent_module import Mod4Basis,add4,neg4,planes
from scripts.probe_block2_joint_exchange import homomorphism,native,neg,plus
from compiler.mod4_sparse_support import SparseSupport


def test_exact_mod4_characters_are_additive_and_annihilate_all_free_generators():
    B=Mod4Basis();source=[planes(np.array(x)) for x in [(2,1,0,3),(0,0,2,0),(1,3,0,2)]]
    for q in source:B.insert(q)
    F=homomorphism(B,4)
    a,b=(planes(np.array(x)) for x in [(3,2,1,2),(2,2,3,1)])
    assert all(F(q)==0 for q in source)
    assert F(add4(a,b))==plus(F(a),F(b)) and F(neg4(a))==neg(F(a))


def test_fixed_support_optimizer_agrees_with_every_small_joint_weight_assignment():
    free=Mod4Basis();free.insert(planes(np.asarray((2,0,2))))
    A=np.asarray([(1,2,0),(0,0,1),(1,1,1),(0,1,2)],dtype=np.int64)
    table=SparseSupport(free,[planes(c) for c in A]); truth={}; kernel=set()
    for w in product(range(4),repeat=len(A)):
        for v in ((0,0,0),(2,0,2)):
            q=tuple((np.asarray(w)@A+np.asarray(v))%4)
            cost=sum(x!=0 for x in w);truth[q]=min(truth.get(q,100),cost)
            if q==(0,0,0):
                kernel.add(tuple(sum((x>>j&1)<<i for i,x in enumerate(w)) for j in (0,1)))
    calculated=table.kernel()
    assert len(calculated)==len(kernel) and set(calculated)==kernel
    for target in product(range(4),repeat=3):
        w,info=table.solve(planes(np.asarray(target)))
        assert info['complete']
        assert (None if w is None else sum(x!=0 for x in w))==truth.get(target)


@pytest.mark.skipif(shutil.which('g++') is None,reason='g++ required for native weighted control')
def test_native_weighted_patch_uses_carry_between_bitplanes(tmp_path):
    d=Path(__file__).resolve().parents[1]; exe=tmp_path/'block4_join.exe'
    subprocess.run(['g++','-std=c++17','-O3','-o',str(exe),str(d/'compiler'/'block4_patch_join.cpp')],check=True)
    # The four source contributions in three independent Z4 characters
    # add to (2,1,1), not (0,1,1) as a GF2 join would claim.
    hit,scope=native(exe,keys=[(1<<32)|2,4],seed=[1,1,2,4],seconds=5,width=4,saving=2,hits=20)
    assert (15,(0,1)) in hit and scope['complete']
