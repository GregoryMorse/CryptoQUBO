from itertools import product

import numpy as np
import pytest

from sat_qubo.shared_crt import (
    _PortedArithmeticBuilder, _fold_common_decoder, _subtract_binding_row,
    carry_save_shared_crt_witness,
)
from sat_qubo.shared_crt_joint import JointCatalogCompiler


def test_triangular_binding_preserves_offsets_and_zero_relation():
    modulus=9
    # A folded factor port may reappear in either row (or twice in one).
    row=(('q','s','s'),(5,(2,1,-3)),(4,(1,0,6)))
    anchor=(('p','s'),(-2,(7,4)),(3,(8,-3,1)))

    def difference(row, values, code):
        wires,(c,w),(b,v)=row
        return (c+sum(values[i]*x for i,x in zip(wires,w,strict=True))
                -b-sum(a*x for a,x in zip(code,v,strict=True)))%modulus

    for multiplier in range(1,modulus):
        mixed=_subtract_binding_row(modulus,row,anchor,multiplier)
        for p,q,s,*z in product((0,1),repeat=6):
            vals=dict(p=p,q=q,s=s)
            a=difference(anchor,vals,z); b=difference(row,vals,z)
            c=difference(mixed,vals,z)
            assert c==(b-multiplier*a)%modulus
            assert (a==b==0)==(a==c==0)


@pytest.mark.parametrize(('side','multiplier'),[('left',5),('right',2),('left',3)])
def test_triangular_binding_replays_factor_witness(side,multiplier):
    p,q,m=3,5,13
    compiler=JointCatalogCompiler(p*q,p.bit_length(),q.bit_length(),coefficient_cap=64)
    block,meta=compiler.build_block((m,),witnesses=True,decoder_row_mixes=((m,side,multiplier),))
    assert meta['leaves'][0]['decoder_row_mix']==(side,multiplier)
    assert block.energy(carry_save_shared_crt_witness(meta,p,q))==0


@pytest.mark.parametrize('sign',[1,-1])
def test_bounded_common_remainder_preserves_both_decoders_on_every_zero(sign):
    m,target=27,5*sign
    circuit=_PortedArithmeticBuilder()
    code=tuple(circuit.builder.auxiliary('bit') for _ in range(4))
    w=(9,18,18,9)
    base={'left':(7,w),'right':(11,tuple(target*a%m for a in w))}
    ports,decoders=_fold_common_decoder(circuit,code,base,m,target,64,divisor=9,use_remainder=True)
    bqm=circuit.builder.bqm()
    n=len(bqm.variables)
    assert n<=18  # a certified modest full-cube check, not a solver
    words=np.arange(1<<n,dtype=np.uint32)
    bits=((words[:,None]>>np.arange(n,dtype=np.uint32))&1).astype(np.int8)
    e=bqm.energies((bits,list(bqm.variables)))
    assert e.min()==0
    z=bits[e==0]; indices={v:i for i,v in enumerate(bqm.variables)}
    inputs=z[:,[indices[v] for v in code]]
    outputs=z[:,[indices[v] for v in ports]]
    assert len(np.unique(inputs,axis=0))==1<<len(code)
    for side in base:
        c,w=base[side]; a,v=decoders[side]
        assert np.all((c+inputs@w-a-outputs@v)%m==0)
