"""Affine native inverse decoders and arithmetic,not teacher-chart,labels."""
from itertools import product
import numpy as np


def rephase(leaf,old_phase,new_phase,inputs,h_axis):
    """An order-two decoder weight turns XOR rephasing into modular addition."""
    m=leaf['modulus'];changed=dict(leaf);difference=old_phase^new_phase
    if difference>>(inputs+1)or not 0<=h_axis<len(leaf['left_weights']):
        raise ValueError('phase must use only constant and original input axes')
    for side in('left','right'):
        weights=list(leaf[side+'_weights']);weight=weights[h_axis]
        if 2*weight%m:raise ValueError('XOR can be absorbed affinely only at order-two weights')
        changed[side+'_offset']=(leaf[side+'_offset']+weight*(difference&1))%m
        for j in range(inputs):weights[j]=(weights[j]+weight*(difference>>(j+1)&1))%m
        changed[side+'_weights']=weights
    return changed,difference


def valid_core_words(words,decoder,core_bits):
    """A native zero is allowed only if ALL free high assignments are valid."""
    m=decoder['modulus'];L=np.asarray(decoder['left_weights'],dtype=np.int64);R=np.asarray(decoder['right_weights'],dtype=np.int64)
    values=np.asarray(words)
    free=len(L)-core_bits
    if (not 1<=core_bits<=44 or L.shape!=R.shape or not 0<=free<=3 or type(m)is not int or not 2<=m<=1<<20
            or values.ndim!=1 or len(values)>65536 or np.any(values<0)or np.any(values>=1<<core_bits)):
        raise ValueError('bounded literal native words and linear residue decoder required')
    if len(values)and not np.issubdtype(values.dtype,np.integer):raise ValueError('literal integer core words required')
    bits=((values.astype(np.uint64)[:,None]>>np.arange(core_bits,dtype=np.uint64))&1).astype(np.int64)
    left=(decoder['left_offset']+bits@L[:core_bits])%m;right=(decoder['right_offset']+bits@R[:core_bits])%m
    valid=np.ones(len(bits),dtype=bool)
    for high in product((0,1),repeat=free):
        x=(left+sum(int(a)*v for a,v in zip(L[core_bits:],high)))%m
        y=(right+sum(int(a)*v for a,v in zip(R[core_bits:],high)))%m
        valid&=(x*y%m==decoder.get('target',1))
    return valid


def thresholds(words,decoder,core_bits):
    values=np.asarray(words)
    if values.ndim!=1 or len(values)<=65536:
        return (~valid_core_words(words,decoder,core_bits)).astype(np.int8)
    # Preserve the literal decoder's batch/memory guard without silently
    # dropping the tail of a larger finite constraint family.
    return np.concatenate([(~valid_core_words(values[start:start+65536],decoder,core_bits)).astype(np.int8)
                           for start in range(0,len(values),65536)])
