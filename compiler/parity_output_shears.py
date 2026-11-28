"""Invertible parity-preserving changes of Boolean output coordinates."""
from itertools import combinations


def two_target_shear(code,control,targets,width):
    targets=tuple(targets)
    if(type(code)is not int or not 0<=code<1<<width or len(targets)!=2 or len(set((control,*targets)))!=3
            or any(type(i)is not int or not 0<=i<width for i in(control,*targets))):
        raise ValueError('bounded output code and three distinct literal axes required')
    return code^((sum(1<<i for i in targets))if code>>control&1 else 0)


def all_two_target_shears(width,preferred_control=None):
    if type(width)is not int or not 3<=width<=8:raise ValueError('bounded3..8output alphabet required')
    controls=list(range(width))
    if preferred_control is not None:
        if preferred_control not in controls:raise ValueError('actual preferred control required')
        controls.remove(preferred_control);controls.insert(0,preferred_control)
    return tuple((c,targets)for c in controls for targets in combinations((i for i in range(width)if i!=c),2))


def input_controlled_swap(code,control_bit,targets,width):
    targets=tuple(targets)
    if(type(code)is not int or not 0<=code<1<<width or type(control_bit)is not int or control_bit not in(0,1)
            or len(targets)!=2 or len(set(targets))!=2 or any(type(i)is not int or not 0<=i<width for i in targets)):
        raise ValueError('bounded output code,Boolean input control and two distinct outputs required')
    a,b=targets
    return code^((1<<a)|(1<<b))if control_bit and ((code>>a^code>>b)&1)else code
