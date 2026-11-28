"""Enumerate ALL integer-affine Boolean roots on a finite antipodal chart.

Every nonconstant integer root is centered:2c+sum(a)=1. Its Boolean truth
function,up to complement,is an odd-parity character of the original bits.
An exact invertible spin minor determines its only possible real affine lift.
The sum of squared interpolation residuals is a sparse Walsh polynomial.
One bounded-memory integer FWHT tests every odd character at once. Integer
division and full care replay recover the integer roots. This is exponential
in native width,NOT a uniform linear compiler or a polynomial-time algorithm.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,math,sys,time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.diagnose_quadratic_zero_face import modular_pivots
from scripts.polish_streaming_fixed_leaf import atomic_json


def walsh_in_place(array):
    if array.dtype!=np.int64 or len(array)&(len(array)-1):raise ValueError('integer power-of-two array required')
    step=1
    while step<len(array):
        block=array.reshape(-1,2*step);old=block[:,:step].copy()
        block[:,:step]+=block[:,step:]
        block[:,step:]=old-block[:,step:]
        step*=2
    return array


def residual_spectrum(words,width):
    from sympy import Matrix
    if not 2<=width<=25:raise ValueError('finite native width2..25 spectral guard')
    mask=(1<<width)-1;chosen_words=set(words)
    if any((w^mask) not in chosen_words for w in words):raise ValueError('antipodal care chart required')
    S=np.asarray([[2*(w>>i&1)-1 for i in range(width)] for w in words],dtype=np.int64)
    chosen=tuple(modular_pivots(S.T))
    if len(chosen)!=width:raise ValueError('full spin rank required;constant/affine identities need separate treatment')
    minor=S[list(chosen)];inverse=Matrix(minor.tolist()).inv();D=math.lcm(*(int(v.q) for v in inverse))
    C=np.asarray([[int(v*D) for v in inverse.row(i)] for i in range(width)],dtype=np.int64)
    if (max(abs(int(v)) for v in C.flat)*width>=2**40 or D>=2**32
            or not np.array_equal(C@minor,D*np.eye(width,dtype=np.int64))):raise ValueError('safe exact spin inverse failed')
    B=S@C;bound=len(words)*(D+max(sum(abs(int(v)) for v in row) for row in B))**2
    if bound>=2**55:raise ValueError('exact residual sum-of-squares height guard reached')
    gram=B.T@B;frequency={};lowmask=(1<<(width-1))-1
    def add(word,value):
        high=word>>(width-1)&1;index=(word&lowmask)^(lowmask if high else 0)
        frequency[index]=frequency.get(index,0)+(-value if high else value)
    add(0,len(words)*D*D+sum(int(gram[i,i]) for i in range(width)))
    for i,j in combinations(range(width),2):add(words[chosen[i]]^words[chosen[j]],2*int(gram[i,j]))
    for row,w in enumerate(words):
        for j in range(width):add(w^words[chosen[j]],-2*D*int(B[row,j]))
    if sum(abs(v) for v in frequency.values())>=2**55:raise ValueError('FWHT integer height guard reached')
    array=np.zeros(1<<(width-1),dtype=np.int64)
    for index,value in frequency.items():array[index]=value
    walsh_in_place(array)
    if int(array.min())<0:raise ValueError('sum-of-squares spectrum became negative')
    return array,S,chosen,C,D,dict(spin_minor_rows=chosen,inverse_integer_numerator=C.tolist(),inverse_denominator=D,
        residual_sum_of_squares_bound=bound,sparse_frequency_terms=len(frequency),
        parity_label_formula='v=t+((1 xor parity(t))<<(width-1));all odd coefficient-parity labels',
        integer_spectrum_entries=len(array))


def enumerate_roots(words,width):
    spectrum,S,chosen,C,D,proof=residual_spectrum(words,width);zeros=np.flatnonzero(spectrum==0)
    if len(zeros)>1000000:raise ValueError('finite one-million recovered-character guard reached')
    roots=set();noninteger=0
    for label in zeros:
        label=int(label);v=label|((1^(label.bit_count()&1))<<(width-1))
        character=np.asarray([1-2*((v&words[i]).bit_count()&1) for i in chosen],dtype=np.int64)
        numerator=C@character
        if np.any(numerator%D):noninteger+=1;continue
        row=tuple(map(int,numerator//D));constant=(1-sum(row))//2
        if 2*constant+sum(row)!=1:raise ValueError('integer root centering failed')
        full=np.asarray([1-2*((v&w).bit_count()&1) for w in words],dtype=np.int64)
        if not np.array_equal(S@np.asarray(row,dtype=np.int64),full):raise ValueError('spectral root failed full exact interpolation replay')
        form=(constant,row);other=(1-constant,tuple(-a for a in row));roots.add(min(form,other))
    proof.update(real_affine_Boolean_characters=len(zeros),noninteger_character_lifts=noninteger,
                 integer_root_classes_up_to_complement=len(roots),trivial_constants_omitted=True)
    return tuple(sorted(roots)),proof


def run(reference,output):
    started=time.monotonic();data=json.loads(reference.read_text());base=audited_active_core(data['shared_leaf'])
    roots,proof=enumerate_roots(tuple(base['selected']),base['width'])
    report=dict(format='cryptoqubo.complete-integer-affine-root-spectrum.v1',status='complete_exact_integer_affine_root_enumeration',
        reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),case={k:base[k] for k in ('modulus','width','left_offset','right_offset','left_weights','right_weights','selected')},
        root_functions=roots,root_count=len(roots),proof=proof,all_roots_full_care_replayed=True,
        completeness_scope='ALL nonconstant integer-affine Boolean functions on this fixed antipodal full-spin-rank care chart,up to complement',
        source_active_cube_audit=base['independent_active_cube_audit'],public_catalog_mutated=False,
        uniform_linear_compiler_proved=False,polynomial_time_algorithm_claimed=False,seconds=time.monotonic()-started)
    atomic_json(output,report);print(dict(status=report['status'],roots=len(roots),proof=proof,seconds=report['seconds']),flush=True);return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--reference',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args();run(a.reference,a.output)
