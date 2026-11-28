"""Exact compact729 lift geometry for a VERIFIED243 relation zero chart.

The parent coefficients/decoder are explicit data; no global primitive is
overwritten and no row-index cuts can leak between different parent charts.
All existing states and new correction outputs are genuine affine radix ports.
"""
from __future__ import annotations

from collections import defaultdict
from functools import lru_cache
import hashlib
import itertools
import json

import numpy as np

from sat_qubo.modular_qubo import _assemble_coefficients
from scripts.compile_ternary243_merged_leaf import compile_leaf,verify_full_cell


@lru_cache(maxsize=2)
def cube_geometry(n):
    if n not in (16,17):
        raise ValueError('bounded two/three-port compact lift cube required')
    words=np.arange(1<<n,dtype=np.int64)
    bits=(words[:,None]>>np.arange(n))&1
    matrix=np.column_stack((bits,*[bits[:,i]*bits[:,j] for i,j in itertools.combinations(range(n),2)],np.ones(len(bits),dtype=np.int64)))
    return bits,matrix


class ParentChartLift:
    def __init__(self,parent_coefficients,parent_decoder,outputs=2):
        if outputs not in (2,3):
            raise ValueError('compact two/three-port correction budget required')
        self.outputs=outputs;self.parent_q=tuple(parent_coefficients);self.parent_decoder=tuple(parent_decoder)
        audit,_valid=verify_full_cell(self.parent_q,self.parent_decoder)
        self.parent=compile_leaf(self.parent_q,self.parent_decoder)
        signature=dict(decoder=self.parent_decoder,raw_zero_words=audit['raw_zero_words'])
        self.parent_chart_id=hashlib.sha256(json.dumps(signature,sort_keys=True).encode()).hexdigest()[:24]
        rows=[]
        for word in audit['raw_zero_words']:
            old=tuple(word>>i&1 for i in range(12))
            for h,i in itertools.product((0,1),repeat=2):
                rows.append((*old[:7],h,i,*old[7:]))
        self.inputs=np.asarray(rows,dtype=np.int64)
        x=self.parent['left_offset']+self.inputs[:,:9]@np.asarray(self.parent['left_basis'])
        y=self.parent['right_offset']+self.inputs@np.asarray(self.parent['right_basis'])
        if np.any((x*y-1)%243) or np.any(x%3!=y%3):
            raise AssertionError('parent chart arithmetic is not canonical unit multiplication')
        self.target=(-(1-2*self.inputs[:,0])*((x*y-1)//243))%3
        self.features=np.column_stack((np.ones(len(rows),dtype=np.int64),self.inputs))
        grouped=defaultdict(list)
        for index,residue in enumerate(x%243):
            grouped[int(residue)].append(index)
        self.groups=[grouped[k] for k in sorted(grouped)]
        if len(self.groups)!=162:
            raise AssertionError('parent must cover every243 unit')
        codes=np.arange(1<<outputs,dtype=np.int64)
        fresh=(codes[:,None]>>np.arange(outputs))&1
        self.bits=np.column_stack((np.repeat(self.inputs,len(codes),axis=0),np.tile(fresh,(len(rows),1))))
        n=14+outputs
        self.matrix=np.column_stack((self.bits,*[self.bits[:,i]*self.bits[:,j] for i,j in itertools.combinations(range(n),2)],np.ones(len(self.bits),dtype=np.int64)))
        linear=[0]*n;nodes=(*range(7),*range(9,14))
        for node,value in zip(nodes,self.parent_q[:12]):
            linear[node]=value
        pairs={pair:value for pair,value in zip(itertools.combinations(nodes,2),self.parent_q[12:-1])}
        self.prefix_q=tuple(_assemble_coefficients(n,0,linear,pairs,self.parent_q[-1]))
        if np.any(self.matrix@np.asarray(self.prefix_q)):
            raise AssertionError('conditional chart is not exactly the parent zero set')

    def decoder_table(self,labels):
        if len(labels)!=15 or any(type(v) is not int or not 0<=v<3 for v in labels):
            raise ValueError('fifteen GF3 affine labels required')
        stride=1<<self.outputs
        valid=(np.repeat(self.features@np.asarray(labels)-self.target,stride)+self.bits[:,14:].sum(axis=1))%3==0
        groups=[[stride*i+code for i in group for code in range(stride) if valid[stride*i+code]] for group in self.groups]
        return self.bits,self.matrix,valid,groups

    def child_radices(self,labels):
        self.decoder_table(labels)
        left=(*self.parent['left_basis'],243,243)
        right=[*self.parent['right_basis'][:9],486,486,*self.parent['right_basis'][9:],*[243]*self.outputs]
        nodes=(*range(9),*range(11,16))
        for node,label in zip(nodes,labels[1:]):
            right[node]=(right[node]+243*label)%729
        lo=(self.parent['left_offset']-243)%729
        ro=(self.parent['right_offset']+243+243*labels[0])%729
        if any(not 0<weight<729 for weight in (*left,*right)):
            raise AssertionError('an exposed state became a hidden zero-weight auxiliary')
        return lo,tuple(left),ro,tuple(right)

    def verify_and_extend(self,q,labels):
        _bits,matrix,valid,groups=self.decoder_table(labels)
        if len(q)!=matrix.shape[1] or any(type(v) is not int for v in q) or max(map(abs,q))>10**6:
            return None
        energy=matrix@np.asarray(q,dtype=np.int64)
        if np.any(energy<0) or np.any(energy[~valid]<1) or any(not group or np.min(energy[group])!=0 for group in groups):
            return None
        bits,full=cube_geometry(14+self.outputs)
        prefix=full@np.asarray(self.prefix_q,dtype=np.int64)
        words=bits[:,:14]@(1<<np.arange(14))
        lookup=np.full(1<<14,-1,dtype=np.int64)
        lookup[self.inputs@(1<<np.arange(14))]=self.target
        target=lookup[words]
        if np.any(prefix<0) or np.any((prefix==0)!=(target>=0)):
            raise AssertionError('complete parent-prefix energy/zero lookup mismatch')
        extra=full@np.asarray(q,dtype=np.int64);outside=prefix>0
        penalty=max(1,int(((1-extra[outside]+prefix[outside]-1)//prefix[outside]).max()))
        assembled=tuple(map(int,np.asarray(q)+penalty*np.asarray(self.prefix_q)))
        if max(map(abs,assembled))>10**10:
            raise AssertionError('finite integer extension guard')
        combined=full@np.asarray(assembled,dtype=np.int64)
        decoded=labels[0]+bits[:,:14]@np.asarray(labels[1:])+bits[:,14:].sum(axis=1)
        fullvalid=(target>=0)&((decoded-target)%3==0)
        if np.any(combined<0) or np.any(combined[~fullvalid]<1):
            raise AssertionError('entire729 correction cube failed exact separation')
        zeros=np.flatnonzero(combined==0)
        residues=(self.parent['left_offset']+bits[zeros,:9]@np.asarray(self.parent['left_basis']))%243
        if len(set(map(int,residues)))!=162:
            raise AssertionError('child correction omits a semantic unit group')
        return dict(status='sat',parent_chart_id=self.parent_chart_id,
            variables=14+self.outputs,raw_input_variables=9,reused_parent_ports=5,
            new_exposed_ports=self.outputs,hidden_auxiliaries=0,
            coefficients=assembled,conditional_coefficients=q,prefix_penalty_weight=penalty,
            decoder_coefficients=tuple(labels)+(1,)*self.outputs,decoder_modulus=3,
            max_abs_coefficient=max(map(abs,assembled)),nonzero_coefficients=sum(v!=0 for v in assembled),
            candidate_affine729_variables=27+self.outputs,
            parent_coefficients=self.parent_q,parent_decoder=self.parent_decoder,
            verification=dict(assignments=1<<(14+self.outputs),raw_zero_words=zeros.tolist(),
                semantic_parent_unit_groups=162,minimum_invalid_energy=int(combined[~fullvalid].min()),
                exact_integer_cube_verified=True),uniform_linear_recurrence_proved=False)

    def technology(self):
        return (0,)*15,self.decoder_table,self.verify_and_extend,3,1,27+self.outputs
