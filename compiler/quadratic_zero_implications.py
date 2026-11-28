"""Decoder-independent implications among zeros of a nonnegative QUBO.

An exact identity sum(lambda_g F_g)+sum(mu_c F_c)=0 with lambda_g>0
implies Q(g)=0 for EVERY gap row g whenever Q is nonnegative on the cube
and all antecedent Q(c)=0. No radix labels or numeric LP status are used.
These are zero-closure implications, not a plane-free/Sidon restriction.
"""
import hashlib,json
from itertools import combinations
import numpy as np
from scripts.polish_streaming_fixed_leaf import features
from scripts.search_dyadic_sat_lp_any import verify_farkas_conflict


def rule_from_identity(F,proof):
    zeros=sorted(proof['zero_rows']);bounds=np.ones(len(F),dtype=np.int64);bounds[zeros]=0
    value=verify_farkas_conflict(F,bounds,F,proof)
    consequences=sorted(set(proof['gap_rows'])-set(zeros))
    if not consequences:raise ValueError('nontrivial zero implication required')
    clean={k:proof[k]for k in('zero_rows','zero_weights','gap_rows','gap_weights')}
    clean['strict_integer_contradiction']=value
    return dict(antecedent_zero_words=zeros,forced_zero_words=consequences,integer_identity=clean,
        valid_for_all_nonnegative_quadratics_on_this_literal_cube=True,
        arithmetic_labels_or_coefficient_bound_NOT_assumed=True)


def replay_rule(F,rule):
    if rule!=rule_from_identity(F,rule['integer_identity']):raise ValueError('quadratic zero implication changed')
    return True


def axis_cube_rules(variables,maximum=512):
    if not 3<=variables<=11 or not 0<=maximum<=10000:raise ValueError('bounded literal cube grammar required')
    _,F=features(range(1<<variables),variables);rules=[]
    for axes in combinations(range(variables),3):
        other=[i for i in range(variables)if i not in axes]
        for offset in range(1<<len(other)):
            base=sum(((offset>>j)&1)<<i for j,i in enumerate(other))
            halves=[[],[]]
            for local in range(8):
                word=base+sum(((local>>j)&1)<<i for j,i in enumerate(axes))
                halves[local.bit_count()%2].append(word)
            for phase in(0,1):
                if len(rules)>=maximum:return rules
                p=dict(zero_rows=sorted(halves[phase]),zero_weights=[-1]*4,
                    gap_rows=sorted(halves[1-phase]),gap_weights=[1]*4)
                rules.append(rule_from_identity(F,p))
    return rules


def rule_key(rule):
    return tuple(rule['antecedent_zero_words']),tuple(rule['forced_zero_words'])
