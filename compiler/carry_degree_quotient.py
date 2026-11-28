"""Exact degree-space diagnostic for affine integer-count carry lifts.

For an integer-affine count S, bit j of S is binom(S,2**j) mod2,
so it has Boolean degree at most2**j, even with signed integer weights.
Consequently any one two-output count root (count range0..7) contributes
only degree<=4 columns on the parent coordinates. A verified annihilator
outside that space excludes this count family, NOT arbitrary quadratic
relations or a different parent chart.
"""
from itertools import combinations
import time


def _reduce(value,basis):
    for pivot in sorted(basis,reverse=True):
        if value>>pivot&1:value^=basis[pivot]
    return value


def _insert(value,basis):
    while value:
        pivot=value.bit_length()-1
        if pivot not in basis:basis[pivot]=value;return True
        value^=basis[pivot]
    return False


def monomials(columns,rows,degree):
    for axes in combinations(range(len(columns)),degree):
        value=(1<<rows)-1
        for i in axes:value&=columns[i]
        yield axes,value


def profile(columns,target,rows,*,maximum_degree=4,seconds=25):
    if(not 1<=len(columns)<=48 or not 1<=rows<=16384 or maximum_degree not in(2,3,4)
            or not 0<seconds<=120 or type(target)is not int or target<0 or target>>rows
            or any(type(c)is not int or c<0 or c>>rows for c in columns)):
        raise ValueError('bounded exact complete-care degree profile required')
    started=time.monotonic();basis={};records=[]
    _insert((1<<rows)-1,basis)
    for column in columns:_insert(column,basis)
    if not _reduce(target,basis):
        return dict(status='carry_in_affine_parent_span',minimum_degree=1,ranks=[dict(degree=1,rank=len(basis))],
                    seconds=time.monotonic()-started)
    records.append(dict(degree=1,rank=len(basis)))
    tested=0
    for degree in range(2,maximum_degree+1):
        for _axes,column in monomials(columns,rows,degree):
            if tested%64==0 and time.monotonic()-started>=seconds:
                return dict(status='degree_profile_deadline_NOT_a_lower_bound',ranks=records,
                    tested_monomials=tested,seconds=time.monotonic()-started)
            _insert(column,basis);tested+=1
        remainder=_reduce(target,basis);records.append(dict(degree=degree,rank=len(basis)))
        if not remainder:
            return dict(status='carry_in_parent_degree_space',minimum_degree=degree,ranks=records,
                        tested_monomials=tested,seconds=time.monotonic()-started)
    # The bit at one nonpivot row of the canonical remainder induces an
    # exact annihilator. Solve its pivot bits in ascending order; each
    # echelon basis vector has only LOWER nonpivot coordinates.
    dual=1<<(remainder.bit_length()-1)
    for pivot in sorted(basis):
        if(basis[pivot]&dual).bit_count()&1:dual^=1<<pivot
    if not((target&dual).bit_count()&1):raise ValueError('degree obstruction does not separate the actual carry')
    verify_obstruction(columns,target,rows,maximum_degree,dual)
    return dict(status='exact_carry_outside_parent_degree_space',excluded_degree=maximum_degree,ranks=records,
        tested_monomials=tested,dual_row_mask_hex=hex(dual),dual_support_rows=dual.bit_count(),
        independent_annihilator_replay=True,seconds=time.monotonic()-started,
        scope='This fixed parent chart and affine-in-parent integer count cells ONLY;NOTglobalQUBOinfeasibility.')


def verify_obstruction(columns,target,rows,degree,dual):
    if(type(dual)is not int or dual<=0 or dual>>rows or not 1<=degree<=4
            or not 1<=len(columns)<=48 or not 1<=rows<=16384):
        raise ValueError('bounded exact annihilator required')
    if(((1<<rows)-1)&dual).bit_count()&1 or not(target&dual).bit_count()&1:
        raise ValueError('annihilator fails affine constant or target')
    count=1
    for d in range(1,degree+1):
        for _axes,column in monomials(columns,rows,d):
            if(column&dual).bit_count()&1:raise ValueError('annihilator fails an original monomial')
            count+=1
    return dict(independently_checked_original_monomials=count,target_pairing=1)
