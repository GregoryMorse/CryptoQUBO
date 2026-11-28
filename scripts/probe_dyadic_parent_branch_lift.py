#!/usr/bin/env python3
"""Branch equivalent parent charts BEFORE taking the next dyadic lift.

GF2 quotient equivalence at a parent modulus is not equivalence of the next
carry. Retain actual input-phase representatives of each two-cell parent
rewrite, recover its decoder exactly, and search its next carry independently.
All emitted modular identities are checked on every unit. A finite branch
result is not a uniform linear-family theorem or a QUBO certificate by itself.
"""
from __future__ import annotations
import argparse
import itertools
from pathlib import Path
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.probe_majority_quotient_rewrite import gf2_basis,reduce_column
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.majority_radix_qubo import direct_power_two_majority_dag_qubo_r11_auxfree

KEPT=(*range(14),15,16,17)


def cells(columns,full,phases=False):
    seen=set()
    for size in (2,3):
        for inputs in itertools.combinations(range(len(columns)),size):
            for phase in range(1<<size if phases else 1):
                values=[columns[i]^(full if phase>>j&1 else 0) for j,i in enumerate(inputs)]
                column=values[0]&values[1] if size==2 else (
                    (values[0]&values[1])|(values[0]&values[2])|(values[1]&values[2]))
                output_phase=column&1
                if output_phase:
                    column^=full
                if column in seen:continue
                seen.add(column)
                yield dict(kind='and' if size==2 else 'majority',inputs=inputs,
                    input_phases=tuple((phase>>j)&1 for j in range(size)),
                    output_phase=output_phase,column=column)


def parent_family():
    problem,source=direct_power_two_majority_dag_qubo_r11_auxfree()
    rows=[word for _semantic,word,_aux in source.zero_witnesses]
    full=(1<<1024)-1
    columns=[sum(row[i]<<j for j,row in enumerate(rows)) for i in range(19)]
    kept=[columns[i] for i in KEPT];pivots=gf2_basis([*kept,full])
    target=columns[14]^columns[18]; residual,_=reduce_column(target,pivots)
    dictionary={}
    for cell in cells(kept,full,phases=True):
        key,_=reduce_column(cell['column'],pivots)
        if key:dictionary.setdefault(key,[]).append(cell)
    branches=[];seen=set()
    for key,group in dictionary.items():
        partner=residual^key
        if partner not in dictionary or key>partner:continue
        for first in group:
            for second in dictionary[partner]:
                ids=tuple(sorted((first['column'],second['column'])))
                if ids in seen:continue
                seen.add(ids)
                remainder,mask=reduce_column(target^first['column']^second['column'],pivots)
                if remainder:raise AssertionError('parent pair residue is nonzero')
                weights=tuple((problem.left_basis[i]+1024*((mask>>j)&1))%2048 for j,i in enumerate(KEPT))+(1024,1024)
                offset=(1+1024*((mask>>len(KEPT))&1))%2048
                branch_columns=[*kept,first['column'],second['column']]
                # Actual integer evaluation retains phase-induced carries;
                # a quotient class alone would silently discard them.
                carry=[]
                for word in range(1024):
                    represented=offset+sum(w*((column>>word)&1) for w,column in zip(weights,branch_columns))
                    if represented%2048!=pow(1+2*word,-1,2048):
                        raise AssertionError('branched2048 decoder failed')
                    difference=pow(1+2*word,-1,4096)-represented
                    if difference%2048:raise AssertionError('lift error not a highbit')
                    carry.append((difference//2048)%2)
                branches.append(dict(left_basis=weights,left_offset=offset,
                    parent_cells=[first,second],columns=branch_columns,
                    carry_column=sum(bit<<i for i,bit in enumerate(carry))))
    return branches,rows


def search_carry(columns,target,full):
    pivots=gf2_basis([*columns,full]);remainder,_=reduce_column(target,pivots)
    dictionary={}
    for cell in cells(columns,full):
        key,_=reduce_column(cell['column'],pivots)
        if key:dictionary.setdefault(key,cell)
    winner=() if remainder==0 else None
    if winner is None and remainder in dictionary:winner=(dictionary[remainder],)
    keys=list(dictionary)
    if winner is None:
        for key in keys:
            if remainder^key in dictionary:
                winner=(dictionary[key],dictionary[remainder^key]);break
    if winner is None:
        for index,first in enumerate(keys):
            for second in keys[index+1:]:
                third=remainder^first^second
                if third in dictionary:
                    winner=(dictionary[first],dictionary[second],dictionary[third]);break
            if winner:break
    return winner,pivots,len(dictionary)


def probe(index,count,seconds):
    started=time.monotonic();branches,_rows=parent_family()
    full=(1<<1024)-1
    report=dict(format='cryptoqubo.dyadic-parent-branch-lift.v1',source_modulus=2048,
        target_modulus=4096,total_parent_branches=len(branches),shard_index=index,
        shard_count=count,tested_parent_branches=0,status='no_lift_in_tested_branch_subset',
        maximum_added_cells=3,physical_auxiliaries_added=0,
        actual_phase_representatives_retained=True,uniform_recurrence_proved=False,
        scope='all enumerated two-terminal-cell parent replacements, then up to3 AND/majority cells over that actual parent')
    for number,branch in enumerate(branches):
        if number%count!=index:continue
        if time.monotonic()-started>seconds:
            report['status']='unknown_time_limit';break
        winner,pivots,candidate_count=search_carry(branch['columns'],branch['carry_column'],full)
        report['tested_parent_branches']+=1
        if winner is None:continue
        target=branch['carry_column']
        for cell in winner:target^=cell['column']
        remaining,mask=reduce_column(target,pivots)
        if remaining:raise AssertionError('lift rewrite has a nonzero residue')
        weights=tuple((w+2048*((mask>>i)&1))%4096 for i,w in enumerate(branch['left_basis']))
        offset=(branch['left_offset']+2048*((mask>>len(weights))&1))%4096
        # New raw high bit is inserted at coordinate10; shift state indices.
        mapping=tuple(i if i<10 else i+1 for i in range(19))
        left=(*weights[:10],2048,*weights[10:],*(2048 for _cell in winner))
        program_columns=[*branch['columns'],*(cell['column'] for cell in winner)]
        zeros=[];semantics=set()
        for word in range(2048):
            low=word%1024; high=word//1024
            old=tuple((column>>low)&1 for column in program_columns)
            left_word=(*old[:10],high,*old[10:])
            raw=tuple((word>>i)&1 for i in range(11))
            x=(offset+sum(w*b for w,b in zip(left,left_word)))%4096
            y=1+2*word
            if x*y%4096!=1:raise AssertionError('branched lift failed a unit input')
            semantics.add((x,y));bits=(*left_word,*raw)
            zeros.append(sum(b<<i for i,b in enumerate(bits)))
        if semantics!={(a,pow(a,-1,4096)) for a in range(1,4096,2)}:
            raise AssertionError('lift lost a semantic pair')
        def export(cell):return {k:v for k,v in cell.items() if k!='column'}
        report.update(status='exact_decoder_lift',modulus=4096,target=1,left_basis=left,
            right_basis=tuple(1<<(i+1) for i in range(11)),left_offset=offset,right_offset=1,
            new_affine_variables=len(left)+11,selected_words=zeros,
            parent_branch_index=number,parent_coordinate_mapping=mapping,
            parent_replacement_cells=[export(cell) for cell in branch['parent_cells']],
            lifted_new_cells=[export(cell) for cell in winner],parent_kept_source_coordinates=KEPT,
            all_unit_semantics_verified=True,coefficient_polynomial_constructed=False,
            lift_candidate_quotient_classes=candidate_count)
        break
    report['seconds']=time.monotonic()-started
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--shard-index',type=int,default=0)
    parser.add_argument('--shard-count',type=int,default=4)
    parser.add_argument('--seconds',type=float,default=45)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if not 0<=args.shard_index<args.shard_count or not 0<args.seconds<=120:
        parser.error('bounded shard and time budget required')
    atomic_json(args.output,probe(args.shard_index,args.shard_count,args.seconds))


if __name__=='__main__':main()
