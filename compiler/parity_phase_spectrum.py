"""Exact small-support Fourier correlations for FREE dyadic output phases.

This ranks labelings,not radix candidates or QUBO feasibility. A phase is
an XOR of old physical coordinates and costs no new physical variable.
Large correlation is a heuristic cue;only complete replay proves a cell.
"""
from itertools import combinations


def rank(columns,target,rows,*,support_sizes=(2,3),limit=24):
    if (type(rows)is not int or not 1<=rows<=8192 or not 1<=len(columns)<=40
            or type(target)is not int or not 0<=target<1<<rows
            or any(type(c)is not int or not 0<=c<1<<rows for c in columns)
            or not support_sizes or any(type(k)is not int or not 1<=k<=4 for k in support_sizes)
            or not 1<=limit<=128):
        raise ValueError('bounded literal phase-spectrum input required')
    candidates=[];census={};full=(1<<rows)-1;seen=set()
    for k in support_sizes:
        count=0
        for indices in combinations(range(len(columns)),k):
            phase=0
            for i in indices:phase^=columns[i]
            labels=target^phase;numerator=rows-2*labels.bit_count();count+=1
            canonical=min(labels,labels^full)
            if canonical in seen:continue
            seen.add(canonical)
            candidates.append(dict(indices=list(indices),correlation_numerator=numerator,
                correlation_denominator=rows,absolute_numerator=abs(numerator),
                direct_affine_phase=abs(numerator)==rows))
        census[str(k)]=count
    candidates.sort(key=lambda r:(-r['absolute_numerator'],len(r['indices']),r['indices']))
    return dict(scanned=sum(census.values()),support_census=census,candidates=candidates[:limit],
                nonzero_correlations=sum(c['absolute_numerator']>0 for c in candidates),
                ranked_correlations_are_NOT_cell_feasibility=True)
