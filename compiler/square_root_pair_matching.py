"""A sound Hall obstruction for aux-free prime-square witnesses.

When a nonzero square has ONE output representation, its two roots must
choose two input words. Different square values cannot choose input pairs
with the same coordinatewise sum:the four-zero quadratic rectangle trade
would force invalid zeros. Hall failure in this pair-signature graph is
therefore an actual necessary-QUBO obstruction,not global Sidonness.
"""
from math import isqrt


def pair_matching(p,left,right):
    if p<3 or any(p%d==0 for d in range(2,isqrt(p)+1)):raise ValueError('odd prime required')
    if set(left)!=set(range(p)):raise ValueError('complete input residue cover required')
    X={r:[i for i,v in enumerate(left)if v==r]for r in range(p)}
    Y={r:[i for i,v in enumerate(right)if v==r]for r in{a*a%p for a in range(p)}}
    if any(not v for v in Y.values()):raise ValueError('complete quadratic residue output cover required')
    graph={};witness={};roots={}
    for a in range(1,(p+1)//2):
        square=a*a%p
        if len(Y[square])!=1:continue
        roots[square]=(a,p-a);edges={}
        for u in X[a]:
            for v in X[p-a]:edges.setdefault((u&v,u^v),(u,v))
        graph[square]=list(edges);witness[square]=edges
    matched={};assigned={}
    def augment(square,seen):
        for edge in graph[square]:
            if edge in seen:continue
            seen.add(edge)
            if edge not in matched or augment(matched[edge],seen):matched[edge]=square;assigned[square]=edge;return True
        return False
    for square in sorted(graph,key=lambda q:(len(graph[q]),q)):
        if augment(square,set()):continue
        L={square};R=set();todo=[square]
        while todo:
            at=todo.pop()
            for edge in graph[at]:
                if edge in R:continue
                R.add(edge)
                if edge in matched and matched[edge]not in L:L.add(matched[edge]);todo.append(matched[edge])
        neighbors={e for q in L for e in graph[q]}
        if len(neighbors)>=len(L):raise ValueError('matching failure did not yield a Hall certificate')
        return dict(status='exact_pair_sum_Hall_obstruction',unique_output_square_classes=len(graph),
            Hall_square_values=sorted(L),Hall_pair_signatures=[list(e)for e in sorted(neighbors)],
            Hall_left_count=len(L),Hall_neighbor_count=len(neighbors),
            proof='Pigeonhole gives two chosen antipodal input pairs of equal coordinatewise sum at distinct uniquely represented outputs;exact quadratic rectangle trade forces an invalid zero.')
    chosen=[]
    for square,edge in assigned.items():
        u,v=witness[square][edge];a,b=roots[square]
        chosen.append(dict(square=square,root_values=[a,b],input_words=[u,v],output_word=Y[square][0],pair_signature=list(edge)))
    return dict(status='pair_sum_matching_necessary_test_passed_NOT_QUBO_feasibility',unique_output_square_classes=len(graph),
        pair_signature_edges=sum(map(len,graph.values())),distinct_pair_signatures=len({e for edges in graph.values()for e in edges}),matched_pairs=chosen)
