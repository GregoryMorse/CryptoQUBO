"""Exact compact coordinates and row-sparsification for a finite carry code."""


def compact_coordinates(columns,target):
    basis=[];pivots={};encoded=[]
    def reduce(value):
        mask=0
        for p in sorted(pivots,reverse=True):
            row,j=pivots[p]
            if value>>p&1:value^=row;mask^=1<<j
        return value,mask
    for column in columns:
        rem,mask=reduce(column)
        if rem:
            j=len(basis);basis.append(rem);pivots[rem.bit_length()-1]=(rem,j);mask^=1<<j
        encoded.append(mask)
    rem,t=reduce(target)
    if rem:raise ValueError('target is outside the complete candidate span')
    for column,mask in zip((*columns,target),(*encoded,t)):
        rebuilt=0
        for j,row in enumerate(basis):
            if mask>>j&1:rebuilt^=row
        if rebuilt!=column:raise ValueError('exact compressed-column reconstruction failed')
    return basis,encoded,t


def sparse_checks(columns,target,rank,*,passes=4):
    rows=[sum(1<<j for j,column in enumerate(columns)if column>>i&1)for i in range(rank)]
    rhs=[target>>i&1 for i in range(rank)];original=tuple(rows);original_rhs=tuple(rhs);operations=[]
    before=sum(row.bit_count()for row in rows)
    for _ in range(passes):
        changed=False
        for i in range(rank):
            weight=rows[i].bit_count()
            for j in range(rank):
                if i==j:continue
                candidate=rows[i]^rows[j];newweight=candidate.bit_count()
                if newweight<weight:
                    if not candidate:raise ValueError('candidate code checks unexpectedly lost rank')
                    rows[i]=candidate;rhs[i]^=rhs[j];weight=newweight;operations.append((i,j));changed=True
        if not changed:break
    replay=list(original);replay_rhs=list(original_rhs)
    for i,j in operations:replay[i]^=replay[j];replay_rhs[i]^=replay_rhs[j]
    if replay!=rows or replay_rhs!=rhs:raise ValueError('row-sparsification equivalence failed exact replay')
    return rows,rhs,dict(rank=rank,nonzeros_before=before,nonzeros_after=sum(row.bit_count()for row in rows),
        elementary_row_operations=operations,exact_equivalence_replayed=True)
