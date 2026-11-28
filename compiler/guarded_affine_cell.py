"""Compose small QUBO cells on integer affine readouts without new states."""

import numpy as np

from compiler.affine_qubo_elimination import _add_form,_add_product,_energy,_expanded,_vector
from sat_qubo.modular_cache import _zero_auxiliary_terms


def literal(port):
    return 0,{port:1}


def negate(form):
    return 1-form[0],{i:-v for i,v in form[1].items()}


def add_forms(*summands):
    off=0; w={}
    for coefficient,(a,weights) in summands:
        off+=coefficient*a
        for i,v in weights.items():
            w[i]=w.get(i,0)+coefficient*v
    return off,{i:v for i,v in w.items() if v}


def half_affine(form):
    off,w=form
    if off%2 or any(v%2 for v in w.values()):
        raise ValueError('this cell readout does not have an integral affine half')
    return off//2,{i:v//2 for i,v in w.items()}


def balanced_bits(sign,value,signed_square):
    """Two NAE raw bits, with c-b=value and signed sample square known."""
    total=add_forms((1,signed_square),(2,negate(literal(sign))))
    return (half_affine(add_forms((1,total),(-1,value))),
            half_affine(add_forms((1,total),(1,value))))


def sparse_affine_cell(technologies,guards):
    """Exact nonnegative composition on a bounded local cube.

    Each guard is already a parent constraint and is separately kept in
    the circuit. Their joint zero domain must make the substituted cell
    valid. Local padding therefore preserves all zero words there and
    cannot introduce zero words when a parent constraint fails.
    """
    ports=sorted({i for _,forms in technologies for _,w in forms for i in w}
                 |{i for _,aliases in guards for i,_,_ in aliases})
    n=len(ports)
    if not 1<=n<=18 or not guards:
        raise ValueError('explicit bounded local guard cube required')
    pos={i:j for j,i in enumerate(ports)}

    def express(atoms):
        Q=_expanded(n)
        for q,forms in atoms:
            c,lin,pair=_zero_auxiliary_terms(q,len(forms)); Q[0]+=c
            dense=[]
            for a,w in forms:
                z=[a]+[0]*n
                for i,v in w.items(): z[1+pos[i]]=v
                dense.append(z)
            for v,z in zip(lin,dense):
                _add_form(Q,z,v)
            for (i,j),v in pair.items():
                _add_product(Q,dense[i],dense[j],v)
        return _vector(Q)

    target=np.asarray(express(technologies),dtype=np.int64)
    guard_q=np.asarray([express([(q,tuple((b,{i:s}) for i,b,s in al))]) for q,al in guards],dtype=np.int64)
    if sum(map(abs,map(int,target)))+sum(map(abs,map(int,guard_q.flat)))>=1<<44:
        raise ValueError('unsafe finite coefficient window')
    energy=np.empty(1<<n,dtype=np.int64); values=np.empty((len(guards),1<<n),dtype=np.int64)
    axes=np.arange(n,dtype=np.int64)
    for start in range(0,1<<n,4096):
        sl=slice(start,min(start+4096,1<<n))
        bits=(np.arange(sl.start,sl.stop,dtype=np.int64)[:,None]>>axes)&1
        energy[sl]=_energy(target,bits)
        values[:,sl]=[_energy(q,bits) for q in guard_q]
    total=values.sum(axis=0)
    if np.any(values<0) or np.any((total==0)&(energy<0)):
        raise ValueError('guards do not imply nonnegativity of the substituted technology')
    pad=total>0
    bound=max(0,int(np.max((-energy[pad]+total[pad]-1)//total[pad],initial=0)))
    if bound*sum(map(abs,map(int,guard_q.flat)))+sum(map(abs,map(int,target)))>=1<<60:
        raise ValueError('exact affine guard exceeds integer evaluation envelope')
    best=None
    def score(v):
        return int(np.max(np.abs(v),initial=0)),int(np.count_nonzero(v)),int(np.abs(v).sum())
    # Solver-free coordinate trimming: all intermediate points are rechecked
    # on the exact same local cube, and no optimality is claimed.
    for order in (list(range(len(guards))),list(reversed(range(len(guards)))),
                  sorted(range(len(guards)),key=lambda i:-int(np.abs(guard_q[i]).sum()))):
        weights=np.full(len(guards),bound,dtype=np.int64)
        effective=energy+bound*total
        for i in order:
            hv=values[i]; mask=hv>0
            effective-=weights[i]*hv
            weights[i]=max(0,int(np.max((-effective[mask]+hv[mask]-1)//hv[mask],initial=0)))
            effective+=weights[i]*hv
        if np.any(effective<0) or np.any(effective[~pad]!=energy[~pad]):
            raise AssertionError('local guard replay failed')
        q=target+weights@guard_q
        candidate=score(q),tuple(map(int,weights)),tuple(map(int,q))
        if best is None or candidate<best:
            best=candidate
    return best[2],tuple((i,0,1) for i in ports),dict(local_rows=1<<n,uniform_bound=bound,
                   chosen_multipliers=best[1],pre_guard_negative_words=int(np.count_nonzero(energy<0)))
