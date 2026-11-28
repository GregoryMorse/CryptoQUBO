"""Compile a guarded exact 75-bit experiment from an eight-state joint packet."""

import argparse
from collections import defaultdict
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))

from compiler.ternary_carry_layer import scan_private_carry_windows
from compiler.ternary_shifted_series import _program, normal_form, signed_trit_product_states
from sat_qubo.ternary_unit_chart import _scalar_quadratic
from sat_qubo.modular_cache import _zero_auxiliary_terms, _zero_auxiliary_vector
from sat_qubo.shared_inverse_leaf import complement_shared_leaf, metrics, restrict_coefficients
from scripts.fit_ternary_native_packet import prepare, replay
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.probe_joint_ternary_sum_guides import WINDOW, borrowed_ports
from compiler.ternary_carry_layer import local_states


def lift_complement(q,d):
    """Sign=1 gives q(x); sign=0 gives q(1-x), degree stays two."""
    c,h,edges=_zero_auxiliary_terms(q,d)
    inc=[0]*d
    for (i,j),v in edges.items():
        inc[i]+=v;inc[j]+=v
    neg=c+sum(h)+sum(edges.values())
    linear=[c-neg,*[-x-y for x,y in zip(h,inc,strict=True)]]
    couples={(i+1,j+1):v for (i,j),v in edges.items()}
    couples.update({(0,i+1):2*h[i]+inc[i] for i in range(d)})
    return _zero_auxiliary_vector(neg,linear,couples)


def repair_padding(d,linear,edges,live_inputs,guard_sets,trits):
    """Charge at most the exact flip bound of a local repair to its guard."""
    inc=[[] for _ in range(d)]
    for (i,j),w in edges.items():
        inc[i].append(w);inc[j].append(w)
    flip={v:max(abs(linear[k]+sum(min(0,w) for w in inc[k])),
                abs(linear[k]+sum(max(0,w) for w in inc[k])))
          for k,v in enumerate(live_inputs) if v}
    prices=[0]*len(guard_sets)
    for i in sum(WINDOW,()):
        raw=trits[i]
        charge=max(flip[v] for v in raw)
        charge+=sum(flip[v] for j,k,ports in borrowed_ports() if i in (j,k)
                    for v in ports if v is not None)
        prices[guard_sets.index({0,*raw})]+=charge
    for _,_,(h,k,C,g) in borrowed_ports():
        for targets in ((h,k),(C,),(g,)):
            t=set(v for v in targets if v is not None)
            if not t:
                continue
            matches=[i for i,s in enumerate(guard_sets) if t<=s]
            if len(matches)!=1:
                raise ValueError('could not uniquely charge a known pair-state repair')
            prices[matches[0]]+=sum(flip[v] for v in t)
    return prices


def worst_repair_increase(linear, edges, before, after):
    """Exact maximum increase over the untouched, unassigned bits."""
    if set(before)!=set(after):
        raise ValueError('repair endpoints must fix the same coordinates')
    flipped={i:after[i]-before[i] for i in before if after[i]!=before[i]}
    value=sum(linear[i]*v for i,v in flipped.items())
    outside=defaultdict(int)
    for (i,j),w in edges.items():
        if i not in flipped and j not in flipped:
            continue
        if i in before and j in before:
            value+=w*(after[i]*after[j]-before[i]*before[j])
        else:
            k,f=(i,j) if i not in before else (j,i)
            outside[k]+=w*flipped[f]
    return value+sum(max(0,slope) for slope in outside.values())


def context_padding(linear, edges, live_inputs, atoms, trits, *, window=WINDOW, borrowed=None,
                    ordered=False):
    """Repair raw trits first, then whole borrowed atom output groups.

    Step prices cover positive energy change with every outside bit free.
    If both raw parents were already valid, a wrong output pays through
    its own atom; otherwise charge the correction to a repaired raw trit.
    """
    borrowed=borrowed_ports() if borrowed is None else borrowed
    locate={v:i for i,v in enumerate(live_inputs)}
    sets=[{i for i,_,_ in a} for _,a in atoms]
    for poly,ports in atoms:
        n=len(ports)
        if n>8:
            raise ValueError('context guard must be a native local atom')
        values=[_scalar_quadratic(poly,n,w) for w in range(1<<n)]
        if min(values)<0 or values!=values[::-1]:
            raise ValueError('guard does not support the complementary repair')
    price=[0]*len(atoms)
    debt=defaultdict(int)
    ordered_data=None
    if ordered:
        from scripts.probe_joint_ternary_sum_guides import care_samples

        X,*_=care_samples(True)
        if X.shape[1]+1!=len(live_inputs):
            raise ValueError('repair trace is not the signed packet input chart')
        X=np.c_[np.ones(len(X),dtype=np.int64),X]
        J=np.zeros((len(linear),len(linear)),dtype=np.int64)
        for (i,j),w in edges.items():
            J[i,j]=J[j,i]=w
        ordered_data=X,J
    groups=[]
    for i,j,ports in borrowed:
        h,k,C,g=ports
        raw=(*trits[i],*trits[j])
        for out in ((h,k),(C,),(g,)):
            if out==(None,):
                continue
            owners=[b for b,a in enumerate(sets) if set(out)<=a]
            if len(owners)!=1:
                raise ValueError('non-unique borrowed output atom')
            ix=owners[0]
            poly,aliases=atoms[ix]
            if ordered_data is not None:
                groups.append((i,j,out,ix,poly,aliases))
                continue
            worst=0
            for x,carry in local_states():
                b,_,_,e=x[:4]
                wanted=x[4:] if out==(h,k) else (carry,) if out==(C,) else (int(b>=e),)
                fixed={0:1,**dict(zip(raw,x[:4],strict=True))}
                good=fixed|dict(zip(out,wanted,strict=True))
                def atom_energy(row):
                    word=sum((z+s*row[v])<<p for p,(v,z,s) in enumerate(aliases))
                    return _scalar_quadratic(poly,len(aliases),word)
                if atom_energy(good):
                    raise ValueError('repair does not land on a borrowed-atom zero')
                for word in product((0,1),repeat=len(out)):
                    if word==wanted:
                        continue
                    bad=fixed|dict(zip(out,word,strict=True))
                    penalty=atom_energy(bad)
                    if penalty<=0:
                        raise ValueError('borrowed atom did not flag an invalid local state')
                    inc=max(0,worst_repair_increase(linear,edges,
                                  {locate[v]:x for v,x in bad.items()},
                                  {locate[v]:x for v,x in good.items()}))
                    price[ix]=max(price[ix],(inc+penalty-1)//penalty)
                    worst=max(worst,inc)
            debt[i]+=worst;debt[j]+=worst
    if ordered_data is not None:
        X,J=ordered_data
        raw_known=list(range(1+2*len(set(sum(window,())))))

        def quote(group,known):
            i,j,out,ix,poly,aliases=group
            slots=[locate[v] for v in out]
            unk=sorted(set(range(len(linear)))-set(known)-set(slots))
            goal=X[:,slots]
            atom_index=np.asarray([locate[v] for v,_,_ in aliases])
            atom0=np.asarray([b for _,b,_ in aliases]);atom_sign=np.asarray([s for _,_,s in aliases])
            atom_output=[k for k,(v,_,_) in enumerate(aliases) if v in out]
            table=np.asarray([_scalar_quadratic(poly,len(aliases),w) for w in range(1<<len(aliases))])
            code=1<<np.arange(len(aliases))
            if np.any(table[(atom0+X[:,atom_index]*atom_sign)@code]):
                raise ValueError('stored repair trace missed a native atom zero')
            fields=np.asarray(linear,dtype=np.int64)[slots]+X[:,known]@J[np.ix_(known,slots)]
            strongest=worst=0
            for word in product((0,1),repeat=len(slots)):
                u=np.asarray(word,dtype=np.int64)
                changed=np.any(u!=goal,axis=1)
                if not np.any(changed):
                    continue
                diff=goal-u
                crossing=diff@J[np.ix_(slots,unk)]
                gain=(diff*fields).sum(axis=1)+np.maximum(crossing,0).sum(axis=1)
                if len(slots)==2:
                    gain+=J[slots[0],slots[1]]*(goal[:,0]*goal[:,1]-u[0]*u[1])
                raw=X[:,atom_index].copy()
                for k in atom_output:
                    raw[:,k]=u[slots.index(int(atom_index[k]))]
                cost=table[(atom0+raw*atom_sign)@code][changed]
                if np.any(cost<1):
                    raise ValueError('witnessed wrong output lacked a native guard cost')
                demand=np.maximum(gain[changed],0)
                strongest=max(strongest,int(np.max((demand+cost-1)//cost)))
                worst=max(worst,int(np.max(demand)))
            return strongest,worst

        # Reordering changes only which already repaired variables may be
        # treated as known. There is no use of a conditional promise on the
        # uncorrected suffix. Try two deterministic orders and keep the
        # smaller total certified charge.
        plans=[]
        for order in (groups,groups[::-1]):
            known=raw_known.copy();p=price.copy();d=defaultdict(int)
            for group in order:
                i,j,out,ix,*_=group
                p[ix],worst=quote(group,known)
                d[i]+=worst;d[j]+=worst
                known.extend(locate[v] for v in out)
            plans.append((sum(p)+sum(d.values()),p,d))
        _,price,debt=min(plans,key=lambda row:row[0])
    for i in sum(window,()):
        b,c=trits[i]
        before={0:1,locate[b]:1,locate[c]:1}
        bounds=[max(0,worst_repair_increase(linear,edges,before,before|{locate[v]:0}))
                for v in (b,c)]
        which=sets.index({0,b,c})
        poly,aliases=atoms[which]
        word=sum((base+sign)<<k for k,(_,base,sign) in enumerate(aliases))
        if _scalar_quadratic(poly,len(aliases),word)!=1:
            raise ValueError('invalid trit repair does not have exactly one host unit')
        price[which]=min(bounds)+debt[i]
    return price


def full_zero_coverage(leaf, host, trits, records, old_live, seed, *, r=11,
                       window=WINDOW, trace=(), transfer_guides=None, observer=None, gauge_word=0):
    """Independently check one constructed zero per unit across both signs."""
    m=leaf['modulus']
    c,h,q=_zero_auxiliary_terms(leaf['coefficients'],leaf['variables'])
    if abs(c)+sum(map(abs,h))+sum(map(abs,q.values()))>=1<<60:
        raise ValueError('global zero replay would risk machine integer overflow')
    raw=np.array(((1,0),(0,0),(0,1)),dtype=np.int64)
    S=local_states()
    rawguide=np.array([(*bits[4:],C,int(1+bits[0]+1-bits[3]>=2)) for bits,C in S],dtype=np.int64)
    if trace and any(item[0]!='affine_product' for item in trace):
        raise ValueError('unregistered extra trace in transfer host')
    table=np.full((32,3),-1,dtype=np.int64)
    if trace:
        for w in range(32):
            sign,ba,ca,da,ea=(w>>k&1 for k in range(5))
            if len({sign,ba,ca})>1 and len({sign,1-da,ea})>1:
                table[w]=signed_trit_product_states((sign,ba,ca,da,ea))
    old_l=np.asarray(host['left_weights']);old_r=np.asarray(host['right_weights'])
    leaf_l=np.asarray(leaf['left_weights']);leaf_r=np.asarray(leaf['right_weights'])
    gauge=np.asarray([gauge_word>>k&1 for k in range(leaf['variables'])],dtype=np.int64)
    seen=set()
    count=0
    for start in range(0,3**(r-1),2048):
        offset=np.arange(start,min(start+2048,3**(r-1)),dtype=np.int64)
        t=(offset[:,None]//3**np.arange(r-1))%3
        parent=np.ones((len(t),host['variables']),dtype=np.int64)
        for i,(b,d) in trits.items():
            parent[:,[b,d]]=raw[t[:,i-1]]
        for (i,j),states in records.items():
            index=3*t[:,i-1]+t[:,j-1]
            for k,port in enumerate(states):
                if port is not None:
                    parent[:,port]=rawguide[index,k]
        index=np.zeros(len(t),dtype=np.int64)
        for i,j in window:
            index=9*index+3*t[:,i-1]+t[:,j-1]
        packet=(seed[index,None]>>np.arange(8))&1
        if transfer_guides is not None and not np.array_equal(parent[:,transfer_guides],packet[:,:5]):
            raise ValueError('host did not expose the same guide word')
        for sign,a,P in ((1,parent,packet),(0,1-parent,1-packet)):
            for _,*forms,h0,k0,C in trace:
                v=[off+sum(w*a[:,i] for i,w in weights.items()) for off,weights in forms]
                if any(np.any((b<0)|(b>1)) for b in v):
                    raise ValueError('host affine lift failed its truth domain')
                qword=sign+2*v[0]+4*v[1]+8*(1-v[2])+16*v[3]
                if np.any(table[qword,0]<0):
                    raise ValueError('host affine lift produced an invalid signed trit')
                a[:,h0]=table[qword,0];a[:,k0]=table[qword,1]
                if C is not None:
                    a[:,C]=table[qword,2]
            b=np.c_[a[:,old_live],P if transfer_guides is None else P[:,5:]]
            if gauge_word:
                b^=gauge
            energy=b@np.asarray(h)+c
            for (i,j),weight in q.items():
                if weight:
                    energy+=weight*b[:,i]*b[:,j]
            left=(b@leaf_l+leaf['left_offset'])%m
            right=(b@leaf_r+leaf['right_offset'])%m
            before_l=(a@old_l+host['left_offset'])%m
            before_r=(a@old_r+host['right_offset'])%m
            bad=np.flatnonzero((energy!=0)|((left*right)%m!=1)|(left!=before_l)|(right!=before_r))
            if len(bad):
                z=int(bad[0])
                raise ValueError(f'coverage failed at sign {sign}, ternary word {int(offset[z])}: '
                                 f'energy {energy[z]}, residue {left[z]},{right[z]}, '
                                 f'prior {before_l[z]},{before_r[z]}')
            count+=len(a)
            seen.update(map(int,left))
            if observer is not None:
                observer(b)
    if len(seen)!=2*3**(r-1):
        raise ValueError('unit coverage shortfall')
    return dict(emitted_zero_words=count,covered_unit_pairs=len(seen),
                both_affine_decoders_replayed=True)


def select_packet(exact,source):
    choices=[r for r in exact['records'] if r['status']=='exact_positive_on_promised_core_words']
    if not choices:
        raise ValueError('no integer-replayed local packet')
    qrow=min(choices,key=lambda p:p['integer_maxQ']/p['unit_gap_numerator'])
    profile=next(p for p in source['removed_profiles'] if p['removed']==qrow['removed'])
    rows=[r for r in profile['records'] if r['offset']==qrow['offset'] and r['status']=='relaxed_survivors'
          and r['weights']==qrow.get('codec',r['weights'])]
    if len(rows)!=1:
        raise ValueError('local certificate does not identify exactly one residue code')
    row=rows[0]
    X,O,seed,invalid=prepare(profile,row)
    q=qrow['coefficients']
    if not replay(X,O,seed,invalid,q,qrow['unit_gap_numerator']):
        raise ValueError('local integer packet replay failed')
    return qrow,profile,row,X,O,seed,invalid


def assemble(exact,source,*, guard_strategy='derivative'):
    qrow,profile,row,X,O,seed,invalid=select_packet(exact,source)
    q=qrow['coefficients']
    # Ground the window using the actual pre-existing independent pair cells.
    host,atoms,trits,records,promised=_program(11,3)
    pure=scan_private_carry_windows((11,))['runs'][0]['pure_products']
    p=3**9;m=3**11
    for side in ('left','right'):
        if not any(tuple(u[:2] for u in t['window'])==WINDOW
                   and all(x==[p,0,0,0] for x in t['pair_polynomials']) for t in pure[side]):
            raise ValueError('host decoders no longer share the pure product window')
    kill=tuple(v for ij in WINDOW for v in records[ij][:3])
    if any(v is None for v in kill) or any(records[ij][3] is not None for ij in WINDOW):
        raise ValueError('unexpected host pair states')
    old_live=tuple(i for i in range(host['variables']) if i not in kill)
    lookup={a:b for b,a in enumerate(old_live)}
    raw=tuple(v for ij in WINDOW for i in ij for v in trits[i])
    borrow=tuple(v for _,_,ports in borrowed_ports() for v in ports if v is not None)
    live_inputs=(0,*raw,*borrow)
    if len(live_inputs)!=X.shape[1]+1 or set(live_inputs)&set(kill):
        raise ValueError('wrong promised input layout')
    hidden=tuple(range(len(old_live),len(old_live)+8))
    width=len(old_live)+8
    dropped,guard,keep=[],[],[]
    for poly,ports in atoms:
        ids={i for i,_,_ in ports}
        if ids&set(kill):
            dropped.append((poly,ports))
            continue
        relocated=tuple((lookup[i],b,c) for i,b,c in ports)
        keep.append(restrict_coefficients(poly,relocated,width))
        if ids<=set(live_inputs):
            guard.append(keep[-1])
    if len(dropped)!=6:
        raise ValueError('not three host core/carry pairs')
    # Every borrowed pair core (and any carry) and every raw-trit NAE must
    # appear among the selected promises. These are the only inputs of q.
    guard_atoms=[(poly,ports) for poly,ports in atoms if {i for i,_,_ in ports}<=set(live_inputs)]
    old_guard=[{i for i,_,_ in ports} for _,ports in guard_atoms]
    if any(not any({0,*trits[i]}==g for g in old_guard) for i in sum(WINDOW,())):
        raise ValueError('missing trit promise')
    for i,j,(h,k,C,g) in borrowed_ports():
        if not any({0,*trits[i],*trits[j],h,k}==u for u in old_guard):
            raise ValueError('missing borrowed product promise')
        if any(v is not None and not any(v in z for z in old_guard) for v in (C,g)):
            raise ValueError('missing extra borrowed state promise')
    signed=lift_complement(q,len(live_inputs)-1+8)
    c,h,e=_zero_auxiliary_terms(signed,len(live_inputs)+8)
    gap=qrow['unit_gap_numerator']
    floor=c+sum(min(0,v) for v in h)+sum(min(0,v) for v in e.values())
    if guard_strategy=='derivative':
        padding=repair_padding(len(live_inputs)+8,h,e,live_inputs,old_guard,trits)
    elif guard_strategy=='context':
        padding=context_padding(h,e,live_inputs,guard_atoms,trits)
    else:
        raise ValueError('unregistered guard strategy')
    lifted=restrict_coefficients(signed,tuple((k,0,1) for k in (*map(lookup.__getitem__,live_inputs),*hidden)),width)
    Q=tuple(l+gap*sum(vv)+sum(a*b for a,b in zip(padding,gg,strict=True))
            for l,vv,gg in zip(lifted,zip(*keep),zip(*guard),strict=True))
    w=np.tile([-1,1,3],3).tolist()
    extra=[*(w[i] for i in profile['kept']),*row['weights']]
    off=row['offset']; sign_delta=2*off+sum(extra)
    leaf={k:host[k] for k in ('modulus','target','interface')}
    for side in ('left','right'):
        old=host[side+'_weights']
        if any(old[i]%m!=p*v%m for i,v in zip(kill,w,strict=True)):
            raise ValueError('removed states have additional contributions')
        values=[old[i] for i in old_live]+[p*v%m for v in extra]
        values[lookup[0]]=(values[lookup[0]]+p*sign_delta)%m
        leaf[side+'_weights']=values
        leaf[side+'_offset']=(host[side+'_offset']+p*(-off-sum(extra)))%m
    leaf.update(variables=width,source_variables=host['variables'],coefficients=Q,
                auxiliary_bits=sum(not a and not b for a,b in zip(leaf['left_weights'],leaf['right_weights'],strict=True)),
                construction_type='experimental_guarded_joint_ternary_window',
                compact_catalog_eligible=False,uniform_linear_recurrence_proved=False)
    result=dict(status='verified_guarded_composition',leaf=leaf,metrics=metrics(leaf),
                old_variables=host['variables'],promised_assignments=int(invalid.size)*2,
                local_maxQ=qrow['integer_maxQ'],gap=qrow['unit_gap_numerator'],
                padding=padding,global_uniform_padding_bound=max(0,gap-floor),
                guard_atoms=len(guard),retained_atoms=len(keep),
                removed_state_ports=kill,local_source_chart=qrow['removed'],local_offset=off,
                independent_coverage=full_zero_coverage(leaf,host,trits,records,old_live,seed),
                certificate='guarded exact on-promise replay; exchange pure product readout; all units independently replayed')
    if guard_strategy!='derivative':
        result['guard_strategy']=guard_strategy
    return result


def placements(host, ring, records, exponent, removed):
    """Find order-preserving renamings that leave every used private slot available."""
    from itertools import permutations
    from compiler.ternary_midpoint_extension import pair_keys

    p=3**(exponent-2)
    if host['modulus']!=3**exponent:
        raise ValueError('inconsistent host precision')
    pure=set()
    for i,j in records:
        keys=pair_keys(exponent,i,j)
        if all(tuple(f.get(k,0) for k in keys)==(p,0,0,0) for f in ring):
            pure.add((i,j))
    reduced={slot//3 for slot in removed}
    needs=borrowed_ports()
    for window in permutations(records,3):
        if len(set(sum(window,())))!=6 or any(window[i] not in pure for i in reduced):
            continue
        if any(None in records[pair][:3] for pair in window):
            continue
        image=dict(zip(sum(WINDOW,()),sum(window,()),strict=True))
        mapped=[]
        for i,j,ports in needs:
            a,b=image[i],image[j]
            new=records.get((a,b))  # Native order, no unproved state sign swap.
            if new is None or any(v is not None and w is None for v,w in zip(ports,new,strict=True)):
                break
            mapped.append((a,b,tuple(w if v is not None else None for v,w in zip(ports,new,strict=True))))
        else:
            yield window,mapped


class ZeroGaugeSearch:
    """Search exactly over the supplied zero words (not over the full cube)."""

    def __init__(self,leaf):
        n=leaf['variables']; c,h,j=_zero_auxiliary_terms(leaf['coefficients'],n)
        if abs(c)+sum(map(abs,h))+sum(map(abs,j.values()))>=1<<51:
            raise ValueError('gauge score exceeds exact binary64 integer-sum range')
        self.H=np.asarray(h,dtype=float)
        self.J=np.zeros((n,n),dtype=float)
        for (a,b),w in j.items():
            self.J[a,b]=self.J[b,a]=w
        self.qpair=max(map(abs,j.values()),default=0)
        self.best=None
        self.word=0

    def observe(self,B):
        diag=np.abs(B.astype(float)@self.J+self.H)
        peak=np.maximum(diag.max(axis=1),self.qpair)
        nnz=np.count_nonzero(diag,axis=1);l1=diag.sum(axis=1)
        k=int(np.lexsort((l1,nnz,peak))[0])
        score=int(peak[k]),int(nnz[k]),int(l1[k])
        if self.best is None or score<self.best:
            self.best=score
            self.word=sum(int(x)<<i for i,x in enumerate(B[k]))


def assemble_transfer(exact,source,exponent,version,*, optimize_gauge=False, ordered_guards=False,
                      guard_certificate=None, zero_observer=None):
    """Attach the existing packet to a compatible higher-precision host."""
    qrow,profile,row,X,O,seed,invalid=select_packet(exact,source)
    trace=[]
    host,atoms,trits,records,_=_program(exponent,version,trace)
    if version==4:
        raise ValueError('transfer currently uses the native pair orientation')
    options=list(placements(host,normal_form(exponent,version),records,exponent,profile['removed']))
    if not options:
        raise ValueError('host lacks a compatible retained-port placement')
    window,borrowed=options[0]
    original=tuple(v for pair in window for v in records[pair][:3])
    kill={original[i] for i in profile['removed']}
    guides=tuple(original[i] for i in profile['kept'])
    reduced={x//3 for x in profile['removed']}
    repairable={v for i in reduced for v in records[window[i]][:3]}
    live=(0,*(v for i in sum(window,()) for v in trits[i]),
          *(v for _,_,ports in borrowed for v in ports if v is not None))
    if len(live)!=X.shape[1]+1 or len(set(live))!=len(live) or set(live)&set(original):
        raise ValueError('borrowed chart changed its promised input axes')
    old_live=tuple(i for i in range(host['variables']) if i not in kill)
    locate={old:new for new,old in enumerate(old_live)}
    width=len(old_live)+3
    hidden=(*map(locate.__getitem__,guides),*range(len(old_live),width))
    kept=[];local=[];guard=[]
    dropped=0
    for q,aliases in atoms:
        sites={i for i,_,_ in aliases}
        if sites&kill:
            # Only the old core and carry of each rewritten pair may retire.
            if not any(sites<=set((0,*trits[i],*trits[j],*records[i,j][:3])) for i,j in window):
                raise ValueError('retired pair is consumed by another host cell')
            dropped+=1
            continue
        if sites&repairable:
            raise ValueError('a retained host atom would observe a changed guide')
        v=restrict_coefficients(q,tuple((locate[i],b,c) for i,b,c in aliases),width)
        kept.append(v)
        if sites<=set(live):
            guard.append(v);local.append((q,aliases))
    if dropped!=2*len(reduced):
        raise ValueError('wrong number of retired native atoms')
    q=qrow['coefficients'];gap=qrow['unit_gap_numerator']
    signed=lift_complement(q,len(live)-1+8)
    _,h,j=_zero_auxiliary_terms(signed,len(live)+8)
    pads=context_padding(h,j,live,local,trits,window=window,borrowed=borrowed,ordered=ordered_guards)
    guard_proof=None
    if guard_certificate is not None:
        from scripts.optimize_ternary_packet_guards import replay_guard_plan

        if gap!=1:
            raise ValueError('exact nonuniform guard plan requires unit packet gap')
        weights,guard_proof=replay_guard_plan(q,local,live[1:],guard_certificate)
        pads=[w-1 for w in weights]
    lifted=restrict_coefficients(signed,tuple((v,0,1) for v in (*map(locate.__getitem__,live),*hidden)),width)
    Q=tuple(l+gap*sum(a)+sum(w*v for w,v in zip(pads,b,strict=True))
            for l,a,b in zip(lifted,zip(*kept),zip(*guard),strict=True))
    m=host['modulus'];p=3**(exponent-2)
    w=np.tile([-1,1,3],3).tolist()
    add_w=row['weights'];off=row['offset']
    neg=sum(w[x] for x in profile['removed'])-off-sum(add_w)
    leaf={k:host[k] for k in ('modulus','target','interface')}
    for side in ('left','right'):
        W=host[side+'_weights']
        if any(W[original[i]]%m!=p*w[i]%m for i in range(9) if i//3 in reduced):
            raise ValueError('rewritten states have other affine contributions')
        values=[W[i] for i in old_live]+[p*x%m for x in add_w]
        values[locate[0]]=(values[locate[0]]+p*(off-neg))%m
        leaf[side+'_weights']=values
        leaf[side+'_offset']=(host[side+'_offset']+p*neg)%m
    leaf.update(variables=width,source_variables=host['variables'],coefficients=Q,
                auxiliary_bits=sum(not a and not b for a,b in zip(leaf['left_weights'],leaf['right_weights'],strict=True)),
                construction_type='experimental_transferred_joint_ternary_window',
                compact_catalog_eligible=False,uniform_linear_recurrence_proved=False)
    seeker=ZeroGaugeSearch(leaf) if optimize_gauge else None
    config=dict(r=exponent,window=window,trace=trace,transfer_guides=guides)
    cover=full_zero_coverage(leaf,host,trits,records,old_live,seed,**config,
                             observer=zero_observer if seeker is None else seeker.observe)
    gauge=None
    if seeker is not None:
        before=metrics(leaf)
        leaf=complement_shared_leaf(leaf,seeker.word)
        cover=full_zero_coverage(leaf,host,trits,records,old_live,seed,**config,
                                 gauge_word=seeker.word,observer=zero_observer)
        if metrics(leaf)['maxQ']!=seeker.best[0]:
            raise ValueError('gauge image disagreed with predicted coefficient peak')
        gauge=dict(word=seeker.word,ungauged_metrics=before,zero_words_searched=cover['emitted_zero_words'],
                   proof='exact complement of a replayed zero word')
    result=dict(status='verified_guarded_transfer',leaf=leaf,metrics=metrics(leaf),gap=gap,
                host_version=version,host_variables=host['variables'],window=window,
                compatible_placements=len(options),retained_prior_atoms=len(kept),
                borrowed_pairs=borrowed,repaired_raw_only_guards=pads,
                retired_ports=sorted(kill),preserved_guides=guides,
                independent_coverage=cover)
    if gauge is not None:
        result['zero_gauge']=gauge
    if guard_proof is not None:
        result['guard_plan']='exact two-channel variable elimination'
        result['guard_proof']=guard_proof
    elif ordered_guards:
        result['guard_plan']='all raw trits repaired; price successive borrowed-atom outputs with prefix fixed'
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('exact','source','output'):
        p.add_argument(name,type=Path)
    p.add_argument('--guard',choices=('derivative','context'),default='derivative')
    p.add_argument('--transfer-r12',action='store_true')
    p.add_argument('--transfer-exponent',type=int,choices=(10,11,12))
    p.add_argument('--optimize-gauge',action='store_true')
    p.add_argument('--ordered-guards',action='store_true')
    p.add_argument('--guard-certificate',type=Path)
    a=p.parse_args()
    if a.output.exists():
        p.error('fresh artifact required')
    data,source=(json.loads(p.read_bytes()) for p in (a.exact,a.source))
    exponent=12 if a.transfer_r12 else a.transfer_exponent
    if a.guard_certificate is not None and exponent is None:
        p.error('--guard-certificate requires a transfer exponent')
    certificate=json.loads(a.guard_certificate.read_bytes()) if a.guard_certificate else None
    r=(assemble_transfer(data,source,exponent,8 if exponent==12 else 3,optimize_gauge=a.optimize_gauge,
                         ordered_guards=a.ordered_guards,guard_certificate=certificate)
       if exponent else assemble(data,source,guard_strategy=a.guard))
    atomic_json(a.output,r)
    print(r.get('old_variables',r.get('host_variables')),'->',r['leaf']['variables'],r['metrics'],flush=True)
