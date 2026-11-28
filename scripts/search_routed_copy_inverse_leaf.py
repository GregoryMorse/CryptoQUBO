"""Polish a finite inverse leaf on ALL its counted left/right COPY ports.

Unlike the earlier COPY pullback, every physical quadratic coefficient is
free. Three high digits are removed using an exact odd-unit orbit identity,
then reinstated with nonnegative equality penalties. Original zero witnesses
are retained in this lane. Failure does not exclude other transversals/radices.
The half-cube oracle allocates no full exponential feature matrix.
"""
from itertools import combinations
from pathlib import Path
import argparse
import sys
import time
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import compile_shared_inverse_leaf,restrict_coefficients
from sat_qubo.modular_cache import _zero_auxiliary_terms,_zero_auxiliary_vector
from sat_qubo.modular_qubo import _covered_residues
from scripts.polish_streaming_fixed_leaf import features,score,atomic_json,common_denominator_candidates


def geometry(modulus,source=None,gauge_override=None,extra_coordinates='none',*,frontier=False):
    if modulus not in ((1024,2048,4096) if frontier else (1024,2048)):raise ValueError('finite routed COPY widths only')
    source=compile_shared_inverse_leaf(modulus) if source is None else source
    n=source['variables'];q=source['coefficients']
    active={i for i in range(n) if q[i]}
    active.update(i for ij,v in zip(combinations(range(n),2),q[n:-1]) if v for i in ij)
    active=tuple(sorted(active));free=tuple(i for i in range(n) if i not in active)
    right=tuple(i for i in active if source['right_weights'][i])
    if extra_coordinates not in ('none','first','sign','sign2','both'):
        raise ValueError('finite evidenced controller-copy extensions only')
    signs=tuple(i for i in right if source['right_weights'][i]%4==2)
    if len(signs)!=1:raise ValueError('one signed controller required')
    first=next(i for i in right if i!=signs[0]);sign=signs[0]
    extras={'none':(),'first':(first,),'sign':(sign,),'sign2':(sign,sign),'both':(first,sign)}[extra_coordinates]
    left_active=len(active)+len(extras)
    width=left_active+len(right);H=modulus//8
    if width>(28 if frontier else 25) or len(free)!=3 or source['modulus']!=modulus:
        raise ValueError('finite active core or free high-orbit guard exceeded')
    # Split an even L decoder weight into w-2t and t exposed2 digits. When
    # copies agree this is exactly the old decoder. When they disagree the
    # new coordinates still have honest arithmetic labels, not hidden aux.
    left_weights=tuple((source['left_weights'][i]-2*extras.count(i))%modulus for i in active)
    if any(not w for w in left_weights):raise ValueError('split controller weight vanished')
    lw=left_weights+(2,)*len(extras)+(0,)*len(right)
    rw=(0,)*left_active+tuple(source['right_weights'][i] for i in right)
    lo,ro=source['left_offset'],source['right_offset']
    if not lo%2 or not ro%2 or any(v%2 for v in (*lw,*rw)):
        raise ValueError('the complete core must have odd left/right values')
    if any((source['left_weights'][i]+source['right_weights'][i])%modulus for i in free):
        raise ValueError('free high digits must shift the two operands oppositely')
    high=tuple(source['right_weights'][i] for i in free)
    if {sum(w for j,w in enumerate(high) if b>>j&1)%modulus for b in range(8)}!=set(range(0,modulus,H)):
        raise ValueError('three free high digits must span the whole subgroup')
    aliases=tuple((active.index(i),0,1) if i in active else (None,0,0) for i in range(n))
    seed=restrict_coefficients(q,aliases,width)
    c,linear,pairs=_zero_auxiliary_terms(seed,width);linear=list(linear);pairs=dict(pairs)
    copies=[];copy_cycles=[]
    for j,i in enumerate(right):
        a,b=active.index(i),left_active+j;copies.append((a,b))
        ports=(a,*(len(active)+t for t,axis in enumerate(extras) if axis==i),b)
        copy_cycles.append(ports)
        if len(ports)==2:
            linear[a]+=1;linear[b]+=1;pairs[a,b]=pairs.get((a,b),0)-2
        else:
            # sum(x_i)-sum(x_i*x_{i+1}) is half the domain-wall count.
            # Its integer gap is1 and zeros are precisely the two constant
            # words. Unlike a COPY tree, no port receives linear coefficient2.
            for port in ports:linear[port]+=1
            for u,v in zip(ports,ports[1:]+ports[:1]):
                key=tuple(sorted((u,v)));pairs[key]=pairs.get(key,0)-1
    seed=tuple(_zero_auxiliary_vector(c,linear,pairs))
    free_mask=sum(1<<i for i in free);selected=[]
    for w in source['verification']['all_zero_words']:
        if w&free_mask:continue
        selected.append(sum(((w>>i)&1)<<j for j,i in enumerate(active))+
                        sum(((w>>i)&1)<<(len(active)+j) for j,i in enumerate(extras))+
                        sum(((w>>i)&1)<<(left_active+j) for j,i in enumerate(right)))
    selected=tuple(sorted(set(selected)))
    # A coordinate origin must be an ACTUAL zero. Otherwise a perfectly good
    # physical Q2 core may carry constant2, and the two offset penalties make
    # the catalog's constant-inclusive envelope4. This is a signed radix
    # rechart, not subtracting an energy offset or dropping a counted port.
    def gauge_seed(word):
        return restrict_coefficients(seed,tuple((i,(word>>i)&1,1-2*((word>>i)&1)) for i in range(width)),width)
    if gauge_override is not None and gauge_override not in selected:
        raise ValueError('a gauge override must be an independently verified source zero')
    gauge=(min(selected,key=lambda w:(score(gauge_seed(w)),w))
           if gauge_override is None else int(gauge_override))
    gb=tuple((gauge>>i)&1 for i in range(width))
    seed=tuple(gauge_seed(gauge))
    lo=(lo+sum(v*b for v,b in zip(lw,gb)))%modulus
    ro=(ro+sum(v*b for v,b in zip(rw,gb)))%modulus
    lw=tuple(v*(1-2*b)%modulus for v,b in zip(lw,gb))
    rw=tuple(v*(1-2*b)%modulus for v,b in zip(rw,gb))
    selected=tuple(sorted(w^gauge for w in selected))
    if seed[-1]!=0 or 0 not in selected:raise AssertionError('verified-zero coordinate origin lost')
    case=dict(modulus=modulus,width=width,left_active=left_active,left_weights=lw,right_weights=rw,
        left_offset=lo,right_offset=ro,free_right_weights=high,seed=seed,selected=selected,
        source=source,active_source_axes=active,right_source_axes=right,copy_pairs=copies,
        verified_zero_origin_gauge=gauge,extra_coordinates=extra_coordinates,
        extra_source_axes=extras,copy_cycles=copy_cycles)
    bits,F,bounds=rows(case,selected)
    low=(ro+bits.astype(np.int64)@np.asarray(rw))%H
    if set(map(int,low))!=set(range(1,H,2)):
        raise ValueError('seed zeros must cover every low odd-unit prefix')
    if np.any(bounds) or np.any(F.astype(np.int64)@np.asarray(seed)):
        raise AssertionError('source COPY witnesses changed')
    # A valid arithmetic fibre may contain several zero-energy codewords.
    # Keep the complete source audit, but only one witness per semantic
    # prefix is required for the composed interface. Never demand that all
    # redundant representations be zero in subsequent coefficient solves.
    case['selected']=one_witness_per_prefix(selected,low,H)
    return case


def one_witness_per_prefix(words,prefixes,period):
    if len(words)!=len(prefixes) or period<2 or period%2:
        raise ValueError('complete odd-prefix witness arrays required')
    chosen={}
    for word,prefix in zip(words,prefixes):
        if int(word)!=word or int(prefix)!=prefix:
            raise ValueError('exact integer witness labels required')
        word,prefix=int(word),int(prefix)
        if word<0 or not 0<=prefix<period or prefix%2!=1:
            raise ValueError('invalid odd-prefix witness')
        chosen[prefix]=min(chosen.get(prefix,word),word)
    if set(chosen)!=set(range(1,period,2)):
        raise ValueError('missing inverse-prefix witness')
    return tuple(sorted(chosen.values()))


def rows(case,words):
    bits,F=features(words,case['width']);ints=bits.astype(np.int64);m=case['modulus']
    left=(case['left_offset']+ints@np.asarray(case['left_weights']))%m
    right=(case['right_offset']+ints@np.asarray(case['right_weights']))%m
    return bits,F,(left*right%m!=1).astype(np.int8)


class HalfCubeOracle:
    """Exact quadratic decomposition; at most two 8192-row half-cubes.

    E(x,y)=E_L(x)+E_R(y)+x^T C y. Batches keep no more than 262144
    scalar energies/residue bounds, rather than millions of feature rows.
    """
    def __init__(self,case,batch=32):
        if not 1<=batch<=32:raise ValueError('bounded half-cube batch required')
        # Width26 still uses two8192-row halves and the SAME262144-cell
        # energy-batch ceiling. Width27 would double a half and is forbidden.
        if not 1<=case['width']<=26:raise ValueError('finite26-bit half-cube guard exceeded')
        self.case=case;self.a=(case['width']+1)//2;self.b=case['width']-self.a
        self.batch=batch
        self.lb,self.lf=features(np.arange(1<<self.a,dtype=np.uint64),self.a)
        self.rb,self.rf=features(np.arange(1<<self.b,dtype=np.uint64),self.b)
        self.lb=self.lb.astype(np.int64);self.rb=self.rb.astype(np.int64)
        self.lf=self.lf.astype(np.int64);self.rf=self.rf.astype(np.int64)
        self.lL=self.lb@np.asarray(case['left_weights'][:self.a]);self.rL=self.rb@np.asarray(case['left_weights'][self.a:])
        self.lR=self.lb@np.asarray(case['right_weights'][:self.a]);self.rR=self.rb@np.asarray(case['right_weights'][self.a:])

    def scan(self,q,*,exact=False,batch=512,deadline=None,diverse_prefixes=False,collect_near_zeros=False,collect_zero_words=True):
        if not 1<=batch<=2048:raise ValueError('bounded cut batch required')
        n=self.a+self.b
        if len(q)!=n*(n+1)//2+1:raise ValueError('quadratic vector width mismatch')
        # The cache parser deliberately casts to int. Never use it on an LP
        # point: truncation would silently change its separation constraints.
        c=q[-1];linear=q[:n]
        pairs=dict(zip(combinations(range(n),2),q[n:-1]))
        dtype=np.int64 if exact else float
        if exact and (any(int(v)!=v for v in q) or sum(map(abs,map(int,q)))>=2**60):
            raise ValueError('safe exact integer coefficients required')
        lp={};rp={};cross=np.zeros((self.a,self.b),dtype=dtype)
        for (i,j),v in pairs.items():
            if j<self.a:lp[i,j]=v
            elif i>=self.a:rp[i-self.a,j-self.a]=v
            else:cross[i,j-self.a]=v
        ql=np.asarray([*linear[:self.a],*(lp.get(ij,0) for ij in combinations(range(self.a),2)),c],dtype=dtype)
        qr=np.asarray([*linear[self.a:],*(rp.get(ij,0) for ij in combinations(range(self.b),2)),0],dtype=dtype)
        el=self.lf@ql;er=self.rf@qr;coupled=self.lb.astype(dtype)@cross
        bad=[];zero_words=[];near_zeros=[];minimum=None;invalid_min=None;visited=0;m=self.case['modulus']
        if diverse_prefixes:
            period=m//8
            if not 1<=period<=4096:raise ValueError('bounded actual prefix range required')
            labels=(self.case['right_offset']+self.lR)%period;distinct,counts=np.unique(labels,return_counts=True)
            if len(distinct)>2048 or len(set(map(int,counts)))!=1:raise ValueError('bounded equal-multiplicity prefix groups required')
            grouped=np.argsort(labels,kind='stable').reshape((len(distinct),int(counts[0])))
            diverse_scores=np.full(period,-np.inf);diverse_words=np.zeros(period,dtype=np.int64)
        for start in range(0,1<<self.b,self.batch):
            if deadline is not None and time.monotonic()>=deadline:
                return None,dict(status='verification_timeout',assignments=visited)
            stop=min(start+self.batch,1<<self.b)
            energy=el[:,None]+er[None,start:stop]+coupled@self.rb[start:stop].astype(dtype).T
            left=(self.case['left_offset']+self.lL[:,None]+self.rL[None,start:stop])%m
            right=(self.case['right_offset']+self.lR[:,None]+self.rR[None,start:stop])%m
            bounds=(left*right%m!=1).astype(np.int8);deficit=bounds-energy
            if diverse_prefixes:
                offsets=self.rR[start:stop]%period
                for offset in np.unique(offsets):
                    columns=np.flatnonzero(offsets==offset)
                    row_j=columns[np.argmax(deficit[:,columns],axis=1)]
                    row_scores=deficit[np.arange(len(deficit)),row_j]
                    positions=np.argmax(row_scores[grouped],axis=1);row_i=grouped[np.arange(len(grouped)),positions]
                    scores=row_scores[row_i];prefix_ids=(distinct+offset)%period;hits=scores>diverse_scores[prefix_ids]
                    diverse_scores[prefix_ids[hits]]=scores[hits]
                    diverse_words[prefix_ids[hits]]=row_i[hits]+((start+row_j[row_i[hits]])<<self.a)
            else:
                ii,jj=np.nonzero(deficit>(0 if exact else 1e-7))
                if len(ii)>batch:
                    pick=np.argpartition(deficit[ii,jj],-batch)[-batch:];ii,jj=ii[pick],jj[pick]
                bad.extend((float(deficit[i,j]),int(i)+((start+int(j))<<self.a)) for i,j in zip(ii,jj))
                bad=sorted(bad,reverse=True)[:batch]
            low=float(energy.min());minimum=low if minimum is None else min(minimum,low)
            invalid=energy[bounds!=0]
            if len(invalid):
                low=float(invalid.min());invalid_min=low if invalid_min is None else min(invalid_min,low)
            if exact and collect_zero_words:
                zi,zj=np.nonzero(energy==0)
                zero_words.extend(int(i)+((start+int(j))<<self.a) for i,j in zip(zi,zj))
                if len(zero_words)>65536:raise ValueError('finite zero-witness guard exceeded')
            elif collect_near_zeros:
                zi,zj=np.nonzero((np.abs(energy)<=1e-8)&(bounds==0))
                near_zeros.extend(int(i)+((start+int(j))<<self.a) for i,j in zip(zi,zj))
                if len(near_zeros)>65536:raise ValueError('finite near-zero-witness guard exceeded')
            visited+=energy.size
        if diverse_prefixes:bad=sorted(((float(s),int(w)) for s,w in zip(diverse_scores,diverse_words) if s>(0 if exact else 1e-7)),reverse=True)[:batch]
        result=dict(status='violated' if bad else 'verified',assignments=visited,
            integer_arithmetic=exact,minimum_energy=minimum,minimum_invalid_energy=invalid_min,
            all_zero_words=sorted(zero_words) if exact else [],complete_feature_matrix_allocated=False,
            maximum_half_cube_rows=max(len(self.lb),len(self.rb)),maximum_energy_batch_rows=len(self.lb)*self.batch)
        if exact and not collect_zero_words:result['zero_words_NOT_collected']=True
        if diverse_prefixes:result.update(cut_selection='worst_per_actual_right_prefix',prefix_groups=int(np.count_nonzero(np.isfinite(diverse_scores))))
        if collect_near_zeros:result.update(numeric_near_zero_words=sorted(near_zeros),near_zero_tolerance=1e-8,near_zeros_NOT_exact_certificates=True)
        return [w for _,w in bad],result


def wrap(case,q,audit,offset_penalty='joint'):
    """Coefficientwise wrapper plus exact odd-unit high-orbit proof."""
    if offset_penalty not in ('joint','separate'):
        raise ValueError('verified joint pin or legacy separate offset penalties required')
    if audit['status']!='verified' or not audit['integer_arithmetic'] or audit['assignments']!=1<<case['width']:
        raise ValueError('complete exact core audit required')
    _,F,_=rows(case,case['selected'])
    if np.any(F.astype(np.int64)@np.asarray(q)):raise ValueError('retained input zeros lost')
    m=case['modulus'];na=case['left_active'];high=case['free_right_weights']
    left=(case['left_offset'],*case['left_weights'][:na],*((-v)%m for v in high))
    right=(case['right_offset'],*case['right_weights'][na:],*high)
    if _covered_residues(m,left)!=frozenset(range(m)) or _covered_residues(m,right)!=frozenset(range(m)):
        raise ValueError('wrapped residue interfaces incomplete')
    nl=len(left);nf=nl+len(right);core_ports=tuple(range(1,na+1))+tuple(range(nl+1,nl+1+case['width']-na))
    cc,ll,pp=_zero_auxiliary_terms(tuple(map(int,q)),case['width']);lin=[0]*nf;pairs={}
    for i,v in enumerate(ll):lin[core_ports[i]]+=v
    for (i,j),v in pp.items():pairs[core_ports[i],core_ports[j]]=v
    free_pairs=[]
    for j in range(3):
        a,b=na+1+j,nl+1+case['width']-na+j;free_pairs.append((a,b))
        lin[a]+=1;lin[b]+=1;pairs[a,b]=-2
    # Reuse the existing affine-wrapper cell, rather than pay two separate
    # pins. 1-f_L*f_R has integer gap1, forces both offset digits to1, and
    # needs one coupler. Legacy immutable reports retain their old pin mode.
    if offset_penalty=='joint':
        pairs[0,nl]=-1;offset_constant=1
    else:
        lin[0]-=1;lin[nl]-=1;offset_constant=2
    wrapped=tuple(_zero_auxiliary_vector(cc+offset_constant,lin,pairs))
    mapped=restrict_coefficients(wrapped,tuple((core_ports.index(i),0,1) if i in core_ports else
        (None,1,0) if i in (0,nl) else (None,0,0) for i in range(nf)),case['width'])
    if tuple(mapped)!=tuple(q):raise AssertionError('coefficientwise core restriction changed')
    for fL,fR in ((0,0),(0,1),(1,0),(1,1)):
        aliases=[None]*nf
        for i,p in enumerate(core_ports):aliases[p]=(i,0,1)
        aliases[0]=(None,fL,0);aliases[nl]=(None,fR,0)
        for j,(a,b) in enumerate(free_pairs):aliases[a]=aliases[b]=(case['width']+j,0,1)
        contracted=restrict_coefficients(wrapped,tuple(aliases),case['width']+3)
        expected=restrict_coefficients(tuple(q),tuple((i,0,1) for i in range(case['width'])),case['width']+3)
        expected=list(expected);expected[-1]+=(1-fL*fR if offset_penalty=='joint' else 2-fL-fR)
        if tuple(contracted)!=tuple(expected):raise AssertionError('an offset face changed the core polynomial')
    zeros=[];unit_pairs=set();H=m//8
    for w in case['selected']:
        cb=[w>>i&1 for i in range(case['width'])]
        x=(case['left_offset']+sum(a*b for a,b in zip(case['left_weights'],cb)))%m
        y=(case['right_offset']+sum(a*b for a,b in zip(case['right_weights'],cb)))%m
        for hword in range(8):
            delta=sum(v for j,v in enumerate(high) if hword>>j&1)%m
            xx,yy=(x-delta)%m,(y+delta)%m
            if xx*yy%m!=1:raise AssertionError('odd high orbit lost a modular inverse')
            unit_pairs.add((xx,yy));full=(1<<0)+(1<<nl)
            full+=sum(bit<<port for bit,port in zip(cb,core_ports))
            full+=sum(((hword>>j)&1)*((1<<a)+(1<<b)) for j,(a,b) in enumerate(free_pairs))
            zeros.append(full)
    if len(unit_pairs)!=m//2 or {y for x,y in unit_pairs}!=set(range(1,m,2)):
        raise AssertionError('wrapped witnesses do not cover all unit pairs')
    # For odd x,y and delta multiple of H, delta^2=0 mod m. If xy=1
    # mod 8 then x=y mod 8, so delta*(x-y)=0. Otherwise the shifted
    # product remains non-1 mod 8. Hence inverse truth is invariant on
    # the WHOLE odd core cube, not merely on the original zero witnesses.
    if m<64 or H*H%m or any(v%H for v in high):raise AssertionError('high orbit lemma hypotheses failed')
    quality=score(wrapped)
    return dict(status='sat',mode='product',modulus=m,target=1,left_basis=left,right_basis=right,
        left_offset=0,right_offset=0,auxiliary_bits=0,coefficients=wrapped,existing_variables=nf,
        max_abs_coefficient=quality[0],nonzero_coefficients=quality[1],coefficient_l1=quality[2],
        verification=dict(status='verified',all_zero_words=sorted(zeros),covered_semantics=len(unit_pairs),
            assignments=1<<nf,core_audit=audit,coefficientwise_core_restriction_verified=True,
            compositional_integer_proof=True,all_odd_core_high_orbit_truth_invariant=True,
            all_four_offset_faces_coefficientwise_verified=True,
            full_residue_interface_method='exact_subset_sum_residue_dynamic_program',
            hidden_auxiliary_bits=0,free_high_COPY_pairs=free_pairs,offset_one_ports=(0,nl),
            offset_penalty=offset_penalty),
        core_ports=core_ports,uniform_linear_recurrence_proved=False,global_minimality_proved=False)


def run(modulus,output,seconds=150,objective='all',extra_coordinates='none'):
    import gurobipy as gp
    if not 1<=seconds<=180 or objective not in ('all','couplers','quality'):raise ValueError('finite campaign budget required')
    start=time.monotonic();deadline=start+seconds
    case=geometry(modulus,extra_coordinates=extra_coordinates);oracle=HalfCubeOracle(case)
    bad,audit=oracle.scan(case['seed'],exact=True)
    if bad:raise AssertionError('exact compositional COPY seed failed full active cube')
    best=wrap(case,case['seed'],audit);baseline=score(best['coefficients']);stages=[]
    selected=case['selected'];_,zeroF,_=rows(case,selected);master=set(selected)
    master.update(w^(1<<i) for w in selected for i in range(case['width']))
    master.update(map(int,np.random.default_rng(389).choice(1<<case['width'],512,replace=False)))
    bestq=case['seed'];bestcase=case;reason='deadline';iterations=0;verified_core_candidates=[]
    def consider(q):
        nonlocal best,bestq,bestcase
        q=tuple(map(int,q))
        if np.any(zeroF.astype(np.int64)@np.asarray(q)):return False
        bad,full=oracle.scan(q,exact=True,deadline=deadline)
        if bad is None or bad:return False
        # Coupler magnitudes survive bit gauges; linear coefficients do not.
        # Sweep all known zero charts cheaply before declaring this point a
        # bad constant-inclusive wrapper. Every origin is a real source zero.
        def changed(word):
            return restrict_coefficients(q,tuple((i,(word>>i)&1,1-2*((word>>i)&1))
                for i in range(case['width'])),case['width'])
        word=min(case['selected'],key=lambda w:(score(changed(w)),w))
        transformed=tuple(changed(word))
        candidate_case=geometry(modulus,case['source'],case['verified_zero_origin_gauge']^word,extra_coordinates)
        if word:
            bad,full=HalfCubeOracle(candidate_case).scan(transformed,exact=True,deadline=deadline)
            if bad is None or bad:return False
        candidate=wrap(candidate_case,transformed,full)
        # Persist a complete exact point before optional diagnostics/report
        # export. The checkpoint is independently replayable, not an LP claim.
        atomic_json(output.with_name(output.stem+'_last_verified_point.json'),dict(
            format='cryptoqubo.routed-counted-COPY-inverse-leaf.v1',modulus=modulus,
            status='verified_Q2' if score(candidate['coefficients'])[0]<=2 else 'no_new_Q2_certificate',
            stop_reason='verified_integer_checkpoint_only',core_variables=case['width'],
            actual_disjoint_variables=candidate['existing_variables'],seed_source=case['source'],
            seed_core_coefficients=candidate_case['seed'],best_core_coefficients=transformed,
            verified_zero_origin_gauge=candidate_case['verified_zero_origin_gauge'],objective=objective,
            extra_coordinates=extra_coordinates,extra_source_axes=case['extra_source_axes'],
            offset_penalty='joint',
            baseline_score=baseline,best_score=score(candidate['coefficients']),best_certificate=candidate,
            stages=[],public_catalog_mutated=False,exact_UNSAT_proved=False,
            uniform_linear_recurrence_proved=False))
        verified_core_candidates.append(dict(coefficients=transformed,core_score=score(transformed),
            source_zero_origin_gauge=candidate_case['verified_zero_origin_gauge'],wrapped_score=score(candidate['coefficients'])))
        if score(candidate['coefficients'])<score(best['coefficients']):
            best,bestq,bestcase=candidate,transformed,candidate_case
        return True
    with gp.Env(empty=True) as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        with gp.Model('routed_counted_COPY_ports',env=env) as model:
            model.Params.Threads=1;model.Params.SoftMemLimit=1;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9
            q=model.addMVar(len(case['seed']),lb=-gp.GRB.INFINITY)
            _,F,bounds=rows(case,sorted(master))
            model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
            model.addMConstr(zeroF.astype(float),q,gp.GRB.EQUAL,np.zeros(len(selected)))
            model.setObjective(0);model.Params.TimeLimit=min(3.,seconds);model.optimize()
            if model.Status==gp.GRB.INFEASIBLE:raise AssertionError('unbounded LP rejected exact seed')
            stages.append(dict(stage='unbounded_feasibility_first',status=int(model.Status),exact_seed_full_cube=audit))
            radius=model.addVar(lb=0)
            envelope=np.eye(len(case['seed']))
            if objective=='couplers':envelope=envelope[case['width']:-1]
            caps=model.addMConstr(np.vstack((envelope,-envelope)),
                q,gp.GRB.LESS_EQUAL,np.zeros(2*len(envelope)))
            for c in caps.tolist():model.chgCoeff(c,radius,-1.)
            model.setObjective(radius,gp.GRB.MINIMIZE)
            while time.monotonic()<deadline:
                model.Params.TimeLimit=min(3.,max(.01,deadline-time.monotonic()));model.optimize();iterations+=1
                if not model.SolCount:reason='solver_unresolved';break
                bad,full=oracle.scan(q.X,deadline=deadline)
                if bad is None:reason='oracle_deadline';break
                if bad:
                    novel=sorted(set(bad)-master)
                    if not novel:reason='numeric_repeat';break
                    master.update(novel);_,F,bounds=rows(case,novel)
                    model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float));continue
                relaxed=q.X.copy();bound=float(radius.X)
                stages.append(dict(stage='routed_COPY_full_cube_real_norm',numeric_radius=bound,objective=objective,
                    master_rows=len(master),separation_rounds=iterations,complete_numeric_cube=full))
                for trial in common_denominator_candidates(relaxed,zeroF,maximum=32,denominator_limit=8):
                    consider(trial)
                    if time.monotonic()>=deadline:break
                if score(best['coefficients'])[0]<=2:reason='verified_Q2';break
                if objective=='quality' and time.monotonic()<deadline:
                    # Once the exact incumbent is feasible, optimize NNZ then
                    # L1 on these already-counted physical ports. A finite
                    # incumbent envelope is not a global coefficient proof.
                    cap=int(score(best['coefficients'])[0])
                    q.VType=gp.GRB.INTEGER;q.LB=-cap;q.UB=cap
                    radius.UB=cap;radius.VType=gp.GRB.INTEGER
                    used=model.addMVar(len(case['seed']),vtype=gp.GRB.BINARY)
                    absolute=model.addMVar(len(case['seed']),lb=0,ub=cap)
                    model.addConstr(q<=cap*used);model.addConstr(q>=-cap*used)
                    model.addConstr(absolute>=q);model.addConstr(absolute>=-q)
                    q.Start=np.asarray(case['seed'],dtype=float)
                    used.Start=np.asarray([bool(v) for v in case['seed']],dtype=float)
                    absolute.Start=np.abs(np.asarray(case['seed'],dtype=float));radius.Start=cap
                    # The second objective's total range is <=cap*len(q).
                    model.setObjective((cap*len(case['seed'])+1)*used.sum()+absolute.sum(),gp.GRB.MINIMIZE)
                    model.Params.Method=-1;model.Params.MIPFocus=1
                    while time.monotonic()<deadline:
                        model.Params.TimeLimit=min(20.,max(.01,deadline-time.monotonic()));model.optimize()
                        if not model.SolCount:reason='sparsity_refinement_unresolved';break
                        trial=np.rint(q.X).astype(np.int64)
                        bad,full=oracle.scan(trial,exact=True,deadline=deadline)
                        if bad is None:reason='oracle_deadline';break
                        if not bad:
                            accepted=consider(trial)
                            stages.append(dict(stage='integer_NNZ_then_L1_at_incumbent_envelope',
                                envelope=cap,numeric_status=int(model.Status),accepted=accepted,
                                core_score=score(tuple(map(int,trial))),complete_integer_cube=full))
                            reason='verified_quality_point' if accepted else 'quality_point_not_verified'
                            break
                        novel=sorted(set(bad)-master)
                        if not novel:reason='numeric_repeat';break
                        master.update(novel);_,F,bounds=rows(case,novel)
                        model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
                    break
                if bound>2+1e-7:
                    reason=('fixed_witness_real_lower_bound_above2_not_exact' if model.Status==gp.GRB.OPTIMAL
                            else 'nonoptimal_real_point_above2_unresolved')
                    break
                if time.monotonic()<deadline:
                    q.VType=gp.GRB.INTEGER;q.Start=np.rint(relaxed);radius.VType=gp.GRB.INTEGER
                    radius.UB=2;model.Params.Method=-1;model.Params.MIPFocus=1
                    while time.monotonic()<deadline:
                        model.Params.TimeLimit=min(25.,max(.01,deadline-time.monotonic()));model.optimize()
                        if not model.SolCount:reason='integer_refinement_unresolved';break
                        trial=np.rint(q.X).astype(np.int64);bad,full=oracle.scan(trial,exact=True,deadline=deadline)
                        if bad is None:reason='oracle_deadline';break
                        if not bad:
                            accepted=consider(trial)
                            reason=('verified_Q2' if accepted and score(best['coefficients'])[0]<=2
                                    else 'integer_point_not_verified_Q2')
                            stages.append(dict(stage='integer_core_candidate',numeric_status=int(model.Status),
                                integer_coefficients=tuple(map(int,trial)),core_score=score(tuple(map(int,trial))),
                                exact_zero_residual=int(np.max(np.abs(zeroF.astype(np.int64)@trial))),
                                complete_integer_cube=full,accepted=accepted,
                                wrapped_Q2_verified=score(best['coefficients'])[0]<=2))
                            break
                        novel=sorted(set(bad)-master)
                        if not novel:reason='numeric_repeat';break
                        master.update(novel);_,F,bounds=rows(case,novel)
                        model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,bounds.astype(float))
                    break
    report=dict(format='cryptoqubo.routed-counted-COPY-inverse-leaf.v1',modulus=modulus,
        status='verified_Q2' if score(best['coefficients'])[0]<=2 else 'no_new_Q2_certificate',
        stop_reason=reason,core_variables=case['width'],actual_disjoint_variables=best['existing_variables'],
        seed_source=case['source'],seed_core_coefficients=bestcase['seed'],best_core_coefficients=bestq,
        objective=objective,search_origin_gauge=case['verified_zero_origin_gauge'],
        verified_zero_origin_gauge=bestcase['verified_zero_origin_gauge'],verified_core_candidates=verified_core_candidates,
        extra_coordinates=extra_coordinates,extra_source_axes=case['extra_source_axes'],
        offset_penalty='joint',
        baseline_score=baseline,best_score=score(best['coefficients']),best_certificate=best,
        stages=stages,LP_iterations=iterations,master_rows=len(master),seconds=time.monotonic()-start,
        public_catalog_mutated=False,uniform_linear_recurrence_proved=False,exact_UNSAT_proved=False,
        scope='All quadratic interactions on already counted L/R ports; original unit witnesses retained. Three high COPY digits and two affine offset ports fully counted. No all-transversal/all-radix infeasibility claim.')
    atomic_json(output,report);print(dict(modulus=modulus,status=report['status'],reason=reason,
        baseline=baseline,best=report['best_score'],iterations=iterations,seconds=report['seconds']),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--modulus',type=int,choices=(1024,2048),required=True)
    p.add_argument('--seconds',type=float,default=150);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--objective',choices=('all','couplers','quality'),default='all')
    p.add_argument('--extra-coordinates',choices=('none','first','sign','sign2','both'),default='none')
    a=p.parse_args();run(a.modulus,a.output,a.seconds,a.objective,a.extra_coordinates)
