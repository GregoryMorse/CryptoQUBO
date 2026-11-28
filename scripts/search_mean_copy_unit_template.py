"""LP-first source resynthesis for a compact mean-copy maxQ2 unit leaf.

Unlike compiling fixed coefficients,this redesigns the smaller source
QUBO subject to a mean-copy template. The full original cube and one old
zero per unit pair are imposed. Integral template values imply an exact
maxQ2 expanded QUBO;both cubes are checked before exporting a candidate.
"""
from pathlib import Path
from itertools import combinations,product
from math import prod
import argparse,hashlib,json,random,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.mean_copy_qubo import compile_mean_copies,compile_weighted_mean_copies,divide_radix
from scripts.rechart_square_auxiliary_signs import gauge
from scripts.polish_streaming_fixed_leaf import features,atomic_json,side_residues,score
from sat_qubo.modular_cache import load_modular_cache


def multiplicities(n,extra):
    def visit(at,left,prefix):
        if at==n:
            if not left:yield prefix
            return
        for d in range(left+1):yield from visit(at+1,left-d,prefix+[1+d])
    return visit(0,extra,[])


def template_matrix(m,copy_parts=None):
    sums=m if copy_parts is None else[sum(row)for row in copy_parts]
    n=len(m);pairs=list(combinations(range(n),2));even=[i for i,v in enumerate(sums)if v%2==0]
    T=np.zeros((n*(n+1)//2+1,n+len(pairs)+len(even)),dtype=np.int64)
    for i,v in enumerate(sums):T[i,i]=v
    for j,(a,b)in enumerate(pairs):T[n+j,n+j]=sums[a]*sums[b]
    for j,i in enumerate(even):T[i,n+len(pairs)+j]=-sums[i]//2
    return T,even


def audit(q,L,R,a,b,p):
    n=len(L)+len(R);words=np.arange(1<<n,dtype=np.uint64);bits,F=features(words,n);E=F.astype(np.int64)@np.asarray(q,dtype=np.int64)
    x=(a+bits[:,:len(L)].astype(np.int64)@np.asarray(L))%p;y=(b+bits[:,len(L):].astype(np.int64)@np.asarray(R))%p
    good=x*y%p==1;zero=E==0
    if np.any(E<0)or np.any(zero&~good)or {(int(v),int(w))for v,w in zip(x[zero],y[zero])}!={(u,pow(u,-1,p))for u in range(1,p)}:
        raise ValueError('constructed mean-copy leaf failed exact complete cube')
    return dict(all_zero_words=list(map(int,words[zero])),minimum_energy=int(E.min()),minimum_invalid_energy=int(E[~good].min()),assignments=len(words),unit_pairs=p-1)


def run(catalog,output,shard=0,shards=4,seconds=90,maximum_extra=3,parent_directory=None,extension=0,free_witness=False,weighted=False):
    import gurobipy as gp
    if output.exists():raise ValueError('fresh mean-template report required')
    began=time.monotonic();deadline=began+seconds;p=23;e=load_modular_cache(catalog)[p,1,False];L,R=list(e[2]),list(e[3]);n=len(L)+len(R)
    words=np.arange(1<<n,dtype=np.uint64);bits,F=features(words,n);bits=bits.astype(np.int64);F=F.astype(np.int64)
    left=bits[:,:len(L)]@np.asarray(L)%p;right=bits[:,len(L):]@np.asarray(R)%p;valid=left*right%p==1;rhs=(~valid).astype(np.int64)
    zeros=sorted(set(int(a)|(int(b)<<len(L))for a,b,_ in e[5]));orig=np.asarray(e[6],dtype=np.int64)
    if np.any(F@orig<rhs)or any(not np.any((F@orig)[valid&(left==x)]==0)for x in range(1,p)):raise ValueError('source unit leaf failed fresh integer cube')
    origins=sorted(zeros,key=lambda w:(sum(v>2 for v in gauge(tuple(map(int,orig)),[w>>j&1 for j in range(n)])[:n]),w))[shard::shards]
    allowed=None
    if parent_directory is not None:
        terminal=json.loads((parent_directory/'campaign_summary.json').read_text())
        if terminal['status']!='complete':raise ValueError('parent campaign must be observed terminal')
        allowed=set()
        for path in parent_directory.glob('shard*.json'):
            previous=json.loads(path.read_text())
            for row in previous['queries']:
                if not row.get('LP_feasible'):continue
                old=row['multiplicities']
                for i in(range(n)if extension else[None]):
                    child=old.copy()
                    if i is not None:child[i]+=extension
                    allowed.add((row['origin'],tuple(child)))
    report=dict(format='cryptoqubo.mean-copy-template-source-resynthesis.v1',status='running',modulus=p,source_variables=n,
        catalog_sha256=hashlib.sha256(catalog.read_bytes()).hexdigest(),source_zero_origins=origins,queries=[],certificates=[],
        LP_first=True,physical_auxiliaries=0,public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    report.update(parent_LP_survivor_templates=None if allowed is None else len(allowed),extra_extension=extension,
        all_unit_representatives_free=free_witness,old_zero_equalities_imposed=not free_witness,weighted1_2_means=weighted)
    with gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        for extra in range(1,maximum_extra+1):
            patterns=[]
            for m in multiplicities(n,extra):
                if weighted:
                    for rows in product(*[[[1]*(count-t)+[2]*t for t in range(count)]for count in m]):
                        if all(max(row)==1 for row in rows):continue
                        patterns.append((m,list(rows)))
                else:patterns.append((m,None))
            random.Random(1205+extra+shard).shuffle(patterns)
            for origin in origins:
                flip=[origin>>j&1 for j in range(n)];order=words^np.uint64(origin);G=F[order.astype(int)];threshold=rhs[order.astype(int)]
                selected=np.asarray([z^origin for z in zeros],dtype=int);Z=F[selected]
                for m,copy_parts in patterns:
                    if allowed is not None and(origin,tuple(m))not in allowed:continue
                    if deadline-time.monotonic()<.1:break
                    T,even=template_matrix(m,copy_parts);maxima=[1]*n if copy_parts is None else[max(row)for row in copy_parts]
                    with gp.Model('small_source_mean_template',env=env)as model:
                        model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.SoftMemLimit=.5;model.Params.Method=1
                        model.Params.FeasibilityTol=1e-9;model.Params.IntFeasTol=1e-9;model.Params.MIPFocus=1
                        coupling_limits=np.asarray([2//(maxima[i]*maxima[j])for i,j in combinations(range(n),2)],dtype=np.int64)
                        lower=np.r_[np.ones(n),-coupling_limits,np.zeros(len(even))]
                        upper=np.r_[[2 if v==1 else 1 for v in maxima],coupling_limits,np.ones(len(even))]
                        theta=model.addMVar(T.shape[1],lb=lower,ub=upper)
                        model.addConstr(F.astype(float)@T.astype(float)@theta>=threshold.astype(float))
                        if not free_witness:model.addConstr(Z.astype(float)@T.astype(float)@theta==0)
                        model.setObjective(0)
                        model.Params.TimeLimit=min(.12,max(.01,deadline-time.monotonic()));model.optimize()
                        row=dict(extra=extra,origin=origin,multiplicities=m,copy_parts=copy_parts,LP_status=int(model.Status));report['queries'].append(row)
                        if not model.SolCount:continue
                        row['LP_feasible']=True;warm=np.rint(theta.X);theta.VType=gp.GRB.INTEGER;theta.Start=warm
                        if free_witness:
                            valid_rows=np.flatnonzero(threshold==0);C=F[valid_rows]@T;selectors=model.addMVar(len(valid_rows),vtype=gp.GRB.BINARY)
                            big=np.maximum(C,0)@upper+np.minimum(C,0)@lower
                            model.addConstr(C.astype(float)@theta<=big*(1-selectors))
                            # x/y semantics are in the ungauged source table.
                            old_words=valid_rows^origin;residues=left[old_words]
                            for unit in range(1,p):model.addConstr(selectors[np.flatnonzero(residues==unit)].sum()>=1)
                        model.Params.TimeLimit=min(2 if parent_directory else .25,max(.01,deadline-time.monotonic()));model.optimize();row['integer_status']=int(model.Status)
                        if not model.SolCount:continue
                        integer=np.rint(theta.X).astype(np.int64);base=tuple(map(int,T@integer))
                        energy=F@np.asarray(base)
                        if(np.any(energy<threshold)or(not free_witness and np.any(Z@np.asarray(base)))
                                or any(not np.any((energy==0)&(left[words^np.uint64(origin)]==unit))for unit in range(1,p))):
                            raise ValueError('source template integer check failed')
                        q,proof=(compile_mean_copies(base,m)if copy_parts is None else compile_weighted_mean_copies(base,copy_parts))
                        A=sum(w*flip[i]for i,w in enumerate(L))%p;B=sum(w*flip[len(L)+i]for i,w in enumerate(R))%p
                        NL=[];NR=[]
                        for i,count in enumerate(m):
                            divisors=count if copy_parts is None else sum(copy_parts[i]);parts_i=[1]*count if copy_parts is None else copy_parts[i]
                            v=divide_radix((1-2*flip[i])*(L+R)[i],divisors,p)
                            (NL if i<len(L)else NR).extend([part*v%p for part in parts_i])
                        checked=audit(q,NL,NR,A,B,p)
                        point=dict(status='sat',mode='product',modulus=p,target=1,left_basis=NL,right_basis=NR,left_offset=A,right_offset=B,
                            variables=len(NL)+len(NR),auxiliary_bits=0,coefficients=list(q),score=list(score(q)),verification=checked,mean_copy_proof=proof,
                            source_template_coefficients=list(base),source_origin=origin,source_selected_words=list(map(int,np.flatnonzero(energy==0))),integer_template_values=list(map(int,integer)))
                        # Zero-offset gauges are searched explicitly;affine
                        # offsets are never silently discarded.
                        lv=(A+side_residues(NL,p))%p;rv=(B+side_residues(NR,p))%p
                        strict=[]
                        for u in np.flatnonzero(lv==0):
                            for v in np.flatnonzero(rv==0):
                                mask=int(u)|(int(v)<<len(NL));f=[mask>>j&1 for j in range(len(NL)+len(NR))];new=gauge(q,f)
                                if max(map(abs,new))>2:continue
                                LL=[(1-2*f[i])*w%p for i,w in enumerate(NL)];RR=[(1-2*f[len(NL)+i])*w%p for i,w in enumerate(NR)]
                                strict.append(dict(point,left_basis=LL,right_basis=RR,left_offset=0,right_offset=0,coefficients=list(new),
                                    score=list(score(new)),verification=audit(new,LL,RR,0,0,p),zero_offset_literal_flip_mask=mask))
                        point['zero_offset_maxQ2_gauges']=strict;report['certificates'].append(point)
                        report.update(status='exact_mean_template_HIT_REQUIRES_independent_audit',seconds=time.monotonic()-began);atomic_json(output,report)
                        print('HIT',len(NL)+len(NR),'strict gauges',len(strict),flush=True);return
                report['seconds']=time.monotonic()-began;atomic_json(output,report)
                if deadline-time.monotonic()<.1:break
            if deadline-time.monotonic()<.1:break
    report.update(status='bounded_mean_template_source_search_NO_general_negative_claim',seconds=time.monotonic()-began)
    atomic_json(output,report);print('no hit',len(report['queries']),'LP feasible',sum(r.get('LP_feasible',False)for r in report['queries']),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('catalog','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--shard',type=int,default=0);p.add_argument('--shards',type=int,default=4);p.add_argument('--seconds',type=float,default=90);p.add_argument('--maximum-extra',type=int,default=3)
    p.add_argument('--parent-directory',type=Path);p.add_argument('--extension',type=int,choices=(0,1),default=0);p.add_argument('--free-witness',action='store_true')
    p.add_argument('--weighted-copies',action='store_true')
    a=p.parse_args();run(a.catalog,a.output,a.shard,a.shards,a.seconds,a.maximum_extra,a.parent_directory,a.extension,a.free_witness,a.weighted_copies)
