"""Small SAT-witness / unbounded-coefficient LP synthesis for affine squares.

No physical auxiliaries. All arithmetic representatives are eligible.
Four-zero trades and checked Farkas conflicts prune witness choices;
numerical-only conflicts are explicitly heuristic and cannot prove UNSAT.
Only a complete integer cube and semantic coverage audit produces a hit.
"""
from pathlib import Path
from fractions import Fraction
from math import gcd,lcm
import argparse,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import features,atomic_json,common_denominator_candidates,score
from scripts.search_retained_geometry_height import timed_solve
from compiler.quadratic_rectangle_trade import find_rectangle_trade,verify_rectangle_trade,batch_rectangle_trades
from compiler.square_root_pair_matching import pair_matching


def square_case(modulus,L,R,a=0,b=0):
    width=len(L)+len(R)
    if width>13:raise ValueError('small full-cube budget exceeded')
    bits,F=features(np.arange(1<<width,dtype=np.uint64),width)
    x=(a+bits[:,:len(L)].astype(np.int64)@np.asarray(L,dtype=np.int64))%modulus
    y=(b+bits[:,len(L):].astype(np.int64)@np.asarray(R,dtype=np.int64))%modulus
    valid=x*x%modulus==y
    groups=[np.flatnonzero(valid&(x==v))for v in range(modulus)]
    if any(not len(g)for g in groups):raise ValueError('incomplete affine arithmetic interfaces')
    return F,valid,groups


def exact_ray_conflict(F,rhs,selected,base_dual,zero_dual):
    raw=np.r_[base_dual,zero_dual];support=np.flatnonzero(np.abs(raw)>1e-8)
    if not len(support)or len(support)>120:return None
    rows=np.vstack([F,-F[selected]])[support].astype(np.int64);b=np.r_[rhs,np.zeros(len(selected),dtype=np.int64)][support]
    values=raw[support];values/=max(abs(values));weights=None
    for limit in(16,64,256,4096):
        fractions=[Fraction(float(v)).limit_denominator(limit)for v in values];den=lcm(*(v.denominator for v in fractions))
        if den>10**12:continue
        w=[int(v*den)for v in fractions];divisor=gcd(*w)
        if divisor:w=[v//divisor for v in w]
        if(any(v>0 for v in w)or any(sum(v*int(row[j])for v,row in zip(w,rows))for j in range(F.shape[1]))
                or sum(v*int(c)for v,c in zip(w,b))>=0):continue
        weights=w;break
    if weights is None:return None
    negative=[int(selected[i-len(F)])for i,w in zip(support,weights)if i>=len(F)and w]
    if not negative:raise ValueError('base nonnegative model cannot be infeasible by itself')
    return dict(zero_words=negative,base_words_and_weights=[[int(i),w]for i,w in zip(support,weights)if i<len(F)and w],
        negative_zero_words_and_weights=[[int(selected[i-len(F)]),w]for i,w in zip(support,weights)if i>=len(F)and w],
        exact_integer_annihilation=True,exact_rhs=sum(w*int(v)for w,v in zip(weights,b)))


def solve_pair(modulus,L,R,a,b,seconds=.5,maximum_iterations=24,seed=0,initial=None,preload_trades=False):
    import gurobipy as gp
    from pysat.solvers import Solver
    from pysat.card import CardEnc,EncType
    from pysat.formula import CNF
    started=time.monotonic();deadline=started+seconds;F,valid,groups=square_case(modulus,L,R,a,b);rhs=(~valid).astype(np.int64)
    available=list(map(int,np.flatnonzero(valid)));literal={word:i+1 for i,word in enumerate(available)};cnf=CNF();cnf.nv=len(available)
    for group in groups:cnf.extend(CardEnc.equals([literal[int(w)]for w in group],bound=1,top_id=cnf.nv,encoding=EncType.seqcounter).clauses)
    result=dict(modulus=modulus,left_basis=list(L),right_basis=list(R),left_offset=a,right_offset=b,variables=len(L)+len(R),auxiliary_bits=0,
        status='bounded_witness_LP_search_unresolved_NOT_infeasibility',LP_queries=0,exact_trade_blocks=[],exact_Farkas_blocks=[],numerical_heuristic_blocks=0,
        all_arithmetic_representatives_eligible=True,unbounded_continuous_coefficients=True)
    left=[(a+sum(w*(word>>i&1)for i,w in enumerate(L)))%modulus for word in range(1<<len(L))]
    right=[(b+sum(w*(word>>i&1)for i,w in enumerate(R)))%modulus for word in range(1<<len(R))]
    necessary=pair_matching(modulus,left,right);result['pair_sum_necessary_test']=necessary
    if necessary['status']=='exact_pair_sum_Hall_obstruction':
        result.update(status='exact_pair_sum_Hall_obstruction_NO_LP_needed',seconds=time.monotonic()-started);return result
    if preload_trades:
        cuts,information=batch_rectangle_trades([(x,x*x%modulus)for x in left],right,maximum=8192)
        for trade in cuts:
            # Every cut is checked against this actual interface, not just
            # the producer's semantic labels, before going into the master.
            verify_rectangle_trade(trade,len(L)+len(R),valid)
            cnf.append([-literal[w]for w in trade['zero_words']])
        result['preloaded_trade_blocks']=cuts;result['trade_preload']=information
    with Solver(name='g4',bootstrap_with=cnf.clauses)as master,gp.Env(empty=True)as env:
        env.setParam('OutputFlag',0);env.setParam('ThreadLimit',1);env.start()
        E=F.astype(float)@np.asarray(initial,dtype=float)if initial is not None and len(initial)==F.shape[1]else np.zeros(len(F))
        preferred={int(min(group,key=lambda w:(E[w],int(w).bit_count(),int(w))))for group in groups}
        if initial is None:
            by_input={int(next(w for w in group if int(w)in preferred)):i for i,group in enumerate(groups)}
            chosen={i:word for word,i in by_input.items()}
            for item in necessary['matched_pairs']:
                for x,word in zip(item['root_values'],item['input_words']):chosen[x]=word|(item['output_word']<<len(L))
            preferred=set(chosen.values())
        master.set_phases([literal[w]if w in preferred else-literal[w]for w in available])
        with gp.Model('affine_square_witness_LP',env=env)as model:
            model.Params.OutputFlag=0;model.Params.Threads=1;model.Params.Method=1;model.Params.SoftMemLimit=.5
            model.Params.DualReductions=0;model.Params.InfUnbdInfo=1;model.Params.FeasibilityTol=1e-9
            q=model.addMVar(F.shape[1],lb=-gp.GRB.INFINITY);base=model.addMConstr(F.astype(float),q,gp.GRB.GREATER_EQUAL,rhs.astype(float));model.setObjective(0)
            for iteration in range(maximum_iterations):
                if deadline-time.monotonic()<.015:break
                if iteration==0:
                    # A phase hint is not a SAT warm start:the backend may
                    # ignore it. Test the explicit seeded witness first.
                    selected=[next(int(w)for w in group if int(w)in preferred)for group in groups]
                else:
                    state=timed_solve(master,min(.05,deadline-time.monotonic()))
                    if state is None:break
                    if state is False:result['status']='witness_master_exhausted_REQUIRES_all_block_and_RUP_audit';break
                    assignment={v for v in master.get_model()if v>0};selected=[int(next(w for w in group if literal[int(w)]in assignment))for group in groups]
                trade=find_rectangle_trade(selected,len(L),valid)
                if trade:
                    verify_rectangle_trade(trade,len(L)+len(R),valid);master.add_clause([-literal[w]for w in trade['zero_words']]);result['exact_trade_blocks'].append(trade);continue
                zero=model.addMConstr(-F[selected].astype(float),q,gp.GRB.GREATER_EQUAL,np.zeros(len(selected)))
                model.Params.TimeLimit=max(.005,deadline-time.monotonic());model.optimize();result['LP_queries']+=1
                if model.Status==gp.GRB.INFEASIBLE:
                    proof=exact_ray_conflict(F,rhs,selected,base.FarkasDual,zero.FarkasDual)
                    if proof:blocked=proof['zero_words'];result['exact_Farkas_blocks'].append(proof)
                    else:
                        support=np.flatnonzero(np.abs(zero.FarkasDual)>1e-8);blocked=[selected[int(i)]for i in support]or selected
                        result['numerical_heuristic_blocks']+=1
                    master.add_clause([-literal[w]for w in blocked]);model.remove(zero);continue
                if not model.SolCount:break
                point=np.asarray(q.X,dtype=float);result.update(status='complete_cube_continuous_LP_feasible_REQUIRES_integer_recovery',
                    selected_words=selected,continuous_coefficients=point.tolist())
                for candidate in common_denominator_candidates(point,F[selected],maximum=1000000,denominator_limit=4096):
                    if time.monotonic()>=deadline:break
                    if sum(map(abs,candidate))>=1<<52:continue
                    E=F.astype(np.int64)@np.asarray(candidate,dtype=np.int64)
                    if np.any(E<rhs)or any(not np.any(E[group]==0)for group in groups):continue
                    result.update(status='integer_affine_square_HIT_REQUIRES_independent_audit',coefficients=list(candidate),score=list(score(candidate)),
                        all_zero_words=list(map(int,np.flatnonzero(E==0))),minimum_energy=int(E.min()),minimum_invalid_energy=int(E[~valid].min()))
                    break
                break
    result['seconds']=time.monotonic()-started;return result


def control(catalog,output):
    from sat_qubo.modular_cache import load_modular_cache
    cache=load_modular_cache(catalog);results=[]
    for m in(5,11,13):
        e=cache[m,-1,True];r=solve_pair(m,e[2],e[4],0,0,seconds=8,initial=e[6])
        atomic_json(output.with_name(output.stem+f'.n{m}.json'),r)
        if not r.get('coefficients'):raise ValueError('known positive square control failed')
        results.append(r)
    unseeded=solve_pair(5,[1,2,3],[1,4],0,0,seconds=3)
    negative=solve_pair(7,[1,2,4],[1,2,4],0,0,seconds=3)
    if not unseeded.get('coefficients')or negative['pair_sum_necessary_test']['status']!='exact_pair_sum_Hall_obstruction':
        raise ValueError('unseeded positive/exact-trade negative controls failed')
    atomic_json(output,dict(status='known_square_witness_LP_controls_passed',results=results,unseeded=unseeded,negative=negative))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--control',action='store_true');p.add_argument('--catalog',type=Path);p.add_argument('--output',type=Path,required=True)
    a=p.parse_args()
    if a.control:control(a.catalog,a.output)
    else:p.error('use bounded portfolio driver or controls')
