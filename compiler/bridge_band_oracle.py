"""LP-first necessary band oracle with exact label-theory cuts.

Centered(2,3)count: F=sum(w_i*(2x_i-1)),|F|<=6 everywhere,
|F|<=2 on parity1 rows,and|F|>=4 on parity0 rows. Global sign
reversal preserves these labels,so ANY one parity0row may anchorF>=4.
The LP imposes only this one outside margin;success is not a cell.
An integerFarkas contradiction learns only the used inside labels and
that outside anchor. Integer weights are never accepted without replay.
"""
import numpy as np
from scripts.probe_conditional_scalar_charts import compact_farkas


def verify_cut(spins, proof):
    Z=np.asarray(spins)
    if (Z.ndim!=2 or not 1<=len(Z)<=8192 or not 1<=Z.shape[1]<=48
            or np.any((Z!=-1)&(Z!=1))):
        raise ValueError('bounded exact parent spin matrix required')
    N=len(Z);anchor=proof['anchor'];inside=tuple(proof['inside_rows']);weights=proof['weights']
    if (type(anchor)is not int or not 0<=anchor<N or anchor in inside
            or len(inside)!=len(set(inside))or any(type(i)is not int or not 0<=i<N for i in inside)
            or not weights or len({i for i,_ in weights})!=len(weights)
            or any(type(i)is not int or not 0<=i<3*N or type(v)is not int or v>=0 for i,v in weights)
            or sum(abs(v)for _,v in weights)>=2**40):
        raise ValueError('exact bounded bridge-band support and negativeGEweights required')
    total=np.zeros(Z.shape[1],dtype=np.int64);rhs=0;inside=set(inside)
    for index,weight in weights:
        if index<2*N:
            point=index%N;row=Z[point]if index<N else-Z[point]
            bound=-2 if point in inside else-6
        else:
            point=index-2*N;row=Z[point];bound=4 if point==anchor else-6
        total+=weight*row
        rhs+=weight*bound
    if np.any(total)or rhs>=0 or rhs!=proof['exact_right_hand_sum']:
        raise ValueError('bridge-bandFarkas contradiction failed exact integer replay')
    return dict(all_coefficients_cancel_exactly=True,exact_negative_rhs=rhs,
        implication='anchorlabel0 AND all namedinside labels1 are incompatible with ANYreal centeredbridgeform',
        no_integer_or_physical_coefficient_cap_used=True)


class BridgeBandOracle:
    def __init__(self, environment, spins):
        import gurobipy as gp
        Z=np.asarray(spins,dtype=np.int64)
        if (Z.ndim!=2 or not 1<=len(Z)<=8192 or not 1<=Z.shape[1]<=48 or np.any((Z!=-1)&(Z!=1))):
            raise ValueError('bounded complete exact parent spins required')
        self.Z=Z;self.matrix=np.vstack((Z,-Z,Z));N=len(Z)
        self.model=gp.Model('necessary_centered_bridge_band',env=environment)
        self.model.Params.OutputFlag=0;self.model.Params.Threads=1;self.model.Params.SoftMemLimit=.6
        self.model.Params.Method=1;self.model.Params.FeasibilityTol=1e-9
        self.model.Params.DualReductions=0;self.model.Params.InfUnbdInfo=1
        self.w=self.model.addMVar(Z.shape[1],lb=-gp.GRB.INFINITY)
        self.constraints=self.model.addMConstr(self.matrix,self.w,gp.GRB.GREATER_EQUAL,np.full(3*N,-6))
        self.model.setObjective(0)

    def close(self):
        self.model.dispose()

    def query(self, labels, *, seconds=.5):
        import gurobipy as gp
        labels=np.asarray(labels)
        if (labels.shape!=(len(self.Z),)or np.any((labels!=0)&(labels!=1))
                or not .01<=seconds<=2 or not np.any(labels==0)or not np.any(labels==1)):
            raise ValueError('nonconstant Boolean labels and finiteLPbudget required')
        labels=labels.astype(np.int64);N=len(labels);anchor=int(np.flatnonzero(labels==0)[0])
        rhs=np.r_[np.where(labels,-2,-6),np.where(labels,-2,-6),np.full(N,-6)]
        rhs[2*N+anchor]=4
        self.constraints.RHS=rhs;self.model.Params.TimeLimit=seconds;self.model.optimize()
        result=dict(status='bridge_LP_budget_NOT_a_decision',LP_status=int(self.model.Status),anchor=anchor)
        if self.model.Status==gp.GRB.INFEASIBLE:
            recovered=compact_farkas(self.matrix,rhs,len(rhs),np.asarray(self.constraints.FarkasDual))
            if recovered is None:
                result['status']='numerical_bridge_LP_reject_NOT_exact_cut'
                return result
            inside=sorted({i%N for i,w in recovered['weights']if i<2*N and labels[i%N]})
            proof=dict(anchor=anchor,inside_rows=inside,weights=recovered['weights'],
                exact_right_hand_sum=recovered['exact_right_hand_sum'])
            checked=verify_cut(self.Z,proof)
            if labels[anchor]or any(labels[i]!=1 for i in inside):
                raise ValueError('exact bridge cut does not reject the actual current labels')
            result.update(status='exact_bridge_band_label_cut',certificate=proof,independent_integer_replay=checked)
        elif self.model.SolCount:
            weights=np.asarray(self.w.X)
            if np.max(rhs-self.matrix@weights)>1e-7:
                raise ValueError('continuous band oracle returned a point violating its own constraints')
            result.update(status='continuous_bridge_anchor_survivor_NOT_cell',weights=list(map(float,weights)))
        return result
