"""Tiny unrestricted zero-auxiliary QUBO feasibility on a complete local cube."""
from fractions import Fraction
from math import gcd,lcm
from collections import Counter
import numpy as np
from scripts.polish_streaming_fixed_leaf import features


def verify_local_cell(q,F,patterns,bad):
    if len(q)!=F.shape[1]or any(type(v)is not int for v in q)or sum(map(abs,q))>=2**50:raise ValueError('literal bounded integer local quadratic required')
    E=F.astype(np.int64)@np.asarray(q,dtype=np.int64)
    if np.min(E)<0 or np.any(E[patterns])or E[bad]<1:raise ValueError('full local cube,teacher zeroes and bad-pattern separation failed')
    return dict(full_cube_assignments=len(F),all_teacher_patterns_zero=True,wrong_pattern_energy=int(E[bad]))


class LocalBooleanCellOracle:
    def __init__(self,arity,env):
        if not 6<=arity<=8:raise ValueError('bounded6..8coordinate local oracle required')
        self.arity=arity;self.env=env;_,self.F=features(range(1<<arity),arity);self.cache={};self.calls=0;self.exact_points=0
        self.status_counts=Counter();self.numeric_feasible=0;self.unrecovered_points=[]

    def solve(self,mask,bad,*,seconds=1):
        import gurobipy as gp
        key=(mask,bad)
        if key in self.cache:return self.cache[key]
        patterns=[i for i in range(1<<self.arity)if mask>>i&1];self.calls+=1
        if bad in patterns:self.cache[key]=None;return None
        F=self.F;nf=F.shape[1];point=None
        with gp.Model('full_local_Boolean_quadratic_cell',env=self.env)as model:
            model.Params.Threads=1;model.Params.OutputFlag=0;model.Params.TimeLimit=seconds;model.Params.SoftMemLimit=.5
            model.Params.FeasibilityTol=1e-9;model.Params.OptimalityTol=1e-9
            q=model.addMVar(nf,lb=-gp.GRB.INFINITY);radius=model.addVar(lb=0)
            model.addConstr(F.astype(float)@q>=0);model.addConstr(F[patterns].astype(float)@q==0);model.addConstr(F[bad].astype(float)@q>=1)
            model.addConstr(q<=radius);model.addConstr(q>=-radius);model.setObjective(radius);model.optimize()
            self.status_counts[int(model.Status)]+=1
            if model.SolCount:point=q.X.copy();self.numeric_feasible+=1
        result=None
        if point is not None:
            candidates=([round(v*D)for v in point]for D in range(1,129));extra=[]
            for limit in(128,1024,10000,100000):
                fractions=[Fraction(float(v)).limit_denominator(limit)for v in point];D=lcm(*(v.denominator for v in fractions))
                if D.bit_length()<48:extra.append([int(v*D)for v in fractions])
            for values in __import__('itertools').chain(candidates,extra):
                common=gcd(*values)
                if not common:continue
                values=[v//common for v in values]
                try:checked=verify_local_cell(values,F,patterns,bad)
                except ValueError:continue
                result=dict(coefficients=values,quality=(max(map(abs,values)),sum(bool(v)for v in values),sum(map(abs,values))),verification=checked)
                self.exact_points+=1;break
            if result is None and len(self.unrecovered_points)<3:
                self.unrecovered_points.append(dict(teacher_mask=mask,bad_pattern=bad,numeric_coefficients=point.tolist()))
        # None is only a search miss:it may include a numeric failure/deadline,
        # and is never exported as an exact infeasibility certificate.
        self.cache[key]=result;return result
