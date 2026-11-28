"""Reuse scalar LP sense updates for exact local-fiber selector checks."""
import time
import numpy as np
from scripts.search_conditional_scalar_carry import set_classifier_truth
from scripts.probe_small_chart_cube_sat_lp import optimize_until_resolved
from compiler.fiber_threshold_classes import recover_classifier_conflict


class ThresholdOracle:
    def __init__(self,env,classes,selectors):
        import gurobipy as gp
        self.classes=classes;self.selectors=selectors;self.models=[]
        for cls in classes:
            A=np.asarray(cls['features'],dtype=np.int64)
            model=gp.Model('local_fiber_strict_classifier',env=env)
            model.Params.Threads=1;model.Params.SoftMemLimit=.4;model.Params.Method=1
            model.Params.FeasibilityTol=1e-9;model.Params.InfUnbdInfo=1;model.Params.DualReductions=0
            weights=model.addMVar(A.shape[1],lb=-gp.GRB.INFINITY)
            constraints=model.addMConstr(A.astype(float),weights,'>',np.ones(len(A)))
            model.setObjective(0);self.models.append((model,weights,constraints,A))

    def __enter__(self):return self

    def __exit__(self,exc_type,exc,tb):self.close()

    def check(self,index,chosen,deadline):
        import gurobipy as gp
        cls=self.classes[index];model,weights,constraints,A=self.models[index]
        labels=np.asarray([int(chosen[g]==pair[1])for g,pair in zip(cls['group_indices'],cls['words'])])
        if any(chosen[g]not in pair for g,pair in zip(cls['group_indices'],cls['words'])):
            raise ValueError('one actual representative per classifier group required')
        set_classifier_truth(constraints,labels)
        slices=optimize_until_resolved(model,min(deadline,time.monotonic()+1),initial=.1,maximum=.5)
        result=dict(numeric_status=int(model.Status),same_LP_slices=slices,exact_separator=None,conflict=None)
        if model.Status==gp.GRB.INFEASIBLE:
            result['conflict']=recover_classifier_conflict(self.classes,index,chosen,constraints.FarkasDual,self.selectors)
        elif model.SolCount:
            values=np.asarray(weights.X);signs=1-2*labels
            for denominator in range(1,1025):
                if np.max(abs(values*denominator),initial=0)>10**9:break
                integer=np.rint(values*denominator).astype(np.int64)
                if np.min(signs*(A@integer),initial=1)>=1:
                    result['exact_separator']=list(map(int,integer));break
        return result

    def close(self):
        for model,_,_,_ in self.models:model.dispose()


class PreferenceOracle:
    """Shared quadratic response score, including multiway arithmetic fibers."""
    def __init__(self, env, grammar, selectors):
        import gurobipy as gp
        self.grammar = grammar; self.selectors = selectors
        self.model = gp.Model('shared_quadratic_fiber_preferences', env=env)
        self.model.Params.Threads = 1; self.model.Params.SoftMemLimit = .4
        self.model.Params.Method = 1; self.model.Params.FeasibilityTol = 1e-9
        self.model.Params.InfUnbdInfo = 1; self.model.Params.DualReductions = 0
        self.weights = self.model.addMVar(len(grammar['score_terms']), lb=-gp.GRB.INFINITY)
        self.model.setObjective(0); self.constraints = None

    def __enter__(self): return self

    def __exit__(self, exc_type, exc, tb): self.model.dispose()

    def check(self, chosen, deadline):
        import gurobipy as gp
        from compiler.fiber_response_preferences import comparison_rows, recover_preference_conflict
        A, records = comparison_rows(self.grammar, chosen)
        if not records:
            return dict(exact_separator=[0] * len(self.grammar['score_terms']), conflict=None,
                        numeric_status=None, same_LP_slices=[])
        if self.constraints is not None:
            self.model.remove(self.constraints)
            # Commit row removals before constructing the next MConstr.
            # Otherwise Gurobi 13.0.3 can retain pre-compaction row indices
            # in its matrix handle, making a later FarkasDual read invalid.
            self.model.update()
        self.constraints = self.model.addMConstr(A.astype(float), self.weights, '>', np.ones(len(A)))
        slices = optimize_until_resolved(self.model, min(deadline, time.monotonic() + 2), initial=.1, maximum=.5)
        result = dict(numeric_status=int(self.model.Status), same_LP_slices=slices,
                      exact_separator=None, conflict=None)
        if self.model.Status == gp.GRB.INFEASIBLE:
            result['conflict'] = recover_preference_conflict(self.grammar, records, self.constraints.FarkasDual, self.selectors)
        elif self.model.SolCount:
            values = np.asarray(self.weights.X)
            for denominator in range(1, 1025):
                if np.max(abs(values * denominator), initial=0) > 10**9: break
                integer = np.rint(values * denominator).astype(np.int64)
                if np.min(A @ integer, initial=1) >= 1:
                    result['exact_separator'] = list(map(int, integer)); break
        return result
