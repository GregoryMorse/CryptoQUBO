"""Five literal inputs, two outputs, exact local zero-relation synthesis."""
import time

import numpy as np

from compiler.arithmetic_graph_cells import closure_implications
from compiler.local_quadratic_separator import replay_zero_dual,separate_local_relation


def extend_anchor(projection, anchor, extra_input):
    inputs=[*anchor['inputs'],extra_input]
    if len(set(inputs))!=5:raise ValueError('fifth input must be distinct')
    A=projection['prepared']['A'];patterns=projection['bits'][:,inputs]@(1<<np.arange(5))
    present,first=np.unique(patterns,return_index=True)
    refs=np.zeros(32,dtype=np.int64);refs[present]=first
    differences=A-A[refs[patterns]]
    return dict(anchor,inputs=inputs,patterns=patterns,present=list(map(int,present)),
                local_affine_table=A[refs],target_table=anchor['target_table'][np.arange(32)&15],
                within_pattern_differences=np.unique(differences[np.any(differences,axis=1)],axis=0))


def transported_signed_implications(care,certificates,*,use_orbits=True):
    """Carry exact energy implications between rings, never outside target care.

    Signed bit flips and an output swap preserve the quadratic feature space.
    The target care condition is on the entire signed dependence, not just
    its premise or the one bad word that originally motivated the cut.
    """
    care=set(care);rules=set();flips=[0]
    if use_orbits:flips=[k for k in range(32) if {x^k for x in care}==care]
    for cert in certificates:
        required,implied=replay_zero_dual(7,cert)
        if any((w&31) not in care for w in required+implied):continue
        for k in flips:
            for swap in range(2 if use_orbits else 1):
                for out_flip in range(4 if use_orbits else 1):
                    def relabel(w):
                        out=w>>5
                        if swap:out=((out&1)<<1)|(out>>1)
                        return ((w&31)^k)|((out^out_flip)<<5)
                    s=tuple(sorted(map(relabel,required)))
                    for w in implied:rules.add((s,relabel(w)))
    return sorted(rules)


def solve_five(data,catalog,*,seconds=25,stepped_cuts=(),care_signed=False,signed_cuts=(),signed_orbits=True):
    """Use exact six-native slices, then replay seven-native LP certificates."""
    import z3

    if not 1<=seconds<=90 or len(data['inputs'])!=5:raise ValueError('bounded five-input synthesis required')
    start=time.monotonic();order=data['effective_modulus'];width=order.bit_length()-1
    A=data['local_affine_table'];target=data['target_table'];present=data['present'];care=set(present)
    D=[z3.BitVec(f'd{j}',width) for j in range(A.shape[1])]
    a,b=z3.BitVecs('a b',width);zero=z3.BitVecVal(0,width)
    F={x:z3.Bool(f'f{x}') for x in present};G={x:z3.Bool(f'g{x}') for x in present}
    solver=z3.SolverFor('QF_BV')
    def dot(row):return sum((int(v)*d for v,d in zip(row,D) if v),zero)
    affine={x:dot(A[x]) for x in present}
    def chosen(word):
        x=word&31;y=word>>5
        return z3.And(F[x] if y&1 else z3.Not(F[x]),G[x] if y&2 else z3.Not(G[x]))
    # The row equation says the chosen output code is legal. Another code
    # on that *same input* is legal iff it has the same weighted value.
    # Do not bit-blast the entire affine decoder inside every geometric cut.
    weights=(zero,a,b,a+b)
    equal_code=[[z3.simplify(u==v) for u in weights] for v in weights]
    represented={w:z3.Or([z3.And(chosen((w&31)|(code<<5)),eq)
                           for code,eq in enumerate(equal_code[w>>5])])
                 for w in range(128) if (w&31) in care}
    def legal(word):
        return represented.get(word,z3.BoolVal(True))
    def cut(support,bad):solver.add(z3.Implies(z3.And([chosen(w) for w in support]),legal(bad)))
    # Complement either output and shift the affine offset to make each
    # weight a least-absolute representative, then permute the outputs.
    solver.add(z3.ULE(a,b),z3.ULE(b,order//2),z3.Or(a!=zero,b!=zero))
    for x in present:
        solver.add(affine[x]+z3.If(F[x],a,zero)+z3.If(G[x],b,zero)==int(target[x]))
    for row in data['within_pattern_differences']:solver.add(dot(row)==zero)
    # Anchor rules are valid on either constant slice. A missing promised
    # word may not be used as a required zero. Legality outside care is free.
    def expand(w,z):return (w&15)+16*z+32*(w>>4)
    for rule in (() if care_signed else stepped_cuts):
        for z in range(2):
            support=[expand(w,z) for w in rule['required_zero_points']]
            if all((w&31) in care for w in support):cut(support,expand(rule['implied_zero_point'],z))
    if signed_cuts and not care_signed:raise ValueError('signed cut transfer requires signed care mode')
    transferred=transported_signed_implications(care,signed_cuts,use_orbits=signed_orbits)
    for support,bad in transferred:cut(support,bad)
    iterations=sliced=0;duals=[];slice_certificates=[]
    def report(status,**more):
        return dict(status=status,seconds=time.monotonic()-start,iterations=iterations,
                    six_native_implications=sliced,seven_native_certificates=duals,
                    slice_implication_certificates=slice_certificates,
                    transferred_signed_implications=len(transferred),
                    coefficient_cap_used=False,care_patterns=len(present),care_signed=care_signed,**more)
    while time.monotonic()-start<seconds:
        solver.set(timeout=max(1,int(1000*(seconds-(time.monotonic()-start)))))
        status=solver.check()
        if status==z3.unsat:return report('exact_master_UNSAT_fixed_five_input_scope',exact_master_SMT2=solver.to_smt2())
        if status!=z3.sat:return report('deadline_or_unknown_NOT_infeasibility',reason=solver.reason_unknown())
        iterations+=1;model=solver.model()
        def value(v):return int(model.eval(v,model_completion=True).as_long())
        def bit(v):return int(z3.is_true(model.eval(v,model_completion=True)))
        d=np.array([value(v) for v in D],dtype=np.int64);weights=[value(a),value(b)]
        code={x:bit(F[x])+2*bit(G[x]) for x in present};readout=A@d
        forbidden=sum(1<<(x+32*y) for x in present for y in range(4) if
                      (int(readout[x]-target[x])+(y&1)*weights[0]+(y>>1)*weights[1])%order)
        required=sum(1<<(x+32*y) for x,y in code.items())
        if required&forbidden or np.any(data['within_pattern_differences']@d%order):
            raise ValueError('five-input arithmetic master failed independent integer replay')
        found=False
        for z in (() if care_signed else range(2)):
            req=sum(1<<w for w in range(64) if required>>expand(w,z)&1)
            bad=sum(1<<w for w in range(64) if forbidden>>expand(w,z)&1)
            for rule in closure_implications(catalog,req,forbidden=bad,limit=3):
                cut([expand(w,z) for w in rule['required_zero_points']],expand(rule['implied_zero_point'],z))
                slice_certificates.append(rule);sliced+=1;found=True
        if found:continue
        nonnegative_on=(sum(1<<(x+32*y) for x in present for y in range(4)) if care_signed else None)
        result=separate_local_relation(7,required,forbidden,nonnegative_on=nonnegative_on,
                                       seconds=min(1,max(.05,seconds-(time.monotonic()-start))))
        if result['status']=='exact_zero_implication':
            duals.append(result)
            if care_signed:
                for support,bad in transported_signed_implications(care,[result],use_orbits=signed_orbits):cut(support,bad)
            else:
                for bad in result['contradicting_positive_points']:cut(result['required_zero_points'],bad)
        elif result['status']=='verified':
            return report('integer_verified_five_input_relation',graph_code=sum(y<<(2*x) for x,y in code.items()),
                          local_affine_coefficients=d.tolist(),output_weights=weights,relation=result)
        else:return report('local_separator_unresolved_NOT_infeasibility',separator_result=result)
    return report('deadline_or_unknown_NOT_infeasibility')
