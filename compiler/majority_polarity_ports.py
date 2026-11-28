"""Expose the entire polarity orbit of an existing AND/majority for free.

If m=MAJ(a,b,c), then MAJ(!a,b,c)=b+c-m. Complementation and
permutation give all eight input polarities, using integer-affine wires
only. If m=ab, then (!a)b=b-m, a(!b)=a-m and (!a)(!b)=1-a-b+m.

These identities are universal Boolean identities, not inverse-chart fits.
The complete chart replay additionally validates source-bound definitions,
including nested typed lifts and complemented physical coordinates. A new
count root may safely consume these wires even when they are not Boolean
off the source zero set: P(T) is nonnegative for every integer T.
"""
import itertools
import numpy as np
from compiler.affine_count_circuit import expression, add, scale, literal
from compiler.certified_cell_program import substitute_form
from compiler.butterfly_rewriter import program_for
from compiler.affine_port_dyadic_lift import wires
from compiler.boolean_readout_module import packed


def oriented_output(inputs, output, phase):
    k=len(inputs)
    if k not in (2,3)or type(phase)is not int or not 0<=phase<1<<k:
        raise ValueError('two/three-input Boolean polarity orbit required')
    if k==2:
        return (output,add(inputs[1],scale(output,-1)),add(inputs[0],scale(output,-1)),
                add(expression(1),scale(inputs[0],-1),scale(inputs[1],-1),output))[phase]
    if not phase:return output
    if phase.bit_count()==1:
        return add(*(p for i,p in enumerate(inputs)if not phase>>i&1),scale(output,-1))
    return literal(oriented_output(inputs,output,phase^7),1)


def definitions(source,depth=0):
    if depth>4:raise ValueError('bounded typed polarity-orbit ancestry required')
    result=[]
    for a in program_for(source)['atoms']:
        if 'majority'in a:
            result.append((a['majority']['output'],a['majority']['inputs']))
    if 'affine_count_dag'in source:
        result.extend((g['carry_axes'][0],g['inputs'])for g in source['affine_count_dag']['gates']
                      if len(g['carry_axes'])==1 and len(g['inputs'])in(2,3))
    if 'affine_port_lift'in source and not source['affine_port_lift'].get('post_transforms'):
        proof=source['affine_port_lift'];parent=proof['parent'];old=parent['variables']
        raw=definitions(parent,depth+1)
        # General integer counts have no claimed two/three-input Boolean
        # definition. Retain ancestor definitions, not invented new ones.
        cells=[*proof.get('prefix',[]),*proof.get('cells',[])]
        raw.extend((old+j,[literal(p,c['phase']>>i&1)for i,p in enumerate(c['inputs'])])for j,c in enumerate(cells))
        gauge=proof.get('coordinate_complement',0)
        aliases=[literal(expression(0,[(i,1)]),gauge>>i&1)for i in range(source['variables'])]
        for out,parts in raw:
            incoming=[substitute_form(p,aliases)for p in parts]
            if gauge>>out&1:
                # A complemented AND output is not an AND of complemented
                # inputs; defer this rare case instead of a false definition.
                if len(parts)==2:continue
                incoming=[literal(p,1)for p in incoming]
            result.append((out,incoming))
    unique={}
    for out,parts in result:
        key=(out,tuple(sorted((p['constant'],tuple(map(tuple,p['terms'])))for p in parts)))
        unique.setdefault(key,(out,parts))
    return list(unique.values())


def orbit_wires(source,zeros):
    n=source['variables'];raw=np.asarray(zeros,dtype=np.uint64)
    if not 1<=n<=48 or not 1<=len(raw)<=8192:
        raise ValueError('bounded complete polarity-orbit chart required')
    B=((raw[:,None]>>np.arange(n,dtype=np.uint64))&1).astype(np.int64)
    mask=(1<<len(raw))-1;available=wires(source,zeros)
    seen={min(p['truth'],p['truth']^mask)for p in available};added=[];checked=0
    def values(form):
        if expression(form['constant'],form['terms'])!=form or any(not 0<=i<n for i,_ in form['terms']):
            raise ValueError('canonical available polarity-orbit form required')
        result=np.full(len(raw),form['constant'],dtype=np.int64)
        for i,w in form['terms']:result+=w*B[:,i]
        return result
    for output,parts in definitions(source):
        original=[values(p)for p in parts];k=len(parts)
        if any(np.any((v!=0)&(v!=1))for v in original):
            raise ValueError('declared gate input is non-Boolean on complete source chart')
        expected=(sum(original)>=2).astype(np.int64)
        if not np.array_equal(expected,B[:,output]):raise ValueError('source-bound gate definition changed')
        checked+=1
        for phase in range(1,1<<k):
            form=oriented_output(parts,expression(0,[(output,1)]),phase)
            column=values(form);want=(sum(1-v if phase>>j&1 else v for j,v in enumerate(original))>=2).astype(np.int64)
            if not np.array_equal(column,want):raise ValueError('universal polarity identity failed integer replay')
            truth=packed(column);key=min(truth,truth^mask)
            if not key or key in seen:continue
            seen.add(key);port=dict(name='polarity:'+str(output)+':'+str(phase),form=form,truth=truth,
                virtual=True,origin=dict(output=output,phase=phase,inputs=parts,
                    rule='universal_majority_or_AND_polarity_orbit'))
            added.append(port)
    return available,added,dict(definitions_checked=checked,base_wires=len(available),new_free_polarity_wires=len(added),
        complete_source_chart_rows=len(raw),new_physical_variables=0,
        uniform_inverse_recurrence_NOT_proved=True)
