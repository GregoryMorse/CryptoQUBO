"""Seed collective carry coordinates with two actual majority graphs.

Transfer the exact old chart to the latest decoder,then combine two known
Boolean gate outputs with a rank-six residual's three parity products.
All four projected outputs are counted. Products of arbitrary parities are
proposed functions,NOT free implemented gates or a claimed leaf.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.decompose_verified_root_cells import inverse_expressions
from scripts.verify_collective_release_rechart import verify_record
from scripts.probe_promoted_orbit_parent_band import audited_active_core
from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
from scripts.synthesize_projected_rank_carry_cells import factor_alternating,parity_preserving_projection
from scripts.polish_streaming_fixed_leaf import atomic_json
from sat_qubo.dyadic_decoder_gauge import verify_common_half,balance_promoted_top_phase
from scripts.probe_carry_quadratic_rank import rank


def substitute_form(form,expressions):
    c,row=form;n=len(expressions);out=[0]*n
    if len(row)!=n or any(len(a)!=n for _,a in expressions):raise ValueError('aligned complete affine forms required')
    for a,(d,values)in zip(row,expressions):
        c+=a*d
        for j,v in enumerate(values):out[j]+=a*v
    return c,tuple(out)


def projection_rows(kernel):
    return tuple(sum(((parity_preserving_projection(1<<j,kernel)>>i)&1)<<j for j in range(5))for i in range(4))


def parity_preserving_output_bases():
    """ALL surjective GF2^5->GF2^4 parity-preserving maps modulo S4.

    Sorted independent row masks quotient only output permutations,which
    preserve quadratic feasibility. General GL4 output changes do NOT,so
    one basis per kernel would miss55of56classes at that same kernel.
    """
    answer=[]
    for a,b,c in combinations(range(1,32),3):
        d=31^a^b^c
        if not c<d<32 or rank((a,b,c,d))!=4:continue
        rows=(a,b,c,d);null=[h for h in range(1,32)if all((h&r).bit_count()%2==0 for r in rows)]
        if len(null)!=1 or null[0].bit_count()%2:raise ValueError('output map lost its one-dimensional even kernel')
        answer.append((null[0],rows))
    if len(answer)!=840:raise ValueError('complete finite parity-preserving output-basis count differs')
    return tuple(answer)


def prepare(reference,old_reference,geometry,partials,output,manifest,*,maximum_partials=2,seeds=(0,1),
        all_output_bases=False,exclude_existing=None):
    started=time.monotonic();target=json.loads(reference.read_text());old=json.loads(old_reference.read_text())
    chart=json.loads(geometry.read_text());partial=json.loads(partials.read_text());digest=hashlib.sha256(old_reference.read_bytes()).hexdigest()
    if (target['status']!='complete_integer_leaf_independently_verified'or old['status']!='complete_integer_leaf_independently_verified'
            or chart['source_case']!=old['case']or partial['reference_sha256']!=digest
            or not 1<=maximum_partials<=8 or not seeds or len(seeds)>3):
        raise ValueError('matching verified source,decoder,and partial-state snapshots required')
    matches=[r for r in chart['cases']if r['case']==target['case']]
    if len(matches)!=1:raise ValueError('unique latest target decoder required')
    record=matches[0];raw=record['pre_gauge_record'];derivation=raw['derivations'][0]
    affine=verify_record(old['case'],derivation['forms'],raw)
    gauge=verify_common_half(raw['case'],record['case'],record['common_half_gauge_phase'])
    n=target['case']['width'];inverse=inverse_expressions(n,derivation)
    extended=tuple((c,(*row,0))for c,row in inverse)+((0,(*([0]*n),1)),)
    base=audited_active_core(target['shared_leaf']);g=promoted_geometry(base)
    if (n!=25 or any(tuple(base[s+'_weights'])!=tuple(target['case'][s+'_weights'])for s in('left','right'))
            or set(base['selected'])!=set(target['case']['selected'])):
        raise ValueError('latest full native zero chart differs from the reviewed decoder')
    old_words=[]
    for w in g['words']:
        values=[c+sum(a*(w>>i&1)for i,a in enumerate(row))for c,row in extended]
        if any(v not in(0,1)for v in values):raise ValueError('inverse chart is not Boolean on complete current care')
        old_words.append(sum(v<<i for i,v in enumerate(values)))
    if {w&((1<<n)-1)for w in old_words}!=set(old['case']['selected'])or len(set(old_words))!=len(old_words):
        raise ValueError('inverse map lost old-care completeness or promoted input')
    exclusions=set()
    if exclude_existing is not None:
        earlier=json.loads(exclude_existing.read_text())
        if (earlier['reference_sha256']!=hashlib.sha256(reference.read_bytes()).hexdigest()
                or earlier['partials_sha256']!=hashlib.sha256(partials.read_bytes()).hexdigest()):
            raise ValueError('previous output bases are from a different source or partial-state bank')
        exclusions={(v['partial_index'],v['seed'],tuple(sorted(v.get('projection_rows',projection_rows(v['kernel'])))))for v in earlier['variants']}
    maps=parity_preserving_output_bases()if all_output_bases else tuple((h,projection_rows(h))for h in range(1,32)if h.bit_count()%2==0)
    variants=[];latent_cases=[];seen=set();excluded=0;bank=partial['partial_two_gate_rank6_states'][:maximum_partials]
    for pi,state in enumerate(bank):
        if state['residual_rank']!=6 or len(state['known_cells'])!=2:raise ValueError('two actual gates and rank-six residual required')
        known=[];descriptors=[]
        for cell in state['known_cells']:
            forms=tuple(substitute_form(form,extended)for form in cell['forms']);values=[]
            for w in g['words']:
                bits=[c+sum(a*(w>>i&1)for i,a in enumerate(row))for c,row in forms]
                if any(v not in(0,1)for v in bits):raise ValueError('transferred known gate input lost its Boolean domain')
                values.append(int(all(bits))if cell['kind']=='and'else int(sum(bits)>=2))
            known.append(values);descriptors.append(dict(kind=cell['kind'],forms=forms))
        for seed in seeds:
            factors=factor_alternating(tuple(state['residual_alternating_matrix_rows']),seed)
            if len(factors)!=3:raise ValueError('expected exactly three residual rank-two factors')
            latent=[];parity=0
            for j,(w,oldword)in enumerate(zip(g['words'],old_words)):
                code=known[0][j]+2*known[1][j]
                for k,(a,b)in enumerate(factors):
                    code|=((a&oldword).bit_count()%2)*((b&oldword).bit_count()%2)<<(k+2)
                latent.append(code);parity|=(code.bit_count()&1)<<j
            rem,mask=g['span'].reduce(g['carry']^parity)
            if rem:raise ValueError('hybrid known gates plus residual products do not correct the actual current carry')
            phase=tuple(mask>>i&1 for i in range(n+2));accounting=balance_promoted_top_phase(base,phase,4)
            common=dict(latent_values=latent,known_two_gate_functions=descriptors,
                residual_product_factors=factors,phase=phase,port_accounting=accounting)
            latent_index=len(latent_cases)
            if all_output_bases:latent_cases.append(common)
            for kernel,rows in maps:
                if(pi,seed,tuple(sorted(rows)))in exclusions:excluded+=1;continue
                codes=tuple(sum(((v&r).bit_count()&1)<<j for j,r in enumerate(rows))for v in latent)
                if codes in seen:continue
                seen.add(codes);variant=dict(seed=seed,kernel=kernel,partial_index=pi,
                    projection_rows=rows,balance_top_phase=True)
                if all_output_bases:variant['latent_case_index']=latent_index
                else:variant.update(output_codes=codes,**{k:v for k,v in common.items()if k!='latent_values'})
                variants.append(variant)
    if not variants:raise ValueError('no hybrid proposals prepared')
    report=dict(format='cryptoqubo.hybrid-projected-carry-proposals.v1',reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest(),
        old_reference_sha256=digest,geometry_sha256=hashlib.sha256(geometry.read_bytes()).hexdigest(),
        partials_sha256=hashlib.sha256(partials.read_bytes()).hexdigest(),source=target['shared_leaf'],parent_case=target['case'],
        source_active_cube_audit=base['independent_active_cube_audit'],decoder_affine_replay=affine,decoder_product_gauge_replay=gauge,
        input_words=g['words'],inputs=n+1,outputs=4,variants=variants,latent_cases=latent_cases,
        proposals_are_NOT_feasible_QUBOs=True,
        all_parity_preserving_linear_output_bases_up_to_permutation=all_output_bases,
        excluded_previously_tested_output_bases=excluded,
        two_known_graph_outputs_plus_three_NOT_free_parity_product_functions=True,
        all_four_nonlinear_outputs_counted=True,public_catalog_mutated=False,uniform_linear_compiler_proved=False,
        seconds=time.monotonic()-started)
    atomic_json(output,report);directory=manifest.parent/manifest.stem.removesuffix('_manifest')
    atomic_json(manifest,dict(output_directory=directory.as_posix(),jobs=[dict(name=f'hybrid_zero_closure{i}',threads=1,
        args=['scripts/filter_projected_teacher_zero_closure.py','--source',output.as_posix(),'--case-index',str(i),
            '--output',(directory/f'case{i}.json').as_posix(),'--seconds','30'])for i in range(len(variants))]))
    print(dict(proposals=len(variants),partial_states=len(bank),counted_child_ports=sorted(
        {c['port_accounting']['child_disjoint_ports']for c in latent_cases}if all_output_bases else
        {v['port_accounting']['child_disjoint_ports']for v in variants})),flush=True)
    return report


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in('reference','old-reference','geometry','partials','output','manifest'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--maximum-partials',type=int,default=2);p.add_argument('--seeds',default='0,1')
    p.add_argument('--all-output-bases',action='store_true');p.add_argument('--exclude-existing',type=Path)
    a=p.parse_args();prepare(a.reference,a.old_reference,a.geometry,a.partials,a.output,a.manifest,
        maximum_partials=a.maximum_partials,seeds=tuple(map(int,a.seeds.split(','))),
        all_output_bases=a.all_output_bases,exclude_existing=a.exclude_existing)
