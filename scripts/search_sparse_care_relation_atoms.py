"""Bounded joint ANY-code/affine-phase carry synthesis with published relation cells.

Only the 2048 composition-verified parent care inputs are materialized. SAT
labels/selectors/phase bits are search variables,not physical QUBO auxiliaries.
Every positive cell sum is independently compiled and checked on all care/output
pairs. A conditional carry certificate is NOT itself a complete modular leaf.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,sys,time
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.sparse_care_atom_sat import SparseRelationAtom,synthesize_sparse_care_atoms,verify_sparse_solution
from compiler.integer_safe_boolean_cells import extend_on_affine_forms,verify_integer_safe_substitution
from compiler.affine_root_qubo import affine_count_gate_penalty
from scripts.polish_streaming_fixed_leaf import atomic_json,score


def digest(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def load_atlas(path):
    # NpzFile.__getitem__ decompresses the ENTIRE member on every lookup.
    # Materialize once:per-atom compressed-array reads made the large pilot
    # spend its whole wall limit in hydration before SAT had even started.
    with np.load(path,allow_pickle=False)as archive:
        return {key:archive[key]for key in('coefficients','zero_masks','families')}


def template_indices(atlas,count):
    """A deliberate finite diverse pilot,NOT an exhaustive six-cell search."""
    groups={};Q=atlas['coefficients'];families=atlas['families'];masks=atlas['zero_masks']
    for i in range(len(Q)):
        if int(families[i])not in(1,4,6,7,8)or np.max(np.abs(Q[i]))>1:continue
        local=tuple(sum(((int(masks[i])>>(x+(y<<3)))&1)<<y for y in range(8))for x in range(8))
        if not all(local):continue
        profile=tuple(sorted(v.bit_count()for v in local))
        key=(int(families[i]),profile,int(np.count_nonzero(Q[i])))
        groups.setdefault(key,[]).append(i)
    selected=[];offset=0
    while len(selected)<count:
        fresh=[v[offset]for _,v in sorted(groups.items())if len(v)>offset]
        if not fresh:break
        selected.extend(fresh[:count-len(selected)]);offset+=1
    return selected,sum(map(len,groups.values()))


def prepare(identity,parent_carry,next_carry,preflight,atlas_path,output,*,outputs,templates=64,control=False):
    from scripts.probe_promoted_orbit_carry_cells import promoted_geometry
    from scripts.profile_composed_next_carry import composed_base_identity
    source=json.loads(identity.read_text());old=json.loads(parent_carry.read_text());nxt=json.loads(next_carry.read_text())
    checked=json.loads(preflight.read_text());base=checked['source_base'];g=promoted_geometry(base)
    if(source['inputs']!=33 or source['outputs']!=8 or source['input_words']!=list(g['words'])
            or composed_base_identity(base)!=composed_base_identity(nxt['parent_base'])
            or source['carry_sha256']!=digest(next_carry)):
        raise ValueError('fresh exact parent replay and actual eight-output source required')
    groups=[];seen={};seed_features=[]
    cells=list(nxt['cells'])+([]if control else list(old['cells']))
    for index,cell in enumerate(cells):
        if cell['kind']!='majority' or len(cell['forms'])!=3:raise ValueError('reviewed three-input actual root cells required')
        forms=[(c,tuple(row)+(0,)*(33-len(row)))for c,row in cell['forms']]
        if any(len(row)!=33 for _,row in forms):raise ValueError('actual old-input affine forms required')
        pattern=[]
        for word in g['words']:
            values=[c+sum(a*(word>>i&1)for i,a in enumerate(row))for c,row in forms]
            if any(v not in(0,1)for v in values):raise ValueError('input affine root not Boolean on fresh care')
            pattern.append(sum(v<<i for i,v in enumerate(values)))
        key=tuple(pattern)
        if key not in seen:
            seen[key]=len(groups);groups.append(dict(forms=forms,patterns=pattern,source_gate=index))
        if index<8:seed_features.append(seen[key])
    atlas=load_atlas(atlas_path);selected,available=template_indices(atlas,templates)if not control else([],0)
    atoms=[];metadata=[]
    maj_masks=tuple(1<<int(x.bit_count()>=2)for x in range(8))
    for j,feature in enumerate(seed_features):
        for port in((j,)if control else range(outputs)):
            atoms.append(SparseRelationAtom(feature,(port,),maj_masks));metadata.append(dict(kind='integer_adjacent_root',feature=feature,output_axes=[port]))
    for cell_id in selected:
        mask=int(atlas['zero_masks'][cell_id]);local=tuple(sum(((mask>>(x+(y<<3)))&1)<<y for y in range(8))for x in range(8))
        for feature in range(len(groups)):
            for ports in combinations(range(outputs),3):
                atoms.append(SparseRelationAtom(feature,ports,local,cell_id));metadata.append(dict(kind='published_six_cell',feature=feature,output_axes=ports,cell_id=cell_id))
    phase=source['variants'][0]['phase'];carry=[g['carry']>>i&1 for i in range(len(g['words']))]
    hint=source['variants'][0]['output_codes']if control else [int(v^phase[0]^sum(p*(w>>j&1)for j,p in enumerate(phase[1:]))%2)for v,w in zip(carry,g['words'])]
    result=dict(format='cryptoqubo.sparse-care-relation-atom-campaign.v1',inputs=33,outputs=outputs,
        source_identity_sha256=digest(identity),source_next_carry_sha256=digest(next_carry),source_parent_carry_sha256=digest(parent_carry),
        fresh_preflight_sha256=digest(preflight),atlas_sha256=digest(atlas_path),parent_base=base,
        input_words=g['words'],carry_bits=carry,phase_hint=phase,label_hint=hint,feature_groups=groups,
        atoms=metadata,template_ids=selected,available_maxQ1_nonroot_full_three_input_templates=available,
        pilot_template_limit_NOT_exhaustive=templates,known_eight_gate_positive_control=control,
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result)
    print(dict(prepared=output.as_posix(),care_rows=len(carry),features=len(groups),atoms=len(atoms),templates=len(selected),outputs=outputs),flush=True)
    return result


def hydrate(data,atlas):
    atoms=[]
    for item in data['atoms']:
        if item['kind']=='integer_adjacent_root':local=tuple(1<<int(x.bit_count()>=2)for x in range(8))
        elif item['kind']in('published_six_cell','compiled_six_cell'):
            nout=len(item['output_axes']);nin=6-nout
            bound_forms=data['feature_groups'][item['feature']].get('forms')
            if not 1<=nin<=5 or(bound_forms is not None and len(bound_forms)!=nin):raise ValueError('all six cell coordinates must be explicitly bound')
            if item['kind']=='published_six_cell':mask=int(atlas['zero_masks'][item['cell_id']])
            else:
                q=item['coefficients']
                if len(q)!=22 or any(type(v)is not int for v in q):raise ValueError('literal six-cell integer polynomial required')
                if item.get('source_facet_ids')and [a*item.get('source_facet_denominator',1)for a in q]!=[sum(int(atlas['coefficients'][i,j])for i in item['source_facet_ids'])for j in range(22)]:
                    raise ValueError('facet-sum coefficients do not match their published sources')
                mask=0
                for word in range(64):
                    bits=[word>>j&1 for j in range(6)]
                    energy=q[-1]+sum(a*b for a,b in zip(q[:6],bits))+sum(a*bits[i]*bits[j]for(i,j),a in zip(combinations(range(6),2),q[6:-1]))
                    if energy<0:raise ValueError('compiled cell is not globally Boolean nonnegative')
                    if not energy:mask|=1<<word
            local=tuple(sum(((mask>>(x+(y<<nin)))&1)<<y for y in range(1<<nout))for x in range(1<<nin))
        else:raise ValueError('unknown technology atom')
        atoms.append(SparseRelationAtom(item['feature'],tuple(item['output_axes']),local,item.get('cell_id',-1)))
    return atoms,np.asarray([g['patterns']for g in data['feature_groups']],dtype=np.uint8).T


def compile_solution(data,atlas,atoms,features,solution):
    from scripts.solve_streamed_carry_codebook import CareOutputOracle
    n=data['inputs'];k=data['outputs'];width=n+k;total=[0]*(width*(width+1)//2+1);components=[]
    for index in solution['selected_atoms']:
        item=data['atoms'][index];group=data['feature_groups'][item['feature']]
        old_forms=[(c,tuple(row))for c,row in group['forms']]
        if item['kind']=='integer_adjacent_root':
            q=affine_count_gate_penalty(old_forms,n+item['output_axes'][0],width)
            # Independent scalar expansion of the globally integral adjacent-root term.
            c=sum(c for c,_ in old_forms);row=[sum(v[i]for _,v in old_forms)for i in range(n)]+[0]*k
            row[n+item['output_axes'][0]]=-2
            scalar=[c*a+a*(a-1)//2 for a in row]+[row[i]*row[j]for i,j in combinations(range(width),2)]+[c*(c-1)//2]
            if tuple(scalar)!=q:raise ValueError('independent adjacent-root scalar identity failed')
            certificate=dict(global_integer_adjacent_root_nonnegativity=True,scalar_coefficient_replay=True)
        else:
            qlocal=item['coefficients']if item['kind']=='compiled_six_cell'else[int(v)for v in atlas['coefficients'][item['cell_id']]]
            forms=[(c,(*row,*([0]*k)))for c,row in old_forms]
            forms.extend((0,tuple(int(i==n+axis)for i in range(width)))for axis in item['output_axes'])
            q,weights=extend_on_affine_forms(qlocal,forms)
            certificate=verify_integer_safe_substitution(qlocal,forms,q,weights)
            certificate['integer_domain_weights']=weights
        total=[a+b for a,b in zip(total,q)];components.append(dict(atom_index=index,certificate=certificate))
    codebook=dict(format='cryptoqubo.fixed-care-carry-codebook.v1',inputs=n,outputs=k,input_words=data['input_words'],
        variants=[dict(phase=solution['affine_phase'],output_codes=solution['labels'])])
    oracle=CareOutputOracle(codebook,0);energies=oracle.energies(total,integer=True)
    rows=np.arange(len(data['input_words']));codes=np.asarray(solution['labels'])
    if np.min(energies-oracle.rhs)<0 or np.any(energies[rows,codes]):raise ValueError('compiled polynomial failed full exact care/output audit')
    mask_replay=verify_sparse_solution(features,atoms,k,data['carry_bits'],data['input_words'],solution['selected_atoms'],solution['labels'],solution['affine_phase'])
    actual_masks=[sum(1<<int(y)for y in np.flatnonzero(row==0))for row in energies]
    if actual_masks!=mask_replay['zero_output_masks']:raise ValueError('compiled exact zero sets differ from local cell masks')
    from sat_qubo.dyadic_decoder_gauge import balance_promoted_top_phase
    balanced=balance_promoted_top_phase(data['parent_base'],solution['affine_phase'],k)
    return dict(status='global_nonnegative_carry_sum_verified_NOT_yet_complete_modular_leaf',coefficients=total,
        components=components,metrics=score(tuple(total)),all_care_output_assignments_integer_checked=int(energies.size),
        care_zero_codes=sum(m.bit_count()for m in actual_masks),counted_outputs=k,
        global_nonnegative_sum_no_parent_amplification_required=True,port_accounting=balanced,
        composition_export_and_independent_leaf_verification_REQUIRED=True)


def solve(source,atlas_path,output,*,seconds=90,joint_phase=True,coverage_batch=32,eager_compatibility=False,project_labels=False,
        compatibility_blocks=False,seed_cores=None):
    data=json.loads(source.read_text())
    if data['atlas_sha256']!=digest(atlas_path):raise ValueError('actual atlas digest changed')
    started=time.monotonic();atlas=load_atlas(atlas_path);atoms,features=hydrate(data,atlas)
    pairs=[]
    if seed_cores is not None:
        prior=json.loads(seed_cores.read_text())
        if prior['source_sha256']!=digest(source):raise ValueError('warm compatibility source has different atoms/care')
        from collections import Counter
        from compiler.relation_atom_compatibility import RelationAtomCompatibility
        comp=RelationAtomCompatibility(features,atoms);counts=Counter();representatives={}
        for core in prior.get('exact_empty_fiber_core_cuts',[]):
            if core['forbidden_target_parity']is None and len(core['atom_indices'])==2:
                a,b=core['atom_indices'];key=comp.group_key(a,b);counts[key]+=1;representatives[key]=(a,b)
        pairs=[representatives[key]for key,_ in counts.most_common(128)]
    def save(value):
        atomic_json(output.with_suffix('.progress.json'),dict(status='searching_NOT_feasible',source_sha256=digest(source),**value))
    output.parent.mkdir(parents=True,exist_ok=True)
    with output.with_suffix('.cnfbody').open('w',encoding='ascii')as stream:
        if project_labels:
            from compiler.projected_care_atom_sat import synthesize_projected_care_atoms
            result=synthesize_projected_care_atoms(features,atoms,data['outputs'],data['carry_bits'],data['input_words'],input_count=data['inputs'],
                joint_phase=joint_phase,phase_hint=data['phase_hint'],seconds=seconds,coverage_batch=coverage_batch,progress=save,clause_stream=stream,
                compatibility_blocks=compatibility_blocks,compatibility_seed_pairs=pairs)
        else:result=synthesize_sparse_care_atoms(features,atoms,data['outputs'],data['carry_bits'],data['input_words'],input_count=data['inputs'],
            joint_phase=joint_phase,phase_hint=data['phase_hint'],label_hint=data['label_hint'],seconds=seconds,
            coverage_batch=coverage_batch,progress=save,clause_stream=stream,eager_compatibility=eager_compatibility)
    if result['status'].startswith('verified'):result['compiled_carry']=compile_solution(data,atlas,atoms,features,result['solution'])
    result.update(source_sha256=digest(source),seconds_including_compilation=time.monotonic()-started,
        source=source.as_posix(),format='cryptoqubo.sparse-care-relation-atom-result.v1',public_modular_catalog_mutated=False,
        implementation_sha256={name:digest(ROOT/name)for name in('compiler/projected_care_atom_sat.py','compiler/relation_atom_compatibility.py','scripts/search_sparse_care_relation_atoms.py')})
    atomic_json(output,result);print({k:result[k]for k in('status','atoms','coverage_clauses','compatibility_clauses','seconds')},flush=True)
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='mode',required=True)
    p=sub.add_parser('prepare')
    for name in('identity','parent-carry','next-carry','preflight','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--atlas',type=Path,default=Path('compiler/data/six_coordinate_facets.npz'))
    p.add_argument('--outputs',type=int,required=True,choices=(4,6,7,8));p.add_argument('--templates',type=int,default=64)
    p.add_argument('--control',action='store_true')
    p=sub.add_parser('solve');p.add_argument('--source',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--atlas',type=Path,default=Path('compiler/data/six_coordinate_facets.npz'));p.add_argument('--seconds',type=float,default=90)
    p.add_argument('--fixed-phase',action='store_true');p.add_argument('--coverage-batch',type=int,default=32)
    p.add_argument('--eager-compatibility',action='store_true')
    p.add_argument('--project-labels',action='store_true')
    p.add_argument('--compatibility-blocks',action='store_true');p.add_argument('--seed-cores',type=Path)
    args=parser.parse_args()
    if args.mode=='prepare':
        if args.control and args.outputs!=8:parser.error('actual positive control has eight counted outputs')
        if not 1<=args.templates<=3276:parser.error('bounded finite template pilot required')
        prepare(args.identity,args.parent_carry,args.next_carry,args.preflight,args.atlas,args.output,outputs=args.outputs,templates=args.templates,control=args.control)
    else:
        if not 5<=args.seconds<=180:parser.error('finite five-to-180-second lane required')
        solve(args.source,args.atlas,args.output,seconds=args.seconds,joint_phase=not args.fixed_phase,coverage_batch=args.coverage_batch,
            eager_compatibility=args.eager_compatibility,project_labels=args.project_labels,compatibility_blocks=args.compatibility_blocks,seed_cores=args.seed_cores)
