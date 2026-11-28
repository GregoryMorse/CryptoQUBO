"""Write the compact public technology-cell catalogue,not modular leaves."""
from pathlib import Path
from itertools import combinations
import hashlib,json,sys,shutil
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from compiler.integer_safe_boolean_cells import extension_weights
from scripts.polish_streaming_fixed_leaf import atomic_json,features


def formula(q):
    monomials=[*(f'x{i+1}'for i in range(6)),*(f'x{i+1}*x{j+1}'for i,j in combinations(range(6),2)),'1'];terms=[]
    for a,m in zip(q,monomials):
        if a:terms.append(f'{a:+d}*{m}')
    return ' '.join(terms).lstrip('+')


def run(directory):
    proof=json.loads((directory/'round891/nonroot_family_certificate.json').read_text());cache=directory/'round891/facet_cells6.npz'
    metadata=json.loads(cache.with_suffix('.json').read_text())
    if hashlib.sha256(cache.read_bytes()).hexdigest()!=metadata['artifact_sha256']or proof['source_sha256']!=metadata['source_sha256']:raise ValueError('bound verified cell and representative proofs required')
    arrays=np.load(cache,allow_pickle=False);Q=arrays['coefficients'].astype(np.int64);families=arrays['families'];rows=[[]for _ in range(6)]
    pair_positions={ij:6+k for k,ij in enumerate(combinations(range(6),2))};violated=np.zeros(len(Q),dtype=bool)
    for i,j,k,l in combinations(range(6),4):
        a=Q[:,pair_positions[i,j]]*Q[:,pair_positions[k,l]]
        b=Q[:,pair_positions[i,k]]*Q[:,pair_positions[j,l]]
        c=Q[:,pair_positions[i,l]]*Q[:,pair_positions[j,k]];violated|=(a!=b)|(a!=c)
    selected_nonroot=np.isin(families,proof['proved_outside_adjacent_root_cone_families'])
    if np.any(~violated[selected_nonroot]):raise ValueError('nonroot quartic obstruction failed on an expanded orbit cell')
    for k,(i,j)in enumerate(combinations(range(6),2)):rows[i].append(6+k);rows[j].append(6+k)
    max_extension=0
    for i,positions in enumerate(rows):
        row=Q[:,positions];r=np.sum(np.abs(row),axis=1);negative=np.sum(np.minimum(row,0),axis=1);positive=np.sum(np.maximum(row,0),axis=1)
        g=np.maximum(np.abs(Q[:,i]+negative),np.abs(Q[:,i]+positive));max_extension=max(max_extension,int(np.max(1+np.maximum(r,g+(r+1)//2))))
    entries=[];_,F=features(range(64),6)
    for certificate in proof['representative_certificates']:
        q=certificate['primitive_quadratic'];E=F.astype(np.int64)@np.asarray(q,dtype=np.int64);weight=extension_weights(q,6)
        adjacency=[0]*6;degrees=[0]*6;couplers=[]
        for(i,j),a in zip(combinations(range(6),2),q[6:-1]):
            if a:couplers.append(a);degrees[i]+=1;degrees[j]+=1;adjacency[i]+=a;adjacency[j]+=a
        entries.append(dict(family=certificate['family'],variables=6,auxiliaries=0,coefficients=q,formula=formula(q),
            zero_patterns=np.flatnonzero(E==0).tolist(),maxQ=max(map(abs,q)),NNZ=sum(bool(v)for v in q),
            quadratic_terms=len(couplers),max_degree=max(degrees),maxh=max(abs(2*a+b)for a,b in zip(q[:6],adjacency))/4,
            maxJ=max(map(abs,couplers),default=0)/4,
            orbit_size=int(np.sum(families==certificate['family'])),
            proved_outside_adjacent_root_sum_cone=certificate['positive_sum_of_adjacent_roots_excluded'],
            exact_zero_feature_rank=certificate['zero_feature_rank'],
            rank_one_quartic_obstruction=certificate['rank_one_pair_identity_violation'],
            integer_safe_domain_weights=weight))
    report=dict(format='cryptoqubo.six-coordinate-relation-technology-cells.v1',source=proof['source'],
        published_cut_orbit_representatives=11,verified_literal_cells=116764,source_sha256=proof['source_sha256'],
        full_cache_sha256=metadata['artifact_sha256'],full_cache_project_path='compiler/data/six_coordinate_facets.npz',
        full_truth_table_assignments_verified=7472896,coefficient_order='linear6,pairs15,constant',
        expanded_nonroot_cells_with_exact_quartic_obstruction=int(np.sum(selected_nonroot)),
        representative_symmetry='Cut-node permutations and cut switching,not merely literal NOT/permutation/NPN',
        literal_cell_maxQ=metadata['maximum_primitive_coefficient'],
        maximum_sufficient_integer_safe_domain_weight_across_full_catalog=max_extension,
        extension_formula='q(z)+sum(lambda_i*z_i*(z_i-1)/2);r_i=sum_j|J_ij|;g_i=max(|h_i+sum_negative_J|,|h_i+sum_positive_J|);lambda_i=1+max(r_i,g_i+ceil(r_i/2))',
        arbitrary_integer_affine_substitution_safe_ONLY_with_verified_domain_extension=True,
        assembled_native_coefficients_and_degree_NOT_bounded_by_literal_cell_maxQ=True,
        new_modular_leaf_or_linear_compiler_NOT_claimed=True,entries=entries)
    destination=ROOT/'compiler/data/six_coordinate_relation_cells.json';atomic_json(destination,report)
    shutil.copyfile(cache,destination.with_name('six_coordinate_facets.npz'))
    lines=['SIX-COORDINATE ZERO-AUXILIARY RELATION CELLS','',
        'Published source: '+proof['source'],
        '11cut-symmetry representatives;116764expanded cells,all64local assignments verified.',
        f"Literal maxQ={report['literal_cell_maxQ']};sufficient integer-domain weights<={max_extension}.",
        'These are technology cells,NOT new modular catalog leaves.',
        'Coefficients below use x1,...,x6 and ordinary Boolean products.','']
    for e in entries:
        lines.extend([f"class={e['family']} orbit={e['orbit_size']} aux=0 maxQ={e['maxQ']} nnz={e['NNZ']} couplers={e['quadratic_terms']} degree={e['max_degree']} maxh={e['maxh']} maxJ={e['maxJ']} zeroes={len(e['zero_patterns'])} proved_outside_adjacent_root_cone={e['proved_outside_adjacent_root_sum_cone']}",
            'q='+e['formula'],'integer_safe_domain_weights='+str(e['integer_safe_domain_weights']),''])
    lines.extend(['For integer-affine coordinates U_i,compile q(U)+sum(lambda_i*U_i*(U_i-1)/2).',
        'This introduces0variables and preserves the Boolean zero set,with global integer positivity.',
        'Native coefficient size/sparsity after substitution and summation MUST be measured separately.',
        'Proof/replay implementation:compiler/integer_safe_boolean_cells.py.',
        'The11representatives require full cut symmetries;ordinary NPN alone is not a completeness claim.',
        '', 'SOLVER-FREE LOCAL RELATION COMPILER',
        'from compiler.finite_relation_cells import FiniteRelationCellCatalog',
        'catalog = FiniteRelationCellCatalog()',
        'result = catalog.synthesize(zero_truth_mask, arity=6)',
        'Bit w of zero_truth_mask means that Boolean assignment w must have zero energy.',
        'All other assignments must have strictly positive energy. x1 is the least-significant bit.',
        'Supported arities1..6 have2,4,16,56,368,116764facet cells respectively.',
        'Positive results are independently checked on the complete cube;no solver is used.',
        'Negative status explicitly depends on the published complete-facet enumeration.',
        'Greedy coefficient quality is NOT claimed optimal;polishing remains separate.'])
    destination.with_suffix('.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(dict(verified_cells=116764,literal_maxQ=report['literal_cell_maxQ'],maximum_safe_domain_weight=max_extension),flush=True)


if __name__=='__main__':run(ROOT/'research_results/compact_campaign_20261001')
