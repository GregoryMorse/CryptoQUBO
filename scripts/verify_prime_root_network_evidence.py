"""Independent arithmetic replay of the prime-gain/root-network evidence bundle.

Never extracts archive paths. Checks every manifest hash, active source/catalog
identity, publication backups, positive small QUBOs, exact root polynomials,
nonnegative-cone certificates, local-cell networks and final regression reports.
"""
from pathlib import Path
from itertools import combinations
import argparse,hashlib,json,math,sys,zipfile,xml.etree.ElementTree as ET
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT)not in sys.path:sys.path.insert(0,str(ROOT))
from sat_qubo.shared_inverse_leaf import inverse_leaf_fingerprint,verify_shared_leaf,metrics
from scripts.audit_partial_alias_candidate import gray_audit
from scripts.polish_streaming_fixed_leaf import atomic_json


def design(n):
    words=np.arange(1<<n,dtype=np.int64);B=(words[:,None]>>np.arange(n))&1
    F=np.column_stack([B,*(B[:,i]*B[:,j]for i,j in combinations(range(n),2)),np.ones(len(B),dtype=np.int64)])
    return B,F


def replay_cone(vectors,target,decomposition,exclusion):
    proofs=0
    if decomposition is not None:
        w=decomposition['integer_cell_weights'];D=decomposition['denominator']
        assert len(w)==len(vectors)and type(D)is int and D>0 and all(type(x)is int and x>=0 for x in w)
        assert [sum(wi*int(q[j])for wi,q in zip(w,vectors))for j in range(len(target))]==[D*int(x)for x in target]
        proofs+=1
    if exclusion is not None:
        y=exclusion['integer_functional']
        assert len(y)==len(target)and all(type(x)is int for x in y)
        products=[sum(int(a)*b for a,b in zip(q,y))for q in vectors]
        assert min(products,default=0)>=0 and sum(int(a)*b for a,b in zip(target,y))<0
        proofs+=1
    return proofs


def root_replay(row):
    parent=row['source_parent'];n=parent['variables'];B,F=design(n)
    assert inverse_leaf_fingerprint(parent)==row['source_fingerprint']
    zeros=verify_shared_leaf(parent)['all_zero_words'];common=np.ones(len(B),dtype=bool);vectors=[]
    for c in row['cells']:
        A=c['root_numerators'];D=c['root_denominator'];sgn=c['polynomial_sign'];div=c['positive_divisor']
        assert len(A)==n+1 and D>0 and div>0 and sgn in(-1,1)
        t=A[0]+B@np.asarray(A[1:],dtype=np.int64)
        numerator=sgn*t*(t-D)
        assert np.all(numerator%div==0)
        E=numerator//div
        assert np.all(E>=0)and np.all(E[zeros]==0)
        assert np.array_equal(F@np.asarray(c['coefficients'],dtype=np.int64),E)
        common&=E==0;vectors.append(c['coefficients'])
    m=parent['modulus'];X=(parent['left_offset']+B@np.asarray(parent['left_weights'],dtype=np.int64))%m
    Y=(parent['right_offset']+B@np.asarray(parent['right_weights'],dtype=np.int64))%m
    valid=X*Y%m==parent.get('target',1)
    assert np.flatnonzero(common&~valid).tolist()==row['invalid_words_undetectable_by_every_compatible_root']
    count=replay_cone(vectors,parent['coefficients'],row['source_energy_decomposition'],row['source_energy_cone_exclusion'])
    extra=row.get('six_literal_facet_completion')
    if extra is not None:
        common=np.ones(len(B),dtype=bool)
        for q,definition in zip(extra['coefficient_vectors'],extra['definitions']):
            E=F@np.asarray(q,dtype=np.int64);assert np.all(E>=0)and np.all(E[zeros]==0)
            if definition['kind']=='six_literal_facet':
                _,local_F=design(6);local=local_F@np.asarray(definition['local_coefficients'],dtype=np.int64)
                projection=sum(B[:,axis]<<j for j,axis in enumerate(definition['native_support']))
                assert np.all(local>=0)and np.array_equal(E,local[projection])
            else:assert q==definition['cell']['coefficients']
            common&=E==0
        assert np.flatnonzero(common&~valid).tolist()==extra['undetectable_invalid_words']
        count+=replay_cone(extra['coefficient_vectors'],parent['coefficients'],extra['source_energy_decomposition'],extra['source_energy_cone_exclusion'])
    return count,len(vectors)


def walk(value):
    if isinstance(value,dict):
        yield value
        for v in value.values():yield from walk(v)
    elif isinstance(value,list):
        for v in value:yield from walk(v)


def replay_readout_rigidity(data,source_loader):
    """Two-sided odd-minor inverses prove uniqueness, not just a numeric rank."""
    from scripts.polish_streaming_fixed_leaf import features
    seen=set()
    for row in data['records']:
        ref=row['source'];raw=source_loader(ref['path'])
        if hashlib.sha256(raw).hexdigest()!=ref['sha256']:raise ValueError('rigidity source changed')
        identity=(ref['path'],row['source_record_index'])
        if identity in seen:raise ValueError('duplicate rigidity source chart')
        seen.add(identity);chart=json.loads(raw)['records'][row['source_record_index']]['chart']
        n,m=chart['variables'],chart['modulus']
        if n!=row['variables']or m!=row['modulus']or m&(m-1):raise ValueError('rigidity dimensions changed')
        B,_=features(chart['mapped_source_zero_words'],n);D=B[1:].astype(np.int64)-B[0].astype(np.int64)
        pivots=row['pivot_rows'];inverse=row['inverse_pivot_matrix']
        if(len(pivots)!=n or len(set(pivots))!=n or any(type(i)is not int or not 0<=i<len(D)for i in pivots)or
           len(inverse)!=n or any(len(r)!=n or any(type(v)is not int or not 0<=v<m for v in r)for r in inverse)):
            raise ValueError('invalid modular minor certificate')
        P=D[pivots];I=np.asarray(inverse,dtype=np.int64);identity=np.eye(n,dtype=np.int64)
        if not np.array_equal(P@I%m,identity)or not np.array_equal(I@P%m,identity):
            raise ValueError('modular readout minor inverse is not exact')
    return dict(fixed_teacher_unique_affine_readouts_certified=len(seen),other_coordinates_NOT_excluded=True)


def replay_publication_chain(archive,manifest,receipt_paths):
    """Replay historical transactions against hash-matched snapshots, not today's rows."""
    sha=lambda b:hashlib.sha256(b).hexdigest();result=[]
    def snapshot(name,digest):
        matches=[r['path']for r in manifest if r['path'].endswith('/'+name)and r['sha256']==digest]
        if not matches:raise ValueError('publication chain is missing its exact catalog snapshot')
        raw=archive.read(matches[0])
        if sha(raw)!=digest:raise ValueError('publication snapshot hash changed')
        return json.loads(raw)
    for path in dict.fromkeys(receipt_paths):
        publication=json.loads(archive.read(path));review_path=str(Path(path).with_name('review.json')).replace('\\','/')
        raw=archive.read(review_path)
        if sha(raw)!=publication['review_sha256']:raise ValueError('publication review changed')
        review=json.loads(raw);changes={}
        for name,stem,key in(('qubo_mod_n_eq_k_shared_decoders.json','shared','primary_results'),
                ('qubo_mod_n_eq_k_shared_maxQ2.json','shared_maxQ2','maxQ2_results')):
            before=snapshot(name,publication['old_'+stem+'_sha256']);after=snapshot(name,publication['new_'+stem+'_sha256'])
            old={p['modulus']:p for p in before['entries']};new={p['modulus']:p for p in after['entries']}
            if not set(old)<=set(new):raise ValueError('a published modulus disappeared')
            changed=sorted(m for m in new if m not in old or inverse_leaf_fingerprint(new[m])!=inverse_leaf_fingerprint(old[m]))
            if changed!=sorted(map(int,review[key])):raise ValueError('historical publication changes differ from review')
            for m in changed:
                if [new[m]['variables'],metrics(new[m])['maxQ']]!=review[key][str(m)]:
                    raise ValueError('historical reviewed result changed')
                verify_shared_leaf(new[m])
            changes[key]=changed
        result.append(dict(path=path,primary_moduli_improved=changes['primary_results'],
            maxQ2_moduli_improved=changes['maxQ2_results']))
    return result


def run(archive,output,publication_round=1538,qa_round=1542,expected_tests=229,local_qa_round=None):
    if output.exists():raise ValueError('fresh immutable local replay receipt required')
    sha=lambda b:hashlib.sha256(b).hexdigest()
    receipt=json.loads(archive.with_suffix('.receipt.json').read_bytes())
    assert sha(archive.read_bytes())==receipt['sha256']
    seen=set();mandatory_seen=set();positive=networks=root_proofs=root_cells=mandatory_proofs=0;matched=catalogs=0
    native_sat_replays=[];native_lattices=arithmetic_proposals=0;support_feedback=[];extra_test_suites={};active_native=[];prime_bounds=[];field_masters=[]
    single_graph_extensions=[];paired_graph_extensions=[]
    native_Q2_projections=[]
    two_added_windows=[];repeated_coordinate_lifts=[];window_ANY_continuations=[];dyadic_windows=[]
    native_energy_ANY=[];conditional_anchor_conflicts=[];threshold_frontiers=[];canonical_sections=[]
    forensic_test_suites={};readout_rigidity=[]
    publication_chain=[]
    with zipfile.ZipFile(archive)as z:
        rows=json.loads(z.read('MANIFEST.json'))['files'];paths=[r['path']for r in rows]
        assert len(paths)==len(set(paths))and set(z.namelist())==set(paths)|{'MANIFEST.json'}
        for r in rows:
            raw=z.read(r['path']);assert len(raw)==r['bytes']and sha(raw)==r['sha256']
            if not r['path'].startswith('research_results/'):
                assert sha((ROOT/r['path']).read_bytes())==r['sha256'];matched+=1
                if r['path'].startswith('sat_qubo/data/'):catalogs+=1
            if r['path'].endswith(('/controls.xml','/local_controls.xml')):
                suites=ET.fromstring(raw)
                counts={k:sum(int(s.get(k,'0'))for s in suites.iter('testsuite'))for k in('tests','errors','failures','skipped')}
                assert counts['tests']>0
                forensic=any(r['path'].startswith('research_results/compact_campaign_20261001/round'+str(item['round'])+'/')
                    for item in receipt.get('additional_forensic_rounds',[]))
                if forensic:forensic_test_suites[r['path']]=counts
                else:
                    assert not counts['errors']and not counts['failures']and not counts['skipped']
                    extra_test_suites[r['path']]=counts['tests']
            if not r['path'].endswith('.json')or not r['path'].startswith('research_results/'):continue
            data=json.loads(raw)
            if data.get('format')=='cryptoqubo.dyadic-teacher-readout-rigidity.v1':
                readout_rigidity.append(dict(path=r['path'],**replay_readout_rigidity(data,z.read)))
            if data.get('format')=='cryptoqubo.threshold-native-frontier.v1':
                from scripts.search_threshold_native_frontier import replay
                threshold_frontiers.append(dict(path=r['path'],**replay(data,source_loader=z.read)))
            if data.get('format')=='cryptoqubo.canonical-native-sections.v1':
                from scripts.probe_canonical_native_sections import replay
                canonical_sections.append(dict(path=r['path'],**replay(data,source_loader=z.read)))
            if data.get('format')=='cryptoqubo.native-energy-ANY-portfolio.v1':
                from scripts.probe_native_energy_ANY import replay
                native_energy_ANY.append(dict(path=r['path'],**replay(data,source_loader=z.read)))
            if data.get('format')=='cryptoqubo.native-anchor-conflicts.v1':
                from scripts.probe_native_energy_ANY import replay_anchor_conflicts
                conditional_anchor_conflicts.append(dict(path=r['path'],**replay_anchor_conflicts(data,source_loader=z.read)))
            if data.get('format')=='cryptoqubo.dyadic-two-column-windows.v1':
                from scripts.probe_dyadic_coordinate_windows import replay
                dyadic_windows.append(dict(path=r['path'],**replay(data)))
            if data.get('format')in('cryptoqubo.three-to-two-coordinate-windows.v1',
                    'cryptoqubo.two-added-coordinate-windows.v2'):
                from scripts.probe_rank_two_coordinate_windows import replay
                two_added_windows.append(dict(path=r['path'],**replay(data)))
            if data.get('format')=='cryptoqubo.small-repeated-coordinate-lifts.v1':
                from scripts.probe_repeated_coordinate_lifts import replay
                repeated_coordinate_lifts.append(dict(path=r['path'],**replay(data,source_loader=z.read)))
            if(data.get('format')=='cryptoqubo.full-native-ANY-window-continuation.v1'or
                    data.get('status')=='finite_full_native_ANY_window_continuation_complete'):
                from scripts.probe_window_ANY_frontier import replay
                window_ANY_continuations.append(dict(path=r['path'],**replay(data,source_loader=z.read)))
            if data.get('format')=='cryptoqubo.Q2-parent-native-projections.v1':
                from scripts.probe_Q2_parent_native_projections import replay
                native_Q2_projections.append(dict(path=r['path'],**replay(data)))
            if data.get('format')=='cryptoqubo.source-coordinate-extensions.v1':
                from scripts.search_source_coordinate_extensions import replay
                single_graph_extensions.append(dict(path=r['path'],**replay(data,source_loader=z.read)))
            if data.get('format')=='cryptoqubo.paired-source-extensions.v1':
                from scripts.search_paired_source_extensions import replay
                paired_graph_extensions.append(dict(path=r['path'],**replay(data,source_loader=z.read)))
            if data.get('format')=='cryptoqubo.binary-field-span-master.v1':
                from scripts.search_prime_field_span_master import replay
                field_masters.append(dict(path=r['path'],**replay(data,source_loader=z.read)))
            if data.get('format')=='cryptoqubo.prime-antipodal-variable-bound-audit.v1':
                from compiler.prime_inverse_cube_geometry import audit_prime_leaf_collisions
                snapshots=[entry['path']for entry in rows if entry['path'].endswith('qubo_mod_n_eq_k_shared_decoders.json')
                    and entry['sha256']==data['source_catalog_sha256']]
                assert snapshots,'missing exact historical prime-audit catalog snapshot'
                snapshot=snapshots[0];assert sha(z.read(snapshot))==data['source_catalog_sha256']
                payload=json.loads(z.read(snapshot))
                leaves={p['modulus']:p for p in payload['entries']}
                exact=[]
                for item in data['records']:
                    leaf=leaves[item['prime']];expected=audit_prime_leaf_collisions(leaf)
                    expected['source_fingerprint']=inverse_leaf_fingerprint(leaf)
                    assert expected==item
                    if item['exact_variable_count_optimum_certified']:exact.append(item['prime'])
                assert exact==data['globally_variable_minimal_verified_primes']
                prime_bounds.append(dict(path=r['path'],audited_catalog_snapshot=snapshot,
                    globally_variable_minimal_verified_primes=exact))
            if data.get('format')=='cryptoqubo.active-native-chart-report.v1':
                from scripts.solve_active_native_chart import replay
                active_native.extend(dict(path=r['path'],**replay(item))for item in data['records'])
            if data.get('format')=='cryptoqubo.exact-support-separator-feedback.v1':
                from scripts.search_dictionary_support_feedback import replay
                support_feedback.append(dict(path=r['path'],**replay(data)))
            if all(k in data for k in('context_sha256','exact_cube_cuts','exact_Farkas_conflicts','chart')):
                from scripts.probe_small_chart_cube_sat_lp import replay
                native_sat_replays.append(replay(data))
            if data.get('status')=='finite_joint_dictionary_support_proposals_complete':
                from scripts.propose_minimum_support_dictionary import source_dictionary
                parents={inverse_leaf_fingerprint(p):p for p in data['verified_candidate_parent_portfolio']}
                for proposal in data['proposals']:
                    parent=parents[proposal['source_fingerprint']];verify_shared_leaf(parent)
                    words=proposal['source_coordinate_hypothesis_words'];n=parent['variables'];m=parent['modulus']
                    B,F=design(n);B=B[words]
                    _,_,_,_,_,metadata=source_dictionary(parent)
                    basis=np.column_stack((np.ones(len(B),dtype=np.int64),B))[:,metadata['source_coordinate_basis_columns']]
                    C=np.asarray(proposal['selected_scaled_dictionary_coefficients'],dtype=np.int64)
                    scales=np.asarray(proposal['selected_dictionary_scales'],dtype=np.int64)
                    raw_values=basis@C%m
                    assert np.all((raw_values==0)|(raw_values==scales[None,:]))
                    new=raw_values//scales[None,:]
                    W=np.column_stack((proposal['left_weights'],proposal['right_weights']))
                    expected=(np.asarray([parent['left_offset'],parent['right_offset']])+
                        B@np.column_stack((parent['left_weights'],parent['right_weights'])))%m
                    assert np.array_equal((np.asarray([proposal['left_offset'],proposal['right_offset']])+new@W)%m,expected)
                    assert sorted({sum(int(v)<<i for i,v in enumerate(row))for row in new})==proposal['mapped_source_zero_words']
                    arithmetic_proposals+=1
            for v in walk(data):
                if all(k in v for k in('full_integer_basis','full_integer_kernel_proof','source_zero_words','source_parent')):
                    from scripts.recover_dyadic_zero_lattice import full_smooth_kernel,verify_cached_basis
                    parent=v['source_parent'];_,F=design(parent['variables']);Z=F[v['source_zero_words']]
                    _,proof=full_smooth_kernel(Z)
                    B,_=verify_cached_basis(v['full_integer_basis'],Z,proof['native_free_columns'],proof['congruence']['triangular_lattice_index'])
                    assert np.array_equal(np.asarray(v['source_integer_coordinates'],dtype=np.int64)@B,np.asarray(parent['coefficients'],dtype=np.int64))
                    native_lattices+=1
                proof=v.get('proof')
                if isinstance(proof,dict)and proof.get('kind')in(
                        'full_rank_mandatory_zero_rows_mod101','integer_Farkas_using_only_mandatory_zeros')and v.get('chart'):
                    from scripts.audit_small_chart_ANY_obstructions import replay
                    identity=sha(json.dumps(dict(proof=proof,chart=v['chart']),sort_keys=True).encode())
                    if identity not in mandatory_seen:
                        assert replay(v['chart'],proof);mandatory_seen.add(identity);mandatory_proofs+=1
                if all(k in v for k in('modulus','variables','coefficients','left_offset','right_offset','left_weights','right_weights','auxiliary_bits')):
                    if not 0<=v['variables']<=15:continue
                    identity=inverse_leaf_fingerprint(v)
                    if identity in seen:continue
                    seen.add(identity);audit=verify_shared_leaf(v);scalar=gray_audit(v)
                    assert audit['all_zero_words']==scalar['all_zero_words'];positive+=1
                    if 'relation_cell_network'in v:
                        B,F=design(v['variables']);total=np.zeros(len(B),dtype=np.int64)
                        for c in v['relation_cell_network']:
                            k=len(c['native_support']);_,localF=design(k)
                            E=localF@np.asarray(c['local_coefficients'],dtype=np.int64);assert np.min(E)>=0
                            projection=sum(((B[:,axis]>>(0))&1)<<j for j,axis in enumerate(c['native_support']))^c['input_complement_mask']
                            total+=E[projection]
                        assert np.array_equal(total,F@np.asarray(v['coefficients'],dtype=np.int64)*v['relation_cell_integer_normalization'])
                        networks+=1
            if data.get('status')=='finite_complete_affine_root_network_portfolio_complete':
                for row in data['records']:
                    c,n=root_replay(row);root_proofs+=c;root_cells+=n
        assert catalogs==10
        base='research_results/compact_campaign_20261001/'
        publication=base+f'round{publication_round}/'
        pub=json.loads(z.read(publication+'promotion.json'))
        publication_chain=replay_publication_chain(z,rows,
            [*receipt.get('prior_publication_receipts',[]),publication+'promotion.json'])
        review=json.loads(z.read(publication+'review.json'))
        assert sha(z.read(publication+'review.json'))==pub['review_sha256']
        for filename,key in(('qubo_mod_n_eq_k_shared_decoders.json','shared'),('qubo_mod_n_eq_k_shared_maxQ2.json','shared_maxQ2')):
            assert sha(z.read('sat_qubo/data/'+filename))==pub['new_'+key+'_sha256']
            assert sha(z.read(publication+'catalog_before_coordinate_frontiers/'+filename))==pub['old_'+key+'_sha256']
        for name,digest in pub['protected_catalog_hashes_unchanged'].items():assert sha(z.read('sat_qubo/data/'+name))==digest
        tests=[]
        local_qa=publication+'local_controls.xml'if local_qa_round is None else base+f'round{local_qa_round}/local_controls.xml'
        for filename in(base+f'round{qa_round}/controls.xml',local_qa):
            suites=ET.fromstring(z.read(filename));counts={k:sum(int(s.get(k,'0'))for s in suites.iter('testsuite'))for k in('tests','errors','failures','skipped')}
            assert counts==dict(tests=expected_tests,errors=0,failures=0,skipped=0);tests.append(counts['tests'])
        improved=[r['modulus']for r in pub['primary_changes']]
        assert improved==sorted(map(int,review['primary_results']))
        assert pub['maxQ2_changes']==sorted(map(int,review['maxQ2_results']))
    assert receipt['all_gated_jobs_successful']and receipt['all_memory_events_zero']
    result=dict(status='prime_gains_and_exact_root_network_bundle_independently_replayed',
        archive_sha256=receipt['sha256'],members=len(rows),active_source_and_catalog_files_matched=matched,
        all_ten_current_catalog_files_match=True,positive_small_QUBOs_replayed=positive,
        exact_relation_cell_networks_replayed=networks,root_polynomials_replayed=root_cells,
        exact_root_cone_certificates_replayed=root_proofs,local_and_remote_regression_tests=tests,
        exact_mandatory_fiber_ANY_obstructions_replayed=mandatory_proofs,
        full_native_SAT_LP_records_replayed=native_sat_replays,
        saturated_native_integer_lattice_certificates_replayed=native_lattices,
        exact_support_selected_arithmetic_proposals_replayed=arithmetic_proposals,
        exact_support_feedback_reports_replayed=support_feedback,
        active_native_chart_certificates_replayed=active_native,
        prime_antipodal_bound_audits_replayed=prime_bounds,
        binary_field_span_master_reports_replayed=field_masters,
        source_coordinate_graph_extensions_replayed=single_graph_extensions,
        constructed_pair_graph_extensions_replayed=paired_graph_extensions,
        native_Q2_parent_projection_reports_replayed=native_Q2_projections,
        exact_two_added_coordinate_window_reports_replayed=two_added_windows,
        exact_dyadic_two_column_window_reports_replayed=dyadic_windows,
        native_energy_ANY_portfolios_replayed=native_energy_ANY,
        exact_conditional_anchor_conflicts_replayed=conditional_anchor_conflicts,
        WLOG_response_filtered_native_frontiers_replayed=threshold_frontiers,
        canonical_native_fixed_sections_replayed=canonical_sections,
        dyadic_teacher_readout_rigidity_certificates_replayed=readout_rigidity,
        constructive_repeated_coordinate_lift_reports_replayed=repeated_coordinate_lifts,
        full_native_ANY_window_continuations_replayed=window_ANY_continuations,
        exact_historical_publication_transactions_replayed=publication_chain,
        additional_test_suite_counts=extra_test_suites,
        explicitly_forensic_NOT_passing_test_suites=forensic_test_suites,
        primary_moduli_improved=improved,maxQ2_moduli_improved=pub['maxQ2_changes'],
        terminal_forensic_failed_or_timed_out_rounds=receipt.get('additional_forensic_rounds',[]),
        all_server_memory_events_zero=True,uniform_linear_recurrence_proved=False)
    atomic_json(output,result);print(json.dumps(result),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--archive',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);p.add_argument('--publication-round',type=int,default=1538)
    p.add_argument('--qa-round',type=int,default=1542);p.add_argument('--expected-tests',type=int,default=229)
    p.add_argument('--local-qa-round',type=int)
    a=p.parse_args();run(a.archive,a.output,a.publication_round,a.qa_round,a.expected_tests,a.local_qa_round)
