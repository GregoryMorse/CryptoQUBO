"""Summarize source-bound next-width evidence without changing any catalog."""
from pathlib import Path
import argparse
import json
import sys
import xml.etree.ElementTree as ET
ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0,str(ROOT))
from scripts.publish_signed_trit_circuit_gain import sha
from scripts.polish_streaming_fixed_leaf import atomic_json


def tests(path):
    suites = list(ET.parse(path).getroot().iter('testsuite'))
    return {k:sum(int(s.get(k,0)) for s in suites) for k in ('tests','failures','errors','skipped')}


def run(output):
    base = ROOT/'research_results/compact_campaign_20261001'
    read = lambda r,name:json.loads((base/f'round{r}'/name).read_bytes())
    protected = read(2344,'turn_progress.json')['protected_catalog_hashes']
    if protected != {name:sha(ROOT/'sat_qubo/data'/name) for name in protected}:
        raise ValueError('a protected catalog changed; no-gain report would be misleading')
    rounds = {}
    for r in (2346,2348,2350,2352,2354):
        folder = base/f'round{r}'
        c = read(r,'campaign_summary.json')
        outcomes = {p.name:tests(p) for p in folder.glob('*.xml')}
        if (c['status'] != 'complete' or any(j['returncode'] for j in c['jobs'])
                or int(c['limits']['memory.max']) != 5368709120 or str(c['limits']['memory.swap.max']) != '0'
                or c['affinity'] != [126,127] or 'oom_kill 0' not in c['final_memory_events']
                or any(s[k] for s in outcomes.values() for k in ('failures','errors','skipped'))):
            raise ValueError('complete successful finite runs, clean tests, and enforced resource envelope required')
        rounds[str(r)] = dict(status=c['status'],jobs=c['jobs'],tests=outcomes,
            source_archive_sha256=sha(base/f'round{r}_source.tar'),peak_cgroup_bytes=c['peak_cgroup_bytes'],
            minimum_system_available_bytes=c['minimum_system_available_bytes'],
            memory_max_bytes=int(c['limits']['memory.max']),swap_max_bytes=int(c['limits']['memory.swap.max']),
            actual_CPU_affinity=c['affinity'],CPU_quota_NOT_claimed_enforced=c['limits'].get('cpu.max') is None,
            final_memory_events=c['final_memory_events'])
    narrow,wider,paired,envelope = (read(r,name) for r,name in (
        (2348,'streamed.json'),(2350,'streamed.json'),(2352,'paired.json'),(2354,'envelope.json')))
    if (narrow['useful_candidate'] or wider['useful_candidate']
            or any(q['synthesis']['point'] for d in (narrow,wider) for q in d['cases'])
            or any(q['linear_feasible'] for q in paired['cases'])):
        raise ValueError('a positive requires its own range/certificate/admission follow-up, not this negative handoff')
    report = dict(goal_remains_active=True,
        previous_goal_turn_classification='no_catalog_or_compiler_progress:answeredempiricalasymptoticquestion;freshstateandavailableactionrevalidatedthisturn',
        this_goal_turn_classification='progress:16384rowcontext,exactdyadicdivisibilityoracle,64coordinateportableproofpath,andactualnext65536geometry/pairedmeasurements;NOnewcatalogentry',
        new_moduli=0,improved_catalog_entries=0,protected_catalog_hashes=protected,
        current_frontier=dict(modulus=32768,variables=42,auxiliary_bits=0,maxQ=8,nnz=286,edges=248,L1=763),
        preparation=narrow['preparation'],
        narrow_geometry=[dict(new=q['new_outputs'],retained=q['retained_limit'],status=q['synthesis']['status'],
            seconds=q['synthesis']['seconds'],attempts=len(q['synthesis']['attempts'])) for q in narrow['cases']],
        wider_geometry=[dict(new=q['new_outputs'],retained=q['retained_limit'],status=q['synthesis']['status'],
            seconds=q['synthesis']['seconds'],attempts=len(q['synthesis']['attempts'])) for q in wider['cases']],
        paired_scout=[{k:q[k] for k in ('new_count_outputs_charged','directions_used','tested','linear_feasible','complete_declared_finite_scan')}
                      for q in paired['cases']],
        pair_difference_envelope=envelope['difference_envelope'],
        actual_bottleneck='AtTHIS65536frontier,noneof18nativegeometrycasesproducedaninitialpoint;rangefittingwasnotentered. D2supportwasneededforcorrectnextwidthbutisNOTclaimedtosolvethegeometrybottleneck.',
        scope='NativeUNSATcasesarenotindependentlycertified;timeoutsarenotnegatives. Fixedpairexclusionsanddifference-envelopearecoefficient-freebutrestrictedtothedeclaredpairfamily. Noallwidthlinearcompiler/minimum/factoringrecordclaim.',
        rounds=rounds)
    atomic_json(output,report)
    next_step = dict(
        first='All5finitecampaignscomplete,allresultslocal,protectedcatalogsunchanged. DoNOTrepeat18nonlinearbudgetcasesor6045closedfinitepairedcombinations.',
        exact_context='32768parent42,complete16384rows,rawcarry65536,fullaffinerank43. ExactselectedminorD2,Nmax12,Cmax25. StreamedCountRangeOracleenforcesintegrality/paritymod4;legacyD1/8192guardsremain.',
        reusable_positive_path='streamed_count_dyadic_liftsupportsparent<=48/m<=32768,child<=64/zeros<=32768,freshtypedparentandindependentquadraticbasis/sparseenergy/carry/unitcoverage. 49varsyntheticAPIcontrolpasses. Noactual65536point.',
        bank='119oldformsnow25nonzerocosets/rank11;add2verified2342companionforms=>121forms,nextbankrankrecordedin2354. Allactualintegerrowsreplayed.',
        bottleneck='geometrymaster4..8newmasksfailedtoreturnANYpointunder16..32s. Stopcoefficient/rangepolishuntilgeometrypoint. TheseareNOTinfeasibilityproofs.',
        paired_rule='Q(a)+Q(a+u)=Q(u)+cross(a,u). Fullsolutionfamilylinearafterfixingdifferences. 6045source-derived2/3/4paircasesalllinearincompatibleevenwithoutoldselectorcardinality. Nointegerlabelsolvewasted.',
        envelope_result=envelope['difference_envelope'],
        next_if_inside='SearchpairdifferencesSIMULTANEOUSLYascoordinatesoftheverifiedU-basis,insteadoflistingonlypairwiseXORsofthe12sourceatoms. Bilinearmasterusesdim(U),not42,perdifference. Recoverfullmaskrangesandchargeallselectedstates.',
        next_if_outside='Useexactdual:everyvalidnewpairconstructionmustleaveTHISdifferenceU. FormalternatingM_ij=parity(dual&q_ij);Uisliterallyinradical(M). EnumerateminimalphysicalEVENu=e_i+e_jwithM*u!=0orparity(dual&Q(u))=1. TestexactU+u envelopesbeforeSAT;insidepositivesremainNECESSARYonly. DoNOTrerunmorepairsinsideexcludedU.',
        alternative='Cascaded/multi-outputrootcellsanddifferentparentchartsremainopen;parallelcountproxynegativesdonotboundallQUBOs.',
        safety='Only.78/.111,NEVER.80.5GiBhard4GiBchildswap0twoCPUaffinity,aggregateRAMsafeguards. Keepgoalactive.')
    atomic_json(output.parent/'next_hypotheses.json',next_step)
    print(json.dumps(dict(status='streamed_frontier_evidence_recorded',new_entries=0,
        full_tests=rounds['2354']['tests']['full_regression.xml']['tests'],
        envelope=envelope['difference_envelope']['status'])))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,required=True)
    run(p.parse_args().output.resolve())
