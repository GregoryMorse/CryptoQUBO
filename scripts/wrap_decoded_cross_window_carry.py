"""Bind a truth-replayed root-bank code to the exact existing parent chain."""
from pathlib import Path
import argparse,hashlib,json,sys
ROOT=Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:sys.path.insert(0,str(ROOT))
from scripts.polish_streaming_fixed_leaf import atomic_json
from scripts.profile_composed_next_carry import composed_base_identity


def run(decoded,template,native_source,output):
    chosen=json.loads(decoded.read_text());old=json.loads(template.read_text());native=json.loads(native_source.read_text())
    if chosen['status']!='verified_finite_root_code_REQUIRES_full_leaf' or not chosen.get('candidate'):raise ValueError('integer-verified native root carry required')
    if(native['source_next_carry_sha256']!=hashlib.sha256(template.read_bytes()).hexdigest()
            or composed_base_identity(native['parent_base'])!=composed_base_identity(old['parent_base']) or native['source_parent_carry_sha256']!=old['parent_carry_sha256']):
        raise ValueError('candidate native care and source-bound parent chain differ')
    candidate=chosen['candidate'];record=candidate['cell_record'];k=record['outputs']
    if record['input_axes']!=list(range(native['inputs'])) or set(w for w,_ in record['parity_by_live_pattern'])!=set(native['input_words']):raise ValueError('complete actual native care required')
    result=dict(format='cryptoqubo.decoded-composed-root-carry.v1',status='verified_composed_root_carry_REQUIRES_compilation',
        reference_sha256=old['reference_sha256'],parent_carry_sha256=old['parent_carry_sha256'],parent_proof_sha256=old['parent_proof_sha256'],
        parent_base=old['parent_base'],carry_sha256=hashlib.sha256(decoded.read_bytes()).hexdigest(),
        outputs=k,cells=record['nonnegative_affine_root_sum'],cell_record=record,
        native_source_sha256=hashlib.sha256(native_source.read_bytes()).hexdigest(),
        decoder_result_sha256=hashlib.sha256(decoded.read_bytes()).hexdigest(),
        code_bank_sha256=chosen['code_bank_sha256'],integer_carry_audit=candidate['integer_carry_audit'],
        public_catalog_mutated=False,uniform_linear_compiler_proved=False)
    atomic_json(output,result);print(dict(status=result['status'],outputs=k),flush=True);return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('decoded','template','native-source','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();run(a.decoded,a.template,a.native_source,a.output)
