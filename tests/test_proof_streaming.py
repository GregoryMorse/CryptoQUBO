from io import BytesIO
from scripts.proof_streaming import export_solver_proof,file_sha256


def test_proof_export_does_not_call_whole_file_get_proof(tmp_path):
    class Backend:prfile=BytesIO(b'1 0\nd 1 0\n')
    class Wrapped:
        solver=Backend()
        def get_proof(self):raise AssertionError('whole-file allocation forbidden')
    path=tmp_path/'proof.drup';info=export_solver_proof(Wrapped(),path,terminal_empty=True)
    assert path.read_bytes()==b'1 0\nd 1 0\n0\n'
    assert info['sha256']==file_sha256(path)and info['lines']==3


def test_unknown_lemma_prefix_is_bounded_at_complete_lines(tmp_path):
    class Backend:prfile=BytesIO(b'1 0\n2 0\n3 0\n')
    path=tmp_path/'prefix.drup';info=export_solver_proof(Backend(),path,maximum_bytes=7)
    assert path.read_bytes()==b'1 0\n'and info['export_limit_reached']
