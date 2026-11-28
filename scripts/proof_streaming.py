"""Bounded-memory proof export for the inspected PySAT Glucose proof sink.

The installed Glucose get_proof() reads its entire temporary file into a
list. Use that same file incrementally instead;no proof line is trusted by
export alone. Complete UNSAT exports still require independent RUP replay.
"""
import hashlib


def file_sha256(path):
    digest=hashlib.sha256()
    with path.open('rb')as stream:
        for block in iter(lambda:stream.read(1<<20),b''):digest.update(block)
    return digest.hexdigest()


def export_solver_proof(solver,path,*,terminal_empty=False,maximum_lines=None,maximum_bytes=None):
    backend=getattr(solver,'solver',solver);source=getattr(backend,'prfile',None)
    if source is None:raise RuntimeError('inspected backend streaming proof sink unavailable;do not fall back to whole-file allocation')
    source.seek(0);digest=hashlib.sha256();size=lines=0;empty=False;limited=False
    with path.open('wb')as target:
        for raw in source:
            if isinstance(raw,str):raw=raw.encode('ascii')
            if not raw.endswith(b'\n'):raw+=b'\n'
            if((maximum_lines is not None and lines>=maximum_lines)
                    or(maximum_bytes is not None and size+len(raw)>maximum_bytes)):
                limited=True;break
            target.write(raw);digest.update(raw);size+=len(raw);lines+=1;empty|=raw.strip()==b'0'
        if terminal_empty and not empty:
            if limited:raise ValueError('a truncated proof cannot be completed by appending an empty clause')
            target.write(b'0\n');digest.update(b'0\n');size+=2;lines+=1
    return dict(sha256=digest.hexdigest(),bytes=size,lines=lines,export_limit_reached=limited,proof_NOT_verified_by_export=True)
