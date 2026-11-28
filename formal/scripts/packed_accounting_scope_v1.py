"""Storage-policy reader for metadata accounting; never grants kernel credit."""
from pathlib import Path
import hashlib,json
from formal_storage import read_bytes,safe
from stable_hash_scope_v5 import StableHashScope

class PackedAccountingScope:
    def __init__(self):
        self.live=StableHashScope();self.cold={}
    def bytes(self,name):
        name=str(name);p=safe(name)
        if p.is_file():
            expected=self.live.sha(p);data=p.read_bytes()
            if hashlib.sha256(data).hexdigest()!=expected:raise ValueError('Live read changed: '+name)
            return data
        data=read_bytes(name);digest=hashlib.sha256(data).hexdigest()
        if name in self.cold and self.cold[name]!=digest:raise ValueError('Packed input changed: '+name)
        self.cold[name]=digest
        return data
    def sha(self,path):
        p=Path(path);name=p.relative_to(Path.cwd()).as_posix() if p.is_absolute() else p.as_posix()
        if safe(name).is_file():return self.live.sha(safe(name))
        return hashlib.sha256(self.bytes(name)).hexdigest()
    def seal(self):
        for name,digest in list(self.cold.items()):
            if hashlib.sha256(read_bytes(name)).hexdigest()!=digest:raise ValueError('Packed end guard: '+name)
        return {'schema':'packed-accounting-scope/v1','live_scope':self.live.seal(),
                'packed_input_hashes':dict(self.cold),'all_packed_end_digests_match':True,
                'compiled_artifacts_reverified':False,'kernel_credit':False}
