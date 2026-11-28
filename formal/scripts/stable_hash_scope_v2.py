"""StableHashScope v1 checks plus Linux read-cache advice after a first digest.

No frozen gate/helper is changed. Digests, memo keys, every expected comparison,
read/open/end fingerprints and scope-end guards remain those of v1. DONTNEED
is advisory only: no file content, package, resource limit or proof check changes.
"""
from pathlib import Path
import os
from stable_hash_scope_v1 import StableHashScope as FrozenScope,fingerprint,require

class StableHashScope(FrozenScope):
 def __init__(self):
  super().__init__();self.advice_calls=0;self.advised_bytes=0
 def sha(self,path):
  count=self.stats['hashes_computed'];value=super().sha(path)
  if self.stats['hashes_computed']!=count:
   resolved=Path(path).resolve(strict=True);entry=self.entries[resolved]
   with resolved.open('rb')as stream:
    require((str(resolved),*fingerprint(os.fstat(stream.fileno())))==entry['key'],'read-cache advice exact hashed descriptor')
    os.posix_fadvise(stream.fileno(),0,0,os.POSIX_FADV_DONTNEED)
    require((str(resolved),*fingerprint(os.fstat(stream.fileno())))==entry['key'],'file unchanged through read-cache advice')
   self.advice_calls+=1;self.advised_bytes+=entry['key'][3]
  return value
 def seal(self):
  result=super().seal()
  return {**result,'schema':'stable-hash-scope/v2','frozen_checks':'stable-hash-scope/v1',
   'read_cache_advice':{'kind':'POSIX_FADV_DONTNEED','first_digests_only':True,'calls':self.advice_calls,'bytes':self.advised_bytes},
   'resource_limits_changed':False}
