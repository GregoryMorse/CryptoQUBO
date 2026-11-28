"""Reuse the exact resolved alias from each v2 digest request for containment.

Every sha call still performs all frozen v1/v2 resolution, stat, digest and
read-cache guards. Every expected digest is compared. verify_pins formerly
resolved each alias independently immediately before sha resolved it again;
containment now checks the resolved alias actually used by that same sha call.
No duplicate pin is skipped, no decoded receipt is cached, no guard is deferred,
and the inherited final seal checks every alias and file fingerprint unchanged.
"""
from pathlib import Path
import re
from stable_hash_scope_v2 import StableHashScope as FrozenScope
from stable_hash_scope_v1 import require

class StableHashScope(FrozenScope):
 def verify_pins(self,root,pins):
  require(isinstance(pins,dict)and bool(pins),'nonempty exact hash inventory')
  root=Path(root).resolve(strict=True)
  for name,expected in pins.items():
   require(isinstance(name,str)and isinstance(expected,str)and re.fullmatch('[0-9a-f]{64}',expected)is not None,'precise expected SHA256')
   rel=Path(name);require(not rel.is_absolute()and '..'not in rel.parts,'relative contained evidence path')
   path=root/rel;actual=self.sha(path)
   require(self.aliases[path.absolute()].is_relative_to(root),'evidence symlink escapes root')
   require(actual==expected,'exact SHA256 mismatch: '+name)
 def seal(self):
  return {**super().seal(),'schema':'stable-hash-scope/v3',
   'containment_resolution':'exact resolved alias from same guarded sha call',
   'duplicate_digest_comparisons_skipped':False,'stat_guards_deferred':False,
   'frozen_sha_and_end_guards':'stable-hash-scope/v2'}
