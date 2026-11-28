module
public import CryptoQUBO.CurrentCnfPythonCacheWireCodec
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Actual source key order is (truthmask,width), in BOTH dictionaries.
def CurrentCnfPythonWireCache : Type :=
  ((Nat × Nat) → Option CurrentCnfPythonWireEntry) ×
    ((Nat × Nat) → Option CurrentCnfPythonWireCertificate)

def currentCnfPythonWireCache (state : CurrentCnfPythonPairedCache) : CurrentCnfPythonWireCache :=
  (fun key => (state.1 key.2 key.1).map currentCnfPythonWireEntry,
    fun key => (state.2 key.2 key.1).map (currentCnfPythonWireCertificate key.2))

def currentCnfPythonWireCacheEmpty : CurrentCnfPythonWireCache :=
  (fun _ => none, fun _ => none)

def currentCnfPythonWireStoreCertificate (state : CurrentCnfPythonWireCache) (key : Nat × Nat)
    (cert : CurrentCnfPythonWireCertificate) : CurrentCnfPythonWireCache :=
  (state.1, Function.update state.2 key (some cert))

def currentCnfPythonWireStoreEntry (state : CurrentCnfPythonWireCache) (key : Nat × Nat)
    (entry : CurrentCnfPythonWireEntry) : CurrentCnfPythonWireCache :=
  (Function.update state.1 key (some entry), state.2)

def currentCnfPythonWireCachePut (state : CurrentCnfPythonWireCache) (key : Nat × Nat)
    (cert : CurrentCnfPythonWireCertificate) (entry : CurrentCnfPythonWireEntry) :
    CurrentCnfPythonWireCache :=
  currentCnfPythonWireStoreEntry (currentCnfPythonWireStoreCertificate state key cert) key entry

theorem current_cnf_python_wire_cache_empty :
    currentCnfPythonWireCache currentCnfPythonPairedCacheEmpty = currentCnfPythonWireCacheEmpty := by
  rfl

theorem current_cnf_python_wire_cache_put (state : CurrentCnfPythonPairedCache) (n key : Nat)
    (packet : CnfCheckedCachePacket n) (origin : Option CurrentCnfPythonJointPacket) :
    currentCnfPythonWireCache (currentCnfPythonPairedCachePut state n key packet origin) =
      currentCnfPythonWireCachePut (currentCnfPythonWireCache state) (key,n)
        (n, currentCnfPythonWireTable n packet.2.2.2, packet.2.2.1,
          (currentCnfPythonWireEntry (currentCnfPythonCacheEntryOf packet)).2, origin)
        (currentCnfPythonWireEntry (currentCnfPythonCacheEntryOf packet)) := by
  apply Prod.ext
  · funext probe
    obtain ⟨key',n'⟩ := probe
    by_cases width : n = n'
    · subst n'
      by_cases same : key = key'
      · subst key'
        simp [currentCnfPythonWireCache, currentCnfPythonWireCachePut,
          currentCnfPythonWireStoreEntry, currentCnfPythonWireStoreCertificate,
          currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
          currentCnfPythonPairedCacheStoreCertificate]
      · simp [currentCnfPythonWireCache, currentCnfPythonWireCachePut,
          currentCnfPythonWireStoreEntry, currentCnfPythonWireStoreCertificate,
          currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
          currentCnfPythonPairedCacheStoreCertificate, same, Ne.symm same]
    · simp [currentCnfPythonWireCache, currentCnfPythonWireCachePut,
        currentCnfPythonWireStoreEntry, currentCnfPythonWireStoreCertificate,
        currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
        currentCnfPythonPairedCacheStoreCertificate, width, Ne.symm width]
  · funext probe
    obtain ⟨key',n'⟩ := probe
    by_cases width : n = n'
    · subst n'
      by_cases same : key = key'
      · subst key'
        simp [currentCnfPythonWireCache, currentCnfPythonWireCachePut,
          currentCnfPythonWireStoreEntry, currentCnfPythonWireStoreCertificate,
          currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
          currentCnfPythonPairedCacheStoreCertificate,
          currentCnfPythonWireTable, currentCnfPythonCacheEntryOf, currentCnfPythonWireEntry]
        rfl
      · simp [currentCnfPythonWireCache, currentCnfPythonWireCachePut,
          currentCnfPythonWireStoreEntry, currentCnfPythonWireStoreCertificate,
          currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
          currentCnfPythonPairedCacheStoreCertificate, same, Ne.symm same]
    · simp [currentCnfPythonWireCache, currentCnfPythonWireCachePut,
        currentCnfPythonWireStoreEntry, currentCnfPythonWireStoreCertificate,
        currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
        currentCnfPythonPairedCacheStoreCertificate, width, Ne.symm width]

def currentCnfPythonWireCacheResolve (state : CurrentCnfPythonWireCache) (n : Nat)
    (f : Assignment n → Bool) (fixed : List Nat → CurrentCnfPythonFixedReturn)
    (joint : Option CurrentCnfPythonJointPacket) :
    Option (CurrentCnfPythonWireEntry × CurrentCnfPythonWireCache) ×
      List CurrentCnfPythonCacheBackendEvent :=
  let key := (currentCnfPythonWireMask n (currentCnfPythonWireTable n f), n)
  match state.1 key with
  | some entry => (some (entry,state), [])
  | none =>
      let missed := currentCnfPythonCacheMissEval n f fixed joint
        currentCnfPythonCacheMissSourceProgram .missing [] none []
      (missed.1.map (fun pair =>
        let packet := pair.1
        let entry := currentCnfPythonWireEntry (currentCnfPythonCacheEntryOf packet)
        (entry, currentCnfPythonWireCachePut state key
          (n, currentCnfPythonWireTable n packet.2.2.2, packet.2.2.1, entry.2, pair.2) entry)), missed.2)

theorem current_cnf_python_wire_cache_resolve (state : CurrentCnfPythonPairedCache)
    (n : Nat) (f : Assignment n → Bool) (fixed : List Nat → CurrentCnfPythonFixedReturn)
    (joint : Option CurrentCnfPythonJointPacket) :
    currentCnfPythonWireCacheResolve (currentCnfPythonWireCache state) n f fixed joint =
      ((currentCnfPythonPairedCacheResolve state n f fixed joint).1.map
        (fun result => (currentCnfPythonWireEntry result.1, currentCnfPythonWireCache result.2)),
        (currentCnfPythonPairedCacheResolve state n f fixed joint).2) := by
  cases hit : state.1 n (cnfNaryTruthMask n f) with
  | some entry =>
      simp only [currentCnfPythonWireCacheResolve, current_cnf_python_wire_table_mask,
        currentCnfPythonWireCache, hit, Option.map_some, currentCnfPythonPairedCacheResolve]
  | none =>
      simp only [currentCnfPythonWireCacheResolve, current_cnf_python_wire_table_mask,
        currentCnfPythonWireCache, hit, Option.map_none, currentCnfPythonPairedCacheResolve]
      cases missed : (currentCnfPythonCacheMissEval n f fixed joint
          currentCnfPythonCacheMissSourceProgram .missing [] none []).1 with
      | none => rfl
      | some result =>
          obtain ⟨packet,origin⟩ := result
          exact congrArg (fun cache : CurrentCnfPythonWireCache =>
            (some (currentCnfPythonWireEntry (currentCnfPythonCacheEntryOf packet), cache),
              (currentCnfPythonCacheMissEval n f fixed joint
                currentCnfPythonCacheMissSourceProgram .missing [] none []).2))
            (current_cnf_python_wire_cache_put state n (cnfNaryTruthMask n f) packet origin).symm

def CurrentCnfPythonWireGroupEntry : Type := List (List Int) × CurrentCnfPythonWireEntry

def currentCnfPythonWireGroupEntry (result : CurrentCnfPythonCacheGroupEntry) :
    CurrentCnfPythonWireGroupEntry := (result.1, currentCnfPythonWireEntry result.2)

def currentCnfPythonWireCacheRun
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket) :
    CurrentCnfPythonWireCache → List (List (List Int)) →
      Option (List CurrentCnfPythonWireGroupEntry) × CurrentCnfPythonWireCache ×
        List (List CurrentCnfPythonCacheBackendEvent)
  | state, [] => (some [], state, [])
  | state, group :: groups =>
      let resolved := currentCnfPythonWireCacheResolve state _ (cnfFormmapSortedFunction group)
        (fixed group) (joint group)
      match resolved.1 with
      | none => (none, state, [resolved.2])
      | some (entry,next) =>
          let later := currentCnfPythonWireCacheRun fixed joint next groups
          (later.1.map (fun rest => (group,entry) :: rest), later.2.1, resolved.2 :: later.2.2)

theorem current_cnf_python_wire_cache_run
    (fixed : List (List Int) → List Nat → CurrentCnfPythonFixedReturn)
    (joint : List (List Int) → Option CurrentCnfPythonJointPacket)
    (state : CurrentCnfPythonPairedCache) (groups : List (List (List Int))) :
    currentCnfPythonWireCacheRun fixed joint (currentCnfPythonWireCache state) groups =
      ((currentCnfPythonPairedCacheRun fixed joint state groups).1.map
          (List.map currentCnfPythonWireGroupEntry),
        currentCnfPythonWireCache (currentCnfPythonPairedCacheRun fixed joint state groups).2.1,
        (currentCnfPythonPairedCacheRun fixed joint state groups).2.2) := by
  induction groups generalizing state with
  | nil => rfl
  | cons group groups ih =>
      cases step : (currentCnfPythonPairedCacheResolve state _ (cnfFormmapSortedFunction group)
          (fixed group) (joint group)).1 with
      | none =>
          simp only [currentCnfPythonWireCacheRun, current_cnf_python_wire_cache_resolve,
            step, Option.map_none, currentCnfPythonPairedCacheRun]
      | some result =>
          obtain ⟨entry,next⟩ := result
          simp only [currentCnfPythonWireCacheRun, current_cnf_python_wire_cache_resolve,
            step, Option.map_some, currentCnfPythonPairedCacheRun, ih]
          cases (currentCnfPythonPairedCacheRun fixed joint next groups).1 <;> rfl

end CryptoQUBO
