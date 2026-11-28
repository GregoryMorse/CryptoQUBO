module
public import CryptoQUBO.CurrentCnfPythonCacheProviderReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Typed dictionary values. Python tuple/Fin, integer, heap and exception codecs
-- remain separate obligations; no host execution is asserted by this model.
def CurrentCnfPythonCacheEntry : Type := Σ m : Nat, (Fin m → Nat) × List Int

def currentCnfPythonCacheEntryOf {n : Nat} (packet : CnfCheckedCachePacket n) :
    CurrentCnfPythonCacheEntry :=
  ⟨packet.1, packet.2.1, ilpPackedOffsetNormalize n packet.1 packet.2.2.1⟩

def currentCnfPythonCacheTable (n : Nat) (f : Assignment n → Bool) : List Bool :=
  (List.range (2^n)).map (fun i => f (cnfNaryTruthDecode n i))

-- Certificate fields are raw packet, full ordered truth table, joint origin.
-- Cache fields are visible-entry dictionary, certificate dictionary. Products
-- use the existing complete declaration inventory without extending any gate.
def CurrentCnfPythonCacheCertificate (n : Nat) : Type :=
  CnfCheckedCachePacket n × List Bool × Option CurrentCnfPythonJointPacket

def CurrentCnfPythonPairedCache : Type :=
  (Nat → Nat → Option CurrentCnfPythonCacheEntry) ×
    ((n : Nat) → Nat → Option (CurrentCnfPythonCacheCertificate n))

def currentCnfPythonPairedCacheRaw (state : CurrentCnfPythonPairedCache) : CnfCheckedCacheHeap :=
  fun n key => (state.2 n key).map Prod.fst

def CurrentCnfPythonPairedCacheInvariant (state : CurrentCnfPythonPairedCache) : Prop :=
  (∀ n key, state.1 n key =
    (state.2 n key).map (fun cert => currentCnfPythonCacheEntryOf cert.1)) ∧
  (∀ n key cert, state.2 n key = some cert →
    cnfCheckedCachePacketKey cert.1 = key ∧ cnfCheckedCachePacketCheck cert.1 = true ∧
      cert.2.1 = currentCnfPythonCacheTable n cert.1.2.2.2)

def currentCnfPythonPairedCacheEmpty : CurrentCnfPythonPairedCache :=
  ⟨fun _ _ => none, fun _ _ => none⟩

-- The first source assignment updates only _certificates; the second updates
-- only _entries. Origin metadata is never reconstructed from normalized data.
def currentCnfPythonPairedCacheStoreCertificate (state : CurrentCnfPythonPairedCache)
    (n key : Nat) (cert : CurrentCnfPythonCacheCertificate n) : CurrentCnfPythonPairedCache :=
  ⟨state.1, fun n' key' => if h : n = n' then
      if key = key' then some (h ▸ cert) else state.2 n' key'
      else state.2 n' key'⟩

def currentCnfPythonPairedCacheStoreEntry (state : CurrentCnfPythonPairedCache)
    (n key : Nat) (entry : CurrentCnfPythonCacheEntry) : CurrentCnfPythonPairedCache :=
  ⟨fun n' key' => if n = n' ∧ key = key' then some entry else state.1 n' key', state.2⟩

def currentCnfPythonPairedCachePut (state : CurrentCnfPythonPairedCache)
    (n key : Nat) (packet : CnfCheckedCachePacket n)
    (origin : Option CurrentCnfPythonJointPacket) : CurrentCnfPythonPairedCache :=
  currentCnfPythonPairedCacheStoreEntry
    (currentCnfPythonPairedCacheStoreCertificate state n key
      ⟨packet, currentCnfPythonCacheTable n packet.2.2.2, origin⟩)
    n key (currentCnfPythonCacheEntryOf packet)

theorem current_cnf_python_paired_cache_empty :
    CurrentCnfPythonPairedCacheInvariant currentCnfPythonPairedCacheEmpty := by
  constructor
  · intro n key; rfl
  · intro n key cert hit; cases hit

theorem current_cnf_python_paired_cache_raw_invariant (state : CurrentCnfPythonPairedCache)
    (valid : CurrentCnfPythonPairedCacheInvariant state) :
    CnfCheckedCacheInvariant (currentCnfPythonPairedCacheRaw state) := by
  intro n key packet hit
  obtain ⟨cert, found, equal⟩ := Option.map_eq_some_iff.mp hit
  subst packet
  exact ⟨(valid.2 n key cert found).1, (valid.2 n key cert found).2.1⟩

theorem current_cnf_python_paired_cache_put_raw (state : CurrentCnfPythonPairedCache)
    (n key : Nat) (packet : CnfCheckedCachePacket n)
    (origin : Option CurrentCnfPythonJointPacket) :
    currentCnfPythonPairedCacheRaw (currentCnfPythonPairedCachePut state n key packet origin) =
      cnfCheckedCachePut (currentCnfPythonPairedCacheRaw state) n key packet := by
  funext n' key'
  by_cases width : n = n'
  · subst n'
    by_cases same : key = key'
    · subst key'
      simp [currentCnfPythonPairedCacheRaw, currentCnfPythonPairedCachePut,
        currentCnfPythonPairedCacheStoreEntry, currentCnfPythonPairedCacheStoreCertificate,
        cnfCheckedCachePut]
      rfl
    · simp [currentCnfPythonPairedCacheRaw, currentCnfPythonPairedCachePut,
        currentCnfPythonPairedCacheStoreEntry, currentCnfPythonPairedCacheStoreCertificate,
        cnfCheckedCachePut, same]
  · simp [currentCnfPythonPairedCacheRaw, currentCnfPythonPairedCachePut,
      currentCnfPythonPairedCacheStoreEntry, currentCnfPythonPairedCacheStoreCertificate,
      cnfCheckedCachePut, width]

theorem current_cnf_python_paired_cache_put (state : CurrentCnfPythonPairedCache)
    (valid : CurrentCnfPythonPairedCacheInvariant state) (n key : Nat)
    (packet : CnfCheckedCachePacket n) (origin : Option CurrentCnfPythonJointPacket)
    (keyed : cnfCheckedCachePacketKey packet = key)
    (checked : cnfCheckedCachePacketCheck packet = true) :
    CurrentCnfPythonPairedCacheInvariant (currentCnfPythonPairedCachePut state n key packet origin) := by
  constructor
  · intro n' key'
    by_cases width : n = n'
    · subst n'
      by_cases same : key = key'
      · subst key'
        simp only [currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
          currentCnfPythonPairedCacheStoreCertificate, true_and, ite_true, dite_true]
        rfl
      · simpa [currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
          currentCnfPythonPairedCacheStoreCertificate, same] using valid.1 n key'
    · simpa [currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
        currentCnfPythonPairedCacheStoreCertificate, width] using valid.1 n' key'
  · intro n' key' cert hit
    by_cases width : n = n'
    · subst n'
      by_cases same : key = key'
      · subst key'
        simp [currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
          currentCnfPythonPairedCacheStoreCertificate] at hit
        cases hit
        exact ⟨keyed, checked, rfl⟩
      · simp [currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
          currentCnfPythonPairedCacheStoreCertificate, same] at hit
        exact valid.2 n key' cert hit
    · simp [currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
        currentCnfPythonPairedCacheStoreCertificate, width] at hit
      exact valid.2 n' key' cert hit

theorem current_cnf_python_paired_cache_put_origin (state : CurrentCnfPythonPairedCache)
    (n key : Nat) (packet : CnfCheckedCachePacket n)
    (origin : Option CurrentCnfPythonJointPacket) :
    (currentCnfPythonPairedCachePut state n key packet origin).2 n key =
      some ⟨packet, currentCnfPythonCacheTable n packet.2.2.2, origin⟩ ∧
    (currentCnfPythonPairedCachePut state n key packet origin).1 n key =
      some (currentCnfPythonCacheEntryOf packet) := by
  constructor <;> simp [currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
    currentCnfPythonPairedCacheStoreCertificate]

theorem current_cnf_python_paired_cache_put_frame (state : CurrentCnfPythonPairedCache)
    (n key : Nat) (packet : CnfCheckedCachePacket n)
    (origin : Option CurrentCnfPythonJointPacket) (n' key' : Nat)
    (different : n ≠ n' ∨ key ≠ key') :
    (currentCnfPythonPairedCachePut state n key packet origin).2 n' key' =
      state.2 n' key' ∧
    (currentCnfPythonPairedCachePut state n key packet origin).1 n' key' = state.1 n' key' := by
  rcases different with width | otherKey
  · simp [currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
      currentCnfPythonPairedCacheStoreCertificate, width]
  · by_cases width : n = n'
    · subst n'
      simp [currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
        currentCnfPythonPairedCacheStoreCertificate, otherKey]
    · simp [currentCnfPythonPairedCachePut, currentCnfPythonPairedCacheStoreEntry,
        currentCnfPythonPairedCacheStoreCertificate, width]

def currentCnfPythonPairedCacheResolve (state : CurrentCnfPythonPairedCache) (n : Nat)
    (f : Assignment n → Bool) (fixed : List Nat → CurrentCnfPythonFixedReturn)
    (joint : Option CurrentCnfPythonJointPacket) :
    Option (CurrentCnfPythonCacheEntry × CurrentCnfPythonPairedCache) ×
      List CurrentCnfPythonCacheBackendEvent :=
  match state.1 n (cnfNaryTruthMask n f) with
  | some entry => (some (entry, state), [])
  | none =>
      let missed := currentCnfPythonCacheMissEval n f fixed joint
        currentCnfPythonCacheMissSourceProgram .missing [] none []
      (missed.1.map (fun pair =>
        (currentCnfPythonCacheEntryOf pair.1,
          currentCnfPythonPairedCachePut state n (cnfNaryTruthMask n f) pair.1 pair.2)), missed.2)

theorem current_cnf_python_paired_cache_hit (state : CurrentCnfPythonPairedCache)
    (n : Nat) (f : Assignment n → Bool) (fixed : List Nat → CurrentCnfPythonFixedReturn)
    (joint : Option CurrentCnfPythonJointPacket) (entry : CurrentCnfPythonCacheEntry)
    (hit : state.1 n (cnfNaryTruthMask n f) = some entry) :
    currentCnfPythonPairedCacheResolve state n f fixed joint = (some (entry, state), []) := by
  simp only [currentCnfPythonPairedCacheResolve, hit]

theorem current_cnf_python_paired_cache_resolve_projection (state : CurrentCnfPythonPairedCache)
    (valid : CurrentCnfPythonPairedCacheInvariant state) (n : Nat)
    (f : Assignment n → Bool) (fixed : List Nat → CurrentCnfPythonFixedReturn)
    (joint : Option CurrentCnfPythonJointPacket) :
    ((currentCnfPythonPairedCacheResolve state n f fixed joint).1.map
        (fun result => (result.1, currentCnfPythonPairedCacheRaw result.2)),
      (currentCnfPythonPairedCacheResolve state n f fixed joint).2) =
    ((currentCnfPythonCacheSourceResolve (currentCnfPythonPairedCacheRaw state) n f fixed joint).1.map
        (fun result => (currentCnfPythonCacheEntryOf result.1, result.2)),
      (currentCnfPythonCacheSourceResolve (currentCnfPythonPairedCacheRaw state) n f fixed joint).2) := by
  cases found : state.2 n (cnfNaryTruthMask n f) with
  | none =>
      have entries : state.1 n (cnfNaryTruthMask n f) = none := by
        simpa only [found, Option.map_none] using valid.1 n (cnfNaryTruthMask n f)
      have raw : currentCnfPythonPairedCacheRaw state n (cnfNaryTruthMask n f) = none := by
        simp only [currentCnfPythonPairedCacheRaw, found]
        rfl
      simp only [currentCnfPythonPairedCacheResolve, entries, currentCnfPythonCacheSourceResolve, raw]
      cases missed : (currentCnfPythonCacheMissEval n f fixed joint
          currentCnfPythonCacheMissSourceProgram .missing [] none []).1 with
      | none => simp only [Option.map_none]
      | some result =>
          obtain ⟨packet, origin⟩ := result
          simp only [Option.map_some, current_cnf_python_paired_cache_put_raw]
  | some cert =>
      have entries : state.1 n (cnfNaryTruthMask n f) =
          some (currentCnfPythonCacheEntryOf cert.1) := by
        simpa only [found, Option.map_some] using valid.1 n (cnfNaryTruthMask n f)
      have raw : currentCnfPythonPairedCacheRaw state n (cnfNaryTruthMask n f) = some cert.1 := by
        simp only [currentCnfPythonPairedCacheRaw, found]
        rfl
      simp only [currentCnfPythonPairedCacheResolve, entries, currentCnfPythonCacheSourceResolve,
        raw, Option.map_some]

theorem current_cnf_python_paired_cache_resolve_invariant (state : CurrentCnfPythonPairedCache)
    (valid : CurrentCnfPythonPairedCacheInvariant state) (n : Nat)
    (f : Assignment n → Bool) (fixed : List Nat → CurrentCnfPythonFixedReturn)
    (joint : Option CurrentCnfPythonJointPacket) (entry : CurrentCnfPythonCacheEntry)
    (next : CurrentCnfPythonPairedCache)
    (success : (currentCnfPythonPairedCacheResolve state n f fixed joint).1 = some (entry, next)) :
    CurrentCnfPythonPairedCacheInvariant next := by
  cases found : state.1 n (cnfNaryTruthMask n f) with
  | some stored =>
      simp only [currentCnfPythonPairedCacheResolve, found, Option.some.injEq, Prod.mk.injEq] at success
      obtain ⟨rfl, rfl⟩ := success
      exact valid
  | none =>
      cases missed : (currentCnfPythonCacheMissEval n f fixed joint
          currentCnfPythonCacheMissSourceProgram .missing [] none []).1 with
      | none =>
          simp only [currentCnfPythonPairedCacheResolve, found, missed, Option.map_none] at success
          cases success
      | some result =>
          obtain ⟨packet, origin⟩ := result
          simp only [currentCnfPythonPairedCacheResolve, found, missed, Option.map_some,
            Option.some.injEq, Prod.mk.injEq] at success
          obtain ⟨rfl, rfl⟩ := success
          obtain ⟨target, checked⟩ := current_cnf_python_cache_miss_eval_checked n f fixed joint
            currentCnfPythonCacheMissSourceProgram .missing [] none [] packet origin missed
          exact current_cnf_python_paired_cache_put state valid n _ packet origin
            (congrArg (cnfNaryTruthMask n) target) checked

theorem current_cnf_python_paired_cache_resolve_provider (state : CurrentCnfPythonPairedCache)
    (valid : CurrentCnfPythonPairedCacheInvariant state) (n : Nat)
    (f : Assignment n → Bool) (fixed : List Nat → CurrentCnfPythonFixedReturn)
    (joint : Option CurrentCnfPythonJointPacket) (entry : CurrentCnfPythonCacheEntry)
    (next : CurrentCnfPythonPairedCache)
    (success : (currentCnfPythonPairedCacheResolve state n f fixed joint).1 = some (entry, next)) :
    entry.2.2.length = (n+entry.1)*(n+entry.1+1)/2+1 ∧
      IlpFunctionProvider (ilpPackedExtract n entry.1 entry.2.2) entry.2.1 (fun u => f u = true) := by
  have projected := congrArg Prod.fst
    (current_cnf_python_paired_cache_resolve_projection state valid n f fixed joint)
  simp only [success, Option.map_some] at projected
  obtain ⟨result, rawSuccess, equal⟩ := Option.map_eq_some_iff.mp projected.symm
  obtain ⟨packet, rawNext⟩ := result
  obtain ⟨entryEqual, nextEqual⟩ := Prod.mk.inj equal
  have accepted : cnfCheckedCacheResolve (currentCnfPythonPairedCacheRaw state) n f
      (currentCnfPythonCacheMissOffer n f fixed joint) = some (packet, rawNext) := by
    simpa only [current_cnf_python_cache_source_resolve] using rawSuccess
  have provider := current_cnf_checked_cache_provider (currentCnfPythonPairedCacheRaw state)
    (current_cnf_python_paired_cache_raw_invariant state valid) n f _ packet rawNext accepted
  rw [←entryEqual]
  exact provider

end CryptoQUBO
