module
public import CryptoQUBO.CurrentCnfPythonPairedCacheReturn
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- Source tuple fields are represented by ordered lists of actual integers.
-- Object identity, operator.index and exception realization remain separate.
def CurrentCnfPythonWireEntry : Type := List Int × List Int

def currentCnfPythonWireEntry (entry : CurrentCnfPythonCacheEntry) : CurrentCnfPythonWireEntry :=
  (entry.2.2, List.ofFn (fun i => Int.ofNat (entry.2.1 i)))

def currentCnfPythonEntryFromLists (coefficients : List Int) (codes : List Nat) :
    CurrentCnfPythonCacheEntry := ⟨codes.length, codes.get, coefficients⟩

def currentCnfPythonWireEntryDecode (entry : CurrentCnfPythonWireEntry) :
    Option CurrentCnfPythonCacheEntry :=
  if ∀ code ∈ entry.2, 0 ≤ code then
    some (currentCnfPythonEntryFromLists entry.1 (entry.2.map Int.toNat)) else none

theorem current_cnf_python_entry_from_ofFn (entry : CurrentCnfPythonCacheEntry) :
    currentCnfPythonEntryFromLists entry.2.2 (List.ofFn entry.2.1) = entry := by
  obtain ⟨m, codes, coefficients⟩ := entry
  exact congrArg (fun tuple : Σ n : Nat, Fin n → Nat =>
    (⟨tuple.1, tuple.2, coefficients⟩ : CurrentCnfPythonCacheEntry))
      ((List.equivSigmaTuple (α := Nat)).apply_symm_apply ⟨m, codes⟩)

theorem current_cnf_python_wire_entry_nonnegative (entry : CurrentCnfPythonCacheEntry) :
    ∀ code ∈ (currentCnfPythonWireEntry entry).2, 0 ≤ code := by
  intro code member
  obtain ⟨i, rfl⟩ := List.mem_ofFn.mp member
  exact Int.natCast_nonneg _

theorem current_cnf_python_wire_entry_decode (entry : CurrentCnfPythonCacheEntry) :
    currentCnfPythonWireEntryDecode (currentCnfPythonWireEntry entry) = some entry := by
  have valid := current_cnf_python_wire_entry_nonnegative entry
  unfold currentCnfPythonWireEntryDecode
  rw [ite_eq_left valid]
  simp only [currentCnfPythonWireEntry, List.map_ofFn]
  change some (currentCnfPythonEntryFromLists entry.2.2 (List.ofFn entry.2.1)) = some entry
  rw [current_cnf_python_entry_from_ofFn]

theorem current_cnf_python_wire_entry_value (entry : CurrentCnfPythonCacheEntry) :
    currentCnfPythonEntryFromLists (currentCnfPythonWireEntry entry).1
      ((currentCnfPythonWireEntry entry).2.map Int.toNat) = entry := by
  have decoded := current_cnf_python_wire_entry_decode entry
  unfold currentCnfPythonWireEntryDecode at decoded
  rw [ite_eq_left (current_cnf_python_wire_entry_nonnegative entry)] at decoded
  exact Option.some.inj decoded

theorem current_cnf_python_wire_entry_negative (entry : CurrentCnfPythonWireEntry)
    (code : Int) (member : code ∈ entry.2) (negative : code < 0) :
    currentCnfPythonWireEntryDecode entry = none := by
  have invalid : ¬ ∀ c ∈ entry.2, 0 ≤ c := by
    intro all; exact (Int.not_le.mpr negative) (all code member)
  simp only [currentCnfPythonWireEntryDecode, invalid, ite_false]

def currentCnfPythonWireTable (n : Nat) (f : Assignment n → Bool) : List Int :=
  (currentCnfPythonCacheTable n f).map (fun b => Int.ofNat b.toNat)

theorem current_cnf_python_wire_table_length (n : Nat) (f : Assignment n → Bool) :
    (currentCnfPythonWireTable n f).length = 2^n := by
  simp only [currentCnfPythonWireTable, currentCnfPythonCacheTable, List.length_map, List.length_range]

theorem current_cnf_python_wire_table_lookup (n : Nat) (f : Assignment n → Bool)
    (index : Nat) (bound : index < 2^n) :
    (currentCnfPythonWireTable n f)[index]? =
      some (Int.ofNat (f (cnfNaryTruthDecode n index)).toNat) := by
  simp [currentCnfPythonWireTable, currentCnfPythonCacheTable, List.getElem?_map,
    List.getElem?_range bound]

theorem current_cnf_python_wire_table_original (n : Nat) (f : Assignment n → Bool)
    (u : Assignment n) :
    (currentCnfPythonWireTable n f)[cnfNaryTruthIndex n u]? = some (Int.ofNat (f u).toNat) := by
  simpa only [current_cnf_nary_truth_decode_index] using current_cnf_python_wire_table_lookup n f
    (cnfNaryTruthIndex n u) (current_cnf_nary_truth_index_bound n u)

theorem current_cnf_python_wire_table_boolean (n : Nat) (f : Assignment n → Bool) :
    ∀ value ∈ currentCnfPythonWireTable n f, value = 0 ∨ value = 1 := by
  intro value member
  obtain ⟨b, _, rfl⟩ := List.mem_map.mp member
  cases b <;> simp

def currentCnfPythonWireMask (n : Nat) (table : List Int) : Nat :=
  ∑ i : Fin (2^n), 2^i.val * ((table[i.val]?).getD 0).toNat

theorem current_cnf_python_wire_table_mask (n : Nat) (f : Assignment n → Bool) :
    currentCnfPythonWireMask n (currentCnfPythonWireTable n f) = cnfNaryTruthMask n f := by
  rw [current_cnf_nary_truth_mask_weighted_sum]
  apply Finset.sum_congr rfl
  intro i _
  simp only [current_cnf_python_wire_table_lookup n f i.val i.isLt, Option.getD_some]
  congr 1
  cases f (cnfNaryTruthDecode n i.val) <;> rfl

def CurrentCnfPythonWireCertificate : Type :=
  Nat × List Int × List Int × List Int × Option CurrentCnfPythonJointPacket

def currentCnfPythonWireCertificate (n : Nat) (cert : CurrentCnfPythonCacheCertificate n) :
    CurrentCnfPythonWireCertificate :=
  (n, cert.2.1.map (fun b => Int.ofNat b.toNat), cert.1.2.2.1,
    List.ofFn (fun i => Int.ofNat (cert.1.2.1 i)), cert.2.2)

theorem current_cnf_python_wire_certificate_fields (n : Nat) (packet : CnfCheckedCachePacket n)
    (origin : Option CurrentCnfPythonJointPacket) :
    currentCnfPythonWireCertificate n
      (packet, currentCnfPythonCacheTable n packet.2.2.2, origin) =
      (n, currentCnfPythonWireTable n packet.2.2.2, packet.2.2.1,
        (currentCnfPythonWireEntry (currentCnfPythonCacheEntryOf packet)).2, origin) := by
  rfl

end CryptoQUBO
