module
public import CryptoQUBO.CurrentCnfNussleinLongState
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_long_map_bound (base start : Nat) (labels : List String)
    (vm : Nat → Option String) (hb : ∀ key name,vm key=some name → key≤base+start) :
    ∀ key name,cnfCommonAllocationVarMap base start vm labels key=some name →
      key≤base+start+labels.length := by
  induction labels generalizing start vm with
  | nil => exact hb
  | cons label rest ih =>
    intro key name hv
    have hn : ∀ k value,(Function.update vm (cnfCommonAllocationKey base start 0) (some label)) k=some value →
        k≤base+(start+1) := by
      intro k value hk
      by_cases he : k=cnfCommonAllocationKey base start 0
      · subst k;unfold cnfCommonAllocationKey;omega
      · have hm : vm k=some value := by simpa only [Function.update_of_ne he] using hk
        have h := hb k value hm
        omega
    have ht := ih (start+1) (Function.update vm (cnfCommonAllocationKey base start 0) (some label)) hn key name hv
    simp only [List.length_cons]
    omega

theorem current_cnf_nusslein_long_map_image (base start : Nat) (labels : List String)
    (vm : Nat → Option String) (P : String → Prop)
    (hv : ∀ key name,vm key=some name → P name) (hl : ∀ name∈labels,P name) :
    ∀ key name,cnfCommonAllocationVarMap base start vm labels key=some name → P name := by
  induction labels generalizing start vm with
  | nil => exact hv
  | cons label rest ih =>
    apply ih (start+1) (Function.update vm (cnfCommonAllocationKey base start 0) (some label))
    · intro k name hk
      by_cases he : k=cnfCommonAllocationKey base start 0
      · subst k
        have hn : label=name := Option.some.inj (by simpa using hk)
        exact hn ▸ hl label (by simp)
      · exact hv k name (by simpa only [Function.update_of_ne he] using hk)
    · intro name hn;exact hl name (List.mem_cons_of_mem label hn)

theorem current_cnf_nusslein_long_metadata_invariant
    (writes : List (String × (List String × Nat × Nat)))
    (initial : String → Option (List String × Nat × Nat))
    (P : String → (List String × Nat × Nat) → Prop)
    (hi : ∀ name value,initial name=some value → P name value)
    (hw : ∀ p∈writes,P p.1 p.2) :
    ∀ name value,cnfNussleinLongMetadataRun writes initial name=some value → P name value := by
  induction writes generalizing initial with
  | nil => exact hi
  | cons p rest ih =>
    apply ih (Function.update initial p.1 (some p.2))
    · intro name value hv
      by_cases he : name=p.1
      · subst name
        have hv' : p.2=value := Option.some.inj (by simpa using hv)
        exact hv' ▸ hw p (by simp)
      · exact hi name value (by simpa only [Function.update_of_ne he] using hv)
    · intro q hq;exact hw q (List.mem_cons_of_mem p hq)

end CryptoQUBO
