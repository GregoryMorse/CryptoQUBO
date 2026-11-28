module
public import CryptoQUBO.CurrentCnfNussleinSparseTrace
public import CryptoQUBO.CurrentCnfCommonTraceInventory
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinFamilyWitnessBits {p : Nat} (kind : Fin p → Fin 8)
    (a b c : Fin p → String) (original : String → Bool) : Assignment p :=
  fun j =>
    let args := cnfNussleinSignedArgs (kind j) (original (a j)) (original (b j)) (original (c j))
    cnfNussleinWitness (cnfNussleinSignedKind (kind j)) args.1 args.2.1 args.2.2

theorem current_cnf_nusslein_fresh_family_zero_set {N p : Nat} (names : Fin N ↪o String)
    (kind : Fin p → Fin 8) (a b c s : Fin p → Fin N) (initial : PesNamedSparseState String)
    (used : List String) (candidates : Fin p → String)
    (halloc : ∀ j,names (s j)=pesFreshAuxLabels used candidates j)
    (ha : ∀ j,names (a j)∈used) (hb : ∀ j,names (b j)∈used) (hc : ∀ j,names (c j)∈used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original : String → Bool) :
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinNamedRun kind (names ∘ a) (names ∘ b) (names ∘ c)
        (names ∘ s) (List.finRange p) initial) x=pesNamedFiniteEnergy names initial original) ↔
      ∀ j,cnfCommonAuxTruth (kind j) (original (names (a j))) (original (names (b j)))
        (original (names (c j)))=true := by
  constructor
  · rintro ⟨x,hx,hz⟩
    have he := current_cnf_nusslein_complete_run_energy names kind a b c s initial x
    have hi := current_pes_named_initial_energy_frame names initial used x original hs hx
    have hp : cnfNussleinFamilyEnergy kind (x ∘ names ∘ a) (x ∘ names ∘ b)
        (x ∘ names ∘ c) (x ∘ names ∘ s)=0 := by omega
    have ht := (current_cnf_nusslein_family_projected_zero kind
      (x ∘ names ∘ a) (x ∘ names ∘ b) (x ∘ names ∘ c)).mp ⟨x ∘ names ∘ s,hp⟩
    intro j
    simpa only [Function.comp_apply,hx _ (ha j),hx _ (hb j),hx _ (hc j)] using ht j
  · intro ht
    let bits := cnfNussleinFamilyWitnessBits kind (names ∘ a) (names ∘ b) (names ∘ c) original
    let x := pesFreshNamedExtend used candidates original bits
    have hx : ∀ name∈used,x name=original name :=
      current_pes_fresh_named_extend_used used candidates original bits
    have hz : cnfNussleinFamilyEnergy kind (x ∘ names ∘ a) (x ∘ names ∘ b)
        (x ∘ names ∘ c) (x ∘ names ∘ s)=0 := by
      apply (current_cnf_nusslein_family_zero_components kind _ _ _ _).mpr
      intro j
      change cnfNussleinSignedEnergy (kind j) (x (names (a j))) (x (names (b j)))
        (x (names (c j))) (x (names (s j)))=0
      rw [hx _ (ha j),hx _ (hb j),hx _ (hc j),halloc j]
      have haux : x (pesFreshAuxLabels used candidates j)=bits j :=
        current_pes_fresh_named_extend_aux used candidates original bits j
      rw [haux]
      apply current_cnf_nusslein_packet_witness
      rw [current_cnf_nusslein_signed_truth]
      exact ht j
    refine ⟨x,hx,?_⟩
    rw [current_cnf_nusslein_complete_run_energy,hz,add_zero,
      current_pes_named_initial_energy_frame names initial used x original hs hx]

theorem current_cnf_nusslein_inventory_zero_set {p : Nat} (used : List String) (start : Nat)
    (kind : Fin p → Fin 8) (a b c : Fin p → String)
    (ha : ∀ j,a j∈used) (hb : ∀ j,b j∈used) (hc : ∀ j,c j∈used)
    (initial : PesNamedSparseState String)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used) (original : String → Bool) :
    let names := cnfCommonTraceNames used start p
    let labels := pesFreshAuxLabels used (fun j : Fin p => "s" ++ toString (start+j.val))
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinNamedRun kind a b c labels (List.finRange p) initial) x=
        pesNamedFiniteEnergy names initial original) ↔
      ∀ j,cnfCommonAuxTruth (kind j) (original (a j)) (original (b j)) (original (c j))=true := by
  let names := cnfCommonTraceNames used start p
  let idx := cnfCommonTraceIndex used start p
  let candidates := fun j : Fin p => "s" ++ toString (start+j.val)
  let labels := pesFreshAuxLabels used candidates
  have hA : names ∘ (idx ∘ a)=a := by
    funext j;exact current_cnf_common_trace_index_used used start p _ (ha j)
  have hB : names ∘ (idx ∘ b)=b := by
    funext j;exact current_cnf_common_trace_index_used used start p _ (hb j)
  have hC : names ∘ (idx ∘ c)=c := by
    funext j;exact current_cnf_common_trace_index_used used start p _ (hc j)
  have hS : names ∘ (idx ∘ labels)=labels := by
    funext j;exact current_cnf_common_trace_index_aux used start p j
  have h := current_cnf_nusslein_fresh_family_zero_set names kind (idx ∘ a) (idx ∘ b)
    (idx ∘ c) (idx ∘ labels) initial used candidates
    (fun j => congrFun hS j)
    (fun j => by simpa only [←Function.comp_apply (f:=names),hA] using ha j)
    (fun j => by simpa only [←Function.comp_apply (f:=names),hB] using hb j)
    (fun j => by simpa only [←Function.comp_apply (f:=names),hC] using hc j) hs original
  simpa only [hA,hB,hC,hS,←Function.comp_apply (f:=names)] using h

end CryptoQUBO
