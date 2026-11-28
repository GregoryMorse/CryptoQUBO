module
public import CryptoQUBO.CurrentCnfNussleinStreamProjection
public import CryptoQUBO.CurrentCnfNussleinUnitMinimum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinStreamViolationCost (packets : List (Fin 8 × String × String × String × String))
    (original : String → Bool) : Int :=
  (packets.map (fun p => if cnfCommonAuxTruth p.1 (original p.2.1)
    (original p.2.2.1) (original p.2.2.2.1) then 0 else 1)).sum

theorem current_cnf_nusslein_stream_unit_minimum (packets : List (Fin 8 × String × String × String × String))
    (used : List String) (start : Nat)
    (haux : packets.map (fun packet => packet.2.2.2.2)=cnfCommonAllocationLabels used start packets.length)
    (hinputs : ∀ packet∈packets,packet.2.1∈used ∧ packet.2.2.1∈used ∧ packet.2.2.2.1∈used)
    (initial : PesNamedSparseState String)
    (hi : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original : String → Bool) :
    let names := cnfCommonTraceNames used start packets.length
    let energy := fun x => pesNamedFiniteEnergy names (cnfNussleinPacketStreamRun packets initial) x
    let minimum := pesNamedFiniteEnergy names initial original+cnfNussleinStreamViolationCost packets original
    (∀ x : String → Bool,(∀ name∈used,x name=original name) → minimum≤energy x) ∧
      ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧ energy x=minimum := by
  intro names energy minimum
  let idx := cnfCommonTraceIndex used start packets.length
  let kind := fun j : Fin packets.length => (packets.get j).1
  let a := fun j : Fin packets.length => (packets.get j).2.1
  let b := fun j : Fin packets.length => (packets.get j).2.2.1
  let c := fun j : Fin packets.length => (packets.get j).2.2.2.1
  let s := fun j : Fin packets.length => (packets.get j).2.2.2.2
  have hf := current_cnf_nusslein_stream_inventory_frame packets used start haux hinputs
  have ha : names ∘ (idx ∘ a)=a := by funext j;exact (hf j).1
  have hb : names ∘ (idx ∘ b)=b := by funext j;exact (hf j).2.1
  have hc : names ∘ (idx ∘ c)=c := by funext j;exact (hf j).2.2.1
  have hs : names ∘ (idx ∘ s)=s := by funext j;exact (hf j).2.2.2
  have h := current_cnf_nusslein_fresh_family_unit_minimum names kind (idx ∘ a) (idx ∘ b)
    (idx ∘ c) (idx ∘ s) initial used (fun j : Fin packets.length => "s" ++ toString (start+j.val))
    (fun j => (hf j).2.2.2.trans (current_cnf_nusslein_stream_aux_label packets used start haux j))
    (fun j => by simpa only [←Function.comp_apply (f:=names),ha] using (hinputs _ (List.get_mem _ j)).1)
    (fun j => by simpa only [←Function.comp_apply (f:=names),hb] using (hinputs _ (List.get_mem _ j)).2.1)
    (fun j => by simpa only [←Function.comp_apply (f:=names),hc] using (hinputs _ (List.get_mem _ j)).2.2) hi original
  simp only [ha,hb,hc,hs,←Function.comp_apply (f:=names)] at h
  have hcost : cnfNussleinFamilyViolationCost kind (original ∘ a) (original ∘ b) (original ∘ c)=
      cnfNussleinStreamViolationCost packets original := by
    change (∑ j, (if cnfCommonAuxTruth (packets.get j).1 (original (packets.get j).2.1)
      (original (packets.get j).2.2.1) (original (packets.get j).2.2.2.1) then 0 else 1 : Int))=_
    rw [←List.sum_ofFn]
    change (List.ofFn ((fun packet => (if cnfCommonAuxTruth packet.1 (original packet.2.1)
      (original packet.2.2.1) (original packet.2.2.2.1) then 0 else 1 : Int)) ∘ packets.get)).sum=_
    rw [←List.map_ofFn,List.ofFn_get]
    rfl
  rw [hcost] at h
  dsimp only [energy,minimum]
  rw [current_cnf_nusslein_stream_indexed]
  exact h

end CryptoQUBO
