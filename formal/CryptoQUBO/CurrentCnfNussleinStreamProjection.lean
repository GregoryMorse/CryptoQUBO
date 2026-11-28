module
public import CryptoQUBO.CurrentCnfNussleinGroupPackets
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_stream_aux_label (packets : List (Fin 8 × String × String × String × String))
    (used : List String) (start : Nat)
    (haux : packets.map (fun packet => packet.2.2.2.2)=cnfCommonAllocationLabels used start packets.length)
    (j : Fin packets.length) :
    (packets.get j).2.2.2.2=pesFreshAuxLabels used
      (fun k : Fin packets.length => "s" ++ toString (start+k.val)) j := by
  have h := congrArg (fun xs : List String => xs[j.val]?) haux
  rw [List.getElem?_map,List.getElem?_eq_getElem j.isLt,
    List.getElem?_eq_getElem (by rw [current_cnf_common_allocation_labels_length];exact j.isLt)] at h
  exact (Option.some.inj h).trans (current_cnf_common_allocation_labels_at used start packets.length j)

theorem current_cnf_nusslein_stream_inventory_frame (packets : List (Fin 8 × String × String × String × String))
    (used : List String) (start : Nat)
    (haux : packets.map (fun packet => packet.2.2.2.2)=cnfCommonAllocationLabels used start packets.length)
    (hinputs : ∀ packet∈packets,packet.2.1∈used ∧ packet.2.2.1∈used ∧ packet.2.2.2.1∈used)
    (j : Fin packets.length) :
    let names := cnfCommonTraceNames used start packets.length
    let idx := cnfCommonTraceIndex used start packets.length
    names (idx (packets.get j).2.1)=(packets.get j).2.1 ∧
    names (idx (packets.get j).2.2.1)=(packets.get j).2.2.1 ∧
    names (idx (packets.get j).2.2.2.1)=(packets.get j).2.2.2.1 ∧
    names (idx (packets.get j).2.2.2.2)=(packets.get j).2.2.2.2 := by
  intro names idx
  have hi := hinputs _ (List.get_mem _ j)
  refine ⟨current_cnf_common_trace_index_used used start _ _ hi.1,
    current_cnf_common_trace_index_used used start _ _ hi.2.1,
    current_cnf_common_trace_index_used used start _ _ hi.2.2,?_⟩
  rw [current_cnf_nusslein_stream_aux_label packets used start haux j]
  exact current_cnf_common_trace_index_aux used start packets.length j

theorem current_cnf_nusslein_stream_physical_energy (packets : List (Fin 8 × String × String × String × String))
    (used : List String) (start : Nat)
    (haux : packets.map (fun packet => packet.2.2.2.2)=cnfCommonAllocationLabels used start packets.length)
    (hinputs : ∀ packet∈packets,packet.2.1∈used ∧ packet.2.2.1∈used ∧ packet.2.2.2.1∈used)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    let names := cnfCommonTraceNames used start packets.length
    pesNamedFiniteEnergy names (cnfNussleinPacketStreamRun packets initial) x=
      pesNamedFiniteEnergy names initial x+
        (packets.map (fun packet => cnfNussleinSignedEnergy packet.1
          (x packet.2.1) (x packet.2.2.1) (x packet.2.2.2.1) (x packet.2.2.2.2))).sum := by
  intro names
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
  have he := current_cnf_nusslein_named_run_energy names kind (idx ∘ a) (idx ∘ b)
    (idx ∘ c) (idx ∘ s) (List.finRange packets.length) initial x
  simp only [ha,hb,hc,hs,←Function.comp_apply (f:=names)] at he
  rw [current_cnf_nusslein_stream_indexed]
  apply he.trans
  congr 1
  simp only [List.finRange,List.map_ofFn]
  change (List.ofFn ((fun packet => cnfNussleinSignedEnergy packet.1
    (x packet.2.1) (x packet.2.2.1) (x packet.2.2.2.1) (x packet.2.2.2.2)) ∘ packets.get)).sum=_
  rw [←List.map_ofFn,List.ofFn_get]

theorem current_cnf_nusslein_stream_projected_zero (packets : List (Fin 8 × String × String × String × String))
    (used : List String) (start : Nat)
    (haux : packets.map (fun packet => packet.2.2.2.2)=cnfCommonAllocationLabels used start packets.length)
    (hinputs : ∀ packet∈packets,packet.2.1∈used ∧ packet.2.2.1∈used ∧ packet.2.2.2.1∈used)
    (initial : PesNamedSparseState String)
    (hi : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original : String → Bool) :
    let names := cnfCommonTraceNames used start packets.length
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfNussleinPacketStreamRun packets initial) x=
        pesNamedFiniteEnergy names initial original) ↔
      ∀ packet∈packets,cnfCommonAuxTruth packet.1 (original packet.2.1)
        (original packet.2.2.1) (original packet.2.2.2.1)=true := by
  intro names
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
  have h := current_cnf_nusslein_fresh_family_zero_set names kind (idx ∘ a) (idx ∘ b)
    (idx ∘ c) (idx ∘ s) initial used (fun j : Fin packets.length => "s" ++ toString (start+j.val))
    (fun j => (hf j).2.2.2.trans (current_cnf_nusslein_stream_aux_label packets used start haux j))
    (fun j => by simpa only [←Function.comp_apply (f:=names),ha] using (hinputs _ (List.get_mem _ j)).1)
    (fun j => by simpa only [←Function.comp_apply (f:=names),hb] using (hinputs _ (List.get_mem _ j)).2.1)
    (fun j => by simpa only [←Function.comp_apply (f:=names),hc] using (hinputs _ (List.get_mem _ j)).2.2) hi original
  simp only [ha,hb,hc,hs,←Function.comp_apply (f:=names)] at h
  rw [current_cnf_nusslein_stream_indexed]
  apply h.trans
  constructor
  · intro ht packet hm
    obtain ⟨j,rfl⟩ := List.mem_iff_get.mp hm
    exact ht j
  · intro ht j
    exact ht _ (List.get_mem _ j)

end CryptoQUBO
