module
public import CryptoQUBO.CurrentCnfNussleinMetadataStream
public import CryptoQUBO.CurrentCnfNussleinMetadataEvaluation
public import CryptoQUBO.CurrentCnfNussleinStreamMinimum
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_nusslein_stream_canonical_assignment
    (packets : List (Fin 8 × String × String × String × String)) (used : List String) (start : Nat)
    (haux : packets.map (fun p => p.2.2.2.2)=cnfCommonAllocationLabels used start packets.length)
    (original : String → Bool) :
    ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      ∀ p∈packets,x p.2.2.2.2=cnfNussleinCanonicalBit p.1
        (original p.2.1) (original p.2.2.1) (original p.2.2.2.1) := by
  let bits := fun j : Fin packets.length => cnfNussleinCanonicalBit (packets.get j).1
    (original (packets.get j).2.1) (original (packets.get j).2.2.1) (original (packets.get j).2.2.2.1)
  let candidates := fun j : Fin packets.length => "s" ++ toString (start+j.val)
  let x := pesFreshNamedExtend used candidates original bits
  refine ⟨x,current_pes_fresh_named_extend_used used candidates original bits,?_⟩
  intro p hp
  obtain ⟨j,rfl⟩ := List.mem_iff_get.mp hp
  rw [current_cnf_nusslein_stream_aux_label packets used start haux j]
  exact current_pes_fresh_named_extend_aux used candidates original bits j

theorem current_cnf_nusslein_stream_canonical_energy
    (packets : List (Fin 8 × String × String × String × String)) (used : List String) (start : Nat)
    (haux : packets.map (fun p => p.2.2.2.2)=cnfCommonAllocationLabels used start packets.length)
    (hinputs : ∀ p∈packets,p.2.1∈used ∧ p.2.2.1∈used ∧ p.2.2.2.1∈used)
    (initial : PesNamedSparseState String)
    (hi : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original x : String → Bool) (hx : ∀ name∈used,x name=original name)
    (hbits : ∀ p∈packets,x p.2.2.2.2=cnfNussleinCanonicalBit p.1
      (original p.2.1) (original p.2.2.1) (original p.2.2.2.1)) :
    let names := cnfCommonTraceNames used start packets.length
    pesNamedFiniteEnergy names (cnfNussleinPacketStreamRun packets initial) x=
      pesNamedFiniteEnergy names initial original+cnfNussleinStreamViolationCost packets original := by
  intro names
  rw [current_cnf_nusslein_stream_physical_energy packets used start haux hinputs initial x,
    current_pes_named_initial_energy_frame names initial used x original hi hx]
  congr 1
  congr 1
  apply List.map_congr_left
  intro p hp
  have hr := hinputs p hp
  rw [hx _ hr.1,hx _ hr.2.1,hx _ hr.2.2,hbits p hp]
  exact current_cnf_nusslein_signed_unit_witness _ _ _ _

theorem current_cnf_nusslein_stream_metadata_minimizing_witness
    (packets : List (Fin 8 × String × String × String × String)) (used : List String) (start : Nat)
    (haux : packets.map (fun p => p.2.2.2.2)=cnfCommonAllocationLabels used start packets.length)
    (hinputs : ∀ p∈packets,p.2.1∈used ∧ p.2.2.1∈used ∧ p.2.2.2.1∈used)
    (initial : PesNamedSparseState String)
    (hi : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (metadata : String → Option (List String × Nat × Nat)) (original : String → Bool) :
    let names := cnfCommonTraceNames used start packets.length
    let finalMetadata := cnfNussleinPacketMetadataRun packets metadata
    ∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      (∀ p∈packets,∃ value,finalMetadata p.2.2.2.2=some value ∧
        x p.2.2.2.2=cnfNaryMetadataEval value x) ∧
      pesNamedFiniteEnergy names (cnfNussleinPacketStreamRun packets initial) x=
        pesNamedFiniteEnergy names initial original+cnfNussleinStreamViolationCost packets original := by
  intro names finalMetadata
  obtain ⟨x,hx,hbits⟩ := current_cnf_nusslein_stream_canonical_assignment packets used start haux original
  have hd : (packets.map (fun p => p.2.2.2.2)).Nodup := by
    rw [haux]
    exact current_cnf_allocation_labels_nodup used start packets.length
  refine ⟨x,hx,?_,current_cnf_nusslein_stream_canonical_energy packets used start haux hinputs initial hi original x hx hbits⟩
  intro p hp
  refine ⟨cnfNussleinMetadataValue p.1 p.2.1 p.2.2.1 p.2.2.2.1,
    current_cnf_nusslein_packet_metadata_lookup packets metadata hd p hp,?_⟩
  rw [current_cnf_nusslein_metadata_eval_canonical,hbits p hp]
  have hr := hinputs p hp
  rw [hx _ hr.1,hx _ hr.2.1,hx _ hr.2.2]

end CryptoQUBO
