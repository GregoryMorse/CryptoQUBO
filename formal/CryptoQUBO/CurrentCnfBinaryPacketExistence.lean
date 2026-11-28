module
public import CryptoQUBO.CurrentCnfTautologyFilter
public import CryptoQUBO.CurrentCnfSevenSourceCertificates
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- A proper binary conjunct is false in each parity class. This finite
-- witness is checked by ordinary reduction, with every sign/coordinate covered.
theorem current_cnf_binary_parity_witness (i j : Fin 3) (hij : i≠j)
    (s t parity : Bool) : ∃ a b c : Bool,
      ternaryParity a b c=parity ∧
      Bool.xor (ternaryAssignment a b c i) s=false ∧
      Bool.xor (ternaryAssignment a b c j) t=false := by
  have h : ∀ i j : Fin 3,i≠j → ∀ s t parity : Bool,∃ a b c : Bool,
      ternaryParity a b c=parity ∧
      Bool.xor (ternaryAssignment a b c i) s=false ∧
      Bool.xor (ternaryAssignment a b c j) t=false := by decide
  exact h i j hij s t parity

theorem current_cnf_binary_bound_no_auxiliary (mask : TernaryMask)
    (i j : Fin 3) (hij : i≠j) (s t : Bool)
    (hb : ∀ a b c,ternaryTruth mask a b c=true →
      (Bool.xor (ternaryAssignment a b c i) s ||
       Bool.xor (ternaryAssignment a b c j) t)=true) :
    ¬ternaryNeedsAuxiliary mask := by
  intro hn
  obtain ⟨a,b,c,hp,hi,hj⟩ := current_cnf_binary_parity_witness i j hij s t
    (ternaryCoveredParity mask)
  have h := hb a b c (ternary_required_parity_cover mask hn a b c hp)
  simp [hi,hj] at h

theorem current_cnf_binary_incidence_support (ids : Fin 3 → Nat)
    (hinj : Function.Injective ids) (u v : Int) (i j : Fin 3)
    (hu : u.natAbs=ids i) (hv : v.natAbs=ids j)
    (p : Bool × Fin 3) (hp : p∈cnfGroupIncidenceRow ids [u,v]) :
    p=(decide (u<0),i) ∨ p=(decide (v<0),j) := by
  obtain ⟨lit,hl,k,hk,rfl⟩ := (current_cnf_group_incidence_mem ids [u,v] p).mp hp
  simp only [List.mem_cons,List.not_mem_nil,or_false] at hl
  rcases hl with rfl|rfl
  · have he : k=i := hinj (hk.symm.trans hu)
    subst k; exact Or.inl rfl
  · have he : k=j := hinj (hk.symm.trans hv)
    subst k; exact Or.inr rfl

theorem current_cnf_binary_group_no_auxiliary (ids : Fin 3 → Nat)
    (hinj : Function.Injective ids) (rows : List (List Int)) (u v : Int)
    (hm : [u,v]∈rows) (i j : Fin 3) (hij : i≠j)
    (hu : u.natAbs=ids i) (hv : v.natAbs=ids j) :
    ¬ternaryNeedsAuxiliary (cnfGroupMask (rows.map (cnfGroupIncidenceRow ids))) := by
  apply current_cnf_binary_bound_no_auxiliary _ i j hij (decide (u<0)) (decide (v<0))
  intro a b c ht
  rw [current_cnf_group_mask_truth,current_cnf_group_truth_clauses] at ht
  obtain ⟨p,hp,hval⟩ := ht _ (List.mem_map.mpr ⟨[u,v],hm,rfl⟩)
  rcases current_cnf_binary_incidence_support ids hinj u v i j hu hv p hp with rfl|rfl
  · simp [hval]
  · simp [hval]

theorem current_cnf_binary_group_source_packet (ids : Fin 3 → Nat)
    (hinj : Function.Injective ids) (rows : List (List Int)) (u v : Int)
    (hm : [u,v]∈rows) (i j : Fin 3) (hij : i≠j)
    (hu : u.natAbs=ids i) (hv : v.natAbs=ids j) :
    ∃ coeff : Fin 7 → Int,
      cnfSevenSourcePacket (cnfGroupMask (rows.map (cnfGroupIncidenceRow ids)))=some coeff ∧
      cnfGroupPacketFeasible coeff (cnfGroupMask (rows.map (cnfGroupIncidenceRow ids))) := by
  have hn := current_cnf_binary_group_no_auxiliary ids hinj rows u v hm i j hij hu hv
  cases h : cnfSevenSourcePacket (cnfGroupMask (rows.map (cnfGroupIncidenceRow ids))) with
  | none =>
    exact False.elim ((current_cnf_seven_source_none_impossible _ h)
      ((ternary_no_auxiliary_classification _).mpr hn))
  | some coeff => exact ⟨coeff,rfl,current_cnf_seven_source_packet_feasible _ coeff h⟩

end CryptoQUBO
