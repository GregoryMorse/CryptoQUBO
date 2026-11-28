module
public import CryptoQUBO.CurrentCnfBinaryPacketExistence
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_binary_pair_orientation (p q u v : Nat)
    (he : ({p,q}:Finset Nat)={u,v}) :
    (u=p ∧ v=q) ∨ (u=q ∧ v=p) := by
  have hp : p∈({u,v}:Finset Nat) := he ▸ (by simp)
  have hq : q∈({u,v}:Finset Nat) := he ▸ (by simp)
  have hu : u∈({p,q}:Finset Nat) := he.symm ▸ (by simp)
  have hv : v∈({p,q}:Finset Nat) := he.symm ▸ (by simp)
  simp only [Finset.mem_insert,Finset.mem_singleton] at hp hq hu hv
  aesop

theorem current_cnf_binary_three_has_bucket (rows : List (List Int)) (a b c : Int)
    (hl : 2≤(cnfBinaryThreeGroup rows a b c).length) :
    ∃ row,row∈cnfBinaryPass rows {a.natAbs,b.natAbs} ∨
      row∈cnfBinaryPass rows {b.natAbs,c.natAbs} ∨
      row∈cnfBinaryPass rows {a.natAbs,c.natAbs} := by
  by_contra! h
  have h1 : cnfBinaryPass rows {a.natAbs,b.natAbs}=[] :=
    List.eq_nil_iff_forall_not_mem.mpr (fun row => (h row).1)
  have h2 : cnfBinaryPass rows {b.natAbs,c.natAbs}=[] :=
    List.eq_nil_iff_forall_not_mem.mpr (fun row => (h row).2.1)
  have h3 : cnfBinaryPass rows {a.natAbs,c.natAbs}=[] :=
    List.eq_nil_iff_forall_not_mem.mpr (fun row => (h row).2.2)
  simp [cnfBinaryThreeGroup,h1,h2,h3] at hl

theorem current_cnf_binary_bucket_packet (ids : Fin 3 → Nat)
    (hinj : Function.Injective ids) (rows group : List (List Int))
    (i j : Fin 3) (hij : i≠j) (row : List Int)
    (hb : row∈cnfBinaryPass rows {ids i,ids j}) (hm : row∈group) :
    ∃ coeff : Fin 7 → Int,
      cnfSevenSourcePacket (cnfGroupMask (group.map (cnfGroupIncidenceRow ids)))=some coeff ∧
      cnfGroupPacketFeasible coeff (cnfGroupMask (group.map (cnfGroupIncidenceRow ids))) := by
  obtain ⟨_,hl,hk⟩ := (current_cnf_binary_pass_member rows _ row).mp hb
  obtain ⟨u,v,rfl⟩ := List.length_eq_two.mp hl
  have he : ({ids i,ids j}:Finset Nat)={u.natAbs,v.natAbs} := by
    simpa [cnfBinaryKey] using hk
  rcases current_cnf_binary_pair_orientation _ _ _ _ he with ⟨hu,hv⟩|⟨hu,hv⟩
  · exact current_cnf_binary_group_source_packet ids hinj group u v hm i j hij hu hv
  · exact current_cnf_binary_group_source_packet ids hinj group u v hm j i (Ne.symm hij) hu hv

theorem current_cnf_binary_three_packet (rows : List (List Int)) (a b c : Int)
    (hinj : Function.Injective (![a.natAbs,b.natAbs,c.natAbs] : Fin 3 → Nat))
    (hl : 2≤(cnfBinaryThreeGroup rows a b c).length) :
    ∃ coeff : Fin 7 → Int,
      cnfSevenSourcePacket (cnfGroupMask ((cnfBinaryThreeGroup rows a b c).map
        (cnfGroupIncidenceRow ![a.natAbs,b.natAbs,c.natAbs])))=some coeff ∧
      cnfGroupPacketFeasible coeff (cnfGroupMask ((cnfBinaryThreeGroup rows a b c).map
        (cnfGroupIncidenceRow ![a.natAbs,b.natAbs,c.natAbs]))) := by
  obtain ⟨row,hb|hb|hb⟩ := current_cnf_binary_three_has_bucket rows a b c hl
  · exact current_cnf_binary_bucket_packet _ hinj rows _ 0 1 (by decide) row hb
      ((current_cnf_binary_three_group_member rows a b c row).mpr (Or.inr (Or.inl hb)))
  · exact current_cnf_binary_bucket_packet _ hinj rows _ 1 2 (by decide) row hb
      ((current_cnf_binary_three_group_member rows a b c row).mpr (Or.inr (Or.inr (Or.inl hb))))
  · exact current_cnf_binary_bucket_packet _ hinj rows _ 0 2 (by decide) row hb
      ((current_cnf_binary_three_group_member rows a b c row).mpr (Or.inr (Or.inr (Or.inr hb))))

theorem current_cnf_kept_triple_abs_injective (a b c : Int)
    (hd : [a,b,c].Nodup) (ht : cnfSignedTautology [a,b,c]=false) :
    Function.Injective (![a.natAbs,b.natAbs,c.natAbs] : Fin 3 → Nat) := by
  have hn := current_cnf_kept_abs_nodup [a,b,c] ht hd
  simp only [List.map_cons,List.map_nil,List.nodup_cons,List.mem_cons,List.not_mem_nil,
    or_false,not_or,List.nodup_nil,and_true] at hn
  intro i j he
  fin_cases i <;> fin_cases j <;> simp_all

-- The correction preserves all original signed CNF truth. Its normalized
-- surviving heads supply injectivity, rather than restricting the old input.
theorem current_cnf_filtered_finder_packet (original : List (List Int))
    (hd : ∀ row∈original,row.Nodup) (group : List (List Int))
    (hg : group∈cnfBinaryThreeFinder (cnfRemoveTautologies original)) :
    ∃ a b c, [a,b,c]∈cnfRemoveTautologies original ∧
      group=cnfBinaryThreeGroup (cnfRemoveTautologies original) a b c ∧
      ∃ coeff : Fin 7 → Int,
        cnfSevenSourcePacket (cnfGroupMask (group.map
          (cnfGroupIncidenceRow ![a.natAbs,b.natAbs,c.natAbs])))=some coeff ∧
        cnfGroupPacketFeasible coeff (cnfGroupMask (group.map
          (cnfGroupIncidenceRow ![a.natAbs,b.natAbs,c.natAbs]))) := by
  obtain ⟨a,b,c,hh,rfl,hl⟩ := (current_cnf_binary_three_finder_member _ group).mp hg
  have hc := (current_cnf_remove_tautologies_member original [a,b,c]).mp hh
  exact ⟨a,b,c,hh,rfl,current_cnf_binary_three_packet _ a b c
    (current_cnf_kept_triple_abs_injective a b c (hd _ hc.1) hc.2) hl⟩

end CryptoQUBO
