module
public import CryptoQUBO.CurrentCnfNussleinFinderCoverage
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem current_cnf_common_loop_fuel_flat_nodup {K V : Type}
    [DecidableEq K] [DecidableEq V]
    (fuel : Nat) (rows : List V) (keysOf : V → List K)
    (state : (K → List V) × (K → Nat) × (Nat → List K)) (active : K → Prop)
    (countKeys : List Nat) (hi : cnfCommonLoopInvariant rows keysOf state active countKeys) :
    (((cnfCommonLoopFuel fuel rows keysOf state active countKeys).1).map Prod.snd).flatten.Nodup := by
  induction fuel generalizing rows state active countKeys with
  | zero => simp [cnfCommonLoopFuel]
  | succ fuel ih =>
    cases hp : cnfCommonPick countKeys state.2.2 with
    | none => simp [cnfCommonLoopFuel,hp]
    | some pair =>
      obtain ⟨count,selected⟩ := pair
      have hn := current_cnf_common_next_loop_invariant rows keysOf state active countKeys count selected hi hp
      have ht := ih (cnfCommonResidual rows (state.1 selected))
        (cnfCommonNext keysOf state active count selected).1
        (cnfCommonNext keysOf state active count selected).2
        (cnfCommonNextCountKeys keysOf state active countKeys count selected) hn
      have hs := current_cnf_common_loop_fuel_group_shape fuel
        (cnfCommonResidual rows (state.1 selected)) keysOf
        (cnfCommonNext keysOf state active count selected).1
        (cnfCommonNext keysOf state active count selected).2
        (cnfCommonNextCountKeys keysOf state active countKeys count selected) hn
      simp only [cnfCommonLoopFuel,hp,List.map_cons,List.flatten_cons]
      apply (hi.1.2.2.1 selected).append ht
      apply List.disjoint_left.mpr
      intro row hhead htail
      obtain ⟨part,hpart,hrow⟩ := List.mem_flatten.mp htail
      obtain ⟨group,hg,rfl⟩ := List.mem_map.mp hpart
      have hr := ((hs group hg).2.2 row hrow).1
      exact ((current_cnf_common_residual_member rows (state.1 selected) row).mp hr).2 hhead

theorem current_cnf_common_filtered_find_partition (original : List (List Int))
    (excluded : List Int → Bool) (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup) :
    ((cnfCommonFilteredFind original excluded).map Prod.snd).flatten.Perm
      (cnfCommonKeptTernaries (cnfRemoveTautologies original) excluded) := by
  have hi := current_cnf_common_filtered_loop_invariant original excluded hd hl
  have hf := current_cnf_common_loop_fuel_flat_nodup
    (cnfCommonKeptTernaries (cnfRemoveTautologies original) excluded).length _ cnfCommonRowKeys _ _ _ hi
  have hn : (cnfCommonKeptTernaries (cnfRemoveTautologies original) excluded).Nodup :=
    (hd.filter _).filter _
  apply (List.perm_ext_iff_of_nodup hf hn).mpr
  intro row
  simp only [List.mem_flatten,List.mem_map]
  constructor
  · rintro ⟨part,⟨group,hg,rfl⟩,hm⟩
    have hc := (current_cnf_common_filtered_find_coverage original excluded hd hl row).mpr ⟨group,hg,hm⟩
    exact (current_cnf_common_kept_ternary_member _ excluded row).mpr
      ⟨(current_cnf_remove_tautologies_member original row).mpr ⟨hc.1,hc.2.1⟩,hc.2.2⟩
  · intro hm
    obtain ⟨hr,h3,he⟩ := (current_cnf_common_kept_ternary_member _ excluded row).mp hm
    obtain ⟨ho,ht⟩ := (current_cnf_remove_tautologies_member original row).mp hr
    obtain ⟨group,hg,hrow⟩ := (current_cnf_common_filtered_find_coverage original excluded hd hl row).mp
      ⟨ho,ht,h3,he⟩
    exact ⟨group.2,⟨group,hg,rfl⟩,hrow⟩

theorem current_cnf_nusslein_finder_partition (original : List (List Int))
    (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (normalizeGroup : List (List Int) → List (List Int))
    (hp : ∀ g∈cnfCommonFilteredFind original (fun _ => false),
      (normalizeGroup g.2).Perm g.2) :
    (cnfNussleinFinderGroups original normalizeGroup).flatten.Perm
      (cnfCommonKeptTernaries (cnfRemoveTautologies original) (fun _ => false)) := by
  have h := List.Perm.flatMap_left (cnfCommonFilteredFind original (fun _ => false)) hp
  have hf : (cnfNussleinFinderGroups original normalizeGroup).flatten.Perm
      ((cnfCommonFilteredFind original (fun _ => false)).map Prod.snd).flatten := by
    simpa only [cnfNussleinFinderGroups,List.flatMap_def] using h
  exact hf.trans (current_cnf_common_filtered_find_partition original (fun _ => false) hd hl)

theorem current_cnf_nusslein_finder_cost (original : List (List Int))
    (hd : original.Nodup) (hl : ∀ row∈original,row.Nodup)
    (normalizeGroup : List (List Int) → List (List Int))
    (hp : ∀ g∈cnfCommonFilteredFind original (fun _ => false),
      (normalizeGroup g.2).Perm g.2) (cost : List Int → Int) :
    (((cnfNussleinFinderGroups original normalizeGroup).flatten).map cost).sum=
      ((cnfCommonKeptTernaries (cnfRemoveTautologies original) (fun _ => false)).map cost).sum := by
  exact ((current_cnf_nusslein_finder_partition original hd hl normalizeGroup hp).map cost).sum_eq

end CryptoQUBO
