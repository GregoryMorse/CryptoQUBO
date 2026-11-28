module
public import CryptoQUBO.CurrentCnfWholeDictionaryRun
public import CryptoQUBO.CurrentCnfFinderPacket
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

-- The source uses the first clause of each emitted group as its ordered head.
def cnfFirstFinderHead (rows : List (List Int)) (j : Fin (cnfBinaryThreeFinder rows).length) : Fin 3 → Int :=
  fun i => ((((cnfBinaryThreeFinder rows).get j).head?.getD [])[i.val]?).getD 0

def cnfFirstFinderIds (rows : List (List Int)) (j : Fin (cnfBinaryThreeFinder rows).length) : Fin 3 → Nat :=
  fun i => (cnfFirstFinderHead rows j i).natAbs

def cnfFirstFinderCoeff (rows : List (List Int)) (j : Fin (cnfBinaryThreeFinder rows).length) : Fin 7 → Int :=
  (cnfSevenSourcePacket (cnfGroupMask (((cnfBinaryThreeFinder rows).get j).map
    (cnfGroupIncidenceRow (cnfFirstFinderIds rows j))))).getD (fun _ => 0)

def cnfFirstFinderExcluded (rows : List (List Int)) (row : List Int) : Bool :=
  (cnfBinaryThreeFinder rows).any (fun group => group.contains row)

theorem current_cnf_first_finder_head (rows : List (List Int))
    (j : Fin (cnfBinaryThreeFinder rows).length) :
    ∃ a b c,[a,b,c]∈rows ∧
      (cnfBinaryThreeFinder rows).get j=cnfBinaryThreeGroup rows a b c ∧
      cnfFirstFinderHead rows j=(![a,b,c] : Fin 3 → Int) ∧
      2≤(cnfBinaryThreeGroup rows a b c).length := by
  obtain ⟨a,b,c,hh,hg,hl⟩ := (current_cnf_binary_three_finder_member rows _).mp (List.get_mem _ j)
  refine ⟨a,b,c,hh,hg,?_,by simpa only [hg] using hl⟩
  funext i
  unfold cnfFirstFinderHead
  rw [hg]
  fin_cases i <;> simp [cnfBinaryThreeGroup]

theorem current_cnf_binary_bucket_literal (rows : List (List Int)) (a b : Int)
    (row : List Int) (hm : row∈cnfBinaryPass rows {a.natAbs,b.natAbs})
    (lit : Int) (hl : lit∈row) : lit.natAbs=a.natAbs ∨ lit.natAbs=b.natAbs := by
  have hk := ((current_cnf_binary_pass_member rows _ row).mp hm).2.2
  have he : lit.natAbs∈cnfBinaryKey row := by
    simp only [cnfBinaryKey,List.mem_toFinset,List.mem_map]
    exact ⟨lit,hl,rfl⟩
  rw [←hk] at he
  simpa only [Finset.mem_insert,Finset.mem_singleton] using he

theorem current_cnf_first_finder_incidence (rows : List (List Int))
    (j : Fin (cnfBinaryThreeFinder rows).length) (row : List Int)
    (hm : row∈(cnfBinaryThreeFinder rows).get j) (lit : Int) (hl : lit∈row) :
    ∃ i,lit.natAbs=cnfFirstFinderIds rows j i := by
  obtain ⟨a,b,c,hh,hg,he,_⟩ := current_cnf_first_finder_head rows j
  have ha : cnfFirstFinderIds rows j 0=a.natAbs := by simp [cnfFirstFinderIds,he]
  have hb : cnfFirstFinderIds rows j 1=b.natAbs := by simp [cnfFirstFinderIds,he]
  have hc : cnfFirstFinderIds rows j 2=c.natAbs := by simp [cnfFirstFinderIds,he]
  rw [hg] at hm
  rcases (current_cnf_binary_three_group_member rows a b c row).mp hm with hm|hm|hm|hm
  · subst row
    rcases List.mem_cons.mp hl with rfl|hl
    · exact ⟨0,ha.symm⟩
    rcases List.mem_cons.mp hl with rfl|hl
    · exact ⟨1,hb.symm⟩
    have heq := List.mem_singleton.mp hl
    subst lit
    exact ⟨2,hc.symm⟩
  · rcases current_cnf_binary_bucket_literal rows a b row hm lit hl with h|h
    · exact ⟨0,h.trans ha.symm⟩
    · exact ⟨1,h.trans hb.symm⟩
  · rcases current_cnf_binary_bucket_literal rows b c row hm lit hl with h|h
    · exact ⟨1,h.trans hb.symm⟩
    · exact ⟨2,h.trans hc.symm⟩
  · rcases current_cnf_binary_bucket_literal rows a c row hm lit hl with h|h
    · exact ⟨0,h.trans ha.symm⟩
    · exact ⟨2,h.trans hc.symm⟩

theorem current_cnf_first_finder_selected_packet (original : List (List Int))
    (hd : ∀ row∈original,row.Nodup)
    (j : Fin (cnfBinaryThreeFinder (cnfRemoveTautologies original)).length) :
    let rows := cnfRemoveTautologies original
    let mask := cnfGroupMask (((cnfBinaryThreeFinder rows).get j).map
      (cnfGroupIncidenceRow (cnfFirstFinderIds rows j)))
    cnfSevenSourcePacket mask=some (cnfFirstFinderCoeff rows j) ∧
      cnfGroupPacketFeasible (cnfFirstFinderCoeff rows j) mask := by
  intro rows mask
  obtain ⟨a,b,c,hh,hg,he,hlen⟩ := current_cnf_first_finder_head rows j
  have hkept := (current_cnf_remove_tautologies_member original [a,b,c]).mp hh
  have hids : cnfFirstFinderIds rows j=(![a.natAbs,b.natAbs,c.natAbs] : Fin 3 → Nat) := by
    funext i
    fin_cases i <;> simp [cnfFirstFinderIds,he]
  have hex : ∃ q,cnfSevenSourcePacket mask=some q ∧ cnfGroupPacketFeasible q mask := by
    simpa only [mask,hids,hg] using current_cnf_binary_three_packet rows a b c
      (current_cnf_kept_triple_abs_injective a b c (hd _ hkept.1) hkept.2) hlen
  obtain ⟨q,hq,hf⟩ := hex
  have hc : cnfFirstFinderCoeff rows j=q := by
    change (cnfSevenSourcePacket mask).getD (fun _ => 0)=q
    rw [hq,Option.getD_some]
  exact ⟨by simpa only [hc] using hq,by simpa only [hc] using hf⟩

theorem current_cnf_first_finder_coordinate_input (rows : List (List Int))
    (vm : Nat → Option String) (hinputs : ∀ row∈rows,∀ lit∈row,∃ name,vm lit.natAbs=some name)
    (j : Fin (cnfBinaryThreeFinder rows).length) (i : Fin 3) :
    ∃ name,vm (cnfFirstFinderIds rows j i)=some name := by
  obtain ⟨a,b,c,hh,_,he,_⟩ := current_cnf_first_finder_head rows j
  fin_cases i
  · simpa [cnfFirstFinderIds,he] using hinputs _ hh a (by simp)
  · simpa [cnfFirstFinderIds,he] using hinputs _ hh b (by simp)
  · simpa [cnfFirstFinderIds,he] using hinputs _ hh c (by simp)

theorem current_cnf_first_finder_excluded (rows : List (List Int)) (row : List Int) :
    cnfFirstFinderExcluded rows row=true ↔
      ∃ j∈List.finRange (cnfBinaryThreeFinder rows).length,row∈(cnfBinaryThreeFinder rows).get j := by
  classical
  simp only [List.mem_finRange,true_and]
  have he : cnfFirstFinderExcluded rows row=true ↔ cnfGroupConsumed (cnfBinaryThreeFinder rows) row := by
    simp [cnfFirstFinderExcluded,cnfGroupConsumed]
  rw [he]
  unfold cnfGroupConsumed
  constructor
  · rintro ⟨group,hg,hr⟩
    obtain ⟨j,rfl⟩ := List.mem_iff_get.mp hg
    exact ⟨j,hr⟩
  · rintro ⟨j,hr⟩
    exact ⟨_,List.get_mem _ j,hr⟩

end CryptoQUBO
