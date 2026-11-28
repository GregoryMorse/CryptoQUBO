module
public import CryptoQUBO.CurrentCnfCommonFamilyEnergy
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfCommonFamilyWitnessBits {N m : Nat} (names : Fin N → String)
    (columns : Fin m → Fin 10) (a b : Fin m → Fin N) (original : String → Bool) : Assignment m :=
  fun j => cnfCommonAuxSub (columns j) (original (names (a j))) (original (names (b j)))

noncomputable def cnfCommonFamilyWitness {N m : Nat} (names : Fin N → String)
    (columns : Fin m → Fin 10) (a b : Fin m → Fin N) (used : List String)
    (candidates : Fin m → String) (original : String → Bool) : String → Bool :=
  pesFreshNamedExtend used candidates original (cnfCommonFamilyWitnessBits names columns a b original)

theorem current_cnf_common_family_witness_used {N m : Nat} (names : Fin N → String)
    (columns : Fin m → Fin 10) (a b : Fin m → Fin N) (used : List String)
    (candidates : Fin m → String) (original : String → Bool) :
    ∀ name∈used,cnfCommonFamilyWitness names columns a b used candidates original name=original name :=
  current_pes_fresh_named_extend_used used candidates original _

theorem current_cnf_common_family_witness_equations {N m : Nat} (names : Fin N → String)
    (columns : Fin m → Fin 10) (a b s : Fin m → Fin N) (used : List String)
    (candidates : Fin m → String) (halloc : ∀ j,names (s j)=pesFreshAuxLabels used candidates j)
    (ha : ∀ j,names (a j)∈used) (hb : ∀ j,names (b j)∈used) (original : String → Bool) :
    let x := cnfCommonFamilyWitness names columns a b used candidates original
    ∀ j,x (names (s j))=cnfCommonAuxSub (columns j) (x (names (a j))) (x (names (b j))) := by
  intro x j
  have hx := current_cnf_common_family_witness_used names columns a b used candidates original
  dsimp only [x]
  rw [hx _ (ha j),hx _ (hb j),halloc j]
  exact current_pes_fresh_named_extend_aux used candidates original _ j

theorem current_cnf_common_family_truth_frame {N m : Nat} (names : Fin N → String)
    (rows : Fin m → List (Fin 8 × Fin N)) (a b : Fin m → Fin N)
    (order : List (Fin m)) (used : List String) (ha : ∀ j,names (a j)∈used)
    (hb : ∀ j,names (b j)∈used) (hr : ∀ j,∀ row∈rows j,names row.2∈used)
    (x original : String → Bool) (hx : ∀ name∈used,x name=original name) :
    cnfCommonFamilyTruth names rows a b order x ↔ cnfCommonFamilyTruth names rows a b order original := by
  constructor <;> intro ht j hj row hm
  · simpa only [hx _ (ha j),hx _ (hb j),hx _ (hr j row hm)] using ht j hj row hm
  · simpa only [hx _ (ha j),hx _ (hb j),hx _ (hr j row hm)] using ht j hj row hm

theorem current_cnf_common_family_extension_nonnegative {N m : Nat} (names : Fin N ↪o String)
    (rows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (hc : ∀ j,cnfCommonAuxChoice ((rows j).map Prod.fst)=some (columns j))
    (a b s : Fin m → Fin N) (order : List (Fin m)) (initial : PesNamedSparseState String)
    (used : List String) (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (x original : String → Bool) (hx : ∀ name∈used,x name=original name) :
    0≤pesNamedFiniteEnergy names (cnfCommonFamilyRun names rows columns a b s order initial) x-
      pesNamedFiniteEnergy names initial original := by
  rw [current_cnf_common_family_energy,current_pes_named_initial_energy_frame names initial used x original hs hx]
  have hn := current_cnf_common_family_nonnegative names rows columns hc a b s order x
  omega

theorem current_cnf_common_family_fresh_zero_set {N m : Nat} (names : Fin N ↪o String)
    (rows : Fin m → List (Fin 8 × Fin N)) (columns : Fin m → Fin 10)
    (hc : ∀ j,cnfCommonAuxChoice ((rows j).map Prod.fst)=some (columns j))
    (a b s : Fin m → Fin N) (order : List (Fin m)) (initial : PesNamedSparseState String)
    (used : List String) (candidates : Fin m → String)
    (halloc : ∀ j,names (s j)=pesFreshAuxLabels used candidates j)
    (ha : ∀ j,names (a j)∈used) (hb : ∀ j,names (b j)∈used)
    (hr : ∀ j,∀ row∈rows j,names row.2∈used)
    (hs : ∀ u v,(initial.entries (u,v)).getD 0≠0 → u∈used ∧ v∈used)
    (original : String → Bool) :
    (∃ x : String → Bool,(∀ name∈used,x name=original name) ∧
      pesNamedFiniteEnergy names (cnfCommonFamilyRun names rows columns a b s order initial) x=
        pesNamedFiniteEnergy names initial original) ↔ cnfCommonFamilyTruth names rows a b order original := by
  constructor
  · rintro ⟨x,hx,hz⟩
    have he := current_cnf_common_family_energy names rows columns a b s order initial x
    have hi := current_pes_named_initial_energy_frame names initial used x original hs hx
    have hp : cnfCommonFamilyPenalty names rows columns a b s order x=0 := by omega
    exact (current_cnf_common_family_truth_frame names rows a b order used ha hb hr x original hx).mp
      (current_cnf_common_family_zero_truth names rows columns hc a b s order x hp)
  · intro ht
    let x := cnfCommonFamilyWitness names columns a b used candidates original
    have hx : ∀ name∈used,x name=original name :=
      current_cnf_common_family_witness_used names columns a b used candidates original
    have hw : ∀ j,x (names (s j))=cnfCommonAuxSub (columns j) (x (names (a j))) (x (names (b j))) :=
      current_cnf_common_family_witness_equations names columns a b s used candidates halloc ha hb original
    have htruth := (current_cnf_common_family_truth_frame names rows a b order used ha hb hr x original hx).mpr ht
    have hp := current_cnf_common_family_prescribed_zero names rows columns hc a b s order x hw htruth
    refine ⟨x,hx,?_⟩
    rw [current_cnf_common_family_energy,hp,add_zero,
      current_pes_named_initial_energy_frame names initial used x original hs hx]

end CryptoQUBO
