module
public import CryptoQUBO.CurrentCnfNussleinFamily
public import CryptoQUBO.CurrentCnfCommonAuxSparseEmission
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def cnfNussleinCoordinates {α : Type} (kind : Fin 8) (a b c : α) : α × α × α :=
  match kind.val with
  | 2 => (a,c,b)
  | 3 => (c,b,a)
  | 5 => (b,a,c)
  | 6 => (c,b,a)
  | _ => (a,b,c)

def cnfNussleinEvents (kind : Fin 8) (a b c s : String) : List (PesNamedEmissionEvent String) :=
  let args := cnfNussleinCoordinates kind a b c
  cnfCommonAuxEvents (cnfNussleinPacket (cnfNussleinSignedKind kind)) args.1 args.2.1 args.2.2 s

def cnfNussleinNamedRun {p : Nat} (kind : Fin p → Fin 8) (a b c s : Fin p → String)
    (order : List (Fin p)) (initial : PesNamedSparseState String) : PesNamedSparseState String :=
  order.foldl (fun store j => pesNamedEmissionEventRun store
    (cnfNussleinEvents (kind j) (a j) (b j) (c j) (s j))) initial

theorem current_cnf_nusslein_events_energy {N : Nat} (names : Fin N ↪o String)
    (kind : Fin 8) (a b c s : Fin N) (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names (pesNamedEmissionEventRun initial
      (cnfNussleinEvents kind (names a) (names b) (names c) (names s))) x=
      pesNamedFiniteEnergy names initial x+
        cnfNussleinSignedEnergy kind (x (names a)) (x (names b)) (x (names c)) (x (names s)) := by
  fin_cases kind <;>
    simp only [cnfNussleinEvents,cnfNussleinCoordinates,cnfNussleinSignedEnergy,
      cnfNussleinSignedArgs,cnfNussleinSignedKind] <;>
    apply current_cnf_common_aux_sparse_energy

theorem current_cnf_nusslein_named_run_energy {N p : Nat} (names : Fin N ↪o String)
    (kind : Fin p → Fin 8) (a b c s : Fin p → Fin N) (order : List (Fin p))
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names
      (cnfNussleinNamedRun kind (names ∘ a) (names ∘ b) (names ∘ c) (names ∘ s) order initial) x=
      pesNamedFiniteEnergy names initial x+
        (order.map (fun j => cnfNussleinSignedEnergy (kind j)
          (x (names (a j))) (x (names (b j))) (x (names (c j))) (x (names (s j))))).sum := by
  induction order generalizing initial with
  | nil => simp [cnfNussleinNamedRun]
  | cons j rest ih =>
    change pesNamedFiniteEnergy names (cnfNussleinNamedRun kind (names ∘ a) (names ∘ b)
      (names ∘ c) (names ∘ s) rest (pesNamedEmissionEventRun initial
        (cnfNussleinEvents (kind j) (names (a j)) (names (b j)) (names (c j)) (names (s j))))) x=_
    rw [ih,current_cnf_nusslein_events_energy]
    simp only [List.map_cons,List.sum_cons]
    omega

theorem current_cnf_nusslein_complete_run_energy {N p : Nat} (names : Fin N ↪o String)
    (kind : Fin p → Fin 8) (a b c s : Fin p → Fin N)
    (initial : PesNamedSparseState String) (x : String → Bool) :
    pesNamedFiniteEnergy names
      (cnfNussleinNamedRun kind (names ∘ a) (names ∘ b) (names ∘ c) (names ∘ s)
        (List.finRange p) initial) x=pesNamedFiniteEnergy names initial x+
      cnfNussleinFamilyEnergy kind (x ∘ names ∘ a) (x ∘ names ∘ b) (x ∘ names ∘ c) (x ∘ names ∘ s) := by
  rw [current_cnf_nusslein_named_run_energy]
  simp only [cnfNussleinFamilyEnergy,List.finRange,List.map_ofFn,List.sum_ofFn,Function.comp_def]

end CryptoQUBO
