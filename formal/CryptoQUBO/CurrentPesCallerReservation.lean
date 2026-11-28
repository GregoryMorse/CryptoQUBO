module
public import CryptoQUBO.CurrentPesReservationGraph
public import CryptoQUBO.CurrentPesNamedSparseTransport
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def pesCallerReserveMany {N : Nat} (graph : Fin N → PesReservationObject N) :
    List (Fin N) → Finset String → Finset String
  | [],used => used
  | root::rest,used => pesCallerReserveMany graph rest (pesReservationCollect graph [root] used).used

theorem current_pes_caller_reserve_many_mono {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) : initial ⊆ pesCallerReserveMany graph roots initial := by
  induction roots generalizing initial with
  | nil => exact Finset.Subset.refl _
  | cons root rest ih =>
    intro name hn
    apply ih
    exact (current_pes_reservation_collect_exact graph [root] initial name).mpr (Or.inl hn)

theorem current_pes_caller_reserve_many_reachable {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (root node : Fin N) (name : String)
    (hr : root ∈ roots) (hn : PesReservationReachable graph [root] node) (hg : graph node = .label name) :
    name ∈ pesCallerReserveMany graph roots initial := by
  induction roots generalizing initial with
  | nil => simp at hr
  | cons first rest ih =>
    rcases List.mem_cons.mp hr with he | hr
    · subst first
      exact current_pes_caller_reserve_many_mono graph rest _
        ((current_pes_reservation_collect_exact graph [root] initial name).mpr (Or.inr ⟨node,hn,hg⟩))
    · exact ih _ hr

def pesCallerBqmLookup : List ((String × String) × Int) → (String × String) → Option Int
  | [],_ => none
  | (key,value)::rest,target => if target=key then some value else pesCallerBqmLookup rest target

theorem current_pes_caller_bqm_nonzero_record (records : List ((String × String) × Int))
    (key : String × String) (hn : (pesCallerBqmLookup records key).getD 0 ≠ 0) :
    ∃ value, (key,value) ∈ records := by
  induction records with
  | nil => simp [pesCallerBqmLookup] at hn
  | cons entry rest ih =>
    rcases entry with ⟨other,value⟩
    by_cases he : key=other
    · subst other; exact ⟨value,by simp⟩
    · simp only [pesCallerBqmLookup,he,↓reduceIte] at hn
      obtain ⟨v,hv⟩ := ih hn
      exact ⟨v,by simp [hv]⟩

/-- Dict children are keys followed by values; only key payload is needed for coverage. -/
def PesCallerBqmGraph {N : Nat} (graph : Fin N → PesReservationObject N) (root : Fin N)
    (records : List ((String × String) × Int)) : Prop :=
  ∃ keys values : List (Fin N), graph root = .container (keys++values) ∧
    ∀ a b value, ((a,b),value) ∈ records → ∃ key ∈ keys, ∃ left right,
      graph key = .container [left,right] ∧ graph left = .label a ∧ graph right = .label b

def PesCallerSignedRowGraph {N : Nat} (graph : Fin N → PesReservationObject N) (root : Fin N)
    (row : List (Bool × String)) : Prop :=
  ∃ items : List (Fin N), graph root = .container items ∧
    ∀ flag name, (flag,name) ∈ row → ∃ item ∈ items, ∃ flagNode nameNode,
      graph item = .container [flagNode,nameNode] ∧ graph nameNode = .label name

theorem current_pes_caller_bqm_endpoints_reserved {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (root : Fin N)
    (records : List ((String × String) × Int)) (hr : root ∈ roots)
    (hshape : PesCallerBqmGraph graph root records) (a b : String)
    (hn : (pesCallerBqmLookup records (a,b)).getD 0 ≠ 0) :
    a ∈ pesCallerReserveMany graph roots initial ∧ b ∈ pesCallerReserveMany graph roots initial := by
  obtain ⟨value,hv⟩ := current_pes_caller_bqm_nonzero_record records (a,b) hn
  obtain ⟨keys,values,hroot,hkeys⟩ := hshape
  obtain ⟨key,hkey,left,right,hpair,ha,hb⟩ := hkeys a b value hv
  have hk : PesReservationReachable graph [root] key :=
    PesReservationReachable.child (PesReservationReachable.root (node := root) (by simp))
      (by simp [hroot,pesReservationChildren,hkey])
  constructor
  · exact current_pes_caller_reserve_many_reachable graph roots initial root left a hr
      (PesReservationReachable.child hk (by simp [hpair,pesReservationChildren])) ha
  · exact current_pes_caller_reserve_many_reachable graph roots initial root right b hr
      (PesReservationReachable.child hk (by simp [hpair,pesReservationChildren])) hb

theorem current_pes_caller_signed_row_reserved {N : Nat} (graph : Fin N → PesReservationObject N)
    (roots : List (Fin N)) (initial : Finset String) (root : Fin N) (row : List (Bool × String))
    (hr : root ∈ roots) (hshape : PesCallerSignedRowGraph graph root row)
    (flag : Bool) (name : String) (hn : (flag,name) ∈ row) :
    name ∈ pesCallerReserveMany graph roots initial := by
  obtain ⟨items,hroot,hitems⟩ := hshape
  obtain ⟨item,hi,flagNode,nameNode,hitem,hname⟩ := hitems flag name hn
  have he : PesReservationReachable graph [root] item :=
    PesReservationReachable.child (PesReservationReachable.root (node := root) (by simp))
      (by simp [hroot,pesReservationChildren,hi])
  exact current_pes_caller_reserve_many_reachable graph roots initial root nameNode name hr
    (PesReservationReachable.child he (by simp [hitem,pesReservationChildren])) hname


noncomputable def pesCallerReservedNames {N : Nat} (graph : Fin N → PesReservationObject N)
    (bqmRoot submapRoot rowRoot : Fin N) (initial : Finset String) : List String :=
  (pesCallerReserveMany graph [bqmRoot,submapRoot,rowRoot] initial).toList

def pesCallerSignedOutputRow {k : Nat} (inputs : Fin k → String) (output : String)
    (isXor : Bool) : List (Bool × String) := List.ofFn (fun i => (false,inputs i)) ++ [(isXor,output)]

theorem current_pes_caller_output_inputs_reserved {N k : Nat} (graph : Fin N → PesReservationObject N)
    (bqmRoot submapRoot rowRoot : Fin N) (initial : Finset String)
    (inputs : Fin k → String) (output : String) (isXor : Bool)
    (hrow : PesCallerSignedRowGraph graph rowRoot (pesCallerSignedOutputRow inputs output isXor)) :
    ∀ i, inputs i ∈ pesCallerReservedNames graph bqmRoot submapRoot rowRoot initial := by
  intro i
  simp only [pesCallerReservedNames,Finset.mem_toList]
  apply current_pes_caller_signed_row_reserved graph _ initial rowRoot _ (by simp) hrow false
  simp only [pesCallerSignedOutputRow,List.mem_append]
  left
  exact List.mem_ofFn.mpr ⟨i,rfl⟩

theorem current_pes_caller_output_reserved {N k : Nat} (graph : Fin N → PesReservationObject N)
    (bqmRoot submapRoot rowRoot : Fin N) (initial : Finset String)
    (inputs : Fin k → String) (output : String) (isXor : Bool)
    (hrow : PesCallerSignedRowGraph graph rowRoot (pesCallerSignedOutputRow inputs output isXor)) :
    output ∈ pesCallerReservedNames graph bqmRoot submapRoot rowRoot initial := by
  simp only [pesCallerReservedNames,Finset.mem_toList]
  apply current_pes_caller_signed_row_reserved graph _ initial rowRoot _ (by simp) hrow isXor
  simp [pesCallerSignedOutputRow]

def pesCallerRecordState (offset : Int) (records : List ((String × String) × Int)) : PesNamedSparseState String :=
  ⟨offset,pesCallerBqmLookup records⟩

theorem current_pes_caller_record_support_reserved {N : Nat} (graph : Fin N → PesReservationObject N)
    (bqmRoot submapRoot rowRoot : Fin N) (initial : Finset String)
    (records : List ((String × String) × Int)) (offset : Int)
    (hbqm : PesCallerBqmGraph graph bqmRoot records) :
    ∀ a b, ((pesCallerRecordState offset records).entries (a,b)).getD 0 ≠ 0 →
      a ∈ pesCallerReservedNames graph bqmRoot submapRoot rowRoot initial ∧
      b ∈ pesCallerReservedNames graph bqmRoot submapRoot rowRoot initial := by
  intro a b hn
  simpa only [pesCallerReservedNames,Finset.mem_toList] using
    current_pes_caller_bqm_endpoints_reserved graph [bqmRoot,submapRoot,rowRoot] initial bqmRoot
      records (by simp) hbqm a b hn

theorem current_pes_caller_reserved_output_projected_zero_set {N k : Nat}
    (graph : Fin N → PesReservationObject N) (bqmRoot submapRoot rowRoot : Fin N)
    (initialUsed : Finset String) (records : List ((String × String) × Int)) (offset : Int)
    (inputs : Fin k → String) (output : String) (isXor : Bool)
    (candidates : Fin (pesProducerWidth (k+1)) → String) (original : String → Bool)
    (hbqm : PesCallerBqmGraph graph bqmRoot records)
    (hrow : PesCallerSignedRowGraph graph rowRoot (pesCallerSignedOutputRow inputs output isXor)) :
    let used := pesCallerReservedNames graph bqmRoot submapRoot rowRoot initialUsed
    let hi := current_pes_caller_output_inputs_reserved graph bqmRoot submapRoot rowRoot initialUsed inputs output isXor hrow
    let ho := current_pes_caller_output_reserved graph bqmRoot submapRoot rowRoot initialUsed inputs output isXor hrow
    let prior := pesCallerRecordState offset records
    (∃ x : String → Bool, (∀ name ∈ used, x name = original name) ∧
      pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates))
        (pesNamedFreshOutputState used candidates inputs output isXor hi ho prior) x =
      pesNamedFiniteEnergy (pesSortedPhysicalNames (pesFreshOutputNameSet used candidates)) prior original) ↔
      pesCallerOutputRelation isXor (fun i => original (inputs i)) (original output) := by
  dsimp only
  exact current_pes_named_fresh_output_projected_zero_set _ candidates inputs output isXor _ _
    (pesCallerRecordState offset records) original
    (current_pes_caller_record_support_reserved graph bqmRoot submapRoot rowRoot initialUsed records offset hbqm)


end CryptoQUBO
