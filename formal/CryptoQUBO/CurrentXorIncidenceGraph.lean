module
public import CryptoQUBO.CurrentXorIncidenceCounts
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

def currentXorSourceOverlapKeys (incidence : String → List Nat)
    (iteration : List String) : Finset Nat := (iteration.flatMap incidence).toFinset

theorem current_xor_source_overlap_keys_member (rowVars : Nat → Finset String)
    (processed index : Nat) (iteration : List String) :
    index∈currentXorSourceOverlapKeys (currentXorSourceRowIncidence rowVars processed) iteration ↔
      ∃ name∈iteration,index<processed ∧ name∈rowVars index := by
  simp only [currentXorSourceOverlapKeys,List.mem_toFinset,List.mem_flatMap,
    current_xor_source_row_incidence_member]

theorem current_xor_source_overlap_keys_prior (rowVars : Nat → Finset String)
    (processed index : Nat) (iteration : List String)
    (member : index∈currentXorSourceOverlapKeys (currentXorSourceRowIncidence rowVars processed) iteration) :
    index<processed := by
  obtain ⟨name,_,prior,_⟩ := (current_xor_source_overlap_keys_member rowVars processed index iteration).mp member
  exact prior

theorem current_xor_source_overlap_keys_complete (rowVars : Nat → Finset String)
    (newIndex oldIndex : Nat) (iteration : List String) (complete : iteration.toFinset=rowVars newIndex) :
    oldIndex∈currentXorSourceOverlapKeys (currentXorSourceRowIncidence rowVars newIndex) iteration ↔
      oldIndex<newIndex ∧ ((rowVars newIndex)∩(rowVars oldIndex)).Nonempty := by
  rw [current_xor_source_overlap_keys_member]
  have names : ∀ name,name∈iteration ↔ name∈rowVars newIndex := by
    intro name
    rw [← complete,List.mem_toFinset]
  constructor
  · rintro ⟨name,member,prior,found⟩
    exact ⟨prior,⟨name,Finset.mem_inter.mpr ⟨(names name).mp member,found⟩⟩⟩
  · rintro ⟨prior,name,found⟩
    have parts := Finset.mem_inter.mp found
    exact ⟨name,(names name).mpr parts.1,prior,parts.2⟩

def currentXorSourcePairLinks (newIndex oldIndex : Nat) : Option Bool → List (Nat × Nat)
  | none => []
  | some true => [(newIndex,oldIndex)]
  | some false => [(oldIndex,newIndex)]

theorem current_xor_source_pair_links_member (newIndex oldIndex prior node : Nat)
    (direction : Option Bool) :
    (prior,node)∈currentXorSourcePairLinks newIndex oldIndex direction ↔
      (direction=some true ∧ prior=newIndex ∧ node=oldIndex) ∨
      (direction=some false ∧ prior=oldIndex ∧ node=newIndex) := by
  cases direction with
  | none => simp [currentXorSourcePairLinks]
  | some bit => cases bit <;> simp [currentXorSourcePairLinks]

def currentXorGraphInsertRun : List (Nat × Nat) → (Nat → Finset Nat) → (Nat → Finset Nat)
  | [],graph => graph
  | link::rest,graph => currentXorGraphInsertRun rest
    (fun prior => if prior=link.1 then insert link.2 (graph prior) else graph prior)

theorem current_xor_graph_insert_run_member (links : List (Nat × Nat))
    (graph : Nat → Finset Nat) (prior node : Nat) :
    node∈currentXorGraphInsertRun links graph prior ↔ node∈graph prior ∨ (prior,node)∈links := by
  induction links generalizing graph with
  | nil => simp [currentXorGraphInsertRun]
  | cons link rest ih =>
    obtain ⟨source,target⟩ := link
    rw [currentXorGraphInsertRun,ih]
    by_cases same : prior=source
    · rw [ite_eq_left same]
      simp only [Finset.mem_insert,List.mem_cons,Prod.mk.injEq]
      tauto
    · rw [ite_eq_right same]
      simp only [List.mem_cons,Prod.mk.injEq]
      tauto

def currentXorSourceGraphLinks (n : Nat) (rowVars : Nat → Finset String)
    (iterations : Nat → List String) : List (Nat × Nat) :=
  (List.range n).flatMap (fun newIndex =>
    ((currentXorSourceOverlapKeys (currentXorSourceRowIncidence rowVars newIndex)
      (iterations newIndex)).sort).flatMap (fun oldIndex =>
      currentXorSourcePairLinks newIndex oldIndex
        (currentXorOverlapPairDirection (rowVars newIndex).card (rowVars oldIndex).card
          (currentXorSourceOverlapCounts (currentXorSourceRowIncidence rowVars newIndex)
            (iterations newIndex) (fun _ => 0) oldIndex))))

theorem current_xor_source_graph_links_member (n : Nat) (rowVars : Nat → Finset String)
    (iterations : Nat → List String) (prior node : Nat) :
    (prior,node)∈currentXorSourceGraphLinks n rowVars iterations ↔
      ∃ newIndex,newIndex<n ∧ ∃ oldIndex,
        oldIndex∈currentXorSourceOverlapKeys (currentXorSourceRowIncidence rowVars newIndex) (iterations newIndex) ∧
        ((currentXorOverlapPairDirection (rowVars newIndex).card (rowVars oldIndex).card
            (currentXorSourceOverlapCounts (currentXorSourceRowIncidence rowVars newIndex)
              (iterations newIndex) (fun _ => 0) oldIndex)=some true ∧ prior=newIndex ∧ node=oldIndex) ∨
         (currentXorOverlapPairDirection (rowVars newIndex).card (rowVars oldIndex).card
            (currentXorSourceOverlapCounts (currentXorSourceRowIncidence rowVars newIndex)
              (iterations newIndex) (fun _ => 0) oldIndex)=some false ∧ prior=oldIndex ∧ node=newIndex)) := by
  simp only [currentXorSourceGraphLinks,List.mem_flatMap,List.mem_range,Finset.mem_sort,
    current_xor_source_pair_links_member]

def currentXorSourceGraph (n : Nat) (rowVars : Nat → Finset String)
    (iterations : Nat → List String) : Nat → Finset Nat :=
  currentXorGraphInsertRun (currentXorSourceGraphLinks n rowVars iterations) (fun _ => ∅)

theorem current_xor_source_graph_member (n : Nat) (rowVars : Nat → Finset String)
    (iterations : Nat → List String) (prior node : Nat) :
    node∈currentXorSourceGraph n rowVars iterations prior ↔
      (prior,node)∈currentXorSourceGraphLinks n rowVars iterations := by
  simp only [currentXorSourceGraph,current_xor_graph_insert_run_member,Finset.notMem_empty,false_or]

theorem current_xor_source_graph_nodes (n : Nat) (rowVars : Nat → Finset String)
    (iterations : Nat → List String) (prior node : Nat)
    (member : node∈currentXorSourceGraph n rowVars iterations prior) : prior<n ∧ node<n := by
  rw [current_xor_source_graph_member,current_xor_source_graph_links_member] at member
  obtain ⟨newIndex,newBound,oldIndex,key,link⟩ := member
  have oldBound := current_xor_source_overlap_keys_prior rowVars newIndex oldIndex (iterations newIndex) key
  rcases link with ⟨_,rfl,rfl⟩ | ⟨_,rfl,rfl⟩ <;> omega

theorem current_xor_source_graph_eq_overlap (n : Nat) (rowVars : Nat → Finset String)
    (iterations : Nat → List String)
    (enumerations : ∀ index,index<n → (iterations index).Nodup ∧ (iterations index).toFinset=rowVars index)
    (prior : Nat) (priorBound : prior<n) :
    currentXorSourceGraph n rowVars iterations prior=
      currentXorReadyOverlapEdges (Finset.range n) rowVars prior := by
  ext node
  rw [current_xor_source_graph_member,current_xor_source_graph_links_member]
  simp only [currentXorReadyOverlapEdges,Finset.mem_filter,Finset.mem_range]
  constructor
  · rintro ⟨newIndex,newBound,oldIndex,key,link⟩
    have older := (current_xor_source_overlap_keys_complete rowVars newIndex oldIndex
      (iterations newIndex) (enumerations newIndex newBound).2).mp key
    have trueCase := current_xor_source_counted_pair_true rowVars newIndex oldIndex
      (iterations newIndex) (enumerations newIndex newBound).1 (enumerations newIndex newBound).2 older.1
    have falseCase := current_xor_source_counted_pair_false rowVars newIndex oldIndex
      (iterations newIndex) (enumerations newIndex newBound).1 (enumerations newIndex newBound).2 older.1
    rcases link with ⟨direction,rfl,rfl⟩ | ⟨direction,rfl,rfl⟩
    · exact ⟨by omega,trueCase.mp direction⟩
    · have condition := falseCase.mp direction
      exact ⟨newBound,condition.1,by simpa only [Finset.inter_comm] using condition.2⟩
  · rintro ⟨nodeBound,smaller,beneficial⟩
    have different : node≠prior := by intro equal;subst node;omega
    have shared : ((rowVars prior)∩(rowVars node)).Nonempty := Finset.card_pos.mp (by omega)
    by_cases older : node<prior
    · refine ⟨prior,priorBound,node,?_,Or.inl ⟨?_,rfl,rfl⟩⟩
      · exact (current_xor_source_overlap_keys_complete rowVars prior node (iterations prior)
          (enumerations prior priorBound).2).mpr ⟨older,shared⟩
      · exact (current_xor_source_counted_pair_true rowVars prior node (iterations prior)
          (enumerations prior priorBound).1 (enumerations prior priorBound).2 older).mpr ⟨smaller,beneficial⟩
    · have reverse : prior<node := by omega
      refine ⟨node,nodeBound,prior,?_,Or.inr ⟨?_,rfl,rfl⟩⟩
      · apply (current_xor_source_overlap_keys_complete rowVars node prior (iterations node)
          (enumerations node nodeBound).2).mpr
        exact ⟨reverse,by simpa only [Finset.inter_comm] using shared⟩
      · apply (current_xor_source_counted_pair_false rowVars node prior (iterations node)
          (enumerations node nodeBound).1 (enumerations node nodeBound).2 reverse).mpr
        exact ⟨smaller,by simpa only [Finset.inter_comm] using beneficial⟩

def currentXorSourceGraphWithKeyOrder (n : Nat) (rowVars : Nat → Finset String)
    (iterations : Nat → List String) (keyIterations : Nat → List Nat) : Nat → Finset Nat :=
  currentXorGraphInsertRun
    ((List.range n).flatMap (fun newIndex => (keyIterations newIndex).flatMap (fun oldIndex =>
      currentXorSourcePairLinks newIndex oldIndex
        (currentXorOverlapPairDirection (rowVars newIndex).card (rowVars oldIndex).card
          (currentXorSourceOverlapCounts (currentXorSourceRowIncidence rowVars newIndex)
            (iterations newIndex) (fun _ => 0) oldIndex))))) (fun _ => ∅)

theorem current_xor_source_graph_key_order_independent (n : Nat)
    (rowVars : Nat → Finset String) (iterations : Nat → List String)
    (keyIterations : Nat → List Nat)
    (complete : ∀ index,index<n → (keyIterations index).toFinset=
      currentXorSourceOverlapKeys (currentXorSourceRowIncidence rowVars index) (iterations index)) :
    currentXorSourceGraphWithKeyOrder n rowVars iterations keyIterations=
      currentXorSourceGraph n rowVars iterations := by
  funext prior
  ext node
  simp only [currentXorSourceGraphWithKeyOrder,currentXorSourceGraph,
    current_xor_graph_insert_run_member,Finset.notMem_empty,false_or,
    currentXorSourceGraphLinks,List.mem_flatMap,List.mem_range]
  constructor
  · rintro ⟨newIndex,bound,oldIndex,key,link⟩
    refine ⟨newIndex,bound,oldIndex,?_,link⟩
    have inSet := List.mem_toFinset.mpr key
    rw [complete newIndex bound] at inSet
    simpa only [Finset.mem_sort] using inSet
  · rintro ⟨newIndex,bound,oldIndex,key,link⟩
    refine ⟨newIndex,bound,oldIndex,?_,link⟩
    apply List.mem_toFinset.mp
    rw [complete newIndex bound]
    simpa only [Finset.mem_sort] using key

end CryptoQUBO
