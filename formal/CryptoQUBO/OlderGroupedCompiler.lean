module
public import CryptoQUBO.OlderGroupedOrientation
public import CryptoQUBO.IndexedFamily
@[expose] public section
namespace CryptoQUBO

abbrev GroupedChunk (n : Nat) := GroupedLiteralPair n ×
  List (PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n))

def groupedChunkRows {n : Nat} (chunk : GroupedChunk n) : List (SharedTernaryClause n) :=
  chunk.2.map (fun r => groupedPairSharedClause r.payload chunk.1)

def groupedChunkQubo {n : Nat} (chunk : GroupedChunk n) : Quadratic (n+1) :=
  sharedClauseFamilyQubo chunk.1.1.1 chunk.1.2.1 (groupedChunkRows chunk)

def groupedChunkCost {n : Nat} (chunk : GroupedChunk n) (x : Assignment n) : Int :=
  sharedWeightedCost SharedTernaryClause.weight
    (sharedClauseCost chunk.1.1.1 chunk.1.2.1) (groupedChunkRows chunk) x

def groupedChunkWellFormed {n : Nat} (cs : List (GroupedTernaryClause n))
    (chunk : GroupedChunk n) : Prop :=
  ∀ r∈chunk.2,r∈groupedClauseInputRows cs ∧ chunk.1∈pairIncidenceKeys r

theorem grouped_greedy_chunks_well_formed {n : Nat}
    (cs : List (GroupedTernaryClause n)) :
    ∀ chunk∈groupedGreedyChunks cs,groupedChunkWellFormed cs chunk := by
  intro chunk hchunk
  exact (grouped_greedy_chunk_compatibility cs chunk.1 chunk.2 hchunk).2

theorem grouped_chunk_row_orientation {n : Nat}
    (cs : List (GroupedTernaryClause n)) (chunk : GroupedChunk n)
    (h : groupedChunkWellFormed cs chunk)
    (r : PairIncidenceRow (GroupedTernaryClause n) (GroupedLiteralPair n))
    (hr : r∈chunk.2) :
    r.payload∈cs ∧ chunk.1∈pairIncidenceKeys (groupedClauseIncidence r.payload) := by
  obtain ⟨hin,hpair⟩ := h r hr
  obtain ⟨he,hpayload⟩ := grouped_greedy_chunk_row_original cs r hin
  exact ⟨hpayload,by rwa [he] at hpair⟩

theorem grouped_chunk_rows_nonnegative {n : Nat}
    (cs : List (GroupedTernaryClause n)) (chunk : GroupedChunk n)
    (hw : ∀ c∈cs,0≤c.weight) (h : groupedChunkWellFormed cs chunk) :
    ∀ c∈groupedChunkRows chunk,0≤c.weight := by
  intro c hc
  obtain ⟨r,hr,he⟩ := List.mem_map.mp hc
  subst c
  exact hw r.payload (grouped_chunk_row_orientation cs chunk h r hr).1

theorem grouped_chunk_original_cost {n : Nat}
    (cs : List (GroupedTernaryClause n)) (chunk : GroupedChunk n)
    (h : groupedChunkWellFormed cs chunk) (x : Assignment n) :
    groupedChunkCost chunk x =
      pairIncidenceValueSum (fun c => c.weight*groupedClauseUnitCost c x) chunk.2 := by
  unfold groupedChunkCost sharedWeightedCost groupedChunkRows pairIncidenceValueSum
  rw [List.map_map]
  apply congrArg List.sum
  apply List.map_congr_left
  intro r hr
  simp only [Function.comp_apply]
  rw [grouped_pair_shared_weight,grouped_pair_shared_unit_cost r.payload chunk.1
    (grouped_chunk_row_orientation cs chunk h r hr).2]

theorem grouped_greedy_chunk_cost_sum {n : Nat}
    (cs : List (GroupedTernaryClause n)) (x : Assignment n) :
    ((groupedGreedyChunks cs).map (fun chunk => groupedChunkCost chunk x)).sum =
      groupedOriginalCost cs x := by
  have he : (groupedGreedyChunks cs).map (fun chunk => groupedChunkCost chunk x) =
      (groupedGreedyChunks cs).map (fun chunk =>
        pairIncidenceValueSum (fun c => c.weight*groupedClauseUnitCost c x) chunk.2) := by
    apply List.map_congr_left
    intro chunk hchunk
    exact grouped_chunk_original_cost cs chunk
      (grouped_greedy_chunks_well_formed cs chunk hchunk) x
  rw [he,grouped_greedy_cost_partition]

theorem grouped_extend_shared_join {n : Nat} (x : Assignment n) (s : Assignment 1) :
    extendSharedAssignment x (s 0) = joinAssignment x s := by
  funext i
  by_cases hi : i.val<n
  · simp [extendSharedAssignment,joinAssignment,hi]
  · have he : (⟨i.val-n,by have := i.isLt; omega⟩ : Fin 1)=0 := by
      apply Fin.ext
      have := i.isLt
      omega
    simp [extendSharedAssignment,joinAssignment,hi,he]

theorem grouped_chunk_weighted_cost {n : Nat}
    (cs : List (GroupedTernaryClause n)) (chunk : GroupedChunk n)
    (hw : ∀ c∈cs,0≤c.weight) (h : groupedChunkWellFormed cs chunk) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment 1) =>
        (groupedChunkQubo chunk).eval (joinAssignment x s))
      (groupedChunkCost chunk) := by
  have hc := older_shared_pair_weighted_maxsat chunk.1.1.1 chunk.1.2.1
    (groupedChunkRows chunk) (grouped_chunk_rows_nonnegative cs chunk hw h)
  refine ⟨?_,?_⟩
  · intro x s
    have hl := hc.lower_bound x (s 0)
    rwa [grouped_extend_shared_join] at hl
  · intro x
    obtain ⟨s,hs⟩ := hc.attained x
    refine ⟨fun _=>s,?_⟩
    rw [← grouped_extend_shared_join]
    exact hs

abbrev groupedChunksAuxiliaryCount {n : Nat} : List (GroupedChunk n) → Nat
  | [] => 0
  | _::chunks => 1+groupedChunksAuxiliaryCount chunks

theorem grouped_chunks_auxiliary_count {n : Nat} (chunks : List (GroupedChunk n)) :
    groupedChunksAuxiliaryCount chunks=chunks.length := by
  induction chunks with
  | nil => rfl
  | cons chunk chunks ih => simp [groupedChunksAuxiliaryCount,ih,Nat.add_comm]

def groupedChunksTerms {n : Nat} :
    (chunks : List (GroupedChunk n)) → List (QTerm (n+groupedChunksAuxiliaryCount chunks))
  | [] => []
  | chunk::chunks =>
    reindexTerms (familyLeftWires n 1 (groupedChunksAuxiliaryCount chunks))
      (quadraticTermList (groupedChunkQubo chunk)) ++
    reindexTerms (familyTailWires n 1 (groupedChunksAuxiliaryCount chunks))
      (groupedChunksTerms chunks)

def groupedChunksQubo {n : Nat} (chunks : List (GroupedChunk n)) :
    Quadratic (n+groupedChunksAuxiliaryCount chunks) :=
  termsCompile (groupedChunksTerms chunks)

def groupedChunksCost {n : Nat} (chunks : List (GroupedChunk n)) (x : Assignment n) : Int :=
  (chunks.map (fun chunk => groupedChunkCost chunk x)).sum

theorem grouped_chunks_cost_cons {n : Nat} (chunk : GroupedChunk n)
    (chunks : List (GroupedChunk n)) (x : Assignment n) :
    groupedChunksCost (chunk::chunks) x=groupedChunkCost chunk x+groupedChunksCost chunks x :=
  rfl

theorem grouped_chunks_terms_join {n : Nat} (chunk : GroupedChunk n)
    (chunks : List (GroupedChunk n)) (x : Assignment n)
    (s : Assignment 1) (t : Assignment (groupedChunksAuxiliaryCount chunks)) :
    termsEval (groupedChunksTerms (chunk::chunks)) (joinAssignment x (joinAssignment s t)) =
      (groupedChunkQubo chunk).eval (joinAssignment x s)+
      termsEval (groupedChunksTerms chunks) (joinAssignment x t) := by
  rw [groupedChunksTerms,termsEval_append,reindex_terms_eval,reindex_terms_eval,
    family_left_wires_assignment,family_tail_wires_assignment,quadratic_term_list_eval]

theorem grouped_chunks_weighted_cost {n : Nat}
    (cs : List (GroupedTernaryClause n)) (chunks : List (GroupedChunk n))
    (hw : ∀ c∈cs,0≤c.weight) (h : ∀ chunk∈chunks,groupedChunkWellFormed cs chunk) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (groupedChunksAuxiliaryCount chunks)) =>
        (groupedChunksQubo chunks).eval (joinAssignment x s))
      (groupedChunksCost chunks) := by
  induction chunks with
  | nil =>
    refine ⟨?_,?_⟩
    · intro x s
      simp [groupedChunksQubo,groupedChunksTerms,termsCompile_correct,termsEval,groupedChunksCost]
    · intro x
      exact ⟨fun _=>false,by
        simp [groupedChunksQubo,groupedChunksTerms,termsCompile_correct,termsEval,groupedChunksCost]⟩
  | cons chunk chunks ih =>
    have hhead := grouped_chunk_weighted_cost cs chunk hw (h chunk (by simp))
    have htail := ih (fun c hc=>h c (by simp [hc]))
    refine ⟨?_,?_⟩
    · intro x s
      let a : Assignment 1 := fun i=>s (inputIndex 1 (groupedChunksAuxiliaryCount chunks) i)
      let b : Assignment (groupedChunksAuxiliaryCount chunks) :=
        fun i=>s (auxIndex 1 (groupedChunksAuxiliaryCount chunks) i)
      have hs : joinAssignment a b=s := join_assignment_split _ _ s
      have hh := hhead.lower_bound x a
      have ht := htail.lower_bound x b
      rw [groupedChunksQubo,termsCompile_correct,← hs,
        grouped_chunks_terms_join,grouped_chunks_cost_cons]
      rw [groupedChunksQubo,termsCompile_correct] at ht
      omega
    · intro x
      obtain ⟨a,ha⟩ := hhead.attained x
      obtain ⟨b,hb⟩ := htail.attained x
      refine ⟨joinAssignment a b,?_⟩
      rw [groupedChunksQubo,termsCompile_correct,grouped_chunks_terms_join,
        grouped_chunks_cost_cons,ha]
      rw [groupedChunksQubo,termsCompile_correct] at hb
      rw [hb]

def groupedGreedyQubo {n : Nat} (cs : List (GroupedTernaryClause n)) :
    Quadratic (n+groupedChunksAuxiliaryCount (groupedGreedyChunks cs)) :=
  groupedChunksQubo (groupedGreedyChunks cs)

theorem grouped_greedy_weighted_maxsat {n : Nat} (cs : List (GroupedTernaryClause n))
    (hw : ∀ c∈cs,0≤c.weight) :
    RealizesCost
      (fun (x : Assignment n) (s : Assignment (groupedChunksAuxiliaryCount (groupedGreedyChunks cs))) =>
        (groupedGreedyQubo cs).eval (joinAssignment x s))
      (groupedOriginalCost cs) := by
  have h := grouped_chunks_weighted_cost cs (groupedGreedyChunks cs) hw
    (grouped_greedy_chunks_well_formed cs)
  have hecost : groupedChunksCost (groupedGreedyChunks cs)=groupedOriginalCost cs := by
    funext x
    exact grouped_greedy_chunk_cost_sum cs x
  rw [hecost] at h
  exact h

theorem grouped_greedy_compiler_auxiliary_count {n : Nat} (cs : List (GroupedTernaryClause n)) :
    groupedChunksAuxiliaryCount (groupedGreedyChunks cs)=(groupedGreedyChunks cs).length :=
  grouped_chunks_auxiliary_count _

theorem grouped_greedy_compiler_variable_bound {n : Nat} (cs : List (GroupedTernaryClause n)) :
    n+groupedChunksAuxiliaryCount (groupedGreedyChunks cs)≤n+cs.length := by
  rw [grouped_chunks_auxiliary_count]
  exact grouped_greedy_variable_bound cs

theorem grouped_original_cost_nonnegative {n : Nat} (cs : List (GroupedTernaryClause n))
    (hw : ∀ c∈cs,0≤c.weight) (x : Assignment n) :
    0≤groupedOriginalCost cs x := by
  apply list_sum_nonnegative
  intro v hv
  obtain ⟨c,hc,he⟩ := List.mem_map.mp hv
  subst v
  apply Int.mul_nonneg (hw c hc)
  unfold groupedClauseUnitCost
  split <;> omega

theorem grouped_original_cost_zero_iff {n : Nat} (cs : List (GroupedTernaryClause n))
    (hw : ∀ c∈cs,0<c.weight) (x : Assignment n) :
    groupedOriginalCost cs x=0 ↔ ∀ c∈cs,groupedClauseHolds c x=true := by
  have hn : ∀ v∈cs.map (fun c=>c.weight*groupedClauseUnitCost c x),0≤v := by
    intro v hv
    obtain ⟨c,hc,he⟩ := List.mem_map.mp hv
    subst v
    have := hw c hc
    unfold groupedClauseUnitCost
    split <;> simp <;> omega
  have hz := list_sum_zero_iff _ hn
  constructor
  · intro he c hc
    have he' := hz.mp he _ (List.mem_map.mpr ⟨c,hc,rfl⟩)
    have hw' := hw c hc
    cases hp : groupedClauseHolds c x <;> simp [groupedClauseUnitCost,hp] at he' ⊢ <;> omega
  · intro h
    apply hz.mpr
    intro v hv
    obtain ⟨c,hc,he⟩ := List.mem_map.mp hv
    subst v
    simp [groupedClauseUnitCost,h c hc]

theorem grouped_greedy_sat {n : Nat} (cs : List (GroupedTernaryClause n))
    (hw : ∀ c∈cs,0<c.weight) :
    Encodes
      (fun (x : Assignment n) (s : Assignment (groupedChunksAuxiliaryCount (groupedGreedyChunks cs))) =>
        (groupedGreedyQubo cs).eval (joinAssignment x s))
      (fun x=>∀ c∈cs,groupedClauseHolds c x=true) := by
  have hw' : ∀ c∈cs,0≤c.weight := by intro c hc; have := hw c hc; omega
  have he := grouped_greedy_weighted_maxsat cs hw'
  refine ⟨?_,?_⟩
  · intro x s
    change 0≤(groupedGreedyQubo cs).eval (joinAssignment x s)
    have := grouped_original_cost_nonnegative cs hw' x
    have := he.lower_bound x s
    omega
  · intro x
    constructor
    · rintro ⟨s,hs⟩
      have := grouped_original_cost_nonnegative cs hw' x
      have := he.lower_bound x s
      exact (grouped_original_cost_zero_iff cs hw x).mp (by omega)
    · intro hx
      obtain ⟨s,hs⟩ := he.attained x
      exact ⟨s,by rw [hs,(grouped_original_cost_zero_iff cs hw x).mpr hx]⟩

theorem grouped_greedy_global_minimum_iff {n : Nat} (cs : List (GroupedTernaryClause n))
    (hw : ∀ c∈cs,0≤c.weight) (x : Assignment n)
    (s : Assignment (groupedChunksAuxiliaryCount (groupedGreedyChunks cs))) :
    (∀ y t,(groupedGreedyQubo cs).eval (joinAssignment x s)≤
      (groupedGreedyQubo cs).eval (joinAssignment y t)) ↔
      (groupedGreedyQubo cs).eval (joinAssignment x s)=groupedOriginalCost cs x ∧
      ∀ y,groupedOriginalCost cs x≤groupedOriginalCost cs y :=
  realizes_cost_global_minimum_iff _ _ (grouped_greedy_weighted_maxsat cs hw) x s

theorem grouped_chunk_nimply_witness {n : Nat}
    (chunk : GroupedChunk n) (x : Assignment n) :
    (groupedChunkQubo chunk).eval
      (joinAssignment x (fun _=>x chunk.1.1.1 && !x chunk.1.2.1))=
        groupedChunkCost chunk x := by
  rw [←grouped_extend_shared_join]
  unfold groupedChunkQubo groupedChunkCost
  rw [shared_clause_family_qubo_correct]
  unfold sharedWeightedEnergy sharedWeightedCost
  apply congrArg List.sum
  apply List.map_congr_left
  intro c _
  unfold sharedClauseEnergy sharedClauseCost
  rw [(older_shared_selected_cost c.tag
    (x chunk.1.1.1) (x chunk.1.2.1) (x c.third) false).2]

def groupedChunksWitness {n : Nat} (x : Assignment n) :
    (chunks : List (GroupedChunk n)) → Assignment (groupedChunksAuxiliaryCount chunks)
  | [] => fun _=>false
  | chunk::chunks => joinAssignment
      (fun (_ : Fin 1)=>x chunk.1.1.1 && !x chunk.1.2.1)
      (groupedChunksWitness x chunks)

theorem grouped_chunks_nimply_witness {n : Nat}
    (chunks : List (GroupedChunk n)) (x : Assignment n) :
    (groupedChunksQubo chunks).eval (joinAssignment x (groupedChunksWitness x chunks))=
      groupedChunksCost chunks x := by
  induction chunks with
  | nil => simp [groupedChunksQubo,groupedChunksTerms,termsCompile_correct,termsEval,groupedChunksCost]
  | cons chunk chunks ih =>
    rw [groupedChunksQubo,termsCompile_correct,groupedChunksWitness,
      grouped_chunks_terms_join,grouped_chunk_nimply_witness,grouped_chunks_cost_cons]
    rw [groupedChunksQubo,termsCompile_correct] at ih
    rw [ih]

theorem grouped_greedy_nimply_witness {n : Nat}
    (cs : List (GroupedTernaryClause n)) (x : Assignment n) :
    (groupedGreedyQubo cs).eval
      (joinAssignment x (groupedChunksWitness x (groupedGreedyChunks cs)))=
        groupedOriginalCost cs x := by
  rw [groupedGreedyQubo,grouped_chunks_nimply_witness]
  exact grouped_greedy_chunk_cost_sum cs x

theorem grouped_greedy_nonnegative {n : Nat}
    (cs : List (GroupedTernaryClause n)) (hw : ∀ c∈cs,0≤c.weight)
    (z : Assignment (n+groupedChunksAuxiliaryCount (groupedGreedyChunks cs))) :
    0≤(groupedGreedyQubo cs).eval z := by
  let x : Assignment n := fun i=>z (inputIndex n _ i)
  let s : Assignment (groupedChunksAuxiliaryCount (groupedGreedyChunks cs)) :=
    fun i=>z (auxIndex n _ i)
  have hz : joinAssignment x s=z := join_assignment_split _ _ z
  have hl := (grouped_greedy_weighted_maxsat cs hw).lower_bound x s
  have hn := grouped_original_cost_nonnegative cs hw x
  rw [hz] at hl
  omega

theorem grouped_greedy_full_assignment_global_minimum_iff {n : Nat}
    (cs : List (GroupedTernaryClause n)) (hw : ∀ c∈cs,0≤c.weight)
    (x : Assignment n) (s : Assignment (groupedChunksAuxiliaryCount (groupedGreedyChunks cs))) :
    (∀ z,(groupedGreedyQubo cs).eval (joinAssignment x s)≤(groupedGreedyQubo cs).eval z) ↔
      (groupedGreedyQubo cs).eval (joinAssignment x s)=groupedOriginalCost cs x ∧
      ∀ y,groupedOriginalCost cs x≤groupedOriginalCost cs y := by
  rw [←grouped_greedy_global_minimum_iff cs hw x s]
  constructor
  · intro h y t
    exact h (joinAssignment y t)
  · intro h z
    have hz := join_assignment_split n
      (groupedChunksAuxiliaryCount (groupedGreedyChunks cs)) z
    rw [←hz]
    exact h _ _

end CryptoQUBO
