module
public import CryptoQUBO.AesKeyWordInstances
public import CryptoQUBO.AesSourceKeyGroups
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def aesKeyTraceIndex (size : AesKeySize) (word : Nat)
    (hw : word<aesExpandedWordCount size) (bit : Fin 32) :
    Fin (aesExpandedWordCount size*32) :=
  ⟨word*32+bit.val,by have hb := bit.isLt; omega⟩

def aesKeyTraceWord (size : AesKeySize) (v : Assignment (aesExpandedWordCount size*32))
    (word : Nat) : Assignment 32 :=
  if hw : word<aesExpandedWordCount size then fun bit => v (aesKeyTraceIndex size word hw bit)
  else fun _ => false

theorem aes_key_trace_word_at (size : AesKeySize)
    (v : Assignment (aesExpandedWordCount size*32)) (word : Nat)
    (hw : word<aesExpandedWordCount size) (bit : Fin 32) :
    aesKeyTraceWord size v word bit=v (aesKeyTraceIndex size word hw bit) := by
  simp only [aesKeyTraceWord,dite_eq_left hw]

def aesKeyScheduleWordWires (size : AesKeySize) (entry : AesSourceKeyGroupEntry size) :
    Fin 96 → Fin (aesExpandedWordCount size*32) :=
  fun bit =>
    if hb : bit.val<32 then
      aesKeyTraceIndex size (aesSourceKeyGroupIndex size entry-1)
        (by have h := aes_source_key_group_index_bounds size entry; omega) ⟨bit.val,hb⟩
    else if hc : bit.val<64 then
      aesKeyTraceIndex size (aesSourceKeyGroupIndex size entry-aesKeyWords size)
        (by have h := aes_source_key_group_index_bounds size entry; omega)
        ⟨bit.val-32,by omega⟩
    else aesKeyTraceIndex size (aesSourceKeyGroupIndex size entry)
      (aes_source_key_group_index_bounds size entry).2
      ⟨bit.val-64,by have h := bit.isLt; omega⟩

theorem aes_key_schedule_word_wires_assignment (size : AesKeySize)
    (entry : AesSourceKeyGroupEntry size) (v : Assignment (aesExpandedWordCount size*32)) :
    (fun bit => v (aesKeyScheduleWordWires size entry bit)) =
      joinAssignment
        (joinAssignment (aesKeyTraceWord size v (aesSourceKeyGroupIndex size entry-1))
          (aesKeyTraceWord size v (aesSourceKeyGroupIndex size entry-aesKeyWords size)))
        (aesKeyTraceWord size v (aesSourceKeyGroupIndex size entry)) := by
  have h := aes_source_key_group_index_bounds size entry
  have hp : aesSourceKeyGroupIndex size entry-1<aesExpandedWordCount size := by omega
  have hb : aesSourceKeyGroupIndex size entry-aesKeyWords size<aesExpandedWordCount size := by omega
  funext bit
  by_cases h32 : bit.val<32
  · have h64 : bit.val<64 := by omega
    simp only [aesKeyScheduleWordWires,dite_eq_left h32,joinAssignment,dite_eq_left h64,
      aesKeyTraceWord,dite_eq_left hp]
  · by_cases h64 : bit.val<64
    · simp only [aesKeyScheduleWordWires,dite_eq_right h32,dite_eq_left h64,
        joinAssignment,aesKeyTraceWord,dite_eq_left hb]
    · simp only [aesKeyScheduleWordWires,dite_eq_right h32,dite_eq_right h64,
        joinAssignment,aesKeyTraceWord,dite_eq_left h.2]

def aesKeyScheduleWordConstraint {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (entry : AesSourceKeyGroupEntry size) :
    CompiledConstraint (aesExpandedWordCount size*32) :=
  pullbackCompiledConstraint (aesKeyScheduleWordWires size entry)
    (aesKeyGeneratedWordConstraint q he size (aesSourceKeyGroupIndex size entry))

theorem aes_key_schedule_word_constraint_relation {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (entry : AesSourceKeyGroupEntry size)
    (v : Assignment (aesExpandedWordCount size*32)) :
    (aesKeyScheduleWordConstraint q he size entry).relation v ↔
      aesKeyTraceWord size v (aesSourceKeyGroupIndex size entry)=
        aesSourceWordXor
          (aesKeyTraceWord size v (aesSourceKeyGroupIndex size entry-aesKeyWords size))
          (aesSourceKeyExpansionTemp size (aesSourceKeyGroupIndex size entry)
            (aesKeyTraceWord size v (aesSourceKeyGroupIndex size entry-1))) := by
  change (aesKeyGeneratedWordConstraint q he size (aesSourceKeyGroupIndex size entry)).relation
    (fun bit => v (aesKeyScheduleWordWires size entry bit)) ↔ _
  rw [aes_key_schedule_word_wires_assignment,aes_key_generated_word_constraint_join]

def aesKeyScheduleConstraints {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) : List (CompiledConstraint (aesExpandedWordCount size*32)) :=
  (aesSourceKeyGroupedProgram size).map (aesKeyScheduleWordConstraint q he size)

def AesKeyTraceRecurrence (size : AesKeySize)
    (v : Assignment (aesExpandedWordCount size*32)) : Prop :=
  ∀ i, aesKeyWords size≤i → i<aesExpandedWordCount size →
    aesKeyTraceWord size v i=aesSourceWordXor
      (aesKeyTraceWord size v (i-aesKeyWords size))
      (aesSourceKeyExpansionTemp size i (aesKeyTraceWord size v (i-1)))

theorem aes_key_schedule_constraints_relation {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) (v : Assignment (aesExpandedWordCount size*32)) :
    (∀ c ∈ aesKeyScheduleConstraints q he size, c.relation v) ↔ AesKeyTraceRecurrence size v := by
  rw [aesKeyScheduleConstraints,List.forall_mem_map]
  simp only [aes_key_schedule_word_constraint_relation]
  change (∀ entry ∈ aesSourceKeyGroupedProgram size,
    (fun i => aesKeyTraceWord size v i=aesSourceWordXor
      (aesKeyTraceWord size v (i-aesKeyWords size))
      (aesSourceKeyExpansionTemp size i (aesKeyTraceWord size v (i-1))))
      (aesSourceKeyGroupIndex size entry)) ↔ _
  have hm := List.forall_mem_map
    (f:=aesSourceKeyGroupIndex size)
    (l:=aesSourceKeyGroupedProgram size)
    (P:=fun i => aesKeyTraceWord size v i=aesSourceWordXor
      (aesKeyTraceWord size v (i-aesKeyWords size))
      (aesSourceKeyExpansionTemp size i (aesKeyTraceWord size v (i-1))))
  rw [←hm,aes_source_key_grouped_program_indices]
  simp only [List.mem_range'_1]
  have hk := aes_key_words_lt_expanded size
  have hn : aesKeyWords size+(aesExpandedWordCount size-aesKeyWords size)=
      aesExpandedWordCount size := by omega
  rw [hn]
  exact ⟨fun h i h0 h1 => h i ⟨h0,h1⟩,fun h i hi => h i hi.1 hi.2⟩

def aesKeyScheduleQubo {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) :
    Quadratic (aesExpandedWordCount size*32+
      constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints q he size)) :=
  constraintFamilyQubo (aesKeyScheduleConstraints q he size)

theorem aes_key_schedule_qubo_encodes_recurrence {a : Nat} (q : Quadratic (16+a))
    (he : Encodes
      (fun (ab : AesByte × AesByte) (s : Assignment a) => q.eval
        (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2=aesReferenceSbox ab.1))
    (size : AesKeySize) :
    Encodes
      (fun (v : Assignment (aesExpandedWordCount size*32))
        (s : Assignment (constraintFamilyAuxiliaryCount (aesKeyScheduleConstraints q he size))) =>
        (aesKeyScheduleQubo q he size).eval (joinAssignment v s))
      (AesKeyTraceRecurrence size) := by
  have hf := constraint_family_encodes (aesKeyScheduleConstraints q he size)
  exact ⟨hf.nonnegative,fun v => (hf.zero_iff v).trans
    (aes_key_schedule_constraints_relation q he size v)⟩

end CryptoQUBO
