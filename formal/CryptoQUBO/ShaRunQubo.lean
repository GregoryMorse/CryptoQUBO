module
public import CryptoQUBO.ShaScheduleQubo
public import CryptoQUBO.ShaSourceTables
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Generic pair hiding for the two updated SHA256words,with all family offsets. -/
def shaRunHidePairConstraint {P : Nat} (cs : List (CompiledConstraint (P+64))) : CompiledConstraint P where
  auxiliaryCount := 64+constraintFamilyAuxiliaryCount cs
  qubo := existentialPrimaryQubo P 64 _ (constraintFamilyQubo cs)
  relation := fun x => ∃ r : Assignment 64, ∀ c ∈ cs, c.relation (joinAssignment x r)
  certificate := existential_primary_encodes P 64 _ _ _ (constraint_family_encodes cs)

theorem sha_run_message_value {P : Nat} (x : Assignment P) (words : List (Fin 32 → Fin P))
    (fallback : Fin 32 → Fin P) (index : Nat) (hi : index < words.length) :
    hashFlatWord 32 (fun i => x (words.getD index fallback i)) =
      (shaScheduleWords x words).getD index 0 := by
  simp only [shaScheduleWords,List.getD,List.getElem?_map,List.getElem?_eq_getElem hi,
    Option.map_some,Option.getD_some]

def sha1RunNextState {P : Nat} (state : Fin 5 → Fin 32 → Fin P) (newa : Fin 32 → Fin P) : Fin 5 → Fin 32 → Fin P :=
  (Fin.cases (newa) (Fin.cases (state 0) (Fin.cases (fun i => state 1 (hashRotateBitIndex 32 30 (by decide) i)) (Fin.cases (state 2) (fun _ => state 3)))))

theorem sha1_run_next_state_value {P : Nat} (state : Fin 5 → Fin 32 → Fin P)
    (newa : Fin 32 → Fin P) (x : Assignment P) :
    sha1WireState x (sha1RunNextState state newa) =
      ⟨hashFlatWord 32 (fun i => x (newa i)),(sha1WireState x state).a,(sha1WireState x state).b.rotateLeft 30,(sha1WireState x state).c,(sha1WireState x state).d⟩ := by
  change Sha1Registers.mk (hashFlatWord 32 (fun i => x (newa i))) (hashFlatWord 32 (fun i => x (state 0 i))) (hashFlatWord 32 (fun i => x (state 1 (hashRotateBitIndex 32 30 (by decide) i)))) (hashFlatWord 32 (fun i => x (state 2 i))) (hashFlatWord 32 (fun i => x (state 3 i))) = _
  rw [sha_rotate_left_wires_eval 30 (by decide)]
  rfl

theorem sha1_wire_state_lift {P K : Nat} (state : Fin 5 → Fin 32 → Fin P)
    (x : Assignment P) (r : Assignment K) :
    sha1WireState (joinAssignment x r) (fun j i => inputIndex P K (state j i)) = sha1WireState x state := by
  simp only [sha1WireState,joinAssignment_input]

def sha1RunEndConstraint {P : Nat} (state out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint P :=
  md5RunFamilyConstraint (List.ofFn (fun j : Fin 5 => md5RunWordEquality (state j) (out j)))

theorem sha1_run_end_relation {P : Nat} (state out : Fin 5 → Fin 32 → Fin P) (x : Assignment P) :
    (sha1RunEndConstraint state out).relation x ↔ sha1WireState x out = sha1WireState x state := by
  change (∀ q ∈ List.ofFn (fun j : Fin 5 => md5RunWordEquality (state j) (out j)),q.relation x) ↔ _
  rw [constraint_family_of_fn_relation]
  constructor
  · intro h
    have hw : ∀ j : Fin 5,hashFlatWord 32 (fun i => x (out j i)) = hashFlatWord 32 (fun i => x (state j i)) :=
      fun j => (md5_run_word_equality_relation (state j) (out j) x).mp (h j)
    simp only [sha1WireState]
    rw [hw 0,hw 1,hw 2,hw 3,hw 4]
  · intro h j
    apply (md5_run_word_equality_relation (state j) (out j) x).mpr
    rcases j with ⟨v,hv⟩
    have hc : v = 0 ∨ v = 1 ∨ v = 2 ∨ v = 3 ∨ v = 4 := by omega
    rcases hc with h0|h1|h2|h3|h4
    · subst v
      have hj : (⟨0,hv⟩ : Fin 5) = 0 := by apply Fin.ext; rfl
      rw [hj]
      simpa only [sha1WireState] using congrArg Sha1Registers.a h
    · subst v
      have hj : (⟨1,hv⟩ : Fin 5) = 1 := by apply Fin.ext; rfl
      rw [hj]
      simpa only [sha1WireState] using congrArg Sha1Registers.b h
    · subst v
      have hj : (⟨2,hv⟩ : Fin 5) = 2 := by apply Fin.ext; rfl
      rw [hj]
      simpa only [sha1WireState] using congrArg Sha1Registers.c h
    · subst v
      have hj : (⟨3,hv⟩ : Fin 5) = 3 := by apply Fin.ext; rfl
      rw [hj]
      simpa only [sha1WireState] using congrArg Sha1Registers.d h
    · subst v
      have hj : (⟨4,hv⟩ : Fin 5) = 4 := by apply Fin.ext; rfl
      rw [hj]
      simpa only [sha1WireState] using congrArg Sha1Registers.e h

def sha1RunConstraint (b6 : Bool) (keys : List ShaWord) : (count index : Nat) → {P : Nat} →
    (Fin 5 → Fin 32 → Fin P) → List (Fin 32 → Fin P) → (Fin 5 → Fin 32 → Fin P) → CompiledConstraint P
  | 0,_,_,state,_,out => sha1RunEndConstraint state out
  | n+1,index,P,state,message,out =>
    let lift := fun (w : Fin 32 → Fin P) i => inputIndex P 32 (w i)
    let st := fun j => lift (state j)
    md5RunHideWordConstraint [
      sha1RoundWordConstraint b6 index (keys.getD index 0) st (lift (message.getD index (state 0))) (auxIndex P 32),
      sha1RunConstraint b6 keys n (index+1) (sha1RunNextState st (auxIndex P 32))
        (message.map lift) (fun j => lift (out j))]

theorem sha1_run_constraint_relation (b6 : Bool) (keys : List ShaWord) (count index : Nat) {P : Nat}
    (state : Fin 5 → Fin 32 → Fin P) (message : List (Fin 32 → Fin P))
    (out : Fin 5 → Fin 32 → Fin P) (hbound : index+count ≤ message.length) (x : Assignment P) :
    (sha1RunConstraint b6 keys count index state message out).relation x ↔
      sha1WireState x out = sha1Run sha1FipsStep keys (shaScheduleWords x message) count index (sha1WireState x state) := by
  induction count generalizing P index with
  | zero => exact sha1_run_end_relation state out x
  | succ n ih =>
    let lift := fun (w : Fin 32 → Fin P) i => inputIndex P 32 (w i)
    let st := fun j => lift (state j)
    have hm : index < message.length := by omega
    have hmsg : ∀ r : Assignment 32,shaScheduleWords (joinAssignment x r) (message.map lift) = shaScheduleWords x message := by
      intro r
      simp only [shaScheduleWords,List.map_map,Function.comp_def,lift,joinAssignment_input]
    have htail : ∀ r : Assignment 32,
        (sha1RunConstraint b6 keys n (index+1) (sha1RunNextState st (auxIndex P 32))
          (message.map lift) (fun j => lift (out j))).relation (joinAssignment x r) ↔
        sha1WireState x out = sha1Run sha1FipsStep keys (shaScheduleWords x message) n (index+1) (Sha1Registers.mk (hashFlatWord 32 r) ((sha1WireState x state).a) ((sha1WireState x state).b.rotateLeft 30) ((sha1WireState x state).c) ((sha1WireState x state).d)) := by
      intro r
      have hi := ih (index+1) (sha1RunNextState st (auxIndex P 32)) (message.map lift) (fun j => lift (out j))
        (by simp only [List.length_map];omega) (joinAssignment x r)
      refine hi.trans ?_
      simp only [sha1_run_next_state_value,st,lift,sha1_wire_state_lift,joinAssignment_aux,hmsg]
    have hstep : ∀ r : Assignment 32,
        (sha1RoundWordConstraint b6 index (keys.getD index 0) st (lift (message.getD index (state 0))) (auxIndex P 32)).relation
          (joinAssignment x r) ↔ hashFlatWord 32 r = (sha1FipsStep index (keys.getD index 0) ((shaScheduleWords x message).getD index 0) (sha1WireState x state)).a := by
      intro r
      simp only [sha1RoundWordConstraint,st,lift,joinAssignment_input,joinAssignment_aux,sha1_wire_state_lift]
      rw [sha_run_message_value x message (state 0) index hm]
    change (∃ r : Assignment 32,∀ q ∈ [
      sha1RoundWordConstraint b6 index (keys.getD index 0) st (lift (message.getD index (state 0))) (auxIndex P 32),
      sha1RunConstraint b6 keys n (index+1) (sha1RunNextState st (auxIndex P 32))
        (message.map lift) (fun j => lift (out j))],q.relation (joinAssignment x r)) ↔ _
    simp only [List.forall_mem_cons,hstep,htail]
    simp
    constructor
    · rintro ⟨r,ha,ho⟩
      rw [ha] at ho
      exact ho
    · intro h
      refine ⟨hashWordBits 32 (sha1FipsStep index (keys.getD index 0) ((shaScheduleWords x message).getD index 0) (sha1WireState x state)).a,hash_word_bits_flat_word 32 _,?_⟩
      simpa only [hash_word_bits_flat_word,sha1Run,sha1FipsStep] using h

theorem sha1_run_qubo_encodes (b6 : Bool) (keys : List ShaWord) (count index : Nat) {P : Nat}
    (state : Fin 5 → Fin 32 → Fin P) (message : List (Fin 32 → Fin P))
    (out : Fin 5 → Fin 32 → Fin P) (hbound : index+count ≤ message.length) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (sha1RunConstraint b6 keys count index state message out).auxiliaryCount) =>
        (sha1RunConstraint b6 keys count index state message out).qubo.eval (joinAssignment x s))
      (fun x => sha1WireState x out = sha1Run sha1FipsStep keys (shaScheduleWords x message) count index (sha1WireState x state)) := by
  have he := (sha1RunConstraint b6 keys count index state message out).certificate
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans
    (sha1_run_constraint_relation b6 keys count index state message out hbound x)⟩

/-- Actual complete FIPSkeyed program;the schedule words remain symbolic. -/
def sha1ProgramConstraint {P : Nat} (b6 : Bool) (state : Fin 5 → Fin 32 → Fin P)
    (message : Fin 80 → Fin 32 → Fin P) (out : Fin 5 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha1RunConstraint b6 sha1FipsKeys 80 0 state (List.ofFn message) out).auxiliaryCount
  qubo := (sha1RunConstraint b6 sha1FipsKeys 80 0 state (List.ofFn message) out).qubo
  relation := fun x => sha1WireState x out =
    sha1Run sha1FipsStep sha1FipsKeys (shaScheduleWords x (List.ofFn message)) 80 0 (sha1WireState x state)
  certificate := sha1_run_qubo_encodes b6 sha1FipsKeys 80 0 state (List.ofFn message) out (by simp)

def sha256RunNextState {P : Nat} (state : Fin 8 → Fin 32 → Fin P) (newa newe : Fin 32 → Fin P) : Fin 8 → Fin 32 → Fin P :=
  (Fin.cases (newa) (Fin.cases (state 0) (Fin.cases (state 1) (Fin.cases (state 2) (Fin.cases (newe) (Fin.cases (state 4) (Fin.cases (state 5) (fun _ => state 6))))))))

theorem sha256_run_next_state_value {P : Nat} (state : Fin 8 → Fin 32 → Fin P)
    (newa newe : Fin 32 → Fin P) (x : Assignment P) :
    sha256WireState x (sha256RunNextState state newa newe) =
      ⟨hashFlatWord 32 (fun i => x (newa i)),(sha256WireState x state).a,(sha256WireState x state).b,(sha256WireState x state).c,hashFlatWord 32 (fun i => x (newe i)),(sha256WireState x state).e,(sha256WireState x state).f,(sha256WireState x state).g⟩ := by
  change Sha256Registers.mk (hashFlatWord 32 (fun i => x (newa i))) (hashFlatWord 32 (fun i => x (state 0 i))) (hashFlatWord 32 (fun i => x (state 1 i))) (hashFlatWord 32 (fun i => x (state 2 i))) (hashFlatWord 32 (fun i => x (newe i))) (hashFlatWord 32 (fun i => x (state 4 i))) (hashFlatWord 32 (fun i => x (state 5 i))) (hashFlatWord 32 (fun i => x (state 6 i))) = _
  rfl

theorem sha256_wire_state_lift {P K : Nat} (state : Fin 8 → Fin 32 → Fin P)
    (x : Assignment P) (r : Assignment K) :
    sha256WireState (joinAssignment x r) (fun j i => inputIndex P K (state j i)) = sha256WireState x state := by
  simp only [sha256WireState,joinAssignment_input]

def sha256RunEndConstraint {P : Nat} (state out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P :=
  md5RunFamilyConstraint (List.ofFn (fun j : Fin 8 => md5RunWordEquality (state j) (out j)))

theorem sha256_run_end_relation {P : Nat} (state out : Fin 8 → Fin 32 → Fin P) (x : Assignment P) :
    (sha256RunEndConstraint state out).relation x ↔ sha256WireState x out = sha256WireState x state := by
  change (∀ q ∈ List.ofFn (fun j : Fin 8 => md5RunWordEquality (state j) (out j)),q.relation x) ↔ _
  rw [constraint_family_of_fn_relation]
  constructor
  · intro h
    have hw : ∀ j : Fin 8,hashFlatWord 32 (fun i => x (out j i)) = hashFlatWord 32 (fun i => x (state j i)) :=
      fun j => (md5_run_word_equality_relation (state j) (out j) x).mp (h j)
    simp only [sha256WireState]
    rw [hw 0,hw 1,hw 2,hw 3,hw 4,hw 5,hw 6,hw 7]
  · intro h j
    apply (md5_run_word_equality_relation (state j) (out j) x).mpr
    rcases j with ⟨v,hv⟩
    have hc : v = 0 ∨ v = 1 ∨ v = 2 ∨ v = 3 ∨ v = 4 ∨ v = 5 ∨ v = 6 ∨ v = 7 := by omega
    rcases hc with h0|h1|h2|h3|h4|h5|h6|h7
    · subst v
      have hj : (⟨0,hv⟩ : Fin 8) = 0 := by apply Fin.ext; rfl
      rw [hj]
      simpa only [sha256WireState] using congrArg Sha256Registers.a h
    · subst v
      have hj : (⟨1,hv⟩ : Fin 8) = 1 := by apply Fin.ext; rfl
      rw [hj]
      simpa only [sha256WireState] using congrArg Sha256Registers.b h
    · subst v
      have hj : (⟨2,hv⟩ : Fin 8) = 2 := by apply Fin.ext; rfl
      rw [hj]
      simpa only [sha256WireState] using congrArg Sha256Registers.c h
    · subst v
      have hj : (⟨3,hv⟩ : Fin 8) = 3 := by apply Fin.ext; rfl
      rw [hj]
      simpa only [sha256WireState] using congrArg Sha256Registers.d h
    · subst v
      have hj : (⟨4,hv⟩ : Fin 8) = 4 := by apply Fin.ext; rfl
      rw [hj]
      simpa only [sha256WireState] using congrArg Sha256Registers.e h
    · subst v
      have hj : (⟨5,hv⟩ : Fin 8) = 5 := by apply Fin.ext; rfl
      rw [hj]
      simpa only [sha256WireState] using congrArg Sha256Registers.f h
    · subst v
      have hj : (⟨6,hv⟩ : Fin 8) = 6 := by apply Fin.ext; rfl
      rw [hj]
      simpa only [sha256WireState] using congrArg Sha256Registers.g h
    · subst v
      have hj : (⟨7,hv⟩ : Fin 8) = 7 := by apply Fin.ext; rfl
      rw [hj]
      simpa only [sha256WireState] using congrArg Sha256Registers.h h

def sha256RunConstraint (b6 : Bool) (keys : List ShaWord) : (count index : Nat) → {P : Nat} →
    (Fin 8 → Fin 32 → Fin P) → List (Fin 32 → Fin P) → (Fin 8 → Fin 32 → Fin P) → CompiledConstraint P
  | 0,_,_,state,_,out => sha256RunEndConstraint state out
  | n+1,index,P,state,message,out =>
    let lift := fun (w : Fin 32 → Fin P) i => inputIndex P 64 (w i)
    let st := fun j => lift (state j)
    shaRunHidePairConstraint [
      sha256RoundWordConstraint b6 (keys.getD index 0) st (lift (message.getD index (state 0))) (fun i => auxIndex P 64 (inputIndex 32 32 i)) (fun i => auxIndex P 64 (auxIndex 32 32 i)),
      sha256RunConstraint b6 keys n (index+1) (sha256RunNextState st (fun i => auxIndex P 64 (inputIndex 32 32 i)) (fun i => auxIndex P 64 (auxIndex 32 32 i)))
        (message.map lift) (fun j => lift (out j))]

theorem sha256_run_constraint_relation (b6 : Bool) (keys : List ShaWord) (count index : Nat) {P : Nat}
    (state : Fin 8 → Fin 32 → Fin P) (message : List (Fin 32 → Fin P))
    (out : Fin 8 → Fin 32 → Fin P) (hbound : index+count ≤ message.length) (x : Assignment P) :
    (sha256RunConstraint b6 keys count index state message out).relation x ↔
      sha256WireState x out = sha256Run sha256FipsStep keys (shaScheduleWords x message) count index (sha256WireState x state) := by
  induction count generalizing P index with
  | zero => exact sha256_run_end_relation state out x
  | succ n ih =>
    let lift := fun (w : Fin 32 → Fin P) i => inputIndex P 64 (w i)
    let st := fun j => lift (state j)
    have hm : index < message.length := by omega
    have hmsg : ∀ r : Assignment 64,shaScheduleWords (joinAssignment x r) (message.map lift) = shaScheduleWords x message := by
      intro r
      simp only [shaScheduleWords,List.map_map,Function.comp_def,lift,joinAssignment_input]
    have htail : ∀ r : Assignment 64,
        (sha256RunConstraint b6 keys n (index+1) (sha256RunNextState st (fun i => auxIndex P 64 (inputIndex 32 32 i)) (fun i => auxIndex P 64 (auxIndex 32 32 i)))
          (message.map lift) (fun j => lift (out j))).relation (joinAssignment x r) ↔
        sha256WireState x out = sha256Run sha256FipsStep keys (shaScheduleWords x message) n (index+1) (Sha256Registers.mk (hashFlatWord 32 (fun i => r (inputIndex 32 32 i))) ((sha256WireState x state).a) ((sha256WireState x state).b) ((sha256WireState x state).c) (hashFlatWord 32 (fun i => r (auxIndex 32 32 i))) ((sha256WireState x state).e) ((sha256WireState x state).f) ((sha256WireState x state).g)) := by
      intro r
      have hi := ih (index+1) (sha256RunNextState st (fun i => auxIndex P 64 (inputIndex 32 32 i)) (fun i => auxIndex P 64 (auxIndex 32 32 i))) (message.map lift) (fun j => lift (out j))
        (by simp only [List.length_map];omega) (joinAssignment x r)
      refine hi.trans ?_
      simp only [sha256_run_next_state_value,st,lift,sha256_wire_state_lift,joinAssignment_aux,hmsg]
    have hstep : ∀ r : Assignment 64,
        (sha256RoundWordConstraint b6 (keys.getD index 0) st (lift (message.getD index (state 0))) (fun i => auxIndex P 64 (inputIndex 32 32 i)) (fun i => auxIndex P 64 (auxIndex 32 32 i))).relation
          (joinAssignment x r) ↔ hashFlatWord 32 (fun i => r (inputIndex 32 32 i)) = (sha256FipsStep (keys.getD index 0) ((shaScheduleWords x message).getD index 0) (sha256WireState x state)).a ∧ hashFlatWord 32 (fun i => r (auxIndex 32 32 i)) = (sha256FipsStep (keys.getD index 0) ((shaScheduleWords x message).getD index 0) (sha256WireState x state)).e := by
      intro r
      simp only [sha256RoundWordConstraint,st,lift,joinAssignment_input,joinAssignment_aux,sha256_wire_state_lift]
      rw [sha_run_message_value x message (state 0) index hm]
    change (∃ r : Assignment 64,∀ q ∈ [
      sha256RoundWordConstraint b6 (keys.getD index 0) st (lift (message.getD index (state 0))) (fun i => auxIndex P 64 (inputIndex 32 32 i)) (fun i => auxIndex P 64 (auxIndex 32 32 i)),
      sha256RunConstraint b6 keys n (index+1) (sha256RunNextState st (fun i => auxIndex P 64 (inputIndex 32 32 i)) (fun i => auxIndex P 64 (auxIndex 32 32 i)))
        (message.map lift) (fun j => lift (out j))],q.relation (joinAssignment x r)) ↔ _
    simp only [List.forall_mem_cons,hstep,htail]
    simp
    constructor
    · rintro ⟨r,⟨ha,he⟩,ho⟩
      rw [ha,he] at ho
      exact ho
    · intro h
      refine ⟨joinAssignment (hashWordBits 32 (sha256FipsStep (keys.getD index 0) ((shaScheduleWords x message).getD index 0) (sha256WireState x state)).a) (hashWordBits 32 (sha256FipsStep (keys.getD index 0) ((shaScheduleWords x message).getD index 0) (sha256WireState x state)).e),?_,?_⟩
      · simp only [joinAssignment_input,joinAssignment_aux,hash_word_bits_flat_word]
        exact ⟨rfl,rfl⟩
      · simpa only [joinAssignment_input,joinAssignment_aux,hash_word_bits_flat_word,sha256Run,sha256FipsStep] using h

theorem sha256_run_qubo_encodes (b6 : Bool) (keys : List ShaWord) (count index : Nat) {P : Nat}
    (state : Fin 8 → Fin 32 → Fin P) (message : List (Fin 32 → Fin P))
    (out : Fin 8 → Fin 32 → Fin P) (hbound : index+count ≤ message.length) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (sha256RunConstraint b6 keys count index state message out).auxiliaryCount) =>
        (sha256RunConstraint b6 keys count index state message out).qubo.eval (joinAssignment x s))
      (fun x => sha256WireState x out = sha256Run sha256FipsStep keys (shaScheduleWords x message) count index (sha256WireState x state)) := by
  have he := (sha256RunConstraint b6 keys count index state message out).certificate
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans
    (sha256_run_constraint_relation b6 keys count index state message out hbound x)⟩

/-- Actual complete FIPSkeyed program;the schedule words remain symbolic. -/
def sha256ProgramConstraint {P : Nat} (b6 : Bool) (state : Fin 8 → Fin 32 → Fin P)
    (message : Fin 64 → Fin 32 → Fin P) (out : Fin 8 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (sha256RunConstraint b6 sha256FipsKeys 64 0 state (List.ofFn message) out).auxiliaryCount
  qubo := (sha256RunConstraint b6 sha256FipsKeys 64 0 state (List.ofFn message) out).qubo
  relation := fun x => sha256WireState x out =
    sha256Run sha256FipsStep sha256FipsKeys (shaScheduleWords x (List.ofFn message)) 64 0 (sha256WireState x state)
  certificate := sha256_run_qubo_encodes b6 sha256FipsKeys 64 0 state (List.ofFn message) out (by simp)

end CryptoQUBO
