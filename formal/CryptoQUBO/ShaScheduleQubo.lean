module
public import CryptoQUBO.ShaScheduleStepQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def shaScheduleWords {P : Nat} (x : Assignment P) (words : List (Fin 32 → Fin P)) : List ShaWord :=
  words.map (fun w => hashFlatWord 32 (fun i => x (w i)))

def shaScheduleEndConstraint {P : Nat} (words out : List (Fin 32 → Fin P)) : CompiledConstraint P :=
  md5RunFamilyConstraint (List.zipWith md5RunWordEquality words out)

theorem sha_schedule_end_relation {P : Nat} (words out : List (Fin 32 → Fin P))
    (hlen : out.length = words.length) (x : Assignment P) :
    (shaScheduleEndConstraint words out).relation x ↔ shaScheduleWords x out = shaScheduleWords x words := by
  induction words generalizing out with
  | nil =>
    have h : out = [] := List.eq_nil_of_length_eq_zero hlen
    subst out
    simp [shaScheduleEndConstraint,md5RunFamilyConstraint,shaScheduleWords]
  | cons w ws ih =>
    cases out with
    | nil => simp at hlen
    | cons o os =>
      have ht : os.length = ws.length := by simpa using hlen
      have he := ih os ht
      change (∀ q ∈ md5RunWordEquality w o :: List.zipWith md5RunWordEquality ws os,
        q.relation x) ↔ _
      simp only [List.forall_mem_cons,md5_run_word_equality_relation]
      change (_ ∧ (shaScheduleEndConstraint ws os).relation x) ↔ _
      rw [he]
      simp only [shaScheduleWords,List.map_cons,List.cons.injEq]

def shaScheduleOperand {P : Nat} (words : List (Fin 32 → Fin P))
    (fallback : Fin 32 → Fin P) (k : Nat) : Fin 32 → Fin P :=
  words.getD (words.length-k) fallback

theorem sha_schedule_operand_value {P : Nat} (x : Assignment P)
    (words : List (Fin 32 → Fin P)) (fallback : Fin 32 → Fin P)
    (k : Nat) (hk : 0 < k) (hbound : k ≤ words.length) :
    hashFlatWord 32 (fun i => x (shaScheduleOperand words fallback k i)) =
      (shaScheduleWords x words).getD ((shaScheduleWords x words).length-k) 0 := by
  have hi : words.length-k < words.length := by omega
  simp only [shaScheduleOperand,shaScheduleWords,List.length_map]
  simp only [List.getD,List.getElem?_map,List.getElem?_eq_getElem hi,Option.map_some,Option.getD_some]

def shaScheduleNext (is256 : Bool) : List ShaWord → ShaWord :=
  if is256 then sha256FipsNext else sha1FipsNext

def shaScheduleNextConstraint {P : Nat} (is256 b6 : Bool) (words : List (Fin 32 → Fin P))
    (fallback out : Fin 32 → Fin P) : CompiledConstraint P :=
  if is256 then sha256ScheduleStepConstraint b6
    (shaScheduleOperand words fallback 2) (shaScheduleOperand words fallback 7)
    (shaScheduleOperand words fallback 15) (shaScheduleOperand words fallback 16) out
  else sha1ScheduleStepConstraint
    (shaScheduleOperand words fallback 3) (shaScheduleOperand words fallback 8)
    (shaScheduleOperand words fallback 14) (shaScheduleOperand words fallback 16) out

theorem sha_schedule_next_relation {P : Nat} (is256 b6 : Bool)
    (words : List (Fin 32 → Fin P)) (fallback out : Fin 32 → Fin P)
    (hsize : 16 ≤ words.length) (x : Assignment P) :
    (shaScheduleNextConstraint is256 b6 words fallback out).relation x ↔
      hashFlatWord 32 (fun i => x (out i)) = shaScheduleNext is256 (shaScheduleWords x words) := by
  cases is256 with
  | false =>
    exact sha1_schedule_step_fips (shaScheduleWords x words) _ _ _ _ out x
      (sha_schedule_operand_value x words fallback 3 (by decide) (by omega))
      (sha_schedule_operand_value x words fallback 8 (by decide) (by omega))
      (sha_schedule_operand_value x words fallback 14 (by decide) (by omega))
      (sha_schedule_operand_value x words fallback 16 (by decide) hsize)
  | true =>
    exact sha256_schedule_step_fips b6 (shaScheduleWords x words) _ _ _ _ out x
      (sha_schedule_operand_value x words fallback 2 (by decide) (by omega))
      (sha_schedule_operand_value x words fallback 7 (by decide) (by omega))
      (sha_schedule_operand_value x words fallback 15 (by decide) (by omega))
      (sha_schedule_operand_value x words fallback 16 (by decide) hsize)

/-- Every extension hides one fresh result word together with the step and tail
witnesses. Previous word wires remain shared;outputs may alias arbitrarily. -/
def shaScheduleConstraint (is256 b6 : Bool) : (rounds : Nat) → {P : Nat} →
    List (Fin 32 → Fin P) → (Fin 32 → Fin P) → List (Fin 32 → Fin P) → CompiledConstraint P
  | 0,_,words,_,out => shaScheduleEndConstraint words out
  | n+1,P,words,fallback,out =>
    let lift := fun (w : Fin 32 → Fin P) i => inputIndex P 32 (w i)
    let lifted := words.map lift
    md5RunHideWordConstraint [
      shaScheduleNextConstraint is256 b6 lifted (lift fallback) (auxIndex P 32),
      shaScheduleConstraint is256 b6 n (lifted++[auxIndex P 32]) (lift fallback) (out.map lift)]

theorem sha_schedule_words_lift {P : Nat} (x : Assignment P) (r : Assignment 32)
    (words : List (Fin 32 → Fin P)) :
    shaScheduleWords (joinAssignment x r)
      (words.map (fun w i => inputIndex P 32 (w i))) = shaScheduleWords x words := by
  simp only [shaScheduleWords,List.map_map,Function.comp_def,joinAssignment_input]

theorem sha_schedule_constraint_relation (is256 b6 : Bool) (rounds : Nat) {P : Nat}
    (words : List (Fin 32 → Fin P)) (fallback : Fin 32 → Fin P)
    (out : List (Fin 32 → Fin P)) (hsize : 16 ≤ words.length)
    (hlen : out.length = words.length+rounds) (x : Assignment P) :
    (shaScheduleConstraint is256 b6 rounds words fallback out).relation x ↔
      shaScheduleWords x out = shaScheduleExtend (shaScheduleNext is256) rounds (shaScheduleWords x words) := by
  induction rounds generalizing P with
  | zero => exact sha_schedule_end_relation words out (by simpa using hlen) x
  | succ n ih =>
    let lift := fun (w : Fin 32 → Fin P) i => inputIndex P 32 (w i)
    let lifted := words.map lift
    have hl : lifted.length = words.length := List.length_map _
    have hs : 16 ≤ lifted.length := by omega
    have ht : (out.map lift).length = (lifted++[auxIndex P 32]).length+n := by
      simp only [List.length_map,List.length_append,List.length_cons,List.length_nil]
      omega
    have htail : ∀ r : Assignment 32,
        (shaScheduleConstraint is256 b6 n (lifted++[auxIndex P 32]) (lift fallback) (out.map lift)).relation
          (joinAssignment x r) ↔
        shaScheduleWords x out = shaScheduleExtend (shaScheduleNext is256) n
          (shaScheduleWords x words++[hashFlatWord 32 r]) := by
      intro r
      have hi := ih (lifted++[auxIndex P 32]) (lift fallback) (out.map lift)
        (by simp only [List.length_append,List.length_cons,List.length_nil];omega) ht (joinAssignment x r)
      refine hi.trans ?_
      simp only [shaScheduleWords,List.map_append,List.map_cons,List.map_nil,
        lifted,lift,List.map_map,Function.comp_def,joinAssignment_input,joinAssignment_aux]
    have hstep : ∀ r : Assignment 32,
        (shaScheduleNextConstraint is256 b6 lifted (lift fallback) (auxIndex P 32)).relation
          (joinAssignment x r) ↔
        hashFlatWord 32 r = shaScheduleNext is256 (shaScheduleWords x words) := by
      intro r
      have he := sha_schedule_next_relation is256 b6 lifted (lift fallback) (auxIndex P 32) hs (joinAssignment x r)
      refine he.trans ?_
      simp only [shaScheduleWords,lifted,lift,List.map_map,Function.comp_def,joinAssignment_input,joinAssignment_aux]
    change (∃ r : Assignment 32, ∀ q ∈
      [shaScheduleNextConstraint is256 b6 lifted (lift fallback) (auxIndex P 32),
       shaScheduleConstraint is256 b6 n (lifted++[auxIndex P 32]) (lift fallback) (out.map lift)],
      q.relation (joinAssignment x r)) ↔ _
    simp only [List.forall_mem_cons,hstep,htail]
    simp
    constructor
    · rintro ⟨r,hr,ho⟩
      rw [hr] at ho
      exact ho
    · intro h
      refine ⟨hashWordBits 32 (shaScheduleNext is256 (shaScheduleWords x words)),
        hash_word_bits_flat_word 32 _,?_⟩
      simpa only [hash_word_bits_flat_word,shaScheduleExtend] using h

theorem sha_schedule_qubo_encodes (is256 b6 : Bool) (rounds : Nat) {P : Nat}
    (words : List (Fin 32 → Fin P)) (fallback : Fin 32 → Fin P)
    (out : List (Fin 32 → Fin P)) (hsize : 16 ≤ words.length)
    (hlen : out.length = words.length+rounds) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (shaScheduleConstraint is256 b6 rounds words fallback out).auxiliaryCount) =>
        (shaScheduleConstraint is256 b6 rounds words fallback out).qubo.eval (joinAssignment x s))
      (fun x => shaScheduleWords x out =
        shaScheduleExtend (shaScheduleNext is256) rounds (shaScheduleWords x words)) := by
  have he := (shaScheduleConstraint is256 b6 rounds words fallback out).certificate
  exact ⟨he.nonnegative,fun x => (he.zero_iff x).trans
    (sha_schedule_constraint_relation is256 b6 rounds words fallback out hsize hlen x)⟩

theorem sha1_schedule_qubo_encodes {P : Nat} (block : Fin 16 → Fin 32 → Fin P)
    (out : Fin 80 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (shaScheduleConstraint false false 64 (List.ofFn block) (block 0) (List.ofFn out)).auxiliaryCount) =>
        (shaScheduleConstraint false false 64 (List.ofFn block) (block 0) (List.ofFn out)).qubo.eval (joinAssignment x s))
      (fun x => shaScheduleWords x (List.ofFn out) = sha1FipsSchedule (md5RunMessage x block)) := by
  have he := sha_schedule_qubo_encodes false false 64 (List.ofFn block) (block 0) (List.ofFn out)
    (by simp) (by simp)
  refine ⟨he.nonnegative,fun x => (he.zero_iff x).trans ?_⟩
  simp only [sha1FipsSchedule,shaScheduleNext,Bool.false_eq_true,↓reduceIte,
    shaScheduleWords,List.map_ofFn]
  rfl

theorem sha256_schedule_qubo_encodes {P : Nat} (b6 : Bool) (block : Fin 16 → Fin 32 → Fin P)
    (out : Fin 64 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (shaScheduleConstraint true b6 48 (List.ofFn block) (block 0) (List.ofFn out)).auxiliaryCount) =>
        (shaScheduleConstraint true b6 48 (List.ofFn block) (block 0) (List.ofFn out)).qubo.eval (joinAssignment x s))
      (fun x => shaScheduleWords x (List.ofFn out) = sha256FipsSchedule (md5RunMessage x block)) := by
  have he := sha_schedule_qubo_encodes true b6 48 (List.ofFn block) (block 0) (List.ofFn out)
    (by simp) (by simp)
  refine ⟨he.nonnegative,fun x => (he.zero_iff x).trans ?_⟩
  simp only [sha256FipsSchedule,shaScheduleNext,↓reduceIte,
    shaScheduleWords,List.map_ofFn]
  rfl

def sha1ScheduleCompiledConstraint {P : Nat} (block : Fin 16 → Fin 32 → Fin P)
    (out : Fin 80 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (shaScheduleConstraint false false 64 (List.ofFn block) (block 0) (List.ofFn out)).auxiliaryCount
  qubo := (shaScheduleConstraint false false 64 (List.ofFn block) (block 0) (List.ofFn out)).qubo
  relation := fun x => shaScheduleWords x (List.ofFn out) = sha1FipsSchedule (md5RunMessage x block)
  certificate := sha1_schedule_qubo_encodes block out

def sha256ScheduleCompiledConstraint {P : Nat} (b6 : Bool) (block : Fin 16 → Fin 32 → Fin P)
    (out : Fin 64 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (shaScheduleConstraint true b6 48 (List.ofFn block) (block 0) (List.ofFn out)).auxiliaryCount
  qubo := (shaScheduleConstraint true b6 48 (List.ofFn block) (block 0) (List.ofFn out)).qubo
  relation := fun x => shaScheduleWords x (List.ofFn out) = sha256FipsSchedule (md5RunMessage x block)
  certificate := sha256_schedule_qubo_encodes b6 block out

end CryptoQUBO
