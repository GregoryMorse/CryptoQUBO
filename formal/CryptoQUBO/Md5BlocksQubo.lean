module
public import CryptoQUBO.Md5CompressQubo
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

/-- Existentially hide a complete fresh chaining state, together with disjoint
local witnesses of the composed constraints. -/
def md5BlocksHideState {P : Nat} (cs : List (CompiledConstraint (P+128))) : CompiledConstraint P where
  auxiliaryCount := 128 + constraintFamilyAuxiliaryCount cs
  qubo := existentialPrimaryQubo P 128 _ (constraintFamilyQubo cs)
  relation := fun x => ∃ r : Assignment 128, ∀ c ∈ cs, c.relation (joinAssignment x r)
  certificate := existential_primary_encodes P 128 _ _ _ (constraint_family_encodes cs)

/-- Actual finite block-chain QUBO. Every step allocates a fresh128-bit state;
message blocks may share arbitrary primary wires with each other and the ports. -/
def md5BlocksConstraint (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P))
    (input out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint P :=
  match blocks with
  | [] => md5RunEndConstraint (input 0) (input 1) (input 2) (input 3)
      (out 0) (out 1) (out 2) (out 3)
  | block :: tail =>
    let lift := inputIndex P 128
    let fresh := fun j i => auxIndex P 128 (md5FourWordIndex j i)
    let step := md5CompressConstraint b6 (fun j i => lift (input j i))
      (fun j i => lift (block j i)) fresh
    let rest := md5BlocksConstraint b6
      (tail.map (fun msg j i => lift (msg j i))) fresh (fun j i => lift (out j i))
    md5BlocksHideState [step, rest]
termination_by blocks.length
 decreasing_by simp_wf

private theorem composeStateWitness {Wire State : Type} (decode : Wire → State)
    (first out : State) (finish : State → State)
    (left right : Wire → Prop) (available : ∃ w, decode w = first)
    (leftSpec : ∀ w, left w ↔ decode w = first)
    (rightSpec : ∀ w, right w ↔ out = finish (decode w)) :
    (∃ w, left w ∧ right w) ↔ out = finish first := by
  constructor
  · rintro ⟨w, hl, hr⟩
    exact ((rightSpec w).mp hr).trans (congrArg finish ((leftSpec w).mp hl))
  · intro h
    obtain ⟨w, hw⟩ := available
    exact ⟨w, (leftSpec w).mpr hw,
      (rightSpec w).mpr (h.trans (congrArg finish hw.symm))⟩

private theorem hidePair {P : Nat} (head rest : CompiledConstraint (P+128))
    (x : Assignment P) :
    (md5BlocksHideState [head, rest]).relation x ↔
      ∃ r : Assignment 128, head.relation (joinAssignment x r) ∧
        rest.relation (joinAssignment x r) := by
  simp only [md5BlocksHideState, List.forall_mem_cons]
  constructor
  · rintro ⟨r, hh, hr, _⟩
    exact ⟨r, hh, hr⟩
  · rintro ⟨r, hh, hr⟩
    exact ⟨r, hh, hr, List.forall_mem_nil _⟩

private abbrev readState {P : Nat} (x : Assignment P) (ports : Fin 4 → Fin 32 → Fin P) :=
  md5RunRegisters x (ports 0) (ports 1) (ports 2) (ports 3)

private abbrev readWitnessState (r : Assignment 128) : Md5Registers :=
  readState r md5FourWordIndex

private theorem witnessStateSurjective (state : Md5Registers) :
    ∃ r : Assignment 128, readWitnessState r = state := by
  let words : Fin 4 → Md5Word := Fin.cases state.a
    (Fin.cases state.b (Fin.cases state.c (fun _ => state.d)))
  refine ⟨md5FourWordBits words, ?_⟩
  simp only [readWitnessState, md5RunRegisters, md5_four_word_bits_word]
  rfl

private theorem liftMessage {P : Nat} (x : Assignment P) (r : Assignment 128)
    (msg : Fin 16 → Fin 32 → Fin P) :
    md5RunMessage (joinAssignment x r) (fun j i => inputIndex P 128 (msg j i)) =
      md5RunMessage x msg := by
  funext j
  simp only [md5RunMessage, joinAssignment_input]

private theorem liftMessages {P : Nat} (x : Assignment P) (r : Assignment 128)
    (tail : List (Fin 16 → Fin 32 → Fin P)) :
    (tail.map (fun msg j i => inputIndex P 128 (msg j i))).map
      (md5RunMessage (joinAssignment x r)) = tail.map (md5RunMessage x) := by
  simp only [List.map_map, Function.comp_def, liftMessage]

private theorem compressView (b6 : Bool) {P : Nat} (x : Assignment P)
    (input : Fin 4 → Fin 32 → Fin P) (block : Fin 16 → Fin 32 → Fin P) (r : Assignment 128) :
    (md5CompressConstraint b6 (fun j i => inputIndex P 128 (input j i))
      (fun j i => inputIndex P 128 (block j i))
      (fun j i => auxIndex P 128 (md5FourWordIndex j i))).relation (joinAssignment x r) ↔
        readWitnessState r = md5RFCCompress (readState x input) (md5RunMessage x block) := by
  have msg : md5RunMessage (joinAssignment x r) (fun j i => inputIndex P 128 (block j i)) =
      md5RunMessage x block := by
    funext j
    simp only [md5RunMessage, joinAssignment_input]
  change readState (joinAssignment x r) (fun j i => auxIndex P 128 (md5FourWordIndex j i)) =
      md5RFCCompress (readState (joinAssignment x r) (fun j i => inputIndex P 128 (input j i)))
        (md5RunMessage (joinAssignment x r) (fun j i => inputIndex P 128 (block j i))) ↔ _
  simp only [md5RunRegisters, joinAssignment_input, joinAssignment_aux, msg, readWitnessState]

private theorem tailView {P : Nat} (x : Assignment P) (out : Fin 4 → Fin 32 → Fin P)
    (tail : List (Fin 16 → Fin 32 → Fin P)) (r : Assignment 128) :
    (readState (joinAssignment x r) (fun j i => inputIndex P 128 (out j i)) =
      ((tail.map (fun msg j i => inputIndex P 128 (msg j i))).map
        (md5RunMessage (joinAssignment x r))).foldl md5RFCCompress
          (readState (joinAssignment x r) (fun j i => auxIndex P 128 (md5FourWordIndex j i)))) ↔
      readState x out = (tail.map (md5RunMessage x)).foldl md5RFCCompress (readWitnessState r) := by
  simp only [liftMessages, md5RunRegisters, joinAssignment_input,
    joinAssignment_aux, readWitnessState]

private theorem liftedBlockInduction {Block : Nat → Type}
    (lift : (p : Nat) → Block p → Block (p + 128))
    (claim : (p : Nat) → List (Block p) → Prop)
    (nilCase : ∀ p, claim p [])
    (consCase : ∀ p (block : Block p) (tail : List (Block p)),
      claim (p + 128) (tail.map (lift p)) → claim p (block :: tail))
    (p : Nat) (blocks : List (Block p)) : claim p blocks := by
  generalize hlen : blocks.length = count
  induction count generalizing p blocks with
  | zero =>
    have he := List.eq_nil_of_length_eq_zero hlen
    subst blocks
    exact nilCase p
  | succ count ih =>
    cases blocks with
    | nil => simp at hlen
    | cons block tail =>
      apply consCase p block tail
      exact ih (p + 128) (tail.map (lift p)) (by
        simpa only [List.length_map] using Nat.succ.inj hlen)

private def chainClaim (b6 : Bool) (p : Nat) (blocks : List (Fin 16 → Fin 32 → Fin p)) : Prop :=
  ∀ (input out : Fin 4 → Fin 32 → Fin p) (x : Assignment p),
    (md5BlocksConstraint b6 blocks input out).relation x ↔
      readState x out = (blocks.map (md5RunMessage x)).foldl md5RFCCompress (readState x input)

private theorem chainNil (b6 : Bool) (p : Nat) : chainClaim b6 p [] := by
  intro input out x
  rw [md5BlocksConstraint]
  exact md5_run_end_relation (input 0) (input 1) (input 2) (input 3)
    (out 0) (out 1) (out 2) (out 3) x

private theorem chainCons (b6 : Bool) {P : Nat} (block : Fin 16 → Fin 32 → Fin P)
    (tail : List (Fin 16 → Fin 32 → Fin P))
    (ih : chainClaim b6 (P+128) (tail.map (fun msg j i => inputIndex P 128 (msg j i)))) :
    chainClaim b6 P (block :: tail) := by
  intro input out x
  let liftInput := fun j i => inputIndex P 128 (input j i)
  let liftBlock := fun j i => inputIndex P 128 (block j i)
  let liftOut := fun j i => inputIndex P 128 (out j i)
  let fresh := fun j i => auxIndex P 128 (md5FourWordIndex j i)
  let head := md5CompressConstraint b6 liftInput liftBlock fresh
  let rest := md5BlocksConstraint b6 (tail.map (fun msg j i => inputIndex P 128 (msg j i))) fresh liftOut
  let first := md5RFCCompress (readState x input) (md5RunMessage x block)
  let finish := (tail.map (md5RunMessage x)).foldl md5RFCCompress
  have hleft (r : Assignment 128) : head.relation (joinAssignment x r) ↔ readWitnessState r = first :=
    compressView b6 x input block r
  have hright (r : Assignment 128) : rest.relation (joinAssignment x r) ↔
      readState x out = finish (readWitnessState r) :=
    (ih fresh liftOut (joinAssignment x r)).trans (tailView x out tail r)
  have hproject : (md5BlocksConstraint b6 (block :: tail) input out).relation x ↔
      (md5BlocksHideState [head, rest]).relation x :=
    by rw [md5BlocksConstraint]
  change (md5BlocksConstraint b6 (block :: tail) input out).relation x ↔
    readState x out = ((block :: tail).map (md5RunMessage x)).foldl md5RFCCompress (readState x input)
  rw [List.map_cons, List.foldl_cons]
  exact hproject.trans ((hidePair head rest x).trans
    (composeStateWitness readWitnessState first (readState x out) finish
      (fun r => head.relation (joinAssignment x r)) (fun r => rest.relation (joinAssignment x r))
      (witnessStateSurjective first) hleft hright))

/-- Every internal state/local/carry witness is constructed jointly. The statement
covers every finite block list,initial state,output alias pattern and both layouts. -/
theorem md5_blocks_constraint_relation (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P))
    (input out : Fin 4 → Fin 32 → Fin P) (x : Assignment P) :
    (md5BlocksConstraint b6 blocks input out).relation x ↔
      md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
        (blocks.map (md5RunMessage x)).foldl md5RFCCompress
          (md5RunRegisters x (input 0) (input 1) (input 2) (input 3)) :=
  liftedBlockInduction (fun p msg j i => inputIndex p 128 (msg j i))
    (chainClaim b6) (chainNil b6) (fun _ => chainCons b6) P blocks input out x

/-- The actual block-chain polynomial has exactly the independent fold zero-set,
including the empty chain and all constructed internal witnesses. -/
theorem md5_blocks_qubo_encodes (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P))
    (input out : Fin 4 → Fin 32 → Fin P) :
    Encodes (fun (x : Assignment P)
      (s : Assignment (md5BlocksConstraint b6 blocks input out).auxiliaryCount) =>
        (md5BlocksConstraint b6 blocks input out).qubo.eval (joinAssignment x s))
      (fun x => md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
        (blocks.map (md5RunMessage x)).foldl md5RFCCompress
          (md5RunRegisters x (input 0) (input 1) (input 2) (input 3))) := by
  have he := (md5BlocksConstraint b6 blocks input out).certificate
  exact ⟨he.nonnegative, fun x => (he.zero_iff x).trans
    (md5_blocks_constraint_relation b6 blocks input out x)⟩

def md5BlockChainConstraint (b6 : Bool) {P : Nat}
    (blocks : List (Fin 16 → Fin 32 → Fin P))
    (input out : Fin 4 → Fin 32 → Fin P) : CompiledConstraint P where
  auxiliaryCount := (md5BlocksConstraint b6 blocks input out).auxiliaryCount
  qubo := (md5BlocksConstraint b6 blocks input out).qubo
  relation := fun x => md5RunRegisters x (out 0) (out 1) (out 2) (out 3) =
    (blocks.map (md5RunMessage x)).foldl md5RFCCompress
      (md5RunRegisters x (input 0) (input 1) (input 2) (input 3))
  certificate := md5_blocks_qubo_encodes b6 blocks input out

end CryptoQUBO
