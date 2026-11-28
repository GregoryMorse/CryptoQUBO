module
public import CryptoQUBO.AesMixColumnsDataNormalization
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
namespace CryptoQUBO

theorem aes_affine_typed_integer_excluded (value : Int) :
    ¬ AesAffineTypedFormula (.integer value) := by
  intro typed
  cases typed <;> simp [aesAffineValueSequence] at *

/-- Formula children cannot be mistaken for an identity-atomic DATA container:
the first field of such a container would be the invalid formula integer18. -/
theorem aes_affine_typed_inputs_ordinary (inputs : List AesAffinePythonValue)
    (typed : ∀ child ∈ inputs, AesAffineTypedFormula child) :
    aesAffinePythonQuboShape inputs = false := by
  cases inputs with
  | nil => rfl
  | cons first rest =>
    cases first <;> try rfl
    rename_i value
    exact False.elim (aes_affine_typed_integer_excluded value (typed (.integer value) (by simp)))

theorem aes_affine_formula_variable_normal (root : AesAffinePythonValue) (name : String)
    (sequence : aesAffineValueSequence root = some [.text name]) :
    aesAffineKeyNormal root = .tuple [.text name] := by
  rw [aes_affine_data_sequence_normal root _ sequence (by rfl)]
  simp [aesAffineKeyNormal]

theorem aes_affine_formula_negation_normal (root child : AesAffinePythonValue)
    (sequence : aesAffineValueSequence root = some [.integer 0,child]) :
    aesAffineKeyNormal root = .tuple [.integer 0,aesAffineKeyNormal child] := by
  rw [aes_affine_data_sequence_normal root _ sequence (by rfl)]
  simp only [List.map_cons,List.map_nil,aes_affine_data_integer_normal]

theorem aes_affine_formula_binary_normal (root left right : AesAffinePythonValue) (tag : Nat)
    (sequence : aesAffineValueSequence root = some [left,.integer (Int.ofNat tag),right]) :
    aesAffineKeyNormal root = .tuple
      [aesAffineKeyNormal left,.integer (Int.ofNat tag),aesAffineKeyNormal right] := by
  rw [aes_affine_data_sequence_normal root _ sequence (by cases left <;> rfl)]
  simp only [List.map_cons,List.map_nil,aes_affine_data_integer_normal]

/-- Structural key observation, retaining actual raw tag18 lists. This is a
syntax lemma, not an assumption of atom-value agreement or injective raw keys. -/
theorem aes_affine_formula_marker_normal_cases (root specification args : AesAffinePythonValue)
    (tag selected : Nat)
    (sequence : aesAffineValueSequence root = some
      [.integer (Int.ofNat tag),.integer (Int.ofNat selected),specification,args]) :
    aesAffineKeyNormal root = .tuple [.integer (Int.ofNat tag),.integer (Int.ofNat selected),
      aesAffineKeyNormal specification,aesAffineKeyNormal args] ∨
      ∃ identity, root = .list identity
        [.integer (Int.ofNat tag),.integer (Int.ofNat selected),specification,args] ∧
        aesAffineKeyNormal root = root := by
  cases root <;> simp [aesAffineValueSequence] at sequence
  · subst sequence
    left
    simp only [aes_affine_key_normal_tuple,List.map_cons,List.map_nil,aes_affine_data_integer_normal]
    rfl
  · subst sequence
    rename_i identity
    by_cases atomic : tag = 18
    · right
      exact ⟨identity,rfl,by simp [aesAffineKeyNormal,aesAffinePythonQuboShape,atomic]⟩
    · left
      have ordinary : aesAffinePythonQuboShape
          [.integer (Int.ofNat tag),.integer (Int.ofNat selected),specification,args] = false := by
        simp only [aesAffinePythonQuboShape,decide_eq_false_iff_not]
        intro equal
        exact atomic (Int.ofNat.inj equal)
      rw [aes_affine_data_sequence_normal _ _ rfl ordinary]
      simp only [List.map_cons,List.map_nil,aes_affine_data_integer_normal]

theorem aes_affine_formula_inputs_normal (args : AesAffinePythonValue)
    (inputs : List AesAffinePythonValue) (sequence : aesAffineValueSequence args = some inputs)
    (typed : ∀ child ∈ inputs, AesAffineTypedFormula child) :
    aesAffineKeyNormal args = .tuple (inputs.map aesAffineKeyNormal) := by
  exact aes_affine_data_sequence_normal args inputs sequence (aes_affine_typed_inputs_ordinary inputs typed)

/-- Internal induction composition, with equality of actual child evaluations
derived at the preceding fuel. This hypothesis is discharged by the main fuel
induction and never required from a caller as an atom-value certificate. -/
theorem aes_affine_formula_children_evaluate (assignment : String → Bool) (fuel : Nat)
    (congruent : ∀ first second, AesAffineTypedFormula first → AesAffineTypedFormula second →
      aesAffineKeyNormal first = aesAffineKeyNormal second →
      aesAffineWffValueFuel assignment fuel first = aesAffineWffValueFuel assignment fuel second)
    (first second : List AesAffinePythonValue)
    (left : ∀ child ∈ first, AesAffineTypedFormula child)
    (right : ∀ child ∈ second, AesAffineTypedFormula child)
    (same : first.map aesAffineKeyNormal = second.map aesAffineKeyNormal) :
    first.mapM (aesAffineWffValueFuel assignment fuel) =
      second.mapM (aesAffineWffValueFuel assignment fuel) := by
  induction first generalizing second with
  | nil => cases second <;> simp_all
  | cons child rest ih =>
    cases second with
    | nil => simp at same
    | cons other tail =>
      simp only [List.map_cons,List.cons.injEq] at same
      rw [List.mapM_cons,List.mapM_cons,
        congruent child other (left child (by simp)) (right other (by simp)) same.1,
        ih tail (fun value member => left value (by simp [member]))
          (fun value member => right value (by simp [member])) same.2]

theorem aes_affine_formula_binary_evaluate (assignment : String → Bool) (fuel : Nat)
    (root left right : AesAffinePythonValue) (tag : Nat)
    (sequence : aesAffineValueSequence root = some [left,.integer (Int.ofNat tag),right]) :
    aesAffineWffValueFuel assignment (fuel + 1) root = (do
      let a ← aesAffineWffValueFuel assignment fuel left
      let b ← aesAffineWffValueFuel assignment fuel right
      aesAffineBinaryValue tag a b) := by
  rw [aes_affine_value_sequence_evaluator root _ sequence]
  simp only [aesAffineWffValueFuel,aes_affine_value_nat_of_nat,bind,Option.bind]

theorem aes_affine_formula_marker_evaluate (assignment : String → Bool) (fuel : Nat)
    (root specification args : AesAffinePythonValue) (tag selected : Nat)
    (inputs : List AesAffinePythonValue)
    (sequence : aesAffineValueSequence root = some
      [.integer (Int.ofNat tag),.integer (Int.ofNat selected),specification,args])
    (inputSequence : aesAffineValueSequence args = some inputs) :
    aesAffineWffValueFuel assignment (fuel + 1) root =
      (inputs.mapM (aesAffineWffValueFuel assignment fuel)).bind
        (aesAffineMarkerValue tag selected specification) := by
  rw [aes_affine_value_sequence_evaluator root _ sequence]
  simp only [aesAffineWffValueFuel,aes_affine_value_nat_of_nat,bind,Option.bind,inputSequence]

/-- Complete recursively computed Option values agree for TWO typed formulas
with equal normalized observations. In particular no Boolean/integer coercion
is applied to raw formula leaves. The only external valuation assigns NAMES;
the proof derives ordered marker input agreement by induction on actual fuel. -/
theorem aes_affine_typed_normal_observation_value (assignment : String → Bool) (fuel : Nat)
    (first second : AesAffinePythonValue) (left : AesAffineTypedFormula first)
    (right : AesAffineTypedFormula second)
    (same : aesAffineKeyNormal first = aesAffineKeyNormal second) :
    aesAffineWffValueFuel assignment fuel first = aesAffineWffValueFuel assignment fuel second := by
  induction fuel generalizing first second with
  | zero => rfl
  | succ fuel ih =>
    cases left with
    | boolean lbit =>
      have lnormal : aesAffineKeyNormal (.boolean lbit) = .integer (if lbit then 1 else 0) := by simp [aesAffineKeyNormal]
      cases right with
      | boolean rbit =>
        have rnormal : aesAffineKeyNormal (.boolean rbit) = .integer (if rbit then 1 else 0) := by simp [aesAffineKeyNormal]
        rw [lnormal,rnormal] at same
        cases lbit <;> cases rbit <;> simp_all [aesAffineWffValueFuel]
      | text rname =>
        have rnormal : aesAffineKeyNormal (.text rname) = .text rname := by simp [aesAffineKeyNormal]
        rw [lnormal,rnormal] at same
        simp at same
      | «variable» rroot rname rseq =>
        have rnormal := aes_affine_formula_variable_normal second rname rseq
        rw [lnormal,rnormal] at same
        simp at same
      | negation rroot rchild rseq rchildTyped =>
        have rnormal := aes_affine_formula_negation_normal second rchild rseq
        rw [lnormal,rnormal] at same
        simp at same
      | binary rroot ra rb rtag rseq rlower rupper raTyped rbTyped =>
        have rnormal := aes_affine_formula_binary_normal second ra rb rtag rseq
        rw [lnormal,rnormal] at same
        simp at same
      | marker rroot rspec rargs rtag rselected rinputs rseq rinputSeq rdomain rchildren =>
        have rview := aes_affine_formula_marker_normal_cases second rspec rargs rtag rselected rseq
        rcases rview with rnormal | ⟨identity,raw,fixed⟩
        · rw [lnormal,rnormal] at same
          simp at same
        · rw [lnormal,fixed,raw] at same
          simp at same
    | text lname =>
      have lnormal : aesAffineKeyNormal (.text lname) = .text lname := by simp [aesAffineKeyNormal]
      cases right with
      | boolean rbit =>
        have rnormal : aesAffineKeyNormal (.boolean rbit) = .integer (if rbit then 1 else 0) := by simp [aesAffineKeyNormal]
        rw [lnormal,rnormal] at same
        simp at same
      | text rname =>
        have rnormal : aesAffineKeyNormal (.text rname) = .text rname := by simp [aesAffineKeyNormal]
        rw [lnormal,rnormal] at same
        simp only [AesAffinePythonValue.text.injEq] at same
        subst rname
        rfl
      | «variable» rroot rname rseq =>
        have rnormal := aes_affine_formula_variable_normal second rname rseq
        rw [lnormal,rnormal] at same
        simp at same
      | negation rroot rchild rseq rchildTyped =>
        have rnormal := aes_affine_formula_negation_normal second rchild rseq
        rw [lnormal,rnormal] at same
        simp at same
      | binary rroot ra rb rtag rseq rlower rupper raTyped rbTyped =>
        have rnormal := aes_affine_formula_binary_normal second ra rb rtag rseq
        rw [lnormal,rnormal] at same
        simp at same
      | marker rroot rspec rargs rtag rselected rinputs rseq rinputSeq rdomain rchildren =>
        have rview := aes_affine_formula_marker_normal_cases second rspec rargs rtag rselected rseq
        rcases rview with rnormal | ⟨identity,raw,fixed⟩
        · rw [lnormal,rnormal] at same
          simp at same
        · rw [lnormal,fixed,raw] at same
          simp at same
    | «variable» lroot lname lseq =>
      have lnormal := aes_affine_formula_variable_normal first lname lseq
      cases right with
      | boolean rbit =>
        have rnormal : aesAffineKeyNormal (.boolean rbit) = .integer (if rbit then 1 else 0) := by simp [aesAffineKeyNormal]
        rw [lnormal,rnormal] at same
        simp at same
      | text rname =>
        have rnormal : aesAffineKeyNormal (.text rname) = .text rname := by simp [aesAffineKeyNormal]
        rw [lnormal,rnormal] at same
        simp at same
      | «variable» rroot rname rseq =>
        have rnormal := aes_affine_formula_variable_normal second rname rseq
        rw [lnormal,rnormal] at same
        simp at same
        subst rname
        rw [aes_affine_value_sequence_evaluator first _ lseq,
          aes_affine_value_sequence_evaluator second _ rseq]
      | negation rroot rchild rseq rchildTyped =>
        have rnormal := aes_affine_formula_negation_normal second rchild rseq
        rw [lnormal,rnormal] at same
        simp at same
      | binary rroot ra rb rtag rseq rlower rupper raTyped rbTyped =>
        have rnormal := aes_affine_formula_binary_normal second ra rb rtag rseq
        rw [lnormal,rnormal] at same
        simp at same
      | marker rroot rspec rargs rtag rselected rinputs rseq rinputSeq rdomain rchildren =>
        have rview := aes_affine_formula_marker_normal_cases second rspec rargs rtag rselected rseq
        rcases rview with rnormal | ⟨identity,raw,fixed⟩
        · rw [lnormal,rnormal] at same
          simp at same
        · rw [lnormal,fixed,raw] at same
          simp at same
    | negation lroot lchild lseq lchildTyped =>
      have lnormal := aes_affine_formula_negation_normal first lchild lseq
      cases right with
      | boolean rbit =>
        have rnormal : aesAffineKeyNormal (.boolean rbit) = .integer (if rbit then 1 else 0) := by simp [aesAffineKeyNormal]
        rw [lnormal,rnormal] at same
        simp at same
      | text rname =>
        have rnormal : aesAffineKeyNormal (.text rname) = .text rname := by simp [aesAffineKeyNormal]
        rw [lnormal,rnormal] at same
        simp at same
      | «variable» rroot rname rseq =>
        have rnormal := aes_affine_formula_variable_normal second rname rseq
        rw [lnormal,rnormal] at same
        simp at same
      | negation rroot rchild rseq rchildTyped =>
        have rnormal := aes_affine_formula_negation_normal second rchild rseq
        rw [lnormal,rnormal] at same
        simp at same
        have values := ih lchild rchild lchildTyped rchildTyped same
        rw [aes_affine_value_sequence_evaluator first _ lseq,
          aes_affine_value_sequence_evaluator second _ rseq]
        simp only [aesAffineWffValueFuel,bind,Option.bind]
        rw [values]
      | binary rroot ra rb rtag rseq rlower rupper raTyped rbTyped =>
        have rnormal := aes_affine_formula_binary_normal second ra rb rtag rseq
        rw [lnormal,rnormal] at same
        simp at same
      | marker rroot rspec rargs rtag rselected rinputs rseq rinputSeq rdomain rchildren =>
        have rview := aes_affine_formula_marker_normal_cases second rspec rargs rtag rselected rseq
        rcases rview with rnormal | ⟨identity,raw,fixed⟩
        · rw [lnormal,rnormal] at same
          simp at same
        · rw [lnormal,fixed,raw] at same
          simp at same
    | binary lroot la lb ltag lseq llower lupper laTyped lbTyped =>
      have lnormal := aes_affine_formula_binary_normal first la lb ltag lseq
      cases right with
      | boolean rbit =>
        have rnormal : aesAffineKeyNormal (.boolean rbit) = .integer (if rbit then 1 else 0) := by simp [aesAffineKeyNormal]
        rw [lnormal,rnormal] at same
        simp at same
      | text rname =>
        have rnormal : aesAffineKeyNormal (.text rname) = .text rname := by simp [aesAffineKeyNormal]
        rw [lnormal,rnormal] at same
        simp at same
      | «variable» rroot rname rseq =>
        have rnormal := aes_affine_formula_variable_normal second rname rseq
        rw [lnormal,rnormal] at same
        simp at same
      | negation rroot rchild rseq rchildTyped =>
        have rnormal := aes_affine_formula_negation_normal second rchild rseq
        rw [lnormal,rnormal] at same
        simp at same
      | binary rroot ra rb rtag rseq rlower rupper raTyped rbTyped =>
        have rnormal := aes_affine_formula_binary_normal second ra rb rtag rseq
        rw [lnormal,rnormal] at same
        simp at same
        rcases same with ⟨aKeys,tags,bKeys⟩
        have tagsEqual : ltag = rtag := by omega
        subst rtag
        rw [aes_affine_formula_binary_evaluate assignment fuel first la lb ltag lseq,
          aes_affine_formula_binary_evaluate assignment fuel second ra rb ltag rseq,
          ih la ra laTyped raTyped aKeys,ih lb rb lbTyped rbTyped bKeys]
      | marker rroot rspec rargs rtag rselected rinputs rseq rinputSeq rdomain rchildren =>
        have rview := aes_affine_formula_marker_normal_cases second rspec rargs rtag rselected rseq
        rcases rview with rnormal | ⟨identity,raw,fixed⟩
        · rw [lnormal,rnormal] at same
          simp at same
        · rw [lnormal,fixed,raw] at same
          simp at same
    | marker lroot lspec largs ltag lselected linputs lseq linputSeq ldomain lchildren =>
      have lview := aes_affine_formula_marker_normal_cases first lspec largs ltag lselected lseq
      cases right with
      | boolean rbit =>
        have rnormal : aesAffineKeyNormal (.boolean rbit) = .integer (if rbit then 1 else 0) := by simp [aesAffineKeyNormal]
        rcases lview with lnormal | ⟨identity,raw,fixed⟩
        · rw [lnormal,rnormal] at same
          simp at same
        · rw [fixed,raw,rnormal] at same
          simp at same
      | text rname =>
        have rnormal : aesAffineKeyNormal (.text rname) = .text rname := by simp [aesAffineKeyNormal]
        rcases lview with lnormal | ⟨identity,raw,fixed⟩
        · rw [lnormal,rnormal] at same
          simp at same
        · rw [fixed,raw,rnormal] at same
          simp at same
      | «variable» rroot rname rseq =>
        have rnormal := aes_affine_formula_variable_normal second rname rseq
        rcases lview with lnormal | ⟨identity,raw,fixed⟩
        · rw [lnormal,rnormal] at same
          simp at same
        · rw [fixed,raw,rnormal] at same
          simp at same
      | negation rroot rchild rseq rchildTyped =>
        have rnormal := aes_affine_formula_negation_normal second rchild rseq
        rcases lview with lnormal | ⟨identity,raw,fixed⟩
        · rw [lnormal,rnormal] at same
          simp at same
        · rw [fixed,raw,rnormal] at same
          simp at same
      | binary rroot ra rb rtag rseq rlower rupper raTyped rbTyped =>
        have rnormal := aes_affine_formula_binary_normal second ra rb rtag rseq
        rcases lview with lnormal | ⟨identity,raw,fixed⟩
        · rw [lnormal,rnormal] at same
          simp at same
        · rw [fixed,raw,rnormal] at same
          simp at same
      | marker rroot rspec rargs rtag rselected rinputs rseq rinputSeq rdomain rchildren =>
        have rview := aes_affine_formula_marker_normal_cases second rspec rargs rtag rselected rseq
        rcases lview with lnormal | ⟨lidentity,lraw,lfixed⟩
        · rcases rview with rnormal | ⟨ridentity,rraw,rfixed⟩
          · rw [lnormal,rnormal] at same
            simp at same
            rcases same with ⟨tags,selected,specifications,arguments⟩
            have tagsEqual : ltag = rtag := by omega
            have selectedEqual : lselected = rselected := by omega
            subst rtag
            subst rselected
            rw [aes_affine_formula_inputs_normal largs linputs linputSeq lchildren,
              aes_affine_formula_inputs_normal rargs rinputs rinputSeq rchildren] at arguments
            have inputKeys := AesAffinePythonValue.tuple.inj arguments
            have values := aes_affine_formula_children_evaluate assignment fuel ih
              linputs rinputs lchildren rchildren inputKeys
            rw [aes_affine_formula_marker_evaluate assignment fuel first lspec largs ltag lselected linputs lseq linputSeq,
              aes_affine_formula_marker_evaluate assignment fuel second rspec rargs ltag lselected rinputs rseq rinputSeq,values]
            exact congrArg (fun f : List Bool → Option Bool =>
              (rinputs.mapM (aesAffineWffValueFuel assignment fuel)).bind f)
              (funext fun bits => aes_affine_marker_typed_data_congruent linputs.length rinputs.length
                ltag lselected lspec rspec ldomain rdomain specifications bits)
          · rw [lnormal,rfixed,rraw] at same
            simp at same
        · rcases rview with rnormal | ⟨ridentity,rraw,rfixed⟩
          · rw [lfixed,lraw,rnormal] at same
            simp at same
          · rw [lfixed,rfixed] at same
            exact congrArg (aesAffineWffValueFuel assignment (fuel + 1)) same

/-- Full actual corrected-key/value bridge,including all17..23markers and
recursively derived ordered inputs. Only typed syntax and actual heap DATA
observations are required; no atom-value or successful-evaluation certificate. -/
theorem aes_affine_typed_corrected_keys_value (heap : Nat → List AesAffinePythonValue)
    (assignment : String → Bool) (fuel : Nat) (first second : AesAffinePythonValue)
    (left : AesAffineTypedFormula first) (right : AesAffineTypedFormula second)
    (leftHeap : AesAffineStableHeap heap first) (rightHeap : AesAffineStableHeap heap second)
    (same : aesAffineSeparatedFreeze first = aesAffineSeparatedFreeze second) :
    aesAffineWffValueFuel assignment fuel first = aesAffineWffValueFuel assignment fuel second := by
  exact aes_affine_typed_normal_observation_value assignment fuel first second left right
    (aes_affine_equal_keys_equal_normal_observations heap first second leftHeap rightHeap same)

/-- Adequate fuel derives a shared successful value; equal failures are not
used as evidence of successful execution. Source-work is a sufficient bound. -/
theorem aes_affine_typed_corrected_keys_success (heap : Nat → List AesAffinePythonValue)
    (assignment : String → Bool) (first second : AesAffinePythonValue)
    (left : AesAffineTypedFormula first) (right : AesAffineTypedFormula second)
    (leftHeap : AesAffineStableHeap heap first) (rightHeap : AesAffineStableHeap heap second)
    (same : aesAffineSeparatedFreeze first = aesAffineSeparatedFreeze second) :
    ∃ bit, ∀ fuel, aesAffinePythonWork first ≤ fuel →
      aesAffineWffValueFuel assignment fuel first = some bit ∧
      aesAffineWffValueFuel assignment fuel second = some bit := by
  obtain ⟨bit,stable⟩ := aes_affine_typed_value_stable assignment first left
  refine ⟨bit,?_⟩
  intro fuel enough
  exact ⟨stable fuel enough,
    (aes_affine_typed_corrected_keys_value heap assignment fuel first second left right
      leftHeap rightHeap same).symm.trans (stable fuel enough)⟩

end CryptoQUBO
