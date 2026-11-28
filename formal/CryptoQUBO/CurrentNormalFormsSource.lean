module
public import CryptoQUBO.NormalForms
public import CryptoQUBO.ManuscriptEq29
@[expose] public section
namespace CryptoQUBO

theorem current_nf_XOR_decomposition (a b : Bool) :
    Bool.xor a b = ((a || b) && (!a || !b)) := by
  cases a <;> cases b <;> rfl

def currentNFEq29Rows : Fin 3 → List (IndexedClauseLiteral 3) :=
  Fin.cases [⟨0,false⟩,⟨1,false⟩,⟨2,false⟩]
    (Fin.cases [⟨0,false⟩,⟨1,true⟩,⟨2,false⟩]
      (Fin.cases [⟨0,true⟩,⟨1,false⟩,⟨2,false⟩] Fin.elim0))

def currentNFEq29Markers (v : ManuscriptEq29Input) : Assignment 3 :=
  Fin.cases (v.1 || v.2.1 || v.2.2)
    (Fin.cases (v.1 || !v.2.1 || v.2.2)
      (Fin.cases (!v.1 || v.2.1 || v.2.2) Fin.elim0))

theorem current_nf_eq29_rows_literal (v : ManuscriptEq29Input) :
    normalFormRowValues .orGate currentNFEq29Rows (manuscriptEq29Assignment v)=
      currentNFEq29Markers v := by
  funext i
  refine Fin.cases ?_ (fun j => ?_) i
  · rcases v with ⟨x,y,z⟩; cases x <;> cases y <;> cases z <;> decide
  · refine Fin.cases ?_ (fun t => ?_) j
    · rcases v with ⟨x,y,z⟩; cases x <;> cases y <;> cases z <;> decide
    · refine Fin.cases ?_ (fun u => Fin.elim0 u) t
      rcases v with ⟨x,y,z⟩; cases x <;> cases y <;> cases z <;> decide

theorem current_nf_eq29_outer_literal (v : ManuscriptEq29Input) :
    conjunction 3 (currentNFEq29Markers v)=manuscriptEq29Clauses v := by
  rcases v with ⟨x,y,z⟩; cases x <;> cases y <;> cases z <;> decide

theorem current_nf_eq29_source_value (v : ManuscriptEq29Input) :
    normalFormValue .andGate .orGate currentNFEq29Rows (manuscriptEq29Assignment v)=
      manuscriptEq29Clauses v := by
  unfold normalFormValue
  rw [current_nf_eq29_rows_literal]
  exact current_nf_eq29_outer_literal v

theorem current_nf_eq29_substitutions (v : ManuscriptEq29Input) (r : Assignment 3) :
    (∀ c ∈ normalFormConstraints .andGate .orGate currentNFEq29Rows,
      c.relation (joinAssignment (manuscriptEq29Assignment v) r)) ↔
      conjunction 3 r=true ∧ r=currentNFEq29Markers v := by
  rw [normal_form_constraints_relation,current_nf_eq29_rows_literal]
  change conjunction 3 r=true ∧ (∀ i, r i=currentNFEq29Markers v i) ↔ _
  constructor
  · rintro ⟨ho,hr⟩; exact ⟨ho,funext hr⟩
  · rintro ⟨ho,hr⟩; exact ⟨ho,fun i => congrFun hr i⟩

theorem current_nf_fixed_markers {n k : Nat} (outer inner : BooleanGateKind)
    (rows : Fin k → List (IndexedClauseLiteral n)) (x : Assignment n) (r : Assignment k) :
    (∃ s : Assignment (constraintFamilyAuxiliaryCount (normalFormConstraints outer inner rows)),
      (normalFormQubo outer inner rows).eval (joinAssignment x (joinAssignment r s))=0) ↔
      booleanGateValue outer k r=true ∧ r=normalFormRowValues inner rows x := by
  simp only [normalFormQubo,existential_primary_qubo_eval]
  rw [(constraint_family_encodes (normalFormConstraints outer inner rows)).zero_iff,
    normal_form_constraints_relation]
  constructor
  · rintro ⟨ho,hr⟩; exact ⟨ho,funext hr⟩
  · rintro ⟨ho,hr⟩; exact ⟨ho,fun i => congrFun hr i⟩

theorem current_nf_eq29_auxiliary_count :
    normalFormAuxiliaryCount .andGate .orGate currentNFEq29Rows=6 := by decide

theorem current_nf_eq29_compiled_encodes :
    Encodes
      (fun (v : ManuscriptEq29Input)
        (a : Assignment (normalFormAuxiliaryCount .andGate .orGate currentNFEq29Rows)) =>
        (normalFormQubo .andGate .orGate currentNFEq29Rows).eval
          (joinAssignment (manuscriptEq29Assignment v) a))
      (fun v => manuscriptEq29Clauses v=true) := by
  have he:=encodes_input (normal_form_encodes .andGate .orGate currentNFEq29Rows)
    manuscriptEq29Assignment
  refine ⟨he.nonnegative,?_⟩
  intro v
  exact (he.zero_iff v).trans (by rw [current_nf_eq29_source_value])

theorem current_nf_eq29_forced_markers (v : ManuscriptEq29Input) (r : Assignment 3) :
    (∃ s : Assignment (constraintFamilyAuxiliaryCount
        (normalFormConstraints .andGate .orGate currentNFEq29Rows)),
      (normalFormQubo .andGate .orGate currentNFEq29Rows).eval
        (joinAssignment (manuscriptEq29Assignment v) (joinAssignment r s))=0) ↔
      manuscriptEq29Clauses v=true ∧ r=currentNFEq29Markers v := by
  rw [current_nf_fixed_markers,current_nf_eq29_rows_literal]
  simp only [booleanGateValue]
  constructor
  · rintro ⟨ho,hr⟩
    rw [hr,current_nf_eq29_outer_literal] at ho
    exact ⟨ho,hr⟩
  · rintro ⟨ho,hr⟩
    exact ⟨by rw [hr,current_nf_eq29_outer_literal]; exact ho,hr⟩

theorem current_nf_corrected_binary_clause (r x : Bool) :
    0≤(1-bit r)*bit x ∧ ((1-bit r)*bit x=0 ↔ (r || !x)=true) := by
  cases r <;> cases x <;> decide

theorem current_nf_printed_binary_failure :
    (false || !false)=true ∧ (1+bit false*bit false-bit false-bit false : Int)=1 ∧
      (false || !true)=false ∧ (1+bit false*bit true-bit false-bit true : Int)=0 := by decide

theorem current_nf_printed_implication_sum (k : Nat) (r : Bool) (x : Assignment k) :
    sumFn k (fun i => 1+bit r*bit (x i)-bit r-bit (x i))=
      (1-bit r)*((k : Int)-(population k x : Int)) := by
  have h (i : Fin k) : 1+bit r*bit (x i)-bit r-bit (x i)=
      (1-bit r)*(1-bit (x i)) := by cases r <;> cases x i <;> decide
  simp only [h,sumFn_left_mul,sumFn_integer_sub,sumFn_ones,population_int_sum]

def currentNFImplicationTerms (k : Nat) : List (QTerm (k+1)) :=
  (List.ofFn (fun i : Fin k => i)).flatMap (fun i =>
    [.linear 1 i.succ,.product (-1) 0 i.succ])

def currentNFImplicationQubo (k : Nat) : Quadratic (k+1) :=
  termsCompile (currentNFImplicationTerms k)

theorem current_nf_actual_implication_array (k : Nat) (r : Bool) (x : Assignment k) :
    (currentNFImplicationQubo k).eval (Fin.cases r x)=
      (1-bit r)*(population k x : Int) := by
  rw [currentNFImplicationQubo,termsCompile_correct,currentNFImplicationTerms,flatmap_terms_eval]
  have h (i : Fin k) :
      termsEval [.linear 1 i.succ,.product (-1) 0 i.succ] (Fin.cases r x)=
        (1-bit r)*bit (x i) := by
    simp [termsEval,termEval,Int.neg_mul,Int.sub_eq_add_neg,Int.add_mul]
  simp only [List.map_ofFn,Function.comp_def,h]
  exact corrected_implication_population_sum k r x

theorem current_nf_original_OR_false_zero (k : Nat) (positive : 0<k) :
    (∃ s : Assignment (orOutputAuxiliaryCount k),
      (optimalSignedClauseQubo (k+1) (orOutputFlags k)).eval
        (joinAssignment (Fin.cases false (fun _ => true)) s)+
        (1-bit false)*((k : Int)-(population k (fun _ => true) : Int))=0) ∧
      (∀ s : Assignment (orOutputAuxiliaryCount k),
        1≤(orOutputQubo k).eval (joinAssignment (Fin.cases false (fun _ => true)) s)) := by
  have hp : population k (fun _ => true)=k :=
    (population_full_iff k _).mpr (conjunction_all_true k)
  have hd : disjunction k (fun _ => true)=true := by
    cases k with
    | zero => omega
    | succ k => rfl
  constructor
  · obtain ⟨s,hs⟩:=(optimal_signed_clause_unit_cost (k+1) (orOutputFlags k)).attained
      (Fin.cases false (fun _ => true))
    rw [or_output_clause_predicate] at hs
    exact ⟨s,by simp [hs,hp,bit]⟩
  · intro s
    have hl:=(or_output_realizes_cost k).lower_bound (false,fun _ => true) s
    simp [orOutputCost,hp,hd,bit] at hl
    omega

def currentNFClausePairEnergy (r a b : Bool) : Int :=
  1-bit (r || !a)*bit (r || !b)

theorem current_nf_pair_substitution_cubic (r a b : Bool) :
    currentNFClausePairEnergy r a b=
      (1-bit r)*(bit a+bit b-bit a*bit b) := by
  cases r <;> cases a <;> cases b <;> decide

theorem current_nf_pair_substitution_Eq28 (r a b : Bool) :
    (pairedConjunctionQubo 1).eval
      (joinAssignment (Fin.cases (r || !a) (Fin.cases (r || !b) Fin.elim0))
        (fun _ => false : Assignment 0))=currentNFClausePairEnergy r a b := by
  cases r <;> cases a <;> cases b <;> decide

theorem current_nf_pair_substitution_not_quadratic :
    ¬∃ q : Quadratic 3, ∀ r a b : Bool,
      q.eval (ternaryAssignment r a b)=currentNFClausePairEnergy r a b := by
  rintro ⟨q,h⟩
  have hi:=quadratic3_parity_identity q
  rw [h,h,h,h,h,h,h,h] at hi
  simp [currentNFClausePairEnergy,bit] at hi

theorem current_nf_marker_complement_duality (k : Nat) (r : Bool) (x : Assignment k) :
    (!r=disjunction k (fun i => !(x i))) ↔ r=conjunction k x := by
  rw [conjunction_de_morgan_other]
  cases r <;> cases disjunction k (fun i => !(x i)) <;> decide

theorem current_nf_empty_OR_AND_boundaries (r : Bool) (x : Assignment 0) :
    (orOutputCost 0 r x=bit r) ∧ (andOutputCost 0 r x=1-bit r) := by
  cases r <;> constructor <;> rfl


def currentNFANFRows : Fin 2 → List (IndexedClauseLiteral 3) :=
  Fin.cases [⟨0,false⟩,⟨1,false⟩]
    (Fin.cases [⟨0,true⟩,⟨2,false⟩] Fin.elim0)

theorem current_nf_ANF_example_literal (v : ManuscriptEq29Input) :
    normalFormValue .xorGate .andGate currentNFANFRows (manuscriptEq29Assignment v)=
      Bool.xor (v.1 && v.2.1) (!v.1 && v.2.2) := by
  rcases v with ⟨x,y,z⟩; cases x <;> cases y <;> cases z <;> decide

theorem current_nf_ANF_example_compiled :
    Encodes
      (fun (v : ManuscriptEq29Input)
        (a : Assignment (normalFormAuxiliaryCount .xorGate .andGate currentNFANFRows)) =>
        (normalFormQubo .xorGate .andGate currentNFANFRows).eval
          (joinAssignment (manuscriptEq29Assignment v) a))
      (fun v => Bool.xor (v.1 && v.2.1) (!v.1 && v.2.2)=true) := by
  have he:=encodes_input (normal_form_encodes .xorGate .andGate currentNFANFRows)
    manuscriptEq29Assignment
  refine ⟨he.nonnegative,?_⟩
  intro v
  exact (he.zero_iff v).trans (by rw [current_nf_ANF_example_literal])

theorem current_nf_ANF_example_auxiliary_count :
    normalFormAuxiliaryCount .xorGate .andGate currentNFANFRows=4 := by decide

end CryptoQUBO
