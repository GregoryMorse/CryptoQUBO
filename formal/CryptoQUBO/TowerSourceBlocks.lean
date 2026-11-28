module
public import CryptoQUBO.AesGadgets
public import CryptoQUBO.XagAffineAssembly
public import CryptoQUBO.XagAffineParity
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

def towerGF4Input (z : Assignment 8) : GF4MulInput :=
  ⟨(z 0,z 1),(z 2,z 3),(z 4,z 5)⟩
def towerGF4Aux (z : Assignment 8) : GF4 := (z 6,z 7)
def towerGF16Input (z : Assignment 9) : GF16InvInput :=
  ⟨((z 0,z 1),(z 2,z 3)),((z 4,z 5),(z 6,z 7))⟩

theorem tower_gf4_assignment_reconstruct (z : Assignment 8) :
    gf4GadgetAssignment (towerGF4Input z) (towerGF4Aux z)=z := by
  funext i
  rcases i with ⟨i,hi⟩
  match i with
  | 0 => rfl | 1 => rfl | 2 => rfl | 3 => rfl
  | 4 => rfl | 5 => rfl | 6 => rfl | 7 => rfl
  | k+8 => omega

theorem tower_gf16_assignment_reconstruct (z : Assignment 9) :
    gf16GadgetAssignment (towerGF16Input z) (z 8)=z := by
  funext i
  rcases i with ⟨i,hi⟩
  match i with
  | 0 => rfl | 1 => rfl | 2 => rfl | 3 => rfl | 4 => rfl
  | 5 => rfl | 6 => rfl | 7 => rfl | 8 => rfl
  | k+9 => omega

theorem tower_gf4_terms_eval (z : Assignment 8) :
    termsEval currentGF4Terms z =
      currentGF4Energy (towerGF4Input z) (towerGF4Aux z) := by
  rw [currentGF4Energy,tower_gf4_assignment_reconstruct]

theorem tower_gf16_terms_eval (z : Assignment 9) :
    termsEval currentGF16Terms z =
      currentGF16Energy (towerGF16Input z) (z 8) := by
  rw [currentGF16Energy,tower_gf16_assignment_reconstruct]

theorem tower_gf4_terms_nonnegative (z : Assignment 8) :
    0 ≤ termsEval currentGF4Terms z := by
  rw [tower_gf4_terms_eval]
  exact currentGF4_nonnegative _ _

theorem tower_gf16_terms_nonnegative (z : Assignment 9) :
    0 ≤ termsEval currentGF16Terms z := by
  rw [tower_gf16_terms_eval]
  exact currentGF16_nonnegative _ _

theorem tower_gf4_terms_zero_sound (z : Assignment 8)
    (hz : termsEval currentGF4Terms z=0) :
    (z 4,z 5)=gf4Mul (z 0,z 1) (z 2,z 3) := by
  rw [tower_gf4_terms_eval] at hz
  exact currentGF4_zero_sound _ _ hz

theorem tower_gf16_terms_zero_sound (z : Assignment 9)
    (hz : termsEval currentGF16Terms z=0) :
    ((z 4,z 5),(z 6,z 7))=gf16Inv ((z 0,z 1),(z 2,z 3)) := by
  rw [tower_gf16_terms_eval] at hz
  exact currentGF16_zero_sound _ _ hz

inductive TowerSourceBlock (n : Nat) where
  | gf4 (wires : Fin 8 → Fin n)
  | gf16 (wires : Fin 9 → Fin n)
  | xor (residual : Affine n)

def towerSourceBlockTerms {n : Nat} : TowerSourceBlock n → List (QTerm n)
  | .gf4 w => reindexTerms w currentGF4Terms
  | .gf16 w => reindexTerms w currentGF16Terms
  | .xor row => xagSquareTerms row

def TowerSourceBlockZero {n : Nat} (z : Assignment n) : TowerSourceBlock n → Prop
  | .gf4 w => termsEval currentGF4Terms (fun i => z (w i))=0
  | .gf16 w => termsEval currentGF16Terms (fun i => z (w i))=0
  | .xor row => affineEval row z=0

theorem tower_source_block_nonnegative {n : Nat}
    (b : TowerSourceBlock n) (z : Assignment n) :
    0 ≤ termsEval (towerSourceBlockTerms b) z := by
  cases b with
  | gf4 w =>
    rw [towerSourceBlockTerms,reindex_terms_eval]
    exact tower_gf4_terms_nonnegative _
  | gf16 w =>
    rw [towerSourceBlockTerms,reindex_terms_eval]
    exact tower_gf16_terms_nonnegative _
  | xor row =>
    rw [towerSourceBlockTerms,xag_square_terms_eval]
    exact Int.sq_nonneg _

theorem tower_source_block_zero_iff {n : Nat}
    (b : TowerSourceBlock n) (z : Assignment n) :
    termsEval (towerSourceBlockTerms b) z=0 ↔ TowerSourceBlockZero z b := by
  cases b with
  | gf4 w => simp only [towerSourceBlockTerms,reindex_terms_eval,TowerSourceBlockZero]
  | gf16 w => simp only [towerSourceBlockTerms,reindex_terms_eval,TowerSourceBlockZero]
  | xor row =>
    rw [towerSourceBlockTerms,xag_square_terms_eval]
    change (affineEval row z)^2=0 ↔ affineEval row z=0
    simpa [squarePenalty] using squarePenalty_zero_iff (affineEval row z) 0

def towerSourceProgramTerms {n : Nat} : List (TowerSourceBlock n) → List (QTerm n)
  | [] => []
  | b::bs => towerSourceBlockTerms b ++ towerSourceProgramTerms bs

theorem tower_source_program_nonnegative {n : Nat}
    (bs : List (TowerSourceBlock n)) (z : Assignment n) :
    0 ≤ termsEval (towerSourceProgramTerms bs) z := by
  induction bs with
  | nil => exact Int.le_refl 0
  | cons b bs ih =>
    rw [towerSourceProgramTerms,termsEval_append]
    have hb := tower_source_block_nonnegative b z
    omega

theorem tower_source_program_zero_iff {n : Nat}
    (bs : List (TowerSourceBlock n)) (z : Assignment n) :
    termsEval (towerSourceProgramTerms bs) z=0 ↔
      ∀ b ∈ bs, TowerSourceBlockZero z b := by
  induction bs with
  | nil => simp [towerSourceProgramTerms,termsEval]
  | cons b bs ih =>
    rw [towerSourceProgramTerms,termsEval_append,List.forall_mem_cons]
    have hb := tower_source_block_nonnegative b z
    have ht := tower_source_program_nonnegative bs z
    have he := tower_source_block_zero_iff b z
    constructor
    · intro h
      exact ⟨he.mp (by omega),ih.mp (by omega)⟩
    · rintro ⟨h,h'⟩
      rw [he.mpr h,ih.mpr h']
      rfl

def TowerSourceBlockGraph {n : Nat} (z : Assignment n) : TowerSourceBlock n → Prop
  | .gf4 w => (z (w 4),z (w 5))=gf4Mul (z (w 0),z (w 1)) (z (w 2),z (w 3))
  | .gf16 w => ((z (w 4),z (w 5)),(z (w 6),z (w 7)))=
      gf16Inv ((z (w 0),z (w 1)),(z (w 2),z (w 3)))
  | .xor row => xagAffineParity row z=false

theorem tower_source_block_zero_graph {n : Nat} (b : TowerSourceBlock n)
    (z : Assignment n) (hz : TowerSourceBlockZero z b) :
    TowerSourceBlockGraph z b := by
  cases b with
  | gf4 w => exact tower_gf4_terms_zero_sound _ hz
  | gf16 w => exact tower_gf16_terms_zero_sound _ hz
  | xor row => exact xag_affine_zero_parity row z hz

theorem tower_source_program_zero_graph {n : Nat}
    (bs : List (TowerSourceBlock n)) (z : Assignment n)
    (hz : termsEval (towerSourceProgramTerms bs) z=0) :
    ∀ b ∈ bs, TowerSourceBlockGraph z b := by
  intro b hb
  exact tower_source_block_zero_graph b z ((tower_source_program_zero_iff bs z).mp hz b hb)
end CryptoQUBO
