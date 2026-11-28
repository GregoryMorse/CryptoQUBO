module
public import CryptoQUBO.XagMaterialization
public import CryptoQUBO.XagCanonicalCoefficients
@[expose] public section
set_option autoImplicit false
namespace CryptoQUBO

structure XagFactoredGate (n : Nat) where
  left : XagMaterializedFactor n
  right : XagMaterializedFactor n
  output : Fin n

def xagFactoredGateRecord {n : Nat} (g : XagFactoredGate n)
    (z : Assignment n) : XagIntegerGateRecord :=
  ⟨affineEval (xagFactorAffine g.left) z,
    affineEval (xagFactorAffine g.right) z,z g.output⟩

def xagFactoredGateTerms {n : Nat} (g : XagFactoredGate n) : List (QTerm n) :=
  affineProduct (xagFactorAffine g.left) (xagFactorAffine g.right) ++
    scaleTerms (-2) (affineProduct (xagFactorAffine g.left) [.linear 1 g.output]) ++
    scaleTerms (-2) (affineProduct (xagFactorAffine g.right) [.linear 1 g.output]) ++
    [.linear 3 g.output]

theorem xag_factored_gate_terms_eval {n : Nat} (g : XagFactoredGate n)
    (z : Assignment n) :
    termsEval (xagFactoredGateTerms g) z=
      xagIntegerAndPenalty (affineEval (xagFactorAffine g.left) z)
        (affineEval (xagFactorAffine g.right) z) (z g.output) := by
  rw [xagFactoredGateTerms,termsEval_append,termsEval_append,termsEval_append,
    scale_terms_eval,scale_terms_eval,affineProduct_eval,affineProduct_eval,
    affineProduct_eval]
  simp only [affineEval_cons,affineEval_nil,linearTermEval,Int.one_mul,Int.add_zero,
    termsEval,List.map_cons,List.map_nil,List.sum_cons,List.sum_nil,termEval]
  unfold xagIntegerAndPenalty
  simp only [Int.mul_assoc]
  omega

def xagFactoredAtomTerms {n : Nat} : List (XagFactoredGate n) → List (QTerm n)
  | [] => []
  | g::gs => xagFactoredGateTerms g ++ xagFactoredAtomTerms gs

theorem xag_factored_atom_terms_eval {n : Nat} (gates : List (XagFactoredGate n))
    (z : Assignment n) :
    termsEval (xagFactoredAtomTerms gates) z=
      xagIntegerGateAtom (gates.map (fun g => xagFactoredGateRecord g z)) := by
  induction gates with
  | nil => rfl
  | cons g gs ih =>
    rw [xagFactoredAtomTerms,termsEval_append,xag_factored_gate_terms_eval,ih]
    rfl

def XagFactorCacheValid {n : Nat} (cache : List (XagMaterializedFactor n))
    (z : Assignment n) : Prop :=
  ∀ f ∈ cache, affineEval (xagFactorAffine f) z=0 ∨ affineEval (xagFactorAffine f) z=1

def XagFactoredGatesCovered {n : Nat} (cache : List (XagMaterializedFactor n))
    (gates : List (XagFactoredGate n)) : Prop :=
  ∀ g ∈ gates, (g.left.support.length ≤ 1 ∨ g.left ∈ cache) ∧
    (g.right.support.length ≤ 1 ∨ g.right ∈ cache)

theorem xag_cached_factor_boolean {n : Nat} (f : XagMaterializedFactor n)
    (cache : List (XagMaterializedFactor n)) (z : Assignment n)
    (hc : XagFactorCacheValid cache z)
    (h : f.support.length ≤ 1 ∨ f ∈ cache) :
    affineEval (xagFactorAffine f) z=0 ∨ affineEval (xagFactorAffine f) z=1 := by
  rcases h with hsmall|hcache
  · exact xag_small_factor_boolean f z hsmall
  · exact hc f hcache

theorem xag_cached_factor_decodes {n : Nat} (f : XagMaterializedFactor n)
    (cache : List (XagMaterializedFactor n)) (z : Assignment n)
    (hc : XagFactorCacheValid cache z)
    (h : f.support.length ≤ 1 ∨ f ∈ cache) :
    xagIntegerBit (affineEval (xagFactorAffine f) z)=xagFactorParity f z := by
  apply xag_factor_guard_decodes f z
  apply (adjacentPenalty_zero_iff _ 0).mpr
  simpa only [Int.zero_add] using xag_cached_factor_boolean f cache z hc h

theorem xag_factor_cache_guard_zero {n : Nat} (cache : List (XagMaterializedFactor n))
    (z : Assignment n) :
    xagRangeGuard ((cache.map xagFactorAffine).map (fun row => affineEval row z))=0 ↔
      XagFactorCacheValid cache z := by
  rw [xag_range_guard_zero_iff]
  simp only [List.forall_mem_map,XagFactorCacheValid]

theorem xag_factored_gate_records_boolean {n : Nat}
    (cache : List (XagMaterializedFactor n)) (gates : List (XagFactoredGate n))
    (z : Assignment n) (hcover : XagFactoredGatesCovered cache gates)
    (hcache : XagFactorCacheValid cache z) :
    ∀ row ∈ gates.map (fun g => xagFactoredGateRecord g z),
      (row.left=0 ∨ row.left=1) ∧ (row.right=0 ∨ row.right=1) := by
  intro row hrow
  obtain ⟨g,hg,rfl⟩ := List.mem_map.mp hrow
  have hc := hcover g hg
  exact ⟨xag_cached_factor_boolean g.left cache z hcache hc.1,
    xag_cached_factor_boolean g.right cache z hcache hc.2⟩

theorem xag_factored_atom_nonnegative {n : Nat}
    (cache : List (XagMaterializedFactor n)) (gates : List (XagFactoredGate n))
    (z : Assignment n) (hcover : XagFactoredGatesCovered cache gates)
    (hcache : XagFactorCacheValid cache z) :
    0 ≤ termsEval (xagFactoredAtomTerms gates) z := by
  rw [xag_factored_atom_terms_eval]
  exact xag_integer_gate_atom_nonnegative _
    (xag_factored_gate_records_boolean cache gates z hcover hcache)

theorem xag_factored_atom_zero_iff {n : Nat}
    (cache : List (XagMaterializedFactor n)) (gates : List (XagFactoredGate n))
    (z : Assignment n) (hcover : XagFactoredGatesCovered cache gates)
    (hcache : XagFactorCacheValid cache z) :
    termsEval (xagFactoredAtomTerms gates) z=0 ↔
      ∀ g ∈ gates, z g.output=(xagFactorParity g.left z && xagFactorParity g.right z) := by
  rw [xag_factored_atom_terms_eval,xag_integer_gate_atom_zero _
    (xag_factored_gate_records_boolean cache gates z hcover hcache)]
  constructor
  · intro h g hg
    have hc := hcover g hg
    have hr := h (xagFactoredGateRecord g z) (List.mem_map.mpr ⟨g,hg,rfl⟩)
    have hl := xag_cached_factor_decodes g.left cache z hcache hc.1
    have hb := xag_cached_factor_decodes g.right cache z hcache hc.2
    simpa only [xagFactoredGateRecord,hl,hb] using hr
  · intro h row hrow
    obtain ⟨g,hg,rfl⟩ := List.mem_map.mp hrow
    have hc := hcover g hg
    have hl := xag_cached_factor_decodes g.left cache z hcache hc.1
    have hb := xag_cached_factor_decodes g.right cache z hcache hc.2
    simpa only [xagFactoredGateRecord,hl,hb] using h g hg

def xagFactoredProgramQubo {n : Nat} (gates : List (XagFactoredGate n))
    (cache : List (XagMaterializedFactor n)) (outputs : List (Affine n)) : Quadratic n :=
  xagCanonicalAffineAssemblyQubo (termsCompile (xagFactoredAtomTerms gates))
    (cache.map xagFactorAffine) outputs

theorem xag_factored_program_nonnegative {n : Nat}
    (gates : List (XagFactoredGate n)) (cache : List (XagMaterializedFactor n))
    (outputs : List (Affine n)) (z : Assignment n)
    (hcover : XagFactoredGatesCovered cache gates) :
    0 ≤ (xagFactoredProgramQubo gates cache outputs).eval z := by
  apply xag_canonical_assembly_nonnegative
  intro hcache
  rw [termsCompile_correct]
  exact xag_factored_atom_nonnegative cache gates z hcover
    (by simpa only [XagFactorCacheValid,List.forall_mem_map] using hcache)

theorem xag_factored_program_zero_iff {n : Nat}
    (gates : List (XagFactoredGate n)) (cache : List (XagMaterializedFactor n))
    (outputs : List (Affine n)) (z : Assignment n)
    (hcover : XagFactoredGatesCovered cache gates) :
    (xagFactoredProgramQubo gates cache outputs).eval z=0 ↔
      XagFactorCacheValid cache z ∧
      (∀ g ∈ gates, z g.output=(xagFactorParity g.left z && xagFactorParity g.right z)) ∧
      (∀ row ∈ outputs, affineEval row z=0) := by
  have hgood :
      (∀ row ∈ cache.map xagFactorAffine, affineEval row z=0 ∨ affineEval row z=1) →
        0 ≤ (termsCompile (xagFactoredAtomTerms gates)).eval z := by
    intro hc
    rw [termsCompile_correct]
    exact xag_factored_atom_nonnegative cache gates z hcover
      (by simpa only [XagFactorCacheValid,List.forall_mem_map] using hc)
  rw [xagFactoredProgramQubo,xag_canonical_assembly_zero_iff _ _ _ _ hgood,
    termsCompile_correct]
  simp only [List.forall_mem_map]
  change (XagFactorCacheValid cache z ∧ termsEval (xagFactoredAtomTerms gates) z=0 ∧
    (∀ row ∈ outputs, affineEval row z=0)) ↔ _
  constructor
  · rintro ⟨hc,ha,ho⟩
    exact ⟨hc,(xag_factored_atom_zero_iff cache gates z hcover hc).mp ha,ho⟩
  · rintro ⟨hc,ha,ho⟩
    exact ⟨hc,(xag_factored_atom_zero_iff cache gates z hcover hc).mpr ha,ho⟩

end CryptoQUBO
