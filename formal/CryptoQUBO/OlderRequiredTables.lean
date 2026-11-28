module
public import CryptoQUBO.OlderTableCore
@[expose] public section
namespace CryptoQUBO

-- Generated from the pinned primary LaTeX by scripts/export_older_tables.py.
-- Source sparsity optimality is a separate proof obligation.
set_option linter.unusedVariables false

-- tbl:all3, literal row 1; truth mask 105.
def olderRequiredTable01Predicate (a b c : Bool) : Bool := (!(Bool.xor (Bool.xor a b) c))
def olderRequiredTable01Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable01Literal (a b c s : Bool) : Int := ((1) * bit a) + ((1) * bit b) + ((1) * bit c) + ((2) * bit a * bit b) + ((-2) * bit a * bit c) + ((-2) * bit b * bit c) + ((-4) * bit a * bit s) + ((-4) * bit b * bit s) + ((4) * bit c * bit s) + ((4) * bit s)
def olderRequiredTable01Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.linear 1 1, QTerm.linear 1 2, QTerm.product 2 0 1, QTerm.product (-2) 0 2, QTerm.product (-2) 1 2, QTerm.product (-4) 0 3, QTerm.product (-4) 1 3, QTerm.product 4 2 3, QTerm.linear 4 3]
def olderRequiredTable01Qubo : Quadratic 4 := termsCompile olderRequiredTable01Terms

theorem olderRequiredTable01_literal_correct (a b c s : Bool) :
    olderRequiredTable01Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable01Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable01_literal_certificate :
    TernaryTableCertificate olderRequiredTable01Literal olderRequiredTable01Predicate olderRequiredTable01Witness := by decide

theorem olderRequiredTable01_predicate_mask (a b c : Bool) :
    olderRequiredTable01Predicate a b c = ternaryTruth 105 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable01_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable01Qubo) (ternaryTablePredicate olderRequiredTable01Predicate) := by
  exact ternary_table_encodes olderRequiredTable01_literal_correct olderRequiredTable01_literal_certificate

theorem olderRequiredTable01_witness (a b c : Bool) (h : olderRequiredTable01Predicate a b c = true) :
    olderRequiredTable01Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable01Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable01_literal_correct olderRequiredTable01_literal_certificate a b c h

theorem olderRequiredTable01_one_auxiliary : ternaryOneAuxiliary 105 := by
  exact ternary_table_one_auxiliary olderRequiredTable01_encodes olderRequiredTable01_predicate_mask

theorem olderRequiredTable01_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 105 := by
  exact ⟨olderRequiredTable01_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable01_coefficient_metrics :
    quboSupportSize olderRequiredTable01Qubo = 10 ∧
    quboCoefficientBound olderRequiredTable01Qubo = 4 ∧
    olderRequiredTable01Qubo.constant = 0 := by decide

theorem olderRequiredTable01_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable01Literal olderRequiredTable01Predicate olderRequiredTable01Witness := by decide

theorem olderRequiredTable01_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable01Qubo)
      (fun x => if olderRequiredTable01Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable01_literal_correct olderRequiredTable01_unit_cost_certificate

-- tbl:all3, literal row 2; truth mask 107.
def olderRequiredTable02Predicate (a b c : Bool) : Bool := (!((a || b) && (Bool.xor a (Bool.xor b c))))
def olderRequiredTable02Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable02Literal (a b c s : Bool) : Int := ((1) * bit a) + ((1) * bit b) + ((1) * bit a * bit b) + ((-1) * bit a * bit c) + ((-1) * bit b * bit c) + ((-3) * bit a * bit s) + ((-3) * bit b * bit s) + ((3) * bit c * bit s) + ((3) * bit s)
def olderRequiredTable02Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.linear 1 1, QTerm.product 1 0 1, QTerm.product (-1) 0 2, QTerm.product (-1) 1 2, QTerm.product (-3) 0 3, QTerm.product (-3) 1 3, QTerm.product 3 2 3, QTerm.linear 3 3]
def olderRequiredTable02Qubo : Quadratic 4 := termsCompile olderRequiredTable02Terms

theorem olderRequiredTable02_literal_correct (a b c s : Bool) :
    olderRequiredTable02Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable02Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable02_literal_certificate :
    TernaryTableCertificate olderRequiredTable02Literal olderRequiredTable02Predicate olderRequiredTable02Witness := by decide

theorem olderRequiredTable02_predicate_mask (a b c : Bool) :
    olderRequiredTable02Predicate a b c = ternaryTruth 107 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable02_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable02Qubo) (ternaryTablePredicate olderRequiredTable02Predicate) := by
  exact ternary_table_encodes olderRequiredTable02_literal_correct olderRequiredTable02_literal_certificate

theorem olderRequiredTable02_witness (a b c : Bool) (h : olderRequiredTable02Predicate a b c = true) :
    olderRequiredTable02Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable02Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable02_literal_correct olderRequiredTable02_literal_certificate a b c h

theorem olderRequiredTable02_one_auxiliary : ternaryOneAuxiliary 107 := by
  exact ternary_table_one_auxiliary olderRequiredTable02_encodes olderRequiredTable02_predicate_mask

theorem olderRequiredTable02_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 107 := by
  exact ⟨olderRequiredTable02_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable02_coefficient_metrics :
    quboSupportSize olderRequiredTable02Qubo = 9 ∧
    quboCoefficientBound olderRequiredTable02Qubo = 3 ∧
    olderRequiredTable02Qubo.constant = 0 := by decide

theorem olderRequiredTable02_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable02Literal olderRequiredTable02Predicate olderRequiredTable02Witness := by decide

theorem olderRequiredTable02_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable02Qubo)
      (fun x => if olderRequiredTable02Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable02_literal_correct olderRequiredTable02_unit_cost_certificate

-- tbl:all3, literal row 3; truth mask 109.
def olderRequiredTable03Predicate (a b c : Bool) : Bool := (Bool.xor (a && c) ((!(a || c)) || b))
def olderRequiredTable03Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable03Literal (a b c s : Bool) : Int := ((1) * bit a) + ((1) * bit c) + ((2) * bit a * bit b) + ((-2) * bit a * bit c) + ((-1) * bit b * bit c) + ((-3) * bit a * bit s) + ((-3) * bit b * bit s) + ((3) * bit c * bit s) + ((3) * bit s)
def olderRequiredTable03Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.linear 1 2, QTerm.product 2 0 1, QTerm.product (-2) 0 2, QTerm.product (-1) 1 2, QTerm.product (-3) 0 3, QTerm.product (-3) 1 3, QTerm.product 3 2 3, QTerm.linear 3 3]
def olderRequiredTable03Qubo : Quadratic 4 := termsCompile olderRequiredTable03Terms

theorem olderRequiredTable03_literal_correct (a b c s : Bool) :
    olderRequiredTable03Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable03Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable03_literal_certificate :
    TernaryTableCertificate olderRequiredTable03Literal olderRequiredTable03Predicate olderRequiredTable03Witness := by decide

theorem olderRequiredTable03_predicate_mask (a b c : Bool) :
    olderRequiredTable03Predicate a b c = ternaryTruth 109 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable03_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable03Qubo) (ternaryTablePredicate olderRequiredTable03Predicate) := by
  exact ternary_table_encodes olderRequiredTable03_literal_correct olderRequiredTable03_literal_certificate

theorem olderRequiredTable03_witness (a b c : Bool) (h : olderRequiredTable03Predicate a b c = true) :
    olderRequiredTable03Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable03Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable03_literal_correct olderRequiredTable03_literal_certificate a b c h

theorem olderRequiredTable03_one_auxiliary : ternaryOneAuxiliary 109 := by
  exact ternary_table_one_auxiliary olderRequiredTable03_encodes olderRequiredTable03_predicate_mask

theorem olderRequiredTable03_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 109 := by
  exact ⟨olderRequiredTable03_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable03_coefficient_metrics :
    quboSupportSize olderRequiredTable03Qubo = 9 ∧
    quboCoefficientBound olderRequiredTable03Qubo = 3 ∧
    olderRequiredTable03Qubo.constant = 0 := by decide

theorem olderRequiredTable03_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable03Literal olderRequiredTable03Predicate olderRequiredTable03Witness := by decide

theorem olderRequiredTable03_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable03Qubo)
      (fun x => if olderRequiredTable03Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable03_literal_correct olderRequiredTable03_unit_cost_certificate

-- tbl:all3, literal row 4; truth mask 111.
def olderRequiredTable04Predicate (a b c : Bool) : Bool := ((!a) || (Bool.xor b c))
def olderRequiredTable04Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable04Literal (a b c s : Bool) : Int := ((1) * bit a) + ((1) * bit a * bit b) + ((-1) * bit a * bit c) + ((-2) * bit a * bit s) + ((-2) * bit b * bit s) + ((2) * bit c * bit s) + ((2) * bit s)
def olderRequiredTable04Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.product 1 0 1, QTerm.product (-1) 0 2, QTerm.product (-2) 0 3, QTerm.product (-2) 1 3, QTerm.product 2 2 3, QTerm.linear 2 3]
def olderRequiredTable04Qubo : Quadratic 4 := termsCompile olderRequiredTable04Terms

theorem olderRequiredTable04_literal_correct (a b c s : Bool) :
    olderRequiredTable04Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable04Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable04_literal_certificate :
    TernaryTableCertificate olderRequiredTable04Literal olderRequiredTable04Predicate olderRequiredTable04Witness := by decide

theorem olderRequiredTable04_predicate_mask (a b c : Bool) :
    olderRequiredTable04Predicate a b c = ternaryTruth 111 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable04_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable04Qubo) (ternaryTablePredicate olderRequiredTable04Predicate) := by
  exact ternary_table_encodes olderRequiredTable04_literal_correct olderRequiredTable04_literal_certificate

theorem olderRequiredTable04_witness (a b c : Bool) (h : olderRequiredTable04Predicate a b c = true) :
    olderRequiredTable04Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable04Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable04_literal_correct olderRequiredTable04_literal_certificate a b c h

theorem olderRequiredTable04_one_auxiliary : ternaryOneAuxiliary 111 := by
  exact ternary_table_one_auxiliary olderRequiredTable04_encodes olderRequiredTable04_predicate_mask

theorem olderRequiredTable04_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 111 := by
  exact ⟨olderRequiredTable04_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable04_coefficient_metrics :
    quboSupportSize olderRequiredTable04Qubo = 7 ∧
    quboCoefficientBound olderRequiredTable04Qubo = 2 ∧
    olderRequiredTable04Qubo.constant = 0 := by decide

theorem olderRequiredTable04_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable04Literal olderRequiredTable04Predicate olderRequiredTable04Witness := by decide

theorem olderRequiredTable04_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable04Qubo)
      (fun x => if olderRequiredTable04Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable04_literal_correct olderRequiredTable04_unit_cost_certificate

-- tbl:all3, literal row 5; truth mask 121.
def olderRequiredTable05Predicate (a b c : Bool) : Bool := (!(Bool.xor (Bool.xor a c) ((!((!a) || c)) || b)))
def olderRequiredTable05Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable05Literal (a b c s : Bool) : Int := ((1) * bit b) + ((1) * bit c) + ((2) * bit a * bit b) + ((-1) * bit a * bit c) + ((-2) * bit b * bit c) + ((-3) * bit a * bit s) + ((-3) * bit b * bit s) + ((3) * bit c * bit s) + ((3) * bit s)
def olderRequiredTable05Terms : List (QTerm 4) := [QTerm.linear 1 1, QTerm.linear 1 2, QTerm.product 2 0 1, QTerm.product (-1) 0 2, QTerm.product (-2) 1 2, QTerm.product (-3) 0 3, QTerm.product (-3) 1 3, QTerm.product 3 2 3, QTerm.linear 3 3]
def olderRequiredTable05Qubo : Quadratic 4 := termsCompile olderRequiredTable05Terms

theorem olderRequiredTable05_literal_correct (a b c s : Bool) :
    olderRequiredTable05Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable05Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable05_literal_certificate :
    TernaryTableCertificate olderRequiredTable05Literal olderRequiredTable05Predicate olderRequiredTable05Witness := by decide

theorem olderRequiredTable05_predicate_mask (a b c : Bool) :
    olderRequiredTable05Predicate a b c = ternaryTruth 121 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable05_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable05Qubo) (ternaryTablePredicate olderRequiredTable05Predicate) := by
  exact ternary_table_encodes olderRequiredTable05_literal_correct olderRequiredTable05_literal_certificate

theorem olderRequiredTable05_witness (a b c : Bool) (h : olderRequiredTable05Predicate a b c = true) :
    olderRequiredTable05Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable05Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable05_literal_correct olderRequiredTable05_literal_certificate a b c h

theorem olderRequiredTable05_one_auxiliary : ternaryOneAuxiliary 121 := by
  exact ternary_table_one_auxiliary olderRequiredTable05_encodes olderRequiredTable05_predicate_mask

theorem olderRequiredTable05_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 121 := by
  exact ⟨olderRequiredTable05_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable05_coefficient_metrics :
    quboSupportSize olderRequiredTable05Qubo = 9 ∧
    quboCoefficientBound olderRequiredTable05Qubo = 3 ∧
    olderRequiredTable05Qubo.constant = 0 := by decide

theorem olderRequiredTable05_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable05Literal olderRequiredTable05Predicate olderRequiredTable05Witness := by decide

theorem olderRequiredTable05_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable05Qubo)
      (fun x => if olderRequiredTable05Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable05_literal_correct olderRequiredTable05_unit_cost_certificate

-- tbl:all3, literal row 6; truth mask 123.
def olderRequiredTable06Predicate (a b c : Bool) : Bool := ((!b) || (Bool.xor a c))
def olderRequiredTable06Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable06Literal (a b c s : Bool) : Int := ((1) * bit b) + ((1) * bit a * bit b) + ((-1) * bit b * bit c) + ((-2) * bit a * bit s) + ((-2) * bit b * bit s) + ((2) * bit c * bit s) + ((2) * bit s)
def olderRequiredTable06Terms : List (QTerm 4) := [QTerm.linear 1 1, QTerm.product 1 0 1, QTerm.product (-1) 1 2, QTerm.product (-2) 0 3, QTerm.product (-2) 1 3, QTerm.product 2 2 3, QTerm.linear 2 3]
def olderRequiredTable06Qubo : Quadratic 4 := termsCompile olderRequiredTable06Terms

theorem olderRequiredTable06_literal_correct (a b c s : Bool) :
    olderRequiredTable06Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable06Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable06_literal_certificate :
    TernaryTableCertificate olderRequiredTable06Literal olderRequiredTable06Predicate olderRequiredTable06Witness := by decide

theorem olderRequiredTable06_predicate_mask (a b c : Bool) :
    olderRequiredTable06Predicate a b c = ternaryTruth 123 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable06_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable06Qubo) (ternaryTablePredicate olderRequiredTable06Predicate) := by
  exact ternary_table_encodes olderRequiredTable06_literal_correct olderRequiredTable06_literal_certificate

theorem olderRequiredTable06_witness (a b c : Bool) (h : olderRequiredTable06Predicate a b c = true) :
    olderRequiredTable06Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable06Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable06_literal_correct olderRequiredTable06_literal_certificate a b c h

theorem olderRequiredTable06_one_auxiliary : ternaryOneAuxiliary 123 := by
  exact ternary_table_one_auxiliary olderRequiredTable06_encodes olderRequiredTable06_predicate_mask

theorem olderRequiredTable06_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 123 := by
  exact ⟨olderRequiredTable06_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable06_coefficient_metrics :
    quboSupportSize olderRequiredTable06Qubo = 7 ∧
    quboCoefficientBound olderRequiredTable06Qubo = 2 ∧
    olderRequiredTable06Qubo.constant = 0 := by decide

theorem olderRequiredTable06_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable06Literal olderRequiredTable06Predicate olderRequiredTable06Witness := by decide

theorem olderRequiredTable06_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable06Qubo)
      (fun x => if olderRequiredTable06Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable06_literal_correct olderRequiredTable06_unit_cost_certificate

-- tbl:all3, literal row 7; truth mask 125.
def olderRequiredTable07Predicate (a b c : Bool) : Bool := ((!c) || (Bool.xor a b))
def olderRequiredTable07Witness (a b c : Bool) : Bool := (a && (!b))
def olderRequiredTable07Literal (a b c s : Bool) : Int := ((1) * bit c) + ((1) * bit a * bit c) + ((-1) * bit b * bit c) + ((-2) * bit a * bit s) + ((2) * bit b * bit s) + ((-2) * bit c * bit s) + ((2) * bit s)
def olderRequiredTable07Terms : List (QTerm 4) := [QTerm.linear 1 2, QTerm.product 1 0 2, QTerm.product (-1) 1 2, QTerm.product (-2) 0 3, QTerm.product 2 1 3, QTerm.product (-2) 2 3, QTerm.linear 2 3]
def olderRequiredTable07Qubo : Quadratic 4 := termsCompile olderRequiredTable07Terms

theorem olderRequiredTable07_literal_correct (a b c s : Bool) :
    olderRequiredTable07Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable07Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable07_literal_certificate :
    TernaryTableCertificate olderRequiredTable07Literal olderRequiredTable07Predicate olderRequiredTable07Witness := by decide

theorem olderRequiredTable07_predicate_mask (a b c : Bool) :
    olderRequiredTable07Predicate a b c = ternaryTruth 125 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable07_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable07Qubo) (ternaryTablePredicate olderRequiredTable07Predicate) := by
  exact ternary_table_encodes olderRequiredTable07_literal_correct olderRequiredTable07_literal_certificate

theorem olderRequiredTable07_witness (a b c : Bool) (h : olderRequiredTable07Predicate a b c = true) :
    olderRequiredTable07Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable07Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable07_literal_correct olderRequiredTable07_literal_certificate a b c h

theorem olderRequiredTable07_one_auxiliary : ternaryOneAuxiliary 125 := by
  exact ternary_table_one_auxiliary olderRequiredTable07_encodes olderRequiredTable07_predicate_mask

theorem olderRequiredTable07_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 125 := by
  exact ⟨olderRequiredTable07_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable07_coefficient_metrics :
    quboSupportSize olderRequiredTable07Qubo = 7 ∧
    quboCoefficientBound olderRequiredTable07Qubo = 2 ∧
    olderRequiredTable07Qubo.constant = 0 := by decide

theorem olderRequiredTable07_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable07Literal olderRequiredTable07Predicate olderRequiredTable07Witness := by decide

theorem olderRequiredTable07_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable07Qubo)
      (fun x => if olderRequiredTable07Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable07_literal_correct olderRequiredTable07_unit_cost_certificate

-- tbl:all3, literal row 8; truth mask 127.
def olderRequiredTable08Predicate (a b c : Bool) : Bool := (!((a && b) && c))
def olderRequiredTable08Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable08Literal (a b c s : Bool) : Int := ((1) * bit a * bit b) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((1) * bit c * bit s) + ((1) * bit s)
def olderRequiredTable08Terms : List (QTerm 4) := [QTerm.product 1 0 1, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product 1 2 3, QTerm.linear 1 3]
def olderRequiredTable08Qubo : Quadratic 4 := termsCompile olderRequiredTable08Terms

theorem olderRequiredTable08_literal_correct (a b c s : Bool) :
    olderRequiredTable08Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable08Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable08_literal_certificate :
    TernaryTableCertificate olderRequiredTable08Literal olderRequiredTable08Predicate olderRequiredTable08Witness := by decide

theorem olderRequiredTable08_predicate_mask (a b c : Bool) :
    olderRequiredTable08Predicate a b c = ternaryTruth 127 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable08_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable08Qubo) (ternaryTablePredicate olderRequiredTable08Predicate) := by
  exact ternary_table_encodes olderRequiredTable08_literal_correct olderRequiredTable08_literal_certificate

theorem olderRequiredTable08_witness (a b c : Bool) (h : olderRequiredTable08Predicate a b c = true) :
    olderRequiredTable08Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable08Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable08_literal_correct olderRequiredTable08_literal_certificate a b c h

theorem olderRequiredTable08_one_auxiliary : ternaryOneAuxiliary 127 := by
  exact ternary_table_one_auxiliary olderRequiredTable08_encodes olderRequiredTable08_predicate_mask

theorem olderRequiredTable08_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 127 := by
  exact ⟨olderRequiredTable08_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable08_coefficient_metrics :
    quboSupportSize olderRequiredTable08Qubo = 5 ∧
    quboCoefficientBound olderRequiredTable08Qubo = 1 ∧
    olderRequiredTable08Qubo.constant = 0 := by decide

theorem olderRequiredTable08_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable08Literal olderRequiredTable08Predicate olderRequiredTable08Witness := by decide

theorem olderRequiredTable08_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable08Qubo)
      (fun x => if olderRequiredTable08Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable08_literal_correct olderRequiredTable08_unit_cost_certificate

-- tbl:all3, literal row 9; truth mask 150.
def olderRequiredTable09Predicate (a b c : Bool) : Bool := (Bool.xor (Bool.xor a b) c)
def olderRequiredTable09Witness (a b c : Bool) : Bool := (a || b)
def olderRequiredTable09Literal (a b c s : Bool) : Int := ((3) * bit a) + ((3) * bit b) + ((-1) * bit c) + ((2) * bit a * bit b) + ((-2) * bit a * bit c) + ((-2) * bit b * bit c) + ((-4) * bit a * bit s) + ((-4) * bit b * bit s) + ((4) * bit c * bit s) + (1)
def olderRequiredTable09Terms : List (QTerm 4) := [QTerm.linear 3 0, QTerm.linear 3 1, QTerm.linear (-1) 2, QTerm.product 2 0 1, QTerm.product (-2) 0 2, QTerm.product (-2) 1 2, QTerm.product (-4) 0 3, QTerm.product (-4) 1 3, QTerm.product 4 2 3, QTerm.constant 1]
def olderRequiredTable09Qubo : Quadratic 4 := termsCompile olderRequiredTable09Terms

theorem olderRequiredTable09_literal_correct (a b c s : Bool) :
    olderRequiredTable09Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable09Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable09_literal_certificate :
    TernaryTableCertificate olderRequiredTable09Literal olderRequiredTable09Predicate olderRequiredTable09Witness := by decide

theorem olderRequiredTable09_predicate_mask (a b c : Bool) :
    olderRequiredTable09Predicate a b c = ternaryTruth 150 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable09_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable09Qubo) (ternaryTablePredicate olderRequiredTable09Predicate) := by
  exact ternary_table_encodes olderRequiredTable09_literal_correct olderRequiredTable09_literal_certificate

theorem olderRequiredTable09_witness (a b c : Bool) (h : olderRequiredTable09Predicate a b c = true) :
    olderRequiredTable09Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable09Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable09_literal_correct olderRequiredTable09_literal_certificate a b c h

theorem olderRequiredTable09_one_auxiliary : ternaryOneAuxiliary 150 := by
  exact ternary_table_one_auxiliary olderRequiredTable09_encodes olderRequiredTable09_predicate_mask

theorem olderRequiredTable09_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 150 := by
  exact ⟨olderRequiredTable09_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable09_coefficient_metrics :
    quboSupportSize olderRequiredTable09Qubo = 9 ∧
    quboCoefficientBound olderRequiredTable09Qubo = 4 ∧
    olderRequiredTable09Qubo.constant = 1 := by decide

theorem olderRequiredTable09_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable09Literal olderRequiredTable09Predicate olderRequiredTable09Witness := by decide

theorem olderRequiredTable09_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable09Qubo)
      (fun x => if olderRequiredTable09Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable09_literal_correct olderRequiredTable09_unit_cost_certificate

-- tbl:all3, literal row 10; truth mask 151.
def olderRequiredTable10Predicate (a b c : Bool) : Bool := (!(Bool.xor (a && c) (b && (a || c))))
def olderRequiredTable10Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable10Literal (a b c s : Bool) : Int := ((1) * bit a * bit b) + ((1) * bit a * bit c) + ((1) * bit b * bit c) + ((-3) * bit a * bit s) + ((-3) * bit b * bit s) + ((-3) * bit c * bit s) + ((6) * bit s)
def olderRequiredTable10Terms : List (QTerm 4) := [QTerm.product 1 0 1, QTerm.product 1 0 2, QTerm.product 1 1 2, QTerm.product (-3) 0 3, QTerm.product (-3) 1 3, QTerm.product (-3) 2 3, QTerm.linear 6 3]
def olderRequiredTable10Qubo : Quadratic 4 := termsCompile olderRequiredTable10Terms

theorem olderRequiredTable10_literal_correct (a b c s : Bool) :
    olderRequiredTable10Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable10Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable10_literal_certificate :
    TernaryTableCertificate olderRequiredTable10Literal olderRequiredTable10Predicate olderRequiredTable10Witness := by decide

theorem olderRequiredTable10_predicate_mask (a b c : Bool) :
    olderRequiredTable10Predicate a b c = ternaryTruth 151 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable10_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable10Qubo) (ternaryTablePredicate olderRequiredTable10Predicate) := by
  exact ternary_table_encodes olderRequiredTable10_literal_correct olderRequiredTable10_literal_certificate

theorem olderRequiredTable10_witness (a b c : Bool) (h : olderRequiredTable10Predicate a b c = true) :
    olderRequiredTable10Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable10Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable10_literal_correct olderRequiredTable10_literal_certificate a b c h

theorem olderRequiredTable10_one_auxiliary : ternaryOneAuxiliary 151 := by
  exact ternary_table_one_auxiliary olderRequiredTable10_encodes olderRequiredTable10_predicate_mask

theorem olderRequiredTable10_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 151 := by
  exact ⟨olderRequiredTable10_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable10_coefficient_metrics :
    quboSupportSize olderRequiredTable10Qubo = 7 ∧
    quboCoefficientBound olderRequiredTable10Qubo = 6 ∧
    olderRequiredTable10Qubo.constant = 0 := by decide

theorem olderRequiredTable10_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable10Literal olderRequiredTable10Predicate olderRequiredTable10Witness := by decide

theorem olderRequiredTable10_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable10Qubo)
      (fun x => if olderRequiredTable10Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable10_literal_correct olderRequiredTable10_unit_cost_certificate

-- tbl:all3, literal row 11; truth mask 158.
def olderRequiredTable11Predicate (a b c : Bool) : Bool := (Bool.xor (Bool.xor a c) (b && ((!c) || a)))
def olderRequiredTable11Witness (a b c : Bool) : Bool := (a || b)
def olderRequiredTable11Literal (a b c s : Bool) : Int := ((2) * bit a) + ((2) * bit b) + ((-1) * bit c) + ((2) * bit a * bit b) + ((-1) * bit a * bit c) + ((-2) * bit b * bit c) + ((-3) * bit a * bit s) + ((-3) * bit b * bit s) + ((3) * bit c * bit s) + (1)
def olderRequiredTable11Terms : List (QTerm 4) := [QTerm.linear 2 0, QTerm.linear 2 1, QTerm.linear (-1) 2, QTerm.product 2 0 1, QTerm.product (-1) 0 2, QTerm.product (-2) 1 2, QTerm.product (-3) 0 3, QTerm.product (-3) 1 3, QTerm.product 3 2 3, QTerm.constant 1]
def olderRequiredTable11Qubo : Quadratic 4 := termsCompile olderRequiredTable11Terms

theorem olderRequiredTable11_literal_correct (a b c s : Bool) :
    olderRequiredTable11Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable11Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable11_literal_certificate :
    TernaryTableCertificate olderRequiredTable11Literal olderRequiredTable11Predicate olderRequiredTable11Witness := by decide

theorem olderRequiredTable11_predicate_mask (a b c : Bool) :
    olderRequiredTable11Predicate a b c = ternaryTruth 158 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable11_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable11Qubo) (ternaryTablePredicate olderRequiredTable11Predicate) := by
  exact ternary_table_encodes olderRequiredTable11_literal_correct olderRequiredTable11_literal_certificate

theorem olderRequiredTable11_witness (a b c : Bool) (h : olderRequiredTable11Predicate a b c = true) :
    olderRequiredTable11Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable11Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable11_literal_correct olderRequiredTable11_literal_certificate a b c h

theorem olderRequiredTable11_one_auxiliary : ternaryOneAuxiliary 158 := by
  exact ternary_table_one_auxiliary olderRequiredTable11_encodes olderRequiredTable11_predicate_mask

theorem olderRequiredTable11_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 158 := by
  exact ⟨olderRequiredTable11_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable11_coefficient_metrics :
    quboSupportSize olderRequiredTable11Qubo = 9 ∧
    quboCoefficientBound olderRequiredTable11Qubo = 3 ∧
    olderRequiredTable11Qubo.constant = 1 := by decide

theorem olderRequiredTable11_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable11Literal olderRequiredTable11Predicate olderRequiredTable11Witness := by decide

theorem olderRequiredTable11_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable11Qubo)
      (fun x => if olderRequiredTable11Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable11_literal_correct olderRequiredTable11_unit_cost_certificate

-- tbl:all3, literal row 12; truth mask 159.
def olderRequiredTable12Predicate (a b c : Bool) : Bool := ((!a) || (!(Bool.xor b c)))
def olderRequiredTable12Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable12Literal (a b c s : Bool) : Int := ((1) * bit a * bit b) + ((1) * bit a * bit c) + ((-2) * bit a * bit s) + ((-2) * bit b * bit s) + ((-2) * bit c * bit s) + ((4) * bit s)
def olderRequiredTable12Terms : List (QTerm 4) := [QTerm.product 1 0 1, QTerm.product 1 0 2, QTerm.product (-2) 0 3, QTerm.product (-2) 1 3, QTerm.product (-2) 2 3, QTerm.linear 4 3]
def olderRequiredTable12Qubo : Quadratic 4 := termsCompile olderRequiredTable12Terms

theorem olderRequiredTable12_literal_correct (a b c s : Bool) :
    olderRequiredTable12Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable12Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable12_literal_certificate :
    TernaryTableCertificate olderRequiredTable12Literal olderRequiredTable12Predicate olderRequiredTable12Witness := by decide

theorem olderRequiredTable12_predicate_mask (a b c : Bool) :
    olderRequiredTable12Predicate a b c = ternaryTruth 159 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable12_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable12Qubo) (ternaryTablePredicate olderRequiredTable12Predicate) := by
  exact ternary_table_encodes olderRequiredTable12_literal_correct olderRequiredTable12_literal_certificate

theorem olderRequiredTable12_witness (a b c : Bool) (h : olderRequiredTable12Predicate a b c = true) :
    olderRequiredTable12Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable12Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable12_literal_correct olderRequiredTable12_literal_certificate a b c h

theorem olderRequiredTable12_one_auxiliary : ternaryOneAuxiliary 159 := by
  exact ternary_table_one_auxiliary olderRequiredTable12_encodes olderRequiredTable12_predicate_mask

theorem olderRequiredTable12_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 159 := by
  exact ⟨olderRequiredTable12_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable12_coefficient_metrics :
    quboSupportSize olderRequiredTable12Qubo = 6 ∧
    quboCoefficientBound olderRequiredTable12Qubo = 4 ∧
    olderRequiredTable12Qubo.constant = 0 := by decide

theorem olderRequiredTable12_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable12Literal olderRequiredTable12Predicate olderRequiredTable12Witness := by decide

theorem olderRequiredTable12_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable12Qubo)
      (fun x => if olderRequiredTable12Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable12_literal_correct olderRequiredTable12_unit_cost_certificate

-- tbl:all3, literal row 13; truth mask 182.
def olderRequiredTable13Predicate (a b c : Bool) : Bool := ((a && c) || (Bool.xor b (a || c)))
def olderRequiredTable13Witness (a b c : Bool) : Bool := (a || b)
def olderRequiredTable13Literal (a b c s : Bool) : Int := ((2) * bit a) + ((2) * bit b) + ((-1) * bit c) + ((2) * bit a * bit b) + ((-2) * bit a * bit c) + ((-1) * bit b * bit c) + ((-3) * bit a * bit s) + ((-3) * bit b * bit s) + ((3) * bit c * bit s) + (1)
def olderRequiredTable13Terms : List (QTerm 4) := [QTerm.linear 2 0, QTerm.linear 2 1, QTerm.linear (-1) 2, QTerm.product 2 0 1, QTerm.product (-2) 0 2, QTerm.product (-1) 1 2, QTerm.product (-3) 0 3, QTerm.product (-3) 1 3, QTerm.product 3 2 3, QTerm.constant 1]
def olderRequiredTable13Qubo : Quadratic 4 := termsCompile olderRequiredTable13Terms

theorem olderRequiredTable13_literal_correct (a b c s : Bool) :
    olderRequiredTable13Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable13Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable13_literal_certificate :
    TernaryTableCertificate olderRequiredTable13Literal olderRequiredTable13Predicate olderRequiredTable13Witness := by decide

theorem olderRequiredTable13_predicate_mask (a b c : Bool) :
    olderRequiredTable13Predicate a b c = ternaryTruth 182 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable13_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable13Qubo) (ternaryTablePredicate olderRequiredTable13Predicate) := by
  exact ternary_table_encodes olderRequiredTable13_literal_correct olderRequiredTable13_literal_certificate

theorem olderRequiredTable13_witness (a b c : Bool) (h : olderRequiredTable13Predicate a b c = true) :
    olderRequiredTable13Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable13Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable13_literal_correct olderRequiredTable13_literal_certificate a b c h

theorem olderRequiredTable13_one_auxiliary : ternaryOneAuxiliary 182 := by
  exact ternary_table_one_auxiliary olderRequiredTable13_encodes olderRequiredTable13_predicate_mask

theorem olderRequiredTable13_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 182 := by
  exact ⟨olderRequiredTable13_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable13_coefficient_metrics :
    quboSupportSize olderRequiredTable13Qubo = 9 ∧
    quboCoefficientBound olderRequiredTable13Qubo = 3 ∧
    olderRequiredTable13Qubo.constant = 1 := by decide

theorem olderRequiredTable13_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable13Literal olderRequiredTable13Predicate olderRequiredTable13Witness := by decide

theorem olderRequiredTable13_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable13Qubo)
      (fun x => if olderRequiredTable13Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable13_literal_correct olderRequiredTable13_unit_cost_certificate

-- tbl:all3, literal row 14; truth mask 183.
def olderRequiredTable14Predicate (a b c : Bool) : Bool := (!((Bool.xor a c) && b))
def olderRequiredTable14Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable14Literal (a b c s : Bool) : Int := ((1) * bit a * bit b) + ((1) * bit b * bit c) + ((-2) * bit a * bit s) + ((-2) * bit b * bit s) + ((-2) * bit c * bit s) + ((4) * bit s)
def olderRequiredTable14Terms : List (QTerm 4) := [QTerm.product 1 0 1, QTerm.product 1 1 2, QTerm.product (-2) 0 3, QTerm.product (-2) 1 3, QTerm.product (-2) 2 3, QTerm.linear 4 3]
def olderRequiredTable14Qubo : Quadratic 4 := termsCompile olderRequiredTable14Terms

theorem olderRequiredTable14_literal_correct (a b c s : Bool) :
    olderRequiredTable14Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable14Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable14_literal_certificate :
    TernaryTableCertificate olderRequiredTable14Literal olderRequiredTable14Predicate olderRequiredTable14Witness := by decide

theorem olderRequiredTable14_predicate_mask (a b c : Bool) :
    olderRequiredTable14Predicate a b c = ternaryTruth 183 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable14_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable14Qubo) (ternaryTablePredicate olderRequiredTable14Predicate) := by
  exact ternary_table_encodes olderRequiredTable14_literal_correct olderRequiredTable14_literal_certificate

theorem olderRequiredTable14_witness (a b c : Bool) (h : olderRequiredTable14Predicate a b c = true) :
    olderRequiredTable14Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable14Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable14_literal_correct olderRequiredTable14_literal_certificate a b c h

theorem olderRequiredTable14_one_auxiliary : ternaryOneAuxiliary 183 := by
  exact ternary_table_one_auxiliary olderRequiredTable14_encodes olderRequiredTable14_predicate_mask

theorem olderRequiredTable14_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 183 := by
  exact ⟨olderRequiredTable14_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable14_coefficient_metrics :
    quboSupportSize olderRequiredTable14Qubo = 6 ∧
    quboCoefficientBound olderRequiredTable14Qubo = 4 ∧
    olderRequiredTable14Qubo.constant = 0 := by decide

theorem olderRequiredTable14_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable14Literal olderRequiredTable14Predicate olderRequiredTable14Witness := by decide

theorem olderRequiredTable14_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable14Qubo)
      (fun x => if olderRequiredTable14Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable14_literal_correct olderRequiredTable14_unit_cost_certificate

-- tbl:all3, literal row 15; truth mask 190.
def olderRequiredTable15Predicate (a b c : Bool) : Bool := ((Bool.xor a b) || c)
def olderRequiredTable15Witness (a b c : Bool) : Bool := (a && (!b))
def olderRequiredTable15Literal (a b c s : Bool) : Int := ((1) * bit a) + ((-1) * bit b) + ((-1) * bit c) + ((-1) * bit a * bit c) + ((1) * bit b * bit c) + ((-2) * bit a * bit s) + ((2) * bit b * bit s) + ((2) * bit c * bit s) + (1)
def olderRequiredTable15Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.linear (-1) 1, QTerm.linear (-1) 2, QTerm.product (-1) 0 2, QTerm.product 1 1 2, QTerm.product (-2) 0 3, QTerm.product 2 1 3, QTerm.product 2 2 3, QTerm.constant 1]
def olderRequiredTable15Qubo : Quadratic 4 := termsCompile olderRequiredTable15Terms

theorem olderRequiredTable15_literal_correct (a b c s : Bool) :
    olderRequiredTable15Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable15Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable15_literal_certificate :
    TernaryTableCertificate olderRequiredTable15Literal olderRequiredTable15Predicate olderRequiredTable15Witness := by decide

theorem olderRequiredTable15_predicate_mask (a b c : Bool) :
    olderRequiredTable15Predicate a b c = ternaryTruth 190 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable15_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable15Qubo) (ternaryTablePredicate olderRequiredTable15Predicate) := by
  exact ternary_table_encodes olderRequiredTable15_literal_correct olderRequiredTable15_literal_certificate

theorem olderRequiredTable15_witness (a b c : Bool) (h : olderRequiredTable15Predicate a b c = true) :
    olderRequiredTable15Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable15Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable15_literal_correct olderRequiredTable15_literal_certificate a b c h

theorem olderRequiredTable15_one_auxiliary : ternaryOneAuxiliary 190 := by
  exact ternary_table_one_auxiliary olderRequiredTable15_encodes olderRequiredTable15_predicate_mask

theorem olderRequiredTable15_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 190 := by
  exact ⟨olderRequiredTable15_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable15_coefficient_metrics :
    quboSupportSize olderRequiredTable15Qubo = 8 ∧
    quboCoefficientBound olderRequiredTable15Qubo = 2 ∧
    olderRequiredTable15Qubo.constant = 1 := by decide

theorem olderRequiredTable15_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable15Literal olderRequiredTable15Predicate olderRequiredTable15Witness := by decide

theorem olderRequiredTable15_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable15Qubo)
      (fun x => if olderRequiredTable15Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable15_literal_correct olderRequiredTable15_unit_cost_certificate

-- tbl:all3, literal row 16; truth mask 191.
def olderRequiredTable16Predicate (a b c : Bool) : Bool := ((!(a && b)) || c)
def olderRequiredTable16Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable16Literal (a b c s : Bool) : Int := ((1) * bit a * bit b) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((-1) * bit c * bit s) + ((2) * bit s)
def olderRequiredTable16Terms : List (QTerm 4) := [QTerm.product 1 0 1, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product (-1) 2 3, QTerm.linear 2 3]
def olderRequiredTable16Qubo : Quadratic 4 := termsCompile olderRequiredTable16Terms

theorem olderRequiredTable16_literal_correct (a b c s : Bool) :
    olderRequiredTable16Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable16Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable16_literal_certificate :
    TernaryTableCertificate olderRequiredTable16Literal olderRequiredTable16Predicate olderRequiredTable16Witness := by decide

theorem olderRequiredTable16_predicate_mask (a b c : Bool) :
    olderRequiredTable16Predicate a b c = ternaryTruth 191 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable16_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable16Qubo) (ternaryTablePredicate olderRequiredTable16Predicate) := by
  exact ternary_table_encodes olderRequiredTable16_literal_correct olderRequiredTable16_literal_certificate

theorem olderRequiredTable16_witness (a b c : Bool) (h : olderRequiredTable16Predicate a b c = true) :
    olderRequiredTable16Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable16Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable16_literal_correct olderRequiredTable16_literal_certificate a b c h

theorem olderRequiredTable16_one_auxiliary : ternaryOneAuxiliary 191 := by
  exact ternary_table_one_auxiliary olderRequiredTable16_encodes olderRequiredTable16_predicate_mask

theorem olderRequiredTable16_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 191 := by
  exact ⟨olderRequiredTable16_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable16_coefficient_metrics :
    quboSupportSize olderRequiredTable16Qubo = 5 ∧
    quboCoefficientBound olderRequiredTable16Qubo = 2 ∧
    olderRequiredTable16Qubo.constant = 0 := by decide

theorem olderRequiredTable16_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable16Literal olderRequiredTable16Predicate olderRequiredTable16Witness := by decide

theorem olderRequiredTable16_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable16Qubo)
      (fun x => if olderRequiredTable16Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable16_literal_correct olderRequiredTable16_unit_cost_certificate

-- tbl:all3, literal row 17; truth mask 214.
def olderRequiredTable17Predicate (a b c : Bool) : Bool := ((a && b) || (Bool.xor a (Bool.xor b c)))
def olderRequiredTable17Witness (a b c : Bool) : Bool := (a || b)
def olderRequiredTable17Literal (a b c s : Bool) : Int := ((2) * bit a) + ((2) * bit b) + ((-1) * bit c) + ((1) * bit a * bit b) + ((-1) * bit a * bit c) + ((-1) * bit b * bit c) + ((-3) * bit a * bit s) + ((-3) * bit b * bit s) + ((3) * bit c * bit s) + (1)
def olderRequiredTable17Terms : List (QTerm 4) := [QTerm.linear 2 0, QTerm.linear 2 1, QTerm.linear (-1) 2, QTerm.product 1 0 1, QTerm.product (-1) 0 2, QTerm.product (-1) 1 2, QTerm.product (-3) 0 3, QTerm.product (-3) 1 3, QTerm.product 3 2 3, QTerm.constant 1]
def olderRequiredTable17Qubo : Quadratic 4 := termsCompile olderRequiredTable17Terms

theorem olderRequiredTable17_literal_correct (a b c s : Bool) :
    olderRequiredTable17Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable17Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable17_literal_certificate :
    TernaryTableCertificate olderRequiredTable17Literal olderRequiredTable17Predicate olderRequiredTable17Witness := by decide

theorem olderRequiredTable17_predicate_mask (a b c : Bool) :
    olderRequiredTable17Predicate a b c = ternaryTruth 214 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable17_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable17Qubo) (ternaryTablePredicate olderRequiredTable17Predicate) := by
  exact ternary_table_encodes olderRequiredTable17_literal_correct olderRequiredTable17_literal_certificate

theorem olderRequiredTable17_witness (a b c : Bool) (h : olderRequiredTable17Predicate a b c = true) :
    olderRequiredTable17Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable17Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable17_literal_correct olderRequiredTable17_literal_certificate a b c h

theorem olderRequiredTable17_one_auxiliary : ternaryOneAuxiliary 214 := by
  exact ternary_table_one_auxiliary olderRequiredTable17_encodes olderRequiredTable17_predicate_mask

theorem olderRequiredTable17_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 214 := by
  exact ⟨olderRequiredTable17_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable17_coefficient_metrics :
    quboSupportSize olderRequiredTable17Qubo = 9 ∧
    quboCoefficientBound olderRequiredTable17Qubo = 3 ∧
    olderRequiredTable17Qubo.constant = 1 := by decide

theorem olderRequiredTable17_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable17Literal olderRequiredTable17Predicate olderRequiredTable17Witness := by decide

theorem olderRequiredTable17_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable17Qubo)
      (fun x => if olderRequiredTable17Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable17_literal_correct olderRequiredTable17_unit_cost_certificate

-- tbl:all3, literal row 18; truth mask 215.
def olderRequiredTable18Predicate (a b c : Bool) : Bool := (!((Bool.xor a b) && c))
def olderRequiredTable18Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable18Literal (a b c s : Bool) : Int := ((1) * bit a * bit c) + ((1) * bit b * bit c) + ((-2) * bit a * bit s) + ((-2) * bit b * bit s) + ((-2) * bit c * bit s) + ((4) * bit s)
def olderRequiredTable18Terms : List (QTerm 4) := [QTerm.product 1 0 2, QTerm.product 1 1 2, QTerm.product (-2) 0 3, QTerm.product (-2) 1 3, QTerm.product (-2) 2 3, QTerm.linear 4 3]
def olderRequiredTable18Qubo : Quadratic 4 := termsCompile olderRequiredTable18Terms

theorem olderRequiredTable18_literal_correct (a b c s : Bool) :
    olderRequiredTable18Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable18Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable18_literal_certificate :
    TernaryTableCertificate olderRequiredTable18Literal olderRequiredTable18Predicate olderRequiredTable18Witness := by decide

theorem olderRequiredTable18_predicate_mask (a b c : Bool) :
    olderRequiredTable18Predicate a b c = ternaryTruth 215 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable18_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable18Qubo) (ternaryTablePredicate olderRequiredTable18Predicate) := by
  exact ternary_table_encodes olderRequiredTable18_literal_correct olderRequiredTable18_literal_certificate

theorem olderRequiredTable18_witness (a b c : Bool) (h : olderRequiredTable18Predicate a b c = true) :
    olderRequiredTable18Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable18Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable18_literal_correct olderRequiredTable18_literal_certificate a b c h

theorem olderRequiredTable18_one_auxiliary : ternaryOneAuxiliary 215 := by
  exact ternary_table_one_auxiliary olderRequiredTable18_encodes olderRequiredTable18_predicate_mask

theorem olderRequiredTable18_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 215 := by
  exact ⟨olderRequiredTable18_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable18_coefficient_metrics :
    quboSupportSize olderRequiredTable18Qubo = 6 ∧
    quboCoefficientBound olderRequiredTable18Qubo = 4 ∧
    olderRequiredTable18Qubo.constant = 0 := by decide

theorem olderRequiredTable18_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable18Literal olderRequiredTable18Predicate olderRequiredTable18Witness := by decide

theorem olderRequiredTable18_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable18Qubo)
      (fun x => if olderRequiredTable18Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable18_literal_correct olderRequiredTable18_unit_cost_certificate

-- tbl:all3, literal row 19; truth mask 222.
def olderRequiredTable19Predicate (a b c : Bool) : Bool := (b || (Bool.xor a c))
def olderRequiredTable19Witness (a b c : Bool) : Bool := (a || b)
def olderRequiredTable19Literal (a b c s : Bool) : Int := ((1) * bit a) + ((1) * bit b) + ((-1) * bit c) + ((1) * bit a * bit b) + ((-1) * bit b * bit c) + ((-2) * bit a * bit s) + ((-2) * bit b * bit s) + ((2) * bit c * bit s) + (1)
def olderRequiredTable19Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.linear 1 1, QTerm.linear (-1) 2, QTerm.product 1 0 1, QTerm.product (-1) 1 2, QTerm.product (-2) 0 3, QTerm.product (-2) 1 3, QTerm.product 2 2 3, QTerm.constant 1]
def olderRequiredTable19Qubo : Quadratic 4 := termsCompile olderRequiredTable19Terms

theorem olderRequiredTable19_literal_correct (a b c s : Bool) :
    olderRequiredTable19Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable19Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable19_literal_certificate :
    TernaryTableCertificate olderRequiredTable19Literal olderRequiredTable19Predicate olderRequiredTable19Witness := by decide

theorem olderRequiredTable19_predicate_mask (a b c : Bool) :
    olderRequiredTable19Predicate a b c = ternaryTruth 222 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable19_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable19Qubo) (ternaryTablePredicate olderRequiredTable19Predicate) := by
  exact ternary_table_encodes olderRequiredTable19_literal_correct olderRequiredTable19_literal_certificate

theorem olderRequiredTable19_witness (a b c : Bool) (h : olderRequiredTable19Predicate a b c = true) :
    olderRequiredTable19Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable19Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable19_literal_correct olderRequiredTable19_literal_certificate a b c h

theorem olderRequiredTable19_one_auxiliary : ternaryOneAuxiliary 222 := by
  exact ternary_table_one_auxiliary olderRequiredTable19_encodes olderRequiredTable19_predicate_mask

theorem olderRequiredTable19_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 222 := by
  exact ⟨olderRequiredTable19_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable19_coefficient_metrics :
    quboSupportSize olderRequiredTable19Qubo = 8 ∧
    quboCoefficientBound olderRequiredTable19Qubo = 2 ∧
    olderRequiredTable19Qubo.constant = 1 := by decide

theorem olderRequiredTable19_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable19Literal olderRequiredTable19Predicate olderRequiredTable19Witness := by decide

theorem olderRequiredTable19_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable19Qubo)
      (fun x => if olderRequiredTable19Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable19_literal_correct olderRequiredTable19_unit_cost_certificate

-- tbl:all3, literal row 20; truth mask 223.
def olderRequiredTable20Predicate (a b c : Bool) : Bool := ((!(a && c)) || b)
def olderRequiredTable20Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable20Literal (a b c s : Bool) : Int := ((1) * bit a * bit c) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((-1) * bit c * bit s) + ((2) * bit s)
def olderRequiredTable20Terms : List (QTerm 4) := [QTerm.product 1 0 2, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product (-1) 2 3, QTerm.linear 2 3]
def olderRequiredTable20Qubo : Quadratic 4 := termsCompile olderRequiredTable20Terms

theorem olderRequiredTable20_literal_correct (a b c s : Bool) :
    olderRequiredTable20Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable20Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable20_literal_certificate :
    TernaryTableCertificate olderRequiredTable20Literal olderRequiredTable20Predicate olderRequiredTable20Witness := by decide

theorem olderRequiredTable20_predicate_mask (a b c : Bool) :
    olderRequiredTable20Predicate a b c = ternaryTruth 223 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable20_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable20Qubo) (ternaryTablePredicate olderRequiredTable20Predicate) := by
  exact ternary_table_encodes olderRequiredTable20_literal_correct olderRequiredTable20_literal_certificate

theorem olderRequiredTable20_witness (a b c : Bool) (h : olderRequiredTable20Predicate a b c = true) :
    olderRequiredTable20Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable20Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable20_literal_correct olderRequiredTable20_literal_certificate a b c h

theorem olderRequiredTable20_one_auxiliary : ternaryOneAuxiliary 223 := by
  exact ternary_table_one_auxiliary olderRequiredTable20_encodes olderRequiredTable20_predicate_mask

theorem olderRequiredTable20_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 223 := by
  exact ⟨olderRequiredTable20_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable20_coefficient_metrics :
    quboSupportSize olderRequiredTable20Qubo = 5 ∧
    quboCoefficientBound olderRequiredTable20Qubo = 2 ∧
    olderRequiredTable20Qubo.constant = 0 := by decide

theorem olderRequiredTable20_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable20Literal olderRequiredTable20Predicate olderRequiredTable20Witness := by decide

theorem olderRequiredTable20_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable20Qubo)
      (fun x => if olderRequiredTable20Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable20_literal_correct olderRequiredTable20_unit_cost_certificate

-- tbl:all3, literal row 21; truth mask 233.
def olderRequiredTable21Predicate (a b c : Bool) : Bool := ((!(Bool.xor b (a || c))) || (a && c))
def olderRequiredTable21Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable21Literal (a b c s : Bool) : Int := ((1) * bit a) + ((1) * bit b) + ((1) * bit c) + ((1) * bit a * bit b) + ((-2) * bit a * bit c) + ((-2) * bit b * bit c) + ((-3) * bit a * bit s) + ((-3) * bit b * bit s) + ((3) * bit c * bit s) + ((3) * bit s)
def olderRequiredTable21Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.linear 1 1, QTerm.linear 1 2, QTerm.product 1 0 1, QTerm.product (-2) 0 2, QTerm.product (-2) 1 2, QTerm.product (-3) 0 3, QTerm.product (-3) 1 3, QTerm.product 3 2 3, QTerm.linear 3 3]
def olderRequiredTable21Qubo : Quadratic 4 := termsCompile olderRequiredTable21Terms

theorem olderRequiredTable21_literal_correct (a b c s : Bool) :
    olderRequiredTable21Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable21Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable21_literal_certificate :
    TernaryTableCertificate olderRequiredTable21Literal olderRequiredTable21Predicate olderRequiredTable21Witness := by decide

theorem olderRequiredTable21_predicate_mask (a b c : Bool) :
    olderRequiredTable21Predicate a b c = ternaryTruth 233 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable21_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable21Qubo) (ternaryTablePredicate olderRequiredTable21Predicate) := by
  exact ternary_table_encodes olderRequiredTable21_literal_correct olderRequiredTable21_literal_certificate

theorem olderRequiredTable21_witness (a b c : Bool) (h : olderRequiredTable21Predicate a b c = true) :
    olderRequiredTable21Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable21Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable21_literal_correct olderRequiredTable21_literal_certificate a b c h

theorem olderRequiredTable21_one_auxiliary : ternaryOneAuxiliary 233 := by
  exact ternary_table_one_auxiliary olderRequiredTable21_encodes olderRequiredTable21_predicate_mask

theorem olderRequiredTable21_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 233 := by
  exact ⟨olderRequiredTable21_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable21_coefficient_metrics :
    quboSupportSize olderRequiredTable21Qubo = 10 ∧
    quboCoefficientBound olderRequiredTable21Qubo = 3 ∧
    olderRequiredTable21Qubo.constant = 0 := by decide

theorem olderRequiredTable21_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable21Literal olderRequiredTable21Predicate olderRequiredTable21Witness := by decide

theorem olderRequiredTable21_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable21Qubo)
      (fun x => if olderRequiredTable21Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable21_literal_correct olderRequiredTable21_unit_cost_certificate

-- tbl:all3, literal row 22; truth mask 235.
def olderRequiredTable22Predicate (a b c : Bool) : Bool := ((!(Bool.xor a b)) || c)
def olderRequiredTable22Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable22Literal (a b c s : Bool) : Int := ((1) * bit a) + ((1) * bit b) + ((-1) * bit a * bit c) + ((-1) * bit b * bit c) + ((-2) * bit a * bit s) + ((-2) * bit b * bit s) + ((2) * bit c * bit s) + ((2) * bit s)
def olderRequiredTable22Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.linear 1 1, QTerm.product (-1) 0 2, QTerm.product (-1) 1 2, QTerm.product (-2) 0 3, QTerm.product (-2) 1 3, QTerm.product 2 2 3, QTerm.linear 2 3]
def olderRequiredTable22Qubo : Quadratic 4 := termsCompile olderRequiredTable22Terms

theorem olderRequiredTable22_literal_correct (a b c s : Bool) :
    olderRequiredTable22Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable22Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable22_literal_certificate :
    TernaryTableCertificate olderRequiredTable22Literal olderRequiredTable22Predicate olderRequiredTable22Witness := by decide

theorem olderRequiredTable22_predicate_mask (a b c : Bool) :
    olderRequiredTable22Predicate a b c = ternaryTruth 235 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable22_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable22Qubo) (ternaryTablePredicate olderRequiredTable22Predicate) := by
  exact ternary_table_encodes olderRequiredTable22_literal_correct olderRequiredTable22_literal_certificate

theorem olderRequiredTable22_witness (a b c : Bool) (h : olderRequiredTable22Predicate a b c = true) :
    olderRequiredTable22Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable22Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable22_literal_correct olderRequiredTable22_literal_certificate a b c h

theorem olderRequiredTable22_one_auxiliary : ternaryOneAuxiliary 235 := by
  exact ternary_table_one_auxiliary olderRequiredTable22_encodes olderRequiredTable22_predicate_mask

theorem olderRequiredTable22_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 235 := by
  exact ⟨olderRequiredTable22_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable22_coefficient_metrics :
    quboSupportSize olderRequiredTable22Qubo = 8 ∧
    quboCoefficientBound olderRequiredTable22Qubo = 2 ∧
    olderRequiredTable22Qubo.constant = 0 := by decide

theorem olderRequiredTable22_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable22Literal olderRequiredTable22Predicate olderRequiredTable22Witness := by decide

theorem olderRequiredTable22_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable22Qubo)
      (fun x => if olderRequiredTable22Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable22_literal_correct olderRequiredTable22_unit_cost_certificate

-- tbl:all3, literal row 23; truth mask 237.
def olderRequiredTable23Predicate (a b c : Bool) : Bool := (b || (!(Bool.xor a c)))
def olderRequiredTable23Witness (a b c : Bool) : Bool := (a || b)
def olderRequiredTable23Literal (a b c s : Bool) : Int := ((1) * bit a) + ((1) * bit c) + ((1) * bit a * bit b) + ((1) * bit b * bit c) + ((-2) * bit a * bit s) + ((-2) * bit b * bit s) + ((-2) * bit c * bit s) + ((2) * bit s)
def olderRequiredTable23Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.linear 1 2, QTerm.product 1 0 1, QTerm.product 1 1 2, QTerm.product (-2) 0 3, QTerm.product (-2) 1 3, QTerm.product (-2) 2 3, QTerm.linear 2 3]
def olderRequiredTable23Qubo : Quadratic 4 := termsCompile olderRequiredTable23Terms

theorem olderRequiredTable23_literal_correct (a b c s : Bool) :
    olderRequiredTable23Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable23Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable23_literal_certificate :
    TernaryTableCertificate olderRequiredTable23Literal olderRequiredTable23Predicate olderRequiredTable23Witness := by decide

theorem olderRequiredTable23_predicate_mask (a b c : Bool) :
    olderRequiredTable23Predicate a b c = ternaryTruth 237 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable23_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable23Qubo) (ternaryTablePredicate olderRequiredTable23Predicate) := by
  exact ternary_table_encodes olderRequiredTable23_literal_correct olderRequiredTable23_literal_certificate

theorem olderRequiredTable23_witness (a b c : Bool) (h : olderRequiredTable23Predicate a b c = true) :
    olderRequiredTable23Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable23Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable23_literal_correct olderRequiredTable23_literal_certificate a b c h

theorem olderRequiredTable23_one_auxiliary : ternaryOneAuxiliary 237 := by
  exact ternary_table_one_auxiliary olderRequiredTable23_encodes olderRequiredTable23_predicate_mask

theorem olderRequiredTable23_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 237 := by
  exact ⟨olderRequiredTable23_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable23_coefficient_metrics :
    quboSupportSize olderRequiredTable23Qubo = 8 ∧
    quboCoefficientBound olderRequiredTable23Qubo = 2 ∧
    olderRequiredTable23Qubo.constant = 0 := by decide

theorem olderRequiredTable23_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable23Literal olderRequiredTable23Predicate olderRequiredTable23Witness := by decide

theorem olderRequiredTable23_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable23Qubo)
      (fun x => if olderRequiredTable23Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable23_literal_correct olderRequiredTable23_unit_cost_certificate

-- tbl:all3, literal row 24; truth mask 239.
def olderRequiredTable24Predicate (a b c : Bool) : Bool := (b || ((!a) || c))
def olderRequiredTable24Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable24Literal (a b c s : Bool) : Int := ((1) * bit a) + ((-1) * bit a * bit c) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((1) * bit c * bit s) + ((1) * bit s)
def olderRequiredTable24Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.product (-1) 0 2, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product 1 2 3, QTerm.linear 1 3]
def olderRequiredTable24Qubo : Quadratic 4 := termsCompile olderRequiredTable24Terms

theorem olderRequiredTable24_literal_correct (a b c s : Bool) :
    olderRequiredTable24Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable24Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable24_literal_certificate :
    TernaryTableCertificate olderRequiredTable24Literal olderRequiredTable24Predicate olderRequiredTable24Witness := by decide

theorem olderRequiredTable24_predicate_mask (a b c : Bool) :
    olderRequiredTable24Predicate a b c = ternaryTruth 239 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable24_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable24Qubo) (ternaryTablePredicate olderRequiredTable24Predicate) := by
  exact ternary_table_encodes olderRequiredTable24_literal_correct olderRequiredTable24_literal_certificate

theorem olderRequiredTable24_witness (a b c : Bool) (h : olderRequiredTable24Predicate a b c = true) :
    olderRequiredTable24Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable24Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable24_literal_correct olderRequiredTable24_literal_certificate a b c h

theorem olderRequiredTable24_one_auxiliary : ternaryOneAuxiliary 239 := by
  exact ternary_table_one_auxiliary olderRequiredTable24_encodes olderRequiredTable24_predicate_mask

theorem olderRequiredTable24_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 239 := by
  exact ⟨olderRequiredTable24_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable24_coefficient_metrics :
    quboSupportSize olderRequiredTable24Qubo = 6 ∧
    quboCoefficientBound olderRequiredTable24Qubo = 1 ∧
    olderRequiredTable24Qubo.constant = 0 := by decide

theorem olderRequiredTable24_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable24Literal olderRequiredTable24Predicate olderRequiredTable24Witness := by decide

theorem olderRequiredTable24_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable24Qubo)
      (fun x => if olderRequiredTable24Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable24_literal_correct olderRequiredTable24_unit_cost_certificate

-- tbl:all3, literal row 25; truth mask 246.
def olderRequiredTable25Predicate (a b c : Bool) : Bool := (a || (Bool.xor b c))
def olderRequiredTable25Witness (a b c : Bool) : Bool := (a || b)
def olderRequiredTable25Literal (a b c s : Bool) : Int := ((1) * bit a) + ((1) * bit b) + ((-1) * bit c) + ((1) * bit a * bit b) + ((-1) * bit a * bit c) + ((-2) * bit a * bit s) + ((-2) * bit b * bit s) + ((2) * bit c * bit s) + (1)
def olderRequiredTable25Terms : List (QTerm 4) := [QTerm.linear 1 0, QTerm.linear 1 1, QTerm.linear (-1) 2, QTerm.product 1 0 1, QTerm.product (-1) 0 2, QTerm.product (-2) 0 3, QTerm.product (-2) 1 3, QTerm.product 2 2 3, QTerm.constant 1]
def olderRequiredTable25Qubo : Quadratic 4 := termsCompile olderRequiredTable25Terms

theorem olderRequiredTable25_literal_correct (a b c s : Bool) :
    olderRequiredTable25Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable25Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable25_literal_certificate :
    TernaryTableCertificate olderRequiredTable25Literal olderRequiredTable25Predicate olderRequiredTable25Witness := by decide

theorem olderRequiredTable25_predicate_mask (a b c : Bool) :
    olderRequiredTable25Predicate a b c = ternaryTruth 246 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable25_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable25Qubo) (ternaryTablePredicate olderRequiredTable25Predicate) := by
  exact ternary_table_encodes olderRequiredTable25_literal_correct olderRequiredTable25_literal_certificate

theorem olderRequiredTable25_witness (a b c : Bool) (h : olderRequiredTable25Predicate a b c = true) :
    olderRequiredTable25Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable25Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable25_literal_correct olderRequiredTable25_literal_certificate a b c h

theorem olderRequiredTable25_one_auxiliary : ternaryOneAuxiliary 246 := by
  exact ternary_table_one_auxiliary olderRequiredTable25_encodes olderRequiredTable25_predicate_mask

theorem olderRequiredTable25_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 246 := by
  exact ⟨olderRequiredTable25_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable25_coefficient_metrics :
    quboSupportSize olderRequiredTable25Qubo = 8 ∧
    quboCoefficientBound olderRequiredTable25Qubo = 2 ∧
    olderRequiredTable25Qubo.constant = 1 := by decide

theorem olderRequiredTable25_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable25Literal olderRequiredTable25Predicate olderRequiredTable25Witness := by decide

theorem olderRequiredTable25_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable25Qubo)
      (fun x => if olderRequiredTable25Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable25_literal_correct olderRequiredTable25_unit_cost_certificate

-- tbl:all3, literal row 26; truth mask 247.
def olderRequiredTable26Predicate (a b c : Bool) : Bool := (a || (!(b && c)))
def olderRequiredTable26Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable26Literal (a b c s : Bool) : Int := ((1) * bit b * bit c) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((-1) * bit c * bit s) + ((2) * bit s)
def olderRequiredTable26Terms : List (QTerm 4) := [QTerm.product 1 1 2, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product (-1) 2 3, QTerm.linear 2 3]
def olderRequiredTable26Qubo : Quadratic 4 := termsCompile olderRequiredTable26Terms

theorem olderRequiredTable26_literal_correct (a b c s : Bool) :
    olderRequiredTable26Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable26Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable26_literal_certificate :
    TernaryTableCertificate olderRequiredTable26Literal olderRequiredTable26Predicate olderRequiredTable26Witness := by decide

theorem olderRequiredTable26_predicate_mask (a b c : Bool) :
    olderRequiredTable26Predicate a b c = ternaryTruth 247 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable26_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable26Qubo) (ternaryTablePredicate olderRequiredTable26Predicate) := by
  exact ternary_table_encodes olderRequiredTable26_literal_correct olderRequiredTable26_literal_certificate

theorem olderRequiredTable26_witness (a b c : Bool) (h : olderRequiredTable26Predicate a b c = true) :
    olderRequiredTable26Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable26Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable26_literal_correct olderRequiredTable26_literal_certificate a b c h

theorem olderRequiredTable26_one_auxiliary : ternaryOneAuxiliary 247 := by
  exact ternary_table_one_auxiliary olderRequiredTable26_encodes olderRequiredTable26_predicate_mask

theorem olderRequiredTable26_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 247 := by
  exact ⟨olderRequiredTable26_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable26_coefficient_metrics :
    quboSupportSize olderRequiredTable26Qubo = 5 ∧
    quboCoefficientBound olderRequiredTable26Qubo = 2 ∧
    olderRequiredTable26Qubo.constant = 0 := by decide

theorem olderRequiredTable26_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable26Literal olderRequiredTable26Predicate olderRequiredTable26Witness := by decide

theorem olderRequiredTable26_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable26Qubo)
      (fun x => if olderRequiredTable26Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable26_literal_correct olderRequiredTable26_unit_cost_certificate

-- tbl:all3, literal row 27; truth mask 249.
def olderRequiredTable27Predicate (a b c : Bool) : Bool := (a || (!(Bool.xor b c)))
def olderRequiredTable27Witness (a b c : Bool) : Bool := (a || b)
def olderRequiredTable27Literal (a b c s : Bool) : Int := ((1) * bit b) + ((1) * bit c) + ((1) * bit a * bit b) + ((1) * bit a * bit c) + ((-2) * bit a * bit s) + ((-2) * bit b * bit s) + ((-2) * bit c * bit s) + ((2) * bit s)
def olderRequiredTable27Terms : List (QTerm 4) := [QTerm.linear 1 1, QTerm.linear 1 2, QTerm.product 1 0 1, QTerm.product 1 0 2, QTerm.product (-2) 0 3, QTerm.product (-2) 1 3, QTerm.product (-2) 2 3, QTerm.linear 2 3]
def olderRequiredTable27Qubo : Quadratic 4 := termsCompile olderRequiredTable27Terms

theorem olderRequiredTable27_literal_correct (a b c s : Bool) :
    olderRequiredTable27Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable27Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable27_literal_certificate :
    TernaryTableCertificate olderRequiredTable27Literal olderRequiredTable27Predicate olderRequiredTable27Witness := by decide

theorem olderRequiredTable27_predicate_mask (a b c : Bool) :
    olderRequiredTable27Predicate a b c = ternaryTruth 249 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable27_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable27Qubo) (ternaryTablePredicate olderRequiredTable27Predicate) := by
  exact ternary_table_encodes olderRequiredTable27_literal_correct olderRequiredTable27_literal_certificate

theorem olderRequiredTable27_witness (a b c : Bool) (h : olderRequiredTable27Predicate a b c = true) :
    olderRequiredTable27Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable27Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable27_literal_correct olderRequiredTable27_literal_certificate a b c h

theorem olderRequiredTable27_one_auxiliary : ternaryOneAuxiliary 249 := by
  exact ternary_table_one_auxiliary olderRequiredTable27_encodes olderRequiredTable27_predicate_mask

theorem olderRequiredTable27_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 249 := by
  exact ⟨olderRequiredTable27_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable27_coefficient_metrics :
    quboSupportSize olderRequiredTable27Qubo = 8 ∧
    quboCoefficientBound olderRequiredTable27Qubo = 2 ∧
    olderRequiredTable27Qubo.constant = 0 := by decide

theorem olderRequiredTable27_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable27Literal olderRequiredTable27Predicate olderRequiredTable27Witness := by decide

theorem olderRequiredTable27_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable27Qubo)
      (fun x => if olderRequiredTable27Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable27_literal_correct olderRequiredTable27_unit_cost_certificate

-- tbl:all3, literal row 28; truth mask 251.
def olderRequiredTable28Predicate (a b c : Bool) : Bool := (a || ((!b) || c))
def olderRequiredTable28Witness (a b c : Bool) : Bool := (a && b)
def olderRequiredTable28Literal (a b c s : Bool) : Int := ((1) * bit b) + ((-1) * bit b * bit c) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((1) * bit c * bit s) + ((1) * bit s)
def olderRequiredTable28Terms : List (QTerm 4) := [QTerm.linear 1 1, QTerm.product (-1) 1 2, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product 1 2 3, QTerm.linear 1 3]
def olderRequiredTable28Qubo : Quadratic 4 := termsCompile olderRequiredTable28Terms

theorem olderRequiredTable28_literal_correct (a b c s : Bool) :
    olderRequiredTable28Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable28Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable28_literal_certificate :
    TernaryTableCertificate olderRequiredTable28Literal olderRequiredTable28Predicate olderRequiredTable28Witness := by decide

theorem olderRequiredTable28_predicate_mask (a b c : Bool) :
    olderRequiredTable28Predicate a b c = ternaryTruth 251 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable28_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable28Qubo) (ternaryTablePredicate olderRequiredTable28Predicate) := by
  exact ternary_table_encodes olderRequiredTable28_literal_correct olderRequiredTable28_literal_certificate

theorem olderRequiredTable28_witness (a b c : Bool) (h : olderRequiredTable28Predicate a b c = true) :
    olderRequiredTable28Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable28Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable28_literal_correct olderRequiredTable28_literal_certificate a b c h

theorem olderRequiredTable28_one_auxiliary : ternaryOneAuxiliary 251 := by
  exact ternary_table_one_auxiliary olderRequiredTable28_encodes olderRequiredTable28_predicate_mask

theorem olderRequiredTable28_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 251 := by
  exact ⟨olderRequiredTable28_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable28_coefficient_metrics :
    quboSupportSize olderRequiredTable28Qubo = 6 ∧
    quboCoefficientBound olderRequiredTable28Qubo = 1 ∧
    olderRequiredTable28Qubo.constant = 0 := by decide

theorem olderRequiredTable28_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable28Literal olderRequiredTable28Predicate olderRequiredTable28Witness := by decide

theorem olderRequiredTable28_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable28Qubo)
      (fun x => if olderRequiredTable28Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable28_literal_correct olderRequiredTable28_unit_cost_certificate

-- tbl:all3, literal row 29; truth mask 253.
def olderRequiredTable29Predicate (a b c : Bool) : Bool := ((!c) || (a || b))
def olderRequiredTable29Witness (a b c : Bool) : Bool := (a || b)
def olderRequiredTable29Literal (a b c s : Bool) : Int := ((1) * bit c) + ((1) * bit a * bit b) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((-1) * bit c * bit s) + ((1) * bit s)
def olderRequiredTable29Terms : List (QTerm 4) := [QTerm.linear 1 2, QTerm.product 1 0 1, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product (-1) 2 3, QTerm.linear 1 3]
def olderRequiredTable29Qubo : Quadratic 4 := termsCompile olderRequiredTable29Terms

theorem olderRequiredTable29_literal_correct (a b c s : Bool) :
    olderRequiredTable29Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable29Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable29_literal_certificate :
    TernaryTableCertificate olderRequiredTable29Literal olderRequiredTable29Predicate olderRequiredTable29Witness := by decide

theorem olderRequiredTable29_predicate_mask (a b c : Bool) :
    olderRequiredTable29Predicate a b c = ternaryTruth 253 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable29_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable29Qubo) (ternaryTablePredicate olderRequiredTable29Predicate) := by
  exact ternary_table_encodes olderRequiredTable29_literal_correct olderRequiredTable29_literal_certificate

theorem olderRequiredTable29_witness (a b c : Bool) (h : olderRequiredTable29Predicate a b c = true) :
    olderRequiredTable29Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable29Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable29_literal_correct olderRequiredTable29_literal_certificate a b c h

theorem olderRequiredTable29_one_auxiliary : ternaryOneAuxiliary 253 := by
  exact ternary_table_one_auxiliary olderRequiredTable29_encodes olderRequiredTable29_predicate_mask

theorem olderRequiredTable29_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 253 := by
  exact ⟨olderRequiredTable29_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable29_coefficient_metrics :
    quboSupportSize olderRequiredTable29Qubo = 6 ∧
    quboCoefficientBound olderRequiredTable29Qubo = 1 ∧
    olderRequiredTable29Qubo.constant = 0 := by decide

theorem olderRequiredTable29_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable29Literal olderRequiredTable29Predicate olderRequiredTable29Witness := by decide

theorem olderRequiredTable29_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable29Qubo)
      (fun x => if olderRequiredTable29Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable29_literal_correct olderRequiredTable29_unit_cost_certificate

-- tbl:all3, literal row 30; truth mask 254.
def olderRequiredTable30Predicate (a b c : Bool) : Bool := ((a || b) || c)
def olderRequiredTable30Witness (a b c : Bool) : Bool := (a || b)
def olderRequiredTable30Literal (a b c s : Bool) : Int := ((-1) * bit c) + ((1) * bit a * bit b) + ((-1) * bit a * bit s) + ((-1) * bit b * bit s) + ((1) * bit c * bit s) + (1)
def olderRequiredTable30Terms : List (QTerm 4) := [QTerm.linear (-1) 2, QTerm.product 1 0 1, QTerm.product (-1) 0 3, QTerm.product (-1) 1 3, QTerm.product 1 2 3, QTerm.constant 1]
def olderRequiredTable30Qubo : Quadratic 4 := termsCompile olderRequiredTable30Terms

theorem olderRequiredTable30_literal_correct (a b c s : Bool) :
    olderRequiredTable30Qubo.eval (ternaryAuxiliaryAssignment a b c s) = olderRequiredTable30Literal a b c s := by
  cases a <;> cases b <;> cases c <;> cases s <;> decide

theorem olderRequiredTable30_literal_certificate :
    TernaryTableCertificate olderRequiredTable30Literal olderRequiredTable30Predicate olderRequiredTable30Witness := by decide

theorem olderRequiredTable30_predicate_mask (a b c : Bool) :
    olderRequiredTable30Predicate a b c = ternaryTruth 254 a b c := by
  cases a <;> cases b <;> cases c <;> decide

theorem olderRequiredTable30_encodes :
    Encodes (ternaryTableEnergy olderRequiredTable30Qubo) (ternaryTablePredicate olderRequiredTable30Predicate) := by
  exact ternary_table_encodes olderRequiredTable30_literal_correct olderRequiredTable30_literal_certificate

theorem olderRequiredTable30_witness (a b c : Bool) (h : olderRequiredTable30Predicate a b c = true) :
    olderRequiredTable30Qubo.eval (ternaryAuxiliaryAssignment a b c (olderRequiredTable30Witness a b c)) = 0 := by
  exact ternary_table_witness olderRequiredTable30_literal_correct olderRequiredTable30_literal_certificate a b c h

theorem olderRequiredTable30_one_auxiliary : ternaryOneAuxiliary 254 := by
  exact ternary_table_one_auxiliary olderRequiredTable30_encodes olderRequiredTable30_predicate_mask

theorem olderRequiredTable30_minimum_one_auxiliary : ternaryMinimumOneAuxiliary 254 := by
  exact ⟨olderRequiredTable30_one_auxiliary,ternary_required_no_auxiliary _ (by decide)⟩

theorem olderRequiredTable30_coefficient_metrics :
    quboSupportSize olderRequiredTable30Qubo = 5 ∧
    quboCoefficientBound olderRequiredTable30Qubo = 1 ∧
    olderRequiredTable30Qubo.constant = 1 := by decide

theorem olderRequiredTable30_unit_cost_certificate :
    TernaryUnitCostCertificate olderRequiredTable30Literal olderRequiredTable30Predicate olderRequiredTable30Witness := by decide

theorem olderRequiredTable30_realizes_unit_cost :
    RealizesCost (ternaryTableEnergy olderRequiredTable30Qubo)
      (fun x => if olderRequiredTable30Predicate x.1 x.2.1 x.2.2 then 0 else 1) := by
  exact ternary_table_realizes_cost olderRequiredTable30_literal_correct olderRequiredTable30_unit_cost_certificate

end CryptoQUBO
