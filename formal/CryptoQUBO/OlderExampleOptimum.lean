module
public import CryptoQUBO.OlderSynthesisErrata
@[expose] public section
namespace CryptoQUBO

set_option maxRecDepth 10000 in
set_option maxHeartbeats 3000000 in
theorem older_example_primary_coefficient_lower_bounds
    (x : Fin 32 → Int) (hf : olderIntegerProgramFeasible olderExampleProgram x) :
    3≤x 0 ∧ 3≤x 1 ∧ x 2≤-1 ∧ 2≤x 3 ∧ x 4≤-2 ∧ x 5≤-2 ∧
      x 6≤-4 ∧ x 7≤-4 ∧ 4≤x 8+x 9 := by
  obtain ⟨hub,heq,_,_⟩:=(older_integer_program_feasible_components _ _).mp hf
  have e0:=heq ⟨0,by decide⟩
  have e1:=heq ⟨1,by decide⟩
  have e2:=heq ⟨2,by decide⟩
  have e3:=heq ⟨3,by decide⟩
  have u0:=hub ⟨0,by decide⟩
  have u1:=hub ⟨1,by decide⟩
  have u4:=hub ⟨4,by decide⟩
  have u5:=hub ⟨5,by decide⟩
  have u7:=hub ⟨7,by decide⟩
  have u8:=hub ⟨8,by decide⟩
  have u9:=hub ⟨9,by decide⟩
  have u10:=hub ⟨10,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((1 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))=0 at e0
  change ((0 : Int)*x 0+((1 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((1 : Int)*x 7+((0 : Int)*x 8+((1 : Int)*x 9+((1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))=0 at e1
  change ((1 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((1 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((1 : Int)*x 9+((1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))=0 at e2
  change ((1 : Int)*x 0+((1 : Int)*x 1+((1 : Int)*x 2+((1 : Int)*x 3+((1 : Int)*x 4+((1 : Int)*x 5+((1 : Int)*x 6+((1 : Int)*x 7+((1 : Int)*x 8+((1 : Int)*x 9+((1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))=0 at e3
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u0
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((-1 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u1
  change ((0 : Int)*x 0+((-1 : Int)*x 1+((-1 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((-1 : Int)*x 5+((0 : Int)*x 6+((-1 : Int)*x 7+((-1 : Int)*x 8+((-1 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u4
  change ((0 : Int)*x 0+((-1 : Int)*x 1+((-1 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((-1 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u5
  change ((-1 : Int)*x 0+((0 : Int)*x 1+((-1 : Int)*x 2+((0 : Int)*x 3+((-1 : Int)*x 4+((0 : Int)*x 5+((-1 : Int)*x 6+((0 : Int)*x 7+((-1 : Int)*x 8+((-1 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u7
  change ((-1 : Int)*x 0+((0 : Int)*x 1+((-1 : Int)*x 2+((0 : Int)*x 3+((-1 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u8
  change ((-1 : Int)*x 0+((-1 : Int)*x 1+((0 : Int)*x 2+((-1 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((-1 : Int)*x 6+((-1 : Int)*x 7+((0 : Int)*x 8+((-1 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u9
  change ((-1 : Int)*x 0+((-1 : Int)*x 1+((0 : Int)*x 2+((-1 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((-1 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤(-1 : Int) at u10
  omega

set_option maxRecDepth 10000 in
set_option maxHeartbeats 3000000 in
theorem older_example_absolute_coefficient_lower_bounds
    (x : Fin 32 → Int) (hf : olderIntegerProgramFeasible olderExampleProgram x) :
    3≤x 11 ∧ 3≤x 12 ∧ 1≤x 13 ∧ 2≤x 14 ∧ 2≤x 15 ∧ 2≤x 16 ∧
      4≤x 17 ∧ 4≤x 18 ∧ 4≤x 19+x 20 := by
  obtain ⟨h0,h1,h2,h3,h4,h5,h6,h7,h89⟩:=
    older_example_primary_coefficient_lower_bounds x hf
  have hub:=((older_integer_program_feasible_components _ _).mp hf).1
  have u13:=hub ⟨13,by decide⟩
  change ((1 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((-1 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u13
  have u15:=hub ⟨15,by decide⟩
  change ((0 : Int)*x 0+((1 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((-1 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u15
  have u16:=hub ⟨16,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((-1 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((-1 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u16
  have u19:=hub ⟨19,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((1 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((-1 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u19
  have u20:=hub ⟨20,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((-1 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((-1 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u20
  have u22:=hub ⟨22,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((-1 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((-1 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u22
  have u24:=hub ⟨24,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((-1 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((-1 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u24
  have u26:=hub ⟨26,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((-1 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((-1 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u26
  have u29:=hub ⟨29,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((1 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((-1 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u29
  have u31:=hub ⟨31,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((1 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((-1 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u31
  omega

theorem older_example_absolute_sum_minimum
    (x : Fin 32 → Int) (hf : olderIntegerProgramFeasible olderExampleProgram x) :
    25≤(x 11+x 12+x 13+x 14+x 15+x 16+x 17+x 18+x 19+x 20) := by
  obtain ⟨h0,h1,h2,h3,h4,h5,h6,h7,h89⟩:=
    older_example_absolute_coefficient_lower_bounds x hf
  omega

set_option maxRecDepth 10000 in
set_option maxHeartbeats 3000000 in
theorem older_example_support_flag_minimum
    (x : Fin 32 → Int) (hf : olderIntegerProgramFeasible olderExampleProgram x) :
    9≤(x 21+x 22+x 23+x 24+x 25+x 26+x 27+x 28+x 29+x 30) := by
  obtain ⟨h0,h1,h2,h3,h4,h5,h6,h7,h89⟩:=
    older_example_absolute_coefficient_lower_bounds x hf
  have hub:=((older_integer_program_feasible_components _ _).mp hf).1
  have u32:=hub ⟨32,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((1 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((-12 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u32
  have u33:=hub ⟨33,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((1 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((-12 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u33
  have u34:=hub ⟨34,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((1 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((-12 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u34
  have u35:=hub ⟨35,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((1 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((-12 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u35
  have u36:=hub ⟨36,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((1 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((-12 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u36
  have u37:=hub ⟨37,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((1 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((-12 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u37
  have u38:=hub ⟨38,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((1 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((-12 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u38
  have u39:=hub ⟨39,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((1 : Int)*x 18+((0 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((-12 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u39
  have u40:=hub ⟨40,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((1 : Int)*x 19+((0 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((-12 : Int)*x 29+((0 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u40
  have u41:=hub ⟨41,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((0 : Int)*x 17+((0 : Int)*x 18+((0 : Int)*x 19+((1 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((-12 : Int)*x 30+((0 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u41
  omega

set_option maxRecDepth 10000 in
set_option maxHeartbeats 3000000 in
theorem older_example_auxiliary_flag_minimum
    (x : Fin 32 → Int) (hf : olderIntegerProgramFeasible olderExampleProgram x) :
    1≤x 31 := by
  obtain ⟨h0,h1,h2,h3,h4,h5,h6,h7,h89⟩:=
    older_example_absolute_coefficient_lower_bounds x hf
  have hub:=((older_integer_program_feasible_components _ _).mp hf).1
  have u42:=hub ⟨42,by decide⟩
  change ((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((0 : Int)*x 11+((0 : Int)*x 12+((0 : Int)*x 13+((0 : Int)*x 14+((0 : Int)*x 15+((0 : Int)*x 16+((1 : Int)*x 17+((1 : Int)*x 18+((1 : Int)*x 19+((1 : Int)*x 20+((0 : Int)*x 21+((0 : Int)*x 22+((0 : Int)*x 23+((0 : Int)*x 24+((0 : Int)*x 25+((0 : Int)*x 26+((0 : Int)*x 27+((0 : Int)*x 28+((0 : Int)*x 29+((0 : Int)*x 30+((-48 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))≤0 at u42
  omega

set_option maxRecDepth 10000 in
set_option maxHeartbeats 3000000 in
theorem older_example_global_objective_lower_bound
    (x : Fin 32 → Int) (hf : olderIntegerProgramFeasible olderExampleProgram x) :
    2305≤olderIntegerProgramObjective olderExampleProgram x := by
  have hy:=older_example_absolute_sum_minimum x hf
  have hz:=older_example_support_flag_minimum x hf
  have hs:=older_example_auxiliary_flag_minimum x hf
  change 2305≤((0 : Int)*x 0+((0 : Int)*x 1+((0 : Int)*x 2+((0 : Int)*x 3+((0 : Int)*x 4+((0 : Int)*x 5+((0 : Int)*x 6+((0 : Int)*x 7+((0 : Int)*x 8+((0 : Int)*x 9+((0 : Int)*x 10+((1 : Int)*x 11+((1 : Int)*x 12+((1 : Int)*x 13+((1 : Int)*x 14+((1 : Int)*x 15+((1 : Int)*x 16+((1 : Int)*x 17+((1 : Int)*x 18+((1 : Int)*x 19+((1 : Int)*x 20+((120 : Int)*x 21+((120 : Int)*x 22+((120 : Int)*x 23+((120 : Int)*x 24+((120 : Int)*x 25+((120 : Int)*x 26+((120 : Int)*x 27+((120 : Int)*x 28+((120 : Int)*x 29+((120 : Int)*x 30+((1200 : Int)*x 31+(0 : Int)))))))))))))))))))))))))))))))))
  omega

theorem older_example_global_objective_minimum :
    olderIntegerProgramMinimizes olderExampleProgram olderExampleVector := by
  refine ⟨older_synthesis_example_feasible,?_⟩
  intro x hx
  rw [older_synthesis_example_objective]
  exact older_example_global_objective_lower_bound x hx

theorem older_example_exact_global_minimum_value :
    (∃ x, olderIntegerProgramFeasible olderExampleProgram x ∧
      olderIntegerProgramObjective olderExampleProgram x=2305) ∧
    (∀ x, olderIntegerProgramFeasible olderExampleProgram x →
      2305≤olderIntegerProgramObjective olderExampleProgram x) := by
  exact ⟨⟨olderExampleVector,older_synthesis_example_feasible,
    older_synthesis_example_objective⟩,older_example_global_objective_lower_bound⟩

theorem older_example_candidate_priority_counts :
    (olderExampleVector 11+olderExampleVector 12+olderExampleVector 13+olderExampleVector 14+olderExampleVector 15+olderExampleVector 16+olderExampleVector 17+olderExampleVector 18+olderExampleVector 19+olderExampleVector 20)=25 ∧
    (olderExampleVector 21+olderExampleVector 22+olderExampleVector 23+olderExampleVector 24+olderExampleVector 25+olderExampleVector 26+olderExampleVector 27+olderExampleVector 28+olderExampleVector 29+olderExampleVector 30)=9 ∧
    olderExampleVector 31=1 := by decide

end CryptoQUBO
