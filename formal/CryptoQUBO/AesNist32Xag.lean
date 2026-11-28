module
public import CryptoQUBO.ConstantInputXag
public import CryptoQUBO.XagTrace
public import CryptoQUBO.AesMsb
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 20000
namespace CryptoQUBO
def aesNist32SupportCircuit : XagSupportCircuit 9 32 :=
  let c0 : XagSupportCircuit 9 0 := .empty
  let c1 : XagSupportCircuit 9 1 := c0.append {leftSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩]}
  let c2 : XagSupportCircuit 9 2 := c1.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c3 : XagSupportCircuit 9 3 := c2.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨7,by decide⟩]}
  let c4 : XagSupportCircuit 9 4 := c3.append {leftSupport:=[⟨0,by decide⟩,⟨6,by decide⟩],rightSupport:=[⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩]}
  let c5 : XagSupportCircuit 9 5 := c4.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨7,by decide⟩]}
  let c6 : XagSupportCircuit 9 6 := c5.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c7 : XagSupportCircuit 9 7 := c6.append {leftSupport:=[⟨0,by decide⟩,⟨3,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩]}
  let c8 : XagSupportCircuit 9 8 := c7.append {leftSupport:=[⟨3,by decide⟩,⟨5,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩]}
  let c9 : XagSupportCircuit 9 9 := c8.append {leftSupport:=[⟨0,by decide⟩,⟨5,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩]}
  let c10 : XagSupportCircuit 9 10 := c9.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩]}
  let c11 : XagSupportCircuit 9 11 := c10.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩]}
  let c12 : XagSupportCircuit 9 12 := c11.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩],rightSupport:=[⟨6,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩]}
  let c13 : XagSupportCircuit 9 13 := c12.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩],rightSupport:=[⟨18,by decide⟩,⟨20,by decide⟩]}
  let c14 : XagSupportCircuit 9 14 := c13.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩,⟨21,by decide⟩]}
  let c15 : XagSupportCircuit 9 15 := c14.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨21,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩]}
  let c16 : XagSupportCircuit 9 16 := c15.append {leftSupport:=[⟨6,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c17 : XagSupportCircuit 9 17 := c16.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨7,by decide⟩]}
  let c18 : XagSupportCircuit 9 18 := c17.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨19,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩]}
  let c19 : XagSupportCircuit 9 19 := c18.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨7,by decide⟩]}
  let c20 : XagSupportCircuit 9 20 := c19.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c21 : XagSupportCircuit 9 21 := c20.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩]}
  let c22 : XagSupportCircuit 9 22 := c21.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨19,by decide⟩,⟨21,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩]}
  let c23 : XagSupportCircuit 9 23 := c22.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨6,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩]}
  let c24 : XagSupportCircuit 9 24 := c23.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨21,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩]}
  let c25 : XagSupportCircuit 9 25 := c24.append {leftSupport:=[⟨6,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c26 : XagSupportCircuit 9 26 := c25.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨7,by decide⟩]}
  let c27 : XagSupportCircuit 9 27 := c26.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨19,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨6,by decide⟩]}
  let c28 : XagSupportCircuit 9 28 := c27.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c29 : XagSupportCircuit 9 29 := c28.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨7,by decide⟩]}
  let c30 : XagSupportCircuit 9 30 := c29.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨3,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨3,by decide⟩]}
  let c31 : XagSupportCircuit 9 31 := c30.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨19,by decide⟩,⟨21,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨3,by decide⟩,⟨5,by decide⟩]}
  let c32 : XagSupportCircuit 9 32 := c31.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨6,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨5,by decide⟩]}
  c32

def aesNist32OutputSupports : Fin 8 → List (Fin 41) :=
  Fin.cases [⟨26,by decide⟩,⟨27,by decide⟩,⟨29,by decide⟩,⟨30,by decide⟩,⟨32,by decide⟩,⟨33,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (Fin.cases [⟨8,by decide⟩,⟨23,by decide⟩,⟨24,by decide⟩,⟨29,by decide⟩,⟨30,by decide⟩,⟨32,by decide⟩,⟨33,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (Fin.cases [⟨8,by decide⟩,⟨23,by decide⟩,⟨25,by decide⟩,⟨29,by decide⟩,⟨31,by decide⟩,⟨35,by decide⟩,⟨37,by decide⟩,⟨38,by decide⟩,⟨40,by decide⟩] (Fin.cases [⟨23,by decide⟩,⟨24,by decide⟩,⟨26,by decide⟩,⟨27,by decide⟩,⟨32,by decide⟩,⟨33,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (Fin.cases [⟨24,by decide⟩,⟨25,by decide⟩,⟨27,by decide⟩,⟨28,by decide⟩,⟨32,by decide⟩,⟨33,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (Fin.cases [⟨23,by decide⟩,⟨25,by decide⟩,⟨26,by decide⟩,⟨27,by decide⟩,⟨30,by decide⟩,⟨31,by decide⟩,⟨33,by decide⟩,⟨34,by decide⟩,⟨35,by decide⟩,⟨37,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (Fin.cases [⟨8,by decide⟩,⟨27,by decide⟩,⟨28,by decide⟩,⟨30,by decide⟩,⟨31,by decide⟩,⟨35,by decide⟩,⟨36,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (Fin.cases [⟨8,by decide⟩,⟨23,by decide⟩,⟨25,by decide⟩,⟨26,by decide⟩,⟨28,by decide⟩,⟨35,by decide⟩,⟨36,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (fun i => Fin.elim0 i))))))))

def aesNist32TraceBlocks : List (List Nat) :=
  [[256,232387800448,39004673856,161238490048,12955746592,572874893728,1136047358304,1686982838752,291766544,165461633424,12884902224,56002890192,559438825264,1308220418992,1169036480880,1684902321648,21489320712,699312726920,395741598024,310010024392,1402860635432,344371667368,347896807784,1413212554728,572573974808,963750503832,860067267928,34506097112,274877907256,206617993656,1446061970296,1514647229432],
    [77514416388,2248671620,56514593604,74131178436,761153347876,12905481636,695948547428,1718298350052,18798896404,1073742228,162270286164,82967795156,1803974878004,558448772020,696728830324,68776493556,425297192716,846150503308,586397303116,111689633228,1169439121708,25809947052,146169794924,396330670572,620757049628,17236789660,171880223068,902224419292,413457850684,1111339699644,448555698044,1392139865084],
    [232337465602,536871298,141897765698,81885664194,761421832482,1101927744930,1280733955426,1168768041442,163297371410,41943442,155028046162,75196532178,1805250028338,4343006130,1282118193522,1136374518258,563739748106,279721380746,414598631754,656123436490,1511923917098,300750735786,1282321072490,309774682602,350241759514,294255659418,688680714586,843466246618,1239371407674,1118873750970,176175191930,1190017375226],
    [1680081158,77531196806,16131295046,155061603270,1099511628070,571264231846,69011378534,610659604966,2147483926,18295581078,38996283734,143499991510,4645062454,1308488772534,1717987967350,610072284662,277830730510,762533946254,51545637198,859180384718,8618902830,482525733294,1152465277294,1383566710254,549755814174,828962268574,303348880734,723807408606,1100652511550,137545687486,297435005822,1115626292222],
    [176108209921,1445659290497,1169372004673,8811744705,724059083041,902627113377,695789420897,279461235169,1281314312465,349658462609,413390733649,1102867204561,858995818801,111823826353,962945140593,294775720945,1151051759881,103233888649,1655735206729,554629727177,193615122729,9177150889,148204684649,146276841,1153811764505,584719675801,73018114393,1112684889561,52632486713,46477616057,96169378169,106693113],
    [1391586194181,1112404939653,301321322821,344187109829,860872615205,688311599525,277159674213,427704796645,395810611477,1385714320789,1116835153237,206466990549,397486403893,414732865973,550963872629,619549131765,619687915789,1127479467405,555669849933,223378475981,50200584493,52129171885,25166189,86008941037,1203270918429,1125851924893,1114614464861,1721275468253,116194293565,193657068477,2955936125,28504493565],
    [1191191814915,1512365392771,25910706499,482399896003,300664501539,172182229411,21749334371,564805010915,310378639635,1415293064595,1109200504147,137486959059,51814113587,586263069107,571374306163,348001944563,584920998155,1660021771659,1662177511243,223646862283,116169126187,7532992939,1363673451,146577295851,103309390107,1657865787803,550561251675,1720134535643,48078268219,23127395259,3356492155,95682842107],
    [447549200135,296931736455,1511831634247,1400209673671,34388640039,842929351079,761552552295,847752825319,146035441943,1151374731671,1239455285591,275482053079,309842268471,654110211511,830010886007,17622698999,1237755973903,1203363197327,1656808997711,1665382155215,21474836783,43273168303,88659740015,683934191,1239098262815,619964735903,73085305183,551433602527,6467638079,11307856831,25769804159,50332159]]

def aesNist32Trace (a : AesByte) : Assignment 41 :=
  fun i => ((aesNist32TraceBlocks.getD (a.val/32) []).getD (a.val%32) 0).testBit i.val

def aesNist32TraceCertificate (a : AesByte) : Prop :=
  xagStateCheck aesNist32SupportCircuit (aesNist32Trace a) = true ∧
  (∀ i : Fin 9, aesNist32Trace a (inputIndex 9 32 i) =
    joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true) i) ∧
  (∀ i : Fin 8, xagSupportParity (aesNist32OutputSupports i) (aesNist32Trace a) =
    aesMsbAssignment (aesReferenceSbox a) i)

instance (a : AesByte) : Decidable (aesNist32TraceCertificate a) :=
  inferInstanceAs (Decidable (_ ∧ _ ∧ _))
set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_trace_certificate_block0 (i : Fin 32) :
    aesNist32TraceCertificate (aesBlockByte 0 i) := by
  have h : ∀ i : Fin 32, aesNist32TraceCertificate (aesBlockByte 0 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_trace_certificate_block1 (i : Fin 32) :
    aesNist32TraceCertificate (aesBlockByte 1 i) := by
  have h : ∀ i : Fin 32, aesNist32TraceCertificate (aesBlockByte 1 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_trace_certificate_block2 (i : Fin 32) :
    aesNist32TraceCertificate (aesBlockByte 2 i) := by
  have h : ∀ i : Fin 32, aesNist32TraceCertificate (aesBlockByte 2 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_trace_certificate_block3 (i : Fin 32) :
    aesNist32TraceCertificate (aesBlockByte 3 i) := by
  have h : ∀ i : Fin 32, aesNist32TraceCertificate (aesBlockByte 3 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_trace_certificate_block4 (i : Fin 32) :
    aesNist32TraceCertificate (aesBlockByte 4 i) := by
  have h : ∀ i : Fin 32, aesNist32TraceCertificate (aesBlockByte 4 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_trace_certificate_block5 (i : Fin 32) :
    aesNist32TraceCertificate (aesBlockByte 5 i) := by
  have h : ∀ i : Fin 32, aesNist32TraceCertificate (aesBlockByte 5 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_trace_certificate_block6 (i : Fin 32) :
    aesNist32TraceCertificate (aesBlockByte 6 i) := by
  have h : ∀ i : Fin 32, aesNist32TraceCertificate (aesBlockByte 6 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_trace_certificate_block7 (i : Fin 32) :
    aesNist32TraceCertificate (aesBlockByte 7 i) := by
  have h : ∀ i : Fin 32, aesNist32TraceCertificate (aesBlockByte 7 i) := by
    decide
  exact h i

theorem aes_nist32_trace_certificate (a : AesByte) :
    aesNist32TraceCertificate a := by
  have h : ∀ block : Fin 8, ∀ i : Fin 32,
      aesNist32TraceCertificate (aesBlockByte block i) := by
    intro block
    exact Fin.cases aes_nist32_trace_certificate_block0 (Fin.cases aes_nist32_trace_certificate_block1 (Fin.cases aes_nist32_trace_certificate_block2 (Fin.cases aes_nist32_trace_certificate_block3 (Fin.cases aes_nist32_trace_certificate_block4 (Fin.cases aes_nist32_trace_certificate_block5 (Fin.cases aes_nist32_trace_certificate_block6 (Fin.cases aes_nist32_trace_certificate_block7 (fun i => Fin.elim0 i)))))))) block
  let b : Fin 8 := ⟨a.val/32,by have ha := a.isLt; omega⟩
  let i : Fin 32 := ⟨a.val%32,Nat.mod_lt _ (by decide)⟩
  have ha : aesBlockByte b i = a := by
    apply Fin.ext
    simp only [aesBlockByte,b,i,Fin.val_mk]
    omega
  rw [← ha]
  exact h b i

theorem aes_nist32_support_graph_correct (a : AesByte) :
    ∀ i, xagSupportParity (aesNist32OutputSupports i)
      (xagEvaluation aesNist32SupportCircuit
        (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true))) =
      aesMsbAssignment (aesReferenceSbox a) i := by
  obtain ⟨hc,hi,ho⟩ := aes_nist32_trace_certificate a
  exact xag_checked_trace_output aesNist32SupportCircuit aesNist32OutputSupports
    (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true))
    (aesNist32Trace a) (aesMsbAssignment (aesReferenceSbox a)) hi hc ho


def aesNist32SupportQubo :
    Quadratic (16+xagOutputAuxiliaryCount aesNist32SupportCircuit aesNist32OutputSupports) :=
  constantInputXagQubo aesNist32SupportCircuit aesNist32OutputSupports

theorem aes_nist32_support_qubo_encodes_bytes :
    Encodes
      (fun (ab : AesByte × AesByte)
        (s : Assignment (xagOutputAuxiliaryCount aesNist32SupportCircuit aesNist32OutputSupports)) =>
        aesNist32SupportQubo.eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2 = aesReferenceSbox ab.1) := by
  have he := constant_input_xag_qubo_encodes aesNist32SupportCircuit aesNist32OutputSupports
  refine ⟨?_,?_⟩
  · intro ab s
    exact he.nonnegative (aesMsbAssignment ab.1,aesMsbAssignment ab.2) s
  · intro ab
    rw [aesNist32SupportQubo,he.zero_iff (aesMsbAssignment ab.1,aesMsbAssignment ab.2)]
    simp only [aes_nist32_support_graph_correct]
    constructor
    · intro h
      exact aes_msb_assignment_injective (funext h)
    · intro h
      rw [h]
      intro i
      rfl

theorem aes_nist32_support_qubo_encodes_bits :
    Encodes
      (fun (xy : Assignment 8 × Assignment 8)
        (s : Assignment (xagOutputAuxiliaryCount aesNist32SupportCircuit aesNist32OutputSupports)) =>
        aesNist32SupportQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesMsbByte xy.2 = aesReferenceSbox (aesMsbByte xy.1)) := by
  have he := aes_nist32_support_qubo_encodes_bytes
  refine ⟨?_,?_⟩
  · intro xy s
    have hn := he.nonnegative (aesMsbByte xy.1,aesMsbByte xy.2) s
    simpa only [aes_msb_assignment_byte] using hn
  · intro xy
    have hz := he.zero_iff (aesMsbByte xy.1,aesMsbByte xy.2)
    simpa only [aes_msb_assignment_byte] using hz

theorem aes_nist32_support_auxiliary_count :
    xagOutputAuxiliaryCount aesNist32SupportCircuit aesNist32OutputSupports = 254 := by
  rw [xag_output_auxiliary_count]
  decide

end CryptoQUBO
