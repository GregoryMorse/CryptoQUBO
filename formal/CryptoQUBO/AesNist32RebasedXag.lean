module
public import CryptoQUBO.ConstantInputXag
public import CryptoQUBO.XagTrace
public import CryptoQUBO.AesMsb
@[expose] public section
set_option autoImplicit false
set_option maxRecDepth 20000
namespace CryptoQUBO
def aesNist32RebasedSupportCircuit : XagSupportCircuit 9 32 :=
  let c0 : XagSupportCircuit 9 0 := .empty
  let c1 : XagSupportCircuit 9 1 := c0.append {leftSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩],rightSupport:=[⟨4,by decide⟩,⟨5,by decide⟩]}
  let c2 : XagSupportCircuit 9 2 := c1.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c3 : XagSupportCircuit 9 3 := c2.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨7,by decide⟩]}
  let c4 : XagSupportCircuit 9 4 := c3.append {leftSupport:=[⟨8,by decide⟩,⟨0,by decide⟩,⟨6,by decide⟩],rightSupport:=[⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩]}
  let c5 : XagSupportCircuit 9 5 := c4.append {leftSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨6,by decide⟩]}
  let c6 : XagSupportCircuit 9 6 := c5.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨7,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c7 : XagSupportCircuit 9 7 := c6.append {leftSupport:=[⟨0,by decide⟩,⟨3,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩]}
  let c8 : XagSupportCircuit 9 8 := c7.append {leftSupport:=[⟨3,by decide⟩,⟨5,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩]}
  let c9 : XagSupportCircuit 9 9 := c8.append {leftSupport:=[⟨0,by decide⟩,⟨5,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩]}
  let c10 : XagSupportCircuit 9 10 := c9.append {leftSupport:=[⟨8,by decide⟩,⟨1,by decide⟩,⟨5,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩]}
  let c11 : XagSupportCircuit 9 11 := c10.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨6,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩]}
  let c12 : XagSupportCircuit 9 12 := c11.append {leftSupport:=[⟨6,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨18,by decide⟩]}
  let c13 : XagSupportCircuit 9 13 := c12.append {leftSupport:=[⟨0,by decide⟩,⟨12,by decide⟩,⟨14,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨18,by decide⟩,⟨20,by decide⟩]}
  let c14 : XagSupportCircuit 9 14 := c13.append {leftSupport:=[⟨1,by decide⟩,⟨5,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨19,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨6,by decide⟩,⟨13,by decide⟩,⟨14,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨18,by decide⟩,⟨21,by decide⟩]}
  let c15 : XagSupportCircuit 9 15 := c14.append {leftSupport:=[⟨0,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨21,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩]}
  let c16 : XagSupportCircuit 9 16 := c15.append {leftSupport:=[⟨20,by decide⟩,⟨21,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c17 : XagSupportCircuit 9 17 := c16.append {leftSupport:=[⟨0,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨7,by decide⟩]}
  let c18 : XagSupportCircuit 9 18 := c17.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨2,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩]}
  let c19 : XagSupportCircuit 9 19 := c18.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨7,by decide⟩]}
  let c20 : XagSupportCircuit 9 20 := c19.append {leftSupport:=[⟨1,by decide⟩,⟨5,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨19,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c21 : XagSupportCircuit 9 21 := c20.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨4,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩]}
  let c22 : XagSupportCircuit 9 22 := c21.append {leftSupport:=[⟨2,by decide⟩,⟨6,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨21,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩]}
  let c23 : XagSupportCircuit 9 23 := c22.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨4,by decide⟩,⟨6,by decide⟩]}
  let c24 : XagSupportCircuit 9 24 := c23.append {leftSupport:=[⟨0,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨21,by decide⟩],rightSupport:=[⟨8,by decide⟩,⟨3,by decide⟩,⟨5,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨21,by decide⟩]}
  let c25 : XagSupportCircuit 9 25 := c24.append {leftSupport:=[⟨20,by decide⟩,⟨21,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c26 : XagSupportCircuit 9 26 := c25.append {leftSupport:=[⟨0,by decide⟩,⟨6,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨3,by decide⟩,⟨7,by decide⟩]}
  let c27 : XagSupportCircuit 9 27 := c26.append {leftSupport:=[⟨0,by decide⟩,⟨2,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨16,by decide⟩,⟨17,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨6,by decide⟩]}
  let c28 : XagSupportCircuit 9 28 := c27.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨1,by decide⟩,⟨2,by decide⟩,⟨6,by decide⟩,⟨7,by decide⟩]}
  let c29 : XagSupportCircuit 9 29 := c28.append {leftSupport:=[⟨1,by decide⟩,⟨5,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨15,by decide⟩,⟨16,by decide⟩,⟨19,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨7,by decide⟩]}
  let c30 : XagSupportCircuit 9 30 := c29.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨5,by decide⟩,⟨6,by decide⟩,⟨9,by decide⟩,⟨10,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨3,by decide⟩]}
  let c31 : XagSupportCircuit 9 31 := c30.append {leftSupport:=[⟨2,by decide⟩,⟨6,by decide⟩,⟨10,by decide⟩,⟨11,by decide⟩,⟨12,by decide⟩,⟨13,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨21,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨3,by decide⟩,⟨5,by decide⟩]}
  let c32 : XagSupportCircuit 9 32 := c31.append {leftSupport:=[⟨0,by decide⟩,⟨1,by decide⟩,⟨2,by decide⟩,⟨5,by decide⟩,⟨9,by decide⟩,⟨11,by decide⟩,⟨15,by decide⟩,⟨17,by decide⟩,⟨19,by decide⟩,⟨20,by decide⟩,⟨21,by decide⟩,⟨22,by decide⟩],rightSupport:=[⟨0,by decide⟩,⟨5,by decide⟩]}
  c32

def aesNist32RebasedOutputSupports : Fin 8 → List (Fin 41) :=
  Fin.cases [⟨26,by decide⟩,⟨27,by decide⟩,⟨29,by decide⟩,⟨30,by decide⟩,⟨32,by decide⟩,⟨33,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (Fin.cases [⟨8,by decide⟩,⟨23,by decide⟩,⟨24,by decide⟩,⟨29,by decide⟩,⟨30,by decide⟩,⟨32,by decide⟩,⟨33,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (Fin.cases [⟨8,by decide⟩,⟨23,by decide⟩,⟨25,by decide⟩,⟨29,by decide⟩,⟨31,by decide⟩,⟨35,by decide⟩,⟨37,by decide⟩,⟨38,by decide⟩,⟨40,by decide⟩] (Fin.cases [⟨23,by decide⟩,⟨24,by decide⟩,⟨26,by decide⟩,⟨27,by decide⟩,⟨32,by decide⟩,⟨33,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (Fin.cases [⟨24,by decide⟩,⟨25,by decide⟩,⟨27,by decide⟩,⟨28,by decide⟩,⟨32,by decide⟩,⟨33,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (Fin.cases [⟨23,by decide⟩,⟨25,by decide⟩,⟨26,by decide⟩,⟨27,by decide⟩,⟨30,by decide⟩,⟨31,by decide⟩,⟨33,by decide⟩,⟨34,by decide⟩,⟨35,by decide⟩,⟨37,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (Fin.cases [⟨8,by decide⟩,⟨27,by decide⟩,⟨28,by decide⟩,⟨30,by decide⟩,⟨31,by decide⟩,⟨35,by decide⟩,⟨36,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (Fin.cases [⟨8,by decide⟩,⟨23,by decide⟩,⟨25,by decide⟩,⟨26,by decide⟩,⟨28,by decide⟩,⟨35,by decide⟩,⟨36,by decide⟩,⟨38,by decide⟩,⟨39,by decide⟩] (fun i => Fin.elim0 i))))))))

def aesNist32RebasedTraceBlocks : List (List Nat) :=
  [[256,232383344000,38998639936,161242417600,12954177824,572875159968,1136050504544,1686983363552,287314704,165457968016,12886212944,56002628048,559439086896,1308225137072,1169041195376,1684902841840,21483290888,699309056392,395741331784,310009758152,1402861688616,344371934120,347893399912,1413212292584,572577911064,963754702232,860071462744,34504524760,274882101560,206613537208,1446066684280,1514651943416],
    [77512847620,2248413572,56514330948,74135110084,761149940004,12903908772,695945135972,1718302278628,18799159060,1074267028,162274214228,82964383188,1803971211572,558449037748,696725422452,68772037108,425300342028,846150769036,586397827404,111688060364,1169439646508,25805491116,146165334380,396330928620,620757573916,17232333212,171874190172,902221007836,413462049084,1111341014460,448559891836,1392140913148],
    [232333009154,541065602,141894353218,81882251714,761418428706,1101932467618,1280737101666,1168772760546,163293706002,42210194,155023589714,75200464338,1805246357810,4336976306,1282121335154,1136377659890,563741058314,279724525962,414603346250,656123956682,1511927067434,300751002538,1282317402474,309778876906,350241501466,294256712090,688684647258,843466509274,1239367737658,1118877683130,176169158010,1190021302778],
    [1680347398,77529628038,16132605254,155057146310,1099516346662,571264493990,69006918502,610659863526,2152203030,18295843734,38990250326,143496579542,4639036726,1308493494710,1717991899510,610072546806,277835452686,762537881998,51539607886,859180646862,8617330478,482522325934,1152461603182,1383567754734,549756338462,828962530718,303349925726,723803735006,1100653039934,137539662270,297435267454,1115627602430],
    [176102180097,1445664008577,1169372533057,8810175937,724055409441,902623701921,695785750881,279464380897,1281310638353,349655050641,413394928465,1102867729361,858996080945,111822253489,962949338481,294776773105,1151051497737,103232315785,1655736521033,554629992905,193609089321,9178195369,148207830889,144704489,1153811498777,584723866521,73016541529,1112688035289,52632748345,46473945529,96169644409,100667897],
    [1391587238149,1112406245765,301321584965,344187371973,860876810021,688315532197,277164396901,427707946469,395810873621,1385715369365,1116839090005,206462538709,397486137653,414737580469,550964396405,619549655541,619684503821,1127480511885,555670111565,223374019021,50203730221,52129434029,26481517,86008683501,1203270656797,1125852973981,1114617614685,1721275996637,116192716093,193651034557,2959081853,28505542141],
    [1191195746563,1512370110851,25906254147,482396492227,300665546531,172176196515,21743305059,564806321635,310382829843,1415292798355,1109201815379,137480930259,51808084275,586263593395,571378241907,348001686003,584925192459,1660023082379,1662178825547,223642409419,116167549227,7534299563,1360003947,146580442091,103307813659,1657867094939,550565445979,1720135059931,48081413435,23127656891,3360428411,95683108347],
    [447553389831,296931993991,1511834779975,1400210722247,34387067687,842929613735,761556488551,847753091559,146030985495,1151371061655,1239451620183,275486251991,309842002231,654110731703,830011147639,17618242039,1237760688399,1203362931087,1656810307919,1665383465423,21475098927,43269498287,88659482479,680530927,1239102981919,619961328543,73083736415,551437800927,6468944191,11308900799,25770852735,51380735]]

def aesNist32RebasedTrace (a : AesByte) : Assignment 41 :=
  fun i => ((aesNist32RebasedTraceBlocks.getD (a.val/32) []).getD (a.val%32) 0).testBit i.val

def aesNist32RebasedTraceCertificate (a : AesByte) : Prop :=
  xagStateCheck aesNist32RebasedSupportCircuit (aesNist32RebasedTrace a) = true ∧
  (∀ i : Fin 9, aesNist32RebasedTrace a (inputIndex 9 32 i) =
    joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true) i) ∧
  (∀ i : Fin 8, xagSupportParity (aesNist32RebasedOutputSupports i) (aesNist32RebasedTrace a) =
    aesMsbAssignment (aesReferenceSbox a) i)

instance (a : AesByte) : Decidable (aesNist32RebasedTraceCertificate a) :=
  inferInstanceAs (Decidable (_ ∧ _ ∧ _))
set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_rebased_trace_certificate_block0 (i : Fin 32) :
    aesNist32RebasedTraceCertificate (aesBlockByte 0 i) := by
  have h : ∀ i : Fin 32, aesNist32RebasedTraceCertificate (aesBlockByte 0 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_rebased_trace_certificate_block1 (i : Fin 32) :
    aesNist32RebasedTraceCertificate (aesBlockByte 1 i) := by
  have h : ∀ i : Fin 32, aesNist32RebasedTraceCertificate (aesBlockByte 1 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_rebased_trace_certificate_block2 (i : Fin 32) :
    aesNist32RebasedTraceCertificate (aesBlockByte 2 i) := by
  have h : ∀ i : Fin 32, aesNist32RebasedTraceCertificate (aesBlockByte 2 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_rebased_trace_certificate_block3 (i : Fin 32) :
    aesNist32RebasedTraceCertificate (aesBlockByte 3 i) := by
  have h : ∀ i : Fin 32, aesNist32RebasedTraceCertificate (aesBlockByte 3 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_rebased_trace_certificate_block4 (i : Fin 32) :
    aesNist32RebasedTraceCertificate (aesBlockByte 4 i) := by
  have h : ∀ i : Fin 32, aesNist32RebasedTraceCertificate (aesBlockByte 4 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_rebased_trace_certificate_block5 (i : Fin 32) :
    aesNist32RebasedTraceCertificate (aesBlockByte 5 i) := by
  have h : ∀ i : Fin 32, aesNist32RebasedTraceCertificate (aesBlockByte 5 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_rebased_trace_certificate_block6 (i : Fin 32) :
    aesNist32RebasedTraceCertificate (aesBlockByte 6 i) := by
  have h : ∀ i : Fin 32, aesNist32RebasedTraceCertificate (aesBlockByte 6 i) := by
    decide
  exact h i

set_option maxHeartbeats 40000000 in
set_option maxRecDepth 16000 in
theorem aes_nist32_rebased_trace_certificate_block7 (i : Fin 32) :
    aesNist32RebasedTraceCertificate (aesBlockByte 7 i) := by
  have h : ∀ i : Fin 32, aesNist32RebasedTraceCertificate (aesBlockByte 7 i) := by
    decide
  exact h i

theorem aes_nist32_rebased_trace_certificate (a : AesByte) :
    aesNist32RebasedTraceCertificate a := by
  have h : ∀ block : Fin 8, ∀ i : Fin 32,
      aesNist32RebasedTraceCertificate (aesBlockByte block i) := by
    intro block
    exact Fin.cases aes_nist32_rebased_trace_certificate_block0 (Fin.cases aes_nist32_rebased_trace_certificate_block1 (Fin.cases aes_nist32_rebased_trace_certificate_block2 (Fin.cases aes_nist32_rebased_trace_certificate_block3 (Fin.cases aes_nist32_rebased_trace_certificate_block4 (Fin.cases aes_nist32_rebased_trace_certificate_block5 (Fin.cases aes_nist32_rebased_trace_certificate_block6 (Fin.cases aes_nist32_rebased_trace_certificate_block7 (fun i => Fin.elim0 i)))))))) block
  let b : Fin 8 := ⟨a.val/32,by have ha := a.isLt; omega⟩
  let i : Fin 32 := ⟨a.val%32,Nat.mod_lt _ (by decide)⟩
  have ha : aesBlockByte b i = a := by
    apply Fin.ext
    simp only [aesBlockByte,b,i,Fin.val_mk]
    omega
  rw [← ha]
  exact h b i

theorem aes_nist32_rebased_support_graph_correct (a : AesByte) :
    ∀ i, xagSupportParity (aesNist32RebasedOutputSupports i)
      (xagEvaluation aesNist32RebasedSupportCircuit
        (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true))) =
      aesMsbAssignment (aesReferenceSbox a) i := by
  obtain ⟨hc,hi,ho⟩ := aes_nist32_rebased_trace_certificate a
  exact xag_checked_trace_output aesNist32RebasedSupportCircuit aesNist32RebasedOutputSupports
    (joinAssignment (aesMsbAssignment a) (fun _ : Fin 1 => true))
    (aesNist32RebasedTrace a) (aesMsbAssignment (aesReferenceSbox a)) hi hc ho


def aesNist32RebasedSupportQubo :
    Quadratic (16+xagOutputAuxiliaryCount aesNist32RebasedSupportCircuit aesNist32RebasedOutputSupports) :=
  constantInputXagQubo aesNist32RebasedSupportCircuit aesNist32RebasedOutputSupports

theorem aes_nist32_rebased_support_qubo_encodes_bytes :
    Encodes
      (fun (ab : AesByte × AesByte)
        (s : Assignment (xagOutputAuxiliaryCount aesNist32RebasedSupportCircuit aesNist32RebasedOutputSupports)) =>
        aesNist32RebasedSupportQubo.eval
          (joinAssignment (joinAssignment (aesMsbAssignment ab.1) (aesMsbAssignment ab.2)) s))
      (fun ab => ab.2 = aesReferenceSbox ab.1) := by
  have he := constant_input_xag_qubo_encodes aesNist32RebasedSupportCircuit aesNist32RebasedOutputSupports
  refine ⟨?_,?_⟩
  · intro ab s
    exact he.nonnegative (aesMsbAssignment ab.1,aesMsbAssignment ab.2) s
  · intro ab
    rw [aesNist32RebasedSupportQubo,he.zero_iff (aesMsbAssignment ab.1,aesMsbAssignment ab.2)]
    simp only [aes_nist32_rebased_support_graph_correct]
    constructor
    · intro h
      exact aes_msb_assignment_injective (funext h)
    · intro h
      rw [h]
      intro i
      rfl

theorem aes_nist32_rebased_support_qubo_encodes_bits :
    Encodes
      (fun (xy : Assignment 8 × Assignment 8)
        (s : Assignment (xagOutputAuxiliaryCount aesNist32RebasedSupportCircuit aesNist32RebasedOutputSupports)) =>
        aesNist32RebasedSupportQubo.eval (joinAssignment (joinAssignment xy.1 xy.2) s))
      (fun xy => aesMsbByte xy.2 = aesReferenceSbox (aesMsbByte xy.1)) := by
  have he := aes_nist32_rebased_support_qubo_encodes_bytes
  refine ⟨?_,?_⟩
  · intro xy s
    have hn := he.nonnegative (aesMsbByte xy.1,aesMsbByte xy.2) s
    simpa only [aes_msb_assignment_byte] using hn
  · intro xy
    have hz := he.zero_iff (aesMsbByte xy.1,aesMsbByte xy.2)
    simpa only [aes_msb_assignment_byte] using hz

theorem aes_nist32_rebased_support_auxiliary_count :
    xagOutputAuxiliaryCount aesNist32RebasedSupportCircuit aesNist32RebasedOutputSupports = 240 := by
  rw [xag_output_auxiliary_count]
  decide

end CryptoQUBO
