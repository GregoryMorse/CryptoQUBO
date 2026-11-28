module
public import CryptoQUBO.LinuxInverse34CertificateNode0MergeData
public import CryptoQUBO.LinuxInverse34CertificateNode0MergeLengthPrefixData
import all CryptoQUBO.LinuxInverse34CertificateNode0MergeLinkPart31
@[expose] public section
set_option autoImplicit false
set_option Elab.async false
set_option maxRecDepth 200000
set_option maxHeartbeats 2000000000
namespace CryptoQUBO

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof1 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix1.length = 256 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix0 ++ optimizedInverse34CertificateNode32SortedChunk1).length = 256
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk1.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof0).trans (congrArg (fun b : Nat => 128 + b) optimizedInverse34CertificateNode0MergeRightChunkLength1))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof2 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix2.length = 384 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix1 ++ optimizedInverse34CertificateNode32SortedChunk2).length = 384
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk2.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof1).trans (congrArg (fun b : Nat => 256 + b) optimizedInverse34CertificateNode0MergeRightChunkLength2))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof3 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix3.length = 512 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix2 ++ optimizedInverse34CertificateNode32SortedChunk3).length = 512
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk3.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof2).trans (congrArg (fun b : Nat => 384 + b) optimizedInverse34CertificateNode0MergeRightChunkLength3))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof4 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix4.length = 640 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix3 ++ optimizedInverse34CertificateNode32SortedChunk4).length = 640
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk4.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof3).trans (congrArg (fun b : Nat => 512 + b) optimizedInverse34CertificateNode0MergeRightChunkLength4))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof5 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix5.length = 768 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix4 ++ optimizedInverse34CertificateNode32SortedChunk5).length = 768
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk5.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof4).trans (congrArg (fun b : Nat => 640 + b) optimizedInverse34CertificateNode0MergeRightChunkLength5))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof6 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix6.length = 896 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix5 ++ optimizedInverse34CertificateNode32SortedChunk6).length = 896
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk6.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof5).trans (congrArg (fun b : Nat => 768 + b) optimizedInverse34CertificateNode0MergeRightChunkLength6))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof7 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix7.length = 1024 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix6 ++ optimizedInverse34CertificateNode32SortedChunk7).length = 1024
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk7.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof6).trans (congrArg (fun b : Nat => 896 + b) optimizedInverse34CertificateNode0MergeRightChunkLength7))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof8 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix8.length = 1152 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix7 ++ optimizedInverse34CertificateNode32SortedChunk8).length = 1152
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk8.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof7).trans (congrArg (fun b : Nat => 1024 + b) optimizedInverse34CertificateNode0MergeRightChunkLength8))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof9 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix9.length = 1280 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix8 ++ optimizedInverse34CertificateNode32SortedChunk9).length = 1280
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk9.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof8).trans (congrArg (fun b : Nat => 1152 + b) optimizedInverse34CertificateNode0MergeRightChunkLength9))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof10 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix10.length = 1408 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix9 ++ optimizedInverse34CertificateNode32SortedChunk10).length = 1408
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk10.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof9).trans (congrArg (fun b : Nat => 1280 + b) optimizedInverse34CertificateNode0MergeRightChunkLength10))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof11 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix11.length = 1536 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix10 ++ optimizedInverse34CertificateNode32SortedChunk11).length = 1536
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk11.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof10).trans (congrArg (fun b : Nat => 1408 + b) optimizedInverse34CertificateNode0MergeRightChunkLength11))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof12 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix12.length = 1664 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix11 ++ optimizedInverse34CertificateNode32SortedChunk12).length = 1664
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk12.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof11).trans (congrArg (fun b : Nat => 1536 + b) optimizedInverse34CertificateNode0MergeRightChunkLength12))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof13 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix13.length = 1792 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix12 ++ optimizedInverse34CertificateNode32SortedChunk13).length = 1792
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk13.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof12).trans (congrArg (fun b : Nat => 1664 + b) optimizedInverse34CertificateNode0MergeRightChunkLength13))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof14 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix14.length = 1920 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix13 ++ optimizedInverse34CertificateNode32SortedChunk14).length = 1920
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk14.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof13).trans (congrArg (fun b : Nat => 1792 + b) optimizedInverse34CertificateNode0MergeRightChunkLength14))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof15 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix15.length = 2048 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix14 ++ optimizedInverse34CertificateNode32SortedChunk15).length = 2048
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk15.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof14).trans (congrArg (fun b : Nat => 1920 + b) optimizedInverse34CertificateNode0MergeRightChunkLength15))

private theorem optimizedInverse34CertificateNode0MergeRightInputLengthProof16 : optimizedInverse34CertificateNode0MergeRightInputLengthPrefix16.length = 2176 := by
  change (optimizedInverse34CertificateNode0MergeRightInputLengthPrefix15 ++ optimizedInverse34CertificateNode32SortedChunk16).length = 2176
  exact List.length_append.trans ((congrArg (fun a : Nat => a + optimizedInverse34CertificateNode32SortedChunk16.length) optimizedInverse34CertificateNode0MergeRightInputLengthProof15).trans (congrArg (fun b : Nat => 2048 + b) optimizedInverse34CertificateNode0MergeRightChunkLength16))

#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof1
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof2
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof3
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof4
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof5
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof6
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof7
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof8
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof9
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof10
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof11
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof12
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof13
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof14
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof15
#print axioms optimizedInverse34CertificateNode0MergeRightInputLengthProof16
end CryptoQUBO
