# Fixed

## English

- `galerkin`, `simcase`: **harmonic, vibro-acoustic, transient, buckling and explicit runs say when linear tetrahedra are too stiff.** At `element_order` 1, their default, a bent part on few elements could move a fifth of the true amount, a wave on few elements could be wrong in sign, and a column could be given 3.9 times its buckling load, all without a word. They now give a `LockingWarning` (`W-P1-LOCKING` in documents), as natural frequencies did already; random vibration and response spectra give the one of their modes. Use `element_order: 2`, or finer elements in explicit dynamics. No result changes. [Estimate and limits](docs/packages/galerkin/structural_harmonic3d.md#when-linear-tetrahedra-are-too-stiff).

## 한국어

- `galerkin`, `simcase`: **조화 응답, 진동 음향, 시간 응답, 좌굴, 양해법 동역학이 선형 사면체가 지나치게 뻣뻣할 때 알립니다.** 기본인 `element_order` 1에서 적은 요소로 굽는 부품은 참값의 5분의 1만 움직이고, 적은 요소로 나타낸 파동은 부호까지 틀리고, 기둥의 좌굴 하중은 3.9배로 나오는데도 아무 말이 없었습니다. 이제 고유 진동수처럼 `LockingWarning`(문서에서는 `W-P1-LOCKING`)을 냅니다. 무작위 진동과 응답 스펙트럼은 그 모드의 경고를 냅니다. `element_order: 2`를 쓰고, 양해법에서는 요소를 줄이십시오. 결과는 바뀌지 않습니다. [추정과 한계](packages/galerkin/structural_harmonic3d.md#선형-사면체가-지나치게-뻣뻣할-때).
