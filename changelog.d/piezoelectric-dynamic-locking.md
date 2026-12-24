# Fixed

## English

- `galerkin`, `simcase`: **piezoelectric modes and harmonic response say when linear tetrahedra are too stiff.** At `element_order` 1, their default, a strip with 4 elements through its thickness had its first frequency 12 to 21 % too high and nothing said so. They now give a `LockingWarning` (`W-P1-LOCKING` in documents). Use `element_order: 2`. No result changes. [Estimate and limits](docs/packages/galerkin/structural_harmonic3d.md#when-linear-tetrahedra-are-too-stiff).

## 한국어

- `galerkin`, `simcase`: **압전의 고유 진동과 조화 응답이 선형 사면체가 지나치게 뻣뻣할 때 알립니다.** 기본인 `element_order` 1에서 두께에 요소가 4개인 띠의 첫 진동수가 12~21 % 높은데도 아무 말이 없었습니다. 이제 `LockingWarning`(문서에서는 `W-P1-LOCKING`)을 냅니다. `element_order: 2`를 쓰십시오. 결과는 바뀌지 않습니다. [추정과 한계](packages/galerkin/structural_harmonic3d.md#선형-사면체가-지나치게-뻣뻣할-때).
