# Fixed

## English

- `galerkin`: the phase-field brittle–ductile engine reports a crack pressed shut in a yielded band. In a fully broken band b(d) = 0, the whole deviator flows into the plastic strain, and the closing check of the brittle engine, which reads the elastic strain, lost the contact: on a 1 mm plate an edge crack pressed shut (314 kN/m against the uncracked 490) was reported open ("the reaction is too large"), and a through crack (208 kN/m) gave no warning. Where the band has flowed, a piece is now judged by its net opening across the band from the total strain, which plastic flow does not enter: negative, it warns `PhaseFieldCrackClosureWarning` and is not compared with split "none"; positive, it is open. The arrays are unchanged, and the 2D brittle engine's results are bit-identical. [Brittle–ductile phase-field fracture](docs/packages/galerkin/phase_field_ductile2d.md#the-band-checks-of-a-yielded-band).

## 한국어

- `galerkin`: 상장 취성–연성 엔진이 항복한 띠에서 눌려 닫힌 균열을 보고합니다. 완전히 부서진 띠에서는 b(d) = 0이라 편차 전체가 소성 변형률로 흐르고, 탄성 변형률을 읽는 취성 엔진의 닫힘 검사가 접촉을 놓쳤습니다: 1 mm 판에서 눌려 닫힌 가장자리 균열(균열 없는 판 490 대 314 kN/m)은 열린 것으로("반력이 너무 큼") 보고되었고, 관통 균열(208 kN/m)은 경고가 없었습니다. 이제 띠가 흐른 곳에서는 조각을, 소성 흐름이 들어가지 않는 전체 변형률에서 띠를 가로지르는 순 벌어짐으로 판정합니다: 음수이면 `PhaseFieldCrackClosureWarning`을 내고 분할 "none"과 비교하지 않으며, 양수이면 열림입니다. 배열은 바뀌지 않고, 2D 취성 엔진의 결과는 비트까지 같습니다. [상장 취성–연성 파괴](packages/galerkin/phase_field_ductile2d.md#항복한-띠의-띠-검사).
