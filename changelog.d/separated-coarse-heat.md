# Fixed

## English

- simcase: **A listed thermo-structural study warns of a separated pair its heat cannot part.** `W-SEPARATED-COARSE` now counts every mesh a part of the run is solved on: the heat of a `thermo_structural` study listing its bodies is solved on the whole mesh, whose glued share was not counted, so a pair the listed mesh parts but the whole mesh glues gave no warning. A pair on both meshes takes one entry, with the larger share. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **나열한 열-구조 스터디가 열 쪽에서 가르지 못한 separated 짝을 알립니다.** `W-SEPARATED-COARSE`는 이제 실행의 한 부분을 푸는 메시를 모두 셉니다. 바디를 나열한 `thermo_structural` 스터디의 열은 전체 메시에서 푸는데 그 메시의 붙은 몫을 세지 않아, 나열한 메시는 가르고 전체 메시는 붙인 짝에 경고가 없었습니다. 두 메시에 모두 나오는 짝은 더 큰 몫으로 한 항목을 받습니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
