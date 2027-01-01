# Added

## English

- simcase: **The time estimate before a run counts a first-order contact solve.** A structural study that solves a pair in contact is estimated at 1.22 s per 1000 tetrahedra in place of the structure's 0.379, so its expected time, and the warning when that is over the study time limit, reflect the contact. The slope comes from whole contact runs up to 279,296 tetrahedra, set where their trend meets the limit; every measured run is under it. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **실행 전 시간 추정이 1차 접촉 풀이를 셉니다.** 접촉 짝을 푸는 구조 스터디는 구조의 0.379 대신 사면체 1000개마다 1.22초로 추정되어, 예상 시간과 그것이 스터디 시간 한도를 넘을 때의 경고가 접촉을 반영합니다. 기울기는 사면체 279,296개까지의 전체 접촉 실행에서 그 추세가 한도를 만나는 곳에 두었고, 잰 모든 실행이 그 아래에 있습니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
