# Added

## English

- `simcase` Studio: **the elastic solve of a structural or heat-structure study on the bodies it lists** (version 16 sections 18.2 and 18.3), at element order 1 and 2. The listed bodies' tetrahedra get their own node numbering. A contact between two listed bodies stays a contact, and one with a left-out body is a free surface. A left-out body needs no elastic values. Anchor groups count the listed bodies only. The heat is solved on the whole model and read at the listed nodes and edge nodes. A heat coupled back to the structure is refused (`CAD_STUDY_BODIES` `coupled`). A structural condition on a face that touches a left-out body waits for the worker's contact pairs (`CAD_STUDY_BODIES` `not_built` with the condition and the face). Studies that list their bodies stay refused (`not_built`) until the record, the reuse key and the estimate are built.

## 한국어

- `simcase` Studio: **구조 또는 열-구조 연구의 탄성 풀이를 그 연구가 나열한 바디에서만 합니다**(버전 16 18.2, 18.3절). 요소 차수 1과 2에서 됩니다. 나열한 바디의 사면체는 자기 절점 번호를 받습니다. 나열한 두 바디 사이의 접촉은 접촉으로 남고, 빠진 바디와의 접촉은 자유면입니다. 빠진 바디는 탄성 값이 없어도 됩니다. 고정 묶음은 나열한 바디만 셉니다. 열은 모델 전체에서 풀고 나열한 절점과 모서리 절점에서 읽습니다. 구조로 되돌아가 결합된 열은 거부됩니다(`CAD_STUDY_BODIES` `coupled`). 빠진 바디에 닿는 면 위의 구조 조건은 작업기의 접촉 쌍을 기다립니다(조건과 면이 든 `CAD_STUDY_BODIES` `not_built`). 바디를 나열한 연구는 기록, 재사용 키, 추정이 구현될 때까지 계속 거부됩니다(`not_built`).
