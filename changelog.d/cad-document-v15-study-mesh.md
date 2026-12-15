# Added

## English

- `simcase`: **Studio and the CAD worker read a study's mesh settings of CAD document version 15 alike.** Every study kind but a sweep takes `mesh` `{h_mm, curve_tolerance_mm}`, a Joule study also `electric_mesh` and a thermo-structural study without a heat study `heat_mesh`. Both readers refuse a fault with the same code and pointer, in the contract's order: the object (`CAD_SCHEMA`), then a value's type (`CAD_SCHEMA`), then the run request's range (`CAD_RANGE`). The worker writes the keys in the contract's order. Meshing with these settings is not built yet.

## 한국어

- `simcase`: **Studio와 CAD 작업기가 CAD 문서 버전 15의 스터디 메시 설정을 똑같이 읽습니다.** 훑기를 뺀 모든 스터디 종류는 `mesh` `{h_mm, curve_tolerance_mm}`을, 줄 발열 스터디는 `electric_mesh`도, 열 스터디가 없는 열-구조 스터디는 `heat_mesh`도 받습니다. 두 읽개는 결함을 계약의 순서대로 같은 코드와 포인터로 거부합니다. 객체(`CAD_SCHEMA`), 값의 형(`CAD_SCHEMA`), 실행 요청의 범위(`CAD_RANGE`) 순입니다. 작업기는 키를 계약의 순서로 씁니다. 이 설정으로 메시하는 일은 아직 만들어지지 않았습니다.
