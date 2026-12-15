# Added

## English

- `simcase`: **Studio's study operations take the mesh settings of CAD document version 15.** `addStudy` and `editStudy` write `mesh`, a Joule study's `electric_mesh` and a thermo-structural study's `heat_mesh` in the contract's order, `h_mm` before `curve_tolerance_mm`, and leave out empty settings. `editStudy` clears any of them with null. A kind change keeps `mesh` (not on a sweep) and drops the other keys the new kind does not take, and setting `heat` drops `heat_mesh`. A unit change leaves them unchanged.

## 한국어

- `simcase`: **Studio의 스터디 연산이 CAD 문서 버전 15의 메시 설정을 받습니다.** `addStudy`와 `editStudy`는 `mesh`, 줄 발열 스터디의 `electric_mesh`, 열-구조 스터디의 `heat_mesh`를 계약의 순서로 쓰며(`h_mm` 다음 `curve_tolerance_mm`), 빈 설정은 쓰지 않습니다. `editStudy`는 null로 어느 것이든 지웁니다. 종류를 바꾸면 `mesh`는 지키고(훑기 제외) 새 종류가 받지 않는 다른 키는 버리며, `heat`를 정하면 `heat_mesh`를 버립니다. 단위 바꾸기는 그것들을 그대로 둡니다.
