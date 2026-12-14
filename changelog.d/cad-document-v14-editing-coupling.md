# Changed

## English

- `simcase`: **CAD document version 14 states how editing writes a coupling.** `addStudy` and `editStudy` take `coupling` on a `joule` or `thermo_structural` study, in the order of the grammar, without fields set to their defaults and without an empty coupling; a kind change keeps the coupling fields the new kind takes. `materialTable` gives a copy, and null for an unset property too.

## 한국어

- `simcase`: **CAD 문서 버전 14가 편집이 coupling을 쓰는 방식을 적습니다.** `addStudy`와 `editStudy`는 `joule`이나 `thermo_structural` 스터디의 `coupling`을 문법의 순서로, 기본값으로 정한 필드와 빈 coupling 없이 받습니다. 종류를 바꾸면 새 종류가 받는 coupling 필드를 남깁니다. `materialTable`은 사본을 주고, 정하지 않은 속성에도 null을 줍니다.
