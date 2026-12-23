# Fixed

## English

- `simcase`: a document of a type without a default study is refused by name when it has no `study` (`E-KEY-MISSING` at `study`), before the type's own checks. The rotating machine, transient eddy current, Darcy, poroelastic, transient heat, transient thermal stress and moisture types ended in a bare `KeyError`.

## 한국어

- `simcase`: 기본 study가 없는 종류의 문서에 `study`가 없으면 그 종류의 검사 전에 이름을 들어 거부합니다(`study`에서 `E-KEY-MISSING`). 회전기, 과도 와전류, Darcy, 다공 탄성, 과도 열, 과도 열응력, 수분 종류는 전에 `KeyError`로 끝났습니다.
