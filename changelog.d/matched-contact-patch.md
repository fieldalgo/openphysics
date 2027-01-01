# Added

## English

- galerkin: **Matched contact warns on a pressing patch too coarse for its force or its largest pressure.** `solve_matched_contact_3d` now judges each pair's pressing vertices after the solve by the rules of `galerkin.contact3d` and warns `CoarseContactWarning` or `ContactPressureWarning` as it does. The rules are one function, `patch_warnings`, that the mortar contact solves now share; their messages are unchanged. See [contact on matched faces](docs/packages/galerkin/matched_contact3d.md).

## 한국어

- galerkin: **맞물린 접촉이 힘이나 가장 큰 압력에 비해 거친 누르는 조각을 경고합니다.** `solve_matched_contact_3d`는 이제 푼 뒤 짝마다 누르는 꼭짓점을 `galerkin.contact3d`의 규칙으로 보고, 그것처럼 `CoarseContactWarning`이나 `ContactPressureWarning`을 냅니다. 규칙은 모르타르 접촉 풀이들이 이제 함께 쓰는 함수 `patch_warnings` 하나이며, 그 메시지는 바뀌지 않았습니다. [맞물린 면의 접촉](packages/galerkin/matched_contact3d.md)을 보십시오.
