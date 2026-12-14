# Added

## English

- `galerkin`: **Solder creep material laws, internal only.** The private modules `galerkin._creep` (Garofalo creep at a material point: backward Euler radial return with a consistent tangent, thermal strain and a prescribed temperature history) are validated against closed forms and an independent ODE solve. They have no public API and no `simcase` key; no public solver uses them yet. Registered criteria that are not met are listed with their numbers on the [creep page](docs/packages/galerkin/creep.md) (global Newton on the six-tetrahedron cube: last orders 1.17 and 2.09 against 1.8).

## 한국어

- `galerkin`: **솔더 크리프 재료 법칙(내부 전용).** 비공개 모듈 `galerkin._creep`(재료점의 Garofalo 크리프: 일관 접선을 갖는 후진 Euler 반경 복귀, 열변형률, 주어진 온도 이력)을 닫힌 꼴과 독립 ODE 풀이로 검증했습니다. 공개 API와 `simcase` 키는 없고, 아직 이를 쓰는 공개 솔버도 없습니다. 등록했으나 미달인 기준은 [크리프 문서](packages/galerkin/creep.md)에 숫자와 함께 적었습니다(사면체 여섯 개 정육면체의 전역 Newton: 마지막 차수 1.17, 2.09, 기준 1.8).
