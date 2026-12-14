# Added

## English

- `galerkin`: **Solder creep material laws, internal only.** The private modules `galerkin._creep` (Garofalo creep at a material point: backward Euler radial return with a consistent tangent, thermal strain and a prescribed temperature history) and `galerkin._anand` (Anand viscoplasticity at a material point), and `galerkin._creep3d` (quasistatic creep histories on linear tetrahedra with a global Newton on the consistent tangent), are validated against closed forms and an independent ODE solve. They have no public API and no `simcase` key; no public solver uses them yet. Registered criteria that are not met are listed with their numbers on the [creep page](docs/packages/galerkin/creep.md) (global Newton on the six-tetrahedron cube: last orders 1.17 and 2.09 against 1.8; Anand A3, two cycles against Radau: orders 0.78 to 0.95 outside 1 ± 0.05; 3D creep: Anand Newton order 1.783 < 1.8, energy-balance orders outside 1 ± 0.1, and the 1D cylinder reference's tolerances).
- `physmat`: registers the Garofalo creep constants `creep_coefficient` (1/s), `creep_stress_scale` (1/Pa), `creep_stress_exponent` and `activation_energy` (J/mol) as material data. No public solver consumes them yet; the creep engine is private. [Units](docs/packages/physmat/units.md).

## 한국어

- `galerkin`: **솔더 크리프 재료 법칙(내부 전용).** 비공개 모듈 `galerkin._creep`(재료점의 Garofalo 크리프: 일관 접선을 갖는 후진 Euler 반경 복귀, 열변형률, 주어진 온도 이력)과 `galerkin._anand`(재료점의 Anand 점소성), `galerkin._creep3d`(일관 접선 전역 Newton을 쓰는 선형 사면체의 준정적 크리프 이력)를 닫힌 꼴과 독립 ODE 풀이로 검증했습니다. 공개 API와 `simcase` 키는 없고, 아직 이를 쓰는 공개 솔버도 없습니다. 등록했으나 미달인 기준은 [크리프 문서](packages/galerkin/creep.md)에 숫자와 함께 적었습니다(사면체 여섯 개 정육면체의 전역 Newton: 마지막 차수 1.17, 2.09, 기준 1.8; Anand A3, Radau 대비 두 주기: 차수 0.78~0.95로 1 ± 0.05 밖; 3D 크리프: Anand Newton 차수 1.783 < 1.8, 1 ± 0.1 밖의 에너지 수지 차수, 1D 원통 기준의 공차).
- `physmat`: Garofalo 크리프 상수 `creep_coefficient`(1/s), `creep_stress_scale`(1/Pa), `creep_stress_exponent`, `activation_energy`(J/mol)를 재료 데이터로 등록합니다. 아직 이를 쓰는 공개 솔버는 없고 크리프 엔진은 비공개입니다. [단위](packages/physmat/units.md).
