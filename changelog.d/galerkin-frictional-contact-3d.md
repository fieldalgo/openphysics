# Added

## English

- galerkin: **Coulomb friction for 3D contact**. `galerkin.contact3d.solve_frictional_contact_3d` solves small-strain contact of P1 tetrahedral bodies, or of a body and a rigid triangulated surface, with sticking and slipping along a load path. Each step's slip is measured from the previous one, so unloading keeps locked-in stick. A block on a rigid plane starts slipping exactly at Q = μN. Cattaneo–Mindlin partial slip converges, but three of its four registered mesh criteria were not met. `solve_frictionless_contact_3d` results are bit-identical to before. [Usage, validation and limits](docs/packages/galerkin/contact3d.md#coulomb-friction).

## 한국어

- galerkin: **3D 접촉에 Coulomb 마찰을 더했습니다**. `galerkin.contact3d.solve_frictional_contact_3d`는 P1 사면체 물체끼리, 또는 물체와 강체 삼각형 면의 소변형 접촉을 하중 경로를 따라 점착과 미끄럼까지 풉니다. 단계마다 미끄럼을 이전 단계부터 재므로 제하 뒤에도 잠긴 점착이 남습니다. 강체 평면 위 블록은 정확히 Q = μN에서 미끄러지기 시작합니다. Cattaneo–Mindlin 부분 미끄럼은 수렴하지만, 등록한 메시 기준 넷 가운데 셋은 미달입니다. `solve_frictionless_contact_3d`의 결과는 이전과 비트까지 같습니다. [사용법, 검증, 한계](packages/galerkin/contact3d.md#coulomb-마찰).
