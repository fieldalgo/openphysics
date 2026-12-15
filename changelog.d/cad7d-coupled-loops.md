# Added

## English

- `simcase`: **coupled Joule and coupled thermo-elastic runs on several meshes (CAD document version 15, section 9.5).** Each iterate interpolates the heat mesh's temperature onto the electric and structure meshes and projects the Joule and thermoelastic heat onto the heat mesh, through one `plan_transfer3d` per pair of meshes. The temperature change is judged on the heat mesh, the conductivity change on the electric mesh and the displacement change on the structure's. `solve_joule3d_coupled` and `solve_transient_joule3d_coupled` take `transfer` (`to_electric`, `to_heat`), and `solve_transient_thermoelastic3d_coupled` takes `thermo_heat`. Without them the loops are unchanged. See [the CAD support page](docs/packages/simcase/cad_support.md#meshing).

## 한국어

- `simcase`: **메시 여럿에서 도는 결합 줄 발열과 결합 열탄성 실행(CAD 문서 버전 15, 9.5절).** 반복마다 열 메시의 온도를 전기와 구조 메시로 보간하고 줄 발열과 열탄성 발열을 열 메시로 투영하며, 메시 쌍마다 `plan_transfer3d` 하나를 씁니다. 온도 변화는 열 메시에서, 전도도 변화는 전기 메시에서, 변위 변화는 구조 메시에서 판정합니다. `solve_joule3d_coupled`와 `solve_transient_joule3d_coupled`는 `transfer`(`to_electric`, `to_heat`)를, `solve_transient_thermoelastic3d_coupled`는 `thermo_heat`를 받습니다. 이것이 없으면 반복은 그대로입니다. [CAD 지원 범위](packages/simcase/cad_support.md#메시)를 보세요.
