# Added

## English

- `simcase`: **CAD runs on several meshes, with one-way field transfer (CAD document version 15, sections 9 and 10).** A study whose parts resolve to different settings meshes each part once and solves it on its own mesh. The Joule heat moves from the electric mesh to the heat mesh by a conservative projection rescaled per body, and the temperature moves from the heat mesh to the structure's by P1 interpolation, through the new exports `simcase.interpolate_nodal3d` and `simcase.project_density3d`. A target point outside its body beyond the limit of section 9.4, or meshes of different bodies, are refused with `CAD_TRANSFER`. The record adds `meshes` after `mesh` and `transfers` after `versions`. A run on one mesh records exactly as in version 14. A coupled loop across meshes is not implemented yet. See [the CAD support page](docs/packages/simcase/cad_support.md#meshing) and [the transfer functions](docs/packages/simcase/thermal_steady3d.md#on-an-existing-mesh).

## 한국어

- `simcase`: **메시 여럿에서 한 방향 필드 전달과 함께 도는 CAD 실행(CAD 문서 버전 15, 9절과 10절).** 부분마다 설정이 다르게 정해진 연구는 부분마다 메시를 한 번 만들고 각자의 메시에서 풉니다. 줄 발열은 바디마다 다시 축척하는 보존 투영으로 전기 메시에서 열 메시로, 온도는 P1 보간으로 열 메시에서 구조 메시로 옮기며, 새로 내보내는 `simcase.interpolate_nodal3d`와 `simcase.project_density3d`를 씁니다. 9.4절의 한계를 넘어 자기 바디 밖에 있는 대상 점이나 바디가 다른 메시는 `CAD_TRANSFER`로 거부합니다. 기록에는 `mesh` 뒤에 `meshes`, `versions` 뒤에 `transfers`가 붙습니다. 메시 하나인 실행은 버전 14와 똑같이 기록합니다. 메시 여럿에 걸친 결합 반복은 아직 구현되지 않았습니다. [CAD 지원 범위](packages/simcase/cad_support.md#메시)와 [전달 함수](packages/simcase/thermal_steady3d.md#이미-있는-메시에서)를 보세요.
