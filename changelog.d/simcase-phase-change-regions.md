# Added

## English

- `simcase`: **`thermal.phase_change2d` on material regions.** A version 1 `2d` component with a background material and features with materials now runs `galerkin.phase_change.solve_phase_change_heat_regions` on the region mesher's mesh. Each region is a melting material (the `phase_change` record) or an inert solid (`thermal_conductivity`, a constant or a temperature table, and `volumetric_heat_capacity`). The initial temperature is uniform or one value per region. Wall temperature, flux and convection go on exterior boundary names only; interface data, a source per region, tables of k by phase, a void region and `physics.<n>.material` are refused by name ([details](docs/packages/simcase/thermal_phase_change2d.md#material-regions)).
  - The result (`thermal.phase_change2d-regions-result-v1`) adds `triangle_regions` and, per region and time, the latent and sensible heat and the melted area; the summary's `regions` block is keyed by region name.
  - Two boundary names on the same mesh edges (a side and a selection of it) are refused by name before the solve, as are a flux or convection on edges another name holds at a temperature.
  - Boundary data on a name without mesh edges (`outer` without a void border, an optional selection that selects nothing) is refused at its key.
  - A wall at the isothermal melting temperature of a region it touches is refused with the region named; regions it does not touch are not asked.
  - `simcase validate` notes, with the new info code `I-CHECKED-AT-RUN`, a wall at a melting temperature and two names that may share edges: `run` checks them on the mesh.
  - Neighbouring walls stepped with the same values share their corner nodes; different values there are refused.
  - A prescribed wall at the first time must agree with the start of every region it touches; the refusal gives the per-time array to write.
  - The shipped example `phase_change_paraffin_in_aluminium` melts about a third of a paraffin slab inside an aluminium wall (illustrative values) in about 3 s. As a document, contact melting of a solid by a hot substrate is within 3.8e-3 of the similarity solution's front.
  - The rectangle form is unchanged: its example gives bit-identical arrays and keeps `thermal.phase_change2d-result-v1`.
- `galerkin.phase_change`: `solve_phase_change_heat_regions` takes `initial_temperature` as `{region name: K}`. Each node then starts at the mixture enthalpy of its regions' own initial temperatures, so a node shared by regions can start partly melted and the total initial heat is each region's own ([details](docs/packages/galerkin/phase_change.md#several-material-regions)).

## 한국어

- `simcase`: **재료 영역의 `thermal.phase_change2d`.** 배경 재료와 재료가 있는 feature를 가진 버전 1 `2d` 구성 요소는 이제 영역 메시 생성기의 메시에서 `galerkin.phase_change.solve_phase_change_heat_regions`를 돌립니다. 영역마다 녹는 재료(`phase_change` 기록)이거나 녹지 않는 고체(`thermal_conductivity`: 상수 또는 온도 표, 그리고 `volumetric_heat_capacity`)입니다. 초기 온도는 균일하거나 영역마다 값 하나입니다. 벽 온도, 열유속, 대류는 바깥 경계 이름에만 줍니다. 경계면 데이터, 영역별 열원, 상별 k 표, 빈 영역, `physics.<n>.material`은 이름을 밝혀 거부합니다([자세히](packages/simcase/thermal_phase_change2d.md#재료-영역)).
  - 결과(`thermal.phase_change2d-regions-result-v1`)는 `triangle_regions`와, 영역과 시각마다 잠열, 현열, 녹은 면적을 더합니다. 요약의 `regions` 블록은 영역 이름을 키로 합니다.
  - 같은 메시 변에 있는 두 경계 이름(한 변과 그 변의 selection)은 풀이 전에 이름을 밝혀 거부하며, 다른 이름이 온도를 고정한 변의 열유속이나 대류도 거부합니다.
  - 메시 변이 없는 이름(빈 영역의 테두리가 없는 `outer`, 아무것도 고르지 않은 optional selection)의 경계 데이터는 그 키에서 거부합니다.
  - 닿는 영역의 등온 녹는점에 있는 벽은 그 영역 이름을 밝혀 거부하며, 닿지 않는 영역은 묻지 않습니다.
  - `simcase validate`는 녹는점의 벽과 변을 함께 쓸 수 있는 두 이름을 새 정보 코드 `I-CHECKED-AT-RUN`으로 알립니다. `run`이 메시에서 확인합니다.
  - 같은 값으로 바꾸는 이웃한 벽은 모서리 절점을 함께 쓰며, 그 절점의 값이 다르면 거부합니다.
  - 첫 시각의 고정 벽 온도는 그 벽이 닿는 모든 영역의 시작 온도와 같아야 하며, 거부할 때 대신 쓸 시각별 배열을 줍니다.
  - 제공 예제 `phase_change_paraffin_in_aluminium`은 알루미늄 벽 안의 파라핀 판(설명용 값)을 약 3 s에 3분의 1쯤 녹입니다. 문서로 돌린 접촉 녹음(뜨거운 기판이 고체를 녹임)은 경계 위치가 상사해와 3.8e-3 안으로 맞습니다.
  - 직사각형 형식은 그대로입니다: 그 예제는 비트 단위로 같은 배열을 주고 `thermal.phase_change2d-result-v1`을 유지합니다.
- `galerkin.phase_change`: `solve_phase_change_heat_regions`가 `initial_temperature`를 `{영역 이름: K}`로 받습니다. 그러면 각 노드는 그 영역들 자신의 초기 온도로 만든 혼합 엔탈피에서 시작하므로, 영역이 공유하는 노드는 일부 녹은 채 시작할 수 있고 전체 초기 열은 각 영역 자신의 열입니다([자세히](packages/galerkin/phase_change.md#여러-재료-영역)).
