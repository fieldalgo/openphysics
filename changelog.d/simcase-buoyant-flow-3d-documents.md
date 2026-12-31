# Added

## English

- `simcase`: **natural convection documents in 3D, `thermal.buoyant3d`.** A `3d` component solves steady laminar Boussinesq convection in its fluid regions together with conduction in its solids, on `galerkin.buoyant_flow3d`. The keys, meanings, defaults, refusals, codes and summary are those of `thermal.buoyant2d`, with heat rates in W; the geometry, mesh and boundary route is that of `thermal.conjugate3d` (a required `mesh.element_size`, the extrude, meshloom or builder route, `selection:` tags, corner tetrahedra split, the reserved `interface`). There is no solver key: sparse LU up to the engine's direct limit of 68,981 unknowns, and GMRES above it up to the engine's 154,457, which needs PyAMG; above the iterative limit, or above the direct one without PyAMG, the document is refused with `E-MESH-COUNT`. The Nusselt number is reported only when two parallel prescribed-temperature planes carry at least 99.9 % of the heat. New codes:
  - `I-ITERATIVE-SOLVE`: the system was solved with GMRES because of its size;
  - `W-OPEN-BOUNDARY`: the engine's open-face warning (a document's unnamed fluid border is refused before the solve);
  - `W-THERMAL-LAYER`: the engine's thermal-layer warning (wall cells thicker than 2.6674 times L Ra^(-1/4));
  - `W-HYDROSTATIC-LOAD`: a load that the pressure balances fills the momentum rows' scale.
  
  As in the 2D kind, a held face beside a convective one raises `W-CONVECTION-CORNER` (its estimate called a lower bound: in 3D it measured about half of the excess) and the engine's temperature outside its data `W-TEMPERATURE-OUTSIDE-DATA`; fewer than 1.5 cells across a gap between walls raises `W-CELLS-ACROSS`; an inlet whose solved flow is more than 1 % off its prescribed one raises `W-PRESCRIBED-FLOW`, and the summary gives `prescribed_flow`. Gravity 0 or beta 0 solves as conduction. Every run, unless `results.mesh_check` is `false`, solves the flow again with the solved temperature held (Stokes with its buoyancy as a body force) on its mesh and on that mesh split into eight, then the temperature with each velocity: a change of the gross wall heat or the temperature range above 2.3 % is `W-MESH-CHANGE`, advising half the element size. Chosen on 16 meshes of a side-heated cube, a shallow box and a heated plate: runs within 1 % changed by at most 0.99 %, runs more than 5 % off by at least 5.37 %. Above 108,676 unknowns of the finer flow, or turned off, the new info code `I-MESH-CHECK-OFF` says that the mesh error was not measured and how to measure it.
  
  The engine's plain-balance warning is `W-ENERGY-BALANCE`, its "inflow without temperature" is `W-BACKFLOW-TEMPERATURE`, and its refusal of differences below its rounding is `E-CONTRACT` at `prescribed_temperature`. Raised after the solve, `W-BACKFLOW-TEMPERATURE` is refused by `simcase run --strict` unless acknowledged. `W-TOP-IS-A-SIDE` is not raised for a physics entry whose `gravitational_acceleration` points along y only: there `top` and `bottom` are the upper and lower faces.
  
  `E-CONTINUATION-STOPPED` carries the count of stalled linear solves. Examples: a 20 mm side-heated air cube (Ra 1.0e4, Nu 1.96 on its 6 mm mesh) and a double-glazing unit with two 20 mm gaps, whose 10 mm mesh carries `W-THERMAL-LAYER`. A run equals the direct engine call bit for bit; at 300 K more the cube's flow moves by 1.2e-15. See [natural convection in 3D documents](docs/packages/simcase/buoyant_flow3d.md).

## 한국어

- `simcase`: **3D 자연 대류 문서 `thermal.buoyant3d`.** `3d` 구성 요소가 `galerkin.buoyant_flow3d`로 유체 영역의 정상 층류 Boussinesq 대류와 고체의 전도를 함께 풉니다. 키, 뜻, 기본값, 거부, 코드, 요약은 `thermal.buoyant2d`의 것이며 열률은 W입니다. 형상, 메시, 경계의 경로는 `thermal.conjugate3d`의 것입니다(필수인 `mesh.element_size`, 압출·meshloom·빌더 경로, `selection:` 태그, 모서리 사면체 나누기, 예약된 `interface`). 해석기 키는 없습니다: 엔진의 직접 풀이 한도인 미지수 68,981개까지 희소 LU, 그 위로 엔진의 154,457개까지는 PyAMG가 필요한 GMRES입니다. 반복 한도 위이거나 PyAMG 없이 직접 풀이 한도 위이면 `E-MESH-COUNT`로 거부합니다. Nusselt 수는 평행한 지정 온도 평면 둘이 열의 99.9 % 이상을 나를 때만 알립니다. 새 코드:
  - `I-ITERATIVE-SOLVE`: 크기 때문에 GMRES로 풂;
  - `W-OPEN-BOUNDARY`: 엔진의 열린 면 경고(문서에서 이름 없는 유체 경계는 풀이 전에 거부);
  - `W-THERMAL-LAYER`: 엔진의 열 경계층 경고(L Ra^(-1/4)의 2.6674배보다 두꺼운 벽 셀);
  - `W-HYDROSTATIC-LOAD`: 압력이 받쳐 주는 하중이 운동량 행의 척도를 채움.
  
  2D 종류처럼 대류 면 옆의 고정 면은 `W-CONVECTION-CORNER`(그 어림을 하한이라 부름: 3D에서 초과분의 약 절반으로 재어짐)를, 엔진의 데이터 밖 온도는 `W-TEMPERATURE-OUTSIDE-DATA`를 냅니다. 벽 사이 틈을 가로지르는 셀이 1.5개보다 적으면 `W-CELLS-ACROSS`를 냅니다. 푼 유량이 지정 유량과 1 % 넘게 다른 입구는 `W-PRESCRIBED-FLOW`를 내며 요약에 `prescribed_flow`가 있습니다. 중력 0이나 beta 0은 전도로 풀립니다. `results.mesh_check`가 `false`가 아니면 모든 실행이 푼 온도를 고정한 채 유동을 다시 풀고(그 부력을 체적력으로 둔 Stokes) 그 메시와 그것을 여덟으로 나눈 메시에서, 이어 각 속도로 온도를 풉니다: 전체 벽 열이나 온도 범위가 2.3 % 넘게 바뀌면 `W-MESH-CHANGE`이며 요소 크기 절반을 권합니다. 옆면을 데운 정육면체, 얕은 상자, 데운 판의 메시 16개에서 골랐습니다: 1 % 안인 실행은 많아야 0.99 %, 5 % 넘게 틀린 실행은 적어도 5.37 % 바뀌었습니다. 더 고운 유동이 미지수 108,676개 위이거나 꺼 두면 새 정보 코드 `I-MESH-CHECK-OFF`가 메시 오차를 재지 않았음과 재는 방법을 알립니다.
  
  엔진의 단순 수지 경고는 `W-ENERGY-BALANCE`, "inflow without temperature"는 `W-BACKFLOW-TEMPERATURE`, 반올림보다 작은 차이에 대한 거부는 `prescribed_temperature`의 `E-CONTRACT`가 됩니다. 풀이 뒤에 나오는 `W-BACKFLOW-TEMPERATURE`는 인정하지 않으면 `simcase run --strict`가 거부합니다. `gravitational_acceleration`이 y 방향만 가리키는 물리 항목에는 `W-TOP-IS-A-SIDE`를 내지 않습니다: 그때 `top`과 `bottom`이 위아래 면입니다.
  
  `E-CONTINUATION-STOPPED`가 멈춘 선형 풀이 수를 가집니다. 예제: 옆면을 데운 20 mm 공기 정육면체(Ra 1.0e4, 6 mm 메시에서 Nu 1.96)와 20 mm 공기층 둘의 이중 유리(10 mm 메시에서 `W-THERMAL-LAYER`가 나옴). 실행은 직접 부른 엔진과 비트 단위로 같고, 300 K를 더해도 정육면체의 유동은 1.2e-15만 움직입니다. [3D 문서의 자연 대류](packages/simcase/buoyant_flow3d.md) 참고.
