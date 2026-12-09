# Added

## English

- Studio CAD: **the mesh and heat routes take models with several bodies, curved faces and faces
  with holes from the worker's PLC version 2**. Sizes follow the run size, a size per body and local
  sizes on faces. Curved facets are kept on their exact surface. Nodes are shared only across bonded
  contact areas. Meshes are checked against the model before they are used. The steady heat solve
  uses a material and heat source per body, and fixed temperature, convection and heat flux
  conditions. It refuses in the contract's order, needs an anchor per thermal group, and saves a
  `cad-steady-heat-v3` record with heat rates per face, condition, interface and body. Studio and the
  worker read version 6 documents once the other stage 4 tracks land. The solve goes through a new
  public function, `simcase.solve_steady_heat3d`: conductivity and source per region, fixed temperatures
  per node, and inward flux and convection per boundary name.
  [CAD document version 6](docs/packages/simcase/cad_document_v6.md#13-implementation-notes).

## 한국어

- Studio CAD: **메시와 열해석 경로가 작업기의 PLC 버전 2로 여러 바디, 곡면, 구멍 난 면이 있는 모델을 받습니다**.
  크기는 실행 크기, 바디마다 크기, 면의 국부 크기를 따릅니다. 곡면 facet은 정확한 곡면 위에 그대로 둡니다. 절점은
  접합된 접촉 영역에서만 공유합니다. 메시는 쓰기 전에 모델과 맞춰 확인합니다. 정상 열해석은 바디마다 재료와 열원,
  고정 온도·대류·열유속 조건을 씁니다. 계약의 순서대로 거부하고, 열 묶음마다 고정점이 필요하며, 면·조건·경계면·
  바디별 열량을 담은 `cad-steady-heat-v3` 기록을 저장합니다. Studio와 작업기는 다른 4단계 갈래가 착지하면 버전 6
  문서를 읽습니다. 풀이는 새 공개 함수 `simcase.solve_steady_heat3d`를 거칩니다. 영역별 열전도율과 열원, 절점별 고정
  온도, 경계 이름별 유입 열유속과 대류를 받습니다. [CAD 문서 버전 6](packages/simcase/cad_document_v6.md#13-구현-메모).
