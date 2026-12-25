# Changed

## English

- `simcase` Studio CAD: **heat and electric runs take meshes of up to 900,000 tetrahedra; a run with a structure keeps 600,000.** Before meshing, a steady or transient heat, electric or Joule run is refused only when its estimate passes 1.5 × 900,000, since a mesh has 0.81 to 1.39 times the estimate; a mesh over 900,000 is then refused. A structural or thermo-structural run is refused before meshing as before, and also on a mesh of more than 600,000 tetrahedra, a mesh kept from a heat run included (`CAD_MESH_LIMIT` `reason` `structure_elements`); the mesh stays kept for heat and electric runs. The mesh route builds up to 900,000 and its reply says `heat_electric_only` when the mesh is over 600,000. The time and memory limits still refuse on their own: a transient heat run on 900,000 tetrahedra is refused for time above about 637 steps. Other 3D documents keep their limit of 600,000. [CAD document version 16 section 24](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase` Studio CAD: **열과 전기 실행은 사면체 900,000개까지의 메시를 받고, 구조가 든 실행은 600,000개를 그대로 둡니다.** 메시는 추정의 0.81~1.39배이므로, 정상 열, 과도 열, 전기, 줄 가열 실행은 메시 전에 추정이 1.5 × 900,000을 넘을 때만 거부합니다. 그다음 900,000개를 넘는 메시를 거부합니다. 구조와 열-구조 실행은 메시 전에 전과 같이 거부하고, 사면체가 600,000개보다 많은 메시도 거부합니다. 열 실행에서 간직한 메시도 그렇습니다(`CAD_MESH_LIMIT` `reason` `structure_elements`). 메시는 열과 전기 실행을 위해 간직됩니다. 메시 경로는 900,000개까지 만들고, 메시가 600,000개를 넘으면 답에 `heat_electric_only`를 적습니다. 시간과 메모리 한도는 그대로 따로 거부합니다: 사면체 900,000개의 과도 열 실행은 약 637단계를 넘으면 시간으로 거부됩니다. 다른 3D 문서는 한도 600,000을 그대로 둡니다. [CAD 문서 버전 16 24절](packages/simcase/cad_document_v16.md).
