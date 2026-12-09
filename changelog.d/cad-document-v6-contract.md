# Added

## English

- Docs: **the planned CAD document version 6 contract** for stage 4 of Studio CAD, meshing and steady heat on every model that version 5 builds. It adds materials and a material, heat source density and mesh size per body; interfaces between bodies that touch over an area, bonded by default or separated; convection, heat flux and local mesh size conditions beside the fixed temperature; meshing of several bodies, curved faces and faces with holes, with curved edges and faces sampled on the exact geometry no coarser than the element size, an optional chord tolerance and the deviation reached reported (worker `--plc` version 2); mesh acceptance checks and a mesh key that leaves out materials and thermal condition values; the order of refusals and an anchor per thermal group; the `cad-steady-heat-v3` record with heat rates per face, condition, interface and body; new refusal codes; the upgrade from version 5; and which files each implementation track owns. Studio does not read or write version 6 yet. [CAD document version 6](docs/packages/simcase/cad_document_v6.md).

## 한국어

- 문서: Studio CAD 4단계(버전 5가 만드는 모든 모델의 메시와 정상 열해석)를 위한 **계획된 CAD 문서 버전 6 계약**을 적었습니다. 재료와 바디마다 재료·열원 밀도·메시 크기, 넓이를 두고 맞닿은 바디 사이의 경계면(기본 접합, 또는 분리), 고정 온도 옆에 대류·열유속·국부 메시 크기 조건, 여러 바디·곡면·구멍 난 면의 메시(곡선 모서리와 곡면은 요소 크기보다 성기지 않게 정확한 형상 위에서 표본, 선택적 현 허용오차, 이른 편차를 알림, 작업기 `--plc` 버전 2), 메시 수용 검사와 재료·열 조건 값을 빼는 메시 키, 거부 순서와 열 묶음마다 고정점, 면·조건·경계면·바디별 열량을 담은 `cad-steady-heat-v3` 기록, 새 거부 코드, 버전 5에서 올리기, 구현 갈래별로 맡는 파일을 더합니다. Studio는 아직 버전 6을 읽거나 쓰지 않습니다. [CAD 문서 버전 6](packages/simcase/cad_document_v6.md).
