# Added

## English

- `simcase.studio`: `cad_mesh.TRANSFER_DEVIATION_HOOK(mesh_role, {tag: deviation_mm}) -> {tag: deviation_mm}`, a test hook that no route sets. In a run on several meshes it sees each mesh's curved deviations once, with the mesh's first part (`electric`, `heat` or `structure`), when the field-transfer limit reads them, and only there: the mesh, its key and its checks keep the PLC's own reply. The version 15 acceptance case TR7 uses it to set the heat mesh's deviations to 0. [CAD document version 15](docs/packages/simcase/cad_document_v15.md).

## 한국어

- `simcase.studio`: 어떤 경로도 설정하지 않는 테스트용 연결점 `cad_mesh.TRANSFER_DEVIATION_HOOK(mesh_role, {tag: deviation_mm}) -> {tag: deviation_mm}`을 추가했습니다. 메시 여럿에서 도는 실행에서 필드 전달 한계가 곡면 편차를 읽을 때 메시마다 한 번, 메시의 첫 부분(`electric`, `heat`, `structure`)과 함께 그 편차를 받으며, 그 자리에서만 쓰입니다. 메시와 그 키와 검사는 PLC의 원래 응답을 씁니다. 버전 15 인수 사례 TR7이 열 메시의 편차를 0으로 넣는 데 씁니다. [CAD 문서 버전 15](packages/simcase/cad_document_v15.md).
