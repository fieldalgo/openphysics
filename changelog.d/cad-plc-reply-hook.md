# Added

## English

- `simcase.studio`: `cad_mesh.PLC_REPLY_HOOK`, a test hook that no route sets: when a test sets it, every `--plc` replay reply passes through it, with the part's resolved mesh settings, before the mesh key and meshing. The version 15 acceptance case TR7 uses it to inject a curved face's `deviation_mm` of 0. [CAD document version 15](docs/packages/simcase/cad_document_v15.md).

## 한국어

- `simcase.studio`: 어떤 경로도 설정하지 않는 테스트용 연결점 `cad_mesh.PLC_REPLY_HOOK`을 추가했습니다. 테스트가 설정하면 모든 `--plc` 재생 응답이 메시 키와 메시 생성 전에 부분의 확정된 메시 설정과 함께 이것을 거칩니다. 버전 15 인수 사례 TR7이 곡면의 `deviation_mm`을 0으로 넣는 데 씁니다. [CAD 문서 버전 15](packages/simcase/cad_document_v15.md).
