# Added

## English

- `simcase`: **The CAD worker diagnoses an assembly's constraints as Studio does.** The worker's document module gains `constraints::diagnostics`, which runs Studio's procedure (`cadAssemblyDiagnostics`) from the stored placements and writes nothing. It gives the degrees of freedom left, each free instance's motions, the conflicting and redundant constraints, and `CAD_ASSEMBLY_FACE` for a face of the wrong kind. `constraints::check_determined` gives the refusal `CAD_ASSEMBLY_CONSTRAINTS` that meshing, solving and the estimate need. A test compares the two on sixteen assemblies: the same codes, IDs and lists, and numbers within 1e-9 of the model size. [CAD document version 13](docs/packages/simcase/cad_document_v13.md).

## 한국어

- `simcase`: **CAD 작업기가 조립체의 구속을 Studio와 똑같이 진단합니다.** 작업기의 문서 모듈에 `constraints::diagnostics`가 생겼습니다. Studio의 절차(`cadAssemblyDiagnostics`)를 저장된 배치에서 돌리며 아무것도 쓰지 않습니다. 남은 자유도, 자유로운 인스턴스마다의 움직임, 충돌하거나 중복된 구속을 주고, 종류가 맞지 않는 면에는 `CAD_ASSEMBLY_FACE`를 냅니다. `constraints::check_determined`는 메시, 풀이, 추정에 필요한 `CAD_ASSEMBLY_CONSTRAINTS` 거부를 냅니다. 시험 하나가 조립체 열여섯 개에서 둘을 비교합니다: 코드, ID, 목록은 같고 수는 모델 크기의 1e-9 안입니다. [CAD 문서 버전 13](packages/simcase/cad_document_v13.md).
