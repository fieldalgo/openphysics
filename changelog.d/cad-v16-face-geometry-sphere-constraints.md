# Changed

## English

- `simcase`: **the CAD document version 16 draft of face geometry says how an assembly's constraint diagnostics read a sphere face.** Section 10: with `--face-geometry` a sphere's assembly row has a `geometry` with neither `normal` nor `axis`, and the constraint diagnostics read it as a face of no usable form, as they read any other surface. Without the option nothing changes. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **CAD 문서 버전 16의 면 기하 초안이 조립체 구속 진단이 구의 면을 어떻게 읽는지 말합니다.** 10절: `--face-geometry`가 있으면 구의 조립체 행에 `normal`도 `axis`도 없는 `geometry`가 있고, 구속 진단은 이를 다른 곡면처럼 쓸 수 있는 꼴이 없는 면으로 읽습니다. 선택이 없으면 아무것도 바뀌지 않습니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
