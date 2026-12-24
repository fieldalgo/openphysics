# Added

## English

- Studio CAD: **a mesh size far too small for its curved faces is refused by the condition's name.** The refusal (`CAD_MESH_UNSUPPORTED`, `reason` `triangles`) gains `conditions`, the `mesh_size` conditions to make larger; the run's own size and curve tolerance do not help there. A sampling that stops at the limit by the run's size answers as before. [Version 16 section 21.1](docs/packages/simcase/cad_document_v16.md).

## 한국어

- Studio CAD: **곡면에 비해 너무 작은 메시 크기를 그 조건의 이름으로 거부합니다.** 거부(`CAD_MESH_UNSUPPORTED`, `reason` `triangles`)에 크기를 키울 `mesh_size` 조건인 `conditions`가 더해집니다. 이때 실행의 크기와 곡선 허용오차는 도움이 되지 않습니다. 실행의 크기 때문에 샘플링이 한도에서 멈춘 경우의 응답은 전과 같습니다. [버전 16 21.1절](packages/simcase/cad_document_v16.md).
