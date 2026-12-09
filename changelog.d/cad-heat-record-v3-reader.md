# Added

## English

- `simcase`: **Studio reads `cad-steady-heat-v3` records**, the steady heat results of CAD document version 6: a session keeps them, and a record whose maps are left out keeps its values. A record is accepted only with exactly the fields of the contract (no conductivity in its settings, the versions of the mesh key with the solver and heat adapter 3), a valid version 6 document without unresolved conditions whose every body has a material, and values that name that document's faces, thermal conditions, touching bodies and bodies, with each condition's rate and the balance equal to the sums they are defined as. [CAD document version 6](docs/packages/simcase/cad_document_v6.md#13-implementation-notes).

## 한국어

- `simcase`: **Studio가 `cad-steady-heat-v3` 기록**, 즉 CAD 문서 버전 6의 정상 열해석 결과를 읽습니다. 세션이 이를 담고, 맵을 뺀 기록은 값을 지킵니다. 기록은 계약의 필드만 정확히 가질 때(설정에 열전도율 없음, 메시 키의 버전들과 풀이기·열 어댑터 3), 해결되지 않은 조건이 없고 모든 바디에 재료가 있는 올바른 버전 6 문서를 담을 때, 그리고 값이 그 문서의 면, 열 조건, 맞닿은 바디, 바디를 가리키고 조건마다의 열량과 균형이 정의된 합과 같을 때만 받습니다. [CAD 문서 버전 6](packages/simcase/cad_document_v6.md#13-구현-메모).
