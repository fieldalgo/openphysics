# Added

## English

- `simcase`: **Studio matches the contact pairs before and after a change by their geometry.** `cadContactMatch` pairs each contact patch before a change with the patches after it: the same instances, the same surface kind, centroids within max(1e-3 d, 1e-3 mm) (d the larger body diagonal after the change), normals within 1e-3 rad (opposite when the body order flips; a cylinder's axis of either sign) and areas within a factor of 2. Each pair is `kept`, `remapped`, `changed`, `ambiguous`, `gone` or `appeared`. `applyCadContactMatch` rewrites a remapped pair's `separated` entry to the new body IDs and lists every pair in the change's notice with the state the next run will use; `cadContactFlags` lists, on opening a document, each interface entry whose bodies no longer touch as `inert`. A reply without patches is matched by body IDs alone, as before. Each tolerance is tested just inside and just outside its edge. [CAD document version 13](docs/packages/simcase/cad_document_v13.md).

## 한국어

- `simcase`: **Studio가 변경 전후의 접촉 쌍을 기하로 맞춥니다.** `cadContactMatch`는 변경 전 접촉 패치마다 변경 뒤 패치를 짝짓습니다. 같은 인스턴스, 같은 곡면 종류, max(1e-3 d, 1e-3 mm) 안의 중심(d는 변경 뒤 두 몸체 중 큰 대각선), 1e-3 rad 안의 법선(몸체 순서가 바뀌면 반대 방향, 원통 축은 부호 무관), 2배 안의 넓이가 조건입니다. 쌍마다 `kept`, `remapped`, `changed`, `ambiguous`, `gone`, `appeared` 중 하나입니다. `applyCadContactMatch`는 다시 연결된 쌍의 `separated` 항목을 새 몸체 ID로 고쳐 쓰고, 모든 쌍을 다음 실행이 쓸 상태와 함께 변경 알림에 적습니다. `cadContactFlags`는 문서를 열 때 두 몸체가 더는 닿지 않는 경계면 항목을 `inert`로 적습니다. 패치가 없는 응답은 예전처럼 몸체 ID로만 맞춥니다. 허용치마다 경계 바로 안과 바로 밖을 시험합니다. [CAD 문서 버전 13](packages/simcase/cad_document_v13.md).
