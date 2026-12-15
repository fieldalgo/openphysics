# Added

## English

- `simcase`: **the registered cases RC1 to RC11 of CAD stage 7c run on the worker, Studio's modules and the server.** Each replaces a part (or a STEP file by the same text) in a small assembly and checks the contact pairs against what was built: a duplicate part keeps every pair and gives the same run record apart from the run, its cost and the part names; a part 1 mm shorter is `kept` with its `separated` state; a touching body of another ID is `remapped` with its state; two symmetric candidates are `ambiguous`, warned and kept in the record's `unconfirmed_contacts`; the same body on another face is `changed`; a block moved off is `gone`; a new touching body `appeared` bonded; a wall of two slabs keeps the series resistance R = Σ tᵢ/(kᵢA) to 1e-9 through the replacement when bonded and passes no heat when separated; the centroid's and the area's tolerance edges are tested on the worker's own patches; and a reopen of the unconfirmed ambiguous replacement lists the old entry `inert` until it is removed. [CAD document version 13](docs/packages/simcase/cad_document_v13.md).

## 한국어

- `simcase`: **CAD 7c단계의 등록 사례 RC1~RC11을 작업기, Studio 모듈, 서버로 실행합니다.** 각 사례는 작은 조립체에서 부품(또는 같은 텍스트의 STEP 파일)을 교체하고 만든 기하와 접촉 쌍을 비교합니다. 복제한 부품은 모든 쌍을 유지하고, 실행 번호·비용·부품 이름 말고는 같은 실행 기록을 줍니다. 1 mm 짧은 부품은 `separated` 상태와 함께 `kept`입니다. ID가 다른 접촉 몸체는 상태와 함께 `remapped`입니다. 대칭인 후보 둘은 `ambiguous`이고, 경고되며 기록의 `unconfirmed_contacts`에 남습니다. 다른 면에 닿는 같은 몸체는 `changed`, 떨어진 블록은 `gone`, 새로 닿는 몸체는 접합된 `appeared`입니다. 두 판으로 된 벽은 접합일 때 교체를 거쳐도 직렬 저항 R = Σ tᵢ/(kᵢA)를 1e-9까지 유지하고, 분리일 때는 열을 전달하지 않습니다. 중심과 넓이 허용치의 경계를 작업기의 패치로 시험합니다. 확인하지 않은 모호한 교체를 다시 열면 이전 항목을 제거할 때까지 `inert`로 적습니다. [CAD 문서 버전 13](packages/simcase/cad_document_v13.md).
