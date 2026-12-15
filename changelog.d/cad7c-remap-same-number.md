# Fixed

## English

- `simcase`: **a replaced STEP file whose solid keeps its number but gains or loses faces no longer keeps conditions by face number.** When the solid at an import's number has the same product names but another face count (a hole added, for example) and no other solid can be taken, its faces may be numbered anew, so a condition kept by number could land on another face. Studio now treats it as a remap to the same number: its faces are listed to pick again, and Studio says the face count changed. [CAD document version 7](docs/packages/simcase/cad_document_v7.md).

## 한국어

- `simcase`: **교체한 STEP 파일의 솔리드가 번호는 그대로인데 면이 늘거나 줄면, 더는 면 번호로 조건을 유지하지 않습니다.** 가져오기 번호의 솔리드가 제품 이름은 같지만 면 개수가 다르고(예: 구멍 추가) 대신 고를 솔리드가 없으면, 면 번호가 새로 매겨질 수 있어 번호로 유지한 조건이 다른 면에 놓일 수 있었습니다. 이제 Studio는 이를 같은 번호로의 다시 연결로 다루어 면을 다시 고르도록 적고, 면 개수가 바뀌었다고 알립니다. [CAD 문서 버전 7](packages/simcase/cad_document_v7.md).
