# Added

## English

- simcase: **A version 17 CAD document can set a pair of touching bodies in `contact`.** Studio and the CAD worker read the interface state `contact` beside `separated` and refuse it in a document of version 16 or earlier, and any other state, with `CAD_SCHEMA` at the entry's `state`. Studio's editing sets a pair in contact, changes an entry's state in place and removes it for bonded. Shared reader cases hold Studio and the worker to the same codes and paths. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **버전 17 CAD 문서는 닿은 두 바디의 짝을 `contact`로 둘 수 있습니다.** Studio와 CAD 작업기는 `separated` 곁에 접촉면 상태 `contact`를 읽고, 버전 16 이하 문서의 그것과 다른 모든 상태를 항목의 `state`에서 `CAD_SCHEMA`로 거절합니다. Studio의 편집은 짝을 접촉으로 두고, 항목의 상태를 제자리에서 바꾸고, 접합이면 항목을 지웁니다. 함께 쓰는 읽기 사례가 Studio와 작업기를 같은 코드와 경로에 묶습니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
