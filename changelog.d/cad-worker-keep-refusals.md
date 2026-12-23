# Changed

## English

- Studio CAD worker: **a solid that cannot be imported is refused at once the next time.** A solid whose check fails was checked, repaired and checked again on every replay, only to be refused each time. The refusal is now kept in the import cache, for the reasons `invalid` and `open`, and given again in the same words. On three public NIST files a repeated replay takes less than 0.1 s; the first takes 18 to 38 s without a cache. A refusal that more time might change is not kept, and a new version of the worker asks anew. [CAD document version 7](docs/packages/simcase/cad_document_v7.md).

## 한국어

- Studio CAD 작업자: **가져올 수 없는 솔리드는 다음부터 바로 거절합니다.** 지금까지는 검사에 걸린 솔리드를 재생할 때마다 검사하고 고치고 다시 검사한 뒤 매번 거절했습니다. 이제 `invalid`와 `open` 사유의 거절을 가져오기 캐시에 두고 같은 말로 다시 답합니다. 공개 NIST 파일 3개에서 되풀이한 재생은 0.1 s도 걸리지 않습니다. 첫 재생은 캐시 없이 18~38 s가 걸립니다. 시간이 더 있으면 달라질 수 있는 거절은 두지 않으며, 작업자가 새 버전이면 다시 확인합니다. [CAD 문서 버전 7](docs/packages/simcase/cad_document_v7.md).
