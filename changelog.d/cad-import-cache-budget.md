# Fixed

## English

- Studio CAD worker: **the import cache no longer changes a result.** The worker wrote the kernel's import entries while it read a STEP file, so a replay that Studio stopped at its time limit had already filled the cache, and the next replay of the same file skipped the slow read: three public NIST files timed out with an empty cache and were refused as `invalid` with a filled one. The worker now keeps what a request read in memory and writes it into the cache only at the end of the request, and only when the request ended within the budget Studio passes in `OPENPHYSICS_CAD_STEP_CACHE_BUDGET_S`, the shortest time limit of any request on the same text (also for the `--plc` replay, whose own limit is longer). A stopped request, or one that only a longer limit let finish, leaves the cache as it was; the IGES listing keeps its translation's read the same way. New tests on NIST CTC-05 check what each request leaves in the cache and that a replay gives the same reply with and without it. [CAD document version 7](docs/packages/simcase/cad_document_v7.md).

## 한국어

- Studio CAD 작업기: **가져오기 캐시가 더는 결과를 바꾸지 않습니다.** 작업기는 STEP 파일을 읽는 동안 커널의 가져오기 항목을 캐시에 썼습니다. 그래서 Studio가 시간 한도에서 멈춘 재생도 이미 캐시를 채웠고, 같은 파일의 다음 재생은 느린 읽기를 건너뛰었습니다. 공개 NIST 파일 세 개가 빈 캐시로는 시간을 넘기고, 채워진 캐시로는 `invalid`로 거부됐습니다. 이제 작업기는 요청이 읽은 것을 메모리에 두었다가 요청이 끝날 때, 그리고 Studio가 `OPENPHYSICS_CAD_STEP_CACHE_BUDGET_S`로 넘기는 예산(같은 텍스트에 대한 요청의 가장 짧은 시간 한도, 한도가 더 긴 `--plc` 재생에도 이 값) 안에 끝났을 때만 캐시에 씁니다. 멈춘 요청이나 더 긴 한도 덕에만 끝난 요청은 캐시를 그대로 둡니다. IGES 목록도 번역의 읽기를 같은 방식으로 남깁니다. NIST CTC-05로 각 요청이 캐시에 남기는 것과, 재생이 캐시가 있든 없든 같은 응답을 주는지 새 시험이 확인합니다. [CAD 문서 버전 7](packages/simcase/cad_document_v7.md).
