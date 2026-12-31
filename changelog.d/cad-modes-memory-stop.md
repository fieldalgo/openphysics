# Fixed

## English

- `simcase` Studio server: a natural-frequency study (`modes`, [CAD document version
  17](docs/packages/simcase/cad_document_v17.md)) whose factorization cannot have its memory under the address-space
  backstop is refused with `CAD_RESULT_LIMIT` `memory`, as a structural study is. SuperLU reports some such failures
  as `SystemError("gstrf was called with invalid arguments")`, not as `MemoryError`; any other `SystemError` stays an
  error. `galerkin.kernels.out_of_memory` gives galerkin's own test of that failure to its callers.

## 한국어

- `simcase` Studio 서버: 주소 공간 상한 아래에서 인수분해가 메모리를 얻지 못한 고유 진동수 스터디(`modes`,
  [CAD 문서 버전 17](packages/simcase/cad_document_v17.md))는 구조 스터디처럼 `CAD_RESULT_LIMIT` `memory`로
  거절합니다. SuperLU는 그런 실패 일부를 `MemoryError`가 아니라 `SystemError("gstrf was called with invalid
  arguments")`로 알립니다. 그 밖의 `SystemError`는 오류로 남습니다. `galerkin.kernels.out_of_memory`는 그 실패를
  가리는 galerkin 자신의 검사를 호출자에게 줍니다.
