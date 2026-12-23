# Changed

## English

- `simcase`: **the CAD document version 16 contract describes an order 2 solve run again after it was stopped at the memory limit.** Section 15.5: the record's `solver` gains `memory_stop` `{"limit_mb", "peak_mb", "mechanism"}` only when the first solve was stopped at the memory limit and the structure was solved again without factorization; the second solve reuses the import and the mesh within the remaining time. Every other record is unchanged. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **CAD 문서 버전 16 계약이 메모리 한도에서 멈춘 뒤 다시 푼 2차 풀이를 적습니다.** 15.5절: 첫 풀이가 메모리 한도에서 멈추고 분해 없이 구조를 다시 풀었을 때만 기록의 `solver`에 `memory_stop` `{"limit_mb", "peak_mb", "mechanism"}`이 더해지며, 두 번째 풀이는 남은 시간 안에서 가져오기와 메시를 다시 씁니다. 다른 기록은 모두 그대로입니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
