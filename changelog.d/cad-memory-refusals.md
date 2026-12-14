# Added

## English

- Studio CAD: a study run, a job run and a steady heat run are **refused for memory** (CAD document version 12, draft). Before meshing, after the element limit, a run whose calibrated peak memory exceeds the limit is refused with `CAD_MESH_LIMIT` reason `memory`, with the estimate and limit in MB. After meshing, the same model on the actual tetrahedra and nodes refuses with `CAD_RESULT_LIMIT` reason `memory`, after the transient history limit. The element refusal now carries `{reason: "elements", estimate, limit}`, as version 9 specified.

## 한국어

- Studio CAD: 연구 실행, 작업 실행, 정상 열 실행이 **메모리로 거부**됩니다(CAD 문서 버전 12 초안). 메시 전에는 요소 한도 다음에, 보정된 최대 메모리가 한도를 넘는 실행을 `CAD_MESH_LIMIT` 사유 `memory`로 거부하고 추정값과 한도를 MB로 줍니다. 메시 뒤에는 같은 모형을 실제 사면체와 절점에 적용해, 과도 이력 한도 다음에 `CAD_RESULT_LIMIT` 사유 `memory`로 거부합니다. 요소 거부는 이제 버전 9에 정한 대로 `{reason: "elements", estimate, limit}`를 담습니다.
