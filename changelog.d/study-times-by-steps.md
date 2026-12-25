# Added

## English

- `simcase`: every transient document type takes its study times by steps, `"time": {"unit": "ms", "start": 0, "stop": 20, "steps": 200}`, in place of the list of `values`. `steps` counts the equal steps, so this is 201 times with both ends, and the log says so. The instants are bit for bit those of the same decimal times written out. `model.json` keeps the document as written. Earlier versions refuse such a document. [Study times by steps](docs/packages/simcase/document_format.md#study-times-by-steps).

## 한국어

- `simcase`: 모든 과도 문서 종류가 연구 시각을 `values` 목록 대신 단계로도 받습니다: `"time": {"unit": "ms", "start": 0, "stop": 20, "steps": 200}`. `steps`는 고른 단계의 수이므로 이것은 양 끝을 포함해 시각 201개이고, 로그에도 그렇게 적힙니다. 시각은 같은 십진 시각을 나열한 것과 비트까지 같습니다. `model.json`은 문서를 적은 그대로 둡니다. 앞 판은 이런 문서를 거부합니다. [단계로 적는 연구 시각](packages/simcase/document_format.md#단계로-적는-연구-시각).
