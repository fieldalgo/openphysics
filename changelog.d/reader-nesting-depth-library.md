# Fixed

## English

- `simcase`: **the 64-level nesting bound also holds for Python objects, files without the format 0.3 key and the CLI, which no longer raise `RecursionError`.** `Document.from_dict` of a Python tree nested 2000 deep, `Document.load` or `Document.loads` of a text without the `"openphysics": "0.3"` key nested 100,000 deep, and `simcase validate` or `simcase geometry` on such a file raised a bare `RecursionError` (the CLI with a traceback and exit status 1). Each now refuses with `E-JSON` *the JSON nesting is too deep*, the CLI with exit status 2. A text without the key that `json.loads` reads keeps its format refusal. [Document format](docs/packages/simcase/document_format.md).

## 한국어

- `simcase`: **64단계 겹침 한도가 Python 객체, 형식 0.3 키가 없는 파일, CLI에도 적용되어 더는 `RecursionError`를 내지 않습니다.** 2000단계로 겹친 Python 트리의 `Document.from_dict`, `"openphysics": "0.3"` 키 없이 100,000단계로 겹친 텍스트의 `Document.load`나 `Document.loads`, 그런 파일에 대한 `simcase validate`나 `simcase geometry`는 맨 `RecursionError`를 냈습니다(CLI는 추적 정보와 함께 종료 상태 1). 이제 모두 `E-JSON` *the JSON nesting is too deep*으로 거부하고, CLI는 종료 상태 2로 끝납니다. `json.loads`가 읽는, 키 없는 텍스트는 형식 거부를 그대로 받습니다. [문서 형식](packages/simcase/document_format.md).
