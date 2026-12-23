# Added

## English

- `simcase`: **Studio and the CAD worker read an import's `accept` alike.** In a version 16 document an `import` may carry `"accept": "kernel_check"` after `surfaces` and before `name` (CAD document version 16 section 4.9); any other value is refused with `CAD_SCHEMA` at `/commands/<i>/accept`, and in a version 15 document the key is unknown. The readers take the key's version from one constant each (`CAD_ACCEPT_VERSION`, `ACCEPT_VERSION`). The worker does not act on it yet. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- `simcase`: **Studio와 CAD 작업기가 가져오기의 `accept`를 똑같이 읽습니다.** 버전 16 문서의 `import`는 `surfaces` 뒤, `name` 앞에 `"accept": "kernel_check"`를 둘 수 있으며(CAD 문서 버전 16 4.9절), 다른 값은 `/commands/<i>/accept`에서 `CAD_SCHEMA`로 거부하고, 버전 15 문서에서는 알 수 없는 키입니다. 읽기는 키의 버전을 각각 상수 하나에서 가져옵니다(`CAD_ACCEPT_VERSION`, `ACCEPT_VERSION`). 작업기는 아직 이 키에 따라 동작하지 않습니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
