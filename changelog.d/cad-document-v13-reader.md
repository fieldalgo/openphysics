# Added

## English

- `simcase`: **Studio and the CAD worker read, validate and save CAD document version 13 part documents.** A version 13 file without `kind` is a part document, the version 12 shape with version 13; versions 1–12 are upgraded in memory, and from version 12 only the version changes. Records accept an embedded version 13 document, and a version 14 file is refused with `CAD_VERSION_NEWER`. Assembly documents follow in later changes. [CAD document version 13](docs/packages/simcase/cad_document_v13.md).

## 한국어

- `simcase`: **Studio와 CAD 작업기가 CAD 문서 버전 13 부품 문서를 읽고 검사하고 저장합니다.** `kind`가 없는 버전 13 파일은 부품 문서이며, 버전만 13인 버전 12 형태입니다. 버전 1–12는 메모리에서 올리며, 버전 12에서는 버전만 바뀝니다. 기록은 버전 13 문서를 받고, 버전 14 파일은 `CAD_VERSION_NEWER`로 거부합니다. 조립체 문서는 이후 변경에서 들어옵니다. [CAD 문서 버전 13](packages/simcase/cad_document_v13.md).
