# Added

## English

- `simcase`: **`replaceCadFile` replaces the text of a STEP file kept in a CAD document, and a run keeps its unconfirmed contact pairs.** The file entry keeps its ID and the imports that read it, so the imported bodies keep theirs; its name, SHA-256, size and text change in one history entry, and a text that version 7 refuses is refused the same way (`CAD_IMPORT`). In an assembly the file is named by its part definition (`<part>:<file>`). A replacement's contact pairs are matched in the same history entry as the edit. A run started while contact pairs are unconfirmed sends them, and its record keeps them in the optional key `unconfirmed_contacts` right after `versions`; the record readers accept the key or its absence, and it is not part of what the record means. [CAD document version 13](docs/packages/simcase/cad_document_v13.md).

## 한국어

- `simcase`: **`replaceCadFile`이 CAD 문서에 담긴 STEP 파일의 텍스트를 바꾸고, 실행은 확인하지 않은 접촉 쌍을 기록에 남깁니다.** 파일 항목은 ID와 그것을 읽는 가져오기를 유지하므로 가져온 몸체도 ID를 유지합니다. 이름, SHA-256, 크기, 텍스트가 한 이력 항목에서 바뀌고, 버전 7이 거부하는 텍스트는 같은 방식으로 거부합니다(`CAD_IMPORT`). 조립체에서는 파일을 부품 정의와 함께 씁니다(`<part>:<file>`). 교체의 접촉 쌍은 편집과 같은 이력 항목에서 맞춥니다. 확인하지 않은 접촉 쌍이 있을 때 시작한 실행은 그 쌍을 보내고, 기록은 `versions` 바로 뒤의 선택 키 `unconfirmed_contacts`에 남깁니다. 기록 판독기는 이 키가 있든 없든 받아들이며, 이 키는 기록의 뜻에 들지 않습니다. [CAD 문서 버전 13](packages/simcase/cad_document_v13.md).
