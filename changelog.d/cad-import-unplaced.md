# Added

## English

- CAD worker: **an import may read its solid unplaced (`"unplaced": true`, cad_document_v16.md section 4.2.3,
  draft):** the solid at its occurrence, after the import's checks and repair, moved back by the inverse of the
  transform the file composes there, so the body is its product's own geometry, with the placed read's faces, face
  order and sources (the kernel's rigid move keeps the record's faces in place). The key is `true` only, with a
  non-empty occurrence, from version 16; an occurrence the file mirrors or scales is refused `CAD_IMPORT`
  `placement`. Studio's document reader does not take the key yet.

## 한국어

- CAD 작업기: **가져오기가 솔리드를 배치를 풀어 읽을 수 있습니다(`"unplaced": true`, cad_document_v16.md 4.2.3절,
  초안).** 그 배치의 솔리드를 가져오기의 검사와 수리 뒤에, 파일이 그곳에 합성한 변환의 역으로 되돌려 놓으므로, 바디는
  그 제품 자신의 형상이고 면과 면 순서와 출처는 배치된 읽기의 것 그대로입니다(커널의 강체 이동은 레코드의 면을 제자리에
  둡니다). 키는 `true`만, 비지 않은 occurrence와 함께, 버전 16부터입니다. 파일이 대칭하거나 크기를 바꾸는 배치는
  `CAD_IMPORT` `placement`로 거부합니다. Studio의 문서 읽기는 아직 이 키를 받지 않습니다.
