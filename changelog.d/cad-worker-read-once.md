# Changed

## English

- Studio CAD worker: **a STEP file is read and checked once.** The list of a file's solids did not keep what it read, and a replay asked the import cache for the selected solid alone, so the first replay after the list, and the second one of a file replayed without it, read the file and ran the kernel's check of its parts again. A whole read is now kept with the result of that check, and every later list and replay of the same text uses it. On seven public NIST files the first replay after the list takes 34.8 s instead of 65.6 s in total; the replies are byte-identical. The first list of a file takes as long as before. An entry that is missing, damaged, or made from another text, kernel or setting is not used, and the file is read again. [CAD document version 7](docs/packages/simcase/cad_document_v7.md).

## 한국어

- Studio CAD 작업자: **STEP 파일을 한 번만 읽고 검사합니다.** 지금까지 파일의 솔리드 목록은 읽은 결과를 남기지 않았고, 재생은 가져오기 캐시에서 고른 솔리드만 찾았습니다. 그래서 목록 뒤의 첫 재생과, 목록 없이 재생한 파일의 두 번째 재생이 파일을 다시 읽고 커널의 부품 검사도 다시 했습니다. 이제 파일 전체를 읽은 결과를 그 검사의 결과와 함께 남기고, 같은 텍스트의 이후 목록과 재생이 모두 그것을 씁니다. 공개 NIST 파일 7개에서 목록 뒤 첫 재생이 합계 65.6 s 대신 34.8 s가 걸리며, 응답은 바이트까지 같습니다. 파일의 첫 목록은 전과 같은 시간이 걸립니다. 저장한 결과가 없거나 손상되었거나 다른 텍스트, 커널, 설정에서 만든 것이면 쓰지 않고 파일을 다시 읽습니다. [CAD 문서 버전 7](packages/simcase/cad_document_v7.md).
