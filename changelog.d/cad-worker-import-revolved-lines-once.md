# Changed

## English

- Studio CAD worker: **a document that imports many solids with `"surfaces": "analytic"` converts the file's revolved lines once.** Each `import` read the whole text again to find and rewrite them. Exporting a document that imports the 125 revolved parts of one 0.35 MB STEP file, one command each, takes 2.6 s instead of 4.0 s. The replies are byte-identical.

## 한국어

- Studio CAD 작업자: **`"surfaces": "analytic"`으로 솔리드를 여러 개 가져오는 문서에서 파일의 회전 직선을 한 번만 변환합니다.** 지금까지는 `import`마다 텍스트 전체를 다시 읽어 찾고 고쳐 썼습니다. 0.35 MB STEP 파일의 회전 부품 125개를 명령 하나씩으로 가져오는 문서의 내보내기에 4.0 s 대신 2.6 s가 걸립니다. 응답은 바이트까지 같습니다.
