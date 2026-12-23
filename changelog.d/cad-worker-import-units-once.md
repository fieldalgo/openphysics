# Changed

## English

- Studio CAD worker: **a document that imports many solids of one STEP file reads the file's length units once.** Each `import` parsed the whole text again to check the unit of its own solid. Importing the 260 solids of a 0.7 MiB package file, one command each, now takes 7.7 s instead of 12.4 s without a cache and 3.6 s instead of 7.2 s after the file was listed. The replies are byte-identical.

## 한국어

- Studio CAD 작업자: **한 STEP 파일의 솔리드를 여러 개 가져오는 문서에서 파일의 길이 단위를 한 번만 읽습니다.** 지금까지는 `import`마다 자기 솔리드의 단위를 확인하려고 텍스트 전체를 다시 해석했습니다. 0.7 MiB 패키지 파일의 솔리드 260개를 명령 하나씩으로 가져오는 데 캐시 없이는 12.4 s 대신 7.7 s, 파일을 목록으로 읽은 뒤에는 7.2 s 대신 3.6 s가 걸립니다. 응답은 바이트까지 같습니다.
