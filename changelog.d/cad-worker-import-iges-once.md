# Changed

## English

- Studio CAD worker: **a document that imports many solids of one IGES file translates the file once.** Each `import` translated the whole file to STEP again and read all of it again for the names of its faces. Exporting a document that imports the 125 boxes of one 1.7 MB IGES file, one command each, takes 0.9 s instead of 8.5 s. The replies are byte-identical.

## 한국어

- Studio CAD 작업자: **한 IGES 파일의 솔리드를 여러 개 가져오는 문서에서 파일을 한 번만 변환합니다.** 지금까지는 `import`마다 파일 전체를 다시 STEP으로 변환하고, 면 이름을 찾으려고 그 전체를 다시 읽었습니다. 1.7 MB IGES 파일의 상자 125개를 명령 하나씩으로 가져오는 문서의 내보내기에 8.5 s 대신 0.9 s가 걸립니다. 응답은 바이트까지 같습니다.
