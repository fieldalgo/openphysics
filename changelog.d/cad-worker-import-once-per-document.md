# Changed

## English

- Studio CAD worker: **a document that imports one solid many times reads it once.** Each `import` of the same solid was checked again, and for a STEP file over 1 MiB replayed without an import cache it was read again too. A replay now keeps the solids it has imported and the files it has read until it ends. Exporting a document with 8 imports of one 1.2 MB file takes 1.2 s instead of 8.4 s without a cache, with less memory; one with 64 imports of an 8 kB file takes 0.25 s instead of 0.79 s. The replies are byte-identical.

## 한국어

- Studio CAD 작업자: **같은 솔리드를 여러 번 가져오는 문서에서 그 솔리드를 한 번만 읽습니다.** 지금까지는 같은 솔리드의 `import`마다 검사를 다시 했고, 1 MiB가 넘는 STEP 파일을 가져오기 캐시 없이 재생하면 파일도 다시 읽었습니다. 이제 재생은 가져온 솔리드와 읽은 파일을 끝날 때까지 가지고 있습니다. 1.2 MB 파일을 8번 가져오는 문서의 내보내기는 캐시 없이 8.4 s 대신 1.2 s가 걸리고 메모리도 덜 씁니다. 8 kB 파일을 64번 가져오는 문서는 0.79 s 대신 0.25 s가 걸립니다. 응답은 바이트까지 같습니다.
