# Fixed

## English

- Studio CAD worker: **the import cache is limited to 1 GiB.** Nothing removed its files before, so it grew with every STEP or IGES file opened (0.7 to 2.5 MB for each public NIST file). After a write, the files written longest ago are now removed until the rest fits. A write that failed part way, as on a full disk, also left a partial file behind; it is now removed. Replies do not depend on either: a file that is gone is read again. [CAD document version 7](docs/packages/simcase/cad_document_v7.md).

## 한국어

- Studio CAD 작업자: **가져오기 캐시의 크기를 1 GiB로 제한합니다.** 지금까지는 캐시 파일을 지우는 것이 없어서 STEP이나 IGES 파일을 열 때마다 커졌습니다(공개 NIST 파일마다 0.7~2.5 MB). 이제 쓰기가 끝나면 쓴 지 가장 오래된 파일부터 지워 한도에 맞춥니다. 가득 찬 디스크처럼 쓰기가 중간에 실패하면 조각 파일이 남던 문제도 고쳐서 이제 지웁니다. 응답은 어느 쪽에도 기대지 않으며, 지워진 파일은 다시 읽습니다. [CAD 문서 버전 7](packages/simcase/cad_document_v7.md).
