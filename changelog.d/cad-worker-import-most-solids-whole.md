# Changed

## English

- Studio CAD worker: **a document that imports at least half of a STEP file's solids reads the file whole, once.** When the import cache held only the places of the file's solids (a cache from an earlier version, or one whose whole read was removed to stay within 1 GiB), each solid was read alone, and each such read parsed the whole text. Importing the 260 solids of a 0.7 MiB package file from such a cache now takes 6.2 s instead of 31 s. A document that imports fewer reads its solids alone as before. The replies are byte-identical. [CAD document version 7](docs/packages/simcase/cad_document_v7.md).

## 한국어

- Studio CAD 작업자: **STEP 파일의 솔리드를 절반 이상 가져오는 문서는 파일 전체를 한 번 읽습니다.** 가져오기 캐시에 파일의 솔리드 위치만 있으면(이전 버전이 만든 캐시이거나, 1 GiB를 넘지 않으려고 전체 읽기를 지운 캐시) 솔리드마다 따로 읽었고, 그때마다 텍스트 전체를 해석했습니다. 그런 캐시에서 0.7 MiB 패키지 파일의 솔리드 260개를 가져오는 데 31 s 대신 6.2 s가 걸립니다. 더 적게 가져오는 문서는 전처럼 솔리드를 따로 읽습니다. 응답은 바이트까지 같습니다. [CAD 문서 버전 7](docs/packages/simcase/cad_document_v7.md).
