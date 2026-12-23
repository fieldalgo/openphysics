# Changed

## English

- Studio CAD worker: **a defeature that succeeded is kept in the import cache and taken again by the next replay of the same document up to it.** Its key is the state after the command: a hash of the worker's sources taken when it was built, the kernel revision, and the document's version, unit, workplanes, files (by ID, SHA-256 and size) and commands up to and including the defeature. The entry holds the defeatured body, the sources of its faces and the defeature's reply, under a checksum. A damaged entry, or one for another key, is not used, and the defeature runs. Entries are written with the rest of the request's cache, only when the request ended within its budget. Refusals are not kept. The commands before the defeature still replay, and those after it run on the body taken from the cache. Replies are byte for byte the same with no cache, an empty cache and a filled one, on corpus documents with a defeature, with an enclosure after it, and through the `--plc` replay.

## 한국어

- Studio CAD 작업기: **성공한 defeature를 가져오기 캐시에 간직하고, 그 명령까지 같은 문서를 다시 재생할 때 그대로 씁니다.** 키는 그 명령 뒤의 상태입니다. 작업기를 빌드할 때 잰 원본의 해시, 커널 판, 그리고 문서의 버전·단위·작업 평면·파일(ID, SHA-256, 크기)과 defeature까지의 명령입니다. 항목에는 defeature한 몸체, 그 면들의 출처, defeature의 응답이 체크섬과 함께 들어 있습니다. 손상된 항목이나 다른 키의 항목은 쓰지 않고 defeature를 다시 실행합니다. 항목은 요청의 나머지 캐시와 함께, 요청이 예산 안에 끝났을 때만 씁니다. 거부는 간직하지 않습니다. defeature 앞의 명령은 여전히 재생되고, 뒤의 명령은 캐시에서 가져온 몸체 위에서 실행됩니다. 말뭉치 문서에 defeature를 붙인 경우, 그 뒤에 감싸기를 붙인 경우, `--plc` 재생에서 캐시 없음·빈 캐시·채워진 캐시의 응답이 바이트 단위로 같습니다.
