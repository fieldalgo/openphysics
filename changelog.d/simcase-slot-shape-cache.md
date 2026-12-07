# Changed

## English

- `simcase`: **Reading a document with many keys is faster.** The slot table compared every path of a document with every pattern of the same length, about 80, and a document with 20,000 geometry parameters took 2.5 s to read, two thirds of it in that comparison. The patterns a path matches now come from a cache keyed by the path's shape: at each position the literal key a pattern names there, any other key, or a list index. Only the form and physics-type guards are evaluated for each path. The same document reads in 1.0 s with the same result; every repository document reads exactly as before.

## 한국어

- `simcase`: **키가 많은 문서를 더 빨리 읽습니다.** 슬롯 표는 문서의 모든 경로를 같은 길이의 패턴 전부(약 80개)와 비교했고, 형상 파라미터가 20,000개인 문서는 읽는 데 2.5초가 걸렸으며 그 2/3가 이 비교였습니다. 이제 경로가 맞는 패턴은 경로의 모양(각 위치에서 어떤 패턴이 그 자리에 적은 리터럴 키, 그 밖의 키, 목록 인덱스)을 키로 한 캐시에서 오고, 경로마다 평가하는 것은 형식과 물리 종류 조건뿐입니다. 같은 문서를 1.0초에 같은 결과로 읽으며, 저장소의 모든 문서는 전과 똑같이 읽힙니다.
