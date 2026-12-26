# Fixed

## English

- `simcase` Studio: **a CAD worker ended at its memory limit is never said to have used just the limit.** The peak of a `CAD_WORKER` `memory` refusal was rounded to the nearest 0.1 MB, so a worker read a few KB above a limit of 150 MB was refused for needing more than 150 MB with a peak of 150.0 MB. It is now rounded up. What is refused does not change (CAD document version 16 section 30).

## 한국어

- `simcase` Studio: **메모리 한도에서 멈춘 CAD 작업기가 한도만큼만 썼다고 말하지 않습니다.** `CAD_WORKER` `memory` 거부의 최고 메모리를 0.1 MB로 반올림했으므로, 150 MB 한도를 몇 KB 넘어 읽힌 작업기는 150 MB보다 많이 필요하다고 거부되면서 최고 메모리는 150.0 MB로 적혔습니다. 이제 올림합니다. 무엇이 거부되는지는 바뀌지 않습니다(CAD 문서 버전 16 30절).
