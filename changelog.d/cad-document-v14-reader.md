# Added

## English

- `simcase`: **Studio and the CAD worker read, validate and save CAD document version 14.** Version 14 (stage 7b) adds temperature-dependent materials and coupled solves. A version 13 document, part or assembly, upgrades to it by its version only, as do versions 1 to 12 through 13, alike in Studio, the worker and the server (`cad_replay.DOCUMENT_VERSION` 14). Record readers accept an embedded version 14 document. A file of version 15 or later is refused with `CAD_VERSION_NEWER`. The tables and coupling of version 14 follow.

## 한국어

- `simcase`: **Studio와 CAD 작업기가 CAD 문서 버전 14를 읽고 검사하고 저장합니다.** 버전 14(7b단계)는 온도에 따르는 재료와 연성 풀이를 더합니다. 버전 13 문서(부품이든 조립체든)는 판만 바뀌어 버전 14로 올라가며, 버전 1에서 12도 13을 거쳐 그렇게 올라갑니다. Studio, 작업기, 서버(`cad_replay.DOCUMENT_VERSION` 14)가 똑같이 그렇게 합니다. 기록 읽개는 버전 14 문서를 담은 기록을 받습니다. 버전 15 이상의 파일은 `CAD_VERSION_NEWER`로 거부합니다. 버전 14의 표와 연성은 이어서 들어옵니다.
