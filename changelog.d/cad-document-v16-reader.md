# Added

## English

- `simcase`: **Studio and the CAD worker read, validate and save CAD document version 16.** Version 16 (stage 8) adds imports with names and colours, clean-up for analysis and regions. A version 15 document, part or assembly, upgrades to it by its version only, as do versions 1 to 14 through 15, alike in Studio, the worker and the server (`cad_replay.DOCUMENT_VERSION` 16). Record readers accept an embedded version 16 document. A file of version 17 or later is refused with `CAD_VERSION_NEWER`. The new keys of version 16 follow.

## 한국어

- `simcase`: **Studio와 CAD 작업기가 CAD 문서 버전 16을 읽고 검사하고 저장합니다.** 버전 16(8단계)은 이름과 색을 가진 가져오기, 해석을 위한 정리, 영역을 더합니다. 버전 15 문서(부품이든 조립체든)는 판만 바뀌어 버전 16으로 올라가며, 버전 1에서 14도 15를 거쳐 그렇게 올라갑니다. Studio, 작업기, 서버(`cad_replay.DOCUMENT_VERSION` 16)가 똑같이 그렇게 합니다. 기록 읽개는 버전 16 문서를 담은 기록을 받습니다. 버전 17 이상의 파일은 `CAD_VERSION_NEWER`로 거부합니다. 버전 16의 새 키는 이어서 들어옵니다.
