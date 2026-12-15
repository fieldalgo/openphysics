# Added

## English

- `simcase`: **Studio and the CAD worker read, validate and save CAD document version 15.** Version 15 (stage 7d) adds a mesh per study and field transfer between meshes. A version 14 document, part or assembly, upgrades to it by its version only, as do versions 1 to 13 through 14, alike in Studio, the worker and the server (`cad_replay.DOCUMENT_VERSION` 15). Record readers accept an embedded version 15 document. A file of version 16 or later is refused with `CAD_VERSION_NEWER`. The study mesh keys of version 15 follow.

## 한국어

- `simcase`: **Studio와 CAD 작업기가 CAD 문서 버전 15를 읽고 검사하고 저장합니다.** 버전 15(7d단계)는 스터디마다의 메시와 메시 사이 장 옮기기를 더합니다. 버전 14 문서(부품이든 조립체든)는 판만 바뀌어 버전 15로 올라가며, 버전 1에서 13도 14를 거쳐 그렇게 올라갑니다. Studio, 작업기, 서버(`cad_replay.DOCUMENT_VERSION` 15)가 똑같이 그렇게 합니다. 기록 읽개는 버전 15 문서를 담은 기록을 받습니다. 버전 16 이상의 파일은 `CAD_VERSION_NEWER`로 거부합니다. 버전 15의 스터디 메시 키는 이어서 들어옵니다.
