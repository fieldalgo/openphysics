# Added

## English

- `simcase` Studio: **project file version 3 holds up to four 3D components** (slice S3 of several 3D components; format approved 2026-11-29). There are no new keys. Component N is the N-th `model3d` entry, and each entry's session is that component's own 3D session file with its runs. Studio writes the lowest version that holds the project (no 3D component: version 1; one: version 2; two to four: version 3), so version 1 and 2 files are byte for byte as before. The reader takes versions 1–3: a version 2 file still holds at most one 3D model, and a version 3 file with a fifth is refused by name. Until the model tree shows several components, Studio refuses to open a project of two to four before the tab changes. Checks MC1–MC4, MC6 (file part) and 2- and 4-component round trips. [Project files](docs/packages/simcase/workspace.md#project-files).

## 한국어

- `simcase` Studio: **프로젝트 파일 버전 3이 3D 구성 요소를 넷까지 담습니다**(여러 3D 구성 요소의 slice S3, 형식은 2026-11-29 승인). 새 키는 없습니다. 구성 요소 N은 N번째 `model3d` 항목이고, 각 항목의 세션은 그 구성 요소의 실행을 담은 자체 3D 세션 파일입니다. Studio는 프로젝트를 담는 가장 낮은 버전으로 쓰므로(3D 구성 요소 없음: 버전 1, 하나: 버전 2, 둘에서 넷: 버전 3) 버전 1과 2 파일은 전처럼 바이트까지 같습니다. 읽기는 버전 1–3을 받습니다. 버전 2 파일은 여전히 3D 모델을 많아야 하나 담고, 다섯 번째가 있는 버전 3 파일은 이름을 들어 거부합니다. 모델 트리가 여러 구성 요소를 보여 주기 전까지 Studio는 둘에서 넷을 담은 프로젝트를 탭이 바뀌기 전에 열기를 거부합니다. 확인 MC1–MC4, MC6(파일 부분), 구성 요소 2개·4개 왕복. [프로젝트 파일](packages/simcase/workspace.md#프로젝트-파일).
