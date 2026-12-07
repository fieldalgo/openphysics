# Added

## English

- `simcase`: **the CAD face tracking acceptance corpus runs against version 4.** The runner opens each fixture through the version 4 reader and reads conditions through Studio's per-face view; no expected result changed. Cases O8 (every corpus file, including five files written by Studio before version 4, re-saves as version 4 with identical replays and conditions), O9 (a newer file is refused with `CAD_VERSION_NEWER` by the reader and the worker) and A14 (a split after a merge gets IDs that occur in no earlier document) are now wired. [CAD face tracking acceptance](docs/packages/simcase/cad_face_tracking_acceptance.md).

## 한국어

- `simcase`: **CAD 면 추적 수용 사례 모음이 버전 4에 대해 실행됩니다.** 실행기는 각 픽스처를 버전 4 읽기로 열고 Studio의 면별 보기로 조건을 읽습니다. 기대 결과는 하나도 바뀌지 않았습니다. 사례 O8(버전 4 이전 Studio가 쓴 파일 다섯 개를 포함한 모음의 모든 파일이 같은 재생과 조건으로 버전 4로 다시 저장됨), O9(더 새 파일은 읽기와 worker 모두 `CAD_VERSION_NEWER`로 거부), A14(병합 뒤의 분할이 앞선 어떤 문서에도 없는 ID를 받음)를 연결했습니다. [CAD 면 추적 수용 기준](packages/simcase/cad_face_tracking_acceptance.md).
