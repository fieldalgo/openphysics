# Added

## English

- Tests: **172 broken STEP and IGES files with recorded answers** (`test_studio_cad_broken_files.py`). Four small files are damaged by seeded rules (cut, missing, doubled, reordered and rewired entities and cards, wrong types, numbers, flags, units, line ends and characters); each must import to the recorded volume or be refused with `CAD_IMPORT` and a reason. The macOS and Windows CAD workflow runs them against the answers recorded on Linux, with the import's unit and size tests.

## 한국어

- 시험: **답을 기록한 깨진 STEP·IGES 파일 172개**(`test_studio_cad_broken_files.py`). 작은 파일 네 개를 씨앗이 정한 규칙으로 손상합니다(항목과 카드를 자르고, 빼고, 겹치고, 순서를 바꾸고, 다시 잇고, 형식·숫자·표지·단위·줄 끝·문자를 틀리게 함). 각 파일은 기록된 부피로 들어오거나 `CAD_IMPORT`와 이유로 거부되어야 합니다. macOS·Windows CAD 워크플로가 Linux에서 기록한 답과 맞추어 이 시험과 가져오기의 단위·크기 시험을 돌립니다.
