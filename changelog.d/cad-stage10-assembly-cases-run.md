# Added

## English

- Tests: **the stage 10 STEP assembly cases run on the pinned CAD worker.** `test_cad_stage10_assembly_cases.py` lists each case's file, builds the assembly document of cad_document_v16.md section 4.2.2 with a test helper (Studio builds it in its own code), replays it and compares the tree and the placed boxes with the cases' expected values: IA13 to IA16, the mirror and scale cases IA3 and IA4 (the refused unplaced import and the placed import beside), IA17's `source` depth and the worker's part of IA18 to IA20 (the replacing file's placements, and kept placements replayed). Each test says what stays Studio's: the refusal before the build, which instances take a replacing file's placements, and the document-unit conversion.

## 한국어

- 테스트: **10단계 STEP 조립 사례를 고정 CAD 작업기로 돌립니다.** `test_cad_stage10_assembly_cases.py`는 사례마다 파일을 나열하고, cad_document_v16.md §4.2.2의 조립 문서를 시험 도우미로 짓습니다(Studio는 자기 코드로 짓습니다). 그 문서를 재생해 트리와 배치된 상자를 사례의 기대값과 비교합니다. 대상은 IA13~IA16, 거울과 크기 사례 IA3·IA4(거부되는 unplaced 가져오기와 옆의 배치된 가져오기), IA17의 `source` 깊이, IA18~IA20의 작업기 몫(교체 파일의 배치와 유지된 배치의 재생)입니다. 시험마다 Studio 몫으로 남는 것을 적었습니다. 문서를 짓기 전의 거부, 교체 파일의 배치를 받는 인스턴스의 판단, 문서 단위로 바꾸는 규칙입니다.
