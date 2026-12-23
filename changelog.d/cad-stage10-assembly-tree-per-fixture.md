# Added

## English

- Tests: **every stage 10 assembly fixture's listing tree is checked against its construction, and IA21 runs on the worker.** The stage 10 case tests compare the `tree` of each file in cad_assembly_step_expected.json (and the generated replacing file, after its SHA-256) with the construction's listing, within section 12's tolerances. They also check that the `placement` refusal of an unplaced import and the listing give the same determinant and scale, and run the worker's part of IA21: a unit change to inches, then a replacing file.

## 한국어

- 테스트: **10단계 조립 고정 파일마다 목록의 tree를 만든 그대로와 비교하고, IA21을 작업기로 돌립니다.** 10단계 사례 시험은 cad_assembly_step_expected.json의 파일마다(생성하는 교체 파일은 SHA-256 확인 뒤) `tree`를 만든 쪽의 목록과 §12의 허용오차로 비교합니다. unplaced 가져오기의 `placement` 거부가 목록과 같은 행렬식과 크기를 주는지도 보고, IA21(인치로 단위를 바꾼 뒤 파일 교체)의 작업기 몫을 돌립니다.
