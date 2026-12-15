# Changed

## English

- **CAD on macOS and Windows also runs the stage 7c contact cases.** `tests/simcase/test_cad_stage7c_contacts.py` (RC1 to RC13b, 21 tests) now runs on macOS and Windows as well as Linux. These cases cover contact pairs after a part or STEP file is replaced, the record's unconfirmed pairs, and STEP renumbering. The job now expects 32 tests. [Development](docs/development.md#cad-on-macos-and-windows).

## 한국어

- **macOS·Windows의 CAD 워크플로가 7c단계 접촉 사례도 돌립니다.** `tests/simcase/test_cad_stage7c_contacts.py`(RC1–RC13b, 시험 21개)를 이제 Linux뿐 아니라 macOS와 Windows에서도 돌립니다. 이 사례들은 부품이나 STEP 파일을 바꾼 뒤의 접촉 쌍, 기록의 확인되지 않은 쌍, STEP 번호 매김을 다룹니다. 이 job은 이제 시험 32개를 기대합니다. [개발](development.md#macoswindows의-cad).
