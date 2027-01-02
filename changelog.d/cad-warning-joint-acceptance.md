# Added

## English

- `simcase`: **acceptance cases for warned imports and per-body joint stress, registered before implementation.** The corpus `tests/simcase/cad_warning_joint_cases.json` holds WR1 to WR4 (a solid failing only listed kernel tests opens with a warning when the document records acceptance; without acceptance, with another test, or with a disagreeing volume it stays refused) and JS1 to JS4 (two bonded tubes whose joint stress is exact, 261.58 and 96.30 MPa, at orders 1 and 2; one-body records the same to the bit; `analysis_adapter` 3 only on changed records). [Warned import and joint stress acceptance](docs/packages/simcase/cad_warning_joint_acceptance.md).
- `simcase`: **a runner for the warned-import and joint-stress cases.** `tests/simcase/test_cad_warning_joint_runner.py` runs WR1 to WR5 and JS1 to JS4 on Studio's server and the CAD worker, with the registered expectations unchanged. WR5, registered undecided, now expects the decided section 4.10 behaviour: the solid opens with the import's volume-check warning and is not refused. On main `382636c12a` all nine pass.

## 한국어

- `simcase`: **경고 붙은 가져오기와 물체별 접합면 응력의 수용 사례를 구현 전에 등록했습니다.** 모음 `tests/simcase/cad_warning_joint_cases.json`은 WR1–WR4(목록에 있는 커널 시험에만 떨어지는 솔리드는 문서가 받아들임을 적으면 경고와 함께 열리고, 받아들임이 없거나 다른 시험에 떨어지거나 부피가 맞지 않으면 거부 유지)와 JS1–JS4(접합면 응력이 정확히 261.58과 96.30 MPa인 접합된 두 관, 1차와 2차; 물체 하나인 기록은 비트까지 같음; 바뀐 기록에만 `analysis_adapter` 3)를 담습니다. [경고 붙은 가져오기와 접합면 응력 수용 기준](packages/simcase/cad_warning_joint_acceptance.md).
- `simcase`: **경고 붙은 가져오기와 접합면 응력 사례의 실행기.** `tests/simcase/test_cad_warning_joint_runner.py`가 WR1–WR5와 JS1–JS4를 Studio 서버와 CAD 워커에서 돌리며, 등록된 기대는 바꾸지 않습니다. 미정으로 등록했던 WR5는 이제 정해진 4.10절 동작을 기대합니다. 솔리드는 가져오기의 부피 검사 경고와 함께 열리고 거부되지 않습니다. main `382636c12a`에서 아홉 개 모두 통과합니다.
