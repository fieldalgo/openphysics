# Changed

## English

- Docs: the [register of criteria not met or not decidable](docs/validation/registered-not-met.md) lists every such paragraph, list item and table row of the English pages (the Korean register those of the Korean pages), each with its text copied from the page, the cause and next action quoted from its section or marked "not documented", and the part of the result it leaves not established. Section links replace line numbers. `tools/check_registered_not_met.py --check` runs in required CI and fails when the register and the pages disagree in either direction; the [documentation map](docs/development/documentation.md#registered-criteria-not-met) says how to update it.

## 한국어

- 문서: [등록 후 미충족 또는 판정 불가인 기준 정리표](validation/registered-not-met.md)는 한국어 문서의 그런 문단, 목록 항목, 표의 행을 모두 담습니다(영어 정리표는 영어 문서의 것). 항목마다 문서에서 그대로 옮긴 내용, 같은 절에서 인용한 원인과 다음 조치(없으면 "문서에 없음"), 그 항목이 확립하지 못한 부분을 적습니다. 행 번호 대신 절 링크를 씁니다. `tools/check_registered_not_met.py --check`가 필수 CI에서 돌며, 정리표와 문서가 어느 쪽으로든 어긋나면 실패합니다. 갱신 방법은 [문서 지도](development/documentation.md#등록-후-미충족-기준)에 있습니다.
