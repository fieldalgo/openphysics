# Changed

## English

- `simcase` Studio: **the 3D run looks the document's kind up in one table.** The run route, the run part of `/api/model3d/check` and the 3D mesh child take a kind's record format, mesher and solver from `simcase.studio.run_kinds.RUN_KINDS`. The table holds `thermal.steady3d` only, and `thermal.steady3d` behaves exactly as before: check R0-1a measured the same record SHA-256 on main and on this change for both 3D heat cards, and check R0-1b keeps the route's record equal to `build_thermal3d_mesh` + `solve_thermal3d` called directly. A document whose one physics entry is of another kind is refused before anything starts (400, `E-CONTRACT`): "Studio's 3D run does not take thermal.transient3d documents yet; it takes thermal.steady3d." A document without physics keeps its refusal word for word. [3D view, run](docs/packages/simcase/studio_3d.md#run).

## 한국어

- `simcase` Studio: **3D 실행이 문서의 종류를 표 하나에서 찾습니다.** 실행 경로, `/api/model3d/check`의 실행 부분, 3D 메시 자식 프로세스가 종류의 기록 형식, 메셔, 솔버를 `simcase.studio.run_kinds.RUN_KINDS`에서 가져옵니다. 표에는 `thermal.steady3d`만 있고, `thermal.steady3d`는 전과 똑같이 동작합니다: 확인 R0-1a는 두 3D 열 카드 모두 main과 이 변경에서 같은 기록 SHA-256을 쟀고, 확인 R0-1b는 경로의 기록이 `build_thermal3d_mesh` + `solve_thermal3d`를 직접 부른 것과 같게 유지합니다. 물리 항목 하나가 다른 종류인 문서는 아무것도 시작하기 전에 거부합니다(400, `E-CONTRACT`): "Studio's 3D run does not take thermal.transient3d documents yet; it takes thermal.steady3d." 물리가 없는 문서는 거부 문구가 그대로입니다. [3D 보기, 실행](packages/simcase/studio_3d.md#실행).
