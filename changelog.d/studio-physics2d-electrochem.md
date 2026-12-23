# Added

## English

- Studio: the 2D physics page runs **`electrochemistry.secondary2d`** and **`electrochemistry.tertiary2d`**, from the three shipped examples or a document, on the kind's own mesh and solve (`simcase.electrochemistry2d_mesh` and `simcase.solve_electrochemistry2d`).
  - **Fields.** The electrolyte potential, the electrode potential of porous electrodes (grey outside them, where the engine gives no solid phase) and each species' concentration.
  - **Boundaries.** One row per named boundary from the run's summary: the inward current per depth (the column's title gives the sign convention, positive into the electrolyte), its total, the largest overpotential and each species' rate. The charge balance line takes its relative balance from the summary.
  - **In time.** A slider over the states, whose initial state says that nothing is solved yet, and the current history against time.
  - **Long runs.** The page asks before a run estimated over 30 s. This confirmation is a shell option an adapter switches on; the other problem types do not ask. Studio refuses more than 100,000 triangles and a record over 8 MB before the solve.

## 한국어

- Studio: 2D 물리 화면이 **`electrochemistry.secondary2d`**와 **`electrochemistry.tertiary2d`**를 실행합니다. 배포 예제 셋이나 문서에서 시작하며, 이 종류 자체의 메시와 풀이(`simcase.electrochemistry2d_mesh`, `simcase.solve_electrochemistry2d`)를 씁니다.
  - **장.** 전해질 전위, 다공 전극의 전극 전위(엔진이 고체상을 주지 않는 그 밖은 회색), 화학종마다 농도.
  - **경계.** 이름 붙은 경계마다 실행 요약에서 한 행: 깊이당 들어오는 전류(열의 제목이 부호 규약을 말함: 전해질로 들어가면 양수), 그 합, 가장 큰 과전압, 화학종마다 속도. 전하 수지 줄의 상대 수지는 요약의 값입니다.
  - **시간에 따라.** 상태를 넘기는 슬라이더(초기 상태는 아직 풀지 않았다고 말함)와 시간에 따른 전류 이력.
  - **긴 실행.** 추정이 30초를 넘는 실행은 먼저 묻습니다. 이 확인은 어댑터가 켜는 틀의 선택 사항이고, 다른 문제 종류는 묻지 않습니다. Studio는 풀기 전에 삼각형 100,000개 초과와 8 MB 초과 기록을 거부합니다.
