# Added

## English

- Studio: the 2D physics page runs **`semiconductor.steady2d`** (steady drift–diffusion with a bias sweep), from the shipped pn diode and MOS capacitor or a document. It uses the kind's own grid and sweep, through `simcase.semiconductor2d_mesh` and `simcase.solve_semiconductor2d`.
  - **The sweep.** The slider steps through the bias points, point 0 being the equilibrium. The fields are ψ, n and p on a log scale with a stated floor of 1 m⁻³ (the probe reads the true value), the quasi-Fermi potentials and the recombination rate. The insulator nodes are drawn grey, since the engine has no carriers there.
  - **The contacts.** One row per contact gives every current from the run's summary. A current under its rounding bound reads "below rounding", not as a number, and a warning that names a contact is shown on that contact's row. The current–voltage graph is drawn on log |I| with the sign kept; its range comes from the points above their rounding scale only.
  - **A sweep that stops.** The page names the failed point and the last converged point and voltages, with one next step.
  - **Bounds.** Studio refuses, before the solve, more than 20,000 nodes, more than 400,000 node-steps and a record over 8 MB. These bounds are provisional until they are measured again on the engine's next solver.

  The shell gains a sweep axis, a log colour scale, masked nodes, a current–voltage history and a current balance. Each is additive: the records of the other kinds read as before.

## 한국어

- Studio: 2D 물리 화면이 **`semiconductor.steady2d`**(바이어스를 훑는 정상 드리프트–확산)를 실행합니다. 배포된 pn 다이오드와 MOS 커패시터 예제나 문서에서 시작하며, `simcase.semiconductor2d_mesh`와 `simcase.solve_semiconductor2d`로 이 종류 자체의 격자와 훑기를 씁니다.
  - **훑기.** 슬라이더가 바이어스 점을 넘기고, 점 0은 평형입니다. 장은 ψ, 로그 눈금의 n과 p(바닥 1 m⁻³을 적고, 탐침은 참값을 읽음), 준페르미 전위와 재결합률입니다. 엔진이 절연체에 운반자를 두지 않으므로 절연체 절점은 회색으로 그립니다.
  - **접점.** 접점마다 한 행이 실행 요약의 전류를 모두 보입니다. 반올림 한계 아래의 전류는 숫자 대신 "below rounding"으로 읽고, 접점을 가리키는 경고는 그 접점 행에 보입니다. 전류–전압 그래프는 부호를 지킨 log |I|로 그리며, 범위는 반올림 척도보다 큰 점만으로 정합니다.
  - **멈춘 훑기.** 화면이 실패한 점, 마지막으로 수렴한 점과 그 전압, 다음 단계 하나를 적습니다.
  - **한계.** Studio는 풀기 전에 절점 20,000개, 절점-걸음 400,000, 8 MB 기록을 넘는 것을 거부합니다. 이 한계는 엔진의 다음 해석기에서 다시 잴 때까지 잠정입니다.

  틀에는 훑기 축, 로그 색 눈금, 가린 절점, 전류–전압 이력, 전류 수지가 더해집니다. 모두 덧붙이는 것이라 다른 종류의 기록은 전과 같이 읽습니다.
