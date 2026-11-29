# Added

## English

- `simcase` Studio: **thermal stress in the 3D model.**
  - Solid mechanics turns the model's steady heat into a `mechanics.thermoelastic3d` document: Young's modulus, Poisson ratio and expansion coefficient per material, Fixed and Roller supports, and Multiphysics / Thermal expansion with its stress-free temperature.
  - `POST /api/model3d/run` solves it on a server thread with `simcase.solve_thermoelastic3d`, sharing the kept mesh with steady, time-dependent and Joule runs of one geometry.
  - A missing material constant and a Poisson ratio outside (−1, 0.5) are refused in Studio's words before anything starts. Supports that leave the body free, and a mesh over the engine's bound on displacement unknowns, are refused in the engine's words before any solve.
  - The record `mechanics-thermoelastic3d-run-v1` keeps the steady heat values, the largest displacement, the largest von Mises stress per region, the reaction force per support, and the surface displacement and von Mises stress. The run page draws the deformed surface, coloured by |u|, its components, von Mises, the six stress components or temperature; cut, probe, export and Compare follow.

  [3D view, solid mechanics](docs/packages/simcase/studio_3d.md#solid-mechanics-thermal-stress).

## 한국어

- `simcase` Studio: **3D 모델의 열응력.**
  - 고체 역학은 모델의 정상 열을 `mechanics.thermoelastic3d` 문서로 바꿉니다: 재료마다 영률·푸아송 비·팽창 계수, Fixed와 Roller 지지, 응력 없는 온도를 가진 Multiphysics / Thermal expansion.
  - `POST /api/model3d/run`이 서버 스레드에서 `simcase.solve_thermoelastic3d`로 풀며, 한 형상의 정상·시간 의존·줄 실행과 보관 메시를 같이 씁니다.
  - 빠진 재료 상수와 (−1, 0.5) 밖의 푸아송 비는 무엇이든 시작하기 전에 Studio 문구로 거절합니다. 물체를 풀어 두는 지지와 엔진의 변위 미지수 경계를 넘는 메시는 어느 풀이보다 먼저 엔진의 문구로 거절합니다.
  - 기록 `mechanics-thermoelastic3d-run-v1`은 정상 열 값, 최대 변위, 영역별 최대 von Mises 응력, 지지별 반력, 겉면의 변위와 von Mises 응력을 보관합니다. 실행 페이지는 변형된 겉면을 |u|, 그 성분, von Mises, 응력 여섯 성분 또는 온도로 칠해 그리며, 단면·탐침·내보내기·Compare도 따릅니다.

  [3D 보기, 고체 역학](packages/simcase/studio_3d.md#고체-역학열응력).
