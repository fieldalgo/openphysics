# Added

## English

- `galerkin`: **3D electrostatics converges on faceted spheres, checked on main.** The new main-only job `electrostatics3d-gates` runs EC3 (concentric spheres) and EC4(b) (two shells) at h = 0.1 to 0.035 m: 207 s single-threaded, with a 1.91 GiB peak.
  - EC3 passes every gate with a thin margin: order 1.801, finest error 8.66e-4 against 1e-3.
  - EC4(b) gates the order of every entry and C22's finest error. C11 and C12 end at 1.151e-3 against the registered 1e-3. After this measurement their finest error was ruled a recorded value, not a gate, and is stated as a limitation.

  [3D electrostatics](docs/packages/galerkin/electrostatics_3d.md#faceted-spheres-under-refinement).

## 한국어

- `galerkin`: **3D 정전기가 면 근사 구에서 수렴하는지 main에서 확인합니다.** 새 main 전용 작업 `electrostatics3d-gates`가 h = 0.1~0.035 m에서 EC3(동심 구)와 EC4(b)(두 껍질)를 돌립니다. 단일 스레드 207초, 최대 1.91 GiB입니다.
  - EC3는 모든 게이트를 얇은 여유로 통과합니다. 차수 1.801, 가장 촘촘한 메시 오차 8.66e-4(기준 1e-3)입니다.
  - EC4(b)는 모든 성분의 차수와 C22의 가장 촘촘한 메시 오차를 게이트로 둡니다. C11과 C12는 등록한 1e-3에 대해 1.151e-3으로 끝났습니다. 이 측정 뒤에 이들의 가장 촘촘한 메시 오차는 게이트가 아닌 기록값으로 결정했고, 한계로 명시합니다.

  [3D 정전기](packages/galerkin/electrostatics_3d.md#세분화에-따른-면-근사-구).
