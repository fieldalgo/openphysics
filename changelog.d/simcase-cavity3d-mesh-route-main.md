# Added

## English

- `simcase`: **the analytic convergence of `em.cavity3d` on the mesh route runs on main.** In `geometry3d-full-cavity`, `tests/simcase/test_cavity3d_mesh_route_main.py` takes the empty PEC unit cube, an ε_r = 4 slab over its lower half and the cube with a magnetic wall on x0 through `simcase.run` at 0.24, 0.12 and 0.06 m against analytic modes. The errors fall at least-squares orders 2.63, 1.77 and 2.88 and end at 3.8e-4, 9.0e-4 and 1.4e-4 (gates: order 1.5; 1e-2, 2e-2, 1e-2). A recorded study gives the wall-loss Q of a copper floor within 0.8 % of the analytic value at 0.06 m, and `studies/cavity3d_mesh_route_size.py` records the time and memory behind the free-edge bounds. [Cavities meshed by element size](docs/packages/simcase/cavity3d.md#3d-component-with-meshelement_size).

## 한국어

- `simcase`: **메시 경로 `em.cavity3d`의 해석적 수렴을 main에서 실행합니다.** `geometry3d-full-cavity`에서 `tests/simcase/test_cavity3d_mesh_route_main.py`가 빈 PEC 단위 정육면체, 아래 절반에 ε_r = 4 슬랩이 있는 정육면체, x0에 자기 벽이 있는 정육면체를 0.24, 0.12, 0.06 m에서 `simcase.run`으로 풀어 해석적 모드와 비교합니다. 오차는 최소제곱 차수 2.63, 1.77, 2.88로 줄어 3.8e-4, 9.0e-4, 1.4e-4에 이릅니다(기준: 차수 1.5, 1e-2, 2e-2, 1e-2). 기록 스터디는 구리 바닥의 벽 손실 Q가 0.06 m에서 해석값과 0.8 % 안임을 보이고, `studies/cavity3d_mesh_route_size.py`는 자유 변 한도의 근거인 시간과 메모리를 기록합니다. [요소 크기로 메시한 공동](packages/simcase/cavity3d.md#meshelement_size를-쓰는-3d-구성-요소).
