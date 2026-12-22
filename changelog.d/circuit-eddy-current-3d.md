# Added

## English

- `galerkin.circuit_eddy_current3d` (internal module): **circuits coupled to 3D transient eddy currents.** `solve_circuit_eddy_current_3d` solves stranded coils and solid conductors of the Nédélec engine together with a `Circuit` of resistors, inductors, capacitors, sources, diodes and timed switches, in one linear system per step. `factorizations="one"` keeps a single sparse LU and solves the other step coefficients by preconditioned conjugate gradients. A coil whose current goes through a ring-shaped void of the mesh is refused by name. A wire on R and C and a loaded current transformer are within 7e-4 and 1.1e-2 of their closed forms. Of the gates registered before the code, these are registered, not met: the energy identity (2.9e-10 and 3.5e-11 against 1e-11) and one comparison of currents (2.8e-10 against 1e-10), by the rounding of circuits with diodes; and the refusal of a cut current that varying walls drive. [Circuits coupled to 3D transient eddy currents](docs/packages/galerkin/circuit_eddy_current_3d.md).

## 한국어

- `galerkin.circuit_eddy_current3d`(내부 모듈): **3D 과도 와전류와 회로의 결합.** `solve_circuit_eddy_current_3d`는 Nédélec 엔진의 연선 코일과 고체 도체를 저항, 인덕터, 커패시터, 전원, 다이오드, 시각이 정해진 스위치로 된 `Circuit`과 걸음마다 선형계 하나로 함께 풉니다. `factorizations="one"`은 희소 LU 하나만 보관하고 다른 시간 계수는 전처리한 켤레 기울기로 풉니다. 전류가 메시의 고리 모양 빈 곳을 지나는 코일은 이름을 들어 거부합니다. R과 C에 이은 도선과 부하가 걸린 변류기는 닫힌 형식과 7e-4, 1.1e-2 안에서 맞습니다. 코드보다 먼저 등록한 기준 가운데 미충족인 것: 다이오드가 있는 회로의 반올림에서 온 에너지 항등식(2.9e-10과 3.5e-11, 기준 1e-11)과 전류 비교 하나(2.8e-10, 기준 1e-10), 그리고 변하는 벽이 흘리는 전류를 끊었을 때의 거부. [3D 과도 와전류와 회로의 결합](packages/galerkin/circuit_eddy_current_3d.md).
