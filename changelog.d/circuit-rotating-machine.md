# Added

## English

- `galerkin.circuit_rotating_machine`: **circuits coupled to a 2D machine with a turning rotor.** `solve_circuit_rotating_machine` solves the meshes, magnets, windings and solid conductors of `galerkin.rotating_machine` together with a `Circuit` of resistors, inductors, capacitors, sources, diodes and timed switches, in one linear system per step. Conducting regions without a branch are shorted. A rotor held to refine the time step is refused; `coupling_work` closes the discrete energy identity and is not the work of the torque. A slotless machine on a rectifier and on a six-switch drive equals its lumped model to 8e-11, diode states included; an induction machine is within 0.3 % of its closed form. Of the gates registered before the code, three are registered, not met: the current (0.40 against 3e-2) and the energy balance (1.7e-2 against 1e-2) of a rectifier whose capacitor rings faster than the step resolves, and one comparison that overlooked the restart of BDF2. [Circuits coupled to a 2D rotating machine](docs/packages/galerkin/circuit_rotating_machine.md).
- `galerkin.circuit_eddy_current`: a switch that opens while a current rises, or while a diode or a resistor drives one to 0 within the step, is no longer refused as an interruption. The run is refused only if the current collapses in a trial step 100 times shorter as well. Results do not change.

## 한국어

- `galerkin.circuit_rotating_machine`: **회전자가 도는 2D 기계와 회로의 결합.** `solve_circuit_rotating_machine`은 `galerkin.rotating_machine`의 메시, 자석, 권선, 고체 도체를 저항, 인덕터, 커패시터, 전원, 다이오드, 시각이 정해진 스위치로 된 `Circuit`과 걸음마다 선형계 하나로 함께 풉니다. 가지가 없는 전도 영역은 단락됩니다. 시간 간격을 줄이려고 멈춰 세운 회전자는 거부합니다. `coupling_work`는 이산 에너지 항등식을 닫는 값이며 토크가 한 일이 아닙니다. 정류기와 스위치 여섯 개짜리 구동에 이은 슬롯 없는 기계는 집중 소자 모델과 다이오드 상태까지 8e-11로 같고, 유도기는 닫힌 형식과 0.3 % 안에서 맞습니다. 코드보다 먼저 등록한 기준 가운데 셋은 미충족입니다: 커패시터가 시간 간격보다 빠르게 진동하는 정류기의 전류(0.40, 기준 3e-2)와 에너지 수지(1.7e-2, 기준 1e-2), 그리고 BDF2의 재시작을 놓친 비교 하나입니다. [2D 회전기와 회로의 결합](packages/galerkin/circuit_rotating_machine.md).
- `galerkin.circuit_eddy_current`: 전류가 늘어나는 동안, 또는 다이오드나 저항이 전류를 한 걸음 안에 0으로 몰아가는 동안 열리는 스위치를 더는 끊긴 전류로 거부하지 않습니다. 100배 짧은 시험 걸음에서도 전류가 사라질 때만 거부합니다. 결과는 바뀌지 않습니다.
