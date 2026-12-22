# Added

## English

- `galerkin.circuit_eddy_current`: **diodes and timed switches.** `Diode` is piecewise linear with finite conducting and blocking resistances and a threshold; its states in a step are the unique solution of a complementarity problem. `Switch` toggles at instants on the time grid. A change of state restarts BDF2 with backward Euler, without a new factorization. A switch that interrupts a winding's current is refused by name (a short trial step, with the switch open and held closed, tells an interruption from a commutation or a source that jumps), and `numerical_dissipation` discloses the energy a commutation destroys. Of the gates registered before the code, three clauses are registered, not met: the slope of the error with a copper core (1.69 against 1.7), the order of the leakage energy in the step, and the sign of the smallest step dissipation (−5e-14 against −1e-14, rounding). Uniform time grids of more than about 10,000 steps are no longer refused for the rounding of their instants. [Diodes and switches](docs/packages/galerkin/circuit_eddy_current.md#diodes-and-switches).

## 한국어

- `galerkin.circuit_eddy_current`: **다이오드와 시각이 정해진 스위치.** `Diode`는 유한한 도통·차단 저항과 문턱 전압을 가진 구간 선형 소자이고, 걸음마다 상태는 상보성 문제의 하나뿐인 해입니다. `Switch`는 시간 격자 위의 시각에 상태를 바꿉니다. 상태가 바뀌면 인수분해를 새로 하지 않고 후진 Euler로 BDF2를 다시 시작합니다. 권선 전류를 끊는 스위치는 이름을 들어 거부하고(스위치를 연 채와 닫은 채로 푼 짧은 시험 걸음으로 전류의 전환이나 전원의 급변과 가려냅니다), 전환이 없앤 에너지는 `numerical_dissipation`에 밝힙니다. 코드보다 먼저 등록한 기준 가운데 세 조항은 미충족입니다: 구리 코어가 있을 때 오차의 기울기(1.69, 기준 1.7), 시간 간격에 대한 누설 에너지의 차수, 가장 작은 걸음 소산의 부호(−5e-14, 기준 −1e-14, 반올림). 약 10,000걸음이 넘는 균일한 시간 격자를 시각의 반올림 때문에 거부하던 문제도 고쳤습니다. [다이오드와 스위치](packages/galerkin/circuit_eddy_current.md#diodes-and-switches).
