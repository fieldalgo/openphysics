# Added

## English

- `galerkin`: **Circuits coupled to 2D transient eddy currents.** `solve_circuit_eddy_current` (planar windings and solid conductors over a length) and `solve_circuit_axisymmetric_eddy_current` (coils) solve linear resistors, inductors, capacitors and voltage and current sources, joined at named nodes by a `Circuit`, together with the field: one linear system per step, BDF2 or backward Euler. Results give the current, voltage and power of every element, node potentials, flux linkages and stored energies. Circuits without a unique solution are refused by name. The gates were registered before the code and all are met: closed-form RLC responses, a copper core against its exact transient, a transformer against its equivalent circuit, the frequency-domain impedances, the scheme's exact power identity (1.6e-12), six injected faults, and stored GetDP values on the same mesh (7.8e-14). Nonlinear elements, motion and 3D are not included. [Circuits and 2D eddy currents](docs/packages/galerkin/circuit_eddy_current.md#validation).

## 한국어

- `galerkin`: **2D 과도 와전류와 회로의 결합.** `solve_circuit_eddy_current`(길이를 가진 평면 권선과 고체 도체)와 `solve_circuit_axisymmetric_eddy_current`(코일)가 선형 저항, 인덕터, 콘덴서, 전압원, 전류원을 자기장과 함께 풉니다. 소자는 `Circuit`이 이름 붙인 절점에서 잇습니다. 걸음마다 한 선형계이며 BDF2 또는 후진 Euler를 씁니다. 결과는 소자별 전류·전압·전력, 절점 전위, 쇄교 자속, 저장 에너지입니다. 해가 하나로 정해지지 않는 회로는 이름을 들어 거부합니다. 기준은 코드보다 먼저 등록했고 모두 충족합니다: RLC 닫힌 꼴, 구리 코어의 엄밀한 과도 해, 변압기 등가 회로, 주파수 영역 임피던스, 시간 적분의 정확한 전력 항등식(1.6e-12), 주입한 결함 여섯, 같은 메시의 GetDP 저장값(7.8e-14). 비선형 소자, 움직임, 3D는 들어 있지 않습니다. [회로와 2D 와전류](packages/galerkin/circuit_eddy_current.md#검증).
