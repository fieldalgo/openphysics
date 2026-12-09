# Changed

## English

- `galerkin`: **internal only: no module reads another module's private names again**, so `tests/galerkin/test_layers.py` passes. The P2 triangle helpers that the 2D electrostatic, magnetostatic, eddy-current and Stokes solvers share are public names of the package-private `_electrostatics_p2`; the permeability, conductor and flux-wall inputs that `magnetostatics` and `eddy_current` share moved unchanged to the new package-private `_magnetostatics_common`; the nonlinear solve evaluates the B-H laws of `FrohlichBH` and `BHCurve` from the new package-private `_bh_laws`, keeping the constants fixed at construction and reading the curves' public attributes at each call as before; the impedance-wall mass that `material_cavity` and `maxwell3d` share moved to `_cavity_common`; and `_thermal3d.source_load` and two private classes' members lost their underscore. Public names, signatures and results are unchanged. [Architecture](docs/architecture.md#inside-galerkin-core-physics-and-coupling).

## 한국어

- `galerkin`: **내부 정리만: 어떤 모듈도 다시 다른 모듈의 비공개 이름을 읽지 않으므로** `tests/galerkin/test_layers.py`가 통과합니다. 2D 정전기·정자기·와전류·Stokes 솔버가 함께 쓰는 P2 삼각형 helper는 패키지 비공개 `_electrostatics_p2`의 공개 이름이 되었고, `magnetostatics`와 `eddy_current`가 함께 쓰는 투자율·도체·자속 벽 입력은 새 패키지 비공개 `_magnetostatics_common`으로 그대로 옮겼으며, 비선형 풀이는 `FrohlichBH`·`BHCurve`의 B-H 법칙을 새 패키지 비공개 `_bh_laws`에서 계산하되, 생성 시점에 정한 상수와 호출할 때마다 읽는 공개 속성의 구분은 전과 같습니다. `material_cavity`와 `maxwell3d`가 함께 쓰는 임피던스 벽 질량은 `_cavity_common`으로 옮겼고, `_thermal3d.source_load`와 비공개 클래스 둘의 멤버는 밑줄을 뗐습니다. 공개 이름, 서명, 결과는 바뀌지 않았습니다. [아키텍처](architecture.md#galerkin-안-core-physics-coupling).
