# 2D 과도 와전류와 회로의 결합

[English](../../../../../packages/galerkin/circuit_eddy_current.md) | **한국어**

`galerkin.circuit_eddy_current`는 집중 소자 회로와 2D 과도 자기장을 함께 풉니다. 선형 저항, 인덕터, 콘덴서, 전압원,
전류원을 이름 붙인 절점에서 자기장 모형의 권선, 코일, 고체 도체와 잇습니다. 자기장은
[2D 과도 와전류](transient_eddy_current.md)와 같습니다. 평면 `A_z`는 모형 길이에 대해, 축대칭 `A_phi`는 한 바퀴 전체에
대해 P1 삼각형에서 SI 단위로 풉니다. 공진 회로 속 코일, 부하가 걸린 변압기, 필터를 거쳐 구동하는 버스바에 씁니다.
코일마다 저항 하나면 충분할 때는 기존 풀이기를 쓰면 됩니다.

```python
import numpy as np
from galerkin.circuit_eddy_current import (Capacitor, Circuit, FieldBranch, Resistor, VoltageSource,
                                           solve_circuit_eddy_current)
from galerkin.mesh import Mesh, rectangle_mesh

base = rectangle_mesh(0.016, 0.002, 64, 1)                       # m
x = base.nodes[base.triangles].mean(axis=1)[:, 0]
mesh = Mesh(base.nodes, base.triangles, base.boundary, base.boundary_edges,
            regions=np.where(x < 0.012, 0, 1), region_names=["bore", "winding"])
circuit = Circuit([
    VoltageSource("source", "in", "0", electric_potential=1.0),  # V, or a callback t -> V
    Resistor("r", "in", "a", resistance=40.0),                   # Ohm
    FieldBranch("w", "a", "b"),                                  # the winding "w" of the field model
    Capacitor("c", "b", "0", capacitance=1e-6),                  # F
])
result = solve_circuit_eddy_current(
    mesh, time=np.linspace(0.0, 2e-3, 401), length=0.5, circuit=circuit, windings={"w": {"winding": 100.0}},
    prescribed_magnetic_vector_potential={"left": 0.0})
print(result.current["w"].max(), result.electric_potential["c"][-1])   # A, V
```

<a id="formulation"></a>

## 정식화

자기장 방정식은 `K A + M_sigma dA/dt = W i + (Q/l) v`입니다. `W`는 연선 분기(권선과 코일, 균일 전류 밀도)의 1 A당
하중이고, `Q/l`은 모형 길이 `l`에 대한 고체 도체의 1 V당 하중입니다. 자기장 분기는 다음 식으로 회로를 닫습니다.

```text
stranded:  v = dPsi/dt,   Psi = l W^T A  (planar),  W^T A  (axisymmetric)
solid:     i = (G/l) v - Q^T dA/dt
```

회로는 수정 절점 해석으로 적습니다. 미지수는 절점 전위와, 자기장 분기·전압원·인덕터의 전류입니다. 자기장, 콘덴서,
인덕터의 시간 미분은 모두 [과도 풀이기](transient_eddy_current.md#정식화)의 같은 차분입니다. 기본은 후진 Euler 한 걸음
뒤의 BDF2이고, 후진 Euler도 고를 수 있습니다. 그래서 걸음마다 자기장과 회로가 한 선형계이며, 두 풀이기 사이의 반복이
없습니다. 이 선형계는 정확한 블록 소거로 풉니다. 많아야 둘인 시간 계수마다 자기장 행렬의 희소 LU 하나와 작은 밀집 회로
행렬 하나를 씁니다.

**부호.** 소자의 전압은 `v(positive) - v(negative)`이고, 전류는 소자 안에서 `positive`에서 `negative`로 흐를 때
양수입니다. 모든 소자는 `v i`를 흡수하며, 전력을 공급하는 전원의 `electric_power`는 음수입니다.
`CurrentSource("i", "0", "a", current=1.0)`은 절점 `a`로 1 A를 넣습니다. 감은 수가 양수인 곳에서 양의 권선 전류는
+z(평면) 또는 +phi(축대칭) 방향입니다.

## 입력

| 소자 | 값 |
|---|---|
| `Resistor(name, positive, negative, *, resistance)` | Ohm, > 0 |
| `Inductor(name, positive, negative, *, inductance)` | H, > 0 |
| `Capacitor(name, positive, negative, *, capacitance, electric_potential=None)` | F, > 0; `time[0]`의 전압 V(`None`이면 0) |
| `VoltageSource(name, positive, negative, *, electric_potential)` | V, 숫자 또는 콜백 `t -> V` |
| `CurrentSource(name, positive, negative, *, current)` | A, 숫자 또는 콜백 `t -> A` |
| `FieldBranch(name, positive, negative)` | 자기장 모형의 권선, 코일, 도체 `name` |

`Circuit(elements, *, ground="0")`이 이들을 담습니다. 절점은 문자열이고 `ground`는 0 V인 절점입니다.

| 인자 | `solve_circuit_eddy_current`(평면) | `solve_circuit_axisymmetric_eddy_current` |
|---|---|---|
| `time`, `time_integration` | 과도 풀이기와 같음 | 같음 |
| `length` | z 방향 모형 길이(m) | — |
| `windings` / `coils` | `{권선: {영역: 부호 있는 감은 수}}`; 권선끼리 영역을 함께 쓸 수 있음 | `coils`는 과도 풀이기와 같음 |
| `conductors`, `electrical_conductivity` | 고체 도체는 `solve_eddy_current`와 같고 둘 다 선택 | 고체의 `electrical_conductivity` |
| `prescribed_magnetic_vector_potential` | 자속벽, 필수, 시간에 따라 바뀔 수 있음 | 과도 풀이기와 같음 |

권선, 코일, 고체 도체는 저마다 `FieldBranch`가 정확히 하나 있어야 합니다. 권선과 코일에는 자체 저항이 없으므로
`Resistor`를 직렬로 넣습니다. 다른 곳에 쓰지 않는 절점으로 이은 분기는 열린 분기이고, 양 끝이 한 절점인 분기는 단락입니다.
평면 모형의 수동 도체는 열린 분기나 단락 분기를 가진 도체로 둡니다.

## 결과

`CircuitEddyCurrentResult`와 `CircuitAxisymmetricEddyCurrentResult`는 `time`에 대한 읽기 전용 배열을 담습니다. 과도
풀이기의 자기장 배열, 소자별 `current`·`electric_potential`(소자 전압)·`electric_power`(흡수), 절점별
`node_electric_potential`, 권선·코일별 `flux_linkage`, 인덕터·콘덴서별 `stored_energy`, 고체 도체의 손실
`joule_power`, 그리고 `magnetic_energy`입니다. 전력과 에너지는 `length` 또는 한 바퀴 전체의 합입니다. 0번째 값은 전원이
작용하기 전 상태로, 콘덴서는 주어진 전압이고 나머지는 0입니다. 이때의 절점 전위 0은 약속이며 풀이가 아닙니다.

## 거부하는 입력

- **회로 구조.** `Circuit`을 만들 때 소자나 절점 이름을 들어 거부합니다. 겹치는 이름, 전압원만으로 된 고리, 전류원만으로
  된 절단 집합, `ground`로 가는 길이 없는 절점입니다. 자기 결합은 길이 아니므로 절연된 2차 쪽에도 기준점이 필요합니다.
  그쪽 절점 하나를 `ground`에 이으십시오. 이 연결 하나로는 전류가 흐르지 않습니다.
- **해가 하나로 정해지지 않는 계.** 같은 영역에 감아 완전히 결합된 두 권선이 저항 없는 고리를 이루면 전류가 어떻게
  나뉘는지 정해지지 않습니다. 회로 행렬의 크기를 맞춘 뒤 가장 작은 특이값이 가장 큰 값의 `64·2^-52` 이하이면 관련 소자
  이름을 들어 거부합니다. 그 고리에 저항을 넣으면 풀립니다. 크기를 맞춘 잔차가 1e-9를 넘거나 값이 유한하지 않은 걸음은
  걸음 번호와 함께 거부합니다.
- 유한하지 않은 값, 양수여야 하는데 아닌 값, 문자열, 그리고 과도 풀이기가 거부하는 입력.

<a id="validation"></a>

## 검증

별도의 원형으로 시험해 본 뒤, 사례와 닫힌 꼴과 기준을 코드보다 먼저 등록했습니다. Linux 컨테이너, BLAS 스레드 하나이며,
숫자는 OpenBLAS Haswell과 SkylakeX 커널 가운데 큰 값입니다. 사례 S는 1D 엄밀해가 있는 반쪽 솔레노이드입니다(100회,
0.5 m, 코어 10 mm, 공심 엄밀 인덕턴스 41.888 mH). 시험은 `tests/galerkin/test_circuit_eddy_current.py`와
`test_crosscheck_circuit_eddy_current.py`입니다.

| Id | 검사 | 기준 | 측정 |
|---|---|---|---|
| E0 | 과도 풀이기의 파일과 시험이 그대로임 | 통과 | 25개 통과 |
| E1 | 과도 풀이기와 일치: R을 거친 전압 구동 코일, 전류 구동 코일, 전류·전압 구동 막대 둘 | ≤ 1e-10 | ≤ 2.1e-13 |
| E2 | S와 R, 1 µF 직렬, 1 V 계단, 같은 메시의 [`magnetostatics`](magnetostatics.md) 인덕턴스를 쓴 닫힌 꼴과 비교, 1,600걸음: 감쇠비 0.1; 1; 3; 0.1에서 방전 | 최댓값의 ≤ 2e-4; 5e-4; 3e-3; 2e-4 | 8.9e-5; 2.4e-4; 1.5e-3; 8.9e-5 |
| E3 | 같은 실행의 콘덴서 전압 | ≤ 2e-4 V | ≤ 7.6e-5 |
| E4 | 시간 차수, 1,600 → 3,200걸음 | BDF2 ≥ 1.8; 후진 Euler ≥ 0.9 | 2.00, 1.96, 1.87, 2.00; 0.98 |
| E5 | `flux_linkage/current`를 엄밀 인덕턴스와 비교, 32, 64, 128칸 | 64칸에서 ≤ 2e-4; 차수 ≥ 1.9 | 8.6e-5; 2.00 |
| E6 | 구리 코어를 넣은 S, R을 거친 1 V 계단, 0.02–0.5 `mu0 sigma d²`에서 엄밀한 과도 해와 비교(128칸, 1,000걸음) | ≤ 2e-4 | 3.2e-5 |
| E7 | 0.05 `mu0 sigma d²`에서 메시 차수, 32 → 64칸 | ≥ 1.8 | 2.01 |
| E8 | 공기 속 코일 둘, 2차 쪽이 R; R과 C: 등가 회로의 행렬 지수와 비교, 2,000걸음; 차수 | ≤ 5e-5; ≥ 1.8 | 1.1e-5, 1.2e-5; 2.01, 2.01 |
| E9 | 열린 2차 쪽: 전압을 `(M/L)(V - R i)`와 비교; 전류 | ≤ 1e-9; ≤ 1e-12 | 1.7e-13; 3e-32 |
| E10 | R과 C를 거친 정현 정상 상태, 주기당 200걸음, 주파수 영역 임피던스와 비교: 구리판 위 코일; 막대 둘; 100 → 200 오차 비 | ≤ 1e-3; ≥ 3.5 | 4.6e-4; 5.2e-4; 4.0 |
| E11 | 같은 메시의 GetDP 3.2.0, 후진 Euler, 구리 코어, 권선 하나와 둘(저장값) | ≤ 1e-9 | 1.5e-13 |
| E12 | E8의 등가 회로를 푼 ngspice 42(저장값). 한 번 판정했고 시험은 보고만 함 | ≤ 5e-5 | 9.8e-6 |
| E13 | 시간 적분의 정확한 전력 항등식, 네 사례, 두 방식, 최대 저장 에너지 `E` 대비. 한 걸음의 소산은 `dt`(전원 − 손실) − 에너지 변화이며, 에너지 변화는 후진 Euler 걸음에서 `E(x_n)`, BDF2 걸음에서 `(E(x_n) + E(2x_n − x_{n−1}))/2`의 변화임. 차분의 제곱으로 계산한 값과 비교하고, 음수가 아니어야 함 | 합과 걸음마다 ≤ 1e-11; 소산 ≥ −1e-14 | 1.6e-12, 1.6e-14; 최솟값 3.3e-13 |
| E14 | 사다리꼴 공식의 물리 에너지 수지, 구리 코어를 넣은 S, BDF2 800걸음 | ≤ 1e-3 | 2.0e-4 |
| E15 | 모든 절점의 키르히호프 전류 법칙; 소자 전압과 절점 전위(전압은 이 전위로 계산함) | ≤ 1e-10 | 7.6e-17; 0 |
| E16 | 주입한 결함 여섯: 쇄교 자속 부호, 모형 길이, 콘덴서 이력, 인덕터 이력, 틀린 BDF2 계수, 고체 도체의 유도 전류 | 각각 기준의 10배 이상 | 모두 검출(400배 이상; 차수 −115) |
| E17 | 한 프로세스와 새 프로세스에서 같은 바이트 | 동일 | 충족 |
| E18 | 거부 | 이름을 든 오류 | 34가지: 충족 |
| E19 | 전원과 콘덴서가 0이면 정확히 0 | 0 | 충족 |

기준 없이 보고하는 값: 감쇠 없는 LC 회로는 주기당 100, 200, 400걸음(BDF2)에서 열 주기 뒤 에너지의 98.6 %, 99.76 %,
99.95 %를 유지합니다. E14에서 후진 Euler의 수지는 2.4e-2입니다. E1의 코일(1,000걸음)에서 실행 시간은 과도 풀이기와
같습니다.

## 한계

- 선형 소자만 있습니다. 다이오드, 스위치, 종속 전원, 집중 인덕터 사이의 상호 인덕턴스는 없습니다. SPICE 넷리스트를 읽지
  않습니다.
- P1 삼각형, 선형 상수 재료, 균일 시간 간격만이며, 움직임과 3D는 없습니다.
- 권선과 인덕터의 전류는 0에서 시작합니다. 초기값은 콘덴서만 받습니다.
- 대칭을 써서 장치 일부만 모델링하면 `length`와 감은 수를 사용자가 맞춰야 합니다. 풀이기는 빠진 부분을 알지 못합니다.
- 전압원과 콘덴서만의 고리에 전압 계단을 주면 충격 전류가 생기고 `1/dt`로 커집니다. 권선이나 인덕터에 전류 계단을 주면
  전압이 그렇게 됩니다. **기본값 `"bdf2"`에서는 둘째 걸음에 부호가 반대인 가짜 충격이 뒤따릅니다.** 한 걸음에 고르게 편 정확한
  충격(`C V/dt`, `L I/dt`)을 1로 하면, 두 걸음의 값은 `time[0]`의 계단(상수 전원 포함)에서 1과 −0.5, 그 뒤의 계단에서 1.5와
  −0.5입니다. 둘째 걸음의 `electric_power`는 부호가 틀리고, `time[0]`의 계단 뒤에 전류를 걸음마다 더하면 전하가 절반이 됩니다.
  콘덴서 전압과 쇄교 자속 자체는 맞습니다. `"backward_euler"`에서는 1과 0입니다. 이런 회로에는 `"backward_euler"`를 쓰거나,
  전원을 여러 걸음에 걸쳐 올리거나, 실제 회로에 있는 저항을 넣으십시오.
- 과감쇠 회로는 시작이 빠릅니다. 짧은 시간 상수를 충분히 나누십시오(E2, 감쇠비 3).
- macOS와 Windows에서는 측정하지 않았습니다.
