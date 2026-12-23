# 2D 회전기와 회로의 결합

[English](../../../../../packages/galerkin/circuit_rotating_machine.md) | **한국어**

`galerkin.circuit_rotating_machine`은 회전자가 도는 기계와 집중 소자 회로를 SI 단위로 함께 풉니다. 기계는
[2D 회전기](rotating_machine.md)의 것입니다. 미끄럼 원에서 만나는 두 메시, 선형 재료, 자석, 양쪽의 권선과 고체 도체로 이루어집니다.
회로는 [2D 와전류와 회로의 결합](circuit_eddy_current.md)의 것입니다. 저항, 인덕터, 커패시터, 전원, 다이오드, 시각이 정해진 스위치를
씁니다. 정류기를 단 발전기, 구형파로 전환하는 구동, 단락환에 저항과 인덕턴스가 있는 농형 회전자에 쓰십시오. 권선마다 저항 하나면
충분할 때는 회전기 풀이기만으로 됩니다. 문서로는
[`em.rotating_machine2d`의 `circuit` 블록](../simcase/em_rotating_machine2d.md#회로)을 씁니다.

```python
import numpy as np
from galerkin.circuit_eddy_current import Circuit, Diode, FieldBranch, Resistor
from galerkin.circuit_rotating_machine import solve_circuit_rotating_machine
from galerkin.mesh import Mesh, disk_mesh, layered_annulus_mesh

n, mm = 48, 1e-3                                                  # nodes on the sliding circle
rotor = disk_mesh([20*mm, 24*mm, 25*mm], [4, 2, 1], n, ["iron", "magnet", "rotor_gap"], diagonals="alternating")
ring = layered_annulus_mesh(25*mm, [26*mm, 30*mm, 40*mm], [1, 2, 3], n, ["stator_gap", "band", "yoke"],
                            diagonals="alternating")
x, y = ring.nodes[ring.triangles].mean(axis=1).T
side = np.floor(np.mod(np.arctan2(y, x), 2*np.pi)/(np.pi/2)).astype(int)
regions = np.where(ring.regions == 1, 3 + side, ring.regions)     # the band as four coil sides
stator = Mesh(ring.nodes, ring.triangles, ring.boundary, ring.boundary_edges, regions,
              ring.region_names + [f"side{k}" for k in range(4)])


def remanence(x, y):                                              # T, radial, four poles
    angle = np.arctan2(y, x)
    return 1.2*np.cos(2*angle)[:, None]*np.stack([np.cos(angle), np.sin(angle)], axis=1)


air = dict.fromkeys(["rotor_gap", "stator_gap", "band"] + [f"side{k}" for k in range(4)], 1.0)
steps = np.arange(n + 1)
result = solve_circuit_rotating_machine(
    rotor, stator, time=np.linspace(0.0, 0.04, n + 1), rotor_angle=2*np.pi/n*steps,        # one pitch per step
    relative_permeability={"iron": 1000.0, "yoke": 1000.0, **air}, length=0.05,
    integration_annulus_radii=(24*mm, 26*mm), permanent_magnet={"magnet": (remanence, 1.05)},
    windings={"a": {f"side{k}": 10.0*(-1)**k for k in range(4)}}, prescribed_magnetic_vector_potential={"outer": 0.0},
    initial_state="magnetostatic",
    circuit=Circuit([FieldBranch("a", "x", "0"), Resistor("load", "y", "0", resistance=1.0),
                     Diode("d", "x", "y", resistance=0.01, blocking_resistance=1e6, electric_potential=0.7)]))
print(result.current["load"].max(), result.torque.min())             # A, N m
```

## 정식화

자기장 방정식은 [회전기 풀이기](rotating_machine.md#정식화)의 것이고, 회로 방정식은 [회로 풀이기](circuit_eddy_current.md#정식화)의
것입니다. 모든 시간 미분에 같은 차분을 씁니다. 한 걸음은 둘을 합친 선형계 하나이며, 두 풀이기 사이의 반복은 없습니다. 양쪽 내부는
시간 계수마다 한 번 인수분해합니다. 회전자 위치마다 원 위의 조밀한 계를 이력과 가지별 단위 구동에 대해 풀어, 그 위치의 작은 회로
계를 얻습니다.

**부호.** 각도, 속도, 토크는 반시계 방향이 양입니다. 가지 전류는 권수가 양인 곳에서 +z로 흐릅니다. 모든 소자는 `v i`를 흡수합니다.
전동기로 돌 때 권선은 전력을 흡수하고, 토크의 부호는 속도의 부호와 같습니다.

**가지가 없는 전도 영역은 단락됩니다.** `electrical_conductivity`가 주어진 영역은 하나의 고체 도체입니다. `FieldBranch`가 그 이름을
부르면 회로에 속합니다. **부르는 가지가 없으면 길이 방향 전기장이 0입니다. 곧 저항이 없는 이상적인 단락환입니다.** 모든 도체에
가지를 요구하는 정지 메시 풀이기와 다른 점입니다. 단락환이 중요하면 농형 회전자의 막대를 저항과 인덕터로 이으십시오.

회전자 권선을 회로에 넣으면 이상적인 슬립링을 뜻합니다. 브러시와 정류자는 모델에 없습니다.

## 입력

`rotor_mesh`, `stator_mesh`, `relative_permeability`, `length`, `integration_annulus_radii`, `permanent_magnet`,
`electrical_conductivity`, `prescribed_magnetic_vector_potential`, `time_integration`은
[`solve_rotating_machine`](rotating_machine.md#입력)의 것과 같습니다. 나머지는 다음과 같습니다.

| 인자 | 뜻 |
|---|---|
| `circuit` | `galerkin.circuit_eddy_current.Circuit`과 그 [소자](circuit_eddy_current.md#입력) |
| `windings` | `{권선: {영역: 부호 있는 권수}}`; 권선마다 `FieldBranch`가 꼭 하나 있어야 하며, 권선 자체의 저항은 없습니다 |
| `time` | (S+1,) s, 균일; 스위치 시각은 이 격자 위에 있어야 합니다 |
| `rotor_angle` | (S+1,) rad 또는 콜백 `t -> rad`, 피치 `2 pi / N`의 정수배 |
| `initial_state` | `"rest"`(`A = 0`; 자석의 자기장은 첫 걸음에 생깁니다) 또는 `"magnetostatic"`(모든 권선 전류가 0일 때 `time[0]`의 자석과 벽이 만드는 자기장) |

메시는 기계 전체를 담습니다. 일부만 푸는 모델과 그 환산 계수는 없습니다.

**시간 간격과 피치.** 회전자는 피치 단위로만 돌므로, 시간 간격은 한 피치를 도는 시간, 곧 `2 pi / N`을 속도로 나눈 값보다 짧을 수
없습니다. 더 빠르게 전환하는 변환기에는 원 위의 절점이 더 필요하고, 걸음의 비용도 그만큼 늘어납니다.

- 몇 걸음 멈췄다가 같은 방향으로 다시 도는 회전자는 피치를 알려 주며 거부합니다. 그렇게 풀면 자속의 변화가 모두 도는 걸음에 몰려
  전류가 제 크기의 몇 배씩 틀립니다([수치](rotating_machine.md#한계)). 회전자가 정말 멈췄는지는 각도만으로 알 수
  없습니다. **정지에서 서서히 도는 기동도 거부합니다.** 처음 몇 피치 사이에 회전자가 서 있기 때문입니다. 전류를 이어받는 재시작은
  없습니다. 모든 실행은 권선 전류 0에서 시작하므로, 전류가 흐르는 순간에 실행을 둘로 나눌 수 없습니다.
- 걸음마다 도는 피치 수가 바뀌면(방향을 바꾸는 경우도 포함) `CircuitRotorStepWarning`을 한 번 냅니다. 속도가 계단처럼 변하고 유도
  전압도 그렇게 변하기 때문입니다.

## 결과

`CircuitRotatingMachineResult`는 [회전기 풀이기](rotating_machine.md#결과)의 자기장 배열과 `torque`, `joule_power`,
`magnetic_energy`, 그리고 [회로 풀이기](circuit_eddy_current.md#결과)의 소자·절점 값을 `time`에 대한 읽기 전용 배열로 담습니다. 두
항목은 주의해서 쓰십시오.

- **`coupling_work`(걸음마다 J)는 물리적 토크가 한 일이 아닙니다.** 이산 방정식에서 미끄럼 원을 지나는 일이며, 메시를 지나며 도는
  자기장을 시간 적분법이 스스로 감쇠시킨 몫이 들어 있습니다. 슬롯 없는 발전기 SL을 1 Ω으로 단락하고 N = 96에서 반 바퀴 돌리면
  **후진 Euler에서 −0.650 J, BDF2에서 −0.0616 J인데, 토크 곱하기 각도는 −0.0556 J입니다**. 이 값은 이산 에너지 항등식을 반올림
  수준으로 닫습니다(M6). 그 확인은 방정식에 대한 것이지 정확도에 대한 것이 아닙니다. 역학에는 `torque`를 쓰십시오.
- `numerical_dissipation`(걸음마다 J)은 공급한 에너지에서 손실, 저장 에너지의 변화, 토크 곱하기 각도를 뺀 값입니다. 시간 간격과 메시가
  잃은 몫이며 부호는 어느 쪽이든 될 수 있습니다.

**끊긴 전류**는 [정지 메시에서와 같이](circuit_eddy_current.md#diodes-and-switches) 거부합니다. 회전자가 돌 때는 회전자를 스위치가 열리는 위치에 세워 두고 권선
전류만의 에너지를 잽니다. 그래서 자석이 끊긴 전류를 가리지도, 거부를 일으키지도 않습니다. 시간 간격이
피치에 묶여 있어 다음 두 경우가 중요합니다.

- **전류의 자연 영점 근처에서 여는 차단기도 거부될 수 있습니다.** 가장 가까운 격자점에서도 그렇습니다. 규칙은 최댓값의 0.1 %보다 작은
  전류만 무시하기 때문입니다. 1 Ω에 이은 SL을 N = 96에서 영점에 가장 가까운 격자점, 최댓값의 0.7 %에서 열었더니 거부되었습니다. 남은
  전류에 길을 주십시오. 권선에 병렬인 저항은 `L/R`가 걸음의 약 1/240보다 짧아지지 않을 만큼 작아야 합니다. 이 사례에서 30 Ω은
  허용되고 40 Ω은 거부되었습니다. 다이오드도 되지만 반주기마다 권선을 단락합니다.
- **회로 자체의 `L/R`가 걸음의 약 1/40보다 짧고** 회전이 전류를 흘리면, **끊긴 전류가 거부되지 않을 수 있습니다.** SL을 전류의
  최댓값에서 열었을 때 직렬 저항 1 Ω과 2 Ω에서는 거부되고 5 Ω 이상에서는 허용되었습니다. 문제의 에너지는 5 Ω에서 한 걸음 발열의
  0.5 %로 작지만, 이때 스위치에 걸리는 전압은 의미가 없습니다.

## 검증

기준은 코드보다 먼저 등록했습니다. 끊긴 전류의 규칙은 작업 중에 세 번 개정했고, 마지막은 첫 판정과 독립 검토
뒤였습니다. 그 뒤 M9와 M11을 다시 판정했고 결론은 같았습니다. Linux 컨테이너, BLAS
스레드 하나, OpenBLAS Haswell과 SkylakeX 커널에서 쟀고 큰 쪽을 적었습니다. 시험은
`tests/galerkin/test_circuit_rotating_machine.py`입니다.

**슬롯이 없는 선형 기계는 집중 소자 기계와 같습니다.** 공극이 둥글고 철이 선형이면 권선은 `L`이 일정한
`Psi = L i + Psi_m(각도)`를 따르므로, 같은 회로를 자기장 없이 풀 수 있습니다. 이 기준은 시험 안에 독립된 절점 방정식으로 따로 썼고,
다이오드 상태는 모든 경우를 시험해 찾습니다.

사례는 [회전기 문서](rotating_machine.md#검증)의 슬롯 없는 4극 기계 SL을 전기 주파수 50 Hz, 걸음마다 한 피치, 교대 대각선 메시로
씁니다. **G1**: 1 Ω과 1 mH에 이은 SL. **G3**: 3상 성형 결선의 SL에 다이오드 브리지, 10 Ω, 200 µF. **S6**: 같은 기계에 환류 다이오드가
달린 스위치 여섯 개, 8 V, 회전자에 맞춘 120° 구간 통전, 상마다 0.5 Ω과 1 mH. **IM**: R과 C를 거쳐 전원을 넣는 3상 권선 안의 구리
회전자, 슬립 12.5 %. **CB**: R과 L인 단락환으로 이은 구리 막대 둘.

| Id | 확인 | 기준 | 측정 |
|---|---|---|---|
| M0 | 정지 메시 회로 풀이기의 실행 아홉 개, 전과 후 | 같은 바이트 | 충족 |
| M1 | 같은 격자의 회전기 풀이기: 1 Ω으로 단락한 SL, 전류를 준 SL과 구리 회전자, 정자기 상태에서 시작한 개방 SL, 전압을 준 막대; 자기장, 전류, 전압, 쇄교 자속, 토크, 손실, 에너지 | ≤ 1e-10 | 5.9e-13 |
| M2 | G3과 S6을 같은 걸음의 집중 소자 기계와 비교, 한 주기: 전류와 절점 전압; 다이오드 상태 | ≤ 1e-9; 같음 | 7.6e-11; 같음(12번, 25번 변화) |
| M3 | G1을 닫힌 형식의 페이저와 비교, N = 192: 전류 진폭; 평균 토크; 진폭의 차수 96 → 192 | ≤ 5e-3; ≤ 1e-2; ≥ 1.7 | 9.1e-4; 4.1e-4; 1.95 |
| M4 | 상전류를 64배 잔 걸음의 집중 소자 기계와 비교, N = 192, 둘째 주기, 최대 차이를 최댓값으로 나눔: S6; G3 | ≤ 3e-2 | 8.9e-3; **G3 0.40: 등록했으나 미충족** |
| M5 | IM을 모든 공간 고조파의 Bessel 닫힌 형식과 비교, N = 96; 192: 상전류; 평균 토크 | ≤ 1e-2; ≤ 2e-2 | 2.4e-3, 2.4e-3; 5.9e-4, 3.0e-4 |
| M6 | `coupling_work`를 넣은 이산 방정식의 정확한 전력 항등식, 두 적분법: 전도성 슬리브가 있는 G1, G3, S6, CB; 합과 걸음마다 | 최대 에너지의 ≤ 1e-11 | 3.5e-14 |
| M7 | `numerical_dissipation`의 합을 열로 나눈 값, 둘째 주기, N = 192, BDF2: G1; G3 | ≤ 1e-2 | 2.2e-3; **G3 1.7e-2: 등록했으나 미충족** |
| M8 | 원 위에서 양쪽의 반력이 크기가 같고 방향이 반대 | ≤ 1e-10 | 1.5e-13 |
| M9 | 끊긴 전류: 환류 다이오드가 있는 S6과 없는 S6; 돌극 회전자의 인덕턴스가 가장 클 때와 작을 때, 다이오드가 있을 때와 없을 때 | 허용; 이름을 들어 거부 | 충족 |
| M9 | 무관한 스위치가 열리는 동안 늘어나는 전류: 허용하고, 그 스위치가 닫혀 있는 실행과 같음 | ≤ 1e-10 | 후진 Euler 7.6e-16; **BDF2 2.6e-2: 등록했으나 미충족** |
| M9 | 끊긴 권선에 병렬인 저항, `L/R`가 걸음의 1/50까지; 1/1000 | 허용; 거부 | 충족 |
| M10 | 멈춰 세운 회전자; 방향 전환과 가속; 등속 회전과 정지 | 거부; 경고 한 번; 조용함 | 충족 |
| M11 | 주입한 결함: 이전 위치의 응답, 돌리지 않은 회전자 가지, 빠진 길이, 시작할 때 빠진 자석, 반력의 부호; 끊긴 전류 규칙의 시험 걸음 끄기 | 저마다 기준의 10배 이상; S6 거부 | 2e7배 이상; 거부됨 |
| M12, M13 | 한 프로세스와 새 프로세스에서 같은 바이트; 이름을 든 거부 | 충족 | 충족 |

세 원인은 결과를 본 뒤에 찾았고(*사후*), 기준은 바꾸지 않았습니다.

- *G3의 전류(M4)와 에너지(M7).* 커패시터가 권선과 0.69 ms 주기로 진동합니다. N = 192에서 3.3걸음이라 시간 간격이 이를 담지 못합니다. 차이는
  자기장이 아니라 걸음에서 옵니다. 같은 걸음의 집중 소자 기계와는 9.2e-11로 맞고, 그 기계 자신의 오차는 피치마다 1, 2, 4, 8, 16, 32걸음에서
  0.40, 0.39, 0.20, 0.086, 0.023, 0.005로 줄어듭니다. 커패시터가 없으면 M7은 7.8e-4이고, M4는 3.1e-2로 여전히 기준을 조금
  넘습니다. **정류기의 맥동을 믿기 전에 `sqrt(L C)`의 주기를 시간 간격과 비교하십시오.**
- *닫혀 있는 스위치와의 비교(M9).* 열리는 스위치가 BDF2를 후진 Euler 걸음으로 다시 시작한다는 점을 등록할 때 놓쳤습니다. 이 사례에서는
  바로 그 걸음에 전원이 뛰므로 두 적분법의 답이 다릅니다.

기준 없이 보고함: 같은 구간 선형 다이오드로 G3의 집중 소자 모델을 푼 ngspice 42는 M4의 잔 걸음 기준과 최댓값의 1.3e-3 안에서 맞습니다. G3의 한 걸음은 N = 96, 192, 384에서 4.1, 14.7, 69 ms입니다. 저항 하나에 이은 SL은 0.18초로, 회전기 풀이기는
0.15초입니다. 가지 w개의 응답을 한 바퀴 동안 보관하는 데 약 `8 N² w`바이트가 듭니다.

다른 회전기 프로그램과는 비교하지 않았습니다.

## 한계

- [회전기 풀이기](rotating_machine.md#한계)와 [회로 풀이기](circuit_eddy_current.md#한계)의 한계가 모두 적용됩니다. 선형 재료, 정해진 운동,
  스큐와 단부 효과 없음, 피치 배수의 각도, 균일한 걸음, 정해진 시각의 스위치입니다.
- **시간 간격은 축전기가 권선과 일으키는 진동을 풀어야 합니다. 주기는 약 `2 pi sqrt(L C)`이고, 적어도 25걸음이 필요합니다.** N = 192의 G3처럼
  3.3걸음이면 상전류가 최댓값의 0.40배만큼 틀렸습니다(M4). 한 걸음이 한 피치이므로 미끄럼 원의 절점을 늘려야 합니다. [회로 풀이기](circuit_eddy_current.md#한계)처럼
  `CircuitStepWarning`이 알립니다.
- **펄스 폭 변조**는 그 주기가 여러 피치에 걸칠 때만 실용적입니다.
- 고체 도체와 직렬인 스위치는 끊긴 전류를 검사하지 않습니다. 도체는 와전류로 자속을 지킵니다.
- macOS와 Windows에서는 재지 않았습니다.
