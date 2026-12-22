# 3D 과도 와전류와 회로의 결합

[English](../../../../../packages/galerkin/circuit_eddy_current_3d.md) | **한국어**

`galerkin.circuit_eddy_current3d`는 집중 소자 회로와 3D 과도 자기장을 SI 단위로 함께 풉니다. 자기장 모델은
[3D 과도 와전류](transient_eddy_current_3d.md)의 것입니다. 최저차 Nédélec 사면체의 수정 벡터 퍼텐셜과 선형 재료를 씁니다. 회로는
[2D 와전류와 회로의 결합](circuit_eddy_current.md)의 것입니다. 저항, 인덕터, 커패시터, 전원, 다이오드, 시각이 정해진 스위치를 씁니다. 평면이나
축대칭 모델로 부족할 때, 변환기 안의 변압기나 인덕터, 필터를 거쳐 전원을 받는 버스바에 쓰십시오. 3D 엔진처럼 **내부 모듈**이며 `galerkin`의
공개 API가 아닙니다.

```python
import numpy as np
from galerkin.circuit_eddy_current import Circuit, Diode, FieldBranch, Resistor, Switch, VoltageSource
from galerkin.circuit_eddy_current3d import solve_circuit_eddy_current_3d
from galerkin.eddy_current3d import StrandedCoil
from galerkin.magnetostatics3d import curl_current_density
from galerkin.mesh3d import box_mesh

mesh = box_mesh(1.0, 1.0, 1.0, 5, 5, 5)                                     # m


def turns(p):                                                              # 100 turns around z: T, J = curl T, per ampere
    x, y, z = np.abs(p - 0.5).T
    return np.stack([0*x, 0*x, 500*np.clip(0.5 - np.maximum(np.maximum(x, y), z), 0.0, 0.2)], axis=1)


time = np.linspace(0.0, 0.02, 101)                                         # s
gate = dict(resistance=0.01, blocking_resistance=1e6)                      # Ohm
result = solve_circuit_eddy_current_3d(
    mesh, time=time, flux_walls=["x0", "x1", "y0", "y1", "z0", "z1"],
    coils={"w": StrandedCoil(curl_current_density(mesh, turns))},
    circuit=Circuit([VoltageSource("v", "s", "0", electric_potential=10.0),
                     Switch("q", "s", "x", time=[time[50]], closed=True, **gate), Diode("d", "0", "x", **gate),
                     Resistor("r", "x", "y", resistance=1.0), FieldBranch("w", "y", "0")]))
print(result.current["w"].max(), result.current["w"][-1])                  # A
```

## 정식화

자기장 방정식, 게이지, 단위 전위는 [3D 엔진](transient_eddy_current_3d.md#정식화)의 것입니다. 회로 방정식, 부호, 다이오드, 스위치, 사건 뒤의 재시작은
[2D 문서](circuit_eddy_current.md#정식화)의 것입니다. 가지의 식은 다음과 같습니다.

```text
연선 코일:   v = dPsi/dt,          Psi = b^T A,   b는 1 A당 코일 전류 밀도의 하중
고체 도체:   i = G v + d^T M_sigma dA/dt,         d는 grad phi0의 모서리 값,  G = d^T M_sigma d
```

모든 시간 미분에 같은 차분을 쓰므로, 한 걸음은 자기장과 회로를 합친 선형계 하나입니다.

**이 모듈만의 규칙 둘.**

- **코일 자체의 `resistance`는 0이어야 합니다.** 저항은 `FieldBranch`와 직렬인 `Resistor`로 넣으십시오.
- **절점을 공유하는 도체는 거부합니다.** 그런 도체는 한 덩어리이고, 전도도를 도체마다 수 하나로 나타낼 수 없습니다. 회로가 없는 엔진은 받아들입니다.

`conductors`에 이름이 없는 전도체는 와전류가 흐르며 가지가 필요 없습니다. 고리처럼 구멍이 있어도 됩니다. 메시 자체에는 구멍이 없어야 합니다.

## 입력

| 인자 | 뜻 |
|---|---|
| `time`, `time_integration` | (S+1,) s, 균일하고 스위치 시각이 그 위에 있어야 함; `"bdf2"` 또는 `"backward_euler"` |
| `circuit` | `galerkin.circuit_eddy_current.Circuit`과 그 [소자](circuit_eddy_current.md#입력) |
| `coils` | `{이름: galerkin.eddy_current3d.StrandedCoil}`: `sigma = 0`인 곳의 1 A당 발산 없는 전류 밀도; `curl_current_density`로 만들 수 있습니다 |
| `conductors` | `{이름: galerkin.eddy_current3d.Conductor}`: 영역과 자속벽 위의 단자 둘 |
| `electrical_conductivity`, `relative_permeability`, `flux_walls`, `wall_vector_potential`, `tree`, `space` | [3D 엔진](transient_eddy_current_3d.md#입력)과 같음 |
| `factorizations` | `"two"`(기본값) 또는 `"one"`, 아래 참고 |

코일과 도체마다 `FieldBranch`가 꼭 하나 있어야 합니다.

## 결과

`CircuitEddyCurrent3DResult`는 `time`에 대한 읽기 전용 배열입니다. `vector_potential`과 `electric_field`(모서리 값), 사면체별
`magnetic_flux_density`, 모든 전도체의 `joule_power`, `magnetic_energy`, 그리고 [2D 문서](circuit_eddy_current.md#결과)의 소자·절점 값을 담습니다.
`factorization_count`와 `iteration_count`는 자기장 풀이에 든 횟수입니다. 벽의 값이 시간에 따라 변하면 `numerical_dissipation`에 벽을 지나 한 일도
들어갑니다.

## 비용

자기장 행렬의 희소 LU가 대부분입니다. 전도성 블록이 있는 상자, 스레드 하나, 15 GB 컨테이너에서 잰 값입니다.

| 코트리 미지수 | 인수분해 한 번 | 풀이 한 번 | 프로세스의 최대 메모리 |
|---|---|---|---|
| 3,732 | 0.16 초 | 1.8 ms | 0.12 GB |
| 10,835 | 1.8 초 | 15 ms | 0.30 GB |
| 31,755 | 24 초 | 66 ms | 1.1 GB |
| 56,058 | 94 초 | 0.18 초 | 2.6 GB |
| 109,228 | 26 분 | 1.1 초 | 11.2 GB |

**미지수가 약 50,000개를 넘으면 직접 풀이는 실용적이지 않습니다.** 미지수가 두 배일 때 시간은 16배, 메모리는 네 배가 들었고, 기본 설정은 인수분해가 두 번
필요합니다. 가장 큰 두 값은 다른 작업이 나머지 코어를 쓰는 동안 쟀습니다.

- `factorizations="two"`는 후진 Euler용과 BDF2용 LU를 모두 보관합니다. 다이오드와 스위치는 사건마다 둘 사이를 오갑니다.
- `"one"`은 앞의 것만 보관하고, BDF2는 이를 전처리로 쓴 켤레 기울기로 상대 잔차 1e-12까지 풉니다. 어떤 메시에서도 12번 이하면 됩니다. 검증에 쓴
  변압기(미지수 12,755개, 200걸음)는 12초와 0.81 GB 대신 37초와 0.69 GB가 들었습니다. 두 번째 인수분해가 메모리에 들어가지 않거나 걸음 수가 적을 때
  이득입니다.
- 끊긴 전류 규칙의 시험 걸음은 늘 이 방법으로 풉니다(검증에서 최대 42번). 그래서 어떤 회로도 세 번째 인수분해가 필요 없습니다. 허용 오차에 닿지
  못한 풀이는 `CircuitFieldSolveError`로 실행을 멈춥니다.
- 모든 걸음의 `A`와 `dA/dt`를 보관합니다. 모서리와 걸음마다 16바이트이며, 모서리 234,000개에서 100걸음에 0.37 GB입니다.

**자기장을 반복법으로 푼다면** 허용 오차가 회로에 전해집니다. 작은 도선 모델에서 상대 잔차 1e-8은 전류를 1.4e-10, 에너지 항등식을 1.5e-10만큼
바꾸었고, 1e-6은 5.6e-8과 5.4e-8만큼 바꾸었습니다. 메시 하나의 값이며 상한이 아닙니다.

## 검증

기준은 코드보다 먼저 등록했고, 대부분은 시제품을 돌려 본 뒤에 정했습니다. Linux 컨테이너, BLAS 스레드 하나이며, OpenBLAS Haswell과 SkylakeX 커널
가운데 큰 값을 적었습니다. 시험은 `tests/galerkin/test_circuit_eddy_current3d.py`입니다.

**A1**: 공기 중의 토로이드 코일. **A2**: 토로이드 코일 둘(결합 계수 0.93), 첫째에 하프 브리지, 둘째에 R과 C가 달린 다이오드 브리지. **W**: 동축 귀로가 있는 구리
도선에 R과 C를 거쳐 1 V. **T**: 100회 감은 연선 토로이드 안의 도선에 1 V, 코일에는 저항. **B**: 벽 사이의 구리 기둥 둘과 그 둘레의 토로이드 코일
둘. 공기 중 코일의 모델은 `Psi = L i`이며, 자기장 없이 시험 안에 따로 쓴 풀이와 비교합니다. W와 T의 전류는 닫힌 형식의 역 Laplace 변환입니다. T에서 코일은
확산 시간의 0.1배에 도선 전류를 32 % 바꾸므로, 한 방향 결합으로는 통과할 수 없습니다.

| Id | 확인 | 기준 | 측정 |
|---|---|---|---|
| V0 | 회로 루프, 회전기 모듈, 3D 엔진은 고치지 않음; 이들의 실행 열 개 | 같은 바이트 | 충족 |
| V1 | 같은 격자의 3D 엔진: A1, 전압과 전류로 구동한 W, 개방한 T; 자기장, 전류, 전압, 손실, 에너지 | ≤ 1e-10 | 3.8e-12 |
| V2 | 스위치와 다이오드가 있는 A1, A2를 집중 소자 코일과 비교: 전류, 절점 전압; 다이오드 상태 | ≤ 1e-9; 같음 | 3.2e-10; 같음(7번, 30번 변화) |
| V3 | W를 확산 시간의 0.1, 0.5, 1, 2배에서 닫힌 형식과 비교, 최댓값으로 나눔 | ≤ 2e-3 | 6.6e-4 |
| V3b | 메시에 대한 차수; 걸음에 대한 차수 | ≥ 1.5; ≥ 1.8 | 2.11; 2.02 |
| V4 | T: 확산 시간의 0.1, 0.5, 2배에서 도선; 0.5, 2배에서 코일; 0.1배에서 코일 | ≤ 2e-3; ≤ 5e-3; ≤ 2e-2 | 6.3e-4; 1.6e-3; 1.05e-2 |
| V4c | 감는 방향을 뒤집은 T: 도선 전류는 같고 코일 전류는 반대 | ≤ 1e-10 | 0 |
| V5 | 걸음마다 정확한 전력 항등식, W, T, A2, 두 적분법 | 최대 에너지의 ≤ 1e-11 | W, T 8.6e-14; **A2 2.9e-10: 등록했으나 미충족** |
| V6 | `numerical_dissipation`의 합을 열로 나눈 값, W, T | ≤ 1e-2 | 1.2e-3 |
| V7 | 끊긴 코일과 끊긴 도선; 다이오드가 있을 때; 자속을 지키는 구리 코어 둘레의 코일; 전원이 줄어드는 동안 열리는 무관한 스위치; 한 걸음 안에 끝나는 전류의 전환 | 거부; 허용 | 충족 |
| V7 | 변하는 벽이 흘리는 전류를 끊음, `L/R`가 1/10걸음; 1/100걸음 | 거부; 허용 | **둘 다 허용: 등록했으나 미충족** |
| V7b | 켤레 기울기로 푼 시험 걸음을 인수분해와 비교 | ≤ 1e-6 | 1.6e-8 |
| V8 | 스위치와 다이오드가 있는 W에서 `"one"`과 `"two"`: 전류; 항등식 | ≤ 1e-10; ≤ 1e-11 | 도선 2.1e-11, **저항과 다이오드 2.8e-10; 3.5e-11: 등록했으나 미충족** |
| V9 | W의 메시에서 자체 회로 방정식으로 푼 GetDP 3.2.0, 후진 Euler, 모든 걸음(저장된 값) | ≤ 1e-8 | 4.8e-13 |
| V10 | 주입한 결함: 코일의 반작용, 유도 전류의 부호, 전도도, 수렴하지 않은 시험 걸음, 틀린 BDF2 계수, 모자란 반복 횟수 | 저마다 기준의 10배 이상; 차수 < 1.5; 이름 있는 오류 | 19배 이상; −5.8; 충족 |
| V11, V12 | 한 프로세스와 새 프로세스에서 같은 바이트; 이름을 든 거부 | 충족 | 충족 |
| V13 | B의 네 가지의 상반성: 세 계수의 단위 응답; 서로 바꾼 가지의 전류 | ≤ 1e-10 | 6.5e-15; 4.8e-14 |

원인은 결과를 본 뒤에 찾았고(*사후*), 기준은 바꾸지 않았습니다.

- *항등식과 전류(V5, V8).* 항등식에서 자기장의 몫은 2e-14로 맞습니다. 나머지는 작은 회로 계의 반올림입니다. A2에서 풀이기는 먼저 모든 다이오드가 막혔다고 놓으므로
  코일 전류가 차단 저항을 지나게 됩니다. 1e4, 1e6, 1e8 Ohm에서 항등식의 오차는 2e-13, 3e-10, 2e-8입니다. V8에서는 1.7e-7 Ohm 저항 양 끝의 절점
  전위가 반올림됩니다. 켤레 기울기를 쓰지 않은 실행에서도 직렬인 두 소자의 전류가 1.5e-10만큼 다릅니다.
- *변하는 벽(V7).* 자기장은 한 묶음으로 세는데, 그 에너지의 대부분이 벽이 만든 자기장입니다. **변하는 벽이 흘리는 전류를 끊어도 알아채지 못합니다.** `L/R`가 걸음의
  약 1/40보다 짧은 회로라면 시험 걸음도 놓칩니다. 시험 걸음은 벽의 값을 멈춰 두기 때문입니다.

등록할 때는 구멍이 있는 도체를 거부할 것으로 예상했지만 실제로는 풉니다. 1 T/s로 커지는 자기장 안의 사각 고리가 내는 열은 독립된 2D 해(895 W)보다 0.1 m 격자에서
3.8 %, 0.2 m 격자에서 10.6 % 큽니다.

## 한계

- [3D 엔진](transient_eddy_current_3d.md#한계)과 [회로 풀이기](circuit_eddy_current.md#한계)의 한계가 모두 적용됩니다. 선형 상수 재료, 움직임 없음, 균일한 걸음, 정지 상태의
  시작, 정해진 시각의 스위치입니다. 포화 철심은 없습니다.
- 끊긴 전류 규칙은 자기장을 한 묶음으로 봅니다. 큰 자속 옆에서 끊긴 작은 코일이나 변하는 벽이 흘리는 전류는 통과합니다. `numerical_dissipation`을 확인하십시오.
- 맥동을 믿기 전에 `sqrt(L C)`의 주기를 시간 간격과 비교하십시오.
- macOS와 Windows에서는 재지 않았습니다.
