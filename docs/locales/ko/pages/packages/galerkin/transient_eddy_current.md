# 2D 과도 와전류(시간 영역)

[English](../../../../../packages/galerkin/transient_eddy_current.md) | **한국어**

`galerkin.transient_eddy_current`는 등각 P1 삼각형에서 시간 영역 와전류를 SI 단위로 풉니다. 평면은 깊이 1 m당 종방향 벡터
퍼텐셜 `A_z(x, y)`로 시간 조화 [평면 와전류 풀이기](eddy_current.md)와 같고, 축대칭은 한 바퀴 전체에서 고리 퍼텐셜
`A_phi(r, z)`로 시간 조화 [축대칭 풀이기](eddy_current_axisymmetric.md)와 같습니다. 스위칭 과도, 펄스, 비정현 파형에
씁니다. 주파수 하나라면 시간 조화 풀이기가 더 쌉니다. 문서로는
[`em.transient_eddy2d`](../simcase/em_transient_eddy2d.md). 3D는
[3D 과도 와전류](transient_eddy_current_3d.md).

```python
from galerkin.transient_eddy_current import solve_transient_eddy_current, solve_transient_axisymmetric_eddy_current
```

## 정식화

평면, 깊이 1 m당:

```text
-div((1/mu) grad A) + sigma dA/dt = sigma e_k(t)     도체 k 안,
-div((1/mu) grad A)               = 0                도체 밖.
```

도체마다 종방향 전기장 `e_k(t)`(V/m, 1 m당 전압 강하)가 하나 있습니다. 알짜 전류
`I_k = int_k sigma (e_k - dA/dt) dS`를 주면(`current`) `e_k`를 풀고, 아니면 `e_k`를 직접 줍니다(`electric_field`).
`B = (dA/dy, -dA/dx)`.

축대칭, 한 바퀴 전체:

```text
curl((1/mu) curl(A e_phi)) + sigma dA/dt e_phi = J_s(t) e_phi.
```

도체는 자름이 없는 고체 회전체입니다(`E_phi = -dA/dt`, 유도 전류만). 원천은 단면 `S`에 `N`회 감은 권선 코일
(`J_s = N I / S`)이며, 전류(`current`)로 구동하거나 권선 저항(`resistance`)을 거친 단자 전압(`electric_potential`)으로
구동합니다: `V_k = R_k I_k + dPsi_k/dt`, `Psi_k = int_k (N_k/S_k) A 2 pi r dS`. 축에서 `A_phi = 0`이고, `A/r` 항과 가중
질량은 [정자기](magnetostatics.md)처럼 정확히 적분합니다.

**시간 적분.** 균일 격자, 정지 상태에서 시작합니다(`time[0]`에서 `A = 0`; 모든 원천과 벽 값은 첫 단계부터 작용).
`time_integration="bdf2"`(기본값)는 후진 Euler 한 단계 뒤 BDF2 `(3 A^{n+1} - 4 A^n + A^{n-1}) / (2 dt)`이고,
`"backward_euler"`는 1차입니다. 단계마다 `A`와 회로 미지수(전류 구동 도체의 `e_k`, 전압 구동 코일의 전류)의 결합 선형계를
하나 풉니다. 서로 다른 단계 계수마다 한 번씩 인수분해하므로(희소 LU) 한 실행은 최대 두 번 인수분해합니다. 전류·손실·코일
전압의 `dA/dt`는 방식 자신의 차분 몫입니다. 해가 유한하지 않은 단계는 거부합니다.

변위 전류는 없고, `mu_r`와 `sigma`는 영역마다 상수인 선형 실수입니다.

## 입력

| 인자 | 평면 | 축대칭 |
|---|---|---|
| `time` | s 단위 `(S+1,)` 시각, 엄격히 증가하고 균일([시간 격자](#시간-격자)) | 같음 |
| `electrical_conductivity`, `relative_permeability` | `solve_eddy_current`와 같음 | `solve_axisymmetric_eddy_current`와 같음 |
| 도체 / `coils` | `solve_eddy_current`의 `conductors` | `solve_axisymmetric_eddy_current`의 `coils`(비어도 됨) |
| `current` | `{도체: A}`, 수 또는 콜백 `t -> A` | `{코일: A}`, 마찬가지 |
| `electric_field` / `electric_potential` | `{도체: V/m}`, 종방향 전기장 | `{코일: V}`, 단자 전압 |
| `resistance` | — | `{코일: Ohm > 0}`: 전압 구동 코일엔 필수, 그 밖엔 선택 |
| `prescribed_magnetic_vector_potential` | 자속벽 `{태그: Wb/m}`, 수 또는 콜백 `(x, y, t)`; 필수 | `r > 0` 경계의 `{태그: Wb/m}`, 수 또는 콜백 `(r, z, t)` |
| `time_integration` | `"bdf2"`(기본값) 또는 `"backward_euler"` | 같음 |

전류도 전압도 주지 않은 도체·코일은 0 A이고, 둘 다 줄 수는 없습니다.

### 시간 격자

걸음이 고정된 풀이들은 격자 판정을 함께 씁니다. 이 풀이와 [3D](transient_eddy_current_3d.md),
[회전기](rotating_machine.md), [회로](circuit_eddy_current.md), [등위 집합](level_set.md), [고체 동역학](fsi.md), 다공질 매질([유동](porous_flow.md), [포로탄성](poroelasticity.md)의 BDF2), 과도
Navier–Stokes([2D](transient_navier_stokes.md), [3D](transient_navier_stokes3d.md)) 풀이입니다. 걸음들이 첫 걸음의 1e-12까지
같으면 균일합니다. `numpy.linspace`나 `numpy.arange`로 만든 긴 격자는 약 8,000걸음부터 시각의 반올림만으로 이를 벗어납니다.
이때는 모든 걸음이 평균 걸음에서 `4 eps max|t|` 이내이고 걸음의 1e-9 이내이면 받습니다. 쓰는 걸음은 `time[1] - time[0]`입니다.

균일하지 않은 격자, 단정밀도나 짧은 십진 글자로 적은 시각은 여전히 거부합니다. 0에서 먼 시각에 시작하는 긴 격자도 반올림만으로
걸음의 1e-9를 넘으면(`eps max|t|`가 걸음의 약 2e-10보다 크면) 거부합니다. 이런 계산은 0에서 시작하십시오.

## 결과

배열은 읽기 전용이고 `.units`가 필드마다 SI 단위를 줍니다. 0번은 `time[0]`의 정지 상태입니다.

- 평면 `TransientEddyCurrentResult`: `time`; `magnetic_vector_potential` `(S+1, N)` Wb/m; `magnetic_flux_density`
  `(S+1, M, 2)` T(요소별); `current_density` `(S+1, M)` `J = sigma (e_k - dA/dt)`의 요소 평균(A/m²); `current`,
  `electric_field` `{도체: (S+1,)}`(A, V/m); `joule_power_per_depth` `(S+1,)` 순간 손실 `int J²/sigma`(W/m);
  `magnetic_energy_per_depth` `(S+1,)` `1/2 ∫ν|∇A|²`(J/m, 요소마다 셉니다).
- 축대칭 `TransientAxisymmetricEddyCurrentResult`: 한 바퀴 기준 같은 필드(`joule_power`는 W, 유도 손실만;
  `magnetic_energy`는 J), `current`, `electric_potential` `{코일: (S+1,)}`(A, V; `R I + dPsi/dt`, 저항 없는 전류 구동
  코일은 `dPsi/dt`만). `current_density`는 코일의 `N I / S`를 포함합니다.

거부: 균일하지 않거나 감소하는 시간 격자, 시각 두 개 미만, 모르는 `time_integration`, 자속벽 없는 평면 실행(시간 조화
풀이기의 반환 도체 `ground`는 아직 없음), 전류와 전압을 함께 받은 도체·코일, 양의 저항이 없는 전압 구동 코일, 코일 안의
전도도, 유한하지 않거나 문자열인 값, 그리고 시간 조화 풀이기가 거부하는 것.

## 검증

사례·닫힌 꼴·기준은 코드보다 먼저 등록했습니다. Linux 컨테이너, BLAS 1스레드; 구리 `sigma = 5.8e7 S/m`, `mu_r = 1`,
`D = 1/(mu0 sigma)`, `tau = d²/D`. 시험: `tests/galerkin/test_transient_eddy_current.py`,
`test_transient_eddy_current_steady.py`.

| Id | 사례 | 기준 | 측정 |
|---|---|---|---|
| T1 | 평면 판 `|x| < d = 0.01 m`, 자속 계단 `A(±d) = ∓B₀d`, 알짜 전류 0, 0.2 tau에서 푸리에 급수(4,000항)와 비교, BDF2 400단계 | nx = 32에서 최대 절점 오차 ≤ `B₀d`의 5e-4; 32 → 64 차수 ≥ 1.8 | 2.9e-4, 7.6e-5; 차수 1.91: 충족 |
| T2 | 그 깊이당 손실을 0.05, 0.1, 0.2 tau에서 급수와 비교(nx = 64) | ≤ 2e-2 | 5.1e-4, 1.7e-4, 1.6e-3: 충족 |
| T3 | 깊은 판(`d = 0.04 m`)의 한 면 계단, `e`를 0으로 고정, 0.001·0.002 `tau_d`에서 `erfc`와 비교 | 계단의 ≤ 2e-3 | 5.0e-4, 2.1e-4: 충족 |
| T4 | 축대칭 원기둥 `r < a = 0.01 m`, 자속 계단 `A_phi(a) = B₀a/2`, 0.2 tau에서 `J₁` 급수(2,000항)와 비교 | n_r = 32에서 최대 절점 오차 ≤ `B₀a/2`의 1e-3; 32 → 64 차수 ≥ 1.8 | 3.6e-5, 1.4e-5; **차수 1.36: 등록, 미충족** |
| T5 | T1(nx = 64)의 시간 차수, 25–200단계, 연속 반감 차이로 | BDF2 ≥ 1.8; 후진 Euler ≥ 0.9 | 2.04; 0.99: 충족 |
| T6 | 40 × 40 mm 자속벽 상자의 4 × 4 mm 구리 막대 둘, `I₁ = −I₂ = cos(omega t)`, 2 kHz, 주기당 200단계로 10주기: 마지막 주기 푸리에 계수를 `solve_eddy_current`와 비교 | A(L2), `e₁`, 평균 손실 ≤ 2e-3 | 3.6e-5, 2.8e-4, 1.0e-4: 충족 |
| T7 | T6을 주기당 100, 200단계로 | 차이가 3배 이상 줄어듦 | 4.00, 4.00, 3.96: 충족 |
| T8 | 구리판 위 20회 코일(축대칭), 1 kHz, `solve_axisymmetric_eddy_current`·`coil_impedance_matrix`와 비교 | A, 코일 전압, 평균 손실 ≤ 2e-3 | 6.2e-5, 3.1e-4, 1.7e-4: 충족 |
| T9 | T8의 코일을 공기 중에서 0.1 Ω을 거쳐 1 V 계단 구동, 0 Hz `coil_impedance_matrix`의 `L`로 `(V/R)(1 − e^{−Rt/L})`와 비교, `tau_L/200` 간격 | 1, 2, 5 `tau_L`에서 ≤ 1e-4 | 6.1e-6, 3.3e-7, 1.6e-7: 충족 |
| T10 | T6을 자신의 `e₁(t)`, `e₂(t)`로 `electric_field` 구동 | 되찾은 전류 ≤ 최댓값의 1e-9 | 1.5e-13: 충족 |
| T11 | 실행 전체의 에너지 수지 `int Σ e I dt − W(T) − int P dt`를 입력으로 나눔(BDF2, 주기당 200단계; 잔차는 방식의 수치 소산과 사다리꼴 적분 오차이며 따로 빼는 항 없음) | ≤ 1e-2 | T6 −2.9e-4, T8 1.1e-5: 충족. 후진 Euler(보고): 5.2e-2, 2.2e-1 |
| T12 | 오류 주입: 질량항 제거, BDF2 계수 1.45, 전류 제약 부호 반전, 코일 저항 무시 | 모두 검출 | 유한하지 않아 거부; 차수 −6.2; 오차 1.0; 오차 4.0: 모두 검출 |
| T13 | 한 프로세스와 새 프로세스에서 바이트 동일 | 동일 | 충족 |
| T14 | 거부: 균일하지 않거나 너무 짧거나 감소하는 시간, 알 수 없는 방식, 귀로 없음, 한 도체에 두 구동, 알 수 없는 이름, 유한하지 않거나 수가 아닌 값, 텍스트, 저항 > 0 없는 전압 구동 코일, 코일의 전도도 | 이름 있는 오류 | 14건: 충족 |
| T15 | 원천·벽이 0이면 정확히 0 유지 | 0 | 충족 |
| T16 | T6 막대에 1 A 상수를 20 ms 뒤 0 Hz `solve_eddy_current`와 비교 | ≤ 1e-6 | 1.1e-14(A), 2.5e-14(`e`): 충족 |

**T4 원기둥 차수.** 오차는 작지만(3.6e-5, 기준 1e-3) `h²`보다 느리게 줄고, 메시가 세밀할수록 더 느려집니다.
1,600단계에서 전체 절점 최대 오차는 n_r = 16, 32, 64, 128에서 1.29e-4, 3.52e-5, 1.40e-5, 6.52e-6입니다(차수 1.87,
1.33, 1.10). 최댓값 위치는 성긴 두 메시에서 r ≈ 0.63a–0.69a, 세밀한 두 메시에서는 축 바로 옆(r ≈ 0.11a–0.13a)입니다.
축에서 떨어진 곳(r ≥ a/4)의 최댓값도 1.29e-4, 3.52e-5, 1.20e-5, 5.66e-6이어서, 느린 차수가 축 근처에만 있지는
않습니다. 시간 간격 탓이 아니고(400·1,600·6,400단계에서 세 자리까지 같은 값), 정상 상태 `A_phi = B₀ r/2`는 9e-16까지
재현합니다. 이 진단은 결과 뒤에 했고(*사후*), 느린 차수의 원인은 밝히지 못했습니다. 시험은 충족한 조항을 확인하고
차수는 기록하며, 차수 단언은 시험 모음 밖에 둡니다.

## 한계

- P1 삼각형, 균일 시간 간격만이며, 정지 상태에서 시작합니다.
- 평면 실행에는 자속벽이 필요합니다. 시간 조화 풀이기의 반환 도체 `ground`는 아직 없습니다.
- 비선형(포화) 재료와 움직임은 없고, 권선 저항은 코일당 하나까지입니다. 인덕터, 콘덴서, 여러 전원이 있는 회로는
  [2D 과도 와전류와 회로의 결합](circuit_eddy_current.md)에서 다룹니다. 권선 손실은 `joule_power`에 들지 않습니다.
- 축대칭 최대 절점 오차는 2차보다 느리게, 시도한 메시에서 차수 1.1과 1.9 사이로 수렴합니다(T4).
- 후진 Euler는 BDF2에 맞는 간격에서 소산이 큽니다(T11).
- **코일에 전류 계단을 주면 단자 전압에 충격이 생기고** `1/dt`로 커집니다. BDF2에서는 둘째 걸음에 부호가 반대인 가짜 충격이
  뒤따릅니다. 한 걸음에 고르게 편 정확한 충격(`L I/dt`)을 1로 하면, 유도 전압은 `time[0]`의 계단(상수 전류 포함) 뒤에 1과
  −0.5, 그 뒤의 계단에서 1.5와 −0.5이고, 후진 Euler에서는 1과 0입니다. 쇄교 자속은 둘 다 맞습니다. 둘째 걸음의 전압과 전류의
  곱은 부호가 틀리고, `time[0]`의 계단 뒤에 전압을 걸음마다 더하면 쇄교 자속의 절반이 됩니다. 고체 도체의 `electric_field`도
  같아서, 둘째 걸음의 값이 첫 걸음의 −0.42배입니다(후진 Euler는 +0.05배; T6의 막대, 1 µs 간격). 이런 구동에는
  `"backward_euler"`를 쓰거나 전류를 여러 걸음에 걸쳐 올리십시오.
