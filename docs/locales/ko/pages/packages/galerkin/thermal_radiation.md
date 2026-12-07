# 열전도의 표면 복사

[English original](../../../../../packages/galerkin/thermal_radiation.md)

`galerkin.thermal.solve_steady_heat`와 `galerkin.transient_heat.solve_transient_heat`는
`radiation=`을 받습니다. 지정한 외곽 변이 회색체 복사로 주변에 열을 잃으며, 같은 변에
[유속과 대류](thermal_flux_robin.md)를 함께 둘 수 있습니다. 2D 평면·축대칭의 정상·과도
풀이가 받고, 정상·과도 3D 풀이 `galerkin.thermal3d.solve_steady_heat_3d`와
`galerkin.transient_heat3d.solve_transient_heat_3d`도 태그 면에서 받습니다([정상 3D](#정상-3d),
[과도 3D](#과도-3d)). 정상 평면 풀이에서는 변들이 서로 복사를 주고받을 수도 있습니다
([면 사이 복사](#면-사이-복사)).

## API와 단위

```python
result = solve_steady_heat(
    mesh, thermal_conductivity=2.0, prescribed_temperature={i: 600.0 for i in left_nodes},
    convection={"right": (10.0, 290.0)},
    radiation={"right": (0.8, 300.0)},          # (emissivity, ambient_temperature, K)
)
result.outward_radiative_heat_rate_per_depth    # 절점별 W/m, 양수는 물체를 떠남
result.newton_residuals                         # Newton 수렴 기록
```

복사하는 변은

`q_rad = emissivity * sigma * (T^4 - T_amb^4)`

를 잃습니다. `sigma = scipy.constants.Stefan_Boltzmann`이고 온도는 절대 온도 K입니다. 경계
조건은 `q.n = g_out + h*(T - T_conv) + q_rad`가 됩니다.

| 입력 | 계약 |
| --- | --- |
| radiation | 외곽 변 태그 → `(emissivity, ambient_temperature)` |
| emissivity | `0 <= emissivity <= 1`, 무차원. 스칼라 또는 대류 쌍과 같은 `(points_m, outward_normals)` 콜백 |
| ambient_temperature | 절대 온도 K, `> 0`. 스칼라 또는 같은 콜백 |
| 변 | 대류 변과 같이 검증: 외곽, 소유 삼각형 하나, `radiation` 안 중복 없음, 두 끝이 모두 지정 절점인 변 아님. 복사·대류·유속 조건 하나씩이 한 변을 공유할 수 있음 |
| 온도 | 방사율이 양수이면 모든 지정 온도(과도는 걸음마다)와 복사 절점의 초기 온도가 `> 0` K |

주변은 표면만 바라보는 `T_amb`의 흑체 둘레입니다. 물체 표면 사이 형상 계수(view factor),
참여 매질, 스펙트럼·방향 방사율은 없습니다. 과도 풀이의 복사 데이터는 시간에 따라 변하지 않습니다.

결과에는 `outward_radiative_heat_rate`(축대칭, 회전 전체 W) 또는
`outward_radiative_heat_rate_per_depth`(평면, W/m)가 더해집니다. `q_rad`의 일관 절점
적분입니다. 성분별 열 균형은 정상 풀이에서 `generated + reaction - G - C - R = 0`,
과도 풀이의 각 걸음에서 `storage = generated + reaction - G - C - R`입니다. `radiation`이
없으면 이 필드는 `None`입니다. 양의 방사율이 없으면 `newton_residuals`도 `None`입니다.

축대칭 풀이는 변을 `2*pi*r`로 가중합니다. 대칭축 변의 0이 아닌 방사율은 그곳의 유속이나
열전달 계수처럼 거부합니다.

## Newton 풀이

이 항은 T에 대해 비선형입니다. 정상 풀이는 복사를 주변 온도에서 선형화한 해(`h_rad = 4
emissivity sigma T_amb^3`인 Robin 항)에서 시작해 정확한 접선

`dR_a/dT_b = integral of 4 emissivity sigma T^3 phi_a phi_b ds`

로 Newton 반복을 합니다. 복사 열량과 접선은 4점 Gauss 변 규칙으로 적분합니다(선형 변 온도의
4차식에 정확). 과도 풀이의 후진 Euler 걸음마다 이전 상태에서 같은 반복을 합니다. 자유 잔차가
반올림 하한에 닿으면 멈춥니다: 정확히 0이거나, 척도의 1e-8 이하이면서 더 이상 절반으로
줄지 않을 때입니다. 그 뒤 풀이기 자체의 정규화 자유 잔차와 성분 열 균형 검사(1e-10)가
그대로 적용됩니다. 복사 절점 온도를 0 이하로 만드는 걸음은 반으로 줄입니다. 반감이 30번을
넘거나 반복이 50번을 넘으면 `RadiationNewtonError`를 냅니다. `JouleConvergenceError`와 같은
꼴로, `reason`, `history`(완료한 각 반복의 정규화 자유 잔차, 각자의 척도), `last_temperature`
(실패한 반복의 절점 온도 K 읽기 전용 복사)를 담은 `RuntimeError`입니다. 과도 풀이에서는
`TransientHeatStepError`에 연결됩니다.

`newton_residuals`는 각 반복의 최대 자유 잔차를 모두 수렴한 반복의 잔차 척도로 나눈
목록이라, 수렴 차수를 보여 줍니다. 과도 결과는 걸음마다 이런 튜플 하나를 담습니다.

지정 온도나 양의 대류가 없는 성분은 복사가 기준을 잡으므로, 정상 풀이에 다른 조건이 필요
없습니다.

모든 방사율이 0이면 복사 없는 풀이와 비트까지 같습니다(복사 열량은 0 배열). 복사는 NumPy
값만 받습니다. JAX·PyTorch 입력은 거부하고(`TypeError`), `motion=`도 거부합니다(비선형
풀이의 형상 미분 없음).

## 부동소수의 한계

Newton 반복값은 K 단위 온도를 double로 저장하므로 간격이 약 `2.2e-16 * T`입니다. 요소
전도도를 곱한 이 간격이 풀이가 닿을 수 있는 최소 잔차입니다. 전도도가 복사·저장 열보다
압도적으로 크면(평형 근처의 매우 잘 전도하는 거의 등온 물체) 이 하한이 Newton 수용 기준
1e-8을 넘을 수 있고, 그 걸음은 `RadiationNewtonError`로 거부됩니다. 1 cm 정사각형 집중 물체,
`k = 1e6 W/(m K)`, 1000 K에서 300 K 주변으로 냉각(600 s에 100걸음)에서 측정: 13번째 걸음에서
잔차가 8.7e-8 W/m에 멈추고 평균 온도는 334.3 K이며, `2.2e-16 * 334.3 K * 1e6 W/(m K) =
7.4e-8 W/m`입니다. 잔차 척도 8.24 W/m에 대해 1.06e-8입니다. 같은 물체가 1000 K에서 500 K까지
식는 아래 검증 사례는 모든 걸음에서 수렴합니다.

## 정상 3D

```python
result = solve_steady_heat_3d(
    mesh, thermal_conductivity=2.0, prescribed_temperature={i: 600.0 for i in x0_nodes},
    convection={"x1": (10.0, 290.0)},
    radiation={"x1": (0.8, 300.0)},             # {면 태그: (emissivity, 주변 K)}
)
result.outward_radiative_heat_rate              # (N,) W, 양수는 물체를 떠남
```

`radiation`은 `mesh.tagged_faces` 태그를 상수 `(emissivity, ambient_temperature)` 쌍으로
보냅니다(3D 대류가 상수를 받는 것과 같음). 면은 대류 면과 같이 검증합니다(비지 않은 외곽
태그, `radiation` 안 중복 삼각형 없음, 모든 삼각형이 완전히 지정된 태그 아님). 복사 열량과
접선은 Radon 7점 삼각형 규칙으로 적분합니다(선형 면 온도의 5차 피적분 함수에 정확).
`SteadyHeat3DResult`에 `outward_radiative_heat_rate`(W)와 `newton_residuals`가 더해지고,
`relative_conservation_residual`은 복사 열도 뺍니다.

방사율이 양수이면 내부 `galerkin._radiation3d`의 Newton 풀이가 2D와 같은 정지 규칙과
`RadiationNewtonError`로 풉니다. 연결 성분마다 기준 온도 하나(복사만으로 잡힌 성분은 첫 복사
면의 주변 온도)와 모든 크기에서 직접 희소 풀이를 씁니다. 고전도비의 영역별 기준 온도,
미지수 10,000개 위의 켤레 기울기 경로, 열접촉, `motion=`은 복사와 함께 쓰지 않습니다(접촉과
motion은 거부). 모든 방사율이 0이면 복사 없는 풀이를 비트까지 같게 실행하고 복사 열량 0을
보고합니다.

## 과도 3D

`solve_transient_heat_3d(..., radiation={면 태그: (emissivity, ambient_temperature)})`는 같은 상수
쌍을 받습니다. `TransientHeat3DResult`에 `outward_radiative_heat_rate` (S-1, N) W와
`newton_residuals`(구간마다 기록 하나)가 더해지고, 각 구간은 `storage = generated + reaction -
G - C - R`을 만족합니다. 방사율이 양수이면 후진 Euler 구간마다 공용 Newton 반복을 이전 상태에서
돌립니다. 미지수는 연결 성분마다 기준 온도 하나(첫 절점의 초기 온도)에서의 증분이고, 저장항은
`M (u - u_prev)/dt`, 전도는 성분 중심화 장에 적용하며, 반복마다 직접 희소 풀이를 씁니다. 호출
가능한 열원은 선형 풀이처럼 구간 중점에서 평가합니다. Newton 뒤 각 구간은 선형 3D 풀이의 자유
잔차 검사(절점 척도 `|M| |du|/dt + |K + H| |du| + |rhs|`에 복사 크기를 더한 것의 1e-10)와 성분별
열 균형(1e-10)을 통과해야 합니다. 복사 절점의 초기 온도와 모든 지정 온도는 > 0 K여야 하고,
열접촉은 거부하며, 구간 사이에 공유하는 분해와 선형 풀이의 영역별(고전도비) 기준은 쓰지
않습니다. 모든 방사율이 0이면 선형 풀이와 비트까지 같고 복사 열량은 0입니다.

1 cm 정육면체, `k = 1e6 W/(m K)`, 1000 K에서 500 K 냉각의 반올림 하한: Newton 잔차가 척도의
1.4e-9–1.8e-9에서 멈추며(평균 501 K에서 1.65e-9 W, 요소 크기 h = 5 mm로
`2.2e-16 * T * k * h` = 5.6e-10 W 수준), 1e-8 수용 기준 아래입니다. 그때 구간 열 균형은 최대
2.2e-14입니다.

## 시간 의존 주변 온도

과도 풀이는 주변의 열 사이클을 위해 시간에 따라 변하는 주변 온도를 받습니다. 2D(`solve_transient_heat`)는
대류 데이터의 네 꼴을 받습니다: 스칼라, `callback(position, outward_normal)`, `callback(time) -> 스칼라`,
`callback(position, outward_normal, time) -> (Q,)`(필수 위치 인자 수로 구별). 3D(`solve_transient_heat_3d`)는
스칼라 또는 `callback(time) -> 스칼라`입니다. 시간 의존 값은 `time[0]`에서 검증용으로 표본을 뜨고, 이후
모든 시간 의존 경계값처럼 각 후진 Euler 걸음의 끝에서 평가하므로 이력은 시간 1차입니다. 각 걸음의 복사
항·접선·복사 열량은 그 걸음의 주변 온도를 씁니다. 방사율은 시간에 의존하지 않으며(시간 꼴은 거부), 정상
풀이는 시간 의존 값을 거부합니다. 상수 `callback(time)`은 스칼라의 풀이와 비트까지 같습니다.

```python
radiation={"right": (0.8, lambda t: 400.0 + 100.0 * np.sin(2 * np.pi * t / 2000.0))}
```

## 면 사이 복사

`solve_steady_heat(..., enclosure_radiation={"surfaces": {tag: emissivity}, "ambient_temperature": T})`는
지정한 경계 변들이 회색 확산 밀폐로서 서로 복사를 주고받게 합니다(정상, 평면). 변 하나가 길이 L_i의
조각 i이고, 방사력은 변 위 T^4의 평균(4점 Gauss, P1에 정확)을 씁니다. 시야 인자는 Hottel의
crossed-strings 규칙 `L_i F_ij = (교차 끈 - 비교차 끈) / 2`로 구하며, 서로 완전히 보이는 조각에
정확합니다. radiosity는 `[I - diag(1 - eps) F] J = diag(eps) sigma <T^4> + diag(1 - eps) F_amb sigma T_amb^4`를
풀고, 순 외향 열유속 `q_i = J_i - (F J)_i - F_amb,i sigma T_amb^4`가 조각의 두 절점에 하중 `q_i L_i / 2`로
들어갑니다. 접선은 정확합니다. 이 항은 `outward_radiative_heat_rate_per_depth`와 공용 Newton 풀이에
합쳐지고, 결과에 `radiosity`(조각별 W/m^2), `view_factor`(N x N), `enclosure_edges`(공동이 왼쪽에
오도록 방향을 맞춘 조각의 절점 쌍)가 더해집니다.

- `ambient_temperature=None`: 닫힌 공동. 조각들이 공동을 향하는 볼록 다각형 고리 하나를 이뤄야 하고,
  F의 모든 행 합이 1e-10 안에서 1이어야 합니다.
- `ambient_temperature=T`(> 0 K): 열린 배치. 나머지 시야 `F_amb = 1 - sum_j F_ij`는 T의 흑체 주변을
  봅니다. 모든 쌍이 서로 완전히 보여야 합니다(서로의 앞면, 다른 조각을 가로지르는 끈 없음).
- 지정 온도로 잡힌 변도 복사를 냅니다. 밀폐로만 잡힌 성분은 다른 성분(또는 주변 온도)이 온도 수준을
  정하면 풀립니다. 모든 방사율이 0이면 밀폐 없는 풀이와 비트까지 같습니다.
- 이름 있는 거부: 닫힌 공동 안의 장애물(고리 둘), 비볼록 공동, 서로 일부만 보이거나 가려진 쌍(열린
  배치), `radiation`에도 있는 변, [0, 1] 밖의 방사율, 0 K 이하 주변 온도, 미지·중복 변, 축대칭, `motion`,
  JAX·PyTorch 값, 2000개 넘는 조각(밀집 행렬: F, radiosity 행렬과 그 LU, 밀집 접선 블록이 각 약 32 MB,
  합 약 130 MB, LU 한 번 약 2.7e9 flop).

### 한계와 다음 조각

공동 안의 장애물(예: 고리 안의 가열 원통)은 지원하지 않습니다. 이 단계의 승인된 범위에 있었으나
기준을 통과하지 못했습니다. 볼록 장애물 하나를 감는 팽팽한 끈을 두 가지로 구현했고 둘 다 동심
정다각형(r1 = 1, r2 = 2)에서 F의 닫힘을 깼습니다: 최단 경로 끈은 행 합 오차 0.5와 완전히 가려진
쌍에 F = 0.5(N = 16, 64, 256), 통로마다 감김 부류를 고정한 끈은 행 합 15.6(N = 16). 그 뒤 범위를 장애물
없는 밀폐로 줄였고, 이는 결과를 본 뒤의 결정입니다. 장애물은 별도로 등록한 조각이 필요하며, 방법
자신이 아닌 독립 시야 인자 기준을 함께 정해야 합니다(정확한 가시 구간 적분은 방법과 기준을 겸하게
됩니다).

## 자연 대류 h(T), 정상 3D

```python
result = solve_steady_heat_3d(
    mesh, thermal_conductivity=2.0, prescribed_temperature={i: 350.0 for i in z0_nodes},
    natural_convection={"z1": (5.0, 300.0)},     # {면 태그: (h0, 주변 K)} 또는 (h0, 주변 K, n)
)
result.outward_natural_convective_heat_rate     # (N,) W, 양수는 몸체를 떠남
```

`natural_convection`은 계수가 온도 차를 따르는 대류입니다. 면은 q = h0 |T - T_amb|^n (T - T_amb)를 잃고,
h(T) = h0 |T - T_amb|^n입니다. 기본 지수는 n = 1/4(층류 자연 대류)이고, 튜플의 셋째 값으로 [0, 1] 안의 다른 n을
줍니다. h0 >= 0의 단위는 W/(m² K^(1+n))입니다. 면은 `radiation`처럼 확인합니다. 열률과 그 접선
(1 + n) h0 |T - T_amb|^n은 같은 7점 규칙으로 적분합니다. 피적분 함수가 다항식이 아니므로, 온도가 변하는
면에서 규칙은 정확하지 않습니다. `convection`, `inward_heat_flux`, `radiation`과 면을 나눠 쓸 수 있습니다.
복사와 함께면 둘이 한 Newton 풀이에 들어갑니다(`galerkin._natural_convection3d.NonlinearFaces`).

Newton 풀이는 복사가 쓰는 공용 `galerkin._heat_newton` 반복이고 멈춤 규칙도 같습니다. 수렴하지 않으면
`HeatNewtonError`(`galerkin.thermal3d`가 내보냄, `RadiationNewtonError`의 바탕)를 냅니다. T = T_amb에서 접선이 0이므로 주변
온도에서의 선형화로 시작하지 않습니다. 상수 계수 h0 · ΔT_ref^n의 해에서 시작합니다. ΔT_ref는 지정 온도 T_D에
대한 |T_D − T_amb|의 최댓값이되 1 K 이상이고, 지정 온도가 없으면 1 K입니다. 양수 h0는 지정 온도 없는 성분을
붙듭니다(양수 방사율처럼). `SteadyHeat3DResult`에 `outward_natural_convective_heat_rate`(W)가 더해지고,
`relative_conservation_residual`도 이를 뺍니다. 열 접촉과 `motion=`은 거부합니다. 모든 h0가 0이면 없는 풀이와
비트까지 같고 열률은 0입니다.

## 자연 대류 h(T), 정상 2D

```python
result = solve_steady_heat(
    mesh, thermal_conductivity=2.0, prescribed_temperature={i: 350.0 for i in left_nodes},
    natural_convection={"right": (5.0, 300.0)},     # {변 태그: (h0, 주변 K)} 또는 (h0, 주변 K, n)
    coordinate_system="cartesian",                 # 또는 "axisymmetric"
)
result.outward_natural_convective_heat_rate_per_depth   # (N,) W/m. 축대칭이면 한 바퀴의 W
```

위 3D 항의 2D 꼴입니다. 변은 h0 |T − T_amb|^n (T − T_amb)를 잃고, 기본 n = 1/4이거나 셋째 값으로 [0, 1] 안의
n을 줍니다. h0 >= 0과 주변 온도는 복사의 쌍처럼 상수 또는 callback(position, outward_normal)이고, n은 상수입니다.
변은 복사처럼 확인하고 적분합니다(4점 Gauss, 축대칭에서는 2πr, 대칭축 변의 0이 아닌 h0는 거부). 대류·유속·복사와
변을 나눠 쓸 수 있습니다. 복사와 함께면 둘이 한 Newton 풀이에 들어갑니다(`galerkin._natural_convection.NonlinearEdges`).
시작은 상수 계수 h0 · max(1 K, 가장 큰 |T_D − T_amb|)^n이고, 수렴하지 않으면 `HeatNewtonError`를 냅니다. NumPy 값만,
정상만 받고(`solve_transient_heat`는 받지 않음) `motion=`과 함께면 거부합니다. 모든 h0가 0이면 없는 풀이와 비트까지
같고 열률은 0입니다.

## 검증

`tests/galerkin/test_thermal_radiation.py`가 구현을 측정하기 전에 등록한 기준을 담습니다.
아래 값은 측정값입니다.

| 사례 | 정답 | 측정 | 기준 |
| --- | --- | --- | --- |
| 한 면 600 K, 다른 면 복사+대류 슬래브 | 표면 에너지 균형 4차 방정식의 근(brentq, mpmath와 1e-14 일치) | 최대 절점 오차 T_s의 1.4e-15(선형 장이라 P1 정확) | 1e-10 |
| Q를 발생하고 양면 복사하는 슬래브 | `T_s = (T_amb^4 + Q L / (2 eps sigma))^(1/4)`와 포물선 | 상승분 L2 오차 1.6e-3 → 2.6e-5(8–64칸), 차수 1.98, 1.99, 2.00, Richardson 평균 4.8e-8 | 2e-3, >= 1.8, 2e-4 |
| Q를 발생하고 옆면에서 복사+대류하는 축대칭 원통 | `T(r) = T_s + Q (R^2 - r^2)/(4k)`, T_s는 4차 근 | 5.7e-4 → 9.2e-6, 차수 1.97, 1.99, 2.00, Richardson 평균 1.1e-8 | 같음 |
| 제조해 2D 장: 오른쪽 변 복사·대류·보정 유속, 위 변 복사·유속 | 장 자체 | 4.4e-3 → 7.0e-5, 차수 1.99, 2.00, 2.00, Richardson 평균 4.5e-9 | 같음 |
| 주변보다 조금 높은 온도 | `h_rad = 4 eps sigma T_amb^3`인 Robin 풀이 | 상승 6, 3, 1.5 K에서 상대 차 4.4e-3, 2.2e-3, 1.1e-3(절반씩), 상승/T_amb = 1e-4에서 2.2e-5 | 비 2 ± 10 %, 1e-3 |
| 1000 K에서 500 K까지 복사 집중 냉각(k = 1e6 W/(m K), Biot 약 5e-7) | 정확한 `t(T) = rho c V/(eps sigma A) · [ln((T0-a)(T+a)/((T0+a)(T-a))) - 2 (atan(T0/a) - atan(T/a))]/(4 a^3)` | 50–400걸음 오차 3.87, 1.95, 0.98, 0.49 K(차수 0.99, 0.99, 1.00), 0.49/500 = 9.8e-4, Richardson 4.4e-6 | 2e-3, >= 0.9, 2e-4 |
| 3D 상자 슬래브(0.1 m, 8 x 2 x 2칸), x0 600 K, x1 복사+대류 | 2D와 같은 4차 근 | 최대 절점 오차 T_s의 1.5e-15, Newton 차수 1.99, 2.00 | 1e-10 |
| x0·x1에서 복사하는 3D 발열 상자 슬래브 | 2D 닫힌 꼴 | 상승분 L2 오차(사면체 원뿔곱 Gauss) x 방향 4–32칸에서 5.4e-3, 1.5e-3, 3.8e-4, 9.5e-5, 차수 1.89, 1.96, 1.98, Richardson 평균 1.2e-6 | 2e-3, >= 1.8, 2e-4 |
| 과도 3D: 여섯 면에서 복사하는 1 cm 정육면체, k = 1e6 W/(m K), 1000 K에서 500 K | A/V = 6/side인 정확한 `t(T)` | 50–400걸음 오차 3.87, 1.95, 0.98, 0.49 K(차수 0.99, 0.99, 1.00), 낙차의 9.8e-4, Richardson 4.4e-6, 균형 <= 2.2e-14 | 2e-3, >= 0.9, 2e-4, 1e-10 |
| 과도 3D 정육면체, 사라지는 주변 온도(1e-12 K), 20 s | A/V = 6/side인 닫힌 꼴 | 1차, Richardson 2e-4 안 | >= 0.9, 2e-4 |
| 과도 3D 상자 슬래브 대 2D 슬래브(같은 nx, 2000 s에 40걸음, x0 600 K, x1 복사+대류) | 2D 과도 복사 풀이 | 표면 온도 이력 차가 낙차의 7.7e-4, 1.8e-4, 3.7e-5, 1.0e-5(nx = 8–64, 차수 2.07, 2.29, 1.84), 1e7 s 뒤 상태가 정상 3D 복사 풀이와 5.7e-16, Newton 차수 2.03 | <= 2e-3, >= 1.8, 1e-8, >= 1.8 |
| 주변 온도(t), 집중 1 cm 정사각형(2D)·정육면체(3D), k = 1e6 W/(m K)(Biot <= 2.2e-7), 제조해 T = 600 + 150 sin(2 pi t / 600 s) K 한 주기 | 이력 자체, `Ta = (T^4 + rho c (V/A) T' / (eps sigma))^(1/4)`로 구동(Ta^4 최소 2D 4.05e10, 3D 4.08e10 K^4, Ta 449–750 K) | 100–800걸음 최대 오차 0.645, 0.324, 0.162, 0.081 K(2D), 0.435, 0.218, 0.109, 0.055 K(3D), 차수 0.99–1.00, 가장 고운 걸음 진폭의 2.7e-4(2D)·1.8e-4(3D), 이력 Richardson 8.6e-7·5.6e-7 | >= 0.9, 2e-3, 2e-4 |
| 격자 시각에서 300 K → 500 K 계단 주변 온도(2D·3D, 고정 변, 대류) | 계단에서 끊고 그 상태로 다시 시작한 두 실행의 이어 붙임 | 최대 온도의 1.6e-16(두 쪽 모두 걸음당 Newton 4–5회) | 1e-8(Newton 수용 기준) |
| 열 사이클 400 + 100 sin(2 pi t / 2000 s) K, 3D 상자 슬래브 대 2D 슬래브(4000 s에 80걸음) | 2D 과도 복사 풀이 | 표면 이력 차가 진폭의 6.2e-4, 1.5e-4, 3.1e-5, 8.5e-6(nx = 8–64, 차수 2.07, 2.27, 1.85), Newton 차수 1.81–2.51, 균형 <= 2.5e-13 | >= 1.8, 2e-3, >= 1.8, 1e-10 |
| 밀폐 E1: 정8·32·128각형 공동, 마주 보는 판·수직판 | 닫힘, 상호성, 닫힌 꼴 sqrt(1+(h/w)^2) - h/w와 (1 + h/w - sqrt(1+(h/w)^2))/2 | 행 합·상호성 <= 1e-12, 판 <= 1e-13 | 1e-12, 1e-13 |
| 밀폐 E2: 끝점을 공유하지 않는 모든 쌍(24각형 공동, 마주 보는 두 블록) | 점→선분 시야 인자 (sin b - sin a)/2를 조각 위 적응 구적으로 적분 | <= 1e-10 | 1e-10 |
| 밀폐 E3a: 300 K 주변에 열린 흑체 등온판, w/g = 2, 4, 8, 16, 판당 8–64 조각 | 정확한 F12의 3절점 망(흑체에서 정확) | <= 1.6e-16 | 1e-12 |
| 밀폐 E3b: 회색판(방사율 0.6, 0.8), 같은 배치 | radiosity 적분방정식의 256점 Gauss–Legendre Nystrom 해에서 판 1 순 열량(128 대 256점 차 1.2e-14 이내; 커널 g^2/(2 r^3)이 g > 0이라 판 끝까지 매끄러워 조각 상수 radiosity가 2차로 수렴할 것으로 예상) | w/g = 2: 6.6e-5 → 1.0e-6(차수 1.99, 2.00, 2.00, Richardson 4.2e-10), 4: 2.3e-4 → 3.6e-6(1.99, 2.00, 2.00, 2.4e-9), 8: 5.0e-4 → 8.4e-6(1.92, 1.99, 2.00, 1.7e-8), **16: 7.5e-4 → 1.7e-5, 차수 1.52, 1.93, 1.99 — 차수 기준 미달**(가장 고운 오차·Richardson 1.4e-7은 통과). 결과 뒤(보고만, 판정 불변): w/g = 16에서 조각 16–128이면 차수 1.93, 2.00, 2.00(Richardson 8.6e-9). 보고만: 판 1 폭당 순 열량 / 무한판 값 1.109, 1.068, 1.037, 1.020 | 2e-3, >= 1.8, 2e-4 |
| 밀폐 E4(등록: 회색·유한 k 거의 등온 블록 대 3절점 망 1e-10) | — | 등록대로는 성립 불가(회색 radiosity는 판을 따라 균일하지 않고 유한 k 면은 등온이 아님). 이산 정확성은 E3a가 대신함(결과 뒤 정정) | — |
| 밀폐 E5: 고리 안 32각형 닫힌 공동, 바깥 변 300 K, 불균일 열원 | 보존과 균형 | 순 교환 합 <= 크기의 1e-12, 열 균형 <= 1e-10, Newton 차수 >= 1.8, 방사율 0 비트 동일 | 1e-12, 1e-10, >= 1.8 |
| 사라지는 주변 온도(1e-12 K)로 1000 K에서 20 s 집중 냉각 | `T = T0 (1 + 3 eps sigma (A/V) T0^3 t/(rho c))^(-1/3)` = 422.6 K | 100–400걸음 오차 2.22, 1.11, 0.56 K(차수 0.99, 1.00), Richardson 강하의 5.8e-6 | >= 0.9, 2e-4 |

모든 풀이는 성분 열 균형(generated + reaction − G − C − R, 과도는 저장 열 제외)을 절댓값
합의 1e-10 안에서 통과하고, Newton은 2차로 수렴합니다. 관측 차수
`log(e_k+1/e_k)/log(e_k/e_k-1)`는 슬래브에서 1.99와 2.00, 대류·고정 변·공간 변화 방사율이
있는 과도 풀이의 걸음들에서 1.99–2.03입니다(잔차가 반올림 하한의 100배 위에 있는 동안만 셉니다).
집중 냉각 걸음은 두세 번 반복 만에 하한에 닿아 차수를 관측하기에 너무 짧습니다. 방사율 0은
복사 없는 풀이(평면·축대칭 정상, 과도)를 비트까지 재현하고, 위의 거부는 각각 시험합니다.

[`test_crosscheck_skfem_thermal_radiation.py`](../../reference-comparisons.md)는 같은
메시에서 scikit-fem의 P1 형식과 자체 Newton 반복으로 제조해 사례를 풉니다. 온도는 2.1e-15,
복사 열량은 8.2e-15까지 일치합니다(기준 1e-9).
[`test_crosscheck_skfem_thermal_radiation3d.py`](../../reference-comparisons.md)는 고정 면,
x1의 복사+대류, y1의 복사, z0의 유속이 있는 상자를 scikit-fem 사면체 P1 형식과 자체 Newton
반복으로 풉니다. 온도는 1.5e-15, 복사 열량은 5.5e-15까지 일치합니다(기준 1e-9). 이 사례들의
3D 열 균형은 최대 1.4e-13입니다.
[`test_crosscheck_skfem_thermal_radiation3d_transient.py`](../../reference-comparisons.md)는 같은
상자를 700 K에서 후진 Euler 5걸음으로 scikit-fem의 질량과 자체 Newton 반복으로 풉니다. 온도
이력은 6.4e-16, 복사 열량은 2.1e-15까지 일치합니다(기준 1e-9).
[`test_crosscheck_skfem_thermal_radiation_ambient_time.py`](../../reference-comparisons.md)는 복사 변·면 하나에
사인 주변 온도를 준 직사각형과 상자로 반복합니다. 온도·복사 열량 이력이 2D 1.5e-15·3.9e-15, 3D 6.4e-16·
2.0e-15까지 일치합니다(기준 1e-9).
[`test_crosscheck_skfem_thermal_enclosure_radiation.py`](../../reference-comparisons.md)는 열린 간극을 두고
복사를 주고받는 두 블록을 scikit-fem의 전도와 적응 구적 시야 인자(자체 radiosity·Newton)로 풉니다.
절점 온도가 1.3e-15까지 일치합니다(기준 1e-8, 결과 전 확정).

자연 대류. 결과 전에 등록했습니다(`tests/galerkin/test_thermal_natural_convection3d.py`). z 방향 1 cm 판이고
옆면은 단열입니다. k = 2 W/(m K), h0 = 5 W/(m² K^(5/4)), n = 1/4입니다. 닫힌 해는 1D 면 균형의 근입니다(brentq).

| 사례 | 기준 | 측정 | 문턱 |
| --- | --- | --- | --- |
| N1: z0 350 K, z1에서 300 K로 자연 대류 | k (T0 − Ts)/L = h0 (Ts − Ta)^(5/4)의 근 | 절점 최대 오차 T0 − Ta의 1.1e-15, 나가는 열률 상대 1e-15, Newton 3회, 차수 2.58 | 1e-10, 반복 <= 10, 차수 >= 1.8 |
| N2: N1에 같은 면 복사(방사율 0.8) | εσ(Ts⁴ − Ta⁴)를 더한 근 | 1e-10 안, Newton 4회, 차수 2.58 | 같음 |
| N3: N1에 원천 1e6 W/m³ | 면 근을 쓴 포물선 | n × n × n 셀(n = 4–32; 균일 세분은 결과 뒤 판단, 아래)에서 상승 대비 L2 오차 6.17e-3, 1.59e-3, 4.02e-4, 1.01e-4, 차수 1.96, 1.99, 2.00, 3회, 차수 >= 2.0 | >= 1.8, 가장 고운 것 2e-3 |
| N4: 두 면 자연 대류(300 K, 320 K), 고정 온도 없음, 같은 원천 | 두 면 균형의 근 | 2.07e-2, 5.46e-3, 1.39e-3, 3.49e-4, 차수 1.92, 1.98, 1.99, 6회 | >= 1.8, 가장 고운 것 2e-3, 반복 <= 20 |
| N5: z0가 Ta + 0.01 K | N1의 근 | 0.01 K의 1e-10 안, 5회(차수 2.05는 기록만: q가 T = Ta에서 C²가 아님) | 1e-10, 반복 <= 20 |

N3·N4는 "box_mesh n = 4, 8, 16, 32"로 등록했습니다. 결과 전에 쓴 시험은 이를 2 × 2 × n 셀(z로만 세분)로
읽었고, 그 메시에서 L2 차수는 1.006, 1.002, 1.001(N3)과 1.011, 1.004, 1.001(N4)이었습니다. 원인은 고정된 평면 방향
요소 크기입니다. 같은 메시에서 자연 대류 대신 정확한 열유속을 줘도 1.005, 1.002이고, 두 면을 고정하면 정확합니다.
**등록을 표처럼 균일 세분(`box_mesh` n, n, n)으로 읽은 것은 결과를 본 뒤의 판단입니다.** 문턱 1.8과 2e-3은
그대로입니다.
[`test_crosscheck_skfem_natural_convection3d.py`](../../reference-comparisons.md)는 한 면 고정, x1 자연 대류·대류,
y1 자연 대류, z0 유속인 상자를 scikit-fem의 P1 형식(면 규칙 차수 6)과 자체 Newton 반복으로 풉니다. 온도는
9.8e-12, 자연 대류 열률은 4.2e-10까지 맞습니다(문턱 1e-9). 다항식이 아닌 피적분 함수에서 두 면 규칙이 다릅니다.

2D 자연 대류. 결과 전에 등록했습니다(`tests/galerkin/test_thermal_natural_convection.py`). k = 2 W/(m K),
h0 = 5 W/(m² K^(5/4)), n = 1/4입니다. 수렴 사례는 모두 두 방향을 같은 비율로 세분하고(rectangle_mesh n × n, n = 4–32),
L2 오차는 w = 1 또는 2πr로 sqrt(∫e²w/∫w)를 상승으로 나눈 값입니다. 둘 다 결과 전에 정했습니다.

| 사례 | 기준 | 측정 | 문턱 |
| --- | --- | --- | --- |
| M1: 평면 1 cm 판, 350 K / 300 K로 자연 대류 | k (T0 − Ts)/L = h0 (Ts − Ta)^(5/4)의 근 | 절점 T0 − Ta의 1.1e-15, 열률은 반올림까지 정확, 3회, 차수 2.55 | 1e-10, <= 10, >= 1.8 |
| M2: M1에 같은 변 복사(0.8) | εσ(Ts⁴ − Ta⁴)를 더한 근 | 절점 1.1e-15, 4회, 차수 2.54 | 같음 |
| M3: 축대칭 속 찬 원기둥, 1e6 W/m³, 옆면 자연 대류만 | Q R/2 = h0 (Ts − Ta)^(5/4)를 쓴 Ts + Q (R² − r²)/(4k) | 상승 대비 L2 2.15e-3(n = 8), 5.36e-4, 1.34e-4, 차수 2.00, 2.00, 2.00, 6회 | >= 1.8, 가장 고운 것 2e-3, <= 20 |
| M4: 축대칭 빈 원기둥, 안 400 K, 바깥 자연 대류 | 면 근을 쓴 로그 장 | 9.45e-4(n = 8), 2.39e-4, 5.99e-5, 차수 1.94, 1.98, 2.00, 3회 | >= 1.8, 2e-3, <= 10 |
| M5: 평면 제조해, 오른쪽 변 자연 대류와 보정 열유속 | 그 장 | 4.68e-4(n = 8), 1.21e-4, 3.05e-5, 차수 1.81, 1.95, 1.99, 3회 | >= 1.8, 2e-3, <= 20 |
| M6: M1을 Ta + 0.01 K에서 | M1의 근 | 절점 0.01 K의 5.7e-12, 5회(차수는 기록만) | 1e-10, <= 20 |

열 균형은 7.6e-14 이하입니다. [`test_crosscheck_skfem_natural_convection.py`](../../reference-comparisons.md)는 한 변
고정, 오른쪽 자연 대류·대류, 위 자연 대류, 아래 유속인 정사각형을 scikit-fem의 P1 형식(facet intorder 7, 같은 4점
Gauss)과 자체 Newton 반복으로 풉니다. 온도는 2.0e-15, 자연 대류 열률은 4.7e-15까지 맞습니다(문턱 1e-9).
