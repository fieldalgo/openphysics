# Paris 법칙으로 구하는 피로 균열 진전 수명

[English](../../../../../packages/galerkin/crack_growth.md)

`galerkin.crack_growth.crack_growth_life`는 균열 길이 몇 개에서의 응력 확대 계수 표와 하중 이력을 받아, 이력을 몇 번 되풀이하면 균열이 첫 길이에서 마지막 길이까지 자라는지 구한다. 후처리일 뿐이라 아무것도 풀지 않고 메시도 바꾸지 않는다. 표는 핸드북에서 가져오거나, 균열 길이마다 [`fracture3d`](fracture3d.md)나 [`fracture`](fracture2d.md)로 한 번씩 풀어 만든다.

```python
from galerkin.crack_growth import crack_growth_life

life = crack_growth_life(
    crack_length=[1e-3, 2e-3, 4e-3, 8e-3],                        # m
    stress_intensity_factor=[6.3e6, 9.1e6, 13.6e6, 21.8e6],       # Pa m^(1/2), at a load factor of 1
    load_factor=[0.1, 1.0, 0.4, 0.8],                             # one pass of the history
    reference_growth_rate=6.9e-12, reference_stress_intensity_range=1e6, paris_exponent=3.0,
    threshold_stress_intensity_range=2e6, fracture_toughness=60e6)
life.status, life.repeats_to_end                                  # "final_length", passes of the history
life.crack_length_after(load_repeats=1e4)                         # m
```

위 재료 상수는 설명용이다. 실제 재료에는 측정값을 쓴다.

## 법칙과 단위

    da/dN = v (ΔK / ΔK_ref)^m

- `reference_growth_rate` v는 `reference_stress_intensity_range` ΔK_ref(Pa·m^(1/2))에서 **한 주기에 자라는 길이(m)**다. 이렇게 하면 m에 따라 단위가 바뀌는 계수를 쓰지 않아도 된다.
- **공개된 계수 C에서 바꾸기**(da/dN = C ΔK^m): C가 쓰는 단위의 ΔK_ref로 v = C ΔK_ref^m이다. C가 m/주기와 MPa·m^(1/2) 기준이면 v = C, ΔK_ref = 1e6이다. mm/주기와 MPa·m^(1/2) 기준이면 v = 1e-3 C, ΔK_ref = 1e6이다.
- `load_factor`는 K 표를 계산한 하중에 곱하는 배수다.
- **모든 K는 Pa·m^(1/2)다.** 논문은 대개 MPa·m^(1/2)를 쓴다. 그 6.3은 여기서 6.3e6이다.

### 값이 다른 단위로 보일 때

K 표를 MPa·m^(1/2)로 적으면 문턱에 못 미쳐 `"arrested"`와 끝없는 수명이 나온다. 그래서 다음 가운데 하나면 `CrackGrowthScaleWarning`이 그 값들을 대고 단위를 묻는다. 결과는 바꾸지 않는다.

- 가장 큰 ΔK와 `threshold_stress_intensity_range`, 또는 가장 큰 K와 `fracture_toughness`가 1000배 넘게 다르다.
- 가장 큰 ΔK가 `reference_stress_intensity_range`의 1000분의 1보다 작다. 반대쪽은 보지 않는다. Pa·m^(1/2) 기준으로 공개된 C에는 ΔK_ref = 1이 맞기 때문이다.
- 한 주기의 진전이 표의 모든 길이에서 균열 길이의 1e-16배보다 작거나, 아직 파괴되지 않은 표의 어느 길이에서든 균열 길이의 10분의 1보다 크다. 이때는 `crack_length`와 `reference_growth_rate`의 단위도 묻는다.

여기서 K는 표에 하중을 곱한 값이다. 그래서 1 Pa당 K 표에 `load_factor`를 Pa로 준 경우도 맞게 본다. 경계값은 그럴듯한 범위로 고른 것이고 문헌의 값이 아니다. **경고가 없다고 단위가 맞다는 뜻은 아니다.** 1000배 이하의 차이는 알아채지 못한다. 모든 값에 똑같이 든 실수도 알아채지 못하는데, 이때는 v만 맞으면 결과도 맞다. 실제 하중이 균열을 키우기에 천 배 모자란 경우에도 경고한다.

**길이나 `reference_growth_rate`를 mm로 적으면 거의 알아채지 못하고 수명이 1000배 틀린다.** `crack_length`가 mm면 1000배 길게, 진전 속도가 mm/주기면 1000배 짧게 나온다. 이 둘은 직접 확인한다.

문턱이나 파괴 인성 없이 계산하려면 그 인자를 비워 둔다. 대신 아주 작은 문턱이나 아주 큰 인성을 주면 경고가 나온다.

## 주기

한 번 되풀이할 때의 주기는 [`rainflow_count`](fatigue.md#주기-세기)로 센다. `periodic=True`(기본값)는 되풀이되는 이력이고, `periodic=False`는 한 번만 세며 반 주기가 생긴다. 하중 배수 P_min과 P_max 사이의 주기는 다음과 같이 다룬다.

- 0보다 작은 부분은 뺀다: ΔK = K (P_max − max(P_min, 0)). 균열을 열지 않는 주기는 아무 일도 하지 않는다.
- ΔK가 `threshold_stress_intensity_range` 이하인 주기는 아무 일도 하지 않는다.
- `walker_exponent` γ를 주면 법칙의 ΔK를 ΔK / (1 − R)^(1−γ)로 바꾼다. R = max(P_min, 0) / P_max다. 문턱은 ΔK 자체와 비교한다.
- 한 번의 진전은 주기들의 합이고, 모두 같은 균열 길이에서 계산한다. 주기의 순서는 영향이 없다.

표의 길이 사이에서 log K는 log a의 1차식이다. 그래서 구간마다 되풀이 횟수가 닫힌 꼴이고, 시간 적분을 하지 않는다. K ∝ √a인 표는 정확히 적분된다.

## 진전이 끝나는 방식

`status`는 세 단어 가운데 하나다. 숫자보다 먼저 본다.

| `status` | 뜻 | `repeats_to_end` |
|---|---|---|
| `"final_length"` | 표의 마지막 길이에 닿았다 | 그때까지의 횟수 |
| `"fracture"` | `final_crack_length`에서 가장 큰 K가 `fracture_toughness`에 닿았다 | 그때까지의 횟수, 처음부터면 0 |
| `"arrested"` | `final_crack_length`에서 모든 주기가 문턱 이하다 | inf |

`crack_length`와 `repeats`가 경로다. `crack_length_after(load_repeats=n)`은 n번 뒤의 길이를 주고, 끝을 넘는 n은 거부한다.

## 한계

- JSON 문서로는 상자 안의 폭 전체, 원형, 표면 균열이 된다: [`results.crack_growth`](../simcase/crack_life.md).
- 균열 길이는 하나다. 깊이와 표면 길이가 다른 속도로 자라는 표면 균열에는 둘이 필요한데, 제공하지 않는다.
- 메시 갱신, 진전 방향, 혼합 모드 조합은 없다. 표에 넣을 K는 사용자가 고른다. [3D 균열 앞면](fracture3d.md)에서는 `vertex_`가 아닌 평균 필드를 쓰고, 최대 K는 `np.nanmax`로 구한다. 자유면 끝점은 nan이다. K ≤ 0이 있는 표는 균열이 닫힌 것이므로 거부한다.
- 과하중 지연, 0 하중에서 자르는 것 이상의 균열 닫힘 모형, 짧은 균열과 환경의 영향은 없다.
- 수명은 표만큼만 정확하다. K의 x % 오차는 수명에서 약 m x %가 된다.
- physmat에는 균열 진전 데이터가 없다.

## 검증

`tests/galerkin/test_crack_growth.py`. 기준은 결과를 보기 전인 2026-12-23에 등록했다.

- **닫힌 꼴** K = Y σ √(πa), m = 2(로그), 2.5, 3, 4, 길이 1e-9–1e3 m: 1e-12 안.
- **독립 적분.** a의 거듭제곱이 아닌 K 표와, 손으로 센 서로 다른 주기 다섯 개가 있는 10점 이력이다. 문턱, Walker 보정, 파괴가 있는 경우와 없는 경우 모두 상대 허용 오차 1e-12의 `scipy.integrate.solve_ivp`와 1e-8 안에서 맞는다.
- **표 세분화.** 매끄러운 K(a)에서 관측 차수 1.8 이상.
- **푼 K 값에서.** 한 물체 안 원형 균열의 반지름 네 개를 h = 0.1, P2 사면체로 풀었다. m = 3에서 수명이 닫힌 꼴과 1.9 % 안에서 맞는다(등록 6.1 %, K에 허용한 2 %의 세 배).
- 진전이 끝나는 세 방식과 거부 항목.
- **단위 경고.** 만들기 전인 2026-12-23에 등록했다. 무작위로 만든 옳은 입력 20,000개에서 두 번 나왔고, 한 주기에 균열 길이의 10 %와 11 %가 자라는 경우였다(등록: 0번. K 0.5–100 MPa·m^(1/2), m 2–4, 길이 1e-5 m부터, ΔK_ref는 1 Pa·m^(1/2), 1 MPa·m^(1/2) 또는 파괴 인성). 값 하나를 다른 단위로 적었을 때 경고한 비율은 다음과 같다.

| 실수 | 경고 | 등록 |
|---|---|---|
| K 표가 MPa·m^(1/2), 문턱이나 파괴 인성이 있거나 ΔK_ref = 1e6 | 100 % | 100 % |
| 문턱이나 파괴 인성이 MPa·m^(1/2) | 100 % | 100 % |
| 1e6 대신 ΔK_ref = 1 | **77.0 %** | 99 % |
| K 표가 ksi·in^(1/2), 상수는 첫 줄과 같음 | 100 % | 없음 |
| K 표가 N/mm^(3/2), 상수는 첫 줄과 같음 | 98.6 % | 없음 |

등록·미충족: 1e6 대신 ΔK_ref = 1, 그리고 옳은 입력에서 경고 0번. 이 표본에서 경고가 없는 경우는 균열이 처음부터 자라지 않아 ΔK_ref를 쓰지 않으므로 답이 맞다. 자라는 균열만 세면 6741개 모두에서 경고했는데, 이렇게 세기로 한 것은 결과를 본 뒤다.

**어디서나 그런 것은 아니다.** 이 표본 밖의 길고 K가 낮은 균열에서 ΔK_ref = 1이 5.0e12번 대신 1.46번을 경고 없이 낸다는 것을 독립 검토가 찾았다. 그래서 한 주기 진전의 경계를 «첫 길이에서 균열 길이만큼»에서 «어느 길이에서든 10분의 1»로 낮췄다. 더 넓은 입력 40,000개(ΔK 0.1 MPa·m^(1/2)부터, 길이 1e-5–10 m)에서는 ΔK_ref = 1이 아직 53개에서 경고 없이 틀린 수명을 낸다. 가장 짧은 것은 1.3e13번 대신 11번이다. 이 입력에서 mm로 적은 길이는 6 %, mm/주기로 적은 진전 속도는 3 %만 알아챈다. 옳은 입력의 1 %에서도 경고가 나온다.

일부러 넣은 다음 결함은 각각 시험 하나 이상을 실패시킨다. 범위 대신 진폭 사용, 음의 K_min을 자르지 않음, 반 주기를 온 주기로 셈.

등록 뒤에 바꾼 것: 등록한 (m/주기)/(Pa·m^(1/2))^m 단위의 계수 C를 v와 ΔK_ref로 바꾸었다. m에 따라 바뀌는 단위는 물리량으로 등록할 수 없기 때문이다. 법칙은 같다.
