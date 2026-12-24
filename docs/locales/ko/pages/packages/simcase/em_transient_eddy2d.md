# 2D 과도 와전류(`em.transient_eddy2d`)

[English](../../../../../packages/simcase/em_transient_eddy2d.md) | **한국어**

[문서 홈](../../index.md)

`em.transient_eddy2d`는 버전 1 구성 요소 하나의 재료 영역에서 선형 와전류를 정지 상태부터 시간 영역으로 풉니다:
`2d`(깊이 1 m당 평면 퍼텐셜 A_z) 또는 `axisymmetric`((r, z)의 원주 퍼텐셜 A_phi, 한 바퀴 전체). 연구의 균일한
시각에서 P1 삼각형으로 [`galerkin.transient_eddy_current`](../galerkin/transient_eddy_current.md)
(`solve_transient_eddy_current`, `solve_transient_axisymmetric_eddy_current`)를 BDF2(기본)나 후진 Euler로
부릅니다. 메시는 열 문서의 영역 메시입니다. Studio의
[과도 자기](workspace.md#과도-자기2d) 페이지가 이 종류를 열고 값을 고쳐 실행합니다.

```python
from simcase import Document, run

bars = run(Document.load("examples/simcase/transient_eddy_busbar_pair.json"))
bars.time                         # (K + 1,) s; 0번은 정지 상태
bars.current                      # (K + 1, 도체) A
bars.joule_power                  # (K + 1,) W/m, 평면 구성 요소
coil = run(Document.load("examples/simcase/transient_eddy_coil_over_plate.json"))
coil.drive                        # (K + 1, 코일) V, 코일마다 단자 전압
```

[`transient_eddy_busbar_pair.json`](../../../../../../examples/simcase/transient_eddy_busbar_pair.json)은 40 mm 자속 벽
상자 속 4 × 4 mm 구리 막대 둘에 2 kHz ±1 A(위상 ±90°의 사인)를 흘리며, 두 주기를 100단계로 풉니다.
[`transient_eddy_coil_over_plate.json`](../../../../../../examples/simcase/transient_eddy_coil_over_plate.json)은 구리판
위의 20턴 코일(축대칭)에 1 kHz 1 A를 흘립니다.

3D는 [3D 과도 와전류(`em.transient_eddy3d`)](em_transient_eddy3d.md).

## 키

| 키 | 뜻 |
|---|---|
| `physics.<n>.conductors` | 평면만: `{이름: {"region": r, "current": I}}` 또는 `"electric_field": E`(V/m), 알짜 전류나 길이 방향 전기장으로 구동하는 고체 도체 |
| `physics.<n>.coils` | 축대칭만: `{이름: {"region": r, "turn_count": N, "current": I}}` 또는 `"electric_potential": V`와 `"resistance": R`(그때 필수), 권선 코일 |
| `physics.<n>.prescribed_magnetic_vector_potential` | `{경계: Wb/m}`, 자속 벽; 평면 구성 요소에서 필수(귀환 경로), 축대칭에서는 선택(축에서 A_phi = 0) |
| `physics.<n>.time_integration` | `"bdf2"`(기본) 또는 `"backward_euler"` |
| `physics.<n>.accept` | `{"W-CURRENT-STEP": "까닭"}`: 그 경고를 받아들임. 그러면 `simcase run --strict`가 통과합니다 |
| `study` | `{"type": "transient", "time": {"unit": "s", "values": [...]}}`, 균일 간격, 최대 20,001개 시각 |

구동은 상수(첫 단계부터 작용), `{"waveform": "sine", "amplitude", "frequency", "phase"}`(진폭 · sin(2πft + 위상),
위상은 deg나 rad), `{"waveform": "table", "time": [...], "values": [...]}`(구간 선형, 첫 시각 전에는 첫 값, 마지막
시각 뒤에는 마지막 값을 유지)입니다. 구동이 없는 도체나 코일은 0 A를 흘립니다. 재료는 `electrical_conductivity`(기본
0 S/m)와 실수 `relative_permeability`(기본 1)를 주고, 코일의 재료는 전도도가 없습니다. `frequency`,
`magnetic_material`, `element_order`, `initial_magnetic_vector_potential`은 이름으로 거부합니다. 엔진 자신의
거부(균일하지 않은 시간 격자)는 메싱 뒤에 물리 항목에서 `E-CONTRACT`로, 엔진의 말로 나옵니다.

## 결과

`fields.npz`에는 메시, `time`, `magnetic_vector_potential` (K + 1, N), 삼각형과 시각마다 `magnetic_flux_density`와
`current_density`, 도체나 코일과 시각마다 `current`와 `electric_field`(평면) 또는 `electric_potential`(축대칭),
시각마다 줄 손실과 자기 에너지(평면에서는 깊이 1 m당)가 있습니다. `summary.json`은 도체나 코일마다 마지막 시각의
전류와 구동 값, 그 최대 크기, 마지막 시각의 손실과 에너지, 최대 손실을 줍니다.

**`W-CURRENT-STEP`.** 모든 실행은 정지 상태에서 시작합니다. 첫 시각에 0이 아닌 전류(상수, 위상이 있는 사인, 0에서 시작하지 않는 표)는 첫 시간 단계 안에
켜지고, 그 단계의 전기장이나 전위는 약 L i/dt입니다. **그래서 요약의 최대 전기장, 최대 전위, 최대 줄열이 시간 간격에 달립니다.** 두 예제는 정상 상태에 빨리
이르려고 사인의 꼭대기에서 시작하는데, 시간 간격을 절반으로 줄이면 최대 전기장과 전위가 1.9배와 2.0배가 됩니다. 구동을 0에서 시작하거나 마지막 주기의 값을
읽으십시오. 경고는 구동의 `current` 자리에 붙습니다. 시작값이 뒤의 한 단계 최대 변화의 10분의 1보다 작으면 말하지 않습니다.
뒤에서 뛰는 표나 펄스도 그 단계에서 똑같은 일을 하므로 경고합니다. 시간 간격을 절반으로 줄이면 전류가 1.1배 넘게 빨리 바뀌거나, 64분의 1 단계 안에서 이미 한 단계
최대 변화의 10분의 1이 바뀔 때입니다. **꺾이기만 하는 표는 말하지 않습니다.** 그때도 주기당 20~400단계에서 최댓값이 16 %까지 틀릴 수 있으니 시간 간격을 절반으로 줄여
다시 푸십시오([규칙의 판정](#검증)).

## 검증

`tests/simcase/test_em_transient_eddy2d.py`에 구현 전에 등록한 검사(2026-12-21)가 있습니다. (e1)은 막대 예제를 열
주기, 주기당 200단계로; (e2)는 코일 예제를 같게; (e3)은 공기 중 (e2)의 코일에 0.1 Ω을 거친 1 V 계단; (e4)는 (e1)에
상수 ±1 A를 20 ms까지 유지한 것입니다. Linux에서 2026-12-21에 측정:

| 검사 | 경우 | 기준 | 측정 |
|---|---|---|---|
| E1 | `simcase.run`과 같은 메시에서 시험의 호출 가능 구동으로 부른 galerkin 풀이, (e1)–(e4) | 모든 배열의 SHA-256 같음 | 넷 모두 같음 |
| E2 | (e2) 마지막 주기의 첫 푸리에 계수를 1 kHz `em.eddy_current_axisymmetric`과 | 코일 전압 진폭을 \|Z\| · 1 A와, 평균 손실을 ½ Re Z · (1 A)²와, 각각 ≤ 2e-3 | 3.14e-4; 1.70e-4(\|Z\| 0.0566368 Ω, Re Z 0.0049933 Ω) |
| E3 | (e4)의 20 ms를 같은 메시, 같은 전류의 `em.magnetostatics2d`와 | A에서 rel ≤ 1e-6 | 6.27e-15 |
| E4 | (e3)을 (V/R)(1 − e^(−Rt/L))과, L = 2W/I²는 `em.magnetostatics2d`에서, τ_L/200 단계로 1, 2, 5 τ_L | V/R의 1e-4 이하 | 3.84e-6, 2.82e-7, 1.55e-7(L = 1.18397e-5 H) |
| E5 | 사인과 표 구동을 모든 시각에서 시험 자신의 식과; 표는 마지막 값을 유지 | 비트까지 같음 | 같음 |
| E6 | 거부: 균일하지 않은 시각, 자속 벽 없음(평면), 구동 둘, 저항 없는 전압 코일, 전도성 코일 재료, 모르는 파형, 단일 연구, 평면 구성 요소의 코일 | 코드와 경로 | 여덟 모두 |

등록은 연구 시각의 둘째 형식 `{"start", "stop", "steps"}`도 적었습니다: 등록, 미충족. 모든 과도 종류가 같이 쓰는
연구 스키마가 태그 붙은 시각 배열만 받으므로 구현하지 않았고, 문서는 시각을 나열합니다(예제는 모두 적어 둡니다).

`W-CURRENT-STEP`은 표본을 돌리기 전에 기준 둘을 등록했습니다(2026-12-24). 참값: 시간 간격을 절반으로 줄일 때 최대 장이나 전위, 최대 줄열이 5 %보다 많이 바뀌면
틀린 문서, 둘 다 1 %보다 적게 바뀌면 맞는 문서입니다.

- 첫 규칙(시작값이 뒤의 한 단계 최대 변화 이상이면 경고), 무작위 문서 80개: 등록, 미충족. 틀린 79개 가운데 7개에서 말하지 않았습니다.
- 바꾼 규칙(그 변화의 10분의 1 이상), 새 문서 80개: 틀린 45개를 모두 말합니다. 그러나 맞는 문서의 5 % 이하만 경고한다는 기준은
  등록, 미충족입니다: 32개 가운데 4개가 경고합니다. 그 시작값은 최대 변화의 0.12, 0.13, 0.14, 1.25배입니다. 0이 아닌 모든 시작에서 경고했다면 32개 가운데 14개였습니다.
- 검토자가 따로 만든 사인과 표 80개에서는 둘 다 더 많았습니다. 맞는 23개 가운데 6개가 경고하고(다섯이 표), 틀린 45개 가운데 5개에서 말하지 않습니다. 놓친 것은
  16~46단계의 풀이이고 최대 8.9 % 틀립니다.
- 뒤에서 뛰는 전류의 규칙, 0에서 시작하는 새 표 80개: 등록, 두 기준 모두 미충족. 뛰는 표와 펄스 32개는 모두 경고합니다(최대 100 % 틀림). 틀린 63개 가운데 15개에서
  말하지 않는데, 14개가 비탈과 꺾인 표이고 5~16 % 틀립니다. 맞는 10개 가운데 2개가 경고합니다. 이 규칙이 없으면 63개 모두 말하지 않습니다.

## 한계

- 축대칭 구성 요소에서 `W-AXISYMMETRIC-FLUX`는 메시가 투자율이 큰 재료 옆에서 자속을 잃는다는 뜻입니다. 전압과 에너지가 대략 경고가 말하는 몫만큼
  작습니다([까닭과 크기](../galerkin/magnetostatics.md#투자율이-큰-재료-옆의-자속)).
- 선형 재료만(B-H 곡선 없음), P1 삼각형, 정지 상태에서 시작, 균일한 시간 간격.
- Studio는 모양이 아니라 값을 고칩니다. 장은 보존 시각에서만 남깁니다(시계열은 모든 시각).
