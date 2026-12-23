# refsol.moisture — 층상 재료의 닫힌 Fick 수분 해

[English](../../../../../packages/galerkin-refsol/moisture.md) | **한국어**

[galerkin-refsol 개요](overview.md)

수분 풀이를 채점하는 한 층과 두 층의 엄밀한 상대 습도 w = C / C_sat입니다. 엔진을 불러오지 않습니다.

| 함수 | 결과 |
|---|---|
| `two_layer_uptake(points, thickness, diffusion_coefficient, saturated_moisture_concentration, time)` | t = 0에 마른 두 층의 양면을 w = 1로 노출한 해. 합성판의 고유함수 급수 |
| `two_layer_steady(points, ..., relative_humidity=(w0, w1))` | 두 면의 값 사이의 (w, 질량 유량) |
| `one_sided_uptake(points, thickness, diffusion_coefficient, time, strain)` | x = 0에서 노출하고 반대면을 밀폐한 층의 (w, 자유 판의 곡률) |

`two_layer_uptake`는 두 층의 확산 시간 L/√D가 정수비(예: 4 : 1)이면 거부합니다. 이때 급수의 보통 꼴에서 모드 하나가
사라져 합이 틀립니다(한 경우 0.05).

**검사**(`tests/refsol/test_moisture_reference.py`): 두 층 급수와 시간에 대해 엄밀한 별도의 유한체적 해의 비교(3e-6),
유량의 연속, 구적과 곡률의 비교입니다.
