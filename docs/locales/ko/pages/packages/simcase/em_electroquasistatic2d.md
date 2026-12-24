# 2D 준정전 문서(`em.transient_electroquasistatic2d`, `em.electroquasistatic2d`)

[English original](../../../../../packages/simcase/em_electroquasistatic2d.md)

버전 1 구성 요소 하나의 재료 영역에서 전도와 분극을 함께 풉니다. 구성 요소는 `2d`(깊이 1 m당, `depth`에 대한 합계
포함) 또는 `axisymmetric`((r, z), 회전 전체 합계)입니다.

| 종류 | 내는 것 |
|---|---|
| `em.transient_electroquasistatic2d` | 전압을 건 뒤 시각마다: 전위, 재료가 만나는 곳에 모이는 전하, 도체마다 나른 전하, 전도 전류, 손실, 저장 에너지 |
| `em.electroquasistatic2d` | 주파수마다: 전류, 손실, 두 도체 사이의 임피던스와 병렬 R·C와 tan δ, 여러 도체의 컨덕턴스·정전용량 행렬 |

풀이는 1차(P1) 삼각형에서 galerkin의 [준정전 해석](../galerkin/electroquasistatic.md)이며
`div(σ grad V + d/dt(ε0 εr grad V)) = 0`입니다. **자기 유도가 없습니다.** 표피 효과, 인덕턴스, 파동 전파가 없습니다. 절연
파괴와 방전도 모형에 없습니다.

```json
{
  "openphysics": "0.3",
  "name": "Charge gathering between two insulation layers after a voltage step",
  "geometry": {"version": 1, "components": {"insulation": {
    "dimension": "2d", "length_unit": "mm", "depth": "100 mm",
    "domain": {"xmin": 0, "xmax": 4, "ymin": 0, "ymax": 2},
    "background": {"material": "oil"},
    "features": [{"name": "board", "type": "rect", "x": 0, "y": 0, "w": 4, "h": 1, "material": "pressboard"}]}}},
  "materials": {
    "oil": {"relative_permittivity": 2.2, "electrical_conductivity": "3e-9 S/m"},
    "pressboard": {"relative_permittivity": 4.4, "electrical_conductivity": "1e-10 S/m"}},
  "physics": {"field": {
    "type": "em.transient_electroquasistatic2d",
    "prescribed_electric_potential": {"bottom": "0 V", "top": "1 kV"}}},
  "mesh": {"element_size": "0.25 mm"},
  "study": {"type": "transient", "time": {"unit": "ms", "values": [0, 1, 2, 4, 6, 8, 10, 15, 20, 30]}}
}
```

`examples/simcase/em_charging_two_layer_insulation.json`은 이 문서를 120 ms까지 27걸음으로 푼 것입니다. 두 층은 18.9 ms로
이완하고, 맞닿은 면에 14.8 nC가 모입니다. `examples/simcase/em_lossy_bead_axisymmetric.json`은 평행판 사이 절연 액체 속에
약하게 전도하는 구슬을 50 Hz~1 MHz에서 풉니다. 다섯 주파수 가운데 tan δ는 1 kHz에서 가장 큽니다.

## 입력

- **형상과 메시**: [`em.electrostatics2d`](em_electrostatics2d.md#입력)와 같고 배경 재료가 필요합니다. 몸체 안의 전극은 빈
  형상(`material: null`)이며, 변을 고른 선택의 이름이나 `outer`로 부릅니다.
- **재료**: 문서 안의 재료 또는 `"physmat:vacuum"`. `electrical_conductivity` ≥ 0, 기본 0 S/m. `relative_permittivity` > 0,
  기본 1. 주파수 종류에서는 복소수여도 되고 허수부 ≥ 0이 손실입니다(`exp(-iωt)`). 시간 종류는 복소수를 거부합니다. 손실은
  전도도로 적으세요.
- **`prescribed_electric_potential`**: `{경계: 전위}`, 하나 이상. 이름 하나가 도체 하나이고, 함께 가진 절점은 먼저 적은
  이름이 가집니다([규칙](em_electrostatics2d.md#공유-절점-prescribed_electric_potential의-순서가-정함)). 이름이 없는 경계로는
  전류가 흐르지 않습니다(`I-DEFAULT-BOUNDARY`). 이어진 몸체마다 도체가 하나는 있어야 합니다.
- **시간 종류**의 전위는 값 하나 또는 [`em.transient_eddy2d`](em_transient_eddy2d.md)의 파형입니다.
  `{"waveform": "sine", "amplitude", "frequency", "phase"}`는 진폭 · **sin**(2πft + 위상)이고, 표는
  `{"waveform": "table", "time", "values"}`입니다. `study`는 `{"type": "transient", "time": ...}`이며 간격은 자유롭고 시각은
  20,001개까지입니다. `time_integration`은 `"sdirk2"`(기본, 2차)나 `"backward_euler"`(1차)입니다. 후진 Euler는 전하를
  뒤집지 않지만 훨씬 짧은 걸음이 필요합니다. 이완 시간만 한 걸음 하나에서 전하가 37 % 남아야 할 때 50 %가 남습니다.
- **주파수 종류**의 전위는 최댓값 하나 또는 `{"amplitude", "phase"}`이고 진폭 · **cos**(2πft + 위상)입니다. `frequency`는
  0 Hz보다 큰 값 하나 또는 태그 배열입니다. `admittance_matrix: {"ground": [이름]}`을 적으면 그 이름들에 대한 나머지 도체의
  행렬도 냅니다.

**시간 종류는 전하가 없는 상태에서 시작하고**, 전압은 첫 시각에 걸립니다. 0번은 전도가 일어나기 전, 걸린 직후의
상태입니다. 전위는 축전기처럼 나뉘고 **떠 있는 금속은 아직 한 전위가 아닙니다.** 첫 걸음부터 한 전위입니다. 전압이 오르는
과정이 중요하면 0 V에서 시작하는 표를 쓰세요.

받지 않으며 이름을 대고 거부하는 것: `free_charge_density`, `initial_electric_potential`, `reference_electric_potential`,
`element_order`, `open_boundary`, 진공이 아닌 라이브러리 재료, 텐서, 온도에 따라 변하는 전도도,
0 Hz(`electric.steady2d`를 쓰세요), 그림. 배열이 2 GiB를 넘을 계산은 메시 뒤에 거부합니다. Studio는 이 문서를 열지 않습니다.

## 결과

요약은 도체·영역·계면마다의 값을, `fields.npz`는 시계열을 담습니다. 평면 구성 요소의 전하, 전류, 전력, 에너지, 어드미턴스는
1 m당이고 이름이 `_per_depth`로 끝납니다(`charge_per_depth`). `depth`가 있으면 요약에 합계가 옆에 붙습니다.

| 배열(시간) | 모양 | 뜻 |
|---|---|---|
| `electric_potential`, `electric_field` | (S, N), (S, M, 2) | 절점의 V, 삼각형의 V/m |
| `free_charge` | (S, N) | 절점마다 모인 전하. 도체의 절점에서는 0 |
| `interface_free_charge` | (S, 계면) | 같은 영역들이 함께 가진 절점의 합. 도체의 절점은 뺌. **면이 둘인 물체에서는 반대 부호의 전하가 상쇄됨** |
| `interface_positive_free_charge`, `interface_negative_free_charge` | (S, 계면) | 전하가 양인 절점의 합과 음인 절점의 합. 면마다의 전하는 여기서 읽음 |
| `charge` | (S, 도체) | 첫 시각 전부터 도체가 나른 전하 |
| `current` | (S, 도체) | 몸체로 들어가는 **전도 전류만** |
| `joule_power`, `region_joule_power`, `stored_energy` | (S,), (S, 영역), (S,) | 손실과 저장 에너지 |
| `minimum_electric_potential`, `maximum_electric_potential` | (S, 영역) | 영역마다. 떠 있는 금속의 전위는 여기서 읽음 |

변위 전류까지 더한 한 걸음의 평균 전류는 `charge`의 차를 걸음 길이로 나눈 값입니다.

| 배열(주파수) | 모양 | 뜻 |
|---|---|---|
| `electric_potential`, `electric_field`, `current_density` | (F, N), (F, M, 2), (F, M, 2) | 복소 최댓값 위상자, `exp(-iωt)`. 전류 밀도는 변위 전류를 포함 |
| `current` | (F, 도체) | 전체 전류, 복소수 |
| `joule_power`, `region_joule_power` | (F,), (F, 영역) | 시간 평균 손실 |
| `admittance` | (F, K, K) | `admittance_matrix`를 적었을 때: Y = G − iωC, 복소수. G와 C는 요약에 있음 |

요약은 영역마다 평균 전위(복소수)와 평균에서 가장 먼 거리도 냅니다. 떠 있는 금속의 전위는 거기서 읽습니다.

전위가 다른 도체가 둘이면 요약에 `two_terminal`이 있습니다. tan δ와 임피던스, 병렬 저항과 정전용량입니다(`depth`가 없는 평면
구성 요소는 1 m당 병렬 컨덕턴스와 정전용량). 메시 배열과 `time` 또는 `frequency`도 저장합니다.

요소의 **가장 큰 전기장**은 요소 안의 평균이라 위의 값들보다 느리게 수렴합니다. 거친 메시의 둥근 전극 옆에서는 어드미턴스가 5 %
안에서 맞아도 최대 45 % 낮았습니다. 날카로운 모서리에서는 극한이 없습니다. 시간 종류에서 **잃은 에너지**는 `joule_power`를
사다리꼴로 더한 값이 아닙니다. 걸음이 적으면 참값의 2.8배까지 나왔습니다. 전위가 일정한 두 시각 사이에서는 도체마다 V × `charge`의
변화를 더하고 `stored_energy`의 변화를 뺀 값입니다.

## 경고

어느 것이든 `--strict`는 3으로 끝납니다. 판단한 뒤에는 물리 항목에 까닭을 적으세요.
`"accept": {"W-CHARGE-REVERSAL": "only the end counts"}`.

- **`W-CHARGE-REVERSAL`**(`study.time`): 걸음이 재료의 이완 시간 ε/σ에 비해 너무 길어, `sdirk2`가 이완하는 전하의 부호를
  뒤집습니다. 메시지가 걸음과 영역을 댑니다. 이완 시간의 2.4배보다 짧은 걸음이나 `"backward_euler"`를 쓰세요.
- **`W-WAVEFORM-SAMPLING`**(`study.time`, 풀기 전): 가장 긴 걸음이 사인의 한 주기에 20걸음을 채우지 못합니다. 두 층 판의 전하는
  20걸음에서 0.06 %, 10걸음에서 0.3 %, 5걸음에서 1.3 % 틀렸습니다.
- **`W-CHARGE-TIME-STEP`**(`study.time`): 걸음이 너무 깁니다. 한 걸음에 전하나 전도 전류가 크게 변하면(최댓값의 `sdirk2` 40 %,
  `backward_euler` 10 % 넘게) 걸음을 모두 반으로 나눠 다시 풉니다. 시간이 두세 배 더 듭니다. 어림한 오차가 최댓값의 3 %를 넘으면
  알리고, 요약의 `estimated_time_error`에 적습니다.
- **`W-FIELD-RESOLUTION`**(`mesh.element_size`): 메시가 너무 거칩니다. 절점에서 평균한 전기장을 요소의 전기장과 견주며 다시 풀지
  않습니다. 전하, 전류, 손실의 어림한 오차가 2 %(3D는 3 %)를 넘으면 알리고, 요약의 `estimated_mesh_error`에 적습니다.
  틈에 요소가 한둘뿐이면 실제 오차가 어림의 몇 배일 수 있습니다.
- **`W-QUASISTATIC`**(`frequency`): 이 모형이 빼놓은 것이 어떤 영역에서 영향을 줍니다. 이유는 아래 가운데 하나입니다.
- **`W-POTENTIAL-JUMP`**: 어느 시각이나 위상에서든 전위가 다른 두 도체가 틈 없이 만납니다. 모서리 가까이의 전하가 요소를 반으로
  줄일 때마다 같은 양만큼 커지므로 메시의 값입니다. 틈을 두세요. `admittance_matrix`에서는 적은 전위와 상관없이 맞닿은 도체를
  댑니다. 행렬은 도체들을 1 V 차이로 두기 때문입니다. 모서리 전체를 함께 가진 두 이름이 다른 전위를 주면 거부합니다.

| `W-QUASISTATIC`이 나는 때 | 문턱에서 닫힌 해의 오차 |
|---|---|
| σ > ωε인 영역(σ에 ωε″를 더함)의 가장 짧은 변이 표피 깊이 δ보다 김 | 저항: 지름 δ인 둥근 도선 0.13 %, 두께 δ인 띠 0.55 % |
| 푼 전류가 만드는 자기장의 리액턴스 ωμ0 ∫\|H\|²가 단자 임피던스의 5 %를 넘음 | 1차까지 그 몫 자체. 한쪽 끝에서 먹이는 전극 사이의 층에서 선로의 \|γL\|²/3과 같음 |
| σ > ωε인 영역에서 (w/2δ)²(¼ + ln(2L/w)) × 단자 전력에서 차지하는 몫이 5 %를 넘음(w는 그 영역의 가장 짧은 변, L은 모델의 가장 긴 변) | 되돌아오는 길이 모델 밖에 있는 도선의 어림 |
| 다른 영역에서 모델의 가장 긴 변이 파장의 1/20을 넘음 | 그 길이인 열린 전송선의 입력 임피던스: 3.4 % |

푼 전류 밀도는 발산이 없으므로 그 유선 함수가 평면 안의 자기장 H입니다. 회전체의 축에서 0이고, 축이 없으면 절연된 변 가운데
에너지가 가장 작아지는 하나의 바깥에서 0으로 둡니다. `admittance_matrix`를 적으면 행렬의 열마다 가장 높은 주파수에서도
판단합니다. 재료의 `relative_permeability`는 이 경고에만 쓰고, 푸는 장은 그것과 상관없이 같습니다. 짧은 변은 경계 상자의 변이라 얇은
고리는 원판처럼 경고합니다. 문턱은 관례입니다. **경고가 없다고 유도를 무시해도 된다는 증명은
아닙니다.** 모델 밖 도선의 자기장은 들어 있지 않고, 몸체 안에 완전히 묻힌 전극 사이에서는 작게 어림합니다. 왕복판 14쌍에서 참값의
0.54~0.85배였고, 7 %가 빠졌는데 알리지 않은 경우가 있었습니다.
시간 종류에는 주파수가 없어 이 경고가 없습니다. 가장 빠른
변화를 같은 길이들과 직접 견주세요.

## 검증 (2026-12-24)

구현 전에 등록했습니다. `tests/simcase/test_em_electroquasistatic2d.py`.

| 확인 | 기준 | 결과 |
|---|---|---|
| K1: 종류마다 문서 셋의 배열과 galerkin을 직접 부른 값 | SHA-256 같음 | 같음 |
| K2: 두 층의 맥스웰–바그너 이완, τ/80 걸음으로 5τ까지: 계면 전위, 계면 전하, 나른 전하 | 1e-5 | 1.4e-6, 2.3e-6, 1.1e-6 |
| K2: 1e-13 s~1e4 s, 10배당 20점 격자에서 같은 것: 계면 전위 | 5e-4 | 1.5e-4 |
| K3: 0번의 용량 분압, 60τ 뒤의 저항 분압(10 V에 견줌) | 1e-12, 1e-10 | 2.7e-16, 5.3e-16 |
| K4: 1e-3, 50, 1e6 Hz에서 손실 콘덴서 셋의 임피던스, 병렬 R·C, tan δ | 1e-12 | 충족 |
| K5: 동심 껍질 둘, 0.2·0.1·0.05 mm: 차수, 가장 잔 메시의 오차 | ≥ 1.8, 2e-3 | 1.93·1.91, 2.4e-4 |
| K6: 위상 0°, 90°, −45°인 주파수 문서와 같은 전압의 시간 문서: 나른 전하, 전도 전류 | 1e-3 | 3.7e-6, 2.4e-7 |
| K7: 떠 있는 구리: 첫 걸음부터 한 전위, 알짜 전하, 단자 전하의 합 | 1e-12 | 충족 |
| K8: 전도도가 없을 때 `em.electrostatics2d`와: 전하, 정전용량 | 1e-12 | 충족 |
| K9: nm, um, mm, m로 쓴 한 모양, 평면과 축대칭 | 1e-9 | 충족 |

- K7, 0번에서도 한 전위: 1 V로 구동할 때 0.56 V 차이, 기준 1e-12: **registered, not met**(미충족). 0번에서는 아직 전도가
  없으므로 모형이 말하는 그대로이고, 이 시각을 넣은 등록이 잘못이었습니다. 시험은 첫 걸음부터 확인합니다(post hoc).

독립 검토 뒤(post hoc): 두께 0.1 mm, 간격 4 mm로 이어진 두 구리판의 빠진 리액턴스는 10 kHz에서 임피던스의 89 %로 어림되고 검토가
따로 계산한 값은 83 %입니다. 두 관은 85 %와 82 %입니다. 기름층 사이 판의 두 면의 전하는 닫힌 꼴과 1e-4 안에서 같습니다.

경고 없이 틀린 답을 무작위 문서에서 찾아 닫힌 꼴과 견주었습니다(전극 모서리는 여덟 배 잔 메시와). 첫 번째에서 왼쪽의 오차를 찾아 위의 두
경고를 만들었고(post hoc), 마지막 칸은 새 무작위 문서입니다.

| 문서 | 5 % 넘는 오차 | 경고 없는 가장 큰 오차 | 경고를 넣은 뒤, 새 문서 |
|---|---|---|---|
| 두 층의 전압 계단 250개, 1~30걸음 | 87 | 23 % | 5 % 넘음 94, 모두 경고 |
| 거친 메시의 동축 구간과 동심 껍질 100개 | 32 | 8.9 % | 99개 중 31, 모두 경고 |
| 여기에 틈의 0.5~30 %인 얇은 층을 더한 120개 | 1 | 5.5 % | 1, 경고 |
| 모서리가 있는 띠 전극 37개 | 22 | 22 % | 40개 중 25, 모두 경고 |

그 사이, 메시 경고가 3 %일 때 둥근 문서 넷이 최대 7.4 % 틀리고도 경고 없이 지나갔습니다. 그래서 2 %로 낮췄습니다. 그 220개 가운데 하나는
2 %여도 지나갔을 것입니다. 절점 96개인 메시에서 7.1 % 틀린 문서입니다.

경고의 문턱, 메시 전 거부 21가지, 저장하고 다시 읽기, 일부러 넣은 결함 여섯(Hz 대신 rad/s, 뒤집힌 위상, 빠뜨린 깊이,
전체 전류로 이름 붙인 전도 전류, 계면 전하에 든 전극 절점, 순서가 어긋난 재료)도 시험합니다. 전기장에 따라 변하는 실제 재료의
전도는 측정과 비교하지 않았습니다.
