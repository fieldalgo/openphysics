# 구동 3D 도파관 문서(`em.driven3d`)

[English original](../../../../../packages/simcase/em_driven3d.md)

`em.driven3d`는 직사각형 TE10 포트가 있는 3D 도파관에서 구동 시간 조화 전기장을 풀고, 포트의 산란 행렬을
돌려줍니다. 버전 1 `3d` 형상 구성 요소 하나를 `mesh.element_size`로 메싱한 메시(`thermal.steady3d`,
`em.cavity3d`의 메시 경로와 같은 방식)에서 `galerkin.maxwell3d`([3D Maxwell](../galerkin/maxwell3d.md))를
실행합니다. 복소값은 exp(−iωt) 규약을 따릅니다.

예제 [`examples/simcase/em_driven3d_dielectric_slab.json`](../../../../../../examples/simcase/em_driven3d_dielectric_slab.json)은
길이 40 mm, 단면 20 mm × 10 mm 도파관이며, 두 포트 사이에 단면 전체를 채운 판(ε_r = 2.2 + 0.02i, z 15–25 mm)이
있습니다. 10 GHz, 요소 차수 2입니다. 산란 행렬은 요소 크기 5 mm에서 TE10 전송선 닫힌 꼴과 2.4e-3 안, 2.5 mm에서
2.4e-4 안입니다. 각 포트의 손실 전력 비율 1 − Σ_q |S_qd|²는 0.0328로 닫힌 꼴(0.03277)과 같습니다.

```sh
python -m simcase run examples/simcase/em_driven3d_dielectric_slab.json -o out/slab
```

## 문서

```json
{"openphysics": "0.3", "name": "rectangular guide",
 "geometry": {"version": 1, "components": {"guide": {
   "dimension": "3d", "length_unit": "m",
   "domain": {"xmin": 0, "xmax": 0.02, "ymin": 0, "ymax": 0.01, "zmin": 0, "zmax": 0.04},
   "background": {"material": "physmat:vacuum"}, "features": [],
   "selections": {"port_in": {"boundary": "domain.z0"}, "port_out": {"boundary": "domain.z1"}}}}},
 "physics": {"em1": {"type": "em.driven3d", "frequency": "10 GHz", "ports": ["port_in", "port_out"]}},
 "mesh": {"element_size": "2.5 mm"}}
```

| 키 | 의미 |
|---|---|
| `frequency` | 단위를 붙인 주파수 하나(`"10 GHz"`). 문서 하나는 주파수 하나를 풀고, sweep은 거부합니다. |
| `ports` | 경계 이름(상자 태그, 이름 붙은 선택, 출처 이름). S 행렬 순서이며 하나 이상입니다. 포트 이름은 VTU 배열 이름이 되므로 글자, 숫자, `_`, `-`, `.`만 씁니다. |
| `absorbing` | 1차 흡수 조건을 줄 경계 이름. 선택 사항입니다. |
| `element_order` | `1`(Whitney 변 요소, 기본값) 또는 `2`(2차 Nédélec). |
| `accept` | `{코드: 까닭}`: 실행의 `W-PORT-NEAR`, `W-WAVELENGTH-MESH`, `W-ABSORBING-GUIDE`([도파관 끝의 흡수면](../galerkin/wave_cells.md#도파관-끝의-흡수면))를 확인해 `run --strict`가 지나가게 합니다. 선택 사항입니다. |
| `materials.*.relative_permittivity` | 숫자 또는 Im ≥ 0(손실)인 `{re, im}`. |

나머지 바깥 면은 모두 완전 전기 도체입니다. 풀이기는 μr = 1이라 `relative_permeability`는 이름을 밝혀
거부합니다.

## 거부

메싱 전(따로 적지 않으면 `E-CONTRACT`): 포트 없음(`E-KEY-MISSING`), 경계 이름이 아닌 이름
(`E-SELECTION-UNKNOWN`), 글자·숫자·`_`·`-`·`.` 밖의 문자가 있는 포트 이름, 두 번 적은 이름이나 포트이면서 흡수 면인 이름, 1이나 2가 아닌 `element_order`
(`E-VALUE-FORM`), 이득 재료(`E-GAIN`), `relative_permeability`, 한 점이 아닌 study, `mesh.element_size`로
메싱하는 `3d` 구성 요소 하나가 아닌 형상, `mesh.minimum_angle`이나 `mesh.grading`(`E-KEY-UNKNOWN`), 원기둥이나 구.

메싱 뒤, 인수분해 전(`E-CONTRACT`, 포트 이름을 밝힘): 축에 수직인 평면 직사각형이 아닌 포트, 정사각형 포트,
진공이 아닌 영역에 닿는 포트나 흡수 면, 포트의 단일 모드 대역 밖의 주파수(두 차단 주파수를 Hz로 표시). 이
거부들은 풀이기 자체의 점검에서 나오며, 종류가 풀이기의 면 태그를 문서의 경계 이름으로 바꿔 적습니다. 메시 면을 함께 쓰는 두 이름은 그 전에 뒤 이름의 경로에서 거절합니다. 그보다
먼저, 자유 미지수가 요소 차수의 한도를 넘는 메시를 거부합니다(`mesh.element_size`의 `E-MESH-COUNT`, 한계 참조).
개수는 조립 전에 메시만으로 셉니다.

## 메시가 충분히 고운가?

요소가 너무 길면 도파관의 파가 틀린 속도로 가고, 위상 오차는 길이를 따라 쌓입니다. 실행은 이 오차를 메시에서 셈해, 산란 계수가 0.05 넘게
틀릴 수 있으면 `W-WAVELENGTH-MESH`로 경고합니다(`mesh.element_size` 경로이며 그곳의 `accept`로 확인하고, `--strict`는 3으로 끝납니다).
사면체마다 다음을 더합니다.

```text
C (k h)^(2p) k^2 V / (2 beta A),   C = 0.02 (element_order p = 1), 3e-4 (p = 2)
```

k = 2π √Re ε_r / λ는 그 사면체 재료의 파수, h는 평균 변 길이, V는 부피, β는 그곳의 TE10 전파 상수, A는 포트 넓이입니다. 손실이 있는
영역은 파가 줄어드는 길이만큼만 셉니다. 메시지는 몫이 가장 큰 영역과 시도할 크기를 말하며, 1차로는
이 종류가 받는 미지수를 넘으면 2차를 권합니다. **C는 유도한 값이 아니라 고른 값입니다.**
빈 도파관에서 실제 오차는 이 셈의 둘레로 50배까지 흩어집니다.

| 새 난수 도파관으로 판정(푼 것 120개: 빈 것, 판 하나, 판 둘, 흡수 끝; ε_r 1–10) | 문턱 | 측정 |
|---|---|---|
| 0.05 넘게 틀렸는데 경고 없음 | 없음 | **미충족**: 36개 중 3개, 오차 0.051–0.056 |
| 0.01 이하로 맞는데 경고 | 5 % 이하 | **미충족**: 50개 중 5개 |
| 경고한 58개 중 53개를 말한 크기로 다시 풂(나머지 5개는 `E-MESH-COUNT`로 거부) | 경고 없고 오차 0.05 이하 | **미충족**: 3개는 여전히 경고, 가장 큰 오차 0.105 |

**이 수는 단면을 꽉 채운 판에서 잰 것입니다.** 단면의 일부만 채운 유전체는 파를 자기 안에 모아 이 셈이 가정한 것보다 장이 크므로, 0.16의
오차도 말없이 남을 수 있습니다. 20 × 10 mm 도파관, 8.909 GHz, 폭의 절반을 채운 ε_r 9.25를 2차 4.2 mm로 풀면 |S11|이 0.162인데 고운
메시는 0.325입니다. 그런 도파관은 늘 메시 둘을 견주십시오.

전에는 난수 도파관 60개 중 52개가 말없이 0.05 넘게, 많게는 1.4까지 틀렸습니다. 이 경고는 틀린 답을 거의 모두 찾지만, 말하는 크기는 첫
걸음입니다. `element_size`를 한 번 더 반으로 줄이거나 `element_order` 2로 바꾸어 견주십시오. 두 반사 사이에서 공진하는 도파관은 이 셈보다
더 틀릴 수 있습니다.

## 포트가 유전체에서 충분히 먼가?

단면을 다 채우지 않거나 고르게 채우지 않은 물체는 TE10 말고도 고차 모드를 냅니다. 고차 모드는 도파관을 따라 사라지지만, 가까운 포트는
남은 것을 TE10의 전파 상수로 흡수하며 이 상수는 고차 모드에 맞지 않습니다. 그러면 풀이가 틀린 산란 행렬로 수렴합니다. 너비의 절반을
채운 판이 포트에서 너비의 0.2배 떨어진 도파관은, 메시의 오차가 2e-4인데도 0.54 틀렸습니다. 실행은 포트마다 고차 모드를 재어, 어느 구동
포트에서든 다음을 넘으면 `W-PORT-NEAR`로 경고합니다(`physics.<name>.ports` 경로, `--strict`는 3으로 끝납니다).

```text
포트와 모드에 대한 합 |gamma - beta| / (2 beta) |c|^2 / (a b / 2) > 0.03
```

c는 포트에서 그 모드의 크기, gamma는 그 모드의 상수, beta는 TE10의 상수이고, 차단 파수가 5.5 pi / a 이하인 모드를 셉니다. 메시지는 어느
포트에 빈 도파관을 얼마나 더할지 말합니다. 단면 전체를 채운 판은 고차 모드를 만들지 않으므로 아무리 가까워도 됩니다.

| 새 난수 도파관 191개로 판정(너비나 높이나 둘 다의 일부, 또는 전부를 채운 유전체 상자; 포트에서 너비의 0.03–1.2배) | 문턱 | 측정 |
|---|---|---|
| 모드마다 제 상수로 흡수하는 포트가 S를 0.05 넘게 바꾸는데 경고 없음 | 없음 | 36개 중 0(가장 큰 변화 0.79) |
| 0.01 이하로 바꾸는데 경고 | 5 % 이하 | 119개 중 0 |
| 경고한 58개를 말한 길이로 다시 풂 | 경고 없고 변화 0.05 이하 | **미충족**: 1개는 여전히 경고, 가장 큰 변화는 0.042 |

**다음 차단 가까이에서는 이 셈이 모자랍니다.** 차단의 0.97배를 넘으면, 14.716 GHz(차단 14.99 GHz)의 얇은 판에서 |S11|이 0.495가 아니라
0.081인데 경고가 없었습니다. 그런 주파수에서는 경고가 없어도 포트를 더 떼어 견주십시오.

이 길이는 포트를 옮겨도 물체가 같은 고차 모드를 낸다고 봅니다. 공진 가까이의 강한 물체는 그렇지 않을 수 있습니다. 말한 길이로 다시 푸십시오. 남는
경고가 더 필요한 길이를 말합니다. 이 때문에 산란 행렬이 바뀌는 실행은 없습니다.

## 결과

`run`은 `DrivenRunResult`를 돌려줍니다. `scattering_parameter`(P × P, S[q, d]는 포트 d로 단위 전력이 들어갈 때
포트 q로 나오는 TE10 전력파이며 포트는 문서 순서), `frequency`(Hz), `element_order`, `ports`가 들어 있습니다. 포트의 크기는 서로 달라도 됩니다. |S[q, d]|²는 전력의 비이므로
S[q, d] = S[d, q]이고, 손실이 없으면 각 열의 합은 1입니다. 산란 행렬은 모든 포트에 인수분해 한 번을 쓰는 `scattering_matrix_3d`에서 나옵니다. `results.save_fields`(기본값)이면
포트마다 차례로 구동한 장도 풉니다(`solve_time_harmonic_electric_field_3d`, 포트마다 인수분해 한 번). 변 선적분(V)과
사면체 무게중심의 장(V/m)입니다.

`simcase.solve_em_driven3d(doc, mesh)`는 있는 메시에서 풉니다. 문서에 대한 `build_thermal3d_mesh`의 결과나,
그 메시를 `mesh3d_from_arrays`로 다시 읽은 것입니다. 결과는 `run`의 결과와 비트까지 같고 메시 시간은 0입니다.
`simcase.check_em_driven3d(doc, mesh)`는 풀이 전에 `run`과 똑같이 거부합니다. 메시 면을 하나도 고르지 않는
포트나 흡수 면, 그리고 `E-MESH-COUNT` 한도입니다. 풀이기 자체의 포트 검사(평면이고 정사각형이 아닌 직사각형,
진공, 단일 모드 대역 안)는 풀이 때 종류의 `E-CONTRACT`로 나옵니다.

`save`는 `summary.json`(결과 형식 `simcase-em-driven3d-result/1`, `{re, im}` 쌍의 S 행렬, 시간 규약, 포트,
메시 개수, 저장한 배열마다의 단위인 `field_units`), `log.txt`, `model.json`, `fields.npz`(절점 좌표, 사면체, S 행렬, 포트, 주파수, 요소 차수, 저장했다면
구동 포트별로 쌓은 장)와 산란 배치를 씁니다.

**산란 배치 `em-driven3d-s-v1`:** `scattering.json`에는 포트, 주파수(Hz), 요소 차수, 시간 규약과 주파수마다
`{re, im}` 쌍의 `S[q][d]`가 들어갑니다. `scattering.csv`는 주파수와 포트 쌍마다 한 줄이며 열은
`frequency_hz, port_out, port_in, magnitude, phase_degrees, re, im`입니다. 모든 수는 `repr`로 써서 다시 읽으면
같은 부동소수가 됩니다. `simcase.em_driven3d.read_scattering_json`과 `read_scattering_csv`가 읽습니다.

"=", "@", 탭, 캐리지 리턴으로 시작하는 이름은 거부합니다(`E-NAME-FORMULA`). 스프레드시트가 그런 칸을 수식으로 읽기 때문입니다. CSV에는 모든 이름을 적힌 그대로 씁니다. 이름은 "+"나 "-"로 시작할 수 있으며(`+x`, `-x face`), 스프레드시트가 이것도 수식으로 읽을 수 있습니다: 이름 열은 텍스트로 가져오세요.

**장 배치 `em-driven3d-centroid-v1`:** 장을 저장했다면 `simcase.export.export_fields`가 사면체의 VTU를
쓰고, 구동 포트마다 셀 데이터 `E_re_<port>`와 `E_im_<port>`(무게중심의 V/m, exp(−iωt))를 둡니다. FieldData
블록에는 단위와 규약(시간 규약, 요소 차수, 포트 순서)이 들어갑니다.

## 한계

- 상자와 평판 층만 받습니다. 원기둥, 구, 빈 공간 특징은 받지 않습니다.
- 문서 하나에 주파수 하나이며 sweep 실행기는 없습니다.
- 자유 미지수가 27,000(element_order 1) 또는 83,000(element_order 2)을 넘는 메시는 메싱 뒤, 풀이 전에
  거부합니다(`E-MESH-COUNT`). 1 스레드에서 측정한 최대 메모리 4 GiB 지점 개수의 0.8배입니다. 최대 메모리는 메시
  모양과 BLAS 빌드에도 달려 있으므로 이 한도는 보호 장치이지 보장이 아닙니다.
- TE10 포트만, 진공 안의 정사각형이 아닌 직사각형에서만 받습니다.
