# 과도 유동 문서(`flow.transient_navier_stokes2d`, `flow.transient_navier_stokes3d`)

[English original](../../../../../packages/simcase/transient_flow.md)

`flow.transient_navier_stokes2d`와 `flow.transient_navier_stokes3d`는 관성이 있는 비압축성 점성 유체의 시간
의존 유동을 풉니다. 대상은 차원 `2d`(깊이 1 m당) 또는 `3d`인 버전 1 구성 요소 하나입니다. 풀이는 galerkin의
[`solve_transient_navier_stokes`](../galerkin/transient_navier_stokes.md)와
[`solve_transient_navier_stokes_3d`](../galerkin/transient_navier_stokes3d.md)입니다. Taylor–Hood P2–P1 요소를
쓰고, 시간은 첫 단계만 후진 Euler이고 이후 BDF2입니다. 단계마다 Newton법을 쓰고, 선형계는 모두 희소 LU로 풉니다.

문서는 정상 [`flow.navier_stokes2d`](flow2d.md)·[`flow.navier_stokes3d`](flow3d.md)의 문서와 같고, 여기에 과도
study, 선택 사항인 초기 속도, 시간표를 따를 수 있는 경계값이 더해집니다.

```json
{
  "openphysics": "0.3",
  "name": "Start-up of channel flow driven by a body force (2D transient Navier-Stokes)",
  "geometry": {"version": 1, "components": {"channel": {
    "dimension": "2d", "length_unit": "m", "depth": null,
    "domain": {"xmin": 0, "xmax": 6, "ymin": 0, "ymax": 1},
    "background": {"material": "fluid"}, "features": []}}},
  "materials": {"fluid": {"mass_density": "1 kg/m^3", "dynamic_viscosity": "0.1 Pa s"}},
  "physics": {"flow": {
    "type": "flow.transient_navier_stokes2d",
    "prescribed_velocity": {"bottom": ["0 m/s", "0 m/s"], "top": ["0 m/s", "0 m/s"]},
    "traction": {"left": ["0 Pa", "0 Pa"], "right": ["0 Pa", "0 Pa"]},
    "body_force_density": ["1 N/m^3", "0 N/m^3"]}},
  "mesh": {"element_size": "0.25 m"},
  "study": {"type": "transient", "time": {"unit": "s", "values": [0, 0.025, 0.05, "...", 2.5]}}
}
```

이 문서는 `examples/simcase/transient_channel_startup.json`이며, 0에서 2.5 s까지 시각 101개입니다. 유체는 정지
상태에서 출발하고, 체적력이 평면 Poiseuille 유동 쪽으로 몰아갑니다. 1스레드에서 약 12 s 걸립니다.
`examples/simcase/transient_duct_startup3d.json`은 3D 예제입니다. 1 × 1 × 3 mm 정사각 덕트에 물을 채우고 거친
메시(요소 크기 0.5 mm)를 씁니다. 입구 속도는 시간표로 0.2 s 동안 0에서 10 mm/s까지 선형으로 오르고, 0.5 s까지
10단계를 약 8 s에 풉니다.

## 입력

- **형상, 메시, 재료:** 정상 Navier–Stokes 종류와 같으며, `2d` 또는 `3d` 구성 요소를 받습니다. 유체 재료마다
  `mass_density`(kg/m³, > 0)와 `dynamic_viscosity`(Pa s, > 0)를 줍니다. 과도 엔진은 직교좌표계만 다루므로
  `axisymmetric` 구성 요소는 거부합니다.
- **`prescribed_velocity`, `traction`, `body_force_density`:** 정상 종류와 같은 키와 경계 이름입니다. 2D의 속도는
  [경계를 따라 바뀌는 분포](flow2d.md#속도-분포)일 수 있고 그 평균은 시간에 따라 바뀔 수 있습니다. 값은 정상
  종류처럼 상수 벡터이거나, 성분 객체 `{"x": .., "y": .. (, "z": ..)}`입니다. 객체의 각 성분은 상수이거나
  시간표입니다.

  ```json
  "z0": {"x": "0 m/s", "y": "0 m/s",
         "z": {"waveform": "table", "time": {"unit": "s", "values": [0, 0.2]},
               "values": {"unit": "mm/s", "values": [0, 10]}}}
  ```

  표는 점 사이에서 선형이고, 범위 밖에서는 처음 값과 마지막 값을 유지합니다. 모든 성분을 지정해야 합니다.
  `flow.navier_stokes3d`처럼 자유(미끄럼) 성분은 거부합니다.
- **`initial_velocity`:** 상수 벡터(기본 0 m/s)이며, 첫 시각에 그대로 씁니다.
- **`study`:** `{"type": "transient", "time": [...]}`. 시각은 등간격으로 최대 20,001개입니다. 엔진의 BDF2는 간격이
  고정이므로, (상대 1e-12까지) 등간격이 아닌 격자는 메시 생성 뒤 엔진의 문구로 `E-CONTRACT` 거부합니다. 모든
  시각을 저장하며, 출력 간격은 없습니다.
- **공유점:** 두 `prescribed_velocity` 이름이 함께 가진 점은 정상 종류처럼 모든 시각에 먼저 쓴 이름의 값을
  가집니다. 2D에서 메시 변 전체를 공유하는 두 이름은 같은 속도를 주어야 하고, 3D에서는 면을 공유할 수 없습니다. 속도를
  지정한 변의 견인력은 거부합니다.
그런
  벽 옆의 입구도 순서와 관계없이 적은 유량을 흘립니다. 시각마다 그 시각의 값에 맞추어 정상 종류와 같은 방법으로 입구 속도를
  벽 옆에서(2D) 또는 비율 하나로(3D) 바꿉니다([2D](flow2d.md#공유-모서리-prescribed_velocity의-순서가-정함),
  [3D](flow3d.md#공유-모서리-prescribed_velocity의-순서가-정함)). 거기 적은 까닭으로 벽을 먼저 적으십시오. 첫 시각은
  `initial_velocity`를 준 그대로 가지므로 유량도 그 필드의 것입니다.
- **크기:** 풀이 전에 저장 필드를 8 bytes × 시각 수 × (d (N + E) + N)으로 추정합니다(N은 꼭짓점, E는 변 수).
  2 GiB를 넘으면 추정값과 함께 `physics.<name>`에서 `E-DOMAIN`으로 거부합니다. study 시각을 줄이거나 메시를
  거칠게 하십시오. 3D 종류는 직접 풀이의 미지수 300,000개 한도도 정상 종류와 같이 유지합니다.
- **풀이기:** `flow.transient_navier_stokes3d`는 정상 3D 종류처럼 `"solver": "gmres"`(Newton 단계마다 GMRES)와
  `schur_complement`를 받고, 자체 한도는 미지수 470,799개입니다. [풀이기 선택](flow3d.md#풀이기-선택)을 보세요. 2D
  종류는 `solver`와 `schur_complement`를 이름으로 거부합니다.
- **받지 않는 키:** `element_order`, `time_integration`, `supports`, `gauge_pressure`, `coordinate_system`은 이름으로
  거부합니다. Newton 설정은 없으며 엔진의 고정 설정을 씁니다.
  Newton 반복이 수렴하지 않는 단계는 그 시각과 엔진 잔차와 함께 물리 항목에서 `E-DOMAIN`으로 거부합니다.

## 메시를 한 번 만들고 그 위에서 풀기(Python)

`flow.transient_navier_stokes2d`에서 `simcase.transient_flow2d_mesh(doc)`는 `run`이 만드는 영역 메시(모서리 분할 전)와
영역 재료를 `(mesh, {region: material})`로 돌려주고, `simcase.solve_transient_flow2d(doc, meshed)`는 그 위에서 풉니다.
모서리 분할, galerkin의 시간 단계, 결과까지이며 배열은 `run`과 비트 단위로 같습니다
(`tests/simcase/test_transient_flow2d_exports.py`). 요약은 벽시계 시간만 다릅니다. 메시 모서리가 없는 경계 이름은 `run`처럼
둘 다 거부하고, 다른 종류는 그 type에서 거부합니다. 3D 종류에는 이런 짝이 없습니다.

## 결과

`fields.npz`에 들어 있는 것:
- `node_coordinates` `(N + E, d)`: P2 절점, 즉 꼭짓점 다음에 `edges`의 중점;
- `triangles` `(T, 6)` 또는 `tetrahedra` `(T, 10)`: P2 요소(꼭짓점 다음에 국소 변의 중점)와 그 영역;
- `time` `(S + 1,)`;
- `velocity` `(S + 1, N + E, d)`, 단위 m/s;
- `pressure` `(S, N)`, 꼭짓점의 Pa. **`pressure[k]`는 `time[k + 1]`의 값**입니다. 엔진은 첫 시각에 압력을 풀지
  않습니다. 필드 맵은 시간 축을 `time[1:]`로 줍니다.

요약에는 모든 시각에서 각 경계 이름과 각 응력 없는 경계의 바깥 방향 체적 유량이 들어 있습니다(2D는
`volumetric_flow_rate_per_depth`이며 구성 요소에 `depth`가 있으면 전체 값도, 3D는 `volumetric_flow_rate`). 각
`prescribed_velocity` 이름에 대해서는 단계마다 유체가 가하는 힘이 들어 있습니다(2D `wall_force_per_depth` N/m,
3D `wall_force` N; 행 k는 `time[k + 1]`). 그 밖에 `prescribed_flow`, `mass_balance_residual`, galerkin의 `newton_residuals`(단계마다의
최종 잔차), `iteration_count`가 들어 있습니다.

- **지정 유량:** `prescribed_flow`는 지정 속도에 알짜 유량이 있는 시각이 있는 이름마다, 모든 단계의 바깥 방향 유량 `requested`와
  `actual`(행 k는 `time[k + 1]`), 3D에서는 단계마다의 `velocity_factor`, 그리고 바꾼 점의 수를 줍니다. 차이가 그 이름이 지정한
  가장 큰 유량의 1 %를 넘거나(요소 하나짜리 입구), 지정 유량이 없는 이름으로 1 % 넘게 새면, 가장 큰 시각과 함께
  `W-PRESCRIBED-FLOW`로 경고합니다.
- **벽 힘:** 이름의 변 또는 면 위 속도 자유도의 일관 반력에 부호를 바꾼 값입니다. 두 이름이 공유하는 자유도
  (모서리 절점, 3D에서는 공유 모서리의 절점과 중점)는 둘 다에 들어갑니다. 그래서 만나는 이름들의 합은 합집합의
  힘과 다릅니다. 합집합의 힘이 필요하면 합집합을 한 이름으로 지정하십시오.
- **질량 균형:** `mass_balance_residual`은 시각마다 모든 외부 변 또는 면에 대한 |Σ ∫ u · n|를 Σ |∫ u · n|로 나눈
  값이며, 둘 다 P2 속도에 대해 정확히 적분합니다.
- **긴 걸음(`W-TIME-STEP`):** 실행이 속도의 시간 오차를 [열 문서처럼](thermal_transient2d.md#긴-단계의-시간-오차) 이웃한 걸음에서 어림해, 가장 큰 속력의 2.5 %를 넘으면 `study.time`에
  시각, 크기, 더 짧은 걸음과 함께 경고합니다. 정지에서 미는 덕트는 첫 저장 시각에서 말없이 최대 24 % 틀렸습니다. 무작위 시작 644개(정지에서 밀기, 압력으로 밀기, 벽을 움직이기, 3D 덕트)를 4배나 8배 짧은
  걸음과 견주었더니, 5 % 넘게 틀린 309개 가운데 303개를 알렸고(나머지 여섯은 모두 벽이 움직이는 것으로 7–9 % 틀림), 1 % 안인 138개 가운데 3개에서 울렸습니다. 권한 걸음으로 다시 푼 74개는
  모두 그 시각의 오차가 1 %보다 작았습니다. 다만 단번에 움직이는 벽에서는 경고가 더 이른 시각으로 옮겨 가 남습니다. 갑자기 시작한 뒤에는 걸음이 아무리 짧아도 첫 몇 걸음이 가장
  부정확하므로, 몇 걸음 뒤의 흐름을 읽으십시오. 경계로 유량을 지정한 문서는 판정하지 않습니다(비압축 유동은 그것이 켜질 때 뜁니다). 압력도 판정하지 않습니다.

  표가 유동을 구동하면 어림이 거칠어집니다. 표가 꺾이는 것을 오차로 세기 때문입니다. 무작위 경사·펄스·사인 240개에서 이 경고나 아래의 경고가 5 % 넘게 틀린 145개 가운데 141개를 알렸습니다. 놓치는 것은 2 %
  이하여야 했으나 느린 경사 넷이 6–8 % 틀리고도 조용했으므로 등록 후 미충족입니다. 1 % 안인 26개 가운데 5개에서 울렸고, 그중 하나는 하나도 없어야 했던 움직이는 벽이라 이것도 등록 후 미충족입니다.
- **연구 시각 사이의 표(`W-WAVEFORM-SAMPLING`):** 해석은 표를 연구 시각에서만 읽습니다. 두 시각 사이에 통째로 든 펄스는 흔적 없이 사라지고 유체는 쉬고 있습니다. 검증이 표의 충격량을 읽은 값 사이의 직선이 주는
  충격량과 견주어, 5 % 넘게 놓치거나 더하면 `study.time`에 경고합니다. 표의 꺾이는 시각을 연구 시각에 넣으십시오. 240개 가운데 5 % 넘게 틀린 35개는 이 경고만이 알렸고, 1 % 안인 것에서는 울리지 않았습니다.
- **층류 범위를 넘음(`W-LAMINAR-LIMIT`):** 한 유체가 곧은 덕트 하나(2D는 평면 채널, 3D는 원형이나 직사각형 덕트이며
  [모양의 한계는 같음](flow3d.md#곧은-덕트의-레이놀즈-수))를 채우면, 요약의 `duct_flow`가 푼 시각 가운데 가장 큰 평균 속도와 그 `time`, 거기의 레이놀즈 수,
  `share_of_time_above_laminar_limit`(한계를 넘은 시간의 비율)를 줍니다. 주어진 `initial_velocity`가 담긴 첫 시각은 세지 않습니다.
- **경고하는 때:** 2300을 넘으면 실행이 경고하고,
  속도를 지정한 2D 채널과 `layers` 판 하나는 `simcase validate`에서도 경고합니다. 2300은 정상 유동의 한계입니다. 정지에서의 출발, 짧은 봉우리, 맥동 유동은
  그 위에서도 층류로 남을 수 있습니다. 이런 덕트에서 수렴하지 않는 단계의 거부문에는 지정한 속도의 가장 큰 레이놀즈 수가 들어갑니다.
- **점 탐침:** `results.derived` 탐침은 `time_index`(기본은 마지막)의 필드를 씁니다. 예:
  `{"name": "centre", "type": "probe", "field": "velocity", "points": [[3, 0.5]], "time_index": 40}`. `velocity`의
  유속, 적분, 최댓값도 같은 방식입니다. `pressure`는 꼭짓점에만 있으므로 그 파생 값은 이름으로 거부합니다.

## 출발 예제와 응력 없는 끝

평면 Poiseuille 유동의 출발에는 급수해가 있습니다:
`u = G H²/(2μ) [η(1 − η) − Σ_{n 홀수} 8/(nπ)³ sin(nπη) exp(−(nπ)² ν t/H²)]`, η = y/H. 예제는 이 해와 조금 다르며,
그 차이는 풀이 오차가 아니라 모델의 효과입니다.

열린 끝은 엔진의 대칭 응력 형식에서 응력이 없는 경계입니다. 그 자연 조건(전단 견인력 0)은 정확한 포물선
분포를 허용하지 않으므로, 끝에 생긴 압력장이 채널 안까지 미칩니다. 정상 상태에서 채널 중앙 부근의 포물선 대비
차이는 다음과 같습니다.
- L = 6 H, h = H/8에서 u_max의 0.37%;
- L = 16 H, h = H/4에서 0.13%;
- 구조 메시의 정상 Stokes 유동, L = 6 H에서 1.2%.

이 차이는 시간 간격을 줄여도 줄지 않으므로, 적분이 아니라 끝에서 생깁니다. 문서는 위치에 따라 변하는 경계값을
쓸 수 없으므로 정확한 끝 견인력을 적을 수 없습니다. 시간 적분의 정확한 검사는 아래의 균일 유동 사례입니다.

## 검증

[공개된 문제를 문서로 풀기](published_problems.md)에서 이 쪽의 문서를 공개된 값과 비교합니다.

기준은 2026-12-22 코드보다 먼저 등록했습니다. 시험은 `tests/simcase/test_transient_flow.py`에 있습니다. 시험이
쓰는 엔진 필드는 `tests/galerkin/test_transient_navier_stokes_boundary_fields.py`에서 검증합니다.

| 사례 | 기준 | 측정 |
|---|---|---|
| C1: 구간 선형 표의 균일 유동 U(t)를 2 × 1 m 채널의 모든 변에 지정(ρ = 2 kg/m³) | 모든 자유도에서 속도 = U(t), max U의 1e-12 안; 압력 기울기 = −ρ × U의 BDF2 차분, 1e-12 안, 모든 단계 | 속도 2.2e-15; 기울기는 증가 구간에서 −12(정확값 −12), 꺾인 뒤 단계에서 +6(정확값 +6), 이후 0 |
| C2: 출발 예제 대 급수해, \|x − L/2\| ≤ H/2인 모든 속도 자유도 | 0.625, 1.25, 2.5 s에서 max \|u − u_series\| / u_max ≤ 6e-3(기준에 끝 효과 포함) | 1.09e-3, 2.70e-3, 3.89e-3 |
| C3(slow): 예제의 시간 차수, 자기 수렴, 25에서 200단계 | 마지막 두 차수 ≥ 1.8 | 2.06, 2.05 |
| C4: 2D 예제, 3D 예제(slow), 표 사례 셋(체적력, 견인력, 표가 끝난 뒤 유지되는 지정 속도) 대 시험 자체 메시의 직접 작성 엔진 호출 | 바이트 동일, 아니면 1e-12 안 | 통과. 표가 끝난 뒤의 속도는 정확히 표의 마지막 값 |
| C5, 질량: 두 예제 | 모든 시각에서 `mass_balance_residual` ≤ 1e-10 | 4.3e-16(2D), 2.5e-16(3D) |
| C5, 운동량: 단계마다 −(전체 벽 힘) + ∫ f + Σ 견인력 − ρ ∫ (u의 BDF2 차분) − ρ ∫ (u · ∇) u = 0, 적분은 독립 구적 | 가장 큰 항의 1e-10 이하 | 9.95e-11(2D), 9.03e-11(3D); 처음에는 1.91e-10과 3.16e-10 (아래 참고) |
| P: `velocity`의 `results.derived` 탐침 대 저장 필드의 P2 보간 | 1e-12 | 통과 |
| R: 거부(축대칭, 자유 성분, 표인 초기 속도, 시각 과다, 크기 추정, 비등간격 격자, 모르는 키, 잘못된 단위, 거부 키, 잘못된 차원, 빠진 성분, 정상 study) | 각각의 코드 | 통과 |
| 입구 유량(2026-12-23, `tests/simcase/test_transient_flow_prescribed_flow.py`): 1 mm 채널과 1 × 1 mm 덕트, 상수와 흐름이 뒤집히는 표, 벽 먼저와 입구 먼저 | 모든 단계에서 유량 = 지정값, 가장 큰 값의 1e-12 이내. 입구 먼저이면 전과 같은 바이트 | 통과. 전에는 벽 먼저일 때 지정값의 95.8 %(채널, 0.25 mm)와 79.2 %(덕트, 0.5 mm) |
| G: 결정성, 한 프로세스에서 두 번과 새 프로세스 | 바이트 동일 | 통과 |

**C5의 운동량 수지는 처음에 한계를 넘었지만 지금은 지킵니다**(2026-12-24, OpenBLAS의 Haswell, SkylakeX 커널). 어긋난
양은 단계마다 엔진의 마지막 Newton 잔차를 따랐습니다(2D에서 로그의 상관 0.99). 엔진은 행마다 한계를 두는데, 기준은 모든
행의 합을 봅니다. 이제 엔진은 [유체 전체의 수지](../galerkin/transient_navier_stokes.md#단계-안에서-유체-전체의-수지)가
어긋난 단계에서 Newton을 한 번 더 풉니다. 1e-10 안인 단계는 그대로 두므로 가장 큰 값은 한계 바로 아래에 남습니다. 한계는 등록한 그대로입니다. 등록한 식은 벽 힘을 더하기 부호로 적었습니다. 유체에 작용하는 힘은 벽
힘에 부호를 바꾼 것이므로, 검사는 그 부호를 쓰고 기준은 바꾸지 않았습니다.

Schäfer–Turek 2D-2 벤치마크(Re 100, 원기둥 주위 유동)는 포물선 유입이 필요합니다. 2026-12-23부터는 문서로 적을 수
있지만(`fully_developed`) 이 실행은 그 전에 CI 밖에서 문서
메시 경로와 엔진 API로 한 것입니다. 등록한 메시(요소 크기 0.04 m, 후류에 0.0125 m 제어, 원기둥 위 변 약 25개)에서
Strouhal 수는 발표된 범위 안에 있지만, 힘의 최댓값은 범위 아래입니다(등록, 미충족). 원기둥 주위에 자체 제어를 둔
유체 정사각형만 더한 사후 실행(원기둥 위 변 64개)에서는 항력 최댓값이 범위 안에 들고, 양력 최댓값은 범위와 0.004
차이로 좁혀집니다.

| 메시 | Strouhal 수 [0.2950, 0.3050] | c_D,max [3.2200, 3.2400] | c_L,max [0.9900, 1.0100] |
|---|---|---|---|
| 등록: 원기둥 위 변 약 25개 | 0.3015 | 3.2025(0.017 아래) | 0.9698(0.020 아래) |
| 사후: 원기둥 위 변 64개 | 0.3007 | 3.2240 | 0.9862(0.004 아래) |

벽 근처를 세밀하게 하려면 그 주위에 자체 제어를 둔 유체 형상을 더하십시오. 예:
`{"name": "near", "type": "rect", "x": 0.13, "y": 0.13, "w": 0.14, "h": 0.14, "material": "f"}`와
`"controls": [{"select": "near", "element_size": "0.006 m"}]`.

## 한계

- 물성은 상수이고, 난류 모델은 없으며, 직교좌표계만 다룹니다. 곧은 덕트만 Re 2300 위에서 경고합니다.
- 경계값은 이름마다 공간적으로 일정합니다. 2D 속도의 [분포](flow2d.md#속도-분포)만 예외입니다. 그 밖에 경계를 따라 변하는
  값과 3D의 분포는 엔진 API가 필요합니다.
- 모든 시각을 저장하므로 세밀한 메시의 긴 계산은 크기 한도에 닿습니다. 짧은 문서 여러 개로 나누십시오.
- 자유(미끄럼) 속도 성분과 저장 결과에서의 이어 풀기는 제공하지 않습니다.
