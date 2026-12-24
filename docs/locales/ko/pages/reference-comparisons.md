# 레퍼런스 도구 비교

[English](../../../reference-comparisons.md) | **한국어**

몇몇 문제를 galerkin과 독립된 도구로 두 번 풉니다. 독립 도구는 시험에서 직접 실행하거나, CI에서 돌리기에
너무 무거운 도구라면 저장해 둔 결과를 읽습니다. 비교 결과는 각 기능의 해석해
수용 기준과 따로 기록하며, 해석해 기준은 그대로 둡니다.

- **같은 이산화**(같은 메시·요소·계수·경계 자료): 두 도구가 같은 이산해를 내야 합니다.
  상대 차이 기준은 `1e-9`로, 반올림 오차보다 훨씬 크고 이산화 오차보다 훨씬 작습니다.
  조립·경계 처리·풀이를 코드끼리 확인합니다.
- **다른 이산화**(다른 요소 차수나 구적, 또는 도구 자체의 메시): 차이를 보고합니다. 기준은 같은
  시험에서 참조 도구 자체의 수렴 확인에도 기준을 걸 때만 둘 수 있습니다. 그때도 도구끼리의 일치는
  우리의 수렴 근거가 아닙니다. 수렴 근거는 우리 자체의 세분화 순서와 해석해 시험에서 나옵니다.
  이런 기준을 처음 둔 시험은 `tests/simcase/test_crosscheck_skfem_thermal_steady3d.py`입니다.
  [Studio 3D 열 카드](#studio-3d-열-카드)를 보세요.

도구끼리 일치하는 것은 수렴 근거가 아닙니다. 수렴과 정확도 주장은 여전히 해석해와 메시
세분화 연구에서 나옵니다.

## 도구

| 도구 | 버전 | 라이선스 | 쓰는 방식 | Mode |
|---|---|---|---|---|
| [scikit-fem](https://github.com/kinnala/scikit-fem) | `>=12,<13`, CI는 12.0.2 고정 | BSD-3-Clause | 시험 전용 extra `galerkin[crosscheck]`에서 시험 코드가 import | live |
| [symfem](https://github.com/mscroggs/symfem) | `==2025.12.0`(CI의 sympy는 1.14.0) | MIT(sympy: BSD-3-Clause AND MIT) | 같음. [요소 정의](#요소-정의)에만 사용 | live |
| [modesolver](https://github.com/thomas-e-murphy/modesolver) | 3.0.2, git `6f54c5e` | MIT | 벡터 유한차분. 별도 환경에서 실행하고 결과를 저장([아래](#저장값-비교)) | stored |

시험 extra로 설치하고 CI에서 돌리는 도구는 정한 대로 허용형 라이선스 도구뿐입니다
([제3자 소프트웨어](third-party.md) 참고). 약한 copyleft(NGSolve 같은 LGPL)나 GPL 도구는 이
저장소에서 import하거나 설치하지 않습니다. 비교한다면 따로 설치한 수정 없는 프로그램을 자기 환경과
프로세스에서 돌리고, 수치 결과만 보고합니다. AGPL 도구는 쓰지 않습니다.

## 실행

```bash
python -m pip install -e "packages/galerkin[crosscheck]"
OPENPHYSICS_CROSSCHECK_DIR=.validation/crosscheck \
  python -m pytest -q tests/galerkin/test_crosscheck_skfem.py \
    tests/galerkin/test_crosscheck_skfem_lossy_cavity.py \
    tests/galerkin/test_crosscheck_skfem_multimaterial.py \
    tests/galerkin/test_crosscheck_symfem_elements.py \
    tests/galerkin/test_crosscheck_symfem_coefficients.py
```

도구가 없으면 로컬에서는 시험을 건너뜁니다. CI는 `OPENPHYSICS_REQUIRE_CROSSCHECK=1`을
설정해 도구가 없으면 실패하게 하고, 기록을 Linux job artifact의 `.validation/crosscheck/`에
남깁니다. 설치 wheel 실행은 기록을 `installed-test-results` artifact의
`.validation/installed-crosscheck/`에 남깁니다.

## 기록 형식

비교마다 JSON 기록 하나(스키마 `openphysics.crosscheck/1`)를 JUnit 출력에 찍고, 원하면
파일로도 씁니다. 도우미는 `tests/galerkin/crosscheck.py`입니다.

| 필드 | 내용 |
|---|---|
| `case`, `physics` | 사례 식별자와 푼 문제 |
| `openphysics` | 배포판, 설치된 버전, API, 이산화 |
| `reference` | 도구, 설치된 정확한 버전, SPDX 라이선스, 출처 URL, 쓰는 방식, 이산화 |
| `matched` | 똑같이 맞춘 조건(메시·요소·계수·경계 자료·형식) |
| `not_matched` | 알려진 차이(요소 차수·구적·고유값 풀이기) |
| `observables` | 관측량마다 이름, 단위, 지표, 값, 기준(`null`은 보고만), 통과 여부 |
| `analytical_acceptance` | 기능의 해석해 pass/fail이 있는 곳. 비교가 이를 대신하지 않음 |
| `wall_time_s` | 도구별 조립·풀이 시간 |
| `not_measured` | 기록이 다루지 않는 것(현재는 최대 메모리. 한 프로세스를 같이 쓰므로 도구별로 나눌 수 없음) |
| `environment` | Python, 플랫폼, numpy·scipy 버전 |
| `role` | 항상 `code-to-code comparison; not convergence evidence` |

## 현재 사례

로컬 Linux 실행 값입니다(Python 3.12, numpy 2.5.4, scipy 1.18.1, scikit-fem 12.0.2).
커밋마다의 CI 기록이 기준입니다.

| 사례 | galerkin | scikit-fem | 관측량 | 차이 | 기준 |
|---|---|---|---|---|---|
| `heat-p1-slab` | `thermal.solve_steady_heat`, P1 | `ElementTriP1` | 절점 온도, 요소 열유속 | 2.1e-15, 4.0e-14 | 1e-9 |
| `elasticity-p1-plane-strain-cantilever` | `elasticity.solve_elasticity`, P1 | `ElementVector(ElementTriP1)` | 절점 변위 | 4.5e-13 | 1e-9 |
| `elasticity-p1-plane-stress-cantilever` | 같음, 평면응력 | 같음 | 절점 변위 | 8.2e-14 | 1e-9 |
| `waveguide-vector-rect-core` | `kernels.solve_modes`, Nedelec x P1 | `ElementTriN1 * ElementTriP1` | 유효 굴절률, 도파 모드 4개 | 1.5e-15 | 1e-9 |
| `cavity-pec-box` | `cavity.solve_cavity_box`, Nedelec 사면체 | `ElementTetN0` | 가장 낮은 고유값 k^2 8개 | 1.4e-14 | 1e-9 |
| `cavity-lossy-slab` | `material_cavity.solve_material_cavity_box`, 사면체별 복소 eps/mu | `ElementTetN0`, 재료별 조립 | 복소 k^2 6개; Q | 4.1e-15; 9.2e-14 | 1e-9 |
| `cavity-impedance-walls` | 같음, z1·x0 Leontovich 벽 | `ElementTetN0` + `FacetBasis` 접선 질량, galerkin의 `k0`에서 고정한 `T(k)` | 고정점의 복소 k^2 3개 | 6.8e-13 | 1e-9 |
| `heat-p1-three-region-wall` | `thermal.solve_steady_heat`, P1, 영역별 k·Q | `ElementTriP1`, 삼각형별 k·Q | 절점 온도, 요소 열유속 | 2.0e-15, 3.1e-13 | 1e-9 |
| `elasticity-p1-plane-strain-three-region-bar` | `elasticity.solve_elasticity`, P1, 영역별 E·nu | `ElementVector(ElementTriP1)`, 삼각형별 Lamé 상수 | 절점 변위, 요소 응력 | 3.7e-13, 3.2e-13 | 1e-9 |
| `elasticity-p1-plane-stress-three-region-bar` | 같음, 평면응력 | 같음 | 절점 변위, 요소 응력 | 1.6e-12, 1.0e-12 | 1e-9 |
| `thermoelasticity-p1-plane-strain-three-region-bar` | `thermoelasticity.solve_thermoelasticity`, P1, 영역별 alpha·E·nu | 같음, 열하중 `beta (T_h - Tref) div v` | 절점 변위, 요소 응력 | 4.0e-13, 2.0e-13 | 1e-9 |
| `thermoelasticity-p1-plane-stress-three-region-bar` | 같음, 평면응력 | 같음 | 절점 변위, 요소 응력 | 4.4e-13, 2.7e-13 | 1e-9 |
| `transient-heat-p1-three-region-wall` | `transient_heat.solve_transient_heat`, P1, 영역별 k·c·Q | `ElementTriP1` 강성·일관 질량, 시험 안의 backward Euler | 저장된 모든 시각의 절점 온도 | 1.2e-15 | 1e-9 |
| `heat-p1-flux-robin-mixed-slab` | `thermal.solve_steady_heat`, P1, 왼쪽 변 Dirichlet, 외향 열유속·대류 변(상수와 다항식 자료, 한 변은 공유); `assemble_stiffness`, `assemble_boundary_mass` | `ElementTriP1`, 절점 쌍으로 맞춘 같은 변 위의 `FacetBasis` 7차 | 절점 온도, 요소 열유속, K·H·fQ·G·B·rhs, 대류 외향 열량 C, 반력 | 1.2e-15, 3.8e-14, <= 4.2e-16, 3.2e-14, 3.1e-14 | 1e-9 |
| `heat-p1-flux-robin-robin-slab` | 같음, Dirichlet 절점 대신 왼쪽 변에 대류(Robin 지지만) | 같음 | 절점 온도, 요소 열유속, K·H·fQ·G·B·rhs, 대류 외향 열량 C | 1.6e-15, 8.7e-14, <= 4.2e-16, 5.4e-14 | 1e-9 |
| `heat-p1-surface-radiation-mms` | `thermal.solve_steady_heat(..., radiation=)`, P1, 제조해: 왼쪽 변 Dirichlet, 오른쪽 변 복사·대류·유속, 위 변 복사·유속(정확한 접선의 Newton) | `ElementTriP1`, 같은 변에 `FacetBasis` 차수 7, 복사 잔차·접선을 형식으로, 자체 Newton 반복 | 절점 온도, 복사 열량 R | 2.1e-15, 8.2e-15 | 1e-9 |
| `heat-tet-p1-surface-radiation-box` | `thermal3d.solve_steady_heat_3d(..., radiation=)`, P1 사면체, x0 고정, x1 복사·대류, y1 복사, z0 유속(정확한 접선의 Newton) | `ElementTetP1`, 같은 면에 `FacetBasis` 차수 6, 복사 잔차·접선을 형식으로, 자체 Newton 반복 | 절점 온도, 복사 열량 R | 1.5e-15, 5.5e-15 | 1e-9 |
| `transient-heat-tet-p1-surface-radiation-box` | `transient_heat3d.solve_transient_heat_3d(..., radiation=)`, 같은 상자를 700 K에서, 일관 질량, 후진 Euler 5걸음(걸음마다 Newton) | `ElementTetP1` 질량·강성, `FacetBasis` 차수 6, 자체 Newton의 후진 Euler | 저장 시각마다 절점 온도, 구간마다 복사 열량 R | 6.4e-16, 2.1e-15 | 1e-9 |
| `transient-heat-p1-radiation-ambient-time-rectangle` | 위 변에 `callback(time)` 주변 온도를 준 `transient_heat.solve_transient_heat(..., radiation=)`(오른쪽 복사·대류, 아래 유속), 5걸음 | `ElementTriP1` 질량·강성, `FacetBasis` 차수 7, 자체 Newton의 후진 Euler, 걸음 끝 주변 온도 | 절점 온도 이력, 걸음마다 복사 열량 R | 1.5e-15, 3.9e-15 | 1e-9 |
| `transient-heat-tet-p1-radiation-ambient-time-box` | y1에 `callback(time)` 주변 온도를 준 `transient_heat3d.solve_transient_heat_3d(..., radiation=)`, 위 상자 | `ElementTetP1`, `FacetBasis` 차수 6으로 같음 | 같음 | 6.4e-16, 2.0e-15 | 1e-9 |
| `heat-tet-p1-natural-convection-box` | `thermal3d.solve_steady_heat_3d(..., natural_convection=)`, P1 사면체, h0 \|T − T_amb\|^(1/4) (T − T_amb): x0 고정, x1 자연 대류·대류, y1 자연 대류, z0 유속(정확한 접선의 Newton, 7점 면 규칙) | `ElementTetP1`, 같은 면에 `FacetBasis` 차수 6, 잔차·접선을 형식으로, 자체 Newton 반복 | 절점 온도, 자연 대류 열률 | 9.8e-12, 4.2e-10 | 1e-9 |
| `heat-p1-natural-convection-square` | `thermal.solve_steady_heat(..., natural_convection=)`, P1, h0 \|T − T_amb\|^(1/4) (T − T_amb): 왼쪽 변 고정, 오른쪽 자연 대류·대류, 위 자연 대류, 아래 유속(정확한 접선의 Newton) | `ElementTriP1`, 같은 변에 `FacetBasis` 차수 7(같은 4점 Gauss), 잔차·접선을 형식으로, 자체 Newton 반복 | 절점 온도, 자연 대류 열률 | 2.0e-15, 4.7e-15 | 1e-9 |
| `heat-p1-enclosure-radiation-rings` | `thermal.solve_steady_heat(..., enclosure_radiation=)`, P1, 동심 두 고리 틈을 건너는 회색 확산 복사 교환(안쪽 1100 K, 바깥쪽 320 K; 패치 상수 radiosity, 교차 줄과 조각별 Gauss 시야 인자, 정확한 접선의 Newton) | `ElementTriP1`, 같은 변에 `FacetBasis` 차수 7(같은 4점 Gauss); 시야 인자는 시험에서 따로 계산(자른 교차 줄, 안쪽 다각형을 감는 팽팽한 줄), 자체 radiosity 풀이와 준-Newton 반복 | 절점 온도, 교환 열률 | 1.7e-14, 3.6e-14 | 1e-9 |
| `heat-participating-radiation-p1-square` | `participating_radiation.solve_conduction_radiation(method="p1")`, 회색 벽 정사각형의 전도와 복사(1000 K와 400 K) | `ElementTriP1`; 복사를 조밀 풀이로 소거, 조밀 Newton | 절점 온도, 입사 복사, 벽별 순복사 | 2.3e-16, 4.2e-16, 4.8e-16 | 1e-9 |
| `heat-participating-radiation-ordinates-square` | `participating_radiation.solve_conduction_radiation(method="discrete-ordinates")`, 같은 사례, 4 × 8 방향 | `ElementDG(ElementTriP1)`, 안쪽 변 양쪽 자취의 상류 플럭스; 복사를 조밀 풀이로 소거, 조밀 Newton | 절점 온도, 모서리 입사 복사, 벽별 순복사 | 5.7e-16, 1.6e-15, 1.5e-15 | 1e-9 |
| `heat-tet-p1-enclosure-radiation-spherical-shells` | `thermal3d.solve_steady_heat_3d(..., enclosure_radiation=)`, P1 사면체, 동심 두 구 껍질 틈을 건너는 회색 확산 복사 교환(안쪽 1100 K, 바깥쪽 320 K; 면 상수 radiosity, 정확한 접선의 Newton) | `ElementTetP1`, 같은 면에 `FacetBasis` 차수 5; galerkin 시야 인자 행렬을 공유 입력으로, 자체 radiosity 풀이와 준-Newton 반복 | 절점 온도, 교환 열률 | 4.0e-15, 1.4e-14 | 1e-9 |
| `heat-p1-conductivity-model` | `thermal.solve_steady_heat(..., thermal_conductivity=ThermalConductivityModel)`, P1, 요소 평균 온도에서 k = 10 exp(2e-3 (T - 300 K)), 왼쪽 변 Dirichlet, 오른쪽 대류, 원천(정확한 접선의 Newton) | `ElementTriP1`, 요소 평균의 P0 장으로 k, 자체 고정점 반복 | 절점 온도 | 7.8e-15 | 1e-9 |
| `heat-p1-conductivity-model-radiation` | 같음, 위 변 복사 | 같음, `FacetBasis` 차수 7, 복사 접선을 형식으로 | 절점 온도 | 1.9e-14 | 1e-9 |
| `heat-tet-p1-conductivity-model` | `thermal3d.solve_steady_heat_3d(..., thermal_conductivity=ThermalConductivityModel)`, P1 사면체, 사면체 평균 온도에서 k = 10 exp(2e-3 (T - 300 K)), x0 고정, x1 대류, 원천(정확한 접선의 Newton) | `ElementTetP1`, 평균의 P0 장으로 k, `FacetBasis` 차수 6, 자체 고정점 반복 | 절점 온도 | 2.0e-14 | 1e-9 |
| `heat-tet-p1-conductivity-model-radiation` | 같음, y1 복사 | 같음, 복사 접선을 형식으로 | 절점 온도 | 2.2e-14 | 1e-9 |
| `elasticity-p1-plane-strain-traction-plate` | `elasticity.solve_elasticity`, P1, 체적력, 상수·다항식 traction 변, 0이 아닌 규정 u_y | `ElementVector(ElementTriP1)`, 같은 변 위의 `FacetBasis` 7차 traction 하중 | 절점 변위, 요소 응력, 체적+traction 하중, 반력, 변형 에너지 | 5.8e-15, 6.1e-15, 2.9e-16, 4.8e-15, 2.2e-15 | 1e-9 |
| `elasticity-p1-plane-stress-traction-plate` | 같음, 평면응력 | 같음 | 같음 | 2.3e-14, 1.0e-14, 2.9e-16, 7.3e-15, 3.4e-16 | 1e-9 |
| `helmholtz-p1-abc-cylinder` | `assemble_stiffness`, `assemble_mass`, `assemble_boundary_mass`, `solve_dirichlet`, P1, 바깥 변의 흡수 항 `-(ik - 1/(2R)) B` | `ElementTriP1`, 같은 변 위의 `FacetBasis` 경계 질량 | 복소 산란장, 그 허수부, 경계 질량 B, 흡수 경계 위 \|u_s\|^2 적분 | 2.1e-15, 2.1e-15, 8.0e-16, 0 | 1e-9 |
| `heat-p2-reference-slab` | P1 | `ElementTriP2` | 꼭짓점 온도: P1 대 P2, P1 대 해석해, P2 대 해석해 | 3.7e-5, 3.6e-5, 1.5e-6 | 보고만 |
| `elasticity-p2-reference-cantilever` | P1, 평면응력 | `ElementVector(ElementTriP2)` | 끝단 처짐, P1 대 P2 | 1.7e-1 | 보고만 |

P2 행은 성긴 메시에서 요소 차수가 주는 예상된 차이(P1 삼각형은 굽힘에 뻣뻣함)를 보여 줄 뿐,
어느 도구의 정확도 주장도 아닙니다.

### Studio 3D 열 카드

`tests/simcase/test_crosscheck_skfem_thermal_steady3d.py`는 `simcase.run`으로 실행한
`thermal.steady3d`를 Studio 3D 열 카드 둘에서 scikit-fem과 비교합니다. 기준은 측정 전에
정했습니다. 카드 1("Via in a layer stack")에는 해석해가 없고, 카드 2("Copper via through a slab")에는
정확해가 있으며 다른 시험에서 판정합니다. 자세한 내용과 전체 표:
[3D 정상 열, 독립 참조](packages/simcase/thermal_steady3d.md#독립-참조-studio-3d-카드의-scikit-fem-비교).

| 검사 | 비교 | 기준 | 결과 |
|---|---|---|---|
| X1 | 같은 메시: 우리 카드 1(40 µm)과 카드 2(0.1 m) 메시 위 scikit-fem `ElementTetP1`, 노드 T와 고정 온도 열전달률 | 1e-9 | 통과(2.4e-12 이하) |
| G0 | 참조 자체 확인: scikit-fem 자체 텐서 격자 위 `ElementTetP2`, L1에서 L2로 | 2e-3 | 통과(1.9e-3 이하) |
| G3 | 카드 1의 `z0` 열 균형(4 W) | 1e-9 | 통과(1.5e-13 이하) |
| G4 | 카드 1 위층 평균 상승이 1D Voigt와 Reuss 한계 사이 | 닫힌 식 | 통과 |
| G1 | 카드 1, h = 10 µm에서 참조와의 차이 | 1e-2 | **미달**(1.7e-2에서 4.0e-2). 이제 보고만 |
| G2 | 카드 1 차이 비 e(10 µm) / e(40 µm) | 0.5 | 네 비교량 중 하나 **미달**(0.73). 이제 보고만 |
| X2′ | 산화막과 비아를 3.4, 2.4, 1.7 µm로 세분화한 카드 1: e(1.7 µm)와 e(1.7) / e(3.4) | 1e-2, 0.5 | 네 비교량 중 셋 **미달**(1.2e-2에서 1.3e-2, 0.62에서 0.65). 시험은 뺌 |
| X1(등급) | 같은 메시: 비아에서 등급을 준 우리 카드 1 메시(near 2 µm, far 40 µm, 거리 200 µm, 사면체 34,767개) 위 scikit-fem `ElementTetP1`, 노드 T와 `z0` 열전달률 | 1e-9 | 통과(1.5e-14 이하) |
| X3 D1 | 비아에서 등급을 준 카드 1(near 1.5 µm): 참조와의 차이, q1–q4 | 1e-2(프로토타입 측정 뒤에 고른 보호선) | 통과(7.1e-3 이하) |
| X3 D2 | 같은 카드, near 2, 1.5, 1 µm: q1–q4에서 차이가 엄격히 감소; e(1 µm) / e(2 µm) | 감소; 0.6(프로토타입 측정 뒤에 고른 보호선) | 통과(감소; 0.49에서 0.55) |
| R0(스터디, 한 번 실행) | 한 단계 더 고운 참조: (L3 − L2) / L3, q1–q4 | 1e-3 | 통과(5.3e-4에서 6.7e-4) |

G1과 G2가 실패한 이유는 카드의 메시가 10 µm 산화막을 사면체 한두 층으로만 풀기 때문입니다.
같은 메시 비교(X1)가 풀이기 문제를 배제합니다. X2′가 실패한 이유는 비아 옆 Si가 40 µm로 남기 때문입니다.

### 3D 줄 가열과 과도 열

`tests/simcase/test_crosscheck_skfem_joule_transient3d.py`는 `simcase.run`으로 실행한
`joule.steady3d`와 `thermal.transient3d`를 같은 메시 위 scikit-fem P1과 비교합니다. 기준은 측정
전에 정했습니다. scikit-fem이 강성, 일관 질량, 하중, 대류 면 항을 직접 조립하고, 후방 오일러는
시험이 직접 실행합니다. 계수는 문서에서 독립적으로 분류하고, 디리클레 노드와 면은 좌표로
찾습니다. 종류 층의 코드 대 코드 검사이며 수렴 근거가 아닙니다. 해석 검사는
`test_joule_steady3d.py`와 `test_thermal_transient3d.py`에 있습니다.

| 경우 | 비교 | 기준 | 결과 |
|---|---|---|---|
| XJ1 | `joule.steady3d`, 0.1 m 카드 2, σ 100 / 1 S/m, z1 대류: 노드 V, 사면체별 σ\|∇V\|², 노드 T, 단자 전류, z0 반력 열전달률과 z1 대류 열전달률 | 1e-9 | 통과(6.1e-12 이하) |
| XJ2 | `joule.steady3d`, 0.8 mm의 직렬 세 층: 대류 없이 같은 양 | 1e-9 | 통과(2.2e-12 이하) |
| XJ3 | `joule.steady3d`, z1으로 500 W/m²가 들어오는 XJ2 적층: XJ2의 양과 q A에 대한 적용 열유속 열전달률 | 1e-9 | 통과(5.4e-12 이하) |
| XT1 | `thermal.transient3d`, 40 µm 카드 1, z0 300 K, `Si (top)` 펄스: T 이력 전체, 저장 열, 구간별 발생 열전달률과 z0 반력 열전달률 | 1e-9 | 통과(8.5e-15 이하) |
| XT2 | `thermal.transient3d`, 단열 카드 1, 균일 상승 펄스: T 이력, 저장 열, 구간별 발생 열전달률 | 1e-9 | 통과(1.2e-12 이하) |
| XT3 | `thermal.transient3d`, 40 µm 카드 1, z0 300 K, z1 유입 열유속, x1 대류, XT1의 펄스: T 이력, 저장 열, 구간별 발생·열유속·대류·z0 반력 열전달률 | 1e-9 | 통과(8.0e-15 이하) |
| XT4 | `thermal.transient3d`, 0.8 mm 세 층 적층(extrude 경로), 고정 면 없음, z1 대류, z0 유입 열유속, core 펄스: 반력 없이 같은 양 | 1e-9 | 통과(4.2e-15 이하) |
| XT5 | `thermal.transient3d`, 0.1 m 카드 2(builder 경로), z0 300 K, z1 대류, 두 구간은 켜지고 두 구간은 꺼진 비아 열원: T 이력, 저장 열, 구간별 발생·대류 열전달률, 하한 항이 있는 z0 반력 | 1e-9, 반력 max(1e-9 · 최대 발생 열, 10 ε S) | 통과(3.0e-14 이하, 반력은 허용치의 5.3e-3) |

가장 큰 상승에 대한 이력 차이는 보고만 합니다: 2.3e-14(XT1), 1.2e-10(XT2), 2.1e-14(XT3),
5.6e-13(XT4), 4.1e-8(XT5, 300 K 위의 약 1e-4 K 상승). XT3과 XT4는 XT1과 XT2 뒤, 측정 전에 등록했습니다. 열유속 열전달률은 바깥쪽이
양수이므로 유입 열유속은 음수입니다. XT1과 XT3의 z0 반력 열전달률은 구간마다 |ΔR| ≤ max(1e-9 ×
등록한 척도, 10 ε S)로 판정합니다. S는 고정 노드 행에서 잔차 항들의 절댓값 합입니다. 반력은 큰
열용량 항 M/dt · T의 작은 차이이므로, 비만 쓰는 기준은 반올림 하한보다 낮아질 수 있습니다.
joule.transient3d 경우에서 그런 일이 있었습니다. 여기서는 하한이 아무것도 바꾸지 않으며, 둘 다
허용치의 약 5e-6을 씁니다.

### 3D 정전기

`tests/galerkin/test_crosscheck_skfem_electrostatics3d.py`는
`galerkin.electrostatics3d.capacitance_matrix_3d`를 같은 메시의 scikit-fem `ElementTetP1`과
비교합니다. 메시는 meshloom의 중첩 구(0.5, 0.75, 1.0) m를 h = 0.1로 나눈 것이고, 안쪽 틈은
eps 2, 바깥 틈은 eps 5이며, 안쪽 구와 가운데 구가 도체이고 바깥 구가 접지입니다. 임계값은
측정 전에 정했습니다. scikit-fem은 영역 이름과 메시 생성기의 태그와 무관하게, 각 사면체의 eps를
무게중심 반지름으로 분류하고 각 구의 노드를 반지름으로 찾습니다. 그런 다음 `condense`로 전위를
고정하고 도체마다 반력을 합합니다. 코드 대 코드 검사이며, 해석해 근거는 `test_electrostatics3d.py`와
`test_electrostatics3d_main.py`에 있습니다([3D 정전기](packages/galerkin/electrostatics_3d.md#검증)).

| 검사 | 비교 | 게이트 | 결과 |
|---|---|---|---|
| EC5 | 2 × 2 정전용량 행렬: 최대 차이 / 최대 \|C\| | 1e-9 | 통과(2.1e-16) |

### 준정전 해석

`tests/galerkin/test_crosscheck_skfem_electroquasistatic.py`는 `galerkin.electroquasistatic`과
`galerkin.electroquasistatic3d`를 같은 메시의 scikit-fem P1 행렬과 비교합니다. 두 판 사이, `eps_r` 2와 1e-11 S/m인 물질 안에
4와 1e-14 S/m인 덩어리가 있습니다. scikit-fem은 자기 셀 무게중심으로 재료를 나누고 절점 전위로 풀며, 긴 실행은 SciPy의
Radau로 적분합니다. 임계값은 측정 전에 정했습니다. 전도도 비는 1e3까지만입니다. 구리와 절연체의 비에서는 절점 전위가 답을
잃습니다([준정전 해석](packages/galerkin/electroquasistatic.md#검증)).

| 검사 | 비교 | 게이트 | 결과, 2D; 3D |
|---|---|---|---|
| C9 | 한 주파수의 전위, 1 V 구동 | 1e-9 V | 통과(1.2e-15; 3.5e-15) |
| C9 | 어드미턴스, 상대 차 | 1e-9 | 통과(3.7e-15; 9.8e-15) |
| C9 | 후진 Euler 한 걸음 뒤의 전위 | 1e-10 V | 통과(2.4e-15; 1.9e-15) |
| C9 | 이완 시간 두 배 뒤의 전위, 320걸음 | 1e-5 V | 통과(4.0e-8; 2.9e-8) |

### 3D 정자기

`tests/galerkin/test_crosscheck_skfem_magnetostatics3d.py`는 같은 메시에서
`galerkin.magnetostatics3d.solve_magnetostatics_3d`를 scikit-fem `ElementTetN0`과 비교합니다.
사례는 모든 면이 자속 벽인 Kuhn 상자(n = 8) 안의 T1 토로이드 원천(`T = psi / (2 pi r) phi_hat`)입니다.
scikit-fem은 자체 요소와 구적, 그리고 다른 게이지(트리–코트리 분할 대신 모든 자유 변에
`eps M`, eps = 1e-10 nu / (1.4 m)^2)를 쓰고, 원천 형식도 `(curl T_h, v)` 대신 `(T_h, curl v)`입니다.
T의 변 보간은 scikit-fem 자신의 변을 따라 계산합니다. 1e-6 기준은 측정 전에 정했습니다. 이것은
코드 대 코드 확인이고, 해석적 근거는 `test_magnetostatics3d.py`에 있습니다
([3D 정자기](packages/galerkin/magnetostatics_3d.md#검증)).

| 사례 | 비교 | 기준 | 결과 |
|---|---|---|---|
| T1 토로이드, n = 8 | 인덕턴스(쇄교, 에너지); 사면체별 B | 1e-6 | 통과(≤ 4.6e-12) |

### 3D 와전류

`tests/galerkin/test_crosscheck_skfem_eddy_current3d.py`는 같은 메시에서
`galerkin.eddy_current3d.solve_eddy_current_3d`를 scikit-fem `ElementTetN0`과 비교합니다. 사례 E2는 반지름 3a의
완전 도체 귀로 안에 있는 둥근 도선(a = 10 mm, 5.8e7 S/m)을 a/delta = 3에서 끝 벽 위 단자 사이 1 V로 구동합니다.
scikit-fem은 자기 직류 전위(도선 안 `ElementTetP1`, 단자는 좌표로 찾음)를 따로 계산하고, 같은 A*–V 계를 자체
구적으로 조립하며, 게이지는 공기 트리 대신 공기 변에 `eps M`(eps = 1e-10 nu / b^2)으로 고정합니다. 1e-6 기준은
측정 전에 정했습니다. 이것은 코드 대 코드 확인이고 해석적 근거는 `test_eddy_current3d.py`에 있습니다
([3D 와전류](packages/galerkin/eddy_current_3d.md#검증)).

| 사례 | 비교 | 기준 | 결과 |
|---|---|---|---|
| E2 도선, a/delta = 3, s = 1 | 저항, 리액턴스, 손실 | 1e-6 | 통과(≤ 1.5e-11) |

### 하중이 있는 3D 고체역학

`tests/simcase/test_crosscheck_skfem_mechanics_elasticity3d.py`는 `simcase.run`으로 실행한
`mechanics.elasticity3d`를 같은 메시 위 scikit-fem `ElementVector(ElementTetP1)`과 비교합니다.
대상은 40 µm의 3D 보기 카드 "Via in a layer stack"이고 `z0`을 고정합니다. 기준은 측정 전에
정했습니다. scikit-fem이 강성과 하중을 직접 조립합니다. 사면체마다 E와 ν는 중심점을 카드의 층과
비아 상자에 대어 정합니다. 하중 면과 고정 노드는 좌표로 찾고, 압력은 −p n으로 직접 적습니다. 종류
층의 코드 대 코드 검사이며 수렴 근거가 아닙니다. 해석 검사와 수렴 사다리는
`test_mechanics_elasticity3d.py`에 있습니다.

| 경우 | 비교 | 기준 | 결과 |
|---|---|---|---|
| 견인력 | x1에 (1, 0.3, −0.2) MPa: 노드 u, 모든 사면체의 응력, 노드 반력, z0 반력 | 1e-9 | 통과(5.8e-15 이하) |
| 압력 | x1에 게이지 압력 2 MPa: 같은 양 | 1e-9 | 통과(7.1e-15 이하) |
| 체적력 | (0, 0, −1e9) N/m³: 같은 양 | 1e-9 | 통과(4.5e-15 이하) |

### 3D 구조 모드

`tests/simcase/test_crosscheck_skfem_mechanics_modes3d.py`는 `simcase.run`으로 실행한 `mechanics.modes3d`를
같은 메시 위 scikit-fem `ElementVector(ElementTetP1)`과 그 일관 질량으로 비교합니다. 대상은 40 µm의 3D 보기 카드
"Via in a layer stack", `z0` 고정, 여섯 모드입니다. 기준은 측정 전에 정했습니다. 사면체마다 E, ν, ρ는 중심점을
카드의 층과 비아 상자에 대어 정하고, 고정 노드는 좌표로 찾습니다. 형상의 부호와 반복 진동수 안의 기저는 임의이므로
형상은 같은 진동수 군집(상대 간격 1e-6 미만)마다 비교합니다. 코드 대 코드 검사이며, 수렴 근거는
`test_mechanics_modes3d.py`에 있습니다.

| 검사 | 비교 | 기준 | 결과 |
|---|---|---|---|
| 진동수 | 가장 낮은 여섯, scikit-fem 행렬의 scipy dense `eigh`와 | 1e-9 | 통과(5.8e-14) |
| 정규 직교 | scikit-fem 질량 행렬 아래 우리 형상: 최대 \|ΦᵀMΦ − I\| | 1e-10 | 통과(1.3e-15) |
| 부분 공간 | 군집마다 1 − Φ_refᵀ M Φ의 최소 특이값 | 1e-8 | 통과(5.6e-16) |
| 평형 | 모드마다 scikit-fem의 K, M으로 \|Kφ − λMφ\| / \|λMφ\| | 1e-8 | 통과(6.2e-12) |

### 메시한 3D 구성 요소의 공동 모드

`tests/simcase/test_crosscheck_skfem_cavity3d_mesh_route.py`는 `mesh.element_size`로 메시한 `3d` 구성 요소에서
`simcase.run`으로 실행한 `em.cavity3d`를 같은 메시 위 scikit-fem 최저차 Nédélec 요소(`ElementTetN0`)와 비교합니다.
대상은 0.24 m의 단위 정육면체로, (a) 모든 벽이 PEC인 빈 공동과 (b) 아래 절반에 ε_r = 4 슬랩이 있는 공동입니다.
scikit-fem이 curl-curl 강성과 ε 가중 질량을 직접 조립하며, ε는 사면체 중심점으로, PEC 변은 자신의 경계 면으로
정합니다. 행렬 쌍을 dense로 풀고, 기울기 영공간(그 크기는 내부 절점 수와 같아야 함)을 버린 뒤, 문서의 목표에
가장 가까운 모드를 남깁니다. 코드 대 코드 검사이며, 이 경로의 해석적 수렴은 main에서 판정합니다
(`test_cavity3d_mesh_route_main.py`).

| 경우 | 비교 | 기준 | 결과 |
|---|---|---|---|
| (a) 빈 PEC 정육면체 | 목표에 가장 가까운 k² 다섯 | 1e-9 | 통과(5.5e-14) |
| (b) 슬랩을 넣은 정육면체 | 목표에 가장 가까운 k² 여섯 | 1e-9 | 통과(9.8e-14) |

### 3D 유체의 음압과 음향 모드

`tests/simcase/test_crosscheck_skfem_acoustics3d_documents.py`는 `simcase.run`으로 실행한 `acoustics.pressure3d`와
`acoustics.modes3d`를, 같은 50 mm 메시에서 scikit-fem `ElementTetP1`이 스스로 조립한 강성 ∫(1/ρ)∇p·∇q, 질량
∫pq/(ρc²), 임피던스 면 질량과 속도 하중으로 비교합니다(공기, c = 343 m/s, ρ = 1.2 kg/m³). 기준은 측정 전에
정했습니다. 관 예제(z0에 속도 1 mm/s, z1에 Z = ρc, 200·343 Hz)는 scikit-fem 행렬로 풀고, 강체 0.5 × 0.4 × 0.3 m
상자의 가장 낮은 고유쌍 일곱은 dense `eigh`로 구합니다. 코드 대 코드 검사이며, 해석해 수렴 근거는
`test_acoustics3d_documents.py`에 있습니다([3D 음향](packages/simcase/acoustics3d.md#검증)).

| 검사 | 비교 | 기준 | 결과 |
|---|---|---|---|
| 관 압력 | 두 주파수에서 max \|p_ref − p\| / max \|p\| | 1e-9 | 통과(1.0e-14) |
| 상자 주파수 | 가장 낮은 일곱 중 0이 아닌 여섯, 상대 | 1e-9 | 통과(7.7e-15) |
| 상자 모드 | 모드마다 1 − scikit-fem 모드와의 질량 가중 코사인 | 1e-8 | 통과(3.1e-15) |

## 요소 정의

[symfem](https://github.com/mscroggs/symfem)은 유한요소를 정의 그대로 만들고 정확한 유리수
연산(sympy)으로 적분합니다. DefElement가 다른 라이브러리를 검증할 때 쓰는 기준입니다.
`test_crosscheck_symfem_elements.py`는 유리수 좌표와 뒤섞은 절점 번호를 쓴 작은 메시 두 개에서
galerkin의 요소 정의와 요소 행렬을 symfem과 비교합니다. 삼각형 6개(둔각·가는·시계 방향 삼각형
포함)와, 내부 변 하나를 둘러싼 사면체 4개입니다. 엔진은 symfem을 import하지 않습니다
(`test_independence.py`).

먼저 두 코드와 독립적으로 관례를 정확히 확인합니다. 각 셀의 꼭짓점을 전역 절점 번호 오름차순으로
symfem에 넘기고, symfem Nedelec 함수 각각을 셀의 각 변을 따라 낮은 번호에서 높은 번호 방향으로
선적분한 순환을 여기서 sympy로 계산합니다. 결과가 단위 행렬이므로 symfem의 자유도는 부호나
스케일 변환 없이 galerkin의 자유도(단위 접선 순환, 낮은 절점 번호 → 높은 번호)와 같습니다.
P1 함수는 꼭짓점에서 크로네커 델타와 같습니다. 두 확인 모두 정확한 값(기준 0)입니다. 시험은
galerkin의 전역 변이 낮은 번호에서 높은 번호로 향하는지, 두 지역 방향이 모두 나오는지도
확인합니다.

그다음 전역 행렬을 항목별로 비교합니다(상대 기준 `1e-12`. float64와 정확한 유리수의 차이는
약 `1e-16`). 방향 규칙의 부호 반전, 잘못된 질량 스케일, P1 질량 한 항목의 `1e-7` 변경은 각각
이 시험에서 실패합니다.

| 사례 | 관측량(galerkin API) | 차이 | 기준 |
|---|---|---|---|
| `elements-p1-nedelec-triangles` | 변 순환 - 단위 행렬, P1 꼭짓점 값 - 델타 | 0, 0 | 정확 |
| | P1 기울기(`postprocess.element_gradient`), 강성, 질량 | 1.1e-16, 9.8e-17, 1.0e-16 | 1e-12 |
| | 중심의 Nedelec 값(`edge.eval_edge_field`), curl-curl, 질량, 변 x P1 기울기 결합 | 1.7e-16, 3.6e-16, 1.1e-16, 1.6e-16 | 1e-12 |
| `elements-p1-nedelec-tetrahedra` | 변 순환 - 단위 행렬, P1 꼭짓점 값 - 델타 | 0, 0 | 정확 |
| | P1 기울기(`assembly3d.tet_gradients`), 강성, 질량 | 2.0e-16, 1.6e-16, 7.8e-17 | 1e-12 |
| | 중심의 Nedelec 값(`edge3d.eval_edge_field_3d`), curl-curl, 질량, 변 x P1 기울기 결합 | 2.3e-16, 1.0e-16, 1.2e-16, 1.5e-16 | 1e-12 |
| `elements-p1-load-boundary-mass-triangles` | 변 밖 꼭짓점 함수를 변을 따라 적분한 값 | 0 | 정확 |
| | P1 하중(`assembly.assemble_load`), 삼각형별 상수 원천, 아핀 원천의 셀 평균 대비, 아핀 하중의 합 | 1.6e-16, 2.8e-16, 1.3e-16 | 1e-12 |
| | P1 하중, 아핀 원천의 정확한 하중 대비(한 점 구적 오차) | 2.1e-1 | 보고만 |
| | P1 경계 질량(`assembly.assemble_boundary_mass`), 변별 계수 | 2.0e-16 | 1e-12 |

하중과 경계 질량 사례는 삼각형 메시를 씁니다. galerkin의 하중은 한 점 중심 구적을 쓰며, 이
규칙은 삼각형마다 상수인 원천에서 정확하므로 그 하중은 행렬과 같은 기준으로 비교합니다. 아핀
원천에서는 정확하지 않으므로, 하중은 원천의 셀 평균(중심 값과 같음)에 대한 정확한 하중과, 하중의
합은 원천의 정확한 적분과 비교해 기준을 적용합니다. 아핀 원천 자체의 정확한 하중과의 차이는 구적
규칙의 오차이므로 기준 없이 보고만 합니다. 경계 질량은 모든 경계 변과 내부 변 하나에서, 변마다
다른 계수를 주고 한 변씩 걸러 높은 번호에서 낮은 번호 순으로 넘겨 계산합니다. 기준은 그 변을 가진
삼각형의 symfem P1 함수 자취를 변을 따라 적분합니다. 하중의 `1/3` 가중치를 상대 `1e-6` 바꾸기,
원천을 중심 대신 첫 꼭짓점에서 표본하기, 경계 질량 비대각 항을 `1e-9` 바꾸기는 각각 이 시험에서
실패합니다.

symfem 2025.12.0, sympy 1.14.0으로 로컬 Linux에서 실행한 값입니다. 기호 적분은 코어 하나에서
약 20초 걸립니다.

### 계수

`test_crosscheck_symfem_coefficients.py`는 같은 메시와 관례로 조립이 계수를 어떻게 적용하는지
확인합니다. 셀마다 정확한 계수를 하나씩 줍니다. 스칼라, 대칭이 아닌 텐서(각 함수가 텐서의 어느
쪽에 붙는지 정합니다. `grad phi_i . (C grad phi_j)`, `W_e . (C W_f)`), 복소 스칼라, 복소 텐서입니다.
symfem이 셀마다 기저 성분을 한 번 정확히 적분하고, 기준값은 이를 정확한 계수와 곱해 더합니다.
공개 함수가 받는 계수 형태마다 두 번 비교합니다. 공개 함수로 한 번, `galerkin.core.kernels`와
`core.forms.matrix`로 한 번이라서, 둘 중 어느 쪽이 다른 쪽을 쓰든 이 확인은 영향을 받지 않습니다.
기준은 위와 같은 `1e-12`이고, 계수는 float64로 한 번 반올림됩니다. 변 x 기울기 결합의 텐서를
전치하거나 질량 계수의 허수부를 버리면 각각 실패합니다.

| 사례 | 행렬 | 계수 형태 | 최대 차이 | 기준 |
|---|---|---|---|---|
| `elements-coefficients-triangles` | P1 강성 | 셀별, 텐서, 복소 셀별, 복소 텐서 | 1.8e-16 | 1e-12 |
| | P1 질량, Nedelec curl-curl | 셀별, 복소 셀별 | 1.7e-17, 5.3e-16 | 1e-12 |
| | Nedelec 질량, 변 x P1 기울기 결합 | 셀별, 텐서, 복소 셀별, 복소 텐서 | 2.1e-16, 2.1e-16 | 1e-12 |
| `elements-coefficients-tetrahedra` | P1 강성 | 셀별, 텐서 | 3.0e-16 | 1e-12 |
| | P1 질량, Nedelec curl-curl, Nedelec 질량, 변 x P1 기울기 결합 | 셀별 | 6.8e-17, 1.8e-16, 1.1e-16, 2.7e-16 | 1e-12 |

공개 경로와 core 경로의 차이는 같았습니다. 3D 함수는 실수 스칼라 계수만 받으므로(P1 강성은
텐서도 받음) 3D 복소 계수는 비교하지 않습니다. 같은 로컬 실행이고 약 20초 걸립니다.

## 사례 추가

1. 같은 문제를 galerkin 공개 API와 레퍼런스 도구로 풉니다.
2. 맞출 수 있는 것은 모두 맞추고 `matched`에 적으며, 남은 차이는 모두 `not_matched`에 적습니다.
3. 피적분이 요소 위에서 다항식이 아니면(1/r이 있는 축대칭 둘레 항, 곡선 요소 사상, 해에 따라 변하는 계수)
   두 쪽이 같은 구적을 써야만 같은 이산 문제를 풉니다. 그런 항마다 구적 규칙을 값을 보기 전에 등록하고
   `matched`에 적습니다. 바닥값과 값을 비교하기 전에 두 쪽의 구적 점 배열(요소 꼭짓점을 정준 순서로 놓은 뒤
   점마다 r 또는 x, z 또는 y, 가중치; 해 값은 넣지 않음)을 대조하고 최대 차이를 기록합니다. 점 배열이 다르면
   다른 이산화 비교로 보고 기준 없이 보고합니다.
4. 같은 이산화의 관측량에만 `SAME = 1e-9` 기준을 두고, 나머지는 `gate=None`으로 보고합니다.
5. 새 도구라면 `galerkin[crosscheck]`, CI 고정 버전, 라이선스 목록,
   [제3자 소프트웨어](third-party.md)에 추가합니다.
6. 이 표를 영어·한국어로 함께 고칩니다.

## 저장값 비교

도구를 실행하지 않는 비교는 [저장 레퍼런스 값](stored-reference-values.md) 형식을 씁니다.
현재 scikit-fem·symfem은 live이고 NGSolve와 modesolver는 stored 방식입니다. 새 저장 도구와 기록은 함께 추가합니다.

| 사례 | OpenPhysics | modesolver 3.0.2 | 1.55 um 관측량 | 차이 | 기준 |
|---|---|---|---|---|---|
| `soi_strip_modes` | `simcase` 벡터 `em.modes2d`, 변·절점 유한요소, 모든 길이를 절반으로 줄인 `soi_strip` 메시 | 벡터 유한차분, 균일 격자 h = 0.01, 0.005, 0.0025 um, Richardson 외삽 | TE0 n_eff, TE0 n_g, TM0 n_eff | 3.6e-4, 7.8e-4, 1.3e-4 | 보고만 |

기록은 `tests/simcase/reference_values/modesolver/soi_strip_modes.json`입니다. 두 도구는 형상, PEC 창,
파장, physmat 재료 굴절률이 같고 이산화·경계면 처리·고유값 풀이가 다릅니다. TE0 n_eff는 서로 반대쪽에서
수렴합니다. 유한차분은 가장 촘촘한 격자에서 2.44856까지 내려오고 유한요소는 2.44634까지 올라가며, 두
외삽값 2.44670과 2.44755는 그 사이에 있습니다. 예제 메시 그대로에서는 TE0 차이가 2.6e-3입니다.
modesolver는 PyPI 배포가 없고 가장 촘촘한 격자에서 풀이당 약 5분·7.8 GB가 들어 CI에서 돌리지 않습니다.

흡수 scalar·vector 도파관도 scikit-fem 12.0.2의 복소 조립·밀집 QZ와
비교합니다. 복소 굴절률과 허수부에 각각 상대차 1e-9 기준을 유지합니다.
해석해·메시/창 수렴·단위는 [흡수 모드](packages/simcase/lossy_modes.md)에 있습니다.
