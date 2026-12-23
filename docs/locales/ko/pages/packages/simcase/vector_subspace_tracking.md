# 벡터 파장 sweep의 선택형 부분공간 추적

[English](../../../../../packages/simcase/vector_subspace_tracking.md) | **한국어**

기본 벡터 sweep 추적기(`electric-l2-assignment-v1`, [개요](overview.md) 참고)는 개별
모드를 따라가며 원형 광섬유의 두 HE11 편광처럼 근축퇴 상대가 있으면 거절합니다.
`electric-l2-subspace-v1`은 명시적으로 선택하는 방법으로, 가까운 모드들이 이루는 고립
군집의 **span**을 추적합니다. Python, CLI, Studio에서 쓸 수 있습니다.

```bash
python -m simcase example vector_fiber_subspace_sweep -o fiber_pair.json
python -m simcase run fiber_pair.json -o fiber_pair_results
```

```json
"study": {"type": "sweep", "parameter": "physics.em1.vacuum_wavelength",
          "values": {"unit": "um", "values": [1.5, 1.525, 1.55, 1.575, 1.6]},
          "tracking": {"method": "electric-l2-subspace-v1",
                       "cluster_span_tolerance": 1e-4, "cluster_gap_threshold": 1e-3}}
```

기본 추적기의 sweep 규칙은 그대로 적용됩니다. 벡터 physics 항목 하나, 유한하고 양수이며
엄격히 단조인 파장 3개 이상, 고정 메시, 구간 전체를 덮는 보수적 `effective_index_threshold`가 필요합니다.

## 설정

| 설정 | 기본값 | 의미 |
|---|---|---|
| `method` | `electric-l2-assignment-v1` | `electric-l2-subspace-v1`이면 이 추적기 |
| `cluster_span_tolerance` | 필수 | 한 군집의 최대 절대 n_eff 폭. 이보다 가까운 이웃은 합칩니다 |
| `cluster_gap_threshold` | 필수 | 이웃 후보 모두와의 최소 절대 n_eff 간격. `cluster_span_tolerance`보다 커야 합니다 |
| `search_mode_count` | `max(2*mode_count, mode_count+4)` | 유도 후보 한도. `mode_count`보다 큰 정수 |
| `mode_tracking_threshold` | `0.8` | 각 군집에서 **가장 작은** 주값 제곱의 하한 |
| `mode_tracking_margin_threshold` | `0.1` | 대안 완전 군집 할당의 최소 점수 손실 |

두 n_eff 임계값에는 기본값이 없습니다. 모든 도파로·메시·구간에 맞는 값이 없기 때문입니다.
`degeneracy_tolerance`는 기본 방법의 설정이며 이 방법과 함께 쓰면 거절합니다.

## 추적 대상

각 파장에서 유도 후보를 n_eff 내림차순으로 놓고, 이웃 간격이 `cluster_span_tolerance` 이하이면
같은 군집으로 묶습니다. `mode_count`는 **벡터 개수**입니다. 처음 `mode_count`개 후보는 완전한
군집들로만 이루어져야 하며, 군집 구성원 하나만 고르는 일은 없습니다.

선택 군집은 다음을 모두 만족할 때만 받아들입니다.

- 폭이 `cluster_span_tolerance` 이하. 이보다 넓은 근접 이웃 사슬은 나누거나 합치지 않고 거절합니다.
- 이웃 후보와의 간격이 각각 `cluster_gap_threshold`보다 큼.
- 아래쪽에 **lower guard** 후보가 관측됨. 없으면 탐색 경계가 미확정이므로 후보 한도를 다 쓰지
  않았어도 실패합니다. 예제 광섬유에서는 HE11 쌍 아래에 TE01/TM01/HE21 계열이 관측돼야 하며,
  기본 모드만 있는 구간은 거절합니다.

각 군집의 원시 장 `U`를 고정 메시(커널의 마이크로미터)의 전기장 L2 metric `W = diag(M_edge, M_node)`로
백색화합니다. `G = U^H W U`이면 frame `Q = U G^(-1/2)`는 `Q^H W Q = I`를 만족합니다. Gram
행렬이 rank 부족이거나 조건수가 1e6을 넘으면 실패하며 pseudoinverse는 쓰지 않습니다
([수치 안전장치](#수치-안전장치) 참고).

이전 frame `P`와의 교차 Gram `P^H W Q = L diag(sigma) V^H`가 주각의 코사인을 줍니다. 같은
rank 군집끼리 군집별 `sigma^2` 평균의 합이 최대인 전역 일대일 할당으로 짝짓습니다. 짝은 가장
작은 `sigma^2`가 `mode_tracking_threshold` 이상이어야 하므로, 평균이 높아도 한 방향을 잃으면 실패합니다.
각 짝의 margin은 그 짝을 뺀 최선의 완전 할당이 잃는 점수이며, 대안이 없으면 `null`입니다.
구성원을 잃거나 얻은 군집, 이웃과 합쳐지거나 나뉜 군집은 파장·군집·원인과 함께 실패하며,
성공한 부분 sweep은 반환하지 않습니다.

frame은 가장 가까운 unitary 회전 `R = V L^H`로 이전 frame에 정렬하므로 `P^H W (Q R)`은
Hermitian 양의 준정부호입니다. 시작 지점의 방향은 임의입니다. 구성원이 하나인 군집에서는
점수가 기본 추적기의 정규화 overlap 제곱과 같고 `R`은 그 위상 인자입니다.

## 결과

`run`은 `SubspaceSweepResult`를 반환합니다. 서로 다른 세 대상을 구분합니다.

| 대상 | 접근 | 의미 |
|---|---|---|
| 원시 고유쌍 | `effective_index`, `vector_fields` | 솔버 고유장(SI, exp(−iωt)). 보통의 max-centroid 정규화. 열은 시작 군집 순서이고 구성원은 **각 지점에서** n_eff 내림차순. 구성원 열은 분지 식별자가 아닙니다. |
| 군집 | `cluster_ids`, `cluster_ranks`, `cluster_offsets` | 일정한 rank와 열 범위 |
| 운반 frame | `frame_transforms`, `frame_fields(i)` | 블록 대각 `T`, `frame = raw @ T`. 커널의 마이크로미터 메시에서 전기장 L2 정규직교. **고유모드가 아닙니다.** |

군집 값:

- `mean_effective_index`: 군집별 원시 n_eff 평균, 모양 (지점, 군집).
- `mean_group_index`: 기본 추적기와 같은 2차 유한차분으로 구한
  `n_bar - lambda * d(n_bar)/d(lambda)`. 군집 평균 굴절률의 미분이며, 어떤 frame 열의
  군굴절률도 아니고 출력 가중 평균도 아닙니다. rank 1이면 보통의 군굴절률입니다
  (`singleton_group_index()`).
- `group_index()`는 `None`을 반환합니다. 열별 군굴절률은 없습니다.
- `subspace_density(i, cluster_id)`: 삼각형 중심에서 frame 전체의 `sum_j |F_j|^2`를 최댓값으로
  나눈 값. frame의 unitary 변환에 불변입니다. 전자기 에너지 밀도나 편광 모드가 아닙니다.

`summary.json`은 `field_representation="vector-subspace-edge-nodal-v2"`를 쓰며 `clusters`,
`effective_index`(원시 열), `mean_effective_index`, `mean_group_index`, `mode_tracking`(설정은 위
이름, 이름이 바뀐 증거 키는 `minimum_principal_squared` 하나)을 담습니다. 지점·군집별
추적 근거에는 후보 순위, 폭, 위/아래 간격, guard 순위, Gram 조건수, 확정된 frame의 정규직교 결함, 모든 주값 제곱,
점수, margin, 최대 각의 sine이 있습니다. `group_index` 키는 없으므로 기본 구성을 읽는
소비자가 원시 구성원 열을 분지로 오해할 수 없습니다.

`fields.npz`(`allow_pickle=False`로 읽힘)는 메시(미터 단위 `node_coordinates`),
`vacuum_wavelength`(m), `cluster_ids`, `cluster_offsets`, `effective_index`(원시 열), `edges`,
`unnormalized_electric_field_line_integral`(m), `unnormalized_electric_field_z`,
`unnormalized_electric_field`, `frame_transform`(지점 x 벡터 x 벡터, 복소), `mean_effective_index`,
`mean_group_index`, `mode_tracking_json`을 담습니다. `save_fields=false`이면 이 파일을 쓰지 않습니다. `save`와 CLI는
이미 있는 출력 경로를 거절하므로 새 metadata가 이전 실행의 장과 섞이지 않습니다. 두 파일은
배치 `field_layout="em-modes2d-subspace-raw-v2"`를 기록합니다. 원시 구성원 열은 추적한 모드가
아니므로 `simcase.export`는 이 배치를 거절하며 VTU 내보내기는 보류 중입니다(형식 0.2 배치
`em-modes2d-subspace-raw-v1`은 이름을 밝혀 거절). 대신 `fields.npz`의 원시 장 배열과
`frame_transform`을 읽으세요. 같은 이유로 subspace sweep은 [추적 결과](overview.md#모드-후처리)의 모드별
`unnormalized_mode_power`/`confinement_factor`/`unnormalized_field_overlap`/`coupling_efficiency` 배열을 저장하지
않습니다. 프레임 열은 군 안의 임의 유니터리 혼합입니다.

커널 기준틀의 `simcase.physics_em_modes2d.vector_pencil_residuals(mesh, eps_tri, wavelength,
boundary, neff, field)`(마이크로미터, exp(+iωt), 커널 장)는 풀이와 같은 파장 축척·PEC 구속으로 각 열을 원래 벡터 pencil의
고유쌍으로 평가합니다. 원시 열은 반올림 수준의 고유쌍입니다(예제에서 약 1e-14). n_eff가 다른
구성원을 섞은 frame 열은 고유쌍이 아니며, 잔차는 구성원 고유값의 상대 폭 정도입니다. 예를 들어
예제의 HE11 쌍 안에서는 2e-6, HE11 구성원과 TE01을 섞으면 3e-3입니다.

근거 항목 `sin_max_angle`은 `sqrt(1 - sigma^2)`가 아니라 투영 잔차 `Q - P (P^H W Q)`로
계산하므로 작은 각의 상쇄 오차를 피합니다. 그래도 frame 정규직교 결함 `d_P`, `d_Q`가 한계를
정합니다. `sin^2`의 절대 오차는 약 `r (d_P + d_Q)` 이하라 작은 각은 약 `sqrt(r (d_P + d_Q))`까지
구분됩니다. 예제(결함 1e-15 미만)에서 약 1e-7, Gram 조건수 한계에서는 rank 2에서 약 1e-4, rank 8에서 3e-4입니다.

## 수치 안전장치

작은 군집 행렬을 네 가지 안전장치가 지킵니다. 반올림과 rank 손실·잘못된 metric을 가르는 장치이며
물리 정확도 주장이 아닙니다. 단위 반올림 `u`(1.1e-16), 군집 rank `r`, Gram 조건수 `kappa`, 메시
자유도 수 `N`, 곱의 상쇄 정도 `rho`에 대해 반올림 예산은 다음과 같습니다.

| 안전장치 | 값 | 반올림 예산 | 실패는 이렇게 보임 |
|---|---|---|---|
| `G`의 Hermitian 결함(상대 Frobenius) | 1e-10 | 약 `sqrt(N) u`(N = 2e5에서 2e-14), `rho`에 따라 커짐(`rho` = 4e5에서 2e-12 미만), 최악 `2 N u`는 N = 4e5까지 기준 아래 | 1 정도(잘못된 metric) |
| Gram 조건수 `kappa` | 1e6 | 없음. 다음 행과 모순되지 않도록 고른 한계 | 거의 같은 장 |
| 만든 frame마다 정규직교 결함 `max abs(Q^H W Q - I)` | 1e-8 | `8 r u (kappa + sqrt(N) + rho)`, kappa = 1e6, r = 8, N = 1e6, `rho` = 2e5에서 최대 8.5e-9 | 예산보다 훨씬 큼 |
| `sigma^2`의 1 초과분 | `(1 + r d_P)(1 + r d_Q) - 1 + 1e-12` | 두 frame의 결함 `d`, 그리고 SVD·곱 반올림 약 `u (r + sqrt(N))`. N 약 1e7까지 1e-12가 덮음 | frame이 정규직교가 아님 |

예산 항의 출처. `G`는 희소 곱의 합이라 원소에 `sqrt(N) u` 정도의 상대 반올림이 있습니다.
`G^(-1/2)`에 쓰는 Hermitian 고유분해는 후방 안정이며, `G^(-1/2)`는 그 후방 오차와 Gram 반올림을
최대 `kappa`배 키웁니다. 그 뒤 frame을 만들고 새 곱으로 결함을 재므로 `sqrt(N)` 항과 `rho` 항이 더해집니다.
frame의 스펙트럼 결함은 가장 큰 원소 결함의 `r`배 이하이므로 `sigma_max^2 <= (1 + r d_P)(1 + r d_Q)`입니다.

곱의 상쇄 정도 `rho`는 군집 장들에 대한 `sum |x| |W| |x| / (x^H W x)`의 최댓값입니다
(`ElectricMetric.cancellation`). 각 항의 반올림은 `|x_i| |W_ij| |x_j|`에 비례하므로 곱의 반올림은
`rho`와 함께 커집니다. 모양이 고른 메시의 매끈하거나 무작위인 장에서는 약 1–3입니다. 아주 납작한
요소 위에서 장이 진동할 때만 커집니다. 요소 가로세로비 1e4까지 기하급수로 등급화한 메시에서 매끈한
장은 `rho`가 최대 4e3, 질량 행렬의 가장 작은 고유벡터는 4e4–4e5였습니다. 등급화 자체는 영향이
없습니다. 질량 행렬 조건수가 4e8까지 커져도 무작위 장에서는 달라진 것이 없었습니다.

CI의 두 OpenBLAS 커널에서 잰 결함은 다음과 같습니다. 균일 메시의 일반 난수 장(rank 1–12, `kappa`
최대 1e6, N 153–2e5)에서는 예산 계수 8 중 2.3까지였습니다. 등급화 메시(가로세로비 최대 1e4, N 최대
3e4, 무작위·크기 비례·매끈한 장·가장 작은 고유벡터)에서는 8 중 1.4까지였습니다. `rho` 항이 없으면
가장 작은 고유벡터 장은 예산을 10–30배 넘었습니다. 결함 절댓값은 모든 경우 3e-10 미만이었습니다.
남은 `sigma^2` 초과분은 `u (r + sqrt(N))`의 0.45배까지였고, 등급화 메시에서는 모두 0이었습니다.
시험은 등급화 메시를 포함해 이 예산들을 여유 있게 확인합니다. rank 8에서 `rho`가 약 2e5를 넘으면
반올림만으로 결함 안전장치에 닿을 수 있습니다. 그때 추적기는 거절하고, 메시지에 예산을 적습니다.

첫 버전에서 바뀐 점(둘 다 더 엄격함): 조건수 한계가 1e8이었는데 거기서 결함 예산은 약 1e-6이라,
적힌 한계가 아니라 결함 안전장치가 거절을 결정했습니다. 또 결함을 백색화에 쓴 Gram 행렬 기준
`H^H G H`로 쟀습니다. 이 값은 `kappa`배 커진 Gram 반올림을 놓치므로, 같은 부분공간을 `kappa`가 약
1e6–3e7인 좌표로 넣으면 "principal value exceeds one"으로 거절됐습니다. 이제 결함은 실제로 저장되고
비교되는 frame에서 재며, 근거 항목 `orthonormal_defect`는 확정된 frame의 값입니다.

## Studio

Studio는 분지 대신 군집 선택("cluster 1 (rank 2)")을 보여 줍니다. 장 화면은 정규화 부분공간
장 밀도를 그리고, 선택한 파장에서 n_eff 범위·평균·평균 굴절률 미분·가장 작은 주값 제곱을
표시합니다. sweep 그래프는 군집 평균 n_eff를 그립니다. 표는 군집별 평균 n_eff, 범위 폭, 평균
굴절률 n_g를 보여 주며 구성원 군굴절률은 표시하지 않습니다. HTTP 결과는
`field_representation="vector-subspace-edge-nodal-v2"`, `effective_index`, `mean_effective_index`,
`mean_group_index`, `density`를 가진 별도 `subspace` 객체를 담고 최상위 `effective_index`와
`group_index`는 null이므로 분지 화면이 이를 표시할 수 없습니다. 페이지는 다른 구성 버전을
거절하며, 실행이 실패하면 이전 표시를 지웁니다.

## 한계

- 물리 검증은 아직 좁습니다. 대칭 polar 광섬유 fixture(a = 4 um, n1 = 1.45, n2 = 1.44,
  반지름 6a, 1.53~1.57 um)에서 HE11 쌍의 군집 평균 굴절률 미분은 1.55 um에서 정확한 벡터
  군굴절률(음함수 미분, `refsol.fiber.vector_group_index`)과 메시 scale 1, 2, 3에서 각각
  2.1e-5, 6.4e-6, 2.9e-6 차이 납니다. 사전 등록한 기준은 scale 2에서 2e-4 미만, scale 3에서
  감소입니다. 같은 fixture에서 TE01과 TM01을 각각 단일 군집으로 추적하는 시도는 실패했습니다.
  이 메시는 둘의 9.6e-6 분리를 약 1e-6까지만 분해합니다. 같은 HE11 사례에서 영역을 8a, 10a로
  넓혀도 결과는 1e-11만 바뀌었습니다. 파장 간격을 절반이나 두 배로 바꾼 변화(약 1e-7)는 해석
  stencil 절단 오차 예측과 일치했습니다. 후보 한도를 늘리거나 솔버 축퇴 기저를 무작위로 회전해도
  반올림 이상의 변화는 없었습니다. 형식 0.2에서는 같은 fixture의 좌표와 파장을 um 대신 nm이나 m으로
  쓰면 결과가 약 1e-13 바뀌었고, 예제 문서를 nm이나 m으로 쓰면 조금 다른 메시에서 um 문서와 5e-8
  이내로 일치했습니다. 형식 0.3에서는 모든 길이가 `float(exact × 10⁶)`로 커널에 가므로, 같은
  십진수로 nm이나 m에 쓴 예제는 um 문서와 메시·원시 장·frame·추적 근거가 비트 단위로 같습니다
  (`tests/simcase/test_length_canonical.py`). FEM HE11 고유벡터 span은 정확한 두 편광 장 span(`refsol.fiber.vector_mode_field`)에 1차로
  수렴합니다. 최대 주각의 sine은 scale 1~3에서 0.097, 0.049, 0.033입니다. Sellmeier 분산 코어·클래딩
  사례는 scale 2, 3에서 정확한 분산 n_g와 6.0e-6, 2.6e-6 차이이며, 재료 분산 기여는 정확한 값과
  2.5e-7 이내로 일치합니다. 더 높은 V의 광섬유(n1 = 1.47, V = 4.79)에서
  우연 rank-3 군집(HE21 쌍과 TM01, 2.2e-5 간격)을 HE11·TE01과 함께 추적하면 평균 굴절률 미분 오차가
  메시 scale 3에서 3.5e-5 미만이고 scale 4에서 줄어듭니다. scale 2에서는 같은 설정이 거절됐습니다.
  더 성긴 메시가 TE01을 그 군집에 이어 붙이기 때문입니다. 다른 도파로와 형상은 아직 남아 있습니다.
- 분리, 합류, rank 변화, 차단 연속, 개별 편광 라벨, 군집 안 개별 기울기는 범위 밖입니다.
- 후보 탐색은 제한돼 있습니다. guard는 군집 아래에 무언가 관측됐다는 뜻일 뿐 스펙트럼이
  완전하다는 뜻이 아닙니다. 군집 식별에 의존하기 전에 더 큰 `search_mode_count` 두 값으로 반복하세요.
- 표본 overlap으로 표본 사이 동작을 인증할 수 없습니다. 파장 간격을 줄여 확인하세요. 식별은
  표본에서의 장 연속성입니다. 군집 사이 회피 교차 근처에서 큰 간격은 장의 성격(diabatic)을, 작은
  간격은 순간 고유벡터(adiabatic)를 따릅니다. 추적기가 둘 중 어느 의미인지 대신 정하지 않습니다.
- 예제의 원형 코어는 비정형 메시의 정사각형 PEC 상자 안에 있어 HE11 쌍이 n_eff로 약 4e-6
  갈라집니다. 이는 수치적 분리이며 물리적 분리가 아닙니다.
