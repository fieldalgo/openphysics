# 패널 정전기: 공개 SI API

[English](../../../../../packages/galerkin/panel_electrostatics.md)

`galerkin.panel_electrostatics`는 galerkin의 균질 2차원 Laplace 경계 패널 계산기의
공개 API다. 다른 공개 모듈과 같은 단위 규칙을 따른다. 유일한 물리량 `box_size`는
`physmat.units` 레지스트리 이름의 keyword-only SI 값이고, 그 자리에 문자열을 주면
`TypeError`가 난다.

이 모듈은 감싸기만 한다. 각 함수는 `box_size`를 읽고 도체 선택 인자의 이름을 바꾼
뒤 같은 수로 내부 계산기를 부른다. 따라서 결과는 내부 계산기의 결과 객체와 비트
단위로 같다. 내부 모듈(`galerkin.laplace_boundary`, `galerkin.laplace_two_ground`,
`galerkin.laplace_open_box`, `galerkin.laplace_corner_*`)은 바뀌지 않으며 내부로
남는다. 이름과 자체 일관 단위를 그대로 유지하고, 호환을 약속하지 않는다.

사용 예제는 영문 문서와 같다. 길이는 m이고 `box_size=(0.008, 0.002)`처럼 (너비, 높이)를
준다. `capacitance_per_permittivity`는 무차원이며, F/m 단위 유전율을 곱하면 F/m 단위
단위 길이당 정전용량 C'가 된다.

## 계산기

| 공개 함수 | 벽 조건 | 내부 계산기(계약과 검증) |
|---|---|---|
| `solve_grounded_rectangle` | 아래 벽 접지, 나머지 벽 법선 전속 0 | [`laplace_boundary`](laplace_boundary.md) |
| `solve_grounded_rectangle_edges` | 위와 같고 직선 변 전류 포함 | `laplace_boundary`, [변 전류](#변-전류) |
| `solve_grounded_corner_rectangle_edges` | 위와 같고 코너 멱 밀도, 두 단계 외삽 | `laplace_boundary`, [아래 접지 코너 패널](#아래-접지-코너-패널) |
| `solve_two_ground_rectangle` | 아래·위 접지, 좌우 벽 법선 전속 0 | [`laplace_two_ground`](two-ground.md) |
| `solve_two_ground_rectangle_edges` | 위와 같고 직선 변 전류 포함 | [`laplace_two_ground`](two-ground-edges.md) |
| `solve_two_ground_corner_rectangle_edges` | 위와 같고 코너 멱 밀도, 활성 도체 1–2개 | `laplace_two_ground` |
| `solve_two_ground_linear_corner_rectangle_edges` | 위와 같고 선형 코너 멱 밀도 | `laplace_corner_linear_field` |
| `solve_two_ground_harmonic_corner_three_active_edges` | 위와 같고 활성 도체 3개 | [`laplace_corner_harmonic_field`](laplace_corner_harmonic_field.md) |
| `solve_two_ground_harmonic_corner_guard_edges` | 위와 같고 활성 도체 2개와 전위 0 가드 1개 | [`laplace_corner_harmonic_guard_field`](laplace_corner_harmonic_guard_field.md) |
| `solve_two_ground_harmonic_corner_single_active_edges` | 위와 같고 활성 도체 1개와 가드 2개 | [`laplace_corner_harmonic_single_active_field`](laplace_corner_harmonic_single_active_field.md) |
| `solve_open_rectangle` | 네 벽 모두 법선 전속 0, 접지 도체가 기준 | [`laplace_open_box`](open-box.md) |
| `solve_open_rectangle_edges` | 위와 같고 직선 변 전류 포함 | `laplace_open_box`, [변 전류](#변-전류) |

허용 기하, 이산화 한계, 기본 개수, 일관성 검사와 그 임계값, 한계는 내부 계산기의
것 그대로이며 링크한 문서에 적혀 있다.

## 인자

| 공개 인자 | 내부 인자 | 뜻 |
|---|---|---|
| `polygons`(위치 인자) | `polygons` | 도체 경계. 각각 꼭짓점 좌표(m)의 (n, 2) 배열이고 엄격히 볼록하며 닫는 중복점이 없다. |
| `box_size`(키워드) | `width`, `height` | 직사각형의 두 변 길이 (너비, 높이), m. 직사각형은 [0, 너비] × [0, 높이]로, `galerkin.cavity`의 3차원 `box_size`처럼 원점에서 시작한다. 양면 접지 계산기에서 높이는 두 접지면 간격이다. |
| `panels_per_edge`, `ground_modes`, `interpolation_degree` | 같음 | 이산화 개수. 기본값은 내부 계산기의 것이다. `solve_two_ground_rectangle`과 `solve_two_ground_rectangle_edges`는 `ground_modes`를 여전히 검사하므로(64–4096 정수) 기존 호출과 저장된 제어값은 그대로 동작하지만, 결과는 이 값에 의존하지 않는다. 접지판 전류 Gram을 실공간에서 적분하기 때문이다. 코너 계산기는 여전히 이 값을 Fourier 개수로 쓴다. |
| `ground_indices` | `grounds` | `solve_open_rectangle`, `solve_open_rectangle_edges`: 전위 0으로 묶는 도체의 `polygons` 인덱스. |
| `signal_indices` | `signals` | `solve_two_ground_harmonic_corner_guard_edges`: 활성 도체 두 개의 순서 있는 인덱스. |
| `signal_index` | `signal` | `solve_two_ground_harmonic_corner_single_active_edges`: 활성 도체의 인덱스. |

`box_size`는 유한한 양수 두 개(시퀀스 또는 모양 (2,) 배열)여야 하며, 아니면
`box_size`를 이름으로 든 `ValueError`가 난다. 내부 계산기의 거부 메시지도 공개 인자
이름(`box_size`, `ground_indices`, `signal_indices`, `signal_index`)으로 나온다.

레지스트리에는 직사각형의 너비나 높이 하나를 뜻하는 이름이 없고, `box_size`는 한
꼭짓점이 원점인 축 정렬 상자의 변 길이를 뜻하는 레지스트리 이름이다. 그래서 이름
두 개를 새로 만들지 않고 `box_size`를 쓴다. `polygons`, 개수, 도체 인덱스는 이 모듈로
범위를 한정한 구조명이다(`tests/_support/api_units_structural.json`).

## 결과

여섯 결과 클래스 `RectangleBoundaryResult`, `RectangleBoundaryEdgesResult`,
`TwoGroundRectangleResult`, `TwoGroundRectangleEdgesResult`(양면 접지의 모든 변 전류
계산기), `OpenRectangleResult`, `OpenRectangleEdgesResult`는 내부
모듈의 고정 레코드를 그대로 다시 내보낸 것이며, 단위 스캔의 결과 클래스 목록에 있다.
`capacitance_per_permittivity`는 깊이 1 m당 정전용량 행렬을 균질 매질의 절대 유전율로
나눈 값이다. 무차원이며, F/m 단위 유전율을 곱하면 F/m 단위 단위 길이당 정전용량이 된다.
필드 이름은 결과 표면 검사(P3-11)까지 그대로 둔다.

## 변 전류

상수 패널 방법의 `*_rectangle_edges` 계산기 세 개는 같은 모양의 레코드를 돌려준다.
`whole`(변을 나누지 않는 계산기의 결과와 비트 단위로 같고, 풀이는 한 번이다)과 도체의
직선 변마다 `edge_owners`(도체 인덱스), `edge_starts`·`edge_ends`(m),
`edge_current_gram`(1/m), `edge_current_integrals`(무차원), 그리고 측정한
`partition_error`다. 변은 도체 순서, 그리고 각 도체의 허용된 반시계 방향 경계 순서를
따른다. 왼쪽 아래, 오른쪽 아래, 오른쪽 위, 왼쪽 위 순서로 준 직사각형은 아래, 오른쪽,
위, 왼쪽 면 순서로 나온다. 시계 방향 입력은 뒤집으며, 그 밖에 첫 꼭짓점은 옮기지 않는다.

`edge_current_gram[e, i, j]`는 변 e 위에서 j_i j_j를 적분한 값이다. j_i는 도체 i에 적분
전류 1을 준 표면 전류 밀도다(열린 상자에서는 신호 i에 1, 귀환은 접지 도체). 변을 나누지
않는 풀이가 이미 가진 패널 전류를 변별로 더한 것이라 다시 풀지 않으며, 변을 나누지 않는
계산기에는 추가 계산이 없다. 변의 합은 도체 전체를 성분별 상대 1e-10(대각 기준 바닥값
없음)으로, 부호 있는 전류 합은 절대 1e-10으로 재현해야 하고, 각 변 Gram은 척도 1e-10에서
대칭이고 양의 준정부호여야 한다. 아니면 `ValueError`가 난다. 변 Gram에 그 면의 표면
저항을 곱해 더하면 면마다 다른 표면 모델을 쓴 도체 손실이 된다.

사용 예제는 영문 문서와 같다. `solve_grounded_rectangle_edges([strip], box_size=(6e-3, 3e-3),
panels_per_edge=64)`의 `edge_current_gram[:, 0, 0]`이 스트립의 아래, 오른쪽, 위, 왼쪽
면이고 `whole.current_gram[-1, 0, 0]`이 접지된 아래 벽이다.

- **아래 접지**(`solve_grounded_rectangle_edges`): 모든 도체를 변으로 나눈다. 접지 벽은
  `whole.current_gram`의 마지막 면 하나다. 유도 전류는 벽 전체에 걸친 cosine 급수이며
  부분(예: 스트립 바로 아래와 그 바깥)으로 나누지 않는다.
- **열린 상자**(`solve_open_rectangle_edges`): 접지 도체를 포함해 모든 도체를 변으로
  나눈다. 접지 도체의 변은 신호 도체의 변과 같은 배열에 있다. `edge_owners`가
  `whole.ground_indices`에 속하는 행이 귀환 전류가 흐르는 기준 도체의 면이다.
  `whole.current_gram`에 벽 면은 없다.
- **양면 접지**(`solve_two_ground_rectangle_edges`): [양면 접지 변 전류](two-ground-edges.md)를 본다.

2026-11-29에 측정했다(Linux, Python 3.12.3, NumPy 2.5.4, SciPy 1.18.1,
`tests/galerkin/test_panel_edge_currents.py`). 같은 시험이 다각형 목록 하나를 세 변 전류
계산기에 모두 넣어 소유자와 끝점이 변마다 같은지도 검사한다. 따로 적지 않으면 스트립은 0.3 mm × 35 µm이고
6 mm × 3 mm 상자의 아래 벽에서 0.2 mm 위에 있다.

| 검사 | 측정값 | 시험 한계 |
|---|---|---|
| 변의 합과 도체 전체(Gram 상대, 전류 절대) | ≤ 2.9e-15; ≤ 4.5e-16 | 1e-13 |
| 가운데 놓은 스트립의 왼쪽·오른쪽 면, 변당 32·128패널 | 1.0e-13; 1.5e-11 | 1e-9 |
| 좌우 대칭 결합 스트립, 면을 맞바꿔 비교 | 8.8e-13 | 1e-9 |
| 열린 상자, 같은 접지 둘 사이 가운데 높이의 신호: 위·아래, 왼쪽·오른쪽 | ≤ 9.5e-12 | 1e-9 |
| 폭/간격 0.5, 2, 8, 16(간격 0.1 mm)에서 스트립 Gram 중 아래 면 비중 | 0.356, 0.520, 0.762, 0.858 | 증가, 마지막 0.8 초과 |
| 크기 같고 부호 반대인 전류의 도체 쌍과 열린 상자, 아래 벽에서 0.2, 0.4, 0.8, 1.6 mm(쌍의 폭 0.3 mm) | 0.35, 0.15, 0.049, 0.012; 차수 2.00 | 감소, 마지막 ≤ 0.02, 차수 1.5–2.5 |
| 양면 접지 변과 아래 접지 변, 접지면 간격 4, 8, 16 mm(상자 폭 4 mm) | 아래 1.6e-2, 8.0e-3, 4.0e-3; 위 2.5e-2, 1.3e-2, 6.3e-3; 옆 7.1e-4, 3.6e-4, 1.8e-4; 차수 0.984–0.999 | 마지막 ≤ 0.01, 차수 0.9–1.1 |
| 변당 64에서 128패널로 바꿀 때 변화: 변 Gram; 도체 전체 | 6.8e-3(단일), 7.0e-3(결합); 7.0e-4, 4.0e-3 | 0.01; 5e-3 |

양면 접지와의 비교는 지수 수렴이 아니라 1차다. 법선 전속 0인 옆 벽 사이에서는 간격 H의
위 접지면이 아무리 멀어도 귀환 전류의 (스트립 높이)/H만큼을 가져간다(측정값은
0.2175 mm / H보다 2.0 % 작다). 그래서 아래 접지 결과는 위 접지면을 멀리 둔 양면 접지
결과가 아니고, 그 반대도 아니다.

한계. 변 Gram은 상수 패널 풀이의 값이며 그 해상도를 따른다. 변당 64에서 128패널로
바꾸면 스트립의 면은 2.4e-3(아래), 3.7e-3(위), 6.8e-3(옆)만큼 바뀌어 도체 전체(7.0e-4)보다
크다. 모서리 밀도가 두 변에 나뉘기 때문이다. 쓰는 면에 대해 `panels_per_edge`를 높여
확인해야 한다. 아래 접지 벽에는 [`solve_grounded_corner_rectangle_edges`](#아래-접지-코너-패널)가 코너 멱 밀도를 더하고, 열린 상자에는 없다. 접지 벽의
전류는 면 하나이며 공간으로 나누지 않는다. 위 검사는 닫힌 관계와 세 패널
커널 사이의 비교다.

**체적 해와의 비교.** 그 뒤 세 벽 조건 모두의 변별 값을, 도체 모서리로 등급을 준 격자의
2차 유한요소 해와 비교했다([계획, 기준, 표](../../../../../../benchmarks/panel_edge_currents_volume.md).
기준은 결과보다 먼저 커밋했다). microstrip, 결합 microstrip, 열린 상자 coplanar 선로,
stripline(모두 35 µm 스트립)에서 변당 128패널의 면 성분 44개는 체적 기준과 1.3e-5 – 6.7e-3
다르고, 모든 성분이 기준의 불확도(1.0e-3 – 5.4e-3)에 패널의 64→128 변화를 더한 값 안에
있다. 지배적인 것은 패널 쪽 오차다. 패널 값은 패널 수의 1차로 수렴하고, 64·128·256패널에서
구한 극한은 기준과 4.6e-6 – 4.0e-4로 일치한다. 옆 면은 위에서, 넓은 면은 아래에서
수렴하므로 128패널에서는 옆 면 비중이 약 0.6 % 크다. 셀 크기가 스트립 두께의 1/2 – 1/8인
선형 요소는 정전용량이 0.2 – 2 % 안에 있어도 스트립 Gram 중 접지 쪽 넓은 면을 6 – 25 %
크게, 옆 면을 7 – 38 % 작게 준다. 앞서 P1 체적 경로와 패널 값 사이에 보였던 약 10 % 차이와
같은 크기다. 다만 그 경로의 메시 자체를 재현하지는 않았다.
`tests/galerkin/test_crosscheck_skfem_panel_edge_currents.py`가 작은 판(격자 두 단계,
64·128패널)을 microstrip과 열린 상자에서 돌린다. 그 해상도에서의 값은 1.1e-2(한계 2e-2),
두 수열의 극한은 7.8e-4(한계 2e-3)로 일치한다.
풀이 시간은 변을 나누지 않는 계산기에서 그대로이고 변을 나눠도 같다(교차 실행 3회 중
최솟값, 변경 전 / 후 / 변 포함, s): 스트립 64패널 0.384 / 0.394 / 0.393, 결합 스트립
64패널 0.957 / 0.943 / 0.967, 1.6 mm 스트립 128패널 0.869 / 0.870 / 0.867, 열린 coplanar
64패널 0.738 / 0.701 / 0.715. 도체 전체 결과는 변경 전후 비트 단위로 같다.

## 아래 접지 코너 패널

`solve_grounded_corner_rectangle_edges`는 `solve_grounded_rectangle_edges`의 아래 접지 벽
조건과 변 결과 레코드를 그대로 쓰고, 각 변의 처음과 마지막 패널에 코너 멱 밀도
`p·u^(p−1)`(p = π/(2π − 내각), 직각 모서리에서 2/3)을, 그 사이에는 상수 패널을 둔다. 변마다
`panels_per_edge`개의 3차 등급 구간을 두고 처음과 마지막 네 구간을 코너 패널로 합친다(변당
n − 6패널, 전체 4096패널 이하). 옆 벽과 위 벽에서 자기 크기 이상 떨어진 도체 묶음은 핵의
매끈한 벽 영상 부분을 텐서 상자 하나에서 보간한다. 더 가까운 묶음은 상수 패널 계산기의 벽 비례
상자(도체마다 x 방향으로 벽 거리보다 넓지 않게 나눈 상자, 최대 256개, `wall_labels`와 같음)를
쓰고, 모든 상자 쌍의 블록은 묶음 전체의 중심 하나로 중심화한다
([벽 가까이](#벽-가까운-아래-접지-코너-패널)). 내부 검사는 상수 패널 계산기와 같고(1e-10, 조건수 < 1e10), 보간 차수 24를 20과,
아래 면 구적 차수 16을 32와 비교하는 검사가 더해진다.

코너 패널은 얇은 스트립의 옆 면 수렴을 고친다(패널 수에 대한 관측 차수 1 대신 3.0 – 3.3).
그러나 그 옆의 상수 패널이 넓은 면에 1차 오차를 남긴다(관측 차수 0.6 – 1.2). 그래서 기본값인
`extrapolate=True`에서는 `panels_per_edge`의 두 배로 한 번 더 풀고(이때 `panels_per_edge`는
16..256), 정전용량·Gram·부호 있는 적분의 모든 성분을 2·값(2n) − 값(n)으로 돌려준다. 합친
레코드는 다시 검사한다(대칭, PSD, 보존, 변 분할, 1e-10). `panel_count`는 세밀한 쪽 풀이의
값이고, 다른 검사값은 두 풀이 중 큰 값이다. `extrapolate=False`는 한 번의 풀이를 돌려준다.

[변 전류 연구](../../../../../../benchmarks/panel_edge_currents_volume.md)에 저장된 체적 기준과,
그 연구의 microstrip·결합 microstrip(35 µm 스트립, 면 성분 28개)에서 결과 전에 커밋한 기준으로
비교했다(openphysics-lab, grounded corner panel 연구, 2026-12-06).

| `panels_per_edge` = 64 | 한 번 풀이 | 외삽(기본값) | 기준 |
|---|---|---|---|
| 체적 불확도 U_vol 안에 드는 면 성분 | 28개 중 27개 | 28개 모두(오차/U_vol 최대 0.48) | 28개 모두 |
| 최대 상대 오차, 넓은 면; 옆 면 | 2.0e-3; 1.5e-4 | 5.8e-4; 5.2e-4 | — |
| 면 값의 최대 변화, 64 → 128 | 1.1e-3 | 3.6e-4 | 1e-3 |
| 가장 세밀한 체적 단계와의 정전용량 차 | — | 1.6e-6(128에서) | 2e-5 |

두 풀이의 조합은 구조상 양의 준정부호가 보장되지 않는다. 면 Gram이 거의 계수 1인 곳(두
접지 스트립 사이의 신호: 크기로 나눈 최소 고윳값 약 1e-8)에서는 거친 외삽이 −1e-10 검사
아래로 내려갈 수 있고, 그러면 고치지 않고 거절한다(측정: 16구간 거절, 32·64 통과, 한 번
풀이는 통과). 외삽은 한 번 풀이가 그 기준에 실패한 뒤 고른 것이며 그 사실을 밝혀 둔다. 1차 외삽은 옆 면을
과보정하지만(1.5e-4 → 5.2e-4) 모든 기준 안에 있다. 통과는 이 두 사례에서 그 기준값에 대한
것이며 일반적인 정확도 주장이 아니다. 시간(Linux x86_64 컨테이너, Python 3.13, NumPy 2.5):
기본값 64(풀이 두 번)에서 단일 스트립 약 8초, 결합 쌍 약 15초로, 상수 패널
`solve_grounded_rectangle_edges` 64패널의 약 0.4초·1초보다 길다. 코너 지수는 균질한 바깥
매질에서만 성립한다. 유전체 경계 모서리와 유한 금속의 확산은 다루지 않고, 아래 접지면의
전류는 공간으로 나누지 않은 면 하나다. 기존 계산기, 해상도, 기본값은 바뀌지 않는다.
`tests/galerkin/test_laplace_grounded_corner_field.py`가 저장된 기준(다시 돌리지 않음)과 28개
성분, 두 번의 한 번 풀이와 외삽의 관계, 검사값, 거울 대칭, 물리 크기, 거부를 검사한다.

### 벽 가까운 아래 접지 코너 패널

옆 벽이나 위 벽에 자기 크기보다 가까운 묶음(예: 신호–접지 폭의 네 배 상자 안의 접지 coplanar
선로)은 벽 비례 상자를 더하기 전까지 거부되었다. 벽에서 먼 묶음은 상자 하나 경로를 그대로 쓰며
결과가 이전 계산기와 비트 단위로 같다(microstrip·결합 microstrip, 16·64·128구간에서 확인). 벽
가까운 경로는 독립 구조 격자 체적 기준과 네 사례(SIPI 기본 상자의 접지 coplanar·결합 접지
coplanar, 2 mm 상자의 결합 microstrip, 위 벽 0.15 mm 아래의 microstrip; 면 성분 88개)에서, 결과
전에 커밋한 기준으로 평가했다(openphysics-lab, grounded corner wall-box 연구, 2026-12-06). 기본값은
기준 하나를 통과하지 못한다.

| 기준 | 결과 |
|---|---|
| 모든 성분 `\|G_64 − v\| ≤ U_vol` | 통과, 88개 중 88개(오차/U_vol 최대 0.62) |
| 모든 성분 `\|G_128 − G_64\|/\|v\| ≤ 1e-3` | **실패**, 88개 중 84개: 결합 접지 coplanar 선로의 두 접지 스트립 아랫면이 1.03e-3·1.11e-3(작은 성분, U_vol의 4 %) |
| 상수 패널 극한이 있는 곳에서 `\|G_128 − L\|/\|v\| ≤ 1e-3` | 통과, 28개 중 28개(최대 2.0e-4) |
| 128에서 정전용량, 가장 세밀한 체적 단계와 2e-5 안 | 통과(최대 9.3e-7) |
| 64·128에서 닫힌 검사 1e-10 안 | 통과(최대 4.7e-14) |
| 벽에서 먼 묶음의 결과 비트 동일 | 통과 |

즉 벽 가까이에서도 기본 64구간은 모든 성분이 체적 불확도 안에 들지만, 64에서 128로의 변화가
접지 면 성분 네 개에서 1e-3을 조금 넘는다. 같은 사례에서 상수 패널 128은 코너 결과와 최대
1.1e-2 다르다. 벽 가까운 경로는 더 느리다. 기본값(풀이 두 번, 벽 상자 3·4개)에서 접지 coplanar
약 32초, 결합 선로 58초, 좁은 상자 결합 microstrip 20초이고, 상수 패널은 약 1초다. 상자가
256개보다 많이 필요한 묶음은 거부한다.

### 아래 접지 코너 풀이 시간

외삽의 두 단계가 평활 상 커널 한 벌을 함께 쓰고(그 격자는 구간 수가 아니라 도체 크기에 따라
정해진다), 커널은 세로 코사인을 호출마다 한 번만 계산하며, 상수 반공간 행렬의 두 가우스 차수를
한 번에 만들고, 코너 적분이 바꿔 쓰는 근접쌍의 상수 패널 값은 더 계산하지 않으며, `math.fsum`에
Python float를 넘긴다. 결과에 닿는 연산은 모두 같다. SIPI `/12` 기본 입력 네 개에서 결과의 모든
배열과 스칼라가 이전 계산기와 비트 단위로 같다. 한 가지 결과로, 생략한 근접쌍 공식의 자체 수렴
거부는 코너 경로에서 더 돌지 않는다. 그 성분은 코너 적분이 계산하고 검사한다.

Linux x86_64 컨테이너(4 CPU, Python 3.12, NumPy 2.5.4, SciPy 1.18.1)에서 이전 계산기와 번갈아
세 번 잰 중앙값, 기본값(64, 128로 외삽) 풀이 한 번:

| 입력 | 이전 | 이후 | 비율 | 최대 메모리 |
|---|---|---|---|---|
| microstrip, 2 mm 상자(상자 하나) | 7.35초 | 4.21초 | 0.57 | 1.05배 |
| 결합 microstrip, 2 mm 상자(벽 상자 2개) | 17.27초 | 9.80초 | 0.57 | 1.12배 |
| 접지 coplanar, v1 기본 상자(벽 상자 3개) | 40.43초 | 24.40초 | 0.60 | 1.16배 |
| 접지 coplanar, 16 mm 상자(상자 하나) | 21.56초 | 15.70초 | 0.73 | 1.08배 |

측정 전에 커밋한 목표(microstrip, 결합 microstrip, 16 mm 접지 coplanar 각각 이전 시간의 0.5배
이하)는 **이루지 못했다**(SIPI 시간 측정 입력인 v1 상자 접지 coplanar는 그 뒤에 쟀다). 비트 동일과
메모리(1.25배 이하) 기준은 통과했다. 남은 시간의 대부분은 반공간 쌍 적분이며, 한 스레드에서
결과의 비트를 바꾸지 않고는 더 줄이기 어렵다.

## 검증

`tests/galerkin/test_panel_electrostatics.py`는 빠른 계산기 아홉 개를 같은 입력으로
공개 함수와 내부 계산기에 각각 돌려, 결과의 모든 배열이 바이트 단위로 같아야 한다고
검사한다. 열두 계산기 모두에 대해서는 내부 계산기가 호출자의 `polygons`, 너비, 높이,
개수를 같은 객체 그대로 받는지와 기본값이 같은지를 검사한다. 조화 코너 계산기 세
개는 허용되는 가장 작은 크기에서도 각각 약 27초가 걸려 이 파일에서는 두 번 돌리지
않는다. 위에 링크한 각자의 시험이 이를 돌린다. 물리 검증은 내부 계산기의 것이며
되풀이하지 않는다.
