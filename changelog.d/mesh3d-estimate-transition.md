# Fixed

## English

- `simcase`: **the 3D mesh estimate counts the graded layer beside a finer region.** meshloom triangulates a face between a fine region and a coarser one at the fine size and grades the coarse side back up, which T = 6.3 Σ V/h³ did not count. Studio card 1 with its oxide and via controlled to 3.4–1.7 µm was built with 1.42–2.10 times its estimate. The estimate now adds 6.3 [1.54 Σ A (1/h_f² − 1/h_c²) + 6.7 Σ L (1/h_f − 1/h_c)] over those faces and their edges. The two constants were fitted once on a separate calibration set (`studies/mesh3d_estimate_transition_calibration.py`) and frozen before the checks: card 1 with controls at 3.4, 2.4 and 1.7 µm and two unseen shapes now give built / estimate of 0.936–1.059. Components of one size, including the Studio cards' defaults and Studio's size advice, keep their estimates bit for bit. [3D boxes and slab layers](docs/packages/simcase/geometry_engine3d.md#use).

## 한국어

- `simcase`: **3D 메시 추정이 더 고운 영역 옆의 등급 층을 셉니다.** meshloom은 고운 영역과 더 성긴 영역 사이의 면을 고운 크기로 삼각화하고 성긴 쪽을 다시 키워 나가는데, T = 6.3 Σ V/h³는 이를 세지 않았습니다. 산화막과 비아를 3.4–1.7 µm로 제어한 Studio 카드 1은 추정의 1.42–2.10배로 만들어졌습니다. 이제 추정은 그런 면과 모서리에 대해 6.3 [1.54 Σ A (1/h_f² − 1/h_c²) + 6.7 Σ L (1/h_f − 1/h_c)]를 더합니다. 두 상수는 따로 둔 보정 집합에서 한 번 맞추고(`studies/mesh3d_estimate_transition_calibration.py`) 검사 전에 고정했습니다. 3.4, 2.4, 1.7 µm로 제어한 카드 1과 보지 않은 모양 둘에서 만든 수 / 추정은 이제 0.936–1.059입니다. Studio 카드 기본값과 Studio 크기 제안을 포함해 크기가 하나인 구성 요소는 추정값이 비트까지 그대로입니다. [3D 상자와 판 층](packages/simcase/geometry_engine3d.md#사용).
