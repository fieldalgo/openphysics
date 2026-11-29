# Fixed

## English

- `simcase` Studio: **the server keeps the last ten successful 3D heat runs.** It kept the last eight finished runs of any status, while the 3D model keeps ten run records. A model's oldest runs answered 404 "no such 3D heat run" on their probe, surface and exports, and failed runs counted too: after 10 runs with 3 failures among them, runs 1–3 already answered 404. Done runs (at most 10) and failed or cancelled runs (at most 8) are now counted apart, so a failure never drops a result. Check Z1: 10 done runs with 3 failed among them all answer probe, surface and `surface.csv` with 200; an 11th drops run 1. At the heat card's 40 µm mesh (6,774 tetrahedra) a run holds 1.4 MB of arrays. [3D view, limits](docs/packages/simcase/studio_3d.md#limits).

## 한국어

- `simcase` Studio: **서버가 최근 성공한 3D 열 실행 열 개를 보관합니다.** 상태와 관계없이 최근 끝난 실행 여덟 개만 보관했는데, 3D 모델은 실행 기록을 열 개 보관합니다. 그래서 모델의 가장 오래된 실행이 탐침, 겉면, 내보내기에 404 "no such 3D heat run"으로 답했고, 실패한 실행도 함께 셌습니다. 실패 3개가 섞인 실행 10개 뒤에는 이미 실행 1–3이 404로 답했습니다. 이제 완료된 실행(최대 10개)과 실패하거나 취소된 실행(최대 8개)을 따로 세므로, 실패가 결과를 밀어내지 않습니다. 확인 Z1: 실패 3개가 섞인 완료 실행 10개가 모두 탐침, 겉면, `surface.csv`에 200으로 답하고, 11번째가 실행 1을 버립니다. 열 카드의 40 µm 메시(사면체 6,774개)에서 실행 하나는 배열 1.4 MB를 둡니다. [3D 보기, 한계](packages/simcase/studio_3d.md#한계).
