# Fixed

## English

- `galerkin`: `solve_cyclic_modes_3d` refused an evenly heated wheel that is free or on rollers, often as buckled, although it has no stress. It now has the frequencies of the cold wheel.
- `galerkin`: `solve_cyclic_modes_3d` kept the factored matrix of every harmonic index in memory until the end: 12.7 GB for 14,151 nodes. Each is now freed after its index. The results keep their bits.

## 한국어

- `galerkin`: `solve_cyclic_modes_3d`가 자유롭거나 롤러에 놓인 바퀴를 고르게 가열하면, 응력이 없는데도 거부했고 좌굴했다고 알리기도 했습니다. 이제 식은 바퀴의 진동수를 줍니다.
- `galerkin`: `solve_cyclic_modes_3d`가 조화 지수마다 분해한 행렬을 끝날 때까지 메모리에 두어 절점 14,151개에서 12.7 GB를 썼습니다. 이제 지수 하나가 끝나면 놓아줍니다. 결과는 비트까지 그대로입니다.
