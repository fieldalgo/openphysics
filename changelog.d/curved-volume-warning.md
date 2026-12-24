# Added

## English

- `simcase`: **`W-CURVED-VOLUME` reports a cylinder, a sphere or a round hole that its mesh makes over 2 % smaller than drawn.** A sphere smaller than an element lost 39.5 % of its volume, and of the heat, charge or mass in it, with no more than an information line about its points; a cylinder lost 7.5 %. The warning gives the loss and an element size that keeps it below 2 %; `accept` on the component acknowledges it. Meshes and results are unchanged. Two shipped examples warn: `finite_plasticity_cavity_block` (12.7 %) and `moving_conductor3d_rotating_sphere` (5.9 %) ([lost volume](docs/packages/simcase/geometry_engine3d.md#general-cylinders-and-spheres-slice-5)).

## 한국어

- `simcase`: **메시가 원통, 구, 둥근 구멍을 그린 것보다 2 % 넘게 작게 만들면 `W-CURVED-VOLUME`으로 알립니다.** 요소보다 작은 구는 부피와 그 안의 열, 전하, 질량이 39.5 % 빠졌는데 점의 수를 적은 정보 한 줄뿐이었습니다. 원통은 7.5 %였습니다. 경고는 빠진 몫과, 그것을 2 % 아래로 줄이는 요소 크기를 적습니다. 구성 요소의 `accept`로 확인했다고 적을 수 있습니다. 메시와 결과는 그대로입니다. 배포 예제 둘에서 뜹니다: `finite_plasticity_cavity_block`(12.7 %), `moving_conductor3d_rotating_sphere`(5.9 %)([줄어드는 부피](packages/simcase/geometry_engine3d.md#일반-원통과-구슬라이스-5)).
