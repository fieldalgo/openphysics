# Fixed

## English

- `simcase`: **a cut circle of a flat geometry block follows the mesh size.** A circle that another shape or the domain cuts was a polygon of 128 sides at every element size. Refined below those sides, the flux or stress at its corners grew with every refinement: by 5 % at an edge notch of radius r with elements of r / 160, and further beyond. The polygon now has sides of at most half the smallest size that acts on it. Meshes with elements larger than about r / 10 at such a circle do not change, and no shipped example does. [Meshing](docs/packages/simcase/thermal_regions2d.md).

## 한국어

- `simcase`: **평면 기하 블록의 잘린 원이 메시 크기를 따라갑니다.** 다른 도형이나 도메인이 자른 원은 요소 크기와 관계없이 128각형이었습니다. 그 변보다 곱게 하면 모서리의 열유속이나 응력이 곱게 할수록 커졌습니다. 반지름 r인 가장자리 노치에서 요소가 r / 160이면 5 %이고 더 곱게 하면 더 커집니다. 이제 다각형의 변은 그 원에 걸리는 가장 작은 크기의 절반 이하입니다. 그런 원에서 요소가 약 r / 10보다 큰 메시는 바뀌지 않으며, 배포 예제도 바뀌지 않습니다. [메시](packages/simcase/thermal_regions2d.md).
