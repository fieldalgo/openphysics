# Added

## English

- `simcase`: **`W-CURVED-VOLUME` reports a cylinder, a sphere or a round hole that its mesh makes over 2 % smaller than drawn.** A sphere smaller than an element lost 39.5 % of its volume, and of the heat, charge or mass in it, with no more than an information line about its points; a cylinder lost 7.5 %. The warning gives the loss and an element size that keeps it below 2 %; `accept` on the component acknowledges it. Meshes and results are unchanged. `mechanics.finite_strain_plasticity3d` curves the faces of a spherical hole; there the loss is that of the curved faces (0.22 % where flat ones lose 12.7 %). In the 3D flow kinds a round pipe is reported from 1 %, because its resistance rises by twice the lost section (+4.5 % for 1.9 %). The shipped `moving_conductor3d_rotating_sphere` lost 5.9 %; its ball and the air beside it now have 17 mm elements, and its loss is 0.14 % from the closed form instead of 0.61 % ([lost volume](docs/packages/simcase/geometry_engine3d.md#general-cylinders-and-spheres-slice-5)).

## 한국어

- `simcase`: **메시가 원통, 구, 둥근 구멍을 그린 것보다 2 % 넘게 작게 만들면 `W-CURVED-VOLUME`으로 알립니다.** 요소보다 작은 구는 부피와 그 안의 열, 전하, 질량이 39.5 % 빠졌는데 점의 수를 적은 정보 한 줄뿐이었습니다. 원통은 7.5 %였습니다. 경고는 빠진 몫과, 그것을 2 % 아래로 줄이는 요소 크기를 적습니다. 구성 요소의 `accept`로 확인했다고 적을 수 있습니다. 메시와 결과는 그대로입니다. `mechanics.finite_strain_plasticity3d`는 구멍의 면을 곡면으로 풀므로 그 곡면의 몫으로 판단합니다(평평한 면이면 12.7 %, 곡면이면 0.22 %). 3D 유동 종류에서 둥근 관은 저항이 잃은 단면적의 두 배만큼 커지므로(1.9 %에 +4.5 %) 1 %부터 알립니다. 배포 예제 `moving_conductor3d_rotating_sphere`는 5.9 % 줄어 있었습니다. 이제 구와 그 옆 공기의 요소를 17 mm로 하여, 손실이 닫힌 해와 0.61 %가 아니라 0.14 % 다릅니다([줄어드는 부피](packages/simcase/geometry_engine3d.md#일반-원통과-구슬라이스-5)).
