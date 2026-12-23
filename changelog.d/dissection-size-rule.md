# Changed

## English

- `galerkin`: **flat and long cells no longer keep a 3D solve on the slower factorization.** The direct solves of 3D acoustics, eddy currents (time-harmonic and transient) and piezoelectricity choose between the nested-dissection order and the former one by the number of cells along each axis instead of the density of the unknowns, which counted too few layers in a plate of flat cells. A second-order acoustic strip of 60 x 20 x 3 cells factors in 1.4 instead of 4.2 s. Results on the meshes that change sides change by rounding; those on small, thin and slender meshes keep their bits. [3D acoustics](docs/packages/galerkin/acoustics3d.md), [3D transient eddy currents](docs/packages/galerkin/transient_eddy_current_3d.md).

## 한국어

- `galerkin`: **납작하거나 긴 칸 때문에 3D 풀이가 느린 분해에 남는 일이 없어졌습니다.** 3D 음향, 와전류(시간 조화와 과도), 압전의 직접 풀이가 중첩 분할 순서와 이전 순서 가운데 하나를 고를 때, 미지수의 밀도 대신 축마다의 칸 수를 셉니다. 밀도로는 납작한 칸으로 된 판의 층을 너무 적게 셌습니다. 60 x 20 x 3칸의 2차 음향 띠는 4.2초 대신 1.4초에 분해됩니다. 고르는 쪽이 바뀐 메시의 결과는 반올림만큼 바뀌고, 작거나 얇거나 가는 메시의 결과는 비트까지 같습니다. [3D 음향](packages/galerkin/acoustics3d.md), [3D 과도 와전류](packages/galerkin/transient_eddy_current_3d.md).
