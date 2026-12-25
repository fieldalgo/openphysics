# Changed

## English

- `galerkin`: **static solves on larger hexahedral meshes are 1.2 to 3.7 times as fast.** `solve_elasticity_hex_3d` and `solve_thermoelasticity_hex_3d` factor thick enough meshes, from about 5,000 nodes on, with the Cholesky factor of the tetrahedral solves; on 27-node cells also where they iterated before, up to about 3 GiB. Twelve meshes were 1.8 times as fast in the median, with no more memory where they were factored before and up to twice as much where they were iterated. Smaller and thinner meshes keep their bits, and a matrix the new factor refuses is solved as before. Displacements change by less than 1e-8 of the largest. [Hexahedra](docs/packages/galerkin/hexahedra.md).

## 한국어

- `galerkin`: **큰 육면체 메시의 정적 풀이가 1.2~3.7배 빨라집니다.** `solve_elasticity_hex_3d`와 `solve_thermoelasticity_hex_3d`가 절점 약 5,000개부터, 충분히 두꺼운 메시를 사면체 풀이의 촐레스키 분해로 풉니다. 27절점 칸에서는 전에 반복하던 풀이도 약 3 GiB까지 이렇게 풉니다. 메시 12개에서 가운뎃값 1.8배 빨랐습니다. 최대 메모리는 전에 분해하던 풀이에서 늘지 않고, 반복하던 풀이에서는 많게는 2배입니다. 더 작거나 얇은 메시는 비트까지 그대로이고, 새 분해가 거절한 행렬은 전처럼 풉니다. 변위는 가장 큰 값의 1e-8보다 적게 바뀝니다. [육면체](packages/galerkin/hexahedra.md).
