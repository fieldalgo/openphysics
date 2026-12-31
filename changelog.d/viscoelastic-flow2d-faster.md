# Changed

## English

- `galerkin.viscoelastic_flow2d.solve_viscoelastic_flow` takes about a quarter to a half of the time and a quarter to a third less memory on meshes with 20,000 unknowns or more: a flow past a cylinder on 23,071 triangles takes 3.5 minutes instead of 14.7. Newton's systems are eliminated in a nested-dissection order of the mesh, the last factor serves again near convergence, and a step that fails its accuracy check is solved as before. A stress scale `eta_p / lambda` so large that the first stage was refused before is solved on these meshes; smaller meshes still refuse it. The results are the same to rounding (5e-15 on the cylinder meshes, 1e-13 on the contraction). See [viscoelastic flow in 2D](docs/packages/galerkin/viscoelastic_flow2d.md).

## 한국어

- `galerkin.viscoelastic_flow2d.solve_viscoelastic_flow`가 미지수 20,000개 이상의 메시에서 전의 4분의 1에서 2분의 1쯤의 시간만 걸리고, 메모리는 4분의 1에서 3분의 1쯤 덜 듭니다. 삼각형 23,071개의 원기둥 주위 흐름은 14.7분 대신 3.5분입니다. Newton 방정식을 메시의 중첩 분할 순서로 소거하고, 수렴에 가까워지면 마지막 분해를 다시 쓰며, 정확도 검사를 통과하지 못한 단계는 전처럼 풉니다. 응력 척도 `eta_p / lambda`가 아주 커서 전에는 첫 단계부터 거절하던 문제도 이런 메시에서는 풀리며, 더 작은 메시는 여전히 거절합니다. 결과는 반올림까지 같습니다(원기둥 메시에서 5e-15, 수축 유로에서 1e-13). [2D 점탄성 유동](packages/galerkin/viscoelastic_flow2d.md)을 보십시오.
