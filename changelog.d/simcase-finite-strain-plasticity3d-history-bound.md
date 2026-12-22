# Changed

## English

- `simcase`: **The history bound of `mechanics.finite_strain_plasticity3d` counts det F.** The bound on the values a path keeps is now load factors × (6 × nodes + 2 × tetrahedra) ≤ 5 × 10⁷ (it counted one value per tetrahedron, from before the engine kept det F at every factor). Some documents accepted before are refused with `E-MESH-COUNT` at `physics.<name>.load_factors`: at order 1 and 100,000 unknowns (33,333 nodes, about 200,000 tetrahedra) the longest path goes from 125 to 83 load factors; at order 2 the limit of 200 factors binds first and nothing changes. [3D finite-strain plasticity documents](docs/packages/simcase/mechanics_finite_plasticity3d.md#limitations).

## 한국어

- `simcase`: **`mechanics.finite_strain_plasticity3d`의 이력 한도가 det F를 셉니다.** 경로가 보관하는 값의 한도가 이제 하중계수 수 × (6 × 절점 + 2 × 사면체) ≤ 5 × 10⁷입니다(엔진이 계수마다 det F를 보관하기 전처럼 사면체당 값 하나를 셌습니다). 전에 받던 일부 문서가 `physics.<name>.load_factors`의 `E-MESH-COUNT`로 거부됩니다. 차수 1의 미지수 100,000개(절점 33,333개, 사면체 약 200,000개)에서 가장 긴 경로는 하중계수 125개에서 83개로 줄고, 차수 2에서는 계수 200개 한도가 먼저 걸려 바뀌지 않습니다. [3D 대변형 소성 문서](packages/simcase/mechanics_finite_plasticity3d.md#한계).
