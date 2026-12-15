# Added

## English

- `galerkin.homogenization`: three-dimensional periodic cells of P1 tetrahedra. Faces, edges and corners of a box cell are tied, `mirror_octant_cell` builds a matching cell from an octant mesh, the conductivity becomes a (3, 3) tensor and `homogenize_elasticity` returns the (6, 6) stiffness (`ElasticityHomogenization3DResult`). Judged against criteria fixed before the first 3D result: one material and laminates exact to 6.0e-15, an extruded 2D cell equal to the 2D results (plane strain and antiplane shear blocks) to 4.6e-14, Hill's equal-shear stiffness with the deviatoric part exact and the bulk part 1.6e-3 high at 32³, Wiener and Voigt/Reuss bounds, and stored scikit-fem 12.0.2 values within 5.5e-14. [Periodic unit cells](docs/packages/galerkin/homogenization.md).

## 한국어

- `galerkin.homogenization`: P1 사면체 3차원 주기 셀. 상자 셀의 면·모서리·꼭짓점을 묶고, `mirror_octant_cell`이 8분의 1 메시에서 짝이 맞는 셀을 만들며, 전도도는 (3, 3) 텐서, `homogenize_elasticity`는 (6, 6) 강성(`ElasticityHomogenization3DResult`)을 돌려줍니다. 첫 3D 결과 전에 정한 기준으로 판정: 단일 재료·적층 정확(6.0e-15), 돌출한 2D 셀이 2D 결과와 일치(평면 변형·면외 전단 블록, 4.6e-14), Hill 동일 전단 강성의 편차 부분 정확·체적 부분 32³에서 1.6e-3 높음, Wiener·Voigt/Reuss 경계, scikit-fem 12.0.2 저장값과 5.5e-14 안. [주기 단위 셀](packages/galerkin/homogenization.md).
