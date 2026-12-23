# Fixed

## English

- `simcase`: a transient Darcy or poroelastic document with `time_integration: "bdf2"` and graded study times passed the document's check and was refused only after meshing, at the physics entry; it is now refused before meshing at `physics.<name>.time_integration` (galerkin's tolerance, 1e-12 of the largest step), so Studio's check and Run name the same row. [Porous media in 2D](docs/packages/simcase/porous2d.md).

## 한국어

- `simcase`: `time_integration: "bdf2"`에 고르지 않은 연구 시각을 준 Darcy 과도나 다공탄성 문서가 문서 검사를 통과하고 메싱 뒤에야 물리 항목에서 거부됐습니다. 이제 메싱 전에 `physics.<name>.time_integration`에서 거부하므로(galerkin의 허용치, 가장 큰 단계의 1e-12) Studio의 검사와 Run이 같은 행을 가리킵니다. [2D 다공성 매질](packages/simcase/porous2d.md).
