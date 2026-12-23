# Changed

## English

- `galerkin`: **RANS–SA warns that it is experimental.** Every call of `solve_rans_spalart_allmaras_2d` issues a `RansExperimentalWarning` (a `UserWarning`) that names the error: on the turbulent flat plate the skin friction is 13 to 17 % above the Coles–Fernholz correlation and not grid-converged within the registered 2 %. The capability tables mark the row "(experimental)". Results are unchanged. [2D RANS](docs/packages/galerkin/rans.md).

## 한국어

- `galerkin`: **RANS–SA가 실험적임을 경고합니다.** `solve_rans_spalart_allmaras_2d`를 부를 때마다 `RansExperimentalWarning`(`UserWarning`)을 내며 오차를 밝힙니다. 난류 평판에서 벽 마찰이 Coles–Fernholz 상관식보다 13–17 % 높고, 등록한 2 % 안으로 격자 수렴하지 않았습니다. 기능 표의 해당 행에 «(실험적)»을 붙였습니다. 결과는 바뀌지 않습니다. [2D RANS](packages/galerkin/rans.md).
