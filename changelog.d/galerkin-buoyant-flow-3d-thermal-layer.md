# Changed

## English

- `galerkin`: **`solve_buoyant_flow_3d` warns when the wall cells are thick against the thermal layer ("thermal layer under-resolved").** It fires in a fluid region with a Rayleigh estimate above 1e3 when a fluid tetrahedron on a held or convective wall is thicker (h_n = 3V/A) than c L Ra^(-1/4), with c = 2.6674 (`THERMAL_LAYER_FACTOR`). The factor is calibrated as registered (G13): 0.9 times the smallest h_n / δ among the calibration meshes of the side-heated cube at Ra 1e5 whose hot-wall Nu is more than 2 % from Tric et al. (n = 6, 2.9638). Registered, not met: two test meshes of that cube stay silent although their Nu is off, n = 8 (3.0 % low, h_n / δ 2.22) and 8 cells across with 16 along the walls (2.4 % low, 2.22). Meshes coarser than about L / (2.67 Ra^(1/4)) at the walls now carry the warning, so coarse results that had no warning may have one now. [Buoyant flow in 3D](docs/packages/galerkin/buoyant_flow3d.md#warnings-and-refusals).

## 한국어

- `galerkin`: **`solve_buoyant_flow_3d`는 벽 셀이 열 경계층에 비해 두꺼우면 경고합니다("thermal layer under-resolved").** Rayleigh 추정값이 1e3을 넘는 유체 영역에서, 온도를 지정했거나 대류가 있는 벽에 닿은 유체 사면체의 두께(h_n = 3V/A)가 c L Ra^(-1/4)보다 크면 납니다. c = 2.6674(`THERMAL_LAYER_FACTOR`)입니다. 계수는 등록한 대로(G13) 보정했습니다: Ra 1e5에서 옆면을 데운 정육면체의 보정 메시 가운데 뜨거운 벽 Nu가 Tric 외와 2 % 넘게 다른 메시의 가장 작은 h_n / δ(n = 6, 2.9638)의 0.9배입니다. 등록했으나 미충족: 그 정육면체의 시험 메시 둘은 Nu가 벗어났는데도 경고가 없습니다. n = 8(3.0 % 낮음, h_n / δ 2.22)과, 가로 8개·벽을 따라 16개 셀(2.4 % 낮음, 2.22)입니다. 벽에서 대략 L / (2.67 Ra^(1/4))보다 거친 메시는 이제 이 경고를 받으므로, 경고가 없던 거친 결과에 경고가 붙을 수 있습니다. [3D 부력 유동](packages/galerkin/buoyant_flow3d.md#경고와-거부).
