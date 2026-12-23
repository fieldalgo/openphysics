# Added

## English

- `galerkin.homogenization.homogenize_thermal_expansion`: the effective linear expansion coefficient of a 3D periodic cell on [xx, yy, zz, yz, xz, xy], with its stiffness and the microscopic stress of the cell heated by 1 K. Judged against criteria fixed before the first result: laminates and Levin's two-phase relation to 1.2e-14, a held octant without a periodic solve to 6.5e-16; one mesh-convergence bound (0.5 % at 16³ for a cube inclusion) is registered and not met (1.5 %). Conductivity and stiffness results are unchanged to the last bit. [Periodic unit cells](docs/packages/galerkin/homogenization.md).

## 한국어

- `galerkin.homogenization.homogenize_thermal_expansion`: 3D 주기 셀의 유효 선팽창 계수([xx, yy, zz, yz, xz, xy])를 강성, 1 K 데운 셀의 미세 응력과 함께 줍니다. 첫 결과 전에 정한 기준으로 판정: 적층과 Levin 두 상 관계 1.2e-14, 주기 풀이를 쓰지 않는 8분의 1 셀 6.5e-16. 메시 수렴 한도 하나(정육면체 포함체, 16³에서 0.5 %)는 등록·미충족(1.5 %). 전도도·강성 결과는 비트까지 그대로입니다. [주기 단위 셀](packages/galerkin/homogenization.md).
