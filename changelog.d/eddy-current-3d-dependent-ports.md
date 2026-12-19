# Changed

## English

- `galerkin`: **3D eddy currents omit the admittance of dependent ports.** `solve_eddy_current_3d` inverted the port impedance Z unconditionally. Two coils on one winding without resistance give an exactly singular Z: its inverse had entries of order 1e18 on Linux, and LAPACK refused it on some platforms. Now `EddyCurrent3DResult.admittance` is `None` when `sigma_min(Z) <= 1e-10 sigma_max(Z)`, and `port_coefficients(voltages=...)` raises `ValueError` for such a result. This is a behaviour change for code that reads `admittance`. Z, the fields and current drives are unchanged, and the admittance of independent ports is still exactly `inv(Z)`. [3D eddy currents](docs/packages/galerkin/eddy_current_3d.md).

## 한국어

- `galerkin`: **3D 와전류가 종속 포트의 어드미턴스를 생략합니다.** `solve_eddy_current_3d`는 포트 임피던스 Z를 조건 없이 역행렬로 바꿨습니다. 저항 없이 한 권선을 나누는 두 코일은 정확히 특이한 Z를 줍니다. 그 역행렬은 Linux에서 1e18 크기의 원소를 가졌고, 일부 플랫폼에서는 LAPACK이 거부했습니다. 이제 `sigma_min(Z) <= 1e-10 sigma_max(Z)`이면 `EddyCurrent3DResult.admittance`가 `None`이고, 그런 결과에 `port_coefficients(voltages=...)`는 `ValueError`를 냅니다. `admittance`를 읽는 코드에는 동작 변경입니다. Z, 장, 전류 구동은 그대로이며, 독립 포트의 어드미턴스는 여전히 정확히 `inv(Z)`입니다. [3D 와전류](packages/galerkin/eddy_current_3d.md).
